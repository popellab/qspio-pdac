"""Stage 6b. eq:elig as a WINDOW on the diameter, not a classifier over all 271.

The training is :func:`vpop.surrogate.train_gate`. This stage is the adapter and
the comparison: it turns the campaign's status codes into which END of the
enrolment window refused each draw, and it scores the result against the status
head it would replace.

**Why a window is the right object here, and not a modelling preference.**
``evolve_to_diagnosis`` lays down a healthy initial condition and integrates
until the tumour crosses ``initial_tumour_diameter``, which it reads as the
DIAGNOSIS size. It refuses in exactly three ways -- crossed before ``min_days``,
already past at t=0, not crossed by ``max_days`` -- and the first two are the
same side of the same comparison. So enrolment is literally

    d in [max(d0, D(theta; 120)), D(theta; 7300)]

two smooth curves in the OTHER parameters and an exact comparison against one.
The status head has to learn that from a 271-dimensional indicator; the gate is
handed its form and fits only where the ends fall.

**Two things follow that the status head cannot give**, and they are why this is
a rung rather than a tidier way to compute the same number. The diameter is not
an input to the net, so eq:elig's weight has no gradient in the coordinate the
prior asserts and both spans hold out -- with a status head the fit can move that
coordinate through the weight while the basis says it may not. And enrolment and
solver failure are separate heads by construction, so the weight cannot absorb a
run our integrator lost, which ``reject_codes`` can only assume.

**The comparison is not optional.** The gate this replaces was borrowed from the
2026-08d campaign on the argument that it models the simulator's own rule and so
transfers. Re-scored on 8192 held-out rows of this pool it did not: AUC 0.757
against the status head's 0.930, and a lowest decile predicting 0.002 where 0.355
were eligible. A gate is a probability eq:elig multiplies by, so it is scored as
one -- AUC, Brier, NLL and calibration -- and the head it replaces is scored the
same way on the same rows. Accuracy at 0.5 is the number that let the borrowed
one look usable.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from campaign.config import Config
from vpop.ladder import read_meta, sha256_config, stage_dir, write_meta
from campaign.stages import train as train_stage

__all__ = ["build", "load", "run", "sides"]


def sides(cfg: Config, status):
    """Status codes -> ``{BELOW, INSIDE, ABOVE}``, eq:elig's three classes.

    ``INSIDE`` is ENROLLED, which includes the runs the solver then lost:
    selection happened at initialisation, before any integration, so a failure
    is a fact about our numerics and counting it as a rejection tilts the
    population by whether the ODE converged.

    A code in neither list and not zero is refused rather than folded into one.
    ``STATUS_INIT_REJECTED`` (3) is the hook's unrecognised-reason code -- a
    rejection whose side nobody can name -- and quietly calling it "below" would
    fit the lower end against draws that may have failed at the upper one.
    """
    from vpop.surrogate.train import ABOVE, BELOW, INSIDE

    status = np.asarray(status, dtype=int)
    below = set(int(c) for c in cfg.surrogate["reject_below"])
    above = set(int(c) for c in cfg.surrogate["reject_above"])
    clash = sorted(below & above)
    if clash:
        raise SystemExit(
            f"campaign.yaml puts {clash} on both sides of the window. A code is "
            f"one end or the other; on both it supervises them against each "
            f"other.")

    out = np.full(len(status), INSIDE, dtype=int)
    out[np.isin(status, sorted(below))] = BELOW
    out[np.isin(status, sorted(above))] = ABOVE
    stray = sorted(set(status.tolist()) - below - above - {0} - {1, 2})
    if stray:
        raise SystemExit(
            f"status codes {stray} are in neither reject_below nor "
            f"reject_above, and are not the admissible class or a solver "
            f"failure (1, 2). Every code has to be assigned a side or named as "
            f"ours: this stage would otherwise train the window against draws "
            f"whose end nobody knows.")
    return out


def _labels(cfg: Config, log_theta, n_design):
    """``(status, sample_index, score_index)``, from the arms -- CHECKED to agree.

    Enrolment is decided at initialisation, before an arm's protocol exists, so
    every arm's table records the same rejections for the same draws. Measured
    on this campaign: 0 disagreements over 139,264 rows in all five. That is
    what makes ONE gate right for the campaign where the status head is per-arm,
    and it is checked rather than assumed because a campaign whose screen did
    depend on the arm would train a gate that is silently wrong for four of
    them.
    """
    import pandas as pd

    arms = train_stage.arm_names(cfg)
    base = None
    for arm in arms:
        df = pd.read_parquet(cfg.out / "reduced" / f"train_{arm}.parquet",
                             columns=["sample_index", "status"])
        order = np.argsort(df["sample_index"].to_numpy())
        si = df["sample_index"].to_numpy()[order].astype(np.int64)
        st = df["status"].to_numpy()[order].astype(int)
        side = sides(cfg, st)
        if base is None:
            base, base_si, base_arm = side, si, arm
            continue
        if not np.array_equal(si, base_si):
            raise SystemExit(
                f"{arm} and {base_arm} were simulated over different draws "
                f"({len(si)} against {len(base_si)} rows), so they cannot be "
                f"checked against each other. Re-run the reduce.")
        n = int((side != base).sum())
        if n:
            raise SystemExit(
                f"{arm} disagrees with {base_arm} about which end of the window "
                f"refused {n} of {len(si)} draws. Enrolment is decided at "
                f"initialisation, so it cannot depend on the arm -- either the "
                f"reject codes are wrong or this model screens after treatment "
                f"starts, and a single gate is the wrong object for it.")
    score_index = (np.flatnonzero(base_si >= n_design)
                   if n_design is not None else None)
    return base, base_si, score_index


def build(cfg: Config):
    """Train the gate. Returns ``(TrainedGate, comparison)``."""
    from vpop.surrogate.train import INSIDE, gate_scores, train_gate

    gated = cfg.gated
    if gated is None:
        raise SystemExit(
            "no asserted parameter is marked `gated: true` in campaign.yaml, so "
            "there is no axis for a window to be on. eq:elig falls back to the "
            "status head; there is nothing for this rung to train.")

    log_theta, param_names, n_design, _component = train_stage._pool(cfg)
    side, sample_index, score_index = _labels(cfg, log_theta, n_design)
    X = log_theta[sample_index]

    trained = train_gate(
        X, side, param_names=param_names, gate_param=gated,
        seed=int(cfg.pool["seed"]), score_index=score_index,
        hidden=tuple(int(h) for h in cfg.gate["hidden"]),
        max_epochs=int(cfg.gate["max_epochs"]))

    # The head it replaces, on the SAME rows and by the same measure. Any arm:
    # they agree on who was rejected, which _labels has just checked.
    comparison = {}
    if score_index is not None and len(score_index):
        from vpop.surrogate.emulator import arm_p_ok, load_arm

        arm = train_stage.arm_names(cfg)[0]
        ckpt = stage_dir(cfg, "train") / f"emulator_{arm}.npz"
        if ckpt.exists():
            head = load_arm(ckpt)
            if head.reject_codes is not None:
                comparison["status_head"] = gate_scores(
                    np.asarray(arm_p_ok(head, X[score_index])),
                    side[score_index] == INSIDE)
                comparison["status_head_arm"] = arm
    comparison["gate"] = trained.scores.get("independent")
    return trained, comparison


def _report(trained, comparison) -> None:
    """The two probabilities side by side, and the calibration underneath.

    The deciles are printed rather than summarised because the damage eq:elig
    takes from a bad gate is concentrated in the lowest one: a weight of 0.002
    where a third of patients are eligible is a decision that would have been
    right and a weight that is not.
    """
    rows = [(k, comparison[k]) for k in ("gate", "status_head")
            if comparison.get(k)]
    print(f"  window       sigma {trained.sigma:.4f} on the gated axis, "
          f"{trained.scores['epochs']} epochs")
    print(f"  {'':<13}{'AUC':>7}{'Brier':>9}{'NLL':>8}{'ECE':>8}{'mean p':>9}"
          f"{'observed':>10}")
    for name, s in rows:
        print(f"  {name:<13}{s['auc']:>7.3f}{s['brier']:>9.3f}{s['nll']:>8.3f}"
              f"{s['ece']:>8.3f}{s['mean_p']:>9.3f}{s['observed']:>10.3f}")
    if comparison.get("gate"):
        print("  gate calibration, by decile of predicted P(eligible):")
        print("     " + "".join(f"{d['predicted']:>7.3f}"
                                for d in comparison["gate"]["decile"]))
        print("     " + "".join(f"{d['observed']:>7.3f}"
                                for d in comparison["gate"]["decile"]))


def run(cfg: Config) -> Path:
    """Train the gate, score it against the status head, and freeze it."""
    from vpop.surrogate.train import save_gate

    out = stage_dir(cfg, "gate")
    trained, comparison = build(cfg)
    save_gate(out / "gate.npz", trained)
    (out / "score.json").write_text(
        json.dumps({"scores": trained.scores, "comparison": comparison},
                   indent=2, default=float))

    print(f"gate           {cfg.gated}, a window on 1 of "
          f"{len(trained.param_names)} parameters")
    _report(trained, comparison)

    # NOT gated on beating the status head. Which one eq:elig reads is
    # `mechanism.gate`, a decision this prints the evidence for and a person
    # makes -- the two answer the same question and the structural argument for
    # the window does not reduce to a score. Refusing to write an artifact
    # because a number came out low would also leave nothing to look at.
    write_meta(cfg, "gate", {
        "fingerprint": json.dumps(
            {k: comparison.get(k) for k in ("gate", "status_head")},
            sort_keys=True, default=float)[:16],
        "reads": {"stage:pool": read_meta(cfg, "pool")["fingerprint"],
                  "stage:reduce": read_meta(cfg, "reduce")["fingerprint"],
                  "stage:train": read_meta(cfg, "train")["fingerprint"],
                  "config:gate": sha256_config(cfg, "gate"),
                  # which codes are which side, and which axis is gated
                  "config:surrogate": sha256_config(cfg, "surrogate"),
                  "config:asserted": sha256_config(cfg, "asserted"),
                  "config:pool": sha256_config(cfg, "pool")},
        "gated": cfg.gated, "sigma": trained.sigma,
        "comparison": comparison,
    })
    print(f"  -> {out}")
    return out


def load(cfg: Config):
    """The frozen gate, or None where this campaign runs on the status head."""
    from vpop.surrogate import read_gate
    from campaign.stages import prior as prior_stage

    if not cfg.mechanism["gate"]:
        return None
    read_meta(cfg, "gate")                 # refuses with the stage to run
    prior = prior_stage.load(cfg)
    return read_gate(cfg.out / "gate" / "gate.npz", names=list(prior.names),
                     asserted=list(prior.asserted))
