"""Stage 4. The surrogate: one arm per scenario, trained on the reduced tables.

The training is :func:`vpop.surrogate.train_arm`. This stage is the adapter and
the gate: it turns each arm's parquet into the three arrays vpop takes, declares
which status classes are REJECTIONS, and refuses to hand a bad arm to the fit.

**``reject_codes`` is the load-bearing declaration here**, and it is a claim
about the campaign rather than a hyperparameter. eq:elig weights each patient by
``P(eligible)``, and ``P(status = 0)`` is not that: it counts every class the
campaign recorded against the patient, including the runs our own integrator
lost. Excluding those tilts the population by whether the ODE converged, which
names no population and biases the widths down. For a qsp_hpc campaign the
rejections are ``STATUS_INIT_REJECTED_ALL`` -- the codes the evolve hook uses to
refuse a theta as not describing a diagnosable patient -- and NOT the solver
failures. An arm trained without it loads fine and then refuses to gate, which is
the right failure: no code at all drops eq:elig silently, and every nonzero code
over-excludes.

**The gate is on the INDEPENDENT block, not the split.** ``n_design`` marks the
boundary, and it comes from ``pool_meta.json``, which sits next to ``theta.csv``
and not next to the parquets. Without it the score falls back to a split of the
design, which reads high for a reason that has nothing to do with the fit: held-
out points of one design sit between its training points in every low-dimensional
projection.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from campaign.config import Config
from vpop.ladder import read_meta, sha256_config, stage_dir, write_meta
from campaign.stages import pool as pool_stage

__all__ = ["run", "arm_names", "load_table"]


def arm_names(cfg: Config) -> list[str]:
    """The arms the reduce wrote, from the filenames it used."""
    d = cfg.out / "reduced"
    if not d.exists():
        raise SystemExit(
            f"stage 3 has not run: no {d}. It is the cluster reduce, and "
            f"`python -m campaign.run reduce` prints the command.")
    arms = sorted(p.stem[len("train_"):] for p in d.glob("train_*.parquet"))
    if not arms:
        raise SystemExit(f"{d} holds no train_<arm>.parquet")
    return arms


def load_table(path: Path, log_theta, n_design: int | None):
    """``(X, Y, status, score_index, target_names)`` for one arm.

    The simulator's output only: ``sp:`` columns, ``status``, and
    ``sample_index``. **The parameters are not read from this file.** They are
    the pool's own rows, indexed by ``sample_index``, which is the same array
    :func:`~vpop.pool.read_pool` returned and therefore in the pool's order and
    in log units by construction.

    Taking them from here instead was the bug of 2026-08-17: the column is the
    natural value the simulator was handed, and passing it to a trainer that
    documents log theta cost a campaign. The parameter ORDER has the same shape
    of failure -- two arms disagreeing would train nets reading different
    quantities from the same slot -- and both go away when the matrix is never
    reconstructed. The echoed ``param:`` columns are left in the file; nothing
    reads them.
    """
    import pandas as pd

    df = pd.read_parquet(path, columns=None)
    targets = sorted(c for c in df.columns if c.startswith("sp:"))
    if not targets:
        raise SystemExit(f"{path}: no sp: columns")
    if "sample_index" not in df:
        raise SystemExit(
            f"{path}: no sample_index, so its rows cannot be matched to the "
            f"pool they were simulated from.")

    sample_index = df["sample_index"].to_numpy().astype(np.int64)
    if sample_index.max(initial=-1) >= len(log_theta):
        raise SystemExit(
            f"{path}: sample_index reaches {sample_index.max()} against a pool "
            f"of {len(log_theta)} rows, so this table is from a different pool.")

    X = log_theta[sample_index]
    Y = df[targets].to_numpy(dtype=float)
    status = df["status"].to_numpy().astype(int)
    # The scoring block is the tail of the POOL, not the tail of this arm's
    # surviving rows, which is what makes it identifiable at all.
    score_index = (np.flatnonzero(sample_index >= n_design)
                   if n_design is not None else None)
    if score_index is not None and not len(score_index):
        raise SystemExit(
            f"{path}: pool_meta says n_design={n_design} but no row sits past "
            f"it, so the independent scoring block is empty. Either the pool "
            f"was drawn with n_score=0 or this table is from a different pool.")
    return X, Y, status, score_index, [c[len("sp:"):] for c in targets]


def run(cfg: Config) -> Path:
    """Train every arm, gate on the independent score, save the checkpoints."""
    from vpop.pool import read_pool
    from vpop.surrogate.train import save_arm, train_arm

    pmeta = pool_stage.load_meta(cfg)
    n_design = pmeta.get("n_design")
    # LOG theta, from the pool stage 1 wrote. Read once and shared by every arm,
    # which is also what makes an arm-to-arm disagreement in the parameter vector
    # impossible rather than merely checked.
    log_theta, param_names, _ = read_pool(cfg.out / "pool" / "theta.csv")
    declared = list(pmeta["param_names"])
    if list(param_names) != declared:
        raise SystemExit(
            f"theta.csv names {len(param_names)} parameters and pool_meta.json "
            f"declares {len(declared)}; they are the same pool or neither is.")
    reject = tuple(int(c) for c in cfg.surrogate["reject_codes"])
    min_r2 = float(cfg.surrogate["min_r2"])
    out = stage_dir(cfg, "train")

    report, failed = {}, []
    for arm in arm_names(cfg):
        path = cfg.out / "reduced" / f"train_{arm}.parquet"
        X, Y, status, score_index, targets = load_table(
            path, log_theta, n_design)

        missing = sorted(set(reject) - set(np.unique(status).tolist()))
        if missing:
            # Not fatal: a class can be absent from one arm's rows and present in
            # another's. Named because a reject code that never occurs is more
            # often a wrong code than a clean campaign, and the status head
            # cannot predict a class it never saw.
            print(f"  {arm}: reject codes {missing} do not occur in these rows")

        trained = train_arm(
            X, Y, status, param_names=list(param_names), target_names=targets,
            reject_codes=[c for c in reject if c in np.unique(status)],
            score_index=score_index, seed=int(cfg.pool["seed"]),
            max_epochs=int(cfg.surrogate["max_epochs"]))
        save_arm(out / f"emulator_{arm}.npz", trained)

        s = trained.scores
        species = s.get("species_independent") or s.get("species_test") or {}
        r2 = np.asarray(species.get("r2", [np.nan]), dtype=float)
        med = float(np.nanmedian(r2)) if np.isfinite(r2).any() else float("nan")
        st = s.get("status_independent") or s.get("status_test") or {}
        report[arm] = {
            "n_train": s.get("n_train"), "epochs": s.get("epochs"),
            "status_codes": s.get("status_codes"),
            "reject_codes": list(trained.reject_codes or ()),
            "species_r2_median": med,
            "species_r2_p10": (float(np.nanpercentile(r2, 10))
                               if np.isfinite(r2).any() else None),
            "scored_on": "independent" if "species_independent" in s else "split",
            "status_balanced_accuracy": st.get("balanced_accuracy"),
        }
        mark = "" if med >= min_r2 else f"  BELOW min_r2 {min_r2}"
        print(f"  {arm:<44} R2 {med:.3f} ({report[arm]['scored_on']}), "
              f"status balanced {st.get('balanced_accuracy', float('nan')):.3f}"
              f"{mark}")
        if not med >= min_r2:
            failed.append((arm, med))

    # Written whether or not the gate passed, because the scores are how you
    # decide what to do about a failure.
    (out / "scores.json").write_text(json.dumps(report, indent=2, default=float))

    # ...but the META is not, and the order matters. A meta.json makes the rung
    # CURRENT, so writing one before the gate meant a failed climb left an
    # artifact the next climb skipped over -- `train  skip: current` on a
    # surrogate that had just been refused -- and mechanism took it. A gate the
    # second attempt does not apply is not a gate.
    if failed:
        raise SystemExit(
            "the surrogate does not clear the gate on "
            + ", ".join(f"{a} (R2 {m:.3f})" for a, m in failed)
            + f", against min_r2 {min_r2}.\n\n"
            "A fit on this would put the emulator's error where the corpus's "
            "should be. E_B widens V by that error, so the posterior would not "
            "be WRONG so much as uninformative, and it would take a campaign to "
            "find that out. Raise n_design, or lower min_r2 in campaign.yaml if "
            "this arm is known to be hard and the widening is acceptable.\n\n"
            f"The per-arm scores are in {out / 'scores.json'}.")

    write_meta(cfg, "train", {
        # The arms are what the fit consumes, so the artifact's identity is the
        # set of checkpoints and the scores they earned.
        # The SCORES, not the arm names: `json.dumps(sorted(report))[:16]` is
        # `["baseline_no_tr` for every campaign training the same five arms, so
        # a retrained surrogate looked identical to the one before it and
        # nothing keyed on stage:train could go stale.
        "fingerprint": hashlib.sha256(
            json.dumps(report, sort_keys=True, default=float).encode()
        ).hexdigest()[:16],
        "reads": {"stage:pool": read_meta(cfg, "pool")["fingerprint"],
                  # The reduced tables are what this trains ON, and they move
                  # with the tag while the pool does not.
                  "stage:reduce": read_meta(cfg, "reduce")["fingerprint"],
                  "config:surrogate": sha256_config(cfg, "surrogate"),
                  # the trainer's seed comes off pool.seed
                  "config:pool": sha256_config(cfg, "pool")},
        "arms": sorted(report), "reject_codes": list(reject),
        "min_r2": min_r2, "scores": report,
    })
    print(f"  -> {out}")
    return out
