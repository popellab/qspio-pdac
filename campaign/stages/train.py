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
from vpop.ladder import (Barrier, read_meta, sha256_config, stage_dir,
                         write_meta)
from campaign.stages import pool as pool_stage

__all__ = ["run", "train_one", "score_one", "arm_names", "load_table"]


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
    """``(X, Y, status, score_index, target_names, sample_index)`` for one arm.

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
    return (X, Y, status, score_index, [c[len("sp:"):] for c in targets],
            sample_index)


def _train_command(cfg: Config, arms: list[str], absent: list[str]) -> str:
    """What to submit, with this campaign's own paths filled in."""
    return (
        f"{len(absent)} of {len(arms)} arms have no score yet: "
        f"{', '.join(absent)}.\n\n"
        f"  cd $REPO && sbatch --array=0-{len(arms) - 1} \\\n"
        f"      campaign/sbatch/train_arms.sbatch\n\n"
        "One task per arm. They are independent given the pool -- same X,\n"
        "different Y -- and on eight cores a single arm already saturates its\n"
        "allocation, so the parallelism has to come from tasks rather than from\n"
        "threads. REPO, VENV and VPOP are read from the environment exactly as\n"
        "climb.sbatch reads them.\n\n"
        "Then climb again to apply the gate. slurm will chain the two for you:\n\n"
        "  jid=$(sbatch --parsable --array=0-4 campaign/sbatch/train_arms.sbatch)\n"
        "  STAGE=train ... sbatch --dependency=afterok:$jid --mem=8G \\\n"
        "      campaign/sbatch/climb.sbatch\n\n"
        "The gate is applied HERE and not in a task, because min_r2 is a "
        "statement\nabout the campaign rather than about an arm: a task that "
        "refused its own\nwould leave the other four running and the decision "
        "half made.")


def _pool(cfg: Config):
    """``(log_theta, param_names, n_design, component)``, checked against pool_meta."""
    from vpop.pool import read_pool

    pmeta = pool_stage.load_meta(cfg)
    # LOG theta, from the pool stage 1 wrote. Every arm reads the SAME array,
    # which is what makes an arm-to-arm disagreement in the parameter vector
    # impossible rather than merely checked -- including across array tasks,
    # which never see each other.
    log_theta, param_names, _ = read_pool(cfg.out / "pool" / "theta.csv")
    declared = list(pmeta["param_names"])
    if list(param_names) != declared:
        raise SystemExit(
            f"theta.csv names {len(param_names)} parameters and pool_meta.json "
            f"declares {len(declared)}; they are the same pool or neither is.")
    # Which mixture component drew each row. Component 0 is the operating point
    # exactly -- (mu_0, width 1), the point the fit runs at -- and the rest are
    # the hedge for wherever the sampler takes mu and s.
    component = np.asarray(pmeta.get("component", []), dtype=int)
    return log_theta, list(param_names), pmeta.get("n_design"), component


def train_one(cfg: Config, arm: str) -> Path:
    """Train ONE arm and write its checkpoint and its score.

    The unit of work, so it is also the unit of an array task. It applies no
    gate: a task that refused its own arm would leave the other four running and
    the decision half-made, and the gate is a statement about the campaign rather
    than about an arm.
    """
    from vpop.surrogate.train import save_arm, train_arm

    log_theta, param_names, n_design, component = _pool(cfg)
    reject = tuple(int(c) for c in cfg.surrogate["reject_codes"])
    out = stage_dir(cfg, "train")

    X, Y, status, score_index, targets, sample_index = load_table(
        cfg.out / "reduced" / f"train_{arm}.parquet", log_theta, n_design)

    # The half of the scoring block that sits at the operating point, which is
    # what min_r2 reads. See vpop.surrogate.train_arm: the other half is the
    # hedge, and a score averaged over both answers neither question.
    operating_index = (
        score_index[component[sample_index[score_index]] == 0]
        if score_index is not None and len(component) else None)

    missing = sorted(set(reject) - set(np.unique(status).tolist()))
    if missing:
        # Not fatal: a class can be absent from one arm's rows and present in
        # another's. Named because a reject code that never occurs is more often
        # a wrong code than a clean campaign, and the status head cannot predict
        # a class it never saw.
        print(f"  {arm}: reject codes {missing} do not occur in these rows")

    trained = train_arm(
        X, Y, status, param_names=param_names, target_names=targets,
        reject_codes=[c for c in reject if c in np.unique(status)],
        score_index=score_index, operating_index=operating_index,
        seed=int(cfg.pool["seed"]),
        max_epochs=int(cfg.surrogate["max_epochs"]))
    save_arm(out / f"emulator_{arm}.npz", trained)

    return _write_score(out, arm, trained.scores, trained.reject_codes)


def _write_score(out: Path, arm: str, s: dict, reject_codes) -> Path:
    """``score_<arm>.json``: the three readings, and which one the gate takes."""
    def median(key):
        r2 = np.asarray((s.get(key) or {}).get("r2", [np.nan]), dtype=float)
        return float(np.nanmedian(r2)) if np.isfinite(r2).any() else None

    st = s.get("status_operating") or s.get("status_independent") \
        or s.get("status_test") or {}
    # The gate reads `operating`; `hedge` and `all` are reported beside it so the
    # extrapolation can be seen rather than blended in.
    gated_on = "operating" if "species_operating" in s else "independent"
    score = {
        "n_train": s.get("n_train"), "n_train_species": s.get("n_train_species"),
        "epochs": s.get("epochs"), "epochs_status": s.get("epochs_status"),
        "status_codes": s.get("status_codes"),
        "reject_codes": list(reject_codes or ()),
        "rescored": bool(s.get("rescored", False)),
        "species_r2_operating": median("species_operating"),
        "species_r2_hedge": median("species_hedge"),
        "species_r2_all": median("species_independent"),
        "gated_on": gated_on,
        "species_r2_median": median(f"species_{gated_on}"),
        "status_balanced_accuracy": st.get("balanced_accuracy"),
    }
    path = out / f"score_{arm}.json"
    path.write_text(json.dumps(score, indent=2, default=float))
    print(f"  {arm:<44} R2 {score['species_r2_median']:.3f} ({gated_on})"
          f"  hedge {score['species_r2_hedge'] or float('nan'):.3f}"
          f"  status {st.get('balanced_accuracy', float('nan')):.3f}")
    return path


def score_one(cfg: Config, arm: str) -> Path:
    """Re-score ONE trained arm from its checkpoint, without refitting it.

    For when what we MEASURE changes and the nets do not -- which is most of the
    times anyone looks at a surrogate. Costs a forward pass over the scoring
    block rather than five arms of training, and reads the checkpoint on disk, so
    it works on one this campaign did not produce.
    """
    from vpop.surrogate.emulator import load_arm
    from vpop.surrogate.train import score_arm

    out = stage_dir(cfg, "train")
    ckpt = out / f"emulator_{arm}.npz"
    if not ckpt.exists():
        raise SystemExit(
            f"no {ckpt}; there is nothing to re-score. Train it first: "
            f"sbatch --array=0-N campaign/sbatch/train_arms.sbatch")

    log_theta, _, n_design, component = _pool(cfg)
    X, Y, status, score_index, _, sample_index = load_table(
        cfg.out / "reduced" / f"train_{arm}.parquet", log_theta, n_design)
    operating_index = (
        score_index[component[sample_index[score_index]] == 0]
        if score_index is not None and len(component) else None)

    loaded = load_arm(ckpt)
    s = score_arm(loaded, X, Y, status, score_index=score_index,
                  operating_index=operating_index)
    return _write_score(out, arm, s, loaded.reject_codes)


def run(cfg: Config) -> Path:
    """Gate the five trained arms, or say how to train the ones that are absent.

    The training itself is :func:`train_one`, one arm per array task. This is the
    aggregation: it reads what those wrote, applies ``min_r2`` once over the
    campaign, and records the rung. Arms are independent given the pool -- same
    X, different Y -- so nothing here has to be sequential, and on eight cores an
    arm saturates the allocation by itself.
    """
    out = stage_dir(cfg, "train")
    arms = arm_names(cfg)
    absent = [a for a in arms if not (out / f"score_{a}.json").exists()]
    if absent:
        raise Barrier(_train_command(cfg, arms, absent))

    min_r2 = float(cfg.surrogate["min_r2"])
    report, failed = {}, []
    for arm in arms:
        report[arm] = json.loads((out / f"score_{arm}.json").read_text())
        r = report[arm]
        med = r["species_r2_median"]
        mark = "" if med >= min_r2 else f"  BELOW min_r2 {min_r2}"
        print(f"  {arm:<44} R2 {med:.3f} ({r.get('gated_on', 'independent')})"
              f"  hedge {r.get('species_r2_hedge') or float('nan'):.3f}"
              f"  status "
              f"{r.get('status_balanced_accuracy', float('nan')):.3f}{mark}")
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
        "arms": sorted(report),
        # From the score files rather than from the config: what the arms were
        # actually trained under, which is what a later reader wants to know.
        "reject_codes": sorted({c for r in report.values()
                                for c in r.get("reject_codes", ())}),
        "min_r2": min_r2, "gated_on": report[arms[0]].get("gated_on"),
        "scores": report,
    })
    print(f"  -> {out}")
    return out


def main(argv=None) -> int:
    """``python -m campaign.stages.train --arm <name>``, one array task.

    Takes the arm by NAME rather than by index where it can, so a log says which
    arm it trained. ``--index`` is for a slurm array, whose task id is a number;
    it resolves against the same sorted list the aggregation reads.
    """
    import argparse

    from campaign.config import load_config

    ap = argparse.ArgumentParser(description=main.__doc__)
    ap.add_argument("--config", type=Path,
                    default=Path(__file__).resolve().parents[1] / "campaign.yaml")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--arm")
    g.add_argument("--index", type=int, help="SLURM_ARRAY_TASK_ID")
    ap.add_argument("--rescore", action="store_true",
                    help="re-score the checkpoint on disk instead of refitting")
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    arms = arm_names(cfg)
    if args.arm is not None:
        if args.arm not in arms:
            raise SystemExit(f"unknown arm {args.arm!r}; the reduce wrote {arms}")
        arm = args.arm
    else:
        if not 0 <= args.index < len(arms):
            raise SystemExit(
                f"--index {args.index} against {len(arms)} arms {arms}. The "
                f"array must be --array=0-{len(arms) - 1}.")
        arm = arms[args.index]
    (score_one if args.rescore else train_one)(cfg, arm)
    return 0


if __name__ == "__main__":
    import sys

    sys.exit(main())
