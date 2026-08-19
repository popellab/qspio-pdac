"""The campaign, as a ladder. ``python -m campaign.run <stage>``.

Each rung runs everything before it and then stops, so a rung name is a request
for "get me this far". Start low and climb: there is no reason to debug a corpus
typo from inside a NUTS run, and the expensive rungs are all at the top.

A rung is SKIPPED when its artifact exists and the fingerprints it recorded still
match what its inputs hash to now. That second half is the point. Re-running a
campaign after editing ``omega_priors.csv`` has to redraw the pool, and a
convention that only checked for an artifact's existence would serve the old one
and be wrong in a way nothing downstream could see -- every array would still
have the right shape and every value would still be plausible. ``--force`` reruns
a rung regardless; ``--replan`` prints what would run and why, and does nothing.

Four rungs need the cluster: the simulator, the reduce, the surrogate (one arm
per array task, the arms being independent given the pool) and the fit (one
CHAIN per task, the chains being independent until R-hat). Each prints the
command with this campaign's own paths filled in and stops, and picks up where
it left off when the output appears.
"""
from __future__ import annotations

import glob
import json
import sys
from pathlib import Path

from campaign.config import Config, load_config
from vpop.ladder import Barrier, read_meta, sha256_config, write_meta
from vpop.ladder import main as ladder_main

__all__ = ["LADDER", "BARRIERS", "main"]


def _arms(cfg: Config) -> list[str]:
    """The simulator's arm names, which are the values of the mechanism map."""
    return sorted(set(cfg.mechanism["arms"].values()))


def _simulate(cfg: Config):
    """Satisfied when every arm has chunks under this campaign's tag.

    A barrier rung still has to record that it ran, or it is never current and
    the ladder re-prints its command forever -- which is what happened until
    2026-08-17, when `train` could not be reached at all. What it records is the
    tag, because that is the whole of what stage 2 was asked to do: fill the five
    directories `<pool_root>/<tag>_<arm>`. Retag and both cluster rungs go stale,
    which is right, since a different tag is a different campaign.

    The check is EXISTENCE, not the row count. The reduce is where the count is
    checked against `pool_meta.json`, and duplicating a strict check in the rung
    before it would only give two places to disagree.
    """
    root, tag = cfg.simulate["pool_root"], cfg.simulate["tag"]
    pools = {a: f"{root}/{tag}_{a}" for a in _arms(cfg)}
    empty = sorted(a for a, p in pools.items()
                   if not glob.glob(f"{p}/batch_*/chunk_*.parquet")
                   and not glob.glob(f"{p}/batch_*.parquet"))
    if not empty:
        write_meta(cfg, "simulate", {
            "fingerprint": sha256_config(cfg, "simulate"),
            "reads": {"stage:pool": read_meta(cfg, "pool")["fingerprint"],
                      "config:simulate": sha256_config(cfg, "simulate")},
            "tag": tag, "pool_root": root, "arms": sorted(pools),
        })
        print(f"simulate       {len(pools)} arms under {tag} (on the cluster)")
        return

    raise Barrier(
        f"no chunks yet for {', '.join(empty)} under {root}/{tag}_*\n\n" +
        "Stage 2 runs on the simulation cluster, over the pool stage 1 drew.\n\n"
        f"  python workflows/campaign/submit.py \\\n"
        f"      --pool-dir {cfg.out / 'pool'} \\\n"
        f"      --cpp-branch <the pushed pdac-build branch> \\\n"
        f"      --tag {tag}\n\n"
        "That command runs from your LAPTOP -- it is control traffic over the "
        "job manager's ssh transport -- but --pool-dir is a path ON THE CLUSTER, "
        "which submit.py reads there. So climb to `pool` on the cluster and not "
        "here: theta.csv is hundreds of megabytes and nothing copies it for you. "
        "The path above is this run's own out/, so it is the right one only if "
        "this run was the cluster's.\n\n"
        "One fused array over all five arms: a failure is a property of theta "
        "rather than of the arm, so the burn-in is where both the time and the "
        "failures live. Worth a --n 512 smoke first if anything about the pool "
        "changed -- but give the smoke its OWN --tag. The tag names the five "
        "pool directories, so a smoke and the full array sharing one both write "
        "there, and reduce then reads draws 0-511 twice. It refuses rather than "
        "reducing a surplus, and the fix is to move the smoke's batch_* dir "
        "aside.\n\n"
        "Read the reduce summary's status_counts, not just the survival number. "
        "A rejected_* row is a theta the evolve hook refused as not describing a "
        "diagnosable patient; a solver_failed row is one we could not integrate. "
        "Both land outside the training set, but they are different claims and "
        "they call for opposite responses -- rejections say the draw is too "
        "wide, solver failures say it is too stiff. Only the rejections are "
        "eq:elig, which is what stage 4's reject_codes declares.")


def _reduce(cfg: Config):
    """Satisfied when the reduce wrote a table for every arm, at full height.

    The height is the check that matters and it is `reduce_species`' own: a held
    array task leaves a shorter table and nothing else. So this re-reads the
    summary it wrote rather than trusting the file's presence, and refuses a
    campaign whose rows do not match the pool it was drawn from -- the same
    number stage 3 was given as `--pool-meta`.
    """
    summary = cfg.out / "reduced" / "reduce_summary.json"
    if summary.exists():
        got = json.loads(summary.read_text())
        n = int(json.loads((cfg.out / "pool" / "pool_meta.json").read_text())
                ["n_total"])
        arms = _arms(cfg)
        short = {a: got[a]["rows"] for a in arms
                 if a in got and got[a]["rows"] != n}
        absent = [a for a in arms if a not in got]
        if not short and not absent:
            write_meta(cfg, "reduce", {
                "fingerprint": sha256_config(cfg, "simulate"),
                "reads": {"stage:simulate": read_meta(cfg, "simulate")["fingerprint"],
                          "config:simulate": sha256_config(cfg, "simulate")},
                "rows": n,
                "survival": {a: got[a]["survival"] for a in arms},
                "ok": {a: got[a]["ok"] for a in arms},
            })
            ok = {a: got[a]["ok"] for a in arms}
            print(f"reduce         {len(arms)} arms x {n} rows, "
                  f"{min(ok.values())}-{max(ok.values())} ok "
                  f"({min(got[a]['survival'] for a in arms):.1%}-"
                  f"{max(got[a]['survival'] for a in arms):.1%})")
            return
        raise Barrier(
            f"{summary} is not this pool's: "
            + (f"absent arms {absent}. " if absent else "")
            + (f"{short} rows against {n}. " if short else "")
            + "Re-run stage 3 over the tag stage 2 wrote.")

    raise Barrier(
        "Stage 3 runs on the cluster, over what the simulator wrote.\n\n"
        "  MODULE=workflows.campaign.reduce_species \\\n"
        f"  ARGS=\"--pool-root {cfg.simulate['pool_root']} "
        f"--tag {cfg.simulate['tag']} \\\n"
        f"        --out {cfg.out / 'reduced'} \\\n"
        f"        --pool-meta {cfg.out / 'pool' / 'pool_meta.json'}\" \\\n"
        "    sbatch workflows/campaign/run.sbatch\n\n"
        "--pool-root is NOT the pool dir. The pool dir holds theta.csv, the "
        "inputs; --pool-root is where the simulator wrote its chunks. Getting it "
        "wrong fails loudly (`no chunks under ...`), which is the one mercy "
        "here.\n\n"
        "--pool-meta lives next to theta.csv and NOT next to the reduced "
        "parquets. Without it stage 4 loses n_design and silently scores on a "
        "split of its own design instead of on the independent block.")


#: The rungs, in order, each with WHO OWNS IT.
#:
#: The second column is for the reader porting this to their own model, and it is
#: the honest answer to "how much of this is mine to write". ``vpop`` marks a rung
#: that composes library calls and carries no pdac in it beyond the config, so it
#: transfers unchanged. ``pdac`` marks a rung a different project rewrites.
#:
#: There are five, and they are exactly the three places vpop declines to have an
#: opinion. The two ENDS of the pipeline -- how a project arrives at a prior, and
#: how it runs its own simulator -- plus ``mechanism``, where a model states what
#: its published quantities ARE. vpop has no observable compiler on purpose, so
#: ``readouts_of`` is the one function every user writes; see :mod:`readouts`,
#: which opens by showing what it collapses to when your readouts are not
#: delivered as source code. Everything else is generic. That is the claim the
#: paper makes about vpop, stated where a reader can check it rather than
#: asserted.
#:
#: One qualification, so the column is not read as more than it claims: `problem`
#: is marked vpop and contains three lines that are not -- `study_of_cohort`
#: reads this corpus's `<author><year>_<arm>` naming to group a trial's arms for
#: eq:studyeff. It is inert at the tau_eta this campaign runs, and it is the only
#: project convention in a rung marked vpop.
LADDER: tuple[tuple[str, str, str], ...] = (
    ("prior",     "pdac", "the elicitation, reduced to eq:pop's five arrays"),
    # Before the cluster and not after it. The corpus reads no artifact of the
    # simulation chain, and putting it downstream of the barriers would mean a
    # corpus typo could not be found without a campaign -- the same argument the
    # ladder exists for, applied to its own order.
    ("corpus",    "pdac", "the extraction records, as a vpop corpus"),
    ("pool",      "vpop", "the design the simulator runs"),
    ("simulate",  "pdac", "the C++ model over the pool            [cluster]"),
    ("reduce",    "pdac", "chunks -> per-arm training tables      [cluster]"),
    ("train",     "vpop", "the surrogate, one arm per array task  [cluster]"),
    # After `train` because it is scored AGAINST the status head, not because it
    # needs one: the labels it fits are the reduce's status column. Skipped
    # where no asserted parameter is `gated`, which is a project without a
    # window to fit rather than one that declined to fit it.
    ("gate",      "pdac", "eq:elig as a window on the gated axis"),
    ("mechanism", "pdac", "eq:crn through eq:readout, assembled"),
    ("problem",   "vpop", "rows, blocks, V^boot and E_B"),
    ("basis",     "vpop", "the directions the corpus can determine"),
    ("fit",       "vpop", "the posterior, one chain per task    [cluster]"),
    ("emit",      "vpop", "virtual populations"),
)

BARRIERS = {"simulate": _simulate, "reduce": _reduce}


def _module(name: str):
    import importlib

    return importlib.import_module(f"campaign.stages.{name}")


def main(argv=None) -> int:
    return ladder_main(
        argv, ladder=LADDER, barriers=BARRIERS, load_config=load_config,
        default_config=Path(__file__).resolve().parent / "campaign.yaml",
        module=_module, doc=__doc__,
        owner_legend=("stages (owner: vpop = library calls, portable as they "
                      "are; pdac = this\nproject's file formats or cluster, "
                      "yours to replace):\n"))


if __name__ == "__main__":
    sys.exit(main())
