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

Two rungs are BARRIERS: the simulator and the reduce both run on the cluster, so
the ladder prints the command with this campaign's own paths filled in, and
stops. It picks up where it left off when their output appears.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from campaign.config import Config, load_config

__all__ = ["LADDER", "plan", "main"]


class Barrier(RuntimeError):
    """A rung that runs elsewhere. Carries the command to run."""


def _simulate(cfg: Config):
    raise Barrier(
        "Stage 2 runs on the simulation cluster, over the pool stage 1 drew.\n\n"
        f"  python workflows/campaign/submit.py \\\n"
        f"      --pool-dir {cfg.out / 'pool'} \\\n"
        f"      --cpp-branch <the pushed pdac-build branch> \\\n"
        f"      --tag <campaign tag>\n\n"
        "One fused array over all five arms: a failure is a property of theta "
        "rather than of the arm, so the burn-in is where both the time and the "
        "failures live. Worth a --n 512 smoke first if anything about the pool "
        "changed.\n\n"
        "Read the reduce summary's status_counts, not just the survival number. "
        "A rejected_* row is a theta the evolve hook refused as not describing a "
        "diagnosable patient; a solver_failed row is one we could not integrate. "
        "Both land outside the training set, but they are different claims and "
        "they call for opposite responses -- rejections say the draw is too "
        "wide, solver failures say it is too stiff. Only the rejections are "
        "eq:elig, which is what stage 4's reject_codes declares.")


def _reduce(cfg: Config):
    raise Barrier(
        "Stage 3 runs on the cluster, over what the simulator wrote.\n\n"
        "  POOLS=$(python -c \"from qsp_hpc.batch.hpc_job_manager import "
        "HPCJobManager; print(HPCJobManager(verbose=False).config"
        ".simulation_pool_path)\")\n\n"
        "  MODULE=workflows.campaign.reduce_species \\\n"
        "  ARGS=\"--pool-root $POOLS --tag <campaign tag> \\\n"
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
#: transfers unchanged. ``pdac`` marks a rung that parses this project's own file
#: formats or drives its cluster, and every one of those is a rung a different
#: project rewrites. There are four; they are the two ENDS of the pipeline, and
#: everything between them is generic. That is the claim the paper makes about
#: vpop, stated here where a reader can check it rather than only asserted.
LADDER: tuple[tuple[str, str, str], ...] = (
    ("prior",     "pdac", "the elicitation, reduced to eq:pop's five arrays"),
    ("pool",      "vpop", "the design the simulator runs"),
    ("simulate",  "pdac", "the C++ model over the pool            [cluster]"),
    ("reduce",    "pdac", "chunks -> per-arm training tables      [cluster]"),
    ("train",     "vpop", "the surrogate, one arm per scenario"),
    ("corpus",    "pdac", "published summaries -> rows and blocks"),
    ("mechanism", "vpop", "eq:crn through eq:readout, assembled"),
    ("problem",   "vpop", "rows, blocks, V^boot and E_B"),
    ("basis",     "vpop", "the directions the corpus can determine"),
    ("fit",       "vpop", "the posterior, as InferenceData"),
    ("emit",      "vpop", "virtual populations"),
)

BARRIERS = {"simulate": _simulate, "reduce": _reduce}


def _stage_module(name: str):
    import importlib

    return importlib.import_module(f"campaign.stages.{name}")


def _now(cfg: Config, key: str):
    """What an input hashes to at this moment, or None if it cannot be read.

    A ``reads`` key is namespaced, ``stage:<rung>`` or ``file:<input>``, and the
    prefix is what says where to look. Unprefixed it would have to be GUESSED --
    try the artifact directory, fall back to the input table -- and a rung whose
    name collided with an input name would silently compare the wrong two hashes
    and report "current" for a stale artifact. That is the exact failure the
    fingerprints exist to catch, so the kind is declared rather than inferred.
    """
    from campaign.config import sha256_file

    kind, _, rest = key.partition(":")
    if kind == "stage":
        meta = cfg.out / rest / "meta.json"
        return (json.loads(meta.read_text()).get("fingerprint")
                if meta.exists() else None)
    if kind == "file":
        path = cfg.inputs.get(rest)
        return sha256_file(path) if path and Path(path).exists() else None
    raise SystemExit(
        f"a stage recorded the un-namespaced dependency {key!r}. Every entry in "
        f"a meta.json 'reads' has to be 'stage:<rung>' or 'file:<input>'.")


def _is_current(cfg: Config, name: str) -> tuple[bool, str]:
    """``(skip, why)``. Current means the artifact exists AND every fingerprint
    it recorded still matches what that input hashes to now."""
    meta_path = cfg.out / name / "meta.json"
    if not meta_path.exists():
        return False, "no artifact"
    meta = json.loads(meta_path.read_text())
    for key, was in (meta.get("reads") or {}).items():
        now = _now(cfg, key)
        if now is not None and now != was:
            return False, f"{key} changed ({was} -> {now})"
    return True, "current"


def plan(cfg: Config, target: str, *, force: bool) -> list[tuple[str, str]]:
    """Which rungs would run, up to and including ``target``, and why."""
    names = [n for n, _, _ in LADDER]
    if target not in names:
        raise SystemExit(f"unknown stage {target!r}. The ladder is: "
                         + " -> ".join(names))
    out = []
    for name in names[:names.index(target) + 1]:
        if force and name == target:
            out.append((name, "forced"))
            continue
        current, why = _is_current(cfg, name)
        out.append((name, "skip: current" if current else f"run: {why}"))
    return out


def main(argv=None) -> int:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(
        description=__doc__.splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=("stages (owner: vpop = library calls, portable as they are; "
                "pdac = this\nproject's file formats or cluster, yours to "
                "replace):\n"
                + "\n".join(f"  {n:<10} {o:<5} {d}" for n, o, d in LADDER)))
    ap.add_argument("stage", help="run up to and including this rung")
    ap.add_argument("--config", default=here / "campaign.yaml", type=Path)
    ap.add_argument("--force", action="store_true",
                    help="rerun the target rung even if its artifact is current")
    ap.add_argument("--replan", action="store_true",
                    help="print what would run, and do nothing")
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    steps = plan(cfg, args.stage, force=args.force)

    print(f"campaign       {args.config}")
    print(f"  root         {cfg.root}")
    print(f"  out          {cfg.out}")
    owner = {n: o for n, o, _ in LADDER}
    for name, why in steps:
        print(f"  {name:<10} {owner[name]:<5} {why}")
    print()
    if args.replan:
        return 0

    for name, why in steps:
        if why.startswith("skip"):
            continue
        if name in BARRIERS:
            try:
                BARRIERS[name](cfg)
            except Barrier as stop:
                print(f"-- {name} ".ljust(72, "-"))
                print(stop)
                print("\nRun that, then climb again; the ladder picks up here.")
                return 2
        _stage_module(name).run(cfg)
    return 0


if __name__ == "__main__":
    sys.exit(main())
