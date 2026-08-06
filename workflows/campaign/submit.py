#!/usr/bin/env python
"""Submit the campaign as ONE fused array. Runs locally, control traffic only.

``submit_cpp_fused_jobs`` evolves each theta once and runs every arm from that
state, instead of one array per arm each redoing the burn-in. The smoke run says
what that is worth here: failure is a property of theta, not of the arm (248 of
251 failures were identical across all five arms), so the burn-in is where both
the time and the failures live.

    per draw, in units of one unfused solve
      one array per arm   5.00
      fused               1.25   at the measured 51.4% survival

``t_end_days`` is one value for the whole fused set, so every arm runs to the
longest horizon. That is free: in the smoke run a t_end=1 arm and a t_end=30 arm
took the same wall clock to within noise, because the burn-in dominates.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from qsp_hpc.batch.hpc_job_manager import HPCJobManager

# The five simulated arms. One trajectory per arm serves every readout time that
# arm carries, so the campaign is five arms per draw, not one per (cohort, time).
ARMS = [
    "baseline_no_treatment",
    "clinical_progression",
    "gvax_neoadjuvant_zheng2022",
    "gvax_nivo_neoadjuvant_zheng2022",
    "gvax_nivo_urelumab_neoadjuvant_heumann2023",
]
T_END_DAYS = 30.0  # the longest arm; the short ones ride along for free
CADENCE_HOURS = 12.0


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pool-dir", required=True,
                    help="remote dir holding theta.csv and pool_meta.json")
    ap.add_argument("--tag", default="vpop_emul_v2")
    ap.add_argument("--cpp-branch", default=None,
                    help="pdac-build branch to build qsp_sim from; must be PUSHED")
    ap.add_argument("--scenarios-dir", default="scenarios")
    # Relative to the repo root, not absolute: these get uploaded, and a path
    # baked to one machine's checkout is not a default anyone else can use.
    ap.add_argument("--resources-dir", default="resources/cpp")
    ap.add_argument("--model-structure", default="model_structure.json")
    ap.add_argument("--jobs-per-chunk", type=int, default=100)
    ap.add_argument("--arms", default=None, help="comma-separated subset")
    ap.add_argument("--n", type=int, default=None,
                    help="simulate only the first n draws (smoke run)")
    ap.add_argument("--start-offset", type=int, default=0,
                    help="skip the first n draws, e.g. to extend an existing pool")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    res = Path(args.resources_dir)
    drug_yaml, healthy_yaml = res / "drug_metadata.yaml", res / "healthy_state.yaml"
    model_structure = Path(args.model_structure)
    arms = args.arms.split(",") if args.arms else list(ARMS)
    for a in arms:
        if a not in ARMS:
            raise SystemExit(f"unknown arm {a!r}; known: {ARMS}")
    scen_yamls = {a: Path(args.scenarios_dir) / f"{a}.yaml" for a in arms}
    for p in [drug_yaml, healthy_yaml, model_structure, *scen_yamls.values()]:
        if not p.exists():
            raise SystemExit(f"missing {p}; run from the pdac-build repo root")

    jm = HPCJobManager(verbose=True)
    if args.cpp_branch:
        jm.config.cpp_branch = args.cpp_branch
    if args.jobs_per_chunk:
        jm.config.jobs_per_chunk = args.jobs_per_chunk

    n_total = args.n
    if n_total is None:
        status, out = jm.transport.exec(f'cat "{args.pool_dir}/pool_meta.json"')
        if status != 0:
            raise SystemExit(f"cannot read pool_meta.json on the cluster: {out}")
        n_total = int(json.loads(out)["n_total"])
    n_sims = n_total - args.start_offset

    print(f"fused: {len(arms)} arms x {n_sims} draws, one evolve per draw")
    if args.dry_run:
        for a in arms:
            print(f"  {a:44s} -> {args.tag}_{a}")
        return

    # Fusion reads every shared input from HPC paths, so they are uploaded once
    # here rather than per scenario by submit_cpp_jobs.
    jm.begin_deferred_shared_uploads()
    healthy_remote = jm.upload_shared_healthy_state(str(healthy_yaml))
    struct_remote = jm.upload_shared_model_structure(str(model_structure))
    drug_remote = jm.upload_shared_drug_metadata_yaml(str(drug_yaml))
    scen_remote = {a: jm.upload_shared_scenario_yaml(str(p)) for a, p in scen_yamls.items()}
    jm.flush_shared_uploads()

    scenarios = [
        {
            "name": a,
            "simulation_pool_id": f"{args.tag}_{a}",
            # Species only: no test-stat derivation, so no targets CSV and no
            # hash keying a derive subdir. h_r composes on our side.
            "test_stats_hash": "",
            "samples_start_offset": args.start_offset,
            "scenario_yaml_remote": scen_remote[a],
            "drug_metadata_yaml_remote": drug_remote,
        }
        for a in arms
    ]

    info = jm.submit_cpp_fused_jobs(
        scenarios=scenarios,
        samples_csv_remote=f"{args.pool_dir}/theta.csv",
        num_simulations=n_sims,
        samples_start_offset=args.start_offset,
        t_end_days=T_END_DAYS,
        min_cadence_hours=CADENCE_HOURS,
        healthy_state_yaml_remote=healthy_remote,
        model_structure_remote=struct_remote,
        evolve_cache=True,
        seed=2025,
    )
    print(f"\nfused array submitted: {info}")


if __name__ == "__main__":
    main()
