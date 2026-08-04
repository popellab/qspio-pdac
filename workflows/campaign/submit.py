#!/usr/bin/env python
"""Submit the campaign's five arms. Runs locally, but carries control traffic only.

``samples_csv_remote`` points at the pool ``make_pool.py`` already wrote on the
cluster, and ``derive_test_stats=False`` leaves the species parquet as the
output: no test statistics, no NPE, nothing that needs the calibration targets.

One trajectory per arm serves every readout time that arm carries, so the
campaign is five simulations per draw rather than one per (cohort, time).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from qsp_hpc.batch.hpc_job_manager import HPCJobManager

# The five simulated arms and the horizon each needs. stop_time lives in the
# scenario YAML; t_end_days here is the fallback when it does not.
ARMS = {
    "baseline_no_treatment": 1.0,
    "clinical_progression": 1.0,
    "gvax_neoadjuvant_zheng2022": 30.0,
    "gvax_nivo_neoadjuvant_zheng2022": 30.0,
    "gvax_nivo_urelumab_neoadjuvant_heumann2023": 30.0,
}
CADENCE_HOURS = 12.0


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pool-dir", required=True,
                    help="remote dir holding theta.csv and pool_meta.json")
    ap.add_argument("--tag", default="vpop_emul_v1")
    ap.add_argument("--cpp-branch", default=None,
                    help="pdac-build branch to build qsp_sim from; must be PUSHED")
    ap.add_argument("--scenarios-dir", default="scenarios")
    # Relative to the repo root, not absolute: these get uploaded, and a path
    # baked to one machine's checkout is not a default anyone else can use.
    ap.add_argument("--resources-dir", default="resources/cpp")
    ap.add_argument("--model-structure", default="model_structure.json")
    ap.add_argument("--jobs-per-chunk", type=int, default=100)
    ap.add_argument("--arms", default=None, help="comma-separated subset, for a smoke run")
    ap.add_argument("--n", type=int, default=None,
                    help="simulate only the first n draws (smoke run)")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    jm = HPCJobManager(verbose=True)
    if args.cpp_branch:
        jm.config.cpp_branch = args.cpp_branch
    if args.jobs_per_chunk:
        jm.config.jobs_per_chunk = args.jobs_per_chunk

    meta_path = Path(args.pool_dir) / "pool_meta.json"
    n_total = args.n
    if n_total is None:
        # Read through the transport: the pool lives on the cluster, not here.
        status, out = jm.transport.exec(f'cat "{meta_path}"')
        if status != 0:
            raise SystemExit(f"cannot read {meta_path} on the cluster: {out}")
        n_total = int(json.loads(out)["n_total"])

    arms = args.arms.split(",") if args.arms else list(ARMS)
    res = Path(args.resources_dir)
    drug_yaml, healthy_yaml = res / "drug_metadata.yaml", res / "healthy_state.yaml"
    for p in (drug_yaml, healthy_yaml, Path(args.model_structure)):
        if not p.exists():
            raise SystemExit(f"missing {p}; run from the pdac-build repo root")
    print(f"submitting {len(arms)} arms x {n_total} draws = {len(arms) * n_total} solves")

    submitted = {}
    for i, arm in enumerate(arms):
        if arm not in ARMS:
            raise SystemExit(f"unknown arm {arm!r}; known: {sorted(ARMS)}")
        pool_id = f"{args.tag}_{arm}"
        print(f"\n=== {arm} (t_end {ARMS[arm]}d) -> {pool_id}")
        if args.dry_run:
            submitted[arm] = None
            continue
        # Build once, on the first arm, then pin. Not for the 17-30s per arm:
        # pulling five times is five chances to land on a different commit, and
        # arms running different binaries is a difference nothing downstream
        # would report.
        first = i == 0
        submitted[arm] = jm.submit_cpp_jobs(
            samples_csv=None,
            samples_csv_remote=f"{args.pool_dir}/theta.csv",
            num_simulations=n_total,
            simulation_pool_id=pool_id,
            scenario=arm,
            scenario_yaml=f"{args.scenarios_dir}/{arm}.yaml",
            drug_metadata_yaml=str(drug_yaml),
            healthy_state_yaml=str(healthy_yaml),
            model_structure_file=args.model_structure,
            skip_git_pull=not first,
            skip_build=not first,
            t_end_days=ARMS[arm],
            min_cadence_hours=CADENCE_HOURS,
            # Species only. Test-stat derivation needs the calibration targets and
            # produces the summary the emulator is meant to replace.
            derive_test_stats=False,
            seed=2025,
        )
    print("\nsubmitted:", json.dumps({k: str(v) for k, v in submitted.items()}, indent=2))


if __name__ == "__main__":
    main()
