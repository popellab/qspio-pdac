"""Build θ→observable surrogate emulators for per-target-n hierarchical SBI.

Thin CLI over ``workflows.emulator.build_emulators``. Resolves the current
model-version training pool for every scenario (θ-matched to the baseline
anchor), trains a per-observable GBM surrogate on each, measures the
approximation-error budget (resid/within → IQR-inflation "MC error"), and writes
``figures/emulators.joblib`` + ``figures/emulator_error_budget.csv``.

Recompute whenever the pool, priors, or C++ binary change (i.e. whenever a fresh
base SBI sim lands). The runner loads the artifact for ``--emulate``.

Usage
-----
    python scripts/compute_emulator.py                      # all 5 default scenarios
    python scripts/compute_emulator.py --out figures/emulators.joblib \
        --model-version multi_scenario_v5_qual_migration --default-n 100
    python scripts/compute_emulator.py --scenarios baseline_no_treatment \
        gvax_nivo_neoadjuvant_zheng2022
"""

from __future__ import annotations

import argparse

from workflows.emulator import build_emulators
from workflows.run_config import DEFAULT_SCENARIOS, RunConfig


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--out", default="figures/emulators.joblib",
                    help="Output joblib path (default figures/emulators.joblib).")
    ap.add_argument("--model-version", default=RunConfig.model_version,
                    help="Pool model_version prefix (default: RunConfig default).")
    ap.add_argument("--scenarios", nargs="*", default=None,
                    help="Subset of scenario names (default: all DEFAULT_SCENARIOS).")
    ap.add_argument("--default-n", type=int, default=100,
                    help="Fallback per-target n for center_only targets (default 100).")
    ap.add_argument("--anchor-theta-hash", required=True,
                    help="REQUIRED: pin the pool set to a θ-hash. No default — pass "
                         "'newest' to auto-select the freshest baseline pool by mtime.")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    cfg = RunConfig()
    scen_names = args.scenarios or list(DEFAULT_SCENARIOS)
    if args.anchor_theta_hash == "newest":
        from workflows.emulator import newest_pool_hash
        args.anchor_theta_hash = newest_pool_hash("baseline_no_treatment", args.model_version)
        print(f"--anchor-theta-hash newest → {args.anchor_theta_hash}")
    scenario_to_caldirs = {
        s: DEFAULT_SCENARIOS[s]["calibration_targets"] for s in scen_names
    }
    build_emulators(
        scenario_to_caldirs,
        model_version=args.model_version,
        out_path=args.out,
        cross_dirs=cfg.cross_scenario_targets,
        default_n=args.default_n,
        anchor_theta_hash=args.anchor_theta_hash,
        seed=args.seed,
        verbose=True,
    )


if __name__ == "__main__":
    main()
