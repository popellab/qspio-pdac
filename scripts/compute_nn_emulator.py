"""Build θ→observable NEURAL-NETWORK surrogates for per-target-n hierarchical SBI.

Thin CLI over ``workflows.nn_emulator.build_nn_emulators``. Same pools, same
observable map, same asinh transform and same held-out split as
``scripts/compute_emulator.py``; a shared-trunk MLP per scenario instead of 49
per-observable GBMs. Writes ``figures/emulator_nn.pt`` +
``figures/nn_emulator_error_budget.csv``.

Prefer this over the GBM path for the population fit. On the current pools it
reaches held-out R² ≈ 0.98 against ≈ 0.87, and it is differentiable, which the NUTS
population fit requires (a tree ensemble forces a gradient-free sampler, which does
not work at a few hundred φ dimensions).

Recompute whenever the pool, priors, or C++ binary change — the same rule as the
GBM path.

Usage
-----
    python scripts/compute_nn_emulator.py --anchor-theta-hash newest
    python scripts/compute_nn_emulator.py --anchor-theta-hash d1a0b1de72e6 \
        --scenarios baseline_no_treatment
"""

from __future__ import annotations

import argparse

from workflows.nn_emulator import build_nn_emulators
from workflows.run_config import DEFAULT_SCENARIOS, RunConfig


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--out", default="figures/emulator_nn.pt",
                    help="Output torch path (default figures/emulator_nn.pt).")
    ap.add_argument("--model-version", default=RunConfig.model_version,
                    help="Pool model_version prefix (default: RunConfig default).")
    ap.add_argument("--scenarios", nargs="*", default=None,
                    help="Subset of scenario names (default: all DEFAULT_SCENARIOS).")
    ap.add_argument("--default-n", type=int, default=100,
                    help="Fallback per-target n for center_only targets (default 100).")
    ap.add_argument("--anchor-theta-hash", required=True,
                    help="REQUIRED: pin the pool set to a θ-hash. Pass 'newest' to "
                         "auto-select the freshest baseline pool by mtime.")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    cfg = RunConfig()
    scen_names = args.scenarios or list(DEFAULT_SCENARIOS)
    if args.anchor_theta_hash == "newest":
        from workflows.emulator import newest_pool_hash
        args.anchor_theta_hash = newest_pool_hash(
            "baseline_no_treatment", args.model_version
        )
        print(f"--anchor-theta-hash newest → {args.anchor_theta_hash}")
    build_nn_emulators(
        {s: DEFAULT_SCENARIOS[s]["calibration_targets"] for s in scen_names},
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
