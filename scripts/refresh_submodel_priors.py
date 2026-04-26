"""Regenerate calibration_targets/submodel_targets/submodel_priors.yaml.

Loads every SubmodelTarget YAML in calibration_targets/submodel_targets/
(excluding the three metadata files) and runs joint Bayesian inference via
qsp_inference.submodel.prior.process_targets to produce a single composed
prior file consumed by Stage-2 NPE training and the prior-predictive
diagnostic (--prior composite).

Usage:
    .venv/bin/python scripts/refresh_submodel_priors.py [--smoke] [--chains N]
        [--warmup N] [--samples N]

--smoke runs a fast 1-chain / 200-warmup / 500-sample inference for pipeline
validation. Default is the production setting baked into submodel_priors.yaml's
existing metadata: 4 chains, 1000 warmup, 5000 samples.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import yaml as pyyaml

REPO_ROOT = Path(__file__).resolve().parent.parent
TARGETS_DIR = REPO_ROOT / "calibration_targets" / "submodel_targets"
SKIP_FILES = {"submodel_priors.yaml", "submodel_config.yaml", "reference_values.yaml"}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true", help="Fast MCMC for pipeline validation")
    ap.add_argument("--chains", type=int, default=None)
    ap.add_argument("--warmup", type=int, default=None)
    ap.add_argument("--samples", type=int, default=None)
    args = ap.parse_args()

    if args.smoke:
        chains, warmup, samples = 1, 200, 500
    else:
        chains = args.chains or 4
        warmup = args.warmup or 1000
        samples = args.samples or 5000

    yaml_paths = sorted(
        p for p in TARGETS_DIR.glob("*.yaml") if p.name not in SKIP_FILES
    )
    print(f"Found {len(yaml_paths)} SubmodelTarget YAMLs in {TARGETS_DIR}")

    # Pre-filter: drop YAMLs that fail SubmodelTarget validation. process_targets
    # will hard-abort on the first bad one, but we'd rather skip and continue.
    from maple.core.calibration.submodel_target import SubmodelTarget

    valid_paths: list[Path] = []
    skipped: list[tuple[Path, str]] = []
    for p in yaml_paths:
        try:
            with open(p) as f:
                data = pyyaml.safe_load(f)
            SubmodelTarget(**data)
            valid_paths.append(p)
        except Exception as e:
            skipped.append((p, str(e).splitlines()[-1][:200]))
    if skipped:
        print(f"  WARNING: skipping {len(skipped)} YAML(s) that fail validation:")
        for p, msg in skipped:
            print(f"    - {p.name}: {msg}")
    yaml_paths = valid_paths
    print(f"  proceeding with {len(yaml_paths)} valid targets")

    with open(REPO_ROOT / "calibration_targets" / "reference_values.yaml") as f:
        reference_db = pyyaml.safe_load(f)

    print(f"MCMC: chains={chains}, warmup={warmup}, samples={samples}")
    print()

    from qsp_inference.submodel.prior import process_targets

    process_targets(
        priors_csv=REPO_ROOT / "parameters" / "pdac_priors.csv",
        yaml_paths=yaml_paths,
        reference_db=reference_db,
        output_dir=TARGETS_DIR,
        plot=False,
        parameter_groups_path=TARGETS_DIR / "submodel_config.yaml",
        num_chains=chains,
        num_warmup=warmup,
        num_samples=samples,
    )

    print()
    print(f"Wrote {TARGETS_DIR / 'submodel_priors.yaml'}")


if __name__ == "__main__":
    main()
