#!/usr/bin/env python3
"""Re-run submodel inference + regenerate `notes/calibration/submodel_priors.yaml`.

Canonical fast path for the iterative debugging loop. Wraps the same
component-inference machinery `scripts/parameter_audit.py` uses, but skips the
audit's PPC simulations and Markdown report — those are the slow parts and
the debugging loop usually doesn't need them.

What this DOES:
    1. Re-runs MCMC for components containing any `--invalidate`d parameter
       (others reuse their `.compare_cache/` entries).
    2. Re-aggregates the joint posterior cache and rewrites
       `notes/calibration/submodel_priors.yaml` (the canonical path read by
       `workflows/sbi_runner.py`).

What this DOES NOT do:
    - Posterior predictive checks
    - Markdown report (`notes/calibration/parameter_audit_report.md`)
    - SBI Stage-2 cross-checks

For the full audit (PPC + report + plots), use `scripts/parameter_audit.py`.

Usage:
    .venv/bin/python scripts/regen_submodel_priors.py
    .venv/bin/python scripts/regen_submodel_priors.py --invalidate APC0_cDC2_T
    .venv/bin/python scripts/regen_submodel_priors.py --invalidate q_CD8_T_in k_Mac_rec
    .venv/bin/python scripts/regen_submodel_priors.py --output some/other/path.yaml
"""

import argparse
from pathlib import Path

from qsp_inference.audit.report import (
    AuditConfig,
    _run_inference,
    _write_submodel_priors,
    load_joint_samples,
    load_parameter_groups,
    load_submodel_targets,
)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Re-run submodel inference + regenerate submodel_priors.yaml."
    )
    parser.add_argument(
        "--project-root",
        type=Path,
        default=Path.cwd(),
        help="Project root (default: cwd).",
    )
    parser.add_argument(
        "--invalidate",
        nargs="+",
        metavar="PARAM",
        default=None,
        help=(
            "Re-run MCMC for components containing these parameters. "
            "Other components reuse their cached posteriors. Pass nothing "
            "to skip re-inference and just re-aggregate the existing cache."
        ),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help=(
            "Output path (default: <project-root>/notes/calibration/submodel_priors.yaml — "
            "the canonical path read by workflows/sbi_runner.py)."
        ),
    )
    args = parser.parse_args()

    config = AuditConfig(project_root=args.project_root)
    output = args.output or args.project_root / "notes" / "calibration" / "submodel_priors.yaml"

    if args.invalidate:
        # Re-run MCMC for components containing any of these params.
        # Cached components are skipped; this is the same machinery
        # `scripts/parameter_audit.py` uses, just without PPC + report.
        _run_inference(config, invalidate_params=args.invalidate)

    joint_samples = load_joint_samples(config.compare_cache)
    if not joint_samples:
        print(f"No cached joint samples in {config.compare_cache}.")
        print("Run with --invalidate <param> to populate the cache, or run")
        print("`python scripts/parameter_audit.py` for the full audit.")
        return 1

    targets = load_submodel_targets(config.submodel_dir)
    groups = load_parameter_groups(config.param_groups)

    print(f"Cache: {config.compare_cache}")
    print(f"Loaded joint samples for {len(joint_samples)} parameters.")
    print(f"Writing -> {output}")
    _write_submodel_priors(joint_samples, targets, groups, output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
