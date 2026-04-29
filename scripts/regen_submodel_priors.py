#!/usr/bin/env python3
"""Regenerate notes/calibration/submodel_priors.yaml from the cached joint posterior.

Lightweight alternative to `scripts/parameter_audit.py` when you only need an
updated `submodel_priors.yaml`. Skips the full audit's PPC + report writing
(which can take 10+ minutes) and just re-aggregates the per-component cache
into the canonical priors YAML used by `workflows/sbi_runner.py`.

When to use this:
- You ran `parameter_audit.py --invalidate PARAM` for a small set of params
  and want to refresh `submodel_priors.yaml` without waiting for PPC.
- You created a new worktree, copied `.compare_cache/` over, and want to
  regenerate `submodel_priors.yaml` without re-running anything.

When NOT to use this:
- You changed a submodel target's forward model, error model, or inputs.
  The cache is now stale for that component — run
  `parameter_audit.py --invalidate <param>` first.

Usage:
    .venv/bin/python scripts/regen_submodel_priors.py
    .venv/bin/python scripts/regen_submodel_priors.py --output some/other/path.yaml
"""

import argparse
from pathlib import Path

from qsp_inference.audit.report import (
    AuditConfig,
    _write_submodel_priors,
    load_joint_samples,
    load_parameter_groups,
    load_submodel_targets,
)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--project-root",
        type=Path,
        default=Path.cwd(),
        help="Project root (default: cwd).",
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

    joint_samples = load_joint_samples(config.compare_cache)
    if not joint_samples:
        print(f"No cached joint samples in {config.compare_cache}.")
        print("Run `python scripts/parameter_audit.py` first to populate the cache.")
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
