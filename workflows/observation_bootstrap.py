"""Per-observable observed bootstrap samples for empirical observation noise.

Matches each `test_statistic_id` to its calibration-target YAML (same id rule as
`attach_cohort_ids`) and runs maple's `capture_bootstrap_samples` to recover the
observed sampling distribution the target's `distribution_code` builds. The
resulting per-observable list feeds `add_observation_noise(bootstrap_samples=...)`
so the NPE is trained against the real measurement-noise shape (skew/tails/
bounds) rather than a parametric lognormal/Gaussian refit of the CI endpoints.

Targets with no matching YAML, no `distribution_code`, or a closed-form analytic
code (no internal sample array) get `None` → parametric fallback for that
observable inside `add_observation_noise`.
"""
from __future__ import annotations

from pathlib import Path
from typing import Sequence

import numpy as np
import yaml


def build_bootstrap_samples(
    test_statistic_ids: Sequence[str],
    calibration_target_dirs: Sequence[str | Path],
    max_samples: int | None = None,
    verbose: bool = True,
) -> list[np.ndarray | None]:
    """Return a list (aligned to `test_statistic_ids`) of observed bootstrap
    arrays, or None per entry. See module docstring.
    """
    from maple.core.calibration import capture_bootstrap_samples

    path_by_id: dict[str, Path] = {}
    for d in calibration_target_dirs:
        for yp in Path(d).glob("*.yaml"):
            try:
                data = yaml.safe_load(yp.read_text()) or {}
            except yaml.YAMLError:
                continue
            tid = (
                data.get("calibration_target_id")
                or data.get("test_statistic_id")
                or yp.stem
            )
            path_by_id[tid] = yp

    out: list[np.ndarray | None] = []
    n_emp = 0
    missing: list[str] = []
    for tid in test_statistic_ids:
        yp = path_by_id.get(tid)
        samples = None
        if yp is not None:
            try:
                samples = capture_bootstrap_samples(str(yp), max_samples=max_samples)
            except Exception:
                samples = None
        if samples is None:
            missing.append(tid)
        else:
            n_emp += 1
        out.append(samples)

    if verbose:
        print(
            f"  [obs-bootstrap] {n_emp}/{len(test_statistic_ids)} observables with "
            f"empirical bootstrap; {len(missing)} parametric fallback"
            + (f": {missing}" if missing else "")
        )
    return out
