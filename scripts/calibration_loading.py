"""Loading calibration targets with this project's cohort registry.

``load_calibration_targets`` needs the registry, since a literature target
carries no sample size of its own and n resolves through the cohort it names.
Resolved here so callers do not each answer it differently.
"""

from __future__ import annotations

from pathlib import Path
from typing import List

from maple.core.calibration import load_calibration_targets

REPO = Path(__file__).resolve().parents[1]
COHORTS = REPO / "calibration_targets" / "cohorts.yaml"


def load_targets(yaml_dir: Path | str | List):
    """Load calibration targets from one or more directories."""
    return load_calibration_targets(yaml_dir, cohorts=COHORTS)
