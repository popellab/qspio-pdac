"""Loading calibration targets with this project's cohort registry and aggregates.

``load_calibration_targets`` needs two project-specific inputs: the cohort
registry, since a literature target carries no sample size of its own, and the
map from the model's aggregate observables to the species they total, without
which the code/readout audit reports every target that divides by one. Both are
resolved here so callers do not each answer them differently.
"""

from __future__ import annotations

import re
from functools import lru_cache
from pathlib import Path
from typing import Dict, List, Set

from maple.core.calibration import load_calibration_targets

REPO = Path(__file__).resolve().parents[1]
COHORTS = REPO / "calibration_targets" / "cohorts.yaml"
AGGREGATE_MODULE = REPO / "core" / "modules" / "aggregate_observables_module.m"

# addrule(model, 'name = a + b + c', ...) — possibly split across continuations.
_RULE = re.compile(r"addrule\(\s*model\s*,\s*\[?(.*?)\]?\s*,\s*'repeatedAssignment'", re.S)


@lru_cache(maxsize=1)
def species_aliases() -> Dict[str, frozenset]:
    """Each aggregate observable mapped to the species it sums.

    Read from the module that defines them rather than transcribed, so a pool
    added to an aggregate shows up as a stale declaration instead of passing
    silently.
    """
    source = AGGREGATE_MODULE.read_text()
    # Strip MATLAB line continuations and the string concatenation around them.
    flat = re.sub(r"\.\.\.\s*\n\s*", "", source)
    flat = flat.replace("' '", "").replace("'\n", "'")

    aliases: Dict[str, frozenset] = {}
    for body in _RULE.findall(flat):
        expr = "".join(re.findall(r"'([^']*)'", body)) or body
        if "=" not in expr:
            continue
        name, rhs = expr.split("=", 1)
        members = {t for t in re.split(r"\s*\+\s*", rhs.strip()) if t}
        if members:
            aliases[name.strip()] = frozenset(members)
    if not aliases:
        raise RuntimeError(f"No aggregate rules parsed from {AGGREGATE_MODULE}")
    return aliases


def _as_sets() -> Dict[str, Set[str]]:
    return {k: set(v) for k, v in species_aliases().items()}


def load_targets(yaml_dir: Path | str | List):
    """Load calibration targets from one or more directories."""
    return load_calibration_targets(yaml_dir, cohorts=COHORTS, species_aliases=_as_sets())
