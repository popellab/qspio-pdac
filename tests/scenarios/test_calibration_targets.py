"""Tests for calibration target YAML schema validation.

Validates all calibration target YAMLs in calibration_targets/ against
the CalibrationTarget Pydantic model from qsp-llm-workflows.

Usage:
    pytest tests/scenarios/test_calibration_targets.py
"""

import json

import pytest
import yaml
from pathlib import Path


REPO_ROOT = Path(__file__).parent.parent.parent
CAL_TARGETS_DIR = REPO_ROOT / "calibration_targets"
SPECIES_UNITS_FILE = REPO_ROOT / "batch_jobs" / "input_data" / "species_units.json"


try:
    from qsp_llm_workflows.core.calibration import CalibrationTarget

    HAS_QSP_LLM = True
except ImportError:
    HAS_QSP_LLM = False


def _get_yaml_files():
    """Collect all calibration target YAML files."""
    if not CAL_TARGETS_DIR.exists():
        return []
    return sorted(CAL_TARGETS_DIR.rglob("*.yaml"))


def _load_species_units():
    """Load species_units.json for validation context."""
    if not SPECIES_UNITS_FILE.exists():
        pytest.skip(f"species_units.json not found: {SPECIES_UNITS_FILE}")
    return json.loads(SPECIES_UNITS_FILE.read_text())


@pytest.mark.skipif(not HAS_QSP_LLM, reason="qsp-llm-workflows not installed")
class TestCalibrationTargetSchema:
    """Validate calibration target YAMLs against Pydantic schema."""

    @pytest.fixture(scope="class")
    def species_units(self):
        return _load_species_units()

    @pytest.mark.parametrize(
        "yaml_file",
        _get_yaml_files(),
        ids=lambda p: p.stem,
    )
    def test_yaml_validates_against_schema(self, yaml_file, species_units):
        """Each calibration target YAML must pass CalibrationTarget validation."""
        data = yaml.safe_load(yaml_file.read_text())
        CalibrationTarget.model_validate(data, context={"species_units": species_units})

    def test_unique_calibration_target_ids(self):
        """All calibration_target_id values must be unique across YAMLs."""
        target_ids = {}
        for f in _get_yaml_files():
            data = yaml.safe_load(f.read_text())
            tid = data.get("calibration_target_id")
            if tid in target_ids:
                pytest.fail(
                    f"Duplicate calibration_target_id '{tid}' in "
                    f"{f.name} and {target_ids[tid]}"
                )
            target_ids[tid] = f.name

    def test_at_least_one_target_exists(self):
        """There should be at least one calibration target YAML."""
        files = _get_yaml_files()
        assert len(files) > 0, f"No YAML files found in {CAL_TARGETS_DIR}"
