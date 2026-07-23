"""Schema + smoke-dispatch tests for the cross-scenario calibration targets
shipped under calibration_targets/cross_scenario/.

Schema validation: every YAML in the directory parses cleanly via maple's
CrossScenarioCalibrationTarget Pydantic model.

Smoke dispatch: every YAML loads through the qsp-hpc-tools cross_scenario
loader + composer worker against a synthetic cross-input channel keyed on
the {target}::{role} columns each YAML defines. Catches obvious wiring
mistakes (typo'd scenario name, broken reduction code) without needing a
real SBI run.

This is the pdac-build-side analogue of tests/test_prediction_targets.py.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
import yaml

from maple.core.calibration import CrossScenarioCalibrationTarget
from qsp_hpc.batch.cross_scenario_derive import cross_input_column_key
from qsp_hpc.batch.cross_scenario_worker import compute_cross_scenario_statistics
from maple.core.calibration import load_cross_scenario_targets

CROSS_SCENARIO_DIR = Path(__file__).parent.parent / "calibration_targets" / "cross_scenario"


def _yaml_paths() -> list[Path]:
    return sorted(CROSS_SCENARIO_DIR.glob("*.yaml"))


def _yaml_id(path: Path) -> str:
    return path.stem


@pytest.mark.parametrize("path", _yaml_paths(), ids=_yaml_id)
def test_schema_valid(path: Path) -> None:
    """Every YAML round-trips through CrossScenarioCalibrationTarget."""
    data = yaml.safe_load(path.read_text())
    target = CrossScenarioCalibrationTarget(**data)
    assert target.cross_scenario_target_id == path.stem


def test_loader_parses_all_yamls() -> None:
    """The qsp-hpc-tools loader produces one row per YAML."""
    df = load_cross_scenario_targets(CROSS_SCENARIO_DIR)
    yaml_ids = {p.stem for p in _yaml_paths()}
    df_ids = set(df["cross_scenario_target_id"])
    assert df_ids == yaml_ids


@pytest.mark.parametrize("path", _yaml_paths(), ids=_yaml_id)
def test_smoke_dispatch_with_synthetic_inputs(path: Path) -> None:
    """For each YAML, build a synthetic cross-input channel keyed on the
    {target}::{role} columns the YAML defines and confirm the reduction runs
    without error producing a finite scalar.

    This mirrors what sbi_runner does post-derive: each per-arm input is a
    {target}::{role} column in its scenario's cross_inputs dict, and the
    composer reduces them. We feed values near 1.0 so any ratio reduction
    stays well-conditioned.
    """
    data = yaml.safe_load(path.read_text())
    target = CrossScenarioCalibrationTarget(**data)
    target_id = target.cross_scenario_target_id

    df = load_cross_scenario_targets(CROSS_SCENARIO_DIR)
    df = df[df["cross_scenario_target_id"] == target_id].reset_index(drop=True)

    inputs_spec = json.loads(df.iloc[0]["inputs_json"])
    n_sims = 4
    scenario_meta: dict = {}
    for i, inp in enumerate(inputs_spec):
        scen = inp["scenario"]
        key = cross_input_column_key(target_id, inp["role"])
        # Per-role values in [1.0, 1.5] keep ratios well-conditioned and
        # non-zero (the invariance reduction guards a zero denominator).
        vals = np.linspace(1.0 + 0.1 * i, 1.5 + 0.1 * i, n_sims)
        scenario_meta.setdefault(scen, {"cross_inputs": {}})["cross_inputs"][key] = vals

    out = compute_cross_scenario_statistics(scenario_meta, df)
    assert out.shape == (n_sims, 1)
    assert np.all(np.isfinite(out)), f"Composer produced NaN for {target_id}: {out}"


def test_sbi_runner_cfg_field_default_wires_cross_dir() -> None:
    """RunConfig.cross_scenario_targets defaults to the cross_scenario dir so
    the invariance target is wired into runs by default."""
    # Import from workflows.run_config (the heavy-import-free split) so this
    # smoke test doesn't pull torch + sbi just to read a dataclass default.
    from workflows.run_config import RunConfig

    cfg = RunConfig()
    assert cfg.cross_scenario_targets == ["calibration_targets/cross_scenario"]
