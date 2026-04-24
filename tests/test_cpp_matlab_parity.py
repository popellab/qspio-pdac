"""MATLAB ↔ C++ trajectory parity regression for the in-repo PDAC model.

Drives the harness from `qsp_codegen.parity`: exports a 365-day MATLAB
trajectory from the live ``immune_oncology_model_PDAC.m`` using the same
``resources/cpp/param_all.xml`` the C++ side consumes, runs the in-repo
``qsp_sim`` binary over the same window, and fails if any matched species
diverge past rtol=5% / atol=1e-6.

Skipped when MATLAB or the built binary are missing (CI won't have either
without extra setup); local runs guarded by ``pytest -m slow``.
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path

import pytest

from qsp_codegen.parity import (
    compare,
    run_cpp_trajectories,
    run_matlab_trajectories,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
QSP_SIM = REPO_ROOT / "cpp/sim/build/qsp_sim"
PARAM_XML = REPO_ROOT / "resources/cpp/param_all.xml"
SBML = REPO_ROOT / "PDAC_model.sbml"
DRUG_METADATA = REPO_ROOT / "resources/cpp/drug_metadata.yaml"
HEALTHY_STATE = REPO_ROOT / "resources/cpp/healthy_state.yaml"
MATLAB_MODEL_SCRIPT = "immune_oncology_model_PDAC"

STOP_TIME_DAYS = float(os.environ.get("PARITY_STOP_TIME", "365"))
DT_DAYS = 0.1
RTOL = 0.05
ATOL = 1e-6

# Dosed scenario with evolve_to_diagnosis on both sides (stop_time from YAML).
SCENARIO_YAML = REPO_ROOT / "scenarios/gvax_nivo_neoadjuvant_zheng2022.yaml"
SCENARIO_STOP_DAYS = 30.0


@pytest.fixture(scope="module")
def matlab_binary() -> str:
    path = shutil.which("matlab")
    if path is None:
        pytest.skip("MATLAB not on PATH — cannot run parity")
    return path


@pytest.fixture(scope="module")
def qsp_sim_binary() -> Path:
    if not QSP_SIM.exists():
        pytest.skip(
            f"{QSP_SIM} not built. Run `make refresh-cpp` first."
        )
    return QSP_SIM


@pytest.mark.slow
def test_365d_default_ic_parity(tmp_path_factory, matlab_binary, qsp_sim_binary):
    """Full-trajectory parity from XML-default ICs, no treatments, no evolve.

    With the cpp-codegen assignment-rule fix (qsp-codegen PR #1), PDAC's
    365-day default-IC comparison is expected to be *clean*: every
    common species matches within rtol=5% / atol=1e-6. This test is a
    regression guard against either a MATLAB-side module edit that
    diverges from the generated ODE, or a codegen bug in `qsp-codegen`
    that recurs (e.g., another assignment-rule species whose output path
    drifts).
    """
    out_dir = tmp_path_factory.mktemp("parity")
    cpp_csv = out_dir / "cpp.csv"
    matlab_csv = out_dir / "matlab.csv"

    run_cpp_trajectories(
        qsp_sim=qsp_sim_binary,
        param_xml=PARAM_XML,
        out_csv=cpp_csv,
        t_end_days=STOP_TIME_DAYS,
        dt_days=DT_DAYS,
    )
    run_matlab_trajectories(
        matlab_model_dir=REPO_ROOT,
        matlab_model_script=MATLAB_MODEL_SCRIPT,
        sbml_path=SBML,
        param_xml=PARAM_XML,
        out_csv=matlab_csv,
        stop_time=STOP_TIME_DAYS,
        matlab_binary=matlab_binary,
    )

    passed, report = compare(str(matlab_csv), str(cpp_csv), rtol=RTOL, atol=ATOL)
    assert passed, f"Parity FAILED — full report:\n{report}"


@pytest.mark.slow
def test_gvax_nivo_scenario_parity(tmp_path_factory, matlab_binary, qsp_sim_binary):
    """Scenario parity: evolve_to_diagnosis + GVAX/nivo/Cy dosing over 30 d.

    Exercises every axis the default-IC test misses — the scenario YAML
    dose schedule on both sides must land at the same times with the same
    amounts, the evolved ICs must match, and the post-dose dynamics must
    not diverge. If this passes, every interesting mechanism the model
    simulates is cross-validated against the MATLAB reference.

    The Zheng 2022 scenario (``scenarios/gvax_nivo_neoadjuvant_zheng2022.yaml``)
    is used because it fires all three drugs (GVAX day 7, nivolumab day 7,
    Cy day 6) — if the harness is ever broken for one drug class, we want
    to surface it here.
    """
    if not SCENARIO_YAML.exists():
        pytest.skip(f"scenario not found: {SCENARIO_YAML}")
    out_dir = tmp_path_factory.mktemp("scenario_parity")
    cpp_csv = out_dir / "cpp.csv"
    matlab_csv = out_dir / "matlab.csv"

    run_cpp_trajectories(
        qsp_sim=qsp_sim_binary,
        param_xml=PARAM_XML,
        out_csv=cpp_csv,
        t_end_days=SCENARIO_STOP_DAYS,
        dt_days=DT_DAYS,
        scenario_yaml=SCENARIO_YAML,
        drug_metadata_yaml=DRUG_METADATA,
        evolve_to_diagnosis_yaml=HEALTHY_STATE,
    )
    run_matlab_trajectories(
        matlab_model_dir=REPO_ROOT,
        matlab_model_script=MATLAB_MODEL_SCRIPT,
        sbml_path=SBML,
        param_xml=PARAM_XML,
        out_csv=matlab_csv,
        stop_time=SCENARIO_STOP_DAYS,
        scenario_yaml=SCENARIO_YAML,
        evolve_function_name="evolve_to_diagnosis",
        matlab_binary=matlab_binary,
    )

    passed, report = compare(str(matlab_csv), str(cpp_csv), rtol=RTOL, atol=ATOL)
    assert passed, f"Scenario parity FAILED — full report:\n{report}"
