"""C++ replacement for test_qualitative_behaviors_helper.m.

Runs the qualitative-behavior scenarios at prior-median theta via
CppBatchRunner and produces the same ``sim_outputs`` dict layout that
the MATLAB helper emits through ``TEST_OUTPUT`` lines. The test bodies
in ``test_qualitative_behaviors.py`` consume this dict and do not need
to know which backend produced it.

Naming parity with the MATLAB helper:
    - V_T species land under bare names (``Mac_M1``, ``CD8``, ...)
    - V_ID species land under ``VID_<name>``
    - V_LN species land under ``VLN_<name>``
    - Compartment ``V_T`` lands under key ``V_T``
    - Aggregate rules (``C_total``, ``T_total``, ``M_total``, ``aPSC_total``)
      land under bare names
    - Hill functions land under their bare names under section ``hill`` /
      ``tx_d0_hill`` / ``tx_d21_hill``
    - ``vol_cell_mL`` is computed from the ``D_cell`` prior median
    - ``evolve_success`` is ``1`` iff the baseline sim's ``status == 0``
"""
from __future__ import annotations

import json
import math
import tempfile
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np
import pandas as pd
import pyarrow.parquet as pq


REPO_ROOT = Path(__file__).resolve().parents[2]


# Historical note: this fixture used to read a stage-2 promotion's
# run_config.json for things like cpp_binary_path/cpp_template_xml. After the
# in-repo C++ port (driver + resources landed under cpp/ and resources/cpp/),
# every consumed key is either overridden by _run_cfg below or has a default,
# so the stage-2 dependency was vestigial — removed so CI and fresh worktrees
# (which don't have a promoted symlink) can run the C++ qual fixture.


# V_T species → bare key (matches MATLAB helper's `strrep(name, 'V_T.', '')`)
VT_SPECIES: tuple[str, ...] = (
    "Mac_M1", "Mac_M2",
    "CD8", "CD8_exh",
    "Treg", "Th",
    "myCAF", "iCAF", "apCAF", "qPSC",
    "cDC1", "cDC2", "mcDC1", "mcDC2",
    "collagen", "C1",
    "CXCL12",
    "IL6", "IL10", "TGFb",
    "VEGF", "IFNg", "K", "MDSC",
)
# Aggregate rules (repeatedAssignment parameters, emitted bare in parquet)
AGG_RULES: tuple[str, ...] = ("C_total", "T_total", "M_total", "aPSC_total")
# Compartments that are also requested as scalars
COMPARTMENTS: tuple[str, ...] = ("V_T",)

# V_ID species → "VID_<name>" key
VID_SPECIES: tuple[str, ...] = ("GVAX_cells", "mAPC", "APC")
# V_LN species → "VLN_<name>" key
VLN_SPECIES: tuple[str, ...] = ("mcDC1", "mcDC2")

# Hill-function repeated-assignment rules to emit under a hill section.
HILL_RULES: tuple[str, ...] = (
    "H_TGFb", "H_TGFb_Teff", "H_TGFb_APC",
    "H_IL10",
    "H_IL12",
    "H_IL6_iCAF", "H_IL6_MDSC", "H_IL6_M2",
    "H_CCL5_Treg",
    "H_CXCL12_Texcl",
    "H_pore_APC", "H_pore_T", "H_stiff_Texh", "H_stiff_fib",
    "H_NO", "H_ArgI_Teff",
    "H_DAMP",
    "H_P1_apCAF",
)

# repeatedAssignment observables tracked at treatment timepoints
TX_OBSERVABLES: tuple[str, ...] = ("k_C_Tcell_eff",)


@dataclass(frozen=True)
class Snapshot:
    """A (scenario, time_index) pair to extract as a `sim_outputs` section."""

    key: str
    scenario_name: str
    at_time_days: float | None  # None → last timepoint


# Tier-1/2/3 snapshots (perturbation tests/tier-4 are deferred to Phase 2).
BASELINE_SCENARIO = "baseline_no_treatment"
PROGRESSION_SCENARIO = "clinical_progression"
TX_SCENARIO = "gvax_nivo_neoadjuvant_zheng2022"


def _priors_csv() -> Path:
    # Use the live priors CSV, not the stage-2 snapshot. The snapshot is
    # frozen at NPE-training time to keep the trained posterior valid for
    # PPC; the qual tests just want the current prior-median theta and
    # must stay in lockstep with the freshly regenerated cpp XML.
    return REPO_ROOT / "parameters/pdac_priors.csv"


def _run_cfg() -> dict:
    """Return the C++ fixture config.

    All four paths are repo-local: the three resource files live under
    ``resources/cpp/`` and the binary is built by ``make refresh-cpp``
    (or the CI workflow) into ``cpp/sim/build/qsp_sim``. Consumers treat
    a missing binary as a pytest skip via ``_require_qsp_sim``.
    """
    res = REPO_ROOT / "resources/cpp"
    return {
        "cpp_binary_path": str(REPO_ROOT / "cpp/sim/build/qsp_sim"),
        "cpp_template_xml": str(res / "param_all.xml"),
        "cpp_drug_metadata_yaml": str(res / "drug_metadata.yaml"),
        "cpp_healthy_state_yaml": str(res / "healthy_state.yaml"),
    }


def _require_qsp_sim() -> None:
    """Skip the current test if the qsp_sim binary hasn't been built."""
    binary = Path(_run_cfg()["cpp_binary_path"])
    if not binary.exists():
        import pytest
        pytest.skip(
            f"qsp_sim binary not built at {binary}. "
            "Run `make refresh-cpp` (or the CI build step) first."
        )


@lru_cache(maxsize=1)
def _median_theta() -> tuple[np.ndarray, list[str], dict[str, float]]:
    """Return (theta_row, param_names, param_value_by_name) at prior median.

    For lognormal rows the MATLAB helper uses ``exp(dist_param1)``; mirror
    that here so C++ and MATLAB start from the same point in parameter
    space. Non-lognormal rows fall back to the ``median`` column.
    """
    df = pd.read_csv(_priors_csv())
    names = df["name"].tolist()
    values = np.empty(len(names), dtype=np.float64)
    for i, row in df.iterrows():
        if row["distribution"] == "lognormal":
            values[i] = math.exp(float(row["dist_param1"]))
        else:
            values[i] = float(row["median"])

    # Fail fast if the priors drift past the regenerated XML — otherwise
    # every test in the suite crashes inside the XML renderer with an
    # opaque ParamNotFoundError. tests/test_cpp_xml_sync.py guards the
    # same invariant at collection time.
    import xml.etree.ElementTree as _ET
    xml_path = REPO_ROOT / "resources/cpp/param_all.xml"
    xml_names: set[str] = set()
    for e in _ET.parse(xml_path).iter():
        xml_names.add(e.tag)
        if "name" in e.attrib:
            xml_names.add(e.attrib["name"])
    missing = sorted(set(names) - xml_names)
    if missing:
        raise RuntimeError(
            f"{len(missing)} prior(s) not in {xml_path.relative_to(REPO_ROOT)}: "
            f"{missing[:10]}. Run `make refresh-cpp` or prune the CSV."
        )

    return values[None, :], names, dict(zip(names, values.tolist()))


def _scenario_yaml(scenario: str) -> Path:
    return REPO_ROOT / f"scenarios/{scenario}.yaml"


def _load_scenario_stop_time(scenario: str) -> float:
    import yaml

    data = yaml.safe_load(_scenario_yaml(scenario).read_text())
    sim_cfg = data.get("sim_config", {})
    return float(sim_cfg.get("stop_time", 1.0))


def _run_scenario(scenario: str, *, dt_days: float = 1.0) -> pd.DataFrame:
    """Run one scenario at median theta; return a single-row dataframe."""
    from qsp_hpc.cpp.batch_runner import CppBatchRunner

    theta, names, _ = _median_theta()
    cfg = _run_cfg()
    t_end = _load_scenario_stop_time(scenario)
    runner = CppBatchRunner(
        binary_path=cfg["cpp_binary_path"],
        template_path=cfg["cpp_template_xml"],
        subtree=cfg.get("cpp_subtree", "QSP"),
        scenario_yaml=_scenario_yaml(scenario),
        drug_metadata_yaml=cfg["cpp_drug_metadata_yaml"],
        healthy_state_yaml=cfg["cpp_healthy_state_yaml"],
    )
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / f"{scenario}.parquet"
        runner.run(
            theta_matrix=theta,
            param_names=names,
            t_end_days=t_end,
            dt_days=dt_days,
            output_path=out,
            scenario=scenario,
            seed=0,
        )
        return pq.read_table(str(out)).to_pandas()


def _time_index(time_arr: Sequence[float], at: float | None) -> int:
    if at is None:
        return len(time_arr) - 1
    for i, t in enumerate(time_arr):
        if t >= at:
            return i
    return len(time_arr) - 1


def _snapshot_values(row: pd.Series, idx: int) -> dict[str, float]:
    """Pull V_T / V_ID / V_LN species + aggregates + V_T compartment."""
    out: dict[str, float] = {}
    for sp in VT_SPECIES:
        col = f"V_T.{sp}"
        out[sp] = _at(row, col, idx)
    for sp in VID_SPECIES:
        out[f"VID_{sp}"] = _at(row, f"V_ID.{sp}", idx)
    for sp in VLN_SPECIES:
        out[f"VLN_{sp}"] = _at(row, f"V_LN.{sp}", idx)
    for name in AGG_RULES:
        out[name] = _at(row, name, idx)
    for name in COMPARTMENTS:
        out[name] = _at(row, name, idx)
    return out


def _hill_values(row: pd.Series, idx: int) -> dict[str, float]:
    return {name: _at(row, name, idx) for name in HILL_RULES}


def _at(row: pd.Series, col: str, idx: int) -> float:
    if col not in row.index:
        return float("nan")
    series = row[col]
    if series is None:
        return float("nan")
    try:
        return float(series[idx])
    except (IndexError, TypeError):
        return float("nan")


def _status_ok(df: pd.DataFrame) -> bool:
    return int(df["status"].iloc[0]) == 0


def build_sim_outputs(*, include_treatment: bool = True) -> dict:
    """Run scenarios at median theta; return the `sim_outputs` dict.

    Mirrors the shape test_qualitative_behaviors.py expects from the
    MATLAB helper: nested sections for `base`, `prog_dN`, `tx_dN`, plus
    flat scalars for `vol_cell_mL` and `evolve_success`.
    """
    _require_qsp_sim()
    _, _, param_map = _median_theta()
    D_cell_um = param_map.get("D_cell")
    if D_cell_um is None:
        # D_cell is a fixed model param, not in the priors CSV — read the
        # template default via a throwaway runner.
        from qsp_hpc.cpp.batch_runner import CppBatchRunner

        cfg = _run_cfg()
        probe = CppBatchRunner(
            binary_path=cfg["cpp_binary_path"],
            template_path=cfg["cpp_template_xml"],
            subtree=cfg.get("cpp_subtree", "QSP"),
        )
        D_cell_um = float(probe.template_defaults["D_cell"])
    vol_cell_mL = (4.0 / 3.0) * math.pi * (D_cell_um / 2.0 * 1e-4) ** 3

    out: dict = {"vol_cell_mL": vol_cell_mL}

    # --- Tier 1: baseline snapshot ---
    base_df = _run_scenario(BASELINE_SCENARIO, dt_days=0.5)
    base_ok = _status_ok(base_df)
    out["evolve_success"] = 1 if base_ok else 0
    if base_ok:
        row = base_df.iloc[0]
        time_arr = row["time"]
        idx0 = _time_index(time_arr, at=None)  # last (and typically only) point
        out["base"] = _snapshot_values(row, idx0)
        out["hill"] = _hill_values(row, idx0)

    # --- Tier 2: progression (0..90d) ---
    prog_df = _run_scenario(PROGRESSION_SCENARIO, dt_days=1.0)
    if _status_ok(prog_df):
        row = prog_df.iloc[0]
        time_arr = row["time"]
        for key, at in [
            ("prog_d0", 0.0),
            ("prog_d10", 10.0),
            ("prog_d30", 30.0),
            ("prog_d60", 60.0),
            ("prog_d90", 90.0),
        ]:
            idx = _time_index(time_arr, at)
            out[key] = _snapshot_values(row, idx)
            # Observables (bare repeatedAssignment rule names)
            if key == "prog_d0":
                for obs in TX_OBSERVABLES:
                    out[key][obs] = _at(row, obs, idx)
        # prog.C1_min for monotonicity test
        c1 = row["V_T.C1"]
        out["prog"] = {"C1_min": float(min(c1))}

    # --- Tier 3: GVAX+nivo ---
    if include_treatment:
        tx_df = _run_scenario(TX_SCENARIO, dt_days=1.0)
        if _status_ok(tx_df):
            row = tx_df.iloc[0]
            time_arr = row["time"]
            for key, at in [
                ("tx_d0", 0.0),
                ("tx_d3", 3.0),
                ("tx_d7", 7.0),
                ("tx_d14", 14.0),
                ("tx_d21", 21.0),
            ]:
                idx = _time_index(time_arr, at)
                out[key] = _snapshot_values(row, idx)
                for obs in TX_OBSERVABLES:
                    out[key][obs] = _at(row, obs, idx)
            # Hill function values at treatment endpoints
            out["tx_d0_hill"] = _hill_values(row, _time_index(time_arr, 0.0))
            out["tx_d21_hill"] = _hill_values(row, _time_index(time_arr, 21.0))

    return out


# ===========================================================================
# evolve_to_diagnosis metadata (test_evolve_to_diagnosis.py)
# ===========================================================================


def build_evolve_outputs() -> dict:
    """Mirror test_evolve_to_diagnosis_helper.m's TEST_OUTPUT keys.

    Returns the same scalar keys the MATLAB helper emits:
        D_cell_um, init_V_tumor_mL, init_CD8,
        evolution_success, time_to_diagnosis, V_T_diagnosis_mL,
        diam_diagnosis_cm, CD8_density, TAM_density, M1_M2_ratio,
        C1_density, collagen_diagnosis_mg,
        fallback_success, fallback_diam_cm, fallback_V_T_mL

    Runs the baseline scenario (which bundles evolve_to_diagnosis) via
    a :class:`CppEvolveCache` so the QSTH header carries
    ``t_diagnosis_days`` + ``vt_diameter_cm``. The "fallback" path has
    no C++ analogue (no MATLAB variants); we report the baseline values
    since the default C++ path already reads ``initial_tumour_diameter``
    from the template XML.
    """
    import tempfile

    from qsp_hpc.cpp.evolve_cache import CppEvolveCache, QsthHeader
    from qsp_hpc.cpp.param_xml import ParamXMLRenderer
    from qsp_hpc.cpp.runner import CppRunner
    import yaml

    _require_qsp_sim()
    out: dict = {}
    cfg = _run_cfg()

    # --- Template defaults (D_cell, CD8 density, default_tumor_cells) ---
    from qsp_hpc.cpp.batch_runner import CppBatchRunner

    probe_runner = CppBatchRunner(
        binary_path=cfg["cpp_binary_path"],
        template_path=cfg["cpp_template_xml"],
        subtree=cfg.get("cpp_subtree", "QSP"),
    )
    D_cell_um = float(probe_runner.template_defaults["D_cell"])
    vol_cell_mL = (4.0 / 3.0) * math.pi * (D_cell_um / 2.0 * 1e-4) ** 3

    hs_yaml = yaml.safe_load(Path(cfg["cpp_healthy_state_yaml"]).read_text())
    n_tumor = float(hs_yaml["default_tumor_cells"])
    cd8_density_per_mm3 = float(hs_yaml["cell_densities_per_mm3"]["CD8"])

    init_V_mL = n_tumor * vol_cell_mL
    init_V_mm3 = init_V_mL * 1000.0

    out["D_cell_um"] = D_cell_um
    out["init_V_tumor_mL"] = init_V_mL
    out["init_CD8"] = cd8_density_per_mm3 * init_V_mm3

    # --- Build the evolve blob to read t_diagnosis / vt_diameter ---
    theta_row, names, _ = _median_theta()
    params = {name: val for name, val in zip(names, theta_row[0].tolist())}

    runner = CppRunner(
        binary_path=cfg["cpp_binary_path"],
        template_path=cfg["cpp_template_xml"],
        subtree=cfg.get("cpp_subtree", "QSP"),
        scenario_yaml=_scenario_yaml(BASELINE_SCENARIO),
        drug_metadata_yaml=cfg["cpp_drug_metadata_yaml"],
        healthy_state_yaml=cfg["cpp_healthy_state_yaml"],
    )
    renderer = ParamXMLRenderer(
        template_path=cfg["cpp_template_xml"], subtree=cfg.get("cpp_subtree", "QSP")
    )

    with tempfile.TemporaryDirectory() as td:
        cache = CppEvolveCache(cache_root=Path(td) / "evolve", renderer=renderer, runner=runner)
        state_path, _ = cache.get_or_build(params=params, workdir=Path(td) / "work")
        header = QsthHeader.parse(state_path)

    out["evolution_success"] = 1
    out["time_to_diagnosis"] = header.t_diagnosis_days
    out["diam_diagnosis_cm"] = header.vt_diameter_cm
    out["V_T_diagnosis_mL"] = (math.pi / 6.0) * header.vt_diameter_cm ** 3

    # --- Post-evolve species densities via the baseline scenario ---
    base_df = _run_scenario(BASELINE_SCENARIO, dt_days=0.5)
    row = base_df.iloc[0]
    idx0 = _time_index(row["time"], at=None)
    V_T = _at(row, "V_T", idx0)
    V_T_mm3 = V_T * 1000.0 if V_T > 0 else float("nan")

    def _dens(count: float) -> float:
        if math.isnan(V_T_mm3):
            return float("nan")
        return count / V_T_mm3

    CD8 = _at(row, "V_T.CD8", idx0)
    Treg = _at(row, "V_T.Treg", idx0)
    M1 = _at(row, "V_T.Mac_M1", idx0)
    M2 = _at(row, "V_T.Mac_M2", idx0)
    C1 = _at(row, "V_T.C1", idx0)
    out["C1_diagnosis"] = C1
    out["C1_density"] = _dens(C1)
    out["CD8_diagnosis"] = CD8
    out["CD8_density"] = _dens(CD8)
    out["Treg_diagnosis"] = Treg
    out["Treg_density"] = _dens(Treg)
    out["TAM_diagnosis"] = M1 + M2
    out["TAM_density"] = _dens(M1 + M2)
    out["M1_M2_ratio"] = M1 / max(M2, 1.0)
    out["collagen_diagnosis_mg"] = _at(row, "V_T.collagen", idx0)

    # No C++ analogue for MATLAB-variant fallback; default C++ path reads
    # initial_tumour_diameter from the template, so fallback == baseline.
    out["fallback_success"] = 1
    out["fallback_diam_cm"] = out["diam_diagnosis_cm"]
    out["fallback_V_T_mL"] = out["V_T_diagnosis_mL"]

    return out
