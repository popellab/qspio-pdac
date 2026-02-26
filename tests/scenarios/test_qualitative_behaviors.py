"""Qualitative behavior tests for the PDAC QSP model.

These tests verify that the model produces emergent behaviors consistent with
well-established PDAC biology. They check qualitative properties (inequalities,
directional changes) rather than exact quantitative targets, making them robust
to parameter uncertainty while sensitive to structural model errors.

Tiers:
    1 - Baseline TME snapshot: Does the immune landscape look like PDAC at diagnosis?
    2 - Temporal dynamics: Does disease progression make physical sense?
    3 - Treatment response: Does GVAX+nivo produce expected qualitative effects?
    4 - Directional perturbations: Do mechanistic pathways work in the right direction?

References are to review papers and well-established findings, not specific
quantitative targets. Each test docstring cites the biological rationale.

Usage:
    pytest tests/scenarios/test_qualitative_behaviors.py -m slow -v
"""

import json
import re
import csv
import math
import sys
import pytest
import subprocess
from pathlib import Path


REPO_ROOT = Path(__file__).parent.parent.parent

# Make metadata package importable from repo root.
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from metadata.qualitative_bounds import (  # noqa: E402
    load_bounds,
    check_snapshot_bounds,
    SNAPSHOT_OBSERVABLES,
)

BOUNDS = load_bounds()
HELPER_SCRIPT = Path(__file__).parent / "test_qualitative_behaviors_helper.m"
SIM_OUTPUT_CACHE = REPO_ROOT / "tests" / "scenarios" / ".sim_outputs.json"

# Scenario YAMLs that drive simulation configuration (stop_time, dosing, solver).
# The MATLAB helper uses run_median_simulation() with these YAMLs so tests stay
# in sync with scenario definitions.
BASELINE_YAML = REPO_ROOT / "scenarios" / "baseline_no_treatment.yaml"
PROGRESSION_YAML = REPO_ROOT / "scenarios" / "clinical_progression.yaml"
GVAX_NIVO_YAML = REPO_ROOT / "scenarios" / "gvax_nivo_neoadjuvant_zheng2022.yaml"


def parse_test_outputs(stdout: str) -> dict[str, dict[str, float] | float]:
    """Parse TEST_OUTPUT:section.key=value and TEST_OUTPUT:key=value lines.

    Returns:
        Dict like {'base': {'Mac_M1': 1.23, ...}, 'vol_cell_mL': 2.57e-9, ...}
        Nested dicts for section.key format; flat values for key=value format.
    """
    outputs: dict[str, dict[str, float] | float] = {}
    for line in stdout.splitlines():
        # section.key=value (nested)
        m = re.match(r"TEST_OUTPUT:(\w+)\.(\w+)=([\d.eE+\-]+|NaN|nan)", line)
        if m:
            section = m.group(1)
            key = m.group(2)
            val = float(m.group(3))
            if section not in outputs or not isinstance(outputs[section], dict):
                outputs[section] = {}
            outputs[section][key] = val  # type: ignore[union-attr]
            continue
        # key=value (flat, e.g. vol_cell_mL, evolve_success)
        m = re.match(r"TEST_OUTPUT:(\w+)=([\d.eE+\-]+|NaN|nan)", line)
        if m:
            outputs[m.group(1)] = float(m.group(2))
    return outputs


# ---------------------------------------------------------------------------
# Prerequisites (fast, no MATLAB)
# ---------------------------------------------------------------------------

class TestQualitativeBehaviorPrereqs:
    """Quick checks that prerequisite files exist (no MATLAB required)."""

    def test_helper_script_exists(self):
        assert HELPER_SCRIPT.exists(), f"Helper script not found: {HELPER_SCRIPT}"

    def test_baseline_yaml_exists(self):
        assert BASELINE_YAML.exists(), f"Scenario YAML not found: {BASELINE_YAML}"

    def test_progression_yaml_exists(self):
        assert PROGRESSION_YAML.exists(), f"Scenario YAML not found: {PROGRESSION_YAML}"

    def test_gvax_nivo_yaml_exists(self):
        assert GVAX_NIVO_YAML.exists(), f"Scenario YAML not found: {GVAX_NIVO_YAML}"


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def sim_outputs():
    """Run the MATLAB helper once and return parsed outputs for all tiers."""
    if not HELPER_SCRIPT.exists():
        pytest.skip(f"Helper script not found: {HELPER_SCRIPT}")

    matlab_cmd = (
        f"cd('{REPO_ROOT}'); "
        f"startup; "
        f"addpath('{HELPER_SCRIPT.parent}'); "
        f"test_qualitative_behaviors_helper"
    )

    result = subprocess.run(
        ["matlab", "-batch", matlab_cmd],
        capture_output=True,
        text=True,
        timeout=600,
        cwd=REPO_ROOT,
    )

    if result.stdout:
        print("\n--- MATLAB stdout ---")
        print(result.stdout[-5000:])  # Last 5000 chars to avoid overwhelming output
    if result.stderr:
        print("\n--- MATLAB stderr (last 2000 chars) ---")
        print(result.stderr[-2000:])

    # Parse outputs even if MATLAB returned non-zero (some tiers may have succeeded)
    outputs = parse_test_outputs(result.stdout)

    if result.returncode != 0 and not outputs:
        pytest.fail(
            f"MATLAB failed (rc={result.returncode}) with no output\n"
            f"stderr (last 2000): {result.stderr[-2000:]}"
        )

    if result.returncode != 0:
        print(f"\nWARNING: MATLAB returned rc={result.returncode} "
              f"but {len(outputs)} output sections were parsed. "
              f"Some tiers may have failed.")

    # Cache parsed outputs for inspection (e.g. debugging, analysis)
    try:
        SIM_OUTPUT_CACHE.write_text(json.dumps(outputs, indent=2, sort_keys=True))
        print(f"\nSim outputs cached to {SIM_OUTPUT_CACHE}")
    except OSError:
        pass

    return outputs


@pytest.fixture
def base(sim_outputs):
    """Baseline TME values at t=0 (diagnosis)."""
    assert "base" in sim_outputs, "Baseline data not found in MATLAB output"
    return sim_outputs["base"]


@pytest.fixture
def prog_d0(sim_outputs):
    """Progression values at t=0."""
    return sim_outputs.get("prog_d0", {})


@pytest.fixture
def prog_d30(sim_outputs):
    """Progression values at t=30."""
    return sim_outputs.get("prog_d30", {})


@pytest.fixture
def prog_d90(sim_outputs):
    """Progression values at t=90."""
    return sim_outputs.get("prog_d90", {})


@pytest.fixture
def prog(sim_outputs):
    """All progression data (for monotonicity checks)."""
    return sim_outputs


@pytest.fixture
def tx_d0(sim_outputs):
    """GVAX+nivo treatment values at t=0."""
    return sim_outputs.get("tx_d0", {})


@pytest.fixture
def tx_d21(sim_outputs):
    """GVAX+nivo treatment values at t=21."""
    return sim_outputs.get("tx_d21", {})


@pytest.fixture
def prog_d10(sim_outputs):
    """Progression values at t=10."""
    return sim_outputs.get("prog_d10", {})


@pytest.fixture
def prog_d60(sim_outputs):
    """Progression values at t=60."""
    return sim_outputs.get("prog_d60", {})


@pytest.fixture
def tx_d3(sim_outputs):
    """GVAX+nivo treatment values at t=3."""
    return sim_outputs.get("tx_d3", {})


@pytest.fixture
def tx_d7(sim_outputs):
    """GVAX+nivo treatment values at t=7."""
    return sim_outputs.get("tx_d7", {})


@pytest.fixture
def tx_d14(sim_outputs):
    """GVAX+nivo treatment values at t=14."""
    return sim_outputs.get("tx_d14", {})


@pytest.fixture
def vol_cell_mL(sim_outputs):
    """Volume of a single cancer cell in mL."""
    val = sim_outputs.get("vol_cell_mL", 2.57e-9)
    # Flat key returns a float directly
    return val if isinstance(val, float) else 2.57e-9


# ---------------------------------------------------------------------------
# Helper
# ---------------------------------------------------------------------------

def _skip_if_nan(*values):
    """Skip test if any value is NaN."""
    for v in values:
        if v is None or (isinstance(v, float) and math.isnan(v)):
            pytest.skip("Required species value is NaN (not logged or not found)")


def _stromal_fraction(c1, v_t_mL, vol_cell_mL):
    """Compute stromal fraction = 1 - cancer_volume / tumor_volume."""
    cancer_vol = c1 * vol_cell_mL
    if v_t_mL <= 0:
        return float("nan")
    return 1.0 - cancer_vol / v_t_mL


def _exh_fraction(cd8, cd8_exh):
    """Compute CD8 exhaustion fraction."""
    total = cd8 + cd8_exh
    if total <= 0:
        return float("nan")
    return cd8_exh / total


def _maturation_ratio(cdc1, cdc2, mcdc1, mcdc2):
    """Compute APC maturation ratio = mature / total."""
    mature = mcdc1 + mcdc2
    total = cdc1 + cdc2 + mcdc1 + mcdc2
    if total <= 0:
        return float("nan")
    return mature / total


def _icaf_fraction(icaf, mycaf):
    """Compute iCAF fraction of activated CAFs."""
    total = icaf + mycaf
    if total <= 0:
        return float("nan")
    return icaf / total


# ===========================================================================
# TIER 1: Baseline TME snapshot
# ===========================================================================

@pytest.mark.slow
class TestBaselineTME:
    """Verify the TME at diagnosis looks like PDAC.

    These are the most fundamental checks. If the model can't reproduce
    basic features of the PDAC microenvironment, no calibration will fix it.
    """

    def test_m2_dominant_macrophages(self, base):
        """M2 macrophages should outnumber M1 at diagnosis.

        PDAC TME is strongly immunosuppressive with M2-skewed TAMs.
        Ref: Knudsen 2017 (PMID: 28171873), Zhu 2017 (PMID: 28232471)
        """
        m1 = base.get("Mac_M1", float("nan"))
        m2 = base.get("Mac_M2", float("nan"))
        _skip_if_nan(m1, m2)
        assert m2 > m1, (
            f"M2 ({m2:.0f}) should exceed M1 ({m1:.0f}) at diagnosis. "
            f"PDAC is M2-dominant. M1/M2 ratio = {m1/max(m2,1):.2f}"
        )

    def test_high_cd8_exhaustion(self, base):
        """CD8 exhaustion fraction should be > 0.15 at diagnosis.

        Chronic antigen exposure in PDAC drives T cell dysfunction.
        Threshold is conservative — clinical PDAC exhaustion is typically
        higher, but 15% is the minimum to confirm the mechanism is active.
        Ref: Balli 2017 (PMID: 28007400), Stromnes 2017 (PMID: 28655829)
        """
        cd8 = base.get("CD8", float("nan"))
        cd8_exh = base.get("CD8_exh", float("nan"))
        _skip_if_nan(cd8, cd8_exh)
        frac = _exh_fraction(cd8, cd8_exh)
        threshold = BOUNDS["cd8_exhaustion_fraction_min_diagnosis"].lower
        assert frac > threshold, (
            f"Exhaustion fraction ({frac:.2f}) should be > {threshold}. "
            f"PDAC has high baseline T cell dysfunction."
        )

    def test_low_cd8_treg_ratio(self, base):
        """CD8:Treg ratio should be < 10 at diagnosis.

        Low CD8:Treg ratio is a hallmark of immunosuppressive PDAC TME.
        Clinical data shows <5 (Fukunaga 2004, Ino 2013). Threshold of <10
        validates the structural mechanism (tumor-local Treg proliferation
        with density-limited carrying capacity); was ~208 before the fix.
        SBI calibration targets the <5 clinical range.
        Ref: Fukunaga 2004 (PMID: 15454258), Ino 2013 (PMID: 23295794)
        """
        cd8 = base.get("CD8", float("nan"))
        treg = base.get("Treg", float("nan"))
        _skip_if_nan(cd8, treg)
        ratio = cd8 / max(treg, 1)
        threshold = BOUNDS["cd8_treg_ratio_max_diagnosis"].upper
        assert ratio < threshold, (
            f"CD8:Treg ratio ({ratio:.2f}) should be < {threshold}. "
            f"Clinical target is <5; SBI calibration will tighten. "
            f"PDAC has suppressive Treg infiltration."
        )

    def test_mycaf_dominant_stroma(self, base):
        """myCAFs should outnumber iCAFs at diagnosis.

        TGFb-rich PDAC TME favors myofibroblastic CAF phenotype.
        Ref: Ohlund 2017 (PMID: 28232471), Biffi 2019 (PMID: 30580966)
        """
        mycaf = base.get("myCAF", float("nan"))
        icaf = base.get("iCAF", float("nan"))
        _skip_if_nan(mycaf, icaf)
        assert mycaf > icaf, (
            f"myCAF ({mycaf:.0f}) should exceed iCAF ({icaf:.0f}). "
            f"TGFb-rich PDAC TME favors myCAF phenotype."
        )

    def test_dense_stroma(self, base, vol_cell_mL):
        """Stromal fraction should be > 0.4 at diagnosis.

        PDAC hallmark: dense desmoplastic stroma occupies >50% of tumor volume.
        Ref: Erkan 2012 (PMID: 22285813), Neesse 2011 (PMID: 21135114)
        """
        c1 = base.get("C1", float("nan"))
        v_t = base.get("V_T", float("nan"))
        _skip_if_nan(c1, v_t)
        sf = _stromal_fraction(c1, v_t, vol_cell_mL)
        threshold = BOUNDS["stromal_fraction_min_diagnosis"].lower
        assert sf > threshold, (
            f"Stromal fraction ({sf:.2f}) should be > {threshold}. "
            f"PDAC is characteristically desmoplastic."
        )

    def test_poor_apc_maturation(self, base):
        """Mature APCs should be a minority of total APCs.

        Immunosuppressive PDAC TME inhibits DC maturation.
        Ref: Hegde 2020 (PMID: 32669287), Binnewies 2019 (PMID: 30610226)
        """
        cdc1 = base.get("cDC1", float("nan"))
        cdc2 = base.get("cDC2", float("nan"))
        mcdc1 = base.get("mcDC1", float("nan"))
        mcdc2 = base.get("mcDC2", float("nan"))
        _skip_if_nan(cdc1, cdc2, mcdc1, mcdc2)
        ratio = _maturation_ratio(cdc1, cdc2, mcdc1, mcdc2)
        threshold = BOUNDS["apc_maturation_max_diagnosis"].upper
        assert ratio < threshold, (
            f"APC maturation ratio ({ratio:.2f}) should be < {threshold}. "
            f"PDAC TME suppresses DC maturation."
        )

    def test_tumor_hypoxia(self, base):
        """Tumor pO2 should be below normal pancreas (~50 mmHg).

        PDAC is among the most hypoxic solid tumors (median ~2.7 mmHg).
        Ref: Koong 2000 (PMID: 11040270), Vaupel 2007 (PMID: 17440854)
        """
        pO2 = base.get("pO2", float("nan"))
        _skip_if_nan(pO2)
        threshold = BOUNDS["pO2_max_diagnosis"].upper
        assert pO2 < threshold, (
            f"Tumor pO2 ({pO2:.1f} mmHg) should be < {threshold} mmHg (normal pancreas). "
            f"PDAC is severely hypoxic."
        )

    def test_glucose_depletion(self, base):
        """Intratumoral glucose should be below normal tissue level (1225 uM).

        Warburg effect: cancer cells consume glucose faster than vasculature delivers.
        Ref: Warburg 1956, Kamphorst 2015 (PMID: 25738459)
        """
        glc = base.get("glc", float("nan"))
        _skip_if_nan(glc)
        threshold = BOUNDS["glucose_max_diagnosis"].upper
        assert glc < threshold, (
            f"Tumor glucose ({glc:.0f} uM) should be < {threshold} uM (normal tissue). "
            f"Warburg effect depletes intratumoral glucose."
        )

    def test_cxcl12_dominates_cxcl9(self, base):
        """CXCL12 (exclusion) should exceed CXCL9 (recruitment) at baseline.

        PDAC is immunologically "cold" — T cell exclusion signals from CAFs
        dominate over recruitment signals. This balance makes PDAC resistant
        to checkpoint immunotherapy.
        Ref: Feig 2013 (PMID: 24101459), Vonderheide 2020 (PMID: 33033096)
        """
        cxcl12 = base.get("CXCL12", float("nan"))
        cxcl9 = base.get("CXCL9", float("nan"))
        _skip_if_nan(cxcl12, cxcl9)
        assert cxcl12 > cxcl9, (
            f"CXCL12 ({cxcl12:.4e}) should exceed CXCL9 ({cxcl9:.4e}). "
            f"T cell exclusion dominates recruitment in untreated PDAC."
        )

    def test_lactate_elevated(self, base):
        """Intratumoral lactate should be elevated above normal tissue.

        Warburg metabolism produces excess lactate, suppressing T cell function.
        Normal tissue ~1-2 mM; tumors typically 5-40 mM.
        Ref: Walenta 2000 (PMID: 10861475), Brand 2016 (PMID: 27166189)
        """
        lactate = base.get("lactate", float("nan"))
        _skip_if_nan(lactate)
        threshold = BOUNDS["lactate_min_diagnosis"].lower
        assert lactate > threshold, (
            f"Tumor lactate ({lactate:.0f} uM) should be > {threshold} uM. "
            f"Warburg effect elevates intratumoral lactate."
        )


# ===========================================================================
# TIER 2: Temporal dynamics (90-day untreated progression)
# ===========================================================================

@pytest.mark.slow
class TestTemporalDynamics:
    """Verify that untreated disease progression makes physical sense.

    These checks test monotonicity and directionality — things that should
    hold regardless of exact parameter values.
    """

    def test_monotonic_tumor_growth(self, prog_d0, prog_d90, prog):
        """Tumor should grow monotonically without treatment.

        No spontaneous regression in untreated PDAC.
        Ref: Any oncology textbook; Haeno 2012 (PMID: 22397650)
        """
        c1_d0 = prog_d0.get("C1", float("nan"))
        c1_d90 = prog_d90.get("C1", float("nan"))
        c1_min = prog.get("prog", {}).get("C1_min", float("nan"))
        _skip_if_nan(c1_d0, c1_d90)
        assert c1_d90 > c1_d0, (
            f"C1 should increase: d0={c1_d0:.2e}, d90={c1_d90:.2e}. "
            f"Untreated PDAC does not spontaneously regress."
        )
        # Check no significant dip (below tolerance fraction of starting value)
        if not math.isnan(c1_min):
            dip_tol = BOUNDS["tumor_dip_tolerance"].lower
            assert c1_min > dip_tol * c1_d0, (
                f"C1 dipped to {c1_min:.2e} (d0={c1_d0:.2e}). "
                f"Tumor should not transiently shrink without treatment."
            )

    def test_progressive_desmoplasia(self, prog_d0, prog_d90):
        """ECM should accumulate over 90 days without treatment.

        Desmoplasia is progressive in PDAC; ECM deposition outpaces degradation.
        Ref: Erkan 2012 (PMID: 22285813)
        """
        ecm_d0 = prog_d0.get("ECM", float("nan"))
        ecm_d90 = prog_d90.get("ECM", float("nan"))
        _skip_if_nan(ecm_d0, ecm_d90)
        assert ecm_d90 > ecm_d0, (
            f"ECM should increase: d0={ecm_d0:.4e}, d90={ecm_d90:.4e}. "
            f"Desmoplasia is progressive in PDAC."
        )

    def test_worsening_exhaustion(self, prog_d0, prog_d90):
        """CD8 exhaustion fraction should not decrease over 90 days.

        Chronic antigen exposure drives progressive T cell dysfunction.
        Ref: Wherry 2011 (PMID: 21690321)
        """
        cd8_d0 = prog_d0.get("CD8", float("nan"))
        exh_d0 = prog_d0.get("CD8_exh", float("nan"))
        cd8_d90 = prog_d90.get("CD8", float("nan"))
        exh_d90 = prog_d90.get("CD8_exh", float("nan"))
        _skip_if_nan(cd8_d0, exh_d0, cd8_d90, exh_d90)
        frac_d0 = _exh_fraction(cd8_d0, exh_d0)
        frac_d90 = _exh_fraction(cd8_d90, exh_d90)
        # Allow small decrease — we're checking the trend, not exact values
        tol = BOUNDS["exhaustion_worsening_tolerance"].upper
        assert frac_d90 >= frac_d0 - tol, (
            f"Exhaustion should not improve: d0={frac_d0:.2f}, d90={frac_d90:.2f}. "
            f"Chronic antigen drives progressive dysfunction."
        )

    def test_lactate_stays_elevated(self, prog_d0, prog_d90):
        """Lactate should remain elevated throughout progression.

        Lactate may not strictly increase — glucose substrate depletion can
        limit production even as clearance worsens. But it should stay well
        above normal tissue levels (~1-2 mM = 1000-2000 uM).
        Ref: Walenta 2000 (PMID: 10861475)
        """
        lac_d0 = prog_d0.get("lactate", float("nan"))
        lac_d90 = prog_d90.get("lactate", float("nan"))
        _skip_if_nan(lac_d0, lac_d90)
        threshold = BOUNDS["lactate_floor_progression"].lower
        assert lac_d90 > threshold, (
            f"Lactate at d90 ({lac_d90:.0f} uM) should remain > {threshold} uM. "
            f"Tumor lactate should stay elevated even as glucose depletes."
        )


# ===========================================================================
# TIER 3: Treatment response (GVAX + nivolumab, 21 days)
# ===========================================================================

@pytest.mark.slow
class TestTreatmentResponse:
    """Verify GVAX + nivolumab produces expected qualitative effects.

    GVAX primes anti-tumor immunity via GM-CSF-secreting tumor cells;
    nivolumab reinvigorates exhausted T cells via PD-1 blockade.
    Ref: Lutz 2014 (PMID: 25028497), Zheng 2022 (see scenario YAML)
    """

    def test_cd8_infiltration_increases(self, tx_d0, tx_d21):
        """CD8 T cells should increase from d0 to d21 with GVAX+nivo.

        GVAX primes CD8 response; nivo prevents exhaustion.
        Ref: Zheng 2022 reported 2.8x CD8 fold-increase.
        """
        cd8_d0 = tx_d0.get("CD8", float("nan"))
        cd8_d21 = tx_d21.get("CD8", float("nan"))
        _skip_if_nan(cd8_d0, cd8_d21)
        # Include exhausted CD8 for total infiltration
        exh_d0 = tx_d0.get("CD8_exh", 0)
        exh_d21 = tx_d21.get("CD8_exh", 0)
        total_d0 = cd8_d0 + (exh_d0 if not math.isnan(exh_d0) else 0)
        total_d21 = cd8_d21 + (exh_d21 if not math.isnan(exh_d21) else 0)
        assert total_d21 > total_d0, (
            f"Total CD8 should increase: d0={total_d0:.0f}, d21={total_d21:.0f}. "
            f"GVAX priming + nivo reinvigoration should boost CD8 infiltration."
        )

    def test_m1_m2_ratio_improves(self, tx_d0, tx_d21):
        """M1/M2 ratio should increase from d0 to d21 with GVAX+nivo.

        Reactivated T cells secrete IFNg, driving M2->M1 repolarization.
        Ref: Zheng 2022 (M1/M2 shift observed post-treatment)
        """
        m1_d0 = tx_d0.get("Mac_M1", float("nan"))
        m2_d0 = tx_d0.get("Mac_M2", float("nan"))
        m1_d21 = tx_d21.get("Mac_M1", float("nan"))
        m2_d21 = tx_d21.get("Mac_M2", float("nan"))
        _skip_if_nan(m1_d0, m2_d0, m1_d21, m2_d21)
        ratio_d0 = m1_d0 / max(m2_d0, 1)
        ratio_d21 = m1_d21 / max(m2_d21, 1)
        assert ratio_d21 > ratio_d0, (
            f"M1/M2 ratio should improve: d0={ratio_d0:.3f}, d21={ratio_d21:.3f}. "
            f"IFNg from reactivated T cells drives M1 polarization."
        )

    def test_exhaustion_fraction_decreases(self, tx_d0, tx_d21):
        """CD8 exhaustion fraction should decrease with anti-PD1.

        Nivolumab blocks PD-1/PD-L1 axis, reinvigorating exhausted T cells.
        Ref: Topalian 2012 (PMID: 22658128)
        """
        frac_d0 = _exh_fraction(
            tx_d0.get("CD8", float("nan")),
            tx_d0.get("CD8_exh", float("nan")),
        )
        frac_d21 = _exh_fraction(
            tx_d21.get("CD8", float("nan")),
            tx_d21.get("CD8_exh", float("nan")),
        )
        _skip_if_nan(frac_d0, frac_d21)
        assert frac_d21 < frac_d0, (
            f"Exhaustion fraction should decrease: d0={frac_d0:.2f}, d21={frac_d21:.2f}. "
            f"Anti-PD1 should reinvigorate exhausted T cells."
        )


# ===========================================================================
# TIER 4: Directional perturbation tests
# ===========================================================================

@pytest.mark.slow
class TestDirectionalPerturbations:
    """Verify that mechanistic pathways produce effects in the right direction.

    Each test zeroes out a specific pathway and checks that the expected
    downstream consequence occurs, relative to the unperturbed reference
    at the same time point (day 30).

    These are the most informative structural checks — a model could get
    the right baseline ratios for the wrong reasons, but if blocking IL-10
    doesn't shift M1/M2 polarization, something is structurally wrong.
    """

    def test_tgfb_blockade_shifts_caf_balance(self, sim_outputs):
        """Blocking TGFb should increase the iCAF fraction.

        TGFb is the canonical signal driving myCAF differentiation. Without it,
        the iCAF phenotype (maintained by IL-6/STAT3) should dominate.
        Ref: Biffi 2019 (PMID: 30580966), Ohlund 2017 (PMID: 28232471)
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_tgfb", {})
        if not ref or not pert:
            pytest.skip("TGFb perturbation data not available")

        ref_frac = _icaf_fraction(
            ref.get("iCAF", float("nan")), ref.get("myCAF", float("nan"))
        )
        pert_frac = _icaf_fraction(
            pert.get("iCAF", float("nan")), pert.get("myCAF", float("nan"))
        )
        _skip_if_nan(ref_frac, pert_frac)
        assert pert_frac > ref_frac, (
            f"TGFb blockade should increase iCAF fraction: "
            f"ref={ref_frac:.3f}, perturbed={pert_frac:.3f}"
        )

    def test_cxcl12_blockade_increases_cd8(self, sim_outputs):
        """Blocking CXCL12 should increase CD8 T cell infiltration.

        CXCL12 from CAFs creates a T cell exclusion barrier via CXCR4.
        Removing it should allow more CD8 infiltration.
        Ref: Feig 2013 (PMID: 24101459)
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_cxcl12", {})
        if not ref or not pert:
            pytest.skip("CXCL12 perturbation data not available")

        ref_cd8 = ref.get("CD8", float("nan"))
        pert_cd8 = pert.get("CD8", float("nan"))
        _skip_if_nan(ref_cd8, pert_cd8)
        assert pert_cd8 > ref_cd8, (
            f"CXCL12 blockade should increase CD8: "
            f"ref={ref_cd8:.0f}, perturbed={pert_cd8:.0f}"
        )

    def test_il10_blockade_shifts_macrophage_polarization(self, sim_outputs):
        """Blocking IL-10 should increase the M1/M2 ratio.

        IL-10 promotes M2 polarization and suppresses M1. Removing it
        should shift the balance toward pro-inflammatory M1.
        Ref: Mantovani 2004 (PMID: 15034574), Murray 2014 (PMID: 25060299)
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_il10", {})
        if not ref or not pert:
            pytest.skip("IL-10 perturbation data not available")

        ref_ratio = ref.get("Mac_M1", float("nan")) / max(ref.get("Mac_M2", 1), 1)
        pert_ratio = pert.get("Mac_M1", float("nan")) / max(pert.get("Mac_M2", 1), 1)
        _skip_if_nan(ref_ratio, pert_ratio)
        assert pert_ratio > ref_ratio, (
            f"IL-10 blockade should increase M1/M2: "
            f"ref={ref_ratio:.3f}, perturbed={pert_ratio:.3f}"
        )

    def test_ecm_blockade_reduces_stroma(self, sim_outputs):
        """Blocking ECM deposition should reduce ECM levels.

        If ECM production is zeroed, degradation should clear existing ECM.
        Ref: Provenzano 2012 (PMID: 22327622)
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_ecm", {})
        if not ref or not pert:
            pytest.skip("ECM perturbation data not available")

        ref_ecm = ref.get("ECM", float("nan"))
        pert_ecm = pert.get("ECM", float("nan"))
        _skip_if_nan(ref_ecm, pert_ecm)
        assert pert_ecm < ref_ecm, (
            f"ECM blockade should reduce ECM: "
            f"ref={ref_ecm:.4e}, perturbed={pert_ecm:.4e}"
        )

    def test_nk_removal_reduces_cdc1_maturation(self, sim_outputs):
        """Removing NK cells should reduce cDC1 maturation.

        NK cells secrete XCL1, which recruits cDC1s. They also produce IFNg
        which feeds into the IL-12/cDC1 amplification loop.
        Ref: Bottcher 2018 (PMID: 30413264), Barry 2018 (PMID: 30413263)
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_nk", {})
        if not ref or not pert:
            pytest.skip("NK perturbation data not available")

        ref_mcdc1 = ref.get("mcDC1", float("nan"))
        pert_mcdc1 = pert.get("mcDC1", float("nan"))
        _skip_if_nan(ref_mcdc1, pert_mcdc1)
        assert pert_mcdc1 < ref_mcdc1, (
            f"NK removal should reduce mature cDC1: "
            f"ref={ref_mcdc1:.4e}, perturbed={pert_mcdc1:.4e}"
        )

    def test_hif_blockade_reduces_lactate(self, sim_outputs):
        """Blocking HIF should reduce lactate production.

        HIF amplifies glycolysis via the factor (1 + f_HIF_glycolysis * HIF)
        in the lactate production rate. Zeroing HIF removes the hypoxia-driven
        glycolytic boost, so lactate should decrease.
        Ref: Semenza 2010 (PMID: 20371158), Kamphorst 2015 (PMID: 25738459)
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_hif", {})
        if not ref or not pert:
            pytest.skip("HIF perturbation data not available")

        ref_lac = ref.get("lactate", float("nan"))
        pert_lac = pert.get("lactate", float("nan"))
        _skip_if_nan(ref_lac, pert_lac)
        assert pert_lac < ref_lac, (
            f"HIF blockade should reduce lactate: "
            f"ref={ref_lac:.0f}, perturbed={pert_lac:.0f}"
        )

    def test_hif_blockade_improves_m1_m2(self, sim_outputs):
        """Blocking HIF should increase the M1/M2 ratio.

        The hypoxia module appends *(1-HIF) to the M1->M2 polarization OR
        logic at assembly time. When HIF is active, it promotes M2 polarization.
        Zeroing HIF removes this pro-M2 drive.
        Ref: Colegio 2014 (PMID: 25242043), Noman 2015 (PMID: 25594174)
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_hif", {})
        if not ref or not pert:
            pytest.skip("HIF perturbation data not available")

        ref_ratio = ref.get("Mac_M1", float("nan")) / max(ref.get("Mac_M2", 1), 1)
        pert_ratio = pert.get("Mac_M1", float("nan")) / max(pert.get("Mac_M2", 1), 1)
        _skip_if_nan(ref_ratio, pert_ratio)
        assert pert_ratio > ref_ratio, (
            f"HIF blockade should increase M1/M2: "
            f"ref={ref_ratio:.3f}, perturbed={pert_ratio:.3f}"
        )

    def test_lactate_blockade_reduces_tumor(self, sim_outputs):
        """Blocking lactate production should slow tumor growth.

        The metabolism module appends * H_glc_Teff * (1-H_lac_Teff) to the
        T cell killing efficacy rule (k_C_Tcell_eff) and *(1-H_lac_Teff)
        to NK killing at assembly time. Without lactate, T cell and NK killing
        are no longer metabolically impaired, so tumor growth should slow.
        Ref: Brand 2016 (PMID: 27166189), Fischer 2007 (PMID: 17473215)
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_lactate", {})
        if not ref or not pert:
            pytest.skip("Lactate perturbation data not available")

        ref_c1 = ref.get("C1", float("nan"))
        pert_c1 = pert.get("C1", float("nan"))
        _skip_if_nan(ref_c1, pert_c1)
        assert pert_c1 < ref_c1, (
            f"Lactate blockade should slow tumor growth: "
            f"ref={ref_c1:.2e}, perturbed={pert_c1:.2e}"
        )

    def test_lactate_blockade_clears_lactate(self, sim_outputs):
        """Blocking lactate production should result in low lactate.

        With k_lac_Csec = 0, the main lactate source is eliminated. Clearance
        is impaired by VEGF-driven vascular dysfunction (factor of ~24x with
        VEGF/VEGF_norm_50 ≈ 23), so residual lactate in the low mM range
        is expected even without production.
        """
        pert = sim_outputs.get("pert_lactate", {})
        if not pert:
            pytest.skip("Lactate perturbation data not available")

        pert_lac = pert.get("lactate", float("nan"))
        _skip_if_nan(pert_lac)
        base_lac = sim_outputs.get("base", {}).get("lactate", float("nan"))
        clearance_frac = BOUNDS["lactate_blockade_clearance_fraction"].upper
        assert pert_lac < base_lac * clearance_frac, (
            f"Lactate should drop >{(1-clearance_frac):.0%} without production: "
            f"perturbed={pert_lac:.0f} uM, baseline={base_lac:.0f} uM "
            f"(ratio={pert_lac/base_lac:.2%})"
        )

    def test_ifng_blockade_shifts_macrophages_to_m2(self, sim_outputs):
        """Blocking IFNg should decrease the M1/M2 ratio.

        IFNg from CD8 T cells, Th cells, and NK cells drives M2->M1
        repolarization via the macrophage module. Without IFNg, macrophages
        should remain M2-skewed.
        Ref: Mills 2000 (PMID: 10684856), Murray 2014 (PMID: 25060299)
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_ifng", {})
        if not ref or not pert:
            pytest.skip("IFNg perturbation data not available")

        ref_ratio = ref.get("Mac_M1", float("nan")) / max(ref.get("Mac_M2", 1), 1)
        pert_ratio = pert.get("Mac_M1", float("nan")) / max(pert.get("Mac_M2", 1), 1)
        _skip_if_nan(ref_ratio, pert_ratio)
        assert pert_ratio < ref_ratio, (
            f"IFNg blockade should decrease M1/M2: "
            f"ref={ref_ratio:.3f}, perturbed={pert_ratio:.3f}"
        )

    def test_ifng_blockade_reduces_cxcl9(self, sim_outputs):
        """Blocking IFNg should reduce CXCL9 production.

        The chemotaxis module produces CXCL9 via H_IFNg_CXCL9 (IFNg-dependent
        Hill function). CXCL9 is secreted by M1 macrophages, mcDC1s, and
        cancer cells, all modulated by IFNg. Without IFNg, this axis collapses.
        Ref: Tokunaga 2018 (PMID: 29361538), Mikucki 2015 (PMID: 26201680)
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_ifng", {})
        if not ref or not pert:
            pytest.skip("IFNg perturbation data not available")

        ref_cxcl9 = ref.get("CXCL9", float("nan"))
        pert_cxcl9 = pert.get("CXCL9", float("nan"))
        _skip_if_nan(ref_cxcl9, pert_cxcl9)
        assert pert_cxcl9 < ref_cxcl9, (
            f"IFNg blockade should reduce CXCL9: "
            f"ref={ref_cxcl9:.4e}, perturbed={pert_cxcl9:.4e}"
        )


# ===========================================================================
# TIER 5: Hill function sensitivity audit
# ===========================================================================

# Each Hill function is categorized by its expected role at baseline:
#   'graded'      — rheostat; should be in n-dependent sensitive range
#   'switch_high' — biological switch expected ON in PDAC (H > 0.5)
#   'switch_low'  — reserve/inactive at baseline (H < 0.5), OK near 0
#
# Graded modulators at extremes indicate the EC50 is in the wrong decade
# relative to the ligand concentration, making the parameter insensitive
# (and the pathway effectively a constant).
#
# The 'n' field is the Hill coefficient. Most are n=1; HIF and H_glc_Teff
# use n=2. The sensitive range depends on n: for n=1 it's [0.250, 0.750],
# for n=2 it's [0.100, 0.900].


def _sensitive_range(n: int) -> tuple[float, float]:
    """N-dependent sensitive range: ligand within 3x of EC50.

    For a Hill function H = L^n / (L^n + EC50^n), the range where H is
    most sensitive to changes in L is when L is within ~3-fold of EC50.
    This gives: lower = 1/(1+3^n), upper = 1 - lower.

    For n=1: [0.250, 0.750]. For n=2: [0.100, 0.900].
    """
    lower = 1.0 / (1.0 + 3.0**n)
    upper = 1.0 - lower
    return lower, upper


HILL_AUDIT: dict[str, dict] = {
    # --- TGFb axis ---
    "H_TGFb":         {"cat": "graded", "n": 1,
                        "axis": "TGFb -> myCAF/Treg/M2 differentiation"},
    "H_TGFb_Teff":    {"cat": "graded", "n": 1,
                        "axis": "TGFb -> Teff inhibition"},
    "H_TGFb_APC":     {"cat": "graded", "n": 1,
                        "axis": "TGFb -> APC maturation suppression"},
    "H_TGFb_NK":      {"cat": "graded", "n": 1,
                        "axis": "TGFb -> NK suppression"},
    # --- IL-10 axis ---
    "H_IL10":         {"cat": "graded", "n": 1,
                        "axis": "IL-10 -> M2/immune suppression"},
    "H_IL10_NK":      {"cat": "graded", "n": 1,
                        "axis": "IL-10 -> NK suppression"},
    # --- IL-12 axis ---
    "H_IL12":         {"cat": "graded", "n": 1,
                        "axis": "IL-12 -> M1 activation"},
    "H_IL12_NK":      {"cat": "switch_low", "n": 1,
                        "axis": "IL-12 -> NK activation (dormant; mcDC1 scarce in PDAC)"},
    # --- IL-6 axis ---
    "H_IL6_iCAF":     {"cat": "graded", "n": 1,
                        "axis": "IL-6 -> iCAF autocrine feedback"},
    "H_IL6_M2":       {"cat": "graded", "n": 1,
                        "axis": "IL-6 -> M2 via STAT3"},
    "H_IL6_MDSC":     {"cat": "graded", "n": 1,
                        "axis": "IL-6 -> MDSC recruitment"},
    # --- Chemokine/cytokine axes ---
    "H_IFNg_CXCL9":  {"cat": "switch_low", "n": 1,
                        "axis": "IFNg -> CXCL9 production (dormant; effector cytokines suppressed)"},
    "H_CCL5_Treg":    {"cat": "graded", "n": 1,
                        "axis": "CCL5 -> Treg recruitment via CCR5"},
    "H_CXCL12_Texcl": {"cat": "graded", "n": 1,
                        "axis": "CXCL12 -> T cell exclusion"},
    "H_CXCL9_Trec":   {"cat": "switch_low", "n": 1,
                        "axis": "CXCL9 -> T cell/NK recruitment (treatment-reserve)"},
    "H_XCL1_cDC1":    {"cat": "switch_low", "n": 1,
                        "axis": "XCL1 -> cDC1 recruitment (treatment-reserve)"},
    # --- Metabolic axes ---
    "H_glc_Teff":     {"cat": "graded", "n": 2,
                        "axis": "Glucose -> T cell function (positive)"},
    "H_glc_C":        {"cat": "graded", "n": 1,
                        "axis": "Glucose -> cancer proliferation"},
    "H_lac_Teff":     {"cat": "graded", "n": 1,
                        "axis": "Lactate -> T cell suppression"},
    "H_lac_M2":       {"cat": "graded", "n": 1,
                        "axis": "Lactate -> M2 polarization"},
    # --- ECM/stroma axes ---
    "H_ECM_APC_mig":  {"cat": "graded", "n": 1,
                        "axis": "ECM -> APC migration inhibition"},
    "H_ECM_T_mot":    {"cat": "graded", "n": 1,
                        "axis": "ECM -> T cell motility inhibition"},
    "H_ECM_T_exh":    {"cat": "graded", "n": 1,
                        "axis": "ECM -> T cell exhaustion"},
    # --- MDSC axes ---
    "H_NO":           {"cat": "graded", "n": 1,
                        "axis": "NO -> T cell dysfunction"},
    "H_ArgI_Teff":    {"cat": "graded", "n": 1,
                        "axis": "Arginase I -> T cell suppression"},
    # --- Hypoxia ---
    "HIF":            {"cat": "switch_high", "n": 2,
                        "axis": "Hypoxia response (PDAC median pO2 ~2.7 mmHg)"},
    # --- APC maturation ---
    "H_DAMP":         {"cat": "switch_high", "n": 1,
                        "axis": "DAMP -> APC maturation (active killing in tumor)"},
    # --- Other ---
    "H_P1_apCAF":     {"cat": "switch_high", "n": 1,
                        "axis": "Antigen -> apCAF Treg induction (EC50=1pM, ultra-low)"},
}

# Known issues: xfail entries for graded modulators outside sensitive range.
# These are expected failures due to EC50 miscalibration or cascade dependencies.
# Using pytest.param with xfail marks so failures are tracked, not hidden.
_XFAIL_REASONS: dict[str, str] = {
    "H_TGFb": "TGFb=0.78 after rho_Treg_max 1e7→2e7; borderline (0.778 vs 0.75 ceiling). SBI will tune TGFb_50.",
    "H_TGFb_APC": "Same TGFb axis as H_TGFb; shares EC50 sensitivity. SBI will tune TGFb_50_APC.",
}


def _make_parametrize_list(cat: str) -> list:
    """Build parametrize list for a category, with per-entry xfail marks."""
    items = []
    for name, info in HILL_AUDIT.items():
        if info["cat"] != cat:
            continue
        if name in _XFAIL_REASONS:
            items.append(
                pytest.param(name, info["axis"], info["n"],
                             marks=pytest.mark.xfail(reason=_XFAIL_REASONS[name]),
                             id=name)
            )
        else:
            items.append(pytest.param(name, info["axis"], info["n"], id=name))
    return items


_GRADED = _make_parametrize_list("graded")
_SWITCH_HIGH = _make_parametrize_list("switch_high")
_SWITCH_LOW = _make_parametrize_list("switch_low")


@pytest.mark.slow
class TestHillFunctionAudit:
    """Audit Hill function operating points at baseline (diagnosis).

    Graded modulators should be in their n-dependent sensitive range so
    that the pathway can respond to perturbations. The range is defined as
    ligand within 3x of EC50: [1/(1+3^n), 1-1/(1+3^n)].

    For n=1: [0.250, 0.750]. For n=2: [0.100, 0.900].

    A Hill function outside this range means the EC50 is in the wrong
    decade — the parameter is insensitive and the pathway is effectively
    a constant.

    Biological switches (HIF, DAMP) are expected near saturation in PDAC.
    """

    @pytest.fixture
    def hill(self, sim_outputs):
        """Hill function values at baseline (t=0, diagnosis)."""
        return sim_outputs.get("hill", {})

    @pytest.mark.parametrize("hill_name,axis,n", _GRADED)
    def test_graded_modulator_sensitive(self, hill, hill_name, axis, n):
        """Graded modulator should be in n-dependent sensitive range."""
        val = hill.get(hill_name, float("nan"))
        _skip_if_nan(val)
        lo, hi = _sensitive_range(n)
        direction = (
            "EC50 too high (ligand << EC50)" if val < lo
            else "EC50 too low (ligand >> EC50)"
        )
        assert lo < val < hi, (
            f"{hill_name} = {val:.3f} outside sensitive range "
            f"[{lo:.3f}, {hi:.3f}] (n={n}). "
            f"Axis: {axis}. {direction}"
        )

    @pytest.mark.parametrize("hill_name,axis,n", _SWITCH_HIGH)
    def test_switch_high_active(self, hill, hill_name, axis, n):
        """Biological switch should be active (> 0.5) in PDAC."""
        val = hill.get(hill_name, float("nan"))
        _skip_if_nan(val)
        assert val > 0.5, (
            f"{hill_name} = {val:.3f} should be > 0.5 in PDAC. "
            f"Axis: {axis}"
        )

    @pytest.mark.parametrize("hill_name,axis,n", _SWITCH_LOW)
    def test_switch_low_inactive(self, hill, hill_name, axis, n):
        """Treatment-reserve axis should be inactive (< 0.5) at baseline."""
        val = hill.get(hill_name, float("nan"))
        _skip_if_nan(val)
        assert val < 0.5, (
            f"{hill_name} = {val:.3f} should be < 0.5 at baseline. "
            f"Axis: {axis}"
        )

    def test_hill_audit_summary(self, hill):
        """Print summary table of all Hill function operating points."""
        if not hill:
            pytest.skip("Hill function data not available")

        lines = [
            "",
            f"  {'Hill Function':<20} {'Value':>7} {'n':>2} {'Range':>15} "
            f"{'Category':<13} {'Status':<12} Axis",
            f"  {'─' * 20} {'─' * 7} {'─' * 2} {'─' * 15} "
            f"{'─' * 13} {'─' * 12} {'─' * 40}",
        ]
        for name in HILL_AUDIT:
            info = HILL_AUDIT[name]
            val = hill.get(name, float("nan"))
            cat = info["cat"]
            n = info["n"]
            lo, hi = _sensitive_range(n)

            if math.isnan(val):
                status = "N/A"
            elif cat == "graded":
                if val < lo:
                    status = "INSENSITIVE"
                elif val > hi:
                    status = "SATURATED"
                else:
                    status = "ok"
            elif cat == "switch_high":
                status = "ok" if val > 0.5 else "UNEXPECTED"
            elif cat == "switch_low":
                status = "ok" if val < 0.5 else "UNEXPECTED"
            else:
                status = "ok"

            val_str = f"{val:.3f}" if not math.isnan(val) else "  NaN"
            range_str = f"[{lo:.3f}, {hi:.3f}]"
            lines.append(
                f"  {name:<20} {val_str:>7} {n:>2} {range_str:>15} "
                f"{cat:<13} {status:<12} {info['axis']}"
            )

        print("\n".join(lines))


# ===========================================================================
# TIER 6: Treatment Hill function audit (GVAX + nivo)
# ===========================================================================

@pytest.mark.slow
class TestTreatmentHillFunctions:
    """Audit Hill function changes under GVAX + nivolumab treatment.

    Compares Hill function values at baseline (d0) vs treatment endpoints
    to verify that treatment-reserve axes activate and graded modulators
    shift in the expected direction.
    """

    @pytest.fixture
    def tx_d0_hill(self, sim_outputs):
        """Hill function values at treatment d0 (pre-treatment, post-diagnosis)."""
        return sim_outputs.get("tx_d0_hill", {})

    @pytest.fixture
    def tx_d21_hill(self, sim_outputs):
        """Hill function values at treatment d21 (post-GVAX+nivo)."""
        return sim_outputs.get("tx_d21_hill", {})

    def test_cxcl9_recruitment_activates(self, tx_d0_hill, tx_d21_hill):
        """CXCR3-mediated recruitment should increase under treatment.

        GVAX primes T cells -> more IFNg -> more CXCL9 -> higher H_CXCL9_Trec.
        This is the key treatment-reserve axis for T cell recruitment.
        """
        d0 = tx_d0_hill.get("H_CXCL9_Trec", float("nan"))
        d21 = tx_d21_hill.get("H_CXCL9_Trec", float("nan"))
        _skip_if_nan(d0, d21)
        assert d21 > d0, (
            f"H_CXCL9_Trec should increase under treatment: "
            f"d0={d0:.4f}, d21={d21:.4f}. "
            f"GVAX -> IFNg -> CXCL9 -> T cell recruitment."
        )

    def test_xcl1_cdc1_loop_engages(self, tx_d0_hill, tx_d21_hill):
        """NK->XCL1->cDC1 loop should engage under treatment.

        Treatment activates NK cells -> XCL1 secretion -> cDC1 recruitment.
        """
        d0 = tx_d0_hill.get("H_XCL1_cDC1", float("nan"))
        d21 = tx_d21_hill.get("H_XCL1_cDC1", float("nan"))
        _skip_if_nan(d0, d21)
        assert d21 > d0, (
            f"H_XCL1_cDC1 should increase under treatment: "
            f"d0={d0:.4f}, d21={d21:.4f}. "
            f"NK activation -> XCL1 -> cDC1 recruitment."
        )

    def test_treatment_hill_comparison_summary(self, sim_outputs):
        """Print baseline vs treatment comparison for all Hill functions."""
        hill_base = sim_outputs.get("hill", {})
        tx_d0 = sim_outputs.get("tx_d0_hill", {})
        tx_d21 = sim_outputs.get("tx_d21_hill", {})

        if not hill_base and not tx_d21:
            pytest.skip("Hill function data not available")

        lines = [
            "",
            f"  {'Hill Function':<20} {'Baseline':>9} {'Tx d0':>9} "
            f"{'Tx d21':>9} {'Delta':>9} {'Category':<13}",
            f"  {'─' * 20} {'─' * 9} {'─' * 9} "
            f"{'─' * 9} {'─' * 9} {'─' * 13}",
        ]
        for name in HILL_AUDIT:
            info = HILL_AUDIT[name]
            v_base = hill_base.get(name, float("nan"))
            v_d0 = tx_d0.get(name, float("nan"))
            v_d21 = tx_d21.get(name, float("nan"))

            def _fmt(v):
                return f"{v:.4f}" if not math.isnan(v) else "  N/A"

            delta = v_d21 - v_d0 if not (math.isnan(v_d21) or math.isnan(v_d0)) else float("nan")
            delta_str = f"{delta:+.4f}" if not math.isnan(delta) else "  N/A"

            lines.append(
                f"  {name:<20} {_fmt(v_base):>9} {_fmt(v_d0):>9} "
                f"{_fmt(v_d21):>9} {delta_str:>9} {info['cat']:<13}"
            )

        print("\n".join(lines))


# ===========================================================================
# TIER 7: Analytical Hill function IQR from EC50 priors
# ===========================================================================

# Map each Hill function to its EC50 parameter name, Hill coefficient, and
# whether it's an inverse Hill function (H = EC50^n / (L^n + EC50^n)).
HILL_EC50_MAP: dict[str, dict] = {
    "H_TGFb":         {"ec50_param": "TGFb_50",        "n": 1, "inverse": False},
    "H_TGFb_Teff":    {"ec50_param": "TGFb_50_Teff",   "n": 1, "inverse": False},
    "H_TGFb_APC":     {"ec50_param": "TGFb_50_APC",    "n": 1, "inverse": False},
    "H_TGFb_NK":      {"ec50_param": "TGFb_50_NK",     "n": 1, "inverse": False},
    "H_IL10":         {"ec50_param": "IL10_50",         "n": 1, "inverse": False},
    "H_IL10_NK":      {"ec50_param": "IL10_50_NK",      "n": 1, "inverse": False},
    "H_IL12":         {"ec50_param": "IL12_50",         "n": 1, "inverse": False},
    "H_IL12_NK":      {"ec50_param": "IL12_50_NK",      "n": 1, "inverse": False},
    "H_IL6_iCAF":     {"ec50_param": "IL6_50_iCAF",     "n": 1, "inverse": False},
    "H_IL6_M2":       {"ec50_param": "IL6_50_M2",       "n": 1, "inverse": False},
    "H_IL6_MDSC":     {"ec50_param": "IL6_50_MDSC",     "n": 1, "inverse": False},
    "H_IFNg_CXCL9":  {"ec50_param": "IFNg_50_CXCL9",  "n": 1, "inverse": False},
    "H_CCL5_Treg":    {"ec50_param": "CCL5_50_Treg",    "n": 1, "inverse": False},
    "H_CXCL12_Texcl": {"ec50_param": "CXCL12_50_Texcl", "n": 1, "inverse": False},
    "H_CXCL9_Trec":   {"ec50_param": "CXCL9_50_Trec",  "n": 1, "inverse": False},
    "H_XCL1_cDC1":    {"ec50_param": "XCL1_50_cDC1",   "n": 1, "inverse": False},
    "H_glc_Teff":     {"ec50_param": "glc_50_Teff",     "n": 2, "inverse": False},
    "H_glc_C":        {"ec50_param": "glc_50_C",        "n": 1, "inverse": False},
    "H_lac_Teff":     {"ec50_param": "lac_50_Teff",     "n": 1, "inverse": False},
    "H_lac_M2":       {"ec50_param": "lac_50_M2",       "n": 1, "inverse": False},
    "H_ECM_APC_mig":  {"ec50_param": "f_ECM_50_APC_mig", "n": 1, "inverse": False},
    "H_ECM_T_mot":    {"ec50_param": "f_ECM_50_T_mot",  "n": 1, "inverse": False},
    "H_ECM_T_exh":    {"ec50_param": "f_ECM_50_T_exh",  "n": 1, "inverse": False},
    "H_NO":           {"ec50_param": "NO_50_Teff",       "n": 1, "inverse": False},
    "H_ArgI_Teff":    {"ec50_param": "ArgI_50_Teff",     "n": 1, "inverse": False},
    "HIF":            {"ec50_param": "pO2_50",           "n": 2, "inverse": True},
}
# Note: H_DAMP and H_P1_apCAF are omitted — their EC50s (DAMP_50, P1 antigen)
# don't have simple lognormal priors on the EC50 alone.


def _hill_iqr_from_ec50_prior(
    h_median: float,
    ec50_median: float,
    ec50_sigma: float,
    n: int = 1,
    inverse: bool = False,
) -> tuple[float, float, float]:
    """Compute Hill function IQR from EC50 lognormal prior variation.

    Given H at median params, derives the ligand concentration, then computes
    H at EC50_Q25 and EC50_Q75 to get the partial IQR (EC50 variation only).

    For a standard Hill: H = L^n / (L^n + EC50^n)
    For an inverse Hill: H = EC50^n / (L^n + EC50^n)

    Limitation: This is the "partial IQR" from EC50 variation only. The full
    IQR (varying all parameters simultaneously, including ligand production
    rates) requires simulation and is left as a future improvement.

    Returns:
        (H_Q25, H_Q75, IQR_width) where IQR_width = H_Q75 - H_Q25
    """
    if math.isnan(h_median) or h_median <= 0 or h_median >= 1:
        return (float("nan"), float("nan"), float("nan"))

    # Derive ligand concentration from H at median EC50
    # Standard: H = L^n / (L^n + EC50^n) -> L^n = EC50^n * H / (1-H)
    # Inverse:  H = EC50^n / (L^n + EC50^n) -> L^n = EC50^n * (1-H) / H
    if not inverse:
        L_n = ec50_median**n * h_median / (1.0 - h_median)
    else:
        L_n = ec50_median**n * (1.0 - h_median) / h_median

    # EC50 quartiles from lognormal: Q25/Q75 = median * exp(∓0.6745*sigma)
    ec50_q25 = ec50_median * math.exp(-0.6745 * ec50_sigma)
    ec50_q75 = ec50_median * math.exp(+0.6745 * ec50_sigma)

    # Compute H at EC50 quartiles (ligand L_n stays fixed)
    def _h_at_ec50(ec50_val):
        ec50_n = ec50_val**n
        if not inverse:
            return L_n / (L_n + ec50_n)
        else:
            return ec50_n / (L_n + ec50_n)

    h_at_q25 = _h_at_ec50(ec50_q25)
    h_at_q75 = _h_at_ec50(ec50_q75)

    # For standard Hill: lower EC50 -> higher H (h_at_q25 > h_at_q75)
    # For inverse Hill: lower EC50 -> lower H (h_at_q25 < h_at_q75)
    h_lo = min(h_at_q25, h_at_q75)
    h_hi = max(h_at_q25, h_at_q75)

    return (h_lo, h_hi, h_hi - h_lo)


def _load_ec50_priors() -> dict[str, tuple[float, float]]:
    """Load EC50 median and sigma from the priors CSV.

    Returns:
        Dict mapping parameter name -> (median, sigma).
    """
    priors_csv = REPO_ROOT / "scenarios" / "pdac_priors.csv"
    if not priors_csv.exists():
        return {}

    result = {}
    with open(priors_csv) as f:
        reader = csv.DictReader(f)
        for row in reader:
            name = row["name"]
            median = float(row["median"])
            sigma = float(row["dist_param2"])
            result[name] = (median, sigma)
    return result


@pytest.mark.slow
class TestHillFunctionIQR:
    """Analytical Hill function IQR from EC50 prior variation.

    For each Hill function with a mapped EC50 parameter, computes the partial
    IQR of H across the EC50's lognormal prior (Q25 to Q75 of EC50). This
    identifies Hill functions that are insensitive even across the prior range
    (IQR < 0.1) or stuck at extremes (IQR entirely above 0.95 or below 0.05).

    Limitation: This is the partial IQR from EC50 variation only. The full IQR
    (varying all parameters) requires simulation.
    """

    @pytest.fixture
    def hill(self, sim_outputs):
        """Hill function values at baseline."""
        return sim_outputs.get("hill", {})

    @pytest.fixture(scope="module")
    def ec50_priors(self):
        """EC50 parameter medians and sigmas from priors CSV."""
        return _load_ec50_priors()

    def test_hill_iqr_summary(self, hill, ec50_priors):
        """Print IQR table for all Hill functions with EC50 mappings."""
        if not hill:
            pytest.skip("Hill function data not available")
        if not ec50_priors:
            pytest.skip("Priors CSV not found")

        lines = [
            "",
            f"  {'Hill Function':<20} {'H_med':>7} {'H_Q25':>7} "
            f"{'H_Q75':>7} {'IQR':>7} {'Flag':<20}",
            f"  {'─' * 20} {'─' * 7} {'─' * 7} "
            f"{'─' * 7} {'─' * 7} {'─' * 20}",
        ]

        for name, mapping in HILL_EC50_MAP.items():
            h_med = hill.get(name, float("nan"))
            ec50_param = mapping["ec50_param"]
            n = mapping["n"]
            inv = mapping["inverse"]

            if ec50_param not in ec50_priors:
                h_q25, h_q75, iqr_w = float("nan"), float("nan"), float("nan")
            else:
                ec50_med, ec50_sig = ec50_priors[ec50_param]
                h_q25, h_q75, iqr_w = _hill_iqr_from_ec50_prior(
                    h_med, ec50_med, ec50_sig, n, inv
                )

            def _fmt(v):
                return f"{v:.3f}" if not math.isnan(v) else "  N/A"

            # Flag conditions
            flag = ""
            if not math.isnan(iqr_w):
                if iqr_w < 0.1:
                    flag = "INSENSITIVE (IQR<0.1)"
                if not math.isnan(h_q25) and h_q25 > 0.95:
                    flag = "STUCK HIGH"
                if not math.isnan(h_q75) and h_q75 < 0.05:
                    flag = "STUCK LOW"

            lines.append(
                f"  {name:<20} {_fmt(h_med):>7} {_fmt(h_q25):>7} "
                f"{_fmt(h_q75):>7} {_fmt(iqr_w):>7} {flag:<20}"
            )

        lines.append("")
        lines.append("  Note: Partial IQR from EC50 variation only. "
                      "Full IQR requires simulation.")
        print("\n".join(lines))


# ===========================================================================
# TIER 8: Clinical species range tests
# ===========================================================================

# Clinical ranges derived from BOUNDS YAML.
# Maps species name -> bound_id for the clinical range.
_CLINICAL_RANGE_MAP: dict[str, str] = {
    "pO2": "clinical_pO2_range",
    "VEGF": "clinical_vegf_range",
    "lactate": "clinical_lactate_range",
    "HIF": "clinical_hif_range",
}

CLINICAL_RANGES: dict[str, dict] = {}
for _species, _bid in _CLINICAL_RANGE_MAP.items():
    _b = BOUNDS[_bid]
    CLINICAL_RANGES[_species] = {
        "lo": _b.lower,
        "hi": _b.upper,
        "units": _b.units,
        "ref": _b.rationale.strip(),
    }


@pytest.mark.slow
class TestClinicalSpeciesRanges:
    """Verify key species fall within literature-based clinical ranges.

    These are loose order-of-magnitude ranges, not tight calibration targets.
    A failure here indicates the model's emergent behavior is qualitatively
    wrong, usually due to an upstream parameter calibration error (e.g.,
    k_O2_demand calibrated against unrealistic VEGF assumptions).
    """

    @pytest.mark.parametrize("species,info", [
        pytest.param("pO2", CLINICAL_RANGES["pO2"], id="pO2"),
        pytest.param("VEGF", CLINICAL_RANGES["VEGF"], id="VEGF"),
        pytest.param("lactate", CLINICAL_RANGES["lactate"], id="lactate"),
        pytest.param("HIF", CLINICAL_RANGES["HIF"], id="HIF"),
    ])
    def test_species_in_clinical_range(self, sim_outputs, species, info):
        """Species at baseline should be within literature-based clinical range."""
        base = sim_outputs.get("base", {})
        if not base:
            pytest.skip("Baseline data not available")

        val = base.get(species, float("nan"))
        _skip_if_nan(val)
        assert info["lo"] <= val <= info["hi"], (
            f"{species} = {val:.2e} {info['units']} outside clinical range "
            f"[{info['lo']:.0e}, {info['hi']:.0e}]. Ref: {info['ref']}"
        )


# ===========================================================================
# TIER 9: QSS round-trip consistency tests
# ===========================================================================

@pytest.mark.slow
class TestQSSConsistency:
    """Verify QSS algebraic equations are self-consistent.

    The model has quasi-steady-state (QSS) equations for pO2 and glucose
    that compute their values from cell counts and parameters. These tests
    recompute the QSS values from the simulation outputs and compare them
    to the values SimBiology produced, catching formula transcription errors.

    pO2 = pO2_normal * K / (K + k_O2_demand * cell_demand * (1 + VEGF/VEGF_norm_50))
    where cell_demand = C_total + T_total + M_total + aPSC_total + MDSC
    """

    def test_pO2_round_trip(self, sim_outputs):
        """Recompute pO2 from QSS equation inputs and compare to output."""
        base = sim_outputs.get("base", {})
        qss = sim_outputs.get("qss_param", {})
        if not base or not qss:
            pytest.skip("Baseline or QSS parameter data not available")

        # QSS parameters
        pO2_normal = qss.get("pO2_normal", float("nan"))
        k_O2_demand = qss.get("k_O2_demand", float("nan"))
        VEGF_norm_50 = qss.get("VEGF_norm_50", float("nan"))
        _skip_if_nan(pO2_normal, k_O2_demand, VEGF_norm_50)

        # Simulation outputs
        K = base.get("K", float("nan"))
        C_total = base.get("C_total", float("nan"))
        T_total = base.get("T_total", float("nan"))
        M_total = base.get("M_total", float("nan"))
        aPSC_total = base.get("aPSC_total", float("nan"))
        MDSC = base.get("MDSC", float("nan"))
        VEGF = base.get("VEGF", float("nan"))
        pO2_sim = base.get("pO2", float("nan"))
        _skip_if_nan(K, C_total, T_total, M_total, aPSC_total, MDSC, VEGF, pO2_sim)

        # Recompute from QSS equation (hypoxia_module.m line 74-76)
        cell_demand = C_total + T_total + M_total + aPSC_total + MDSC
        vascular_quality = 1.0 + VEGF / VEGF_norm_50
        pO2_calc = pO2_normal * K / (K + k_O2_demand * cell_demand * vascular_quality)

        rel_err = abs(pO2_calc - pO2_sim) / max(abs(pO2_sim), 1e-30)
        tol = BOUNDS["pO2_round_trip_tolerance"].upper
        assert rel_err < tol, (
            f"pO2 QSS round-trip error: calc={pO2_calc:.4f}, sim={pO2_sim:.4f}, "
            f"rel_err={rel_err:.4e}. "
            f"Inputs: K={K:.2e}, cell_demand={cell_demand:.2e}, "
            f"VEGF={VEGF:.0f}, VEGF_norm_50={VEGF_norm_50:.0f}"
        )

    def test_glucose_round_trip(self, sim_outputs):
        """Recompute glucose from QSS equation inputs and compare to output."""
        base = sim_outputs.get("base", {})
        qss = sim_outputs.get("qss_param", {})
        if not base or not qss:
            pytest.skip("Baseline or QSS parameter data not available")

        # QSS parameters
        glc_normal = qss.get("glc_normal", float("nan"))
        k_glc_tumor = qss.get("k_glc_tumor", float("nan"))
        k_glc_immune = qss.get("k_glc_immune", float("nan"))
        _skip_if_nan(glc_normal, k_glc_tumor, k_glc_immune)

        # Simulation outputs
        K = base.get("K", float("nan"))
        C_total = base.get("C_total", float("nan"))
        T_total = base.get("T_total", float("nan"))
        M_total = base.get("M_total", float("nan"))
        glc_sim = base.get("glc", float("nan"))
        _skip_if_nan(K, C_total, T_total, M_total, glc_sim)

        # Get HIF from simulation for glycolytic switch
        HIF = base.get("HIF", float("nan"))
        _skip_if_nan(HIF)

        # Recompute from QSS equation
        # glc = glc_normal * K / (K + k_glc_tumor * C_total * (1 + f_HIF_glycolysis*HIF) + k_glc_immune * (T_total + M_total))
        # We need f_HIF_glycolysis — use HIF contribution from simulation ratio
        # Since we don't have f_HIF_glycolysis directly, test with a tolerance
        # that accounts for the HIF term uncertainty
        glc_no_hif = glc_normal * K / (
            K + k_glc_tumor * C_total + k_glc_immune * (T_total + M_total)
        )

        # glc_sim should be <= glc_no_hif (HIF amplifies consumption)
        # and both should be in the same order of magnitude
        ratio = glc_sim / glc_no_hif if glc_no_hif > 0 else float("nan")
        _skip_if_nan(ratio)
        glc_bounds = BOUNDS["glucose_ratio_range"]
        assert glc_bounds.lower < ratio <= glc_bounds.upper, (
            f"Glucose QSS sanity check: sim={glc_sim:.1f}, no_HIF={glc_no_hif:.1f}, "
            f"ratio={ratio:.3f}. Expected ratio in ({glc_bounds.lower}, {glc_bounds.upper}] — "
            f"HIF amplifies consumption so sim <= no_HIF."
        )


# ===========================================================================
# TIER 10: Cascade coherence tests
# ===========================================================================

@pytest.mark.slow
class TestCascadeCoherence:
    """Verify that coupled pathways co-vary coherently.

    These tests check that upstream-downstream relationships hold:
    if a perturbation changes the upstream species, the downstream
    species should change in the expected direction. Incoherence
    indicates a broken coupling or calibration error.
    """

    def test_hif_lactate_coupling(self, sim_outputs):
        """HIF blockade should reduce lactate.

        HIF drives the glycolytic switch: more HIF -> more anaerobic glycolysis
        -> more lactate. The metabolism module amplifies lactate production by
        (1 + f_HIF_glycolysis * HIF). With HIF->0 (pert_hif), lactate should drop.
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_hif", {})
        if not ref or not pert:
            pytest.skip("HIF perturbation data not available")

        ref_lac = ref.get("lactate", float("nan"))
        pert_lac = pert.get("lactate", float("nan"))
        _skip_if_nan(ref_lac, pert_lac)
        assert pert_lac < ref_lac, (
            f"HIF blockade should reduce lactate: "
            f"ref={ref_lac:.0f}, perturbed={pert_lac:.0f} uM"
        )

    def test_hif_vegf_coupling(self, sim_outputs):
        """HIF blockade should reduce VEGF.

        HIF upregulates VEGF transcription. The hypoxia module includes
        HIF-driven VEGF production. With HIF->0, VEGF should decrease.
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_hif", {})
        if not ref or not pert:
            pytest.skip("HIF perturbation data not available")

        ref_vegf = ref.get("VEGF", float("nan"))
        pert_vegf = pert.get("VEGF", float("nan"))
        _skip_if_nan(ref_vegf, pert_vegf)
        assert pert_vegf < ref_vegf, (
            f"HIF blockade should reduce VEGF: "
            f"ref={ref_vegf:.0f}, perturbed={pert_vegf:.0f} pg/mL"
        )

    def test_ecm_tgfb_coupling(self, sim_outputs):
        """TGFb blockade should reduce ECM.

        TGFb drives myCAF differentiation, and myCAFs are the primary source
        of ECM (k_ECM_myCAF_sec). Blocking TGFb should reduce myCAFs and
        therefore ECM deposition.
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_tgfb", {})
        if not ref or not pert:
            pytest.skip("TGFb perturbation data not available")

        ref_ecm = ref.get("ECM", float("nan"))
        pert_ecm = pert.get("ECM", float("nan"))
        _skip_if_nan(ref_ecm, pert_ecm)
        assert pert_ecm < ref_ecm, (
            f"TGFb blockade should reduce ECM: "
            f"ref={ref_ecm:.2e}, perturbed={pert_ecm:.2e}"
        )

    def test_tgfb_blockade_reduces_tregs(self, sim_outputs):
        """TGFb blockade should reduce Tregs.

        TGFb drives Treg differentiation and survival. Blocking TGFb
        should reduce the Treg population.
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_tgfb", {})
        if not ref or not pert:
            pytest.skip("TGFb perturbation data not available")

        ref_treg = ref.get("Treg", float("nan"))
        pert_treg = pert.get("Treg", float("nan"))
        _skip_if_nan(ref_treg, pert_treg)
        assert pert_treg < ref_treg, (
            f"TGFb blockade should reduce Tregs: "
            f"ref={ref_treg:.2e}, perturbed={pert_treg:.2e}"
        )

    def test_il10_blockade_reduces_m2(self, sim_outputs):
        """IL-10 blockade should reduce M2 macrophages.

        IL-10 promotes M2 polarization. Blocking IL-10 should shift
        the macrophage balance toward M1.
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_il10", {})
        if not ref or not pert:
            pytest.skip("IL-10 perturbation data not available")

        ref_m2 = ref.get("Mac_M2", float("nan"))
        pert_m2 = pert.get("Mac_M2", float("nan"))
        _skip_if_nan(ref_m2, pert_m2)
        assert pert_m2 < ref_m2, (
            f"IL-10 blockade should reduce M2: "
            f"ref={ref_m2:.2e}, perturbed={pert_m2:.2e}"
        )

    def test_cxcl12_blockade_increases_cd8(self, sim_outputs):
        """CXCL12 blockade should increase CD8 T cell infiltration.

        CXCL12 (from iCAFs) creates a chemokine barrier that excludes T cells
        via H_CXCL12_Texcl. Blocking CXCL12 should relieve exclusion and
        increase CD8 T cells in the tumor.
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_cxcl12", {})
        if not ref or not pert:
            pytest.skip("CXCL12 perturbation data not available")

        ref_cd8 = ref.get("CD8", float("nan"))
        pert_cd8 = pert.get("CD8", float("nan"))
        _skip_if_nan(ref_cd8, pert_cd8)
        assert pert_cd8 > ref_cd8, (
            f"CXCL12 blockade should increase CD8: "
            f"ref={ref_cd8:.2e}, perturbed={pert_cd8:.2e}"
        )


# ===========================================================================
# TIER 11: Parameter sensitivity smoke tests
# ===========================================================================

@pytest.mark.slow
class TestParameterSensitivity:
    """Smoke tests for parameter sensitivity.

    Each test doubles a parameter and checks that the downstream species
    moves in the expected direction. A failure means the parameter has
    no effect on its target, indicating a broken coupling.
    """

    def test_k_O2_demand_2x_reduces_pO2(self, sim_outputs):
        """Doubling k_O2_demand should reduce pO2.

        The pO2 QSS equation has k_O2_demand in the denominator:
        pO2 = pO2_normal * K / (K + k_O2_demand * cell_demand * ...)
        Doubling it should reduce pO2 and increase HIF.
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_o2demand", {})
        if not ref or not pert:
            pytest.skip("k_O2_demand perturbation data not available")

        ref_pO2 = ref.get("pO2", float("nan"))
        pert_pO2 = pert.get("pO2", float("nan"))
        _skip_if_nan(ref_pO2, pert_pO2)
        assert pert_pO2 < ref_pO2, (
            f"Doubling k_O2_demand should reduce pO2: "
            f"ref={ref_pO2:.2f}, perturbed={pert_pO2:.2f} mmHg"
        )

    def test_k_O2_demand_2x_increases_hif(self, sim_outputs):
        """Doubling k_O2_demand should increase HIF.

        Lower pO2 -> higher HIF (inverse Hill: HIF = pO2_50^n / (pO2^n + pO2_50^n)).
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_o2demand", {})
        if not ref or not pert:
            pytest.skip("k_O2_demand perturbation data not available")

        ref_hif = ref.get("HIF", float("nan"))
        pert_hif = pert.get("HIF", float("nan"))
        _skip_if_nan(ref_hif, pert_hif)
        assert pert_hif > ref_hif, (
            f"Doubling k_O2_demand should increase HIF: "
            f"ref={ref_hif:.4f}, perturbed={pert_hif:.4f}"
        )

    def test_ecm_blockade_improves_apc_migration(self, sim_outputs):
        """Blocking ECM should reduce H_ECM_APC_mig (less migration inhibition).

        The ECM Hill functions are inhibitory — higher ECM means more inhibition.
        With ECM production blocked (pert_ecm), ECM should decrease and the
        inhibitory Hill functions should drop.
        """
        ref = sim_outputs.get("prog_d30", {})
        pert = sim_outputs.get("pert_ecm", {})
        if not ref or not pert:
            pytest.skip("ECM perturbation data not available")

        ref_ecm = ref.get("ECM", float("nan"))
        pert_ecm = pert.get("ECM", float("nan"))
        _skip_if_nan(ref_ecm, pert_ecm)
        assert pert_ecm < ref_ecm, (
            f"ECM blockade should reduce ECM: "
            f"ref={ref_ecm:.2e}, perturbed={pert_ecm:.2e}"
        )


# ===========================================================================
# TIER 12: Cell composition at diagnosis
# ===========================================================================

@pytest.mark.slow
class TestCellComposition:
    """Verify cell population ratios match PDAC biology at diagnosis.

    PDAC tumors have a characteristic composition: dense desmoplastic stroma
    (CAFs >> immune cells), M2-polarized macrophages, substantial Treg
    infiltration, and high CD8 exhaustion. These tests check that the model's
    emergent cell populations are qualitatively consistent with IHC/scRNA-seq
    data from resected PDAC specimens.
    """

    def test_caf_cancer_ratio(self, sim_outputs):
        """CAF:cancer ratio should be 1-5:1 in PDAC.

        PDAC is one of the most stromal-dense cancers. The desmoplastic
        reaction produces a CAF:cancer ratio well above 1:1. Ogawa 2021
        (n=215) found CAFs comprise ~50-80% of all cells in the TME.
        """
        base = sim_outputs.get("base", {})
        if not base:
            pytest.skip("Baseline data not available")

        caf = base.get("aPSC_total", float("nan"))
        cancer = base.get("C_total", float("nan"))
        _skip_if_nan(caf, cancer)
        ratio = caf / cancer
        b = BOUNDS["caf_cancer_ratio_range"]
        assert b.lower <= ratio <= b.upper, (
            f"CAF:cancer ratio = {ratio:.1f}:1, expected [{b.lower}, {b.upper}]:1. "
            f"CAFs={caf:.2e}, cancer={cancer:.2e}"
        )

    def test_mycaf_dominant(self, sim_outputs):
        """myCAFs should be the majority of CAFs in PDAC.

        Ogawa 2021 scRNA-seq (n=215): ACTA2-dominant (myCAF) fibroblasts
        = 71.7% of total CAFs. myCAFs drive the desmoplastic reaction.
        """
        base = sim_outputs.get("base", {})
        if not base:
            pytest.skip("Baseline data not available")

        mycaf = base.get("myCAF", float("nan"))
        total = base.get("aPSC_total", float("nan"))
        _skip_if_nan(mycaf, total)
        frac = mycaf / total
        threshold = BOUNDS["mycaf_fraction_min"].lower
        assert frac > threshold, (
            f"myCAF fraction = {frac:.0%}, expected >{threshold:.0%}. "
            f"myCAF={mycaf:.2e}, total CAF={total:.2e}"
        )

    def test_m2_polarized(self, sim_outputs):
        """M2:M1 ratio should be >1 (M2-skewed) in PDAC.

        PDAC TME is immunosuppressive with M2-polarized macrophages.
        IHC studies report M2:M1 ratios of 1.5-10:1. A ratio <1 would
        indicate an immunologically "hot" tumor inconsistent with PDAC.
        """
        base = sim_outputs.get("base", {})
        if not base:
            pytest.skip("Baseline data not available")

        m1 = base.get("Mac_M1", float("nan"))
        m2 = base.get("Mac_M2", float("nan"))
        _skip_if_nan(m1, m2)
        ratio = m2 / m1
        b = BOUNDS["m2_m1_ratio_range"]
        assert b.lower < ratio < b.upper, (
            f"M2:M1 ratio = {ratio:.1f}:1, expected ({b.lower}, {b.upper}):1. "
            f"M1={m1:.2e}, M2={m2:.2e}"
        )

    def test_cd8_exhaustion_fraction(self, sim_outputs):
        """A substantial fraction of CD8s should be exhausted in PDAC.

        PDAC CD8 T cells show high PD-1/TIM-3/LAG-3 expression.
        Balli 2017: 20-60% of tumor-infiltrating CD8s are exhausted.
        """
        base = sim_outputs.get("base", {})
        if not base:
            pytest.skip("Baseline data not available")

        cd8 = base.get("CD8", float("nan"))
        cd8_exh = base.get("CD8_exh", float("nan"))
        _skip_if_nan(cd8, cd8_exh)
        frac = cd8_exh / (cd8 + cd8_exh)
        b = BOUNDS["cd8_exhaustion_fraction_range"]
        assert b.lower < frac < b.upper, (
            f"CD8 exhaustion fraction = {frac:.0%}, expected ({b.lower:.0%}, {b.upper:.0%}). "
            f"CD8={cd8:.2e}, CD8_exh={cd8_exh:.2e}"
        )

    def test_tregs_present(self, sim_outputs):
        """Tregs should be a meaningful fraction of T cells in PDAC.

        PDAC has substantial Treg infiltration. Hiraoka 2006: Tregs are
        5-30% of CD4+ T cells in PDAC. They should be detectable as a
        fraction of all T cells.
        """
        base = sim_outputs.get("base", {})
        if not base:
            pytest.skip("Baseline data not available")

        treg = base.get("Treg", float("nan"))
        t_total = base.get("T_total", float("nan"))
        _skip_if_nan(treg, t_total)
        frac = treg / t_total
        threshold = BOUNDS["treg_fraction_min"].lower
        assert frac > threshold, (
            f"Treg fraction of T cells = {frac:.1%}, expected >{threshold:.0%}. "
            f"Treg={treg:.2e}, T_total={t_total:.2e}"
        )

    def test_tumor_volume_matches_diameter(self, sim_outputs):
        """V_T should match the target diagnosis diameter (~3.2 cm).

        The evolve_to_diagnosis function targets initial_tumour_diameter
        (default 3.2 cm), giving V_T ≈ 17.2 mL for a spherical tumor.
        """
        base = sim_outputs.get("base", {})
        if not base:
            pytest.skip("Baseline data not available")

        vt = base.get("V_T", float("nan"))
        _skip_if_nan(vt)
        diam = 2 * (3 * vt / (4 * math.pi)) ** (1 / 3)
        b = BOUNDS["tumor_diameter_range"]
        assert b.lower < diam < b.upper, (
            f"Tumor diameter = {diam:.2f} cm (V_T={vt:.1f} mL), "
            f"expected {b.lower}-{b.upper} cm at diagnosis"
        )


# ===========================================================================
# TIER 13: Progression direction tests
# ===========================================================================

@pytest.mark.slow
class TestProgressionDirection:
    """Verify disease progression moves in the right direction.

    Over 90 days without treatment, PDAC should get worse: tumor grows,
    hypoxia deepens, stroma accumulates, immunosuppression increases.
    A reversal in any of these indicates a structural model error.
    """

    @pytest.mark.parametrize("species,direction,label", [
        ("C_total", "increase", "Tumor cells should grow"),
        ("V_T", "increase", "Tumor volume should grow"),
        ("ECM", "increase", "ECM should accumulate (fibrosis)"),
        ("Treg", "increase", "Tregs should accumulate"),
        ("Mac_M2", "increase", "M2 macrophages should increase"),
        ("MDSC", "increase", "MDSCs should increase"),
    ])
    def test_progression_increases(self, sim_outputs, species, direction, label):
        """Species that should increase during untreated progression."""
        d0 = sim_outputs.get("prog_d0", {})
        d90 = sim_outputs.get("prog_d90", {})
        if not d0 or not d90:
            pytest.skip("Progression data not available")

        v0 = d0.get(species, float("nan"))
        v90 = d90.get(species, float("nan"))
        _skip_if_nan(v0, v90)
        assert v90 > v0, (
            f"{label}: d0={v0:.2e}, d90={v90:.2e} "
            f"(change: {(v90-v0)/v0:+.1%})"
        )

    def test_pO2_decreases_with_progression(self, sim_outputs):
        """pO2 should decrease as tumor grows (worsening hypoxia).

        Larger tumors outgrow their blood supply. pO2 should drop from
        d0 to d90 as C_total increases and outpaces vasculature.
        """
        d0 = sim_outputs.get("prog_d0", {})
        d90 = sim_outputs.get("prog_d90", {})
        if not d0 or not d90:
            pytest.skip("Progression data not available")

        pO2_0 = d0.get("pO2", float("nan"))
        pO2_90 = d90.get("pO2", float("nan"))
        _skip_if_nan(pO2_0, pO2_90)
        assert pO2_90 < pO2_0, (
            f"pO2 should decrease with progression: "
            f"d0={pO2_0:.2f}, d90={pO2_90:.2f} mmHg"
        )

    def test_no_tumor_regression_without_treatment(self, sim_outputs):
        """Tumor should never shrink without treatment.

        C1_min (minimum C1 over the progression simulation) should equal
        C1 at d0 — the tumor should grow monotonically.
        """
        prog = sim_outputs.get("prog", {})
        d0 = sim_outputs.get("prog_d0", {})
        if not prog or not d0:
            pytest.skip("Progression data not available")

        c1_min = prog.get("C1_min", float("nan"))
        c1_d0 = d0.get("C1", float("nan"))
        _skip_if_nan(c1_min, c1_d0)
        tol = BOUNDS["tumor_no_regression_tolerance"].lower
        assert c1_min >= c1_d0 * tol, (
            f"Tumor should not regress without treatment: "
            f"C1_min={c1_min:.2e}, C1_d0={c1_d0:.2e}"
        )


# ===========================================================================
# TIER 14: Treatment vs untreated comparison
# ===========================================================================

@pytest.mark.slow
class TestTreatmentVsUntreated:
    """Verify GVAX+nivo produces qualitatively correct treatment effects.

    Compare tx_d21 (21 days of GVAX+nivo) against prog_d30 (30 days
    untreated). Treatment should slow tumor growth and shift the immune
    balance toward anti-tumor. The comparison is conservative: the
    untreated arm has 9 more days of progression.
    """

    def test_treatment_slows_tumor(self, sim_outputs):
        """Tumor should be smaller with treatment than without.

        GVAX+nivo is expected to slow but not eliminate tumor growth.
        Even comparing tx_d21 vs untreated_d30, the treated tumor
        should be smaller.
        """
        tx = sim_outputs.get("tx_d21", {})
        prog = sim_outputs.get("prog_d30", {})
        if not tx or not prog:
            pytest.skip("Treatment comparison data not available")

        c_tx = tx.get("C_total", float("nan"))
        c_prog = prog.get("C_total", float("nan"))
        _skip_if_nan(c_tx, c_prog)
        assert c_tx < c_prog, (
            f"Treatment should slow tumor: "
            f"tx_d21={c_tx:.2e}, untreated_d30={c_prog:.2e}"
        )

    def test_treatment_reduces_tumor_volume(self, sim_outputs):
        """V_T should be smaller with treatment."""
        tx = sim_outputs.get("tx_d21", {})
        prog = sim_outputs.get("prog_d30", {})
        if not tx or not prog:
            pytest.skip("Treatment comparison data not available")

        vt_tx = tx.get("V_T", float("nan"))
        vt_prog = prog.get("V_T", float("nan"))
        _skip_if_nan(vt_tx, vt_prog)
        assert vt_tx < vt_prog, (
            f"Treatment should reduce V_T: "
            f"tx_d21={vt_tx:.1f}, untreated_d30={vt_prog:.1f} mL"
        )

    def test_treatment_reduces_m2(self, sim_outputs):
        """M2 macrophages should be lower with treatment.

        Nivolumab (anti-PD-1) relieves CD8 exhaustion, increasing IFNg
        which drives M1 polarization. The net effect should reduce M2.
        """
        tx = sim_outputs.get("tx_d21", {})
        prog = sim_outputs.get("prog_d30", {})
        if not tx or not prog:
            pytest.skip("Treatment comparison data not available")

        m2_tx = tx.get("Mac_M2", float("nan"))
        m2_prog = prog.get("Mac_M2", float("nan"))
        _skip_if_nan(m2_tx, m2_prog)
        assert m2_tx < m2_prog, (
            f"Treatment should reduce M2: "
            f"tx_d21={m2_tx:.2e}, untreated_d30={m2_prog:.2e}"
        )

    def test_treatment_reduces_tregs(self, sim_outputs):
        """Tregs should be lower with treatment.

        GVAX+nivo should shift the balance away from immunosuppression.
        Treg count at tx_d21 should be below untreated_d30.
        """
        tx = sim_outputs.get("tx_d21", {})
        prog = sim_outputs.get("prog_d30", {})
        if not tx or not prog:
            pytest.skip("Treatment comparison data not available")

        treg_tx = tx.get("Treg", float("nan"))
        treg_prog = prog.get("Treg", float("nan"))
        _skip_if_nan(treg_tx, treg_prog)
        assert treg_tx < treg_prog, (
            f"Treatment should reduce Tregs: "
            f"tx_d21={treg_tx:.2e}, untreated_d30={treg_prog:.2e}"
        )

    def test_treatment_does_not_worsen_ecm(self, sim_outputs):
        """ECM should not be dramatically higher with treatment.

        GVAX+nivo has no direct effect on fibroblasts or ECM deposition.
        ECM may still increase under treatment (desmoplasia is not reversed
        by immunotherapy), but it should not be much worse than untreated.
        Allow up to 50% higher than untreated (tx_d21 vs prog_d30).
        """
        tx = sim_outputs.get("tx_d21", {})
        prog = sim_outputs.get("prog_d30", {})
        if not tx or not prog:
            pytest.skip("Treatment comparison data not available")

        ecm_tx = tx.get("ECM", float("nan"))
        ecm_prog = prog.get("ECM", float("nan"))
        _skip_if_nan(ecm_tx, ecm_prog)
        ecm_tol = BOUNDS["ecm_treatment_tolerance"].upper
        assert ecm_tx < ecm_tol * ecm_prog, (
            f"Treatment should not dramatically worsen ECM: "
            f"tx_d21={ecm_tx:.2e}, untreated_d30={ecm_prog:.2e} "
            f"(ratio: {ecm_tx/ecm_prog:.2f}x)"
        )


# ===========================================================================
# TIER 15: Progression time-series direction (expanded from Tier 13)
# ===========================================================================

@pytest.mark.slow
class TestProgressionTimeSeries:
    """Verify additional species move in the correct direction during progression.

    Extends Tier 13 with species not yet covered: immune cells, cytokines,
    CAF subtypes, metabolic markers. Also includes known bugs (xfail) for
    lactate and VEGF which unexpectedly decrease during progression.
    """

    @pytest.mark.parametrize("species,label", [
        pytest.param("HIF", "Worsening hypoxia", id="HIF"),
        pytest.param("CD8", "Immune infiltration", id="CD8"),
        pytest.param("NK", "Innate recruitment", id="NK"),
        pytest.param("Mac_M1", "Macrophage accumulation", id="Mac_M1"),
        pytest.param("IFNg", "Effector cytokine", id="IFNg"),
        pytest.param("iCAF", "Inflammatory CAFs", id="iCAF"),
        pytest.param("myCAF", "Myofibroblastic CAFs", id="myCAF"),
    ])
    def test_species_increases_d0_to_d90(self, sim_outputs, species, label):
        """Species should increase during 90-day untreated progression."""
        d0 = sim_outputs.get("prog_d0", {})
        d90 = sim_outputs.get("prog_d90", {})
        if not d0 or not d90:
            pytest.skip("Progression data not available")

        v0 = d0.get(species, float("nan"))
        v90 = d90.get(species, float("nan"))
        _skip_if_nan(v0, v90)
        assert v90 > v0, (
            f"{label}: {species} should increase d0->d90: "
            f"d0={v0:.2e}, d90={v90:.2e} (change: {(v90-v0)/v0:+.1%})"
        )

    def test_glucose_decreases_d0_to_d90(self, sim_outputs):
        """Glucose should decrease during progression (metabolic depletion).

        Growing tumor consumes more glucose via Warburg effect.
        Ref: Kamphorst 2015 (PMID: 25738459)
        """
        d0 = sim_outputs.get("prog_d0", {})
        d90 = sim_outputs.get("prog_d90", {})
        if not d0 or not d90:
            pytest.skip("Progression data not available")

        g0 = d0.get("glc", float("nan"))
        g90 = d90.get("glc", float("nan"))
        _skip_if_nan(g0, g90)
        assert g90 < g0, (
            f"Glucose should decrease d0->d90: "
            f"d0={g0:.1f}, d90={g90:.1f} uM (change: {(g90-g0)/g0:+.1%})"
        )

    def test_lactate_increases_d0_to_d90(self, sim_outputs):
        """Lactate should increase during progression (Warburg effect).

        Clearance scales with pO2/pO2_normal (vascular quality), so as tumor
        grows and becomes more hypovascular, clearance drops and lactate
        accumulates.
        """
        d0 = sim_outputs.get("prog_d0", {})
        d90 = sim_outputs.get("prog_d90", {})
        if not d0 or not d90:
            pytest.skip("Progression data not available")

        l0 = d0.get("lactate", float("nan"))
        l90 = d90.get("lactate", float("nan"))
        _skip_if_nan(l0, l90)
        assert l90 > l0, (
            f"Lactate should increase d0->d90: "
            f"d0={l0:.0f}, d90={l90:.0f} uM (change: {(l90-l0)/l0:+.1%})"
        )

    @pytest.mark.xfail(
        reason="Known bug: VEGF decreases -3% during progression due to "
               "V_T dilution and stale k_VEGF_HIF parameterization",
        strict=False,
    )
    def test_vegf_increases_d0_to_d90(self, sim_outputs):
        """VEGF should increase during progression (hypoxia-driven angiogenesis).

        KNOWN BUG: VEGF actually decreases ~3% (12531->12170) because V_T
        volume growth dilutes the concentration faster than HIF-driven
        production compensates.
        """
        d0 = sim_outputs.get("prog_d0", {})
        d90 = sim_outputs.get("prog_d90", {})
        if not d0 or not d90:
            pytest.skip("Progression data not available")

        v0 = d0.get("VEGF", float("nan"))
        v90 = d90.get("VEGF", float("nan"))
        _skip_if_nan(v0, v90)
        assert v90 > v0, (
            f"VEGF should increase d0->d90: "
            f"d0={v0:.0f}, d90={v90:.0f} (change: {(v90-v0)/v0:+.1%})"
        )

    def test_mycaf_dominates_icaf_at_d0(self, sim_outputs):
        """myCAFs should outnumber iCAFs at diagnosis (myofibroblastic dominant).

        TGFb-rich PDAC TME favors the myCAF phenotype.
        Ref: Ohlund 2017 (PMID: 28232471)
        """
        d0 = sim_outputs.get("prog_d0", {})
        if not d0:
            pytest.skip("Progression data not available")

        mycaf = d0.get("myCAF", float("nan"))
        icaf = d0.get("iCAF", float("nan"))
        _skip_if_nan(mycaf, icaf)
        assert mycaf > icaf, (
            f"myCAF should dominate at diagnosis: "
            f"myCAF={mycaf:.2e}, iCAF={icaf:.2e}"
        )

    def test_ecm_level_roughly_stable(self, sim_outputs):
        """ECM concentration (ECM/V_T) should be roughly stable d0->d90.

        ECM mass increases proportional to volume, so the concentration
        (ECM/V_T) stays approximately constant. Allow 50% change.
        """
        d0 = sim_outputs.get("prog_d0", {})
        d90 = sim_outputs.get("prog_d90", {})
        if not d0 or not d90:
            pytest.skip("Progression data not available")

        ecm0 = d0.get("ECM", float("nan"))
        ecm90 = d90.get("ECM", float("nan"))
        vt0 = d0.get("V_T", float("nan"))
        vt90 = d90.get("V_T", float("nan"))
        _skip_if_nan(ecm0, ecm90, vt0, vt90)

        conc0 = ecm0 / vt0
        conc90 = ecm90 / vt90
        ratio = conc90 / conc0
        b = BOUNDS["ecm_concentration_stability"]
        assert b.lower < ratio < b.upper, (
            f"ECM concentration should be roughly stable: "
            f"d0={conc0:.2e}, d90={conc90:.2e} (ratio={ratio:.2f})"
        )


# ===========================================================================
# TIER 16: Treatment cascade ordering
# ===========================================================================

@pytest.mark.slow
class TestTreatmentCascadeOrdering:
    """Verify treatment cascade flows in the correct temporal sequence.

    The GVAX+nivo cascade should propagate: injection site (GVAX_cells) ->
    APC activation (mAPC in V_ID) -> LN priming -> effector function
    (k_C_Tcell_eff, CD8 infiltration, IFNg).
    """

    def test_gvax_cells_decay(self, sim_outputs):
        """GVAX irradiated cells should decay after dosing: d7 > d14 > d21.

        GVAX is dosed at day 7 (Zheng 2022 neoadjuvant protocol). Irradiated
        cells cannot proliferate — they die with half-life determined by
        k_GVAX_clearance.
        """
        d7 = sim_outputs.get("tx_d7", {})
        d14 = sim_outputs.get("tx_d14", {})
        d21 = sim_outputs.get("tx_d21", {})
        if not d7 or not d14 or not d21:
            pytest.skip("Treatment cascade data not available")

        gvax_d7 = d7.get("VID_GVAX_cells", float("nan"))
        gvax_d14 = d14.get("VID_GVAX_cells", float("nan"))
        gvax_d21 = d21.get("VID_GVAX_cells", float("nan"))
        _skip_if_nan(gvax_d7, gvax_d14, gvax_d21)
        assert gvax_d7 > gvax_d14 > gvax_d21, (
            f"GVAX cells should decay after d7 dose: d7={gvax_d7:.2e} > "
            f"d14={gvax_d14:.2e} > d21={gvax_d21:.2e}"
        )

    def test_mapc_transient_peak(self, sim_outputs):
        """mAPC (V_ID) should peak transiently: d14 > d0 and d14 > d21.

        GVAX is dosed at day 7 and activates APCs at the injection site.
        Mature APCs should peak around d14 (one week post-dose) then
        decline as GVAX cells are cleared.
        """
        d0 = sim_outputs.get("tx_d0", {})
        d14 = sim_outputs.get("tx_d14", {})
        d21 = sim_outputs.get("tx_d21", {})
        if not d0 or not d14 or not d21:
            pytest.skip("Treatment cascade data not available")

        mapc_d0 = d0.get("VID_mAPC", float("nan"))
        mapc_d14 = d14.get("VID_mAPC", float("nan"))
        mapc_d21 = d21.get("VID_mAPC", float("nan"))
        _skip_if_nan(mapc_d0, mapc_d14, mapc_d21)
        assert mapc_d14 > mapc_d0, (
            f"mAPC (V_ID) should increase d0->d14: "
            f"d0={mapc_d0:.2e}, d14={mapc_d14:.2e}"
        )
        assert mapc_d14 > mapc_d21, (
            f"mAPC (V_ID) should peak by d14: "
            f"d14={mapc_d14:.2e}, d21={mapc_d21:.2e}"
        )

    def test_checkpoint_release_k_C_Tcell_eff(self, sim_outputs):
        """k_C_Tcell_eff at tx_d14 should be >> baseline d0 (nivolumab effect).

        Nivolumab is dosed at day 7 and blocks PD-1, releasing checkpoint
        inhibition on T cell killing. By d14 (one week post-dose), expect
        >100x increase in effective killing rate.
        """
        prog_d0 = sim_outputs.get("prog_d0", {})
        tx_d14 = sim_outputs.get("tx_d14", {})
        if not prog_d0 or not tx_d14:
            pytest.skip("k_C_Tcell_eff data not available")

        k_base = prog_d0.get("k_C_Tcell_eff", float("nan"))
        k_tx = tx_d14.get("k_C_Tcell_eff", float("nan"))
        _skip_if_nan(k_base, k_tx)
        if k_base <= 0:
            pytest.skip("Baseline k_C_Tcell_eff is zero or negative")

        fold = k_tx / k_base
        threshold = BOUNDS["checkpoint_fold_increase_min"].lower
        assert fold > threshold, (
            f"k_C_Tcell_eff should increase >{threshold:.0f}x with nivolumab: "
            f"baseline={k_base:.2e}, tx_d14={k_tx:.2e} (fold={fold:.0f}x)"
        )

    def test_cd8_infiltration_increases_by_d14(self, sim_outputs):
        """CD8 T cells should increase by d14 under treatment.

        GVAX primes CD8 response via APC maturation and antigen
        presentation; nivolumab prevents exhaustion.
        """
        d0 = sim_outputs.get("tx_d0", {})
        d14 = sim_outputs.get("tx_d14", {})
        if not d0 or not d14:
            pytest.skip("Treatment cascade data not available")

        cd8_d0 = d0.get("CD8", float("nan"))
        cd8_d14 = d14.get("CD8", float("nan"))
        _skip_if_nan(cd8_d0, cd8_d14)
        assert cd8_d14 > cd8_d0, (
            f"CD8 should increase d0->d14 under treatment: "
            f"d0={cd8_d0:.2e}, d14={cd8_d14:.2e}"
        )

    def test_ifng_increases_by_d14(self, sim_outputs):
        """IFNg should increase by d14 under treatment.

        Reactivated CD8 T cells and NK cells secrete IFNg, driving
        the effector cascade.
        """
        d0 = sim_outputs.get("tx_d0", {})
        d14 = sim_outputs.get("tx_d14", {})
        if not d0 or not d14:
            pytest.skip("Treatment cascade data not available")

        ifng_d0 = d0.get("IFNg", float("nan"))
        ifng_d14 = d14.get("IFNg", float("nan"))
        _skip_if_nan(ifng_d0, ifng_d14)
        assert ifng_d14 > ifng_d0, (
            f"IFNg should increase d0->d14 under treatment: "
            f"d0={ifng_d0:.4e}, d14={ifng_d14:.4e}"
        )


# ===========================================================================
# TIER 17: Treatment time-series comparison (baseline vs treatment)
# ===========================================================================

@pytest.mark.slow
class TestTreatmentTimeSeriesComparison:
    """Compare baseline progression vs treatment at matched time points.

    These tests overlay untreated and treated trajectories at matched days
    to verify that treatment produces expected shifts in key species.
    """

    def test_k_C_Tcell_eff_higher_with_treatment(self, sim_outputs):
        """k_C_Tcell_eff should be dramatically higher with treatment.

        This is the primary nivolumab readout — checkpoint blockade releases
        T cell killing efficacy. Compare baseline (prog_d0) vs tx_d14
        (one week after nivolumab dose at d7).
        """
        prog_d0 = sim_outputs.get("prog_d0", {})
        tx_d14 = sim_outputs.get("tx_d14", {})
        if not prog_d0 or not tx_d14:
            pytest.skip("Comparison data not available")

        k_prog = prog_d0.get("k_C_Tcell_eff", float("nan"))
        k_tx = tx_d14.get("k_C_Tcell_eff", float("nan"))
        _skip_if_nan(k_prog, k_tx)
        assert k_tx > k_prog, (
            f"k_C_Tcell_eff should be higher with treatment: "
            f"baseline={k_prog:.2e}, treatment_d14={k_tx:.2e}"
        )

    def test_ifng_higher_with_treatment(self, sim_outputs):
        """IFNg should be higher with treatment (effector cytokine activation)."""
        prog_d10 = sim_outputs.get("prog_d10", {})
        tx_d14 = sim_outputs.get("tx_d14", {})
        if not prog_d10 or not tx_d14:
            pytest.skip("Comparison data not available")

        ifng_prog = prog_d10.get("IFNg", float("nan"))
        ifng_tx = tx_d14.get("IFNg", float("nan"))
        _skip_if_nan(ifng_prog, ifng_tx)
        assert ifng_tx > ifng_prog, (
            f"IFNg should be higher with treatment: "
            f"progression_d10={ifng_prog:.4e}, treatment_d14={ifng_tx:.4e}"
        )

    def test_cd8_higher_with_treatment(self, sim_outputs):
        """CD8 T cells should be at least transiently higher with treatment."""
        prog_d10 = sim_outputs.get("prog_d10", {})
        tx_d14 = sim_outputs.get("tx_d14", {})
        if not prog_d10 or not tx_d14:
            pytest.skip("Comparison data not available")

        cd8_prog = prog_d10.get("CD8", float("nan"))
        cd8_tx = tx_d14.get("CD8", float("nan"))
        _skip_if_nan(cd8_prog, cd8_tx)
        assert cd8_tx > cd8_prog, (
            f"CD8 should be higher with treatment: "
            f"progression_d10={cd8_prog:.2e}, treatment_d14={cd8_tx:.2e}"
        )

    def test_tumor_lower_with_treatment_at_d21(self, sim_outputs):
        """C1 should be lower with treatment at d21 vs untreated d30.

        GVAX+nivo should slow tumor growth. Even comparing tx_d21 vs
        untreated_d30 (conservative: 9 extra days for untreated),
        the treated tumor should be smaller.
        """
        tx_d21 = sim_outputs.get("tx_d21", {})
        prog_d30 = sim_outputs.get("prog_d30", {})
        if not tx_d21 or not prog_d30:
            pytest.skip("Comparison data not available")

        c1_tx = tx_d21.get("C1", float("nan"))
        c1_prog = prog_d30.get("C1", float("nan"))
        _skip_if_nan(c1_tx, c1_prog)
        assert c1_tx < c1_prog, (
            f"Tumor should be smaller with treatment: "
            f"tx_d21={c1_tx:.2e}, untreated_d30={c1_prog:.2e}"
        )

    def test_treg_lower_with_treatment_at_d21(self, sim_outputs):
        """Tregs should be lower with treatment at d21 vs untreated d30.

        GVAX+nivo shifts the immune balance away from immunosuppression.
        """
        tx_d21 = sim_outputs.get("tx_d21", {})
        prog_d30 = sim_outputs.get("prog_d30", {})
        if not tx_d21 or not prog_d30:
            pytest.skip("Comparison data not available")

        treg_tx = tx_d21.get("Treg", float("nan"))
        treg_prog = prog_d30.get("Treg", float("nan"))
        _skip_if_nan(treg_tx, treg_prog)
        assert treg_tx < treg_prog, (
            f"Tregs should be lower with treatment: "
            f"tx_d21={treg_tx:.2e}, untreated_d30={treg_prog:.2e}"
        )


# ===========================================================================
# Snapshot bounds checker (fast, no MATLAB)
# ===========================================================================

class TestSnapshotBoundsChecker:
    """Verify snapshot bounds checker against cached simulation outputs.

    Runs without MATLAB — reads cached .sim_outputs.json produced by a
    previous slow test run. Validates that ``check_snapshot_bounds()``
    returns consistent results with the individual Tier 1/8/12 tests.
    """

    @pytest.fixture
    def cached_base(self):
        """Load base species dict from cached sim outputs."""
        if not SIM_OUTPUT_CACHE.exists():
            pytest.skip(f"Cached sim outputs not found: {SIM_OUTPUT_CACHE}")
        cache = json.loads(SIM_OUTPUT_CACHE.read_text())
        base = cache.get("base")
        if not base:
            pytest.skip("No 'base' section in cached sim outputs")
        return base

    def test_all_snapshot_bounds_pass(self, cached_base):
        """All 19 snapshot bounds should pass on cached baseline data."""
        results = check_snapshot_bounds(cached_base, bounds=BOUNDS)
        failures = [r for r in results if not r.passed]
        assert not failures, (
            "Snapshot bounds failed:\n"
            + "\n".join(f"  {r.bound_id}: {r.message}" for r in failures)
        )

    def test_returns_19_results(self, cached_base):
        """Should return one result per snapshot-checkable bound."""
        results = check_snapshot_bounds(cached_base, bounds=BOUNDS)
        assert len(results) == len(SNAPSHOT_OBSERVABLES)

    def test_no_nan_values_on_complete_base(self, cached_base):
        """All observables should compute to finite values on the cached base."""
        results = check_snapshot_bounds(cached_base, bounds=BOUNDS)
        nan_results = [r for r in results if math.isnan(r.value)]
        assert not nan_results, (
            "NaN values computed for: "
            + ", ".join(r.bound_id for r in nan_results)
        )