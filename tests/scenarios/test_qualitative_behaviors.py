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

import re
import csv
import math
import pytest
import subprocess
from pathlib import Path


REPO_ROOT = Path(__file__).parent.parent.parent
HELPER_SCRIPT = Path(__file__).parent / "test_qualitative_behaviors_helper.m"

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
        assert frac > 0.15, (
            f"Exhaustion fraction ({frac:.2f}) should be > 0.15. "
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
        assert ratio < 10, (
            f"CD8:Treg ratio ({ratio:.2f}) should be < 10. "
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
        assert sf > 0.4, (
            f"Stromal fraction ({sf:.2f}) should be > 0.4. "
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
        assert ratio < 0.5, (
            f"APC maturation ratio ({ratio:.2f}) should be < 0.5. "
            f"PDAC TME suppresses DC maturation."
        )

    def test_tumor_hypoxia(self, base):
        """Tumor pO2 should be below normal pancreas (~50 mmHg).

        PDAC is among the most hypoxic solid tumors (median ~2.7 mmHg).
        Ref: Koong 2000 (PMID: 11040270), Vaupel 2007 (PMID: 17440854)
        """
        pO2 = base.get("pO2", float("nan"))
        _skip_if_nan(pO2)
        assert pO2 < 50, (
            f"Tumor pO2 ({pO2:.1f} mmHg) should be < 50 mmHg (normal pancreas). "
            f"PDAC is severely hypoxic."
        )

    def test_glucose_depletion(self, base):
        """Intratumoral glucose should be below normal tissue level (1225 uM).

        Warburg effect: cancer cells consume glucose faster than vasculature delivers.
        Ref: Warburg 1956, Kamphorst 2015 (PMID: 25738459)
        """
        glc = base.get("glc", float("nan"))
        _skip_if_nan(glc)
        assert glc < 1225, (
            f"Tumor glucose ({glc:.0f} uM) should be < 1225 uM (normal tissue). "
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
        # > 1000 uM (1 mM) is a very loose threshold; normal tissue is ~1-2 mM
        assert lactate > 1000, (
            f"Tumor lactate ({lactate:.0f} uM) should be > 1000 uM. "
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
        # Check no significant dip (> 10% below starting value)
        if not math.isnan(c1_min):
            assert c1_min > 0.9 * c1_d0, (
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
        # Allow small decrease (5%) — we're checking the trend, not exact values
        assert frac_d90 >= frac_d0 - 0.05, (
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
        assert lac_d90 > 1000, (
            f"Lactate at d90 ({lac_d90:.0f} uM) should remain > 1000 uM. "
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

    @pytest.mark.xfail(reason=(
        "M1/M2 shift not clearly supported by Zheng/Li 2022 data. "
        "Post-treatment non-LA M1/M2 median=0.3 (still M2-dominant). "
        "No paired pre-treatment specimen exists (neoadjuvant design), so "
        "the directional change was never measured. The 14-day treatment "
        "window and competing M2 drives (TGFb, IL-10, IL-6, HIF, lactate) "
        "likely overwhelm the incremental IFNg from reinvigorated T cells."
    ))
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
        """Blocking lactate production should result in near-zero lactate.

        With k_lac_Csec = 0, the only lactate source is eliminated. Existing
        lactate should clear via degradation within the 30-day simulation.
        """
        pert = sim_outputs.get("pert_lactate", {})
        if not pert:
            pytest.skip("Lactate perturbation data not available")

        pert_lac = pert.get("lactate", float("nan"))
        _skip_if_nan(pert_lac)
        assert pert_lac < 100, (
            f"Lactate should be near-zero without production: "
            f"perturbed={pert_lac:.0f} uM (expected < 100 uM)"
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
    "H_IL12_NK":      {"cat": "graded", "n": 1,
                        "axis": "IL-12 -> NK activation"},
    # --- IL-6 axis ---
    "H_IL6_iCAF":     {"cat": "graded", "n": 1,
                        "axis": "IL-6 -> iCAF autocrine feedback"},
    "H_IL6_M2":       {"cat": "graded", "n": 1,
                        "axis": "IL-6 -> M2 via STAT3"},
    "H_IL6_MDSC":     {"cat": "graded", "n": 1,
                        "axis": "IL-6 -> MDSC recruitment"},
    # --- Chemokine/cytokine axes ---
    "H_IFNg_CXCL9":  {"cat": "graded", "n": 1,
                        "axis": "IFNg -> CXCL9 production"},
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
    "H_IL10_NK": "EC50 625x too high (IL10_50_NK=5nM, should be ~0.05nM) — action item #1",
    "H_IL12": "EC50 100x too low (IL12_50=0.14pM, should be ~10-50pM) — action item #3",
    "H_IL6_MDSC": "EC50 provenance unverified (IL6_50_MDSC=0.02nM) — action item #4",
    "H_IL12_NK": "Borderline graded/treatment-reserve; IL-12 limited in untreated PDAC",
    "H_IL6_M2": "IL-6->M2 secondary to TGFb/IL-10; borderline EC50",
    "H_CCL5_Treg": "CCL5/CCR5 recruitment weak; mitigated by k_Treg_pro_tumor",
    "H_lac_Teff": "Cascade: HIF underactivation -> low lactate (fixes with pO2 calibration)",
    "H_lac_M2": "Cascade: HIF underactivation -> low lactate",
    "H_ECM_T_mot": "Cascade: ECM overproduction (fixes with ECM calibration)",
    "H_ECM_APC_mig": "Cascade: ECM overproduction",
    "H_TGFb": "Barely above 0.75; biologically healthy operating point",
    "H_TGFb_APC": "Same TGFb concentration, same marginal exceedance",
    "H_glc_C": "Cascade: HIF underactivation -> glucose not depleted enough",
    "H_NO": "Barely above 0.75; NO axis is active but slightly above midpoint",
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
        if hill_name == "HIF":
            # Model pO2 at median params (~19 mmHg) is higher than clinical
            # PDAC (~2.7 mmHg, Koong 2000). HIF underactivation is a known
            # calibration gap — vascular/oxygen params need tuning.
            pytest.xfail(
                f"HIF = {val:.3f}: model pO2 too high at median params "
                f"(~19 mmHg vs clinical ~2.7 mmHg)"
            )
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