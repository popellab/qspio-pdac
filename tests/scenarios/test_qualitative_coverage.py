"""Coverage-style migration of qualitative-bound tests (gh #57).

Sister file to ``test_qualitative_behaviors.py``. Where the legacy file
asserts that a single prior-median θ satisfies each bound, this file
runs N classifier-filtered prior draws and asserts that
``coverage_threshold`` of them satisfy the bound.

A failure here distinguishes three modes that the prior-median test
collapses into one:
  - **structural deficiency** — ~0% coverage means no θ in support
    can satisfy the bound; the model is mis-specified.
  - **prior-structure** — high p95 / low p50 vs the bound: model can
    reach the bound region but most prior mass is on the wrong side.
  - **post-cal regression** — needs a stage-2 source (gh #58).

Each migrated test mirrors the corresponding legacy test in
``test_qualitative_behaviors.py`` but operates on arrays of length
``n_valid`` instead of scalars.

Source defaults to "prior" (classifier-filtered). N defaults to 100
(override via ``QUAL_COVERAGE_N_DRAWS``).
"""
from __future__ import annotations

import math
import os

import numpy as np
import pytest

from tests.qualitative_bounds import load_bounds
from tests.scenarios._coverage import (
    DEFAULT_COVERAGE_THRESHOLD,
    assert_coverage,
    assert_relational_coverage,
)
from tests.scenarios.test_qualitative_behaviors import HILL_AUDIT, _sensitive_range

BOUNDS = load_bounds()
N_DRAWS_DEFAULT = int(os.environ.get("QUAL_COVERAGE_N_DRAWS", "100"))
SOURCE = os.environ.get("QUAL_COVERAGE_SOURCE", "prior")


@pytest.fixture(scope="module")
def coverage_outputs():
    """Build the dict-of-arrays once per session via build_coverage_outputs.

    All tests in this module read from the same simulation result —
    scenarios run once across N draws, never once per test.
    """
    from tests.scenarios._cpp_helper import (
        _RESTRICTION_CLASSIFIER_DIR,
        _require_qsp_sim,
        build_coverage_outputs,
    )

    _require_qsp_sim()
    if SOURCE != "prior":
        pytest.skip(
            f"QUAL_COVERAGE_SOURCE={SOURCE} not yet wired (only 'prior' supported "
            "until stage-2 posterior path is added in gh #58)"
        )
    if not (_RESTRICTION_CLASSIFIER_DIR / "classifier.pkl").exists():
        raise RuntimeError(
            f"restriction classifier not found at {_RESTRICTION_CLASSIFIER_DIR}. "
            "It should be checked into the repo as a test fixture; see "
            "tests/fixtures/restriction_classifier/README.md for regen steps."
        )

    return build_coverage_outputs(
        n_draws=N_DRAWS_DEFAULT,
        seed=2025,
        use_restriction=True,
        include_treatment=True,
        cache=True,
    )


def _resolve_threshold(bound_id: str) -> float:
    b = BOUNDS[bound_id]
    return b.coverage_threshold if b.coverage_threshold is not None else DEFAULT_COVERAGE_THRESHOLD


def _safe_div(a: np.ndarray, b: np.ndarray, *, eps: float = 1e-30) -> np.ndarray:
    """Element-wise a / max(b, eps), preserving NaN."""
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    return np.where(np.isfinite(a) & np.isfinite(b), a / np.maximum(b, eps), np.nan)


def _exh_fraction(cd8: np.ndarray, cd8_exh: np.ndarray) -> np.ndarray:
    return _safe_div(cd8_exh, cd8 + cd8_exh)


# ===========================================================================
# Sanity floor
# ===========================================================================

def test_n_valid_meets_floor(coverage_outputs):
    """At least 70% of requested draws must produce valid sims across all
    three scenarios. Below that, per-bound coverage estimates get noisy."""
    n_req = int(coverage_outputs["n_draws_requested"])
    n_valid = int(coverage_outputs["n_valid"])
    floor = 0.7
    frac = n_valid / max(n_req, 1)
    assert frac >= floor, (
        f"only {n_valid}/{n_req} ({frac*100:.1f}%) draws produced valid sims "
        f"across all 3 scenarios; coverage estimates unreliable"
    )


# ===========================================================================
# TIER 1: Baseline TME snapshots (diagnosis)
# ===========================================================================

class TestBaselineSnapshots:
    """Coverage versions of the static-snapshot bounds at PDAC diagnosis.

    All assertions ask: across N classifier-filtered prior draws, what
    fraction satisfies the literature bound? Failures are diagnostic —
    p05/p50/p95 in the assertion message tell you whether the prior is
    biased on the wrong side (prior-structure) or the bound is
    structurally unreachable (model deficiency).
    """

    def test_cd8_exhaustion_fraction_min(self, coverage_outputs):
        """CD8 exhaustion fraction at diagnosis must exceed lower bound."""
        base = coverage_outputs["base"]
        frac = _exh_fraction(np.asarray(base["CD8"]), np.asarray(base["CD8_exh"]))
        b = BOUNDS["cd8_exhaustion_fraction_min_diagnosis"]
        assert_coverage(
            frac, lower=b.lower, threshold=_resolve_threshold(b.bound_id),
            name=b.bound_id, units=b.units,
        )

    def test_cd8_exhaustion_fraction_range(self, coverage_outputs):
        """CD8 exhaustion fraction at diagnosis stays inside [lower, upper]."""
        base = coverage_outputs["base"]
        frac = _exh_fraction(np.asarray(base["CD8"]), np.asarray(base["CD8_exh"]))
        b = BOUNDS["cd8_exhaustion_fraction_range"]
        assert_coverage(
            frac, lower=b.lower, upper=b.upper,
            threshold=_resolve_threshold(b.bound_id),
            name=b.bound_id, units=b.units,
        )

    def test_cd8_treg_ratio_max(self, coverage_outputs):
        """CD8:Treg ratio at diagnosis must stay below upper bound."""
        base = coverage_outputs["base"]
        ratio = _safe_div(np.asarray(base["CD8"]), np.asarray(base["Treg"]))
        b = BOUNDS["cd8_treg_ratio_max_diagnosis"]
        assert_coverage(
            ratio, upper=b.upper, threshold=_resolve_threshold(b.bound_id),
            name=b.bound_id, units=b.units,
        )

    def test_treg_fraction_min(self, coverage_outputs):
        """Tregs must be a meaningful fraction of T cells at diagnosis."""
        base = coverage_outputs["base"]
        frac = _safe_div(np.asarray(base["Treg"]), np.asarray(base["T_total"]))
        b = BOUNDS["treg_fraction_min"]
        assert_coverage(
            frac, lower=b.lower, threshold=_resolve_threshold(b.bound_id),
            name=b.bound_id, units=b.units,
        )

    def test_stromal_fraction_min(self, coverage_outputs):
        """PDAC stromal volume fraction must exceed lower bound (desmoplasia)."""
        base = coverage_outputs["base"]
        c1 = np.asarray(base["C1"])
        vt = np.asarray(base["V_T"])
        vol_cell = float(coverage_outputs["vol_cell_mL"])
        cancer_vol = c1 * vol_cell
        stromal_frac = np.where(vt > 0, 1.0 - cancer_vol / vt, np.nan)
        b = BOUNDS["stromal_fraction_min_diagnosis"]
        assert_coverage(
            stromal_frac, lower=b.lower,
            threshold=_resolve_threshold(b.bound_id),
            name=b.bound_id, units=b.units,
        )

    def test_apc_maturation_max(self, coverage_outputs):
        """Mature APCs must be a minority of total APCs at diagnosis."""
        base = coverage_outputs["base"]
        cdc1 = np.asarray(base["cDC1"])
        cdc2 = np.asarray(base["cDC2"])
        mcdc1 = np.asarray(base["mcDC1"])
        mcdc2 = np.asarray(base["mcDC2"])
        total = cdc1 + cdc2 + mcdc1 + mcdc2
        ratio = np.where(total > 0, (mcdc1 + mcdc2) / total, np.nan)
        b = BOUNDS["apc_maturation_max_diagnosis"]
        assert_coverage(
            ratio, upper=b.upper, threshold=_resolve_threshold(b.bound_id),
            name=b.bound_id, units=b.units,
        )

    @pytest.mark.xfail(strict=True, reason="borderline at N=100 (~78%); tracked in #64")
    def test_caf_cancer_ratio_range(self, coverage_outputs):
        """CAF:cancer ratio must lie in [lower, upper] (desmoplastic stroma)."""
        base = coverage_outputs["base"]
        ratio = _safe_div(np.asarray(base["aPSC_total"]), np.asarray(base["C_total"]))
        b = BOUNDS["caf_cancer_ratio_range"]
        assert_coverage(
            ratio, lower=b.lower, upper=b.upper,
            threshold=_resolve_threshold(b.bound_id),
            name=b.bound_id, units=b.units,
        )

    @pytest.mark.xfail(strict=True, reason="myCAF dominance shortfall; tracked in #59")
    def test_mycaf_fraction_min(self, coverage_outputs):
        """myCAFs should dominate the CAF compartment in PDAC."""
        base = coverage_outputs["base"]
        frac = _safe_div(np.asarray(base["myCAF"]), np.asarray(base["aPSC_total"]))
        b = BOUNDS["mycaf_fraction_min"]
        assert_coverage(
            frac, lower=b.lower, threshold=_resolve_threshold(b.bound_id),
            name=b.bound_id, units=b.units,
        )

    @pytest.mark.xfail(strict=True, reason="M1/M2 polarization cluster; tracked in #34")
    def test_m2_m1_ratio_range(self, coverage_outputs):
        """M2:M1 ratio at diagnosis stays inside the literature range.

        Legacy test xfails ('M2:M1=11.6 at posterior medians'). The
        coverage view distinguishes prior-structure vs model deficiency:
        if p95 reaches the bound and p50 is on the wrong side, it's prior;
        if p95 also misses, it's structural.
        """
        base = coverage_outputs["base"]
        ratio = _safe_div(np.asarray(base["Mac_M2"]), np.asarray(base["Mac_M1"]))
        b = BOUNDS["m2_m1_ratio_range"]
        assert_coverage(
            ratio, lower=b.lower, upper=b.upper,
            threshold=_resolve_threshold(b.bound_id),
            name=b.bound_id, units=b.units,
        )

    def test_tumor_diameter_range(self, coverage_outputs):
        """V_T at diagnosis matches the evolve-target diameter (~3.2 cm)."""
        base = coverage_outputs["base"]
        vt = np.asarray(base["V_T"])
        diam = np.where(vt > 0, 2.0 * (3.0 * vt / (4.0 * math.pi)) ** (1.0 / 3.0), np.nan)
        b = BOUNDS["tumor_diameter_range"]
        assert_coverage(
            diam, lower=b.lower, upper=b.upper,
            threshold=_resolve_threshold(b.bound_id),
            name=b.bound_id, units=b.units,
        )

    def test_clinical_vegf_range(self, coverage_outputs):
        """V_T VEGF at diagnosis falls within compartment-average clinical range
        (1–200 ng/mL by Haslene-Hox 2014 TIF span). Coverage form of legacy
        TestClinicalSpeciesRanges.test_species_in_clinical_range[VEGF]."""
        base = coverage_outputs["base"]
        b = BOUNDS["clinical_vegf_range"]
        assert_coverage(
            np.asarray(base["VEGF"]),
            lower=b.lower, upper=b.upper,
            threshold=_resolve_threshold(b.bound_id),
            name=b.bound_id, units=b.units,
        )


# ===========================================================================
# TIER 2: Temporal monotonicity / tolerance bounds (90d untreated)
# ===========================================================================

class TestProgressionTolerances:
    """Coverage versions of the structural temporal bounds.

    These are 'kind: structural' bounds — relational invariants no single
    experiment quantifies, expressing 'PDAC does not spontaneously
    regress' or 'exhaustion does not improve under chronic antigen.'
    """

    def test_tumor_dip_tolerance(self, coverage_outputs):
        """C1_min should not drop far below C1 at d0 (no spontaneous regression)."""
        prog = coverage_outputs["prog"]
        d0 = coverage_outputs["prog_d0"]
        c1_min = np.asarray(prog["C1_min"])
        c1_d0 = np.asarray(d0["C1"])
        b = BOUNDS["tumor_dip_tolerance"]
        # bound: c1_min > b.lower * c1_d0 → ratio = c1_min / c1_d0 > b.lower
        ratio = _safe_div(c1_min, c1_d0)
        assert_coverage(
            ratio, lower=b.lower, threshold=_resolve_threshold(b.bound_id),
            name=b.bound_id, units=b.units,
        )

    def test_tumor_no_regression(self, coverage_outputs):
        """Tumor C1_min over 90d ≥ tol × C1 at d0 (monotonicity floor)."""
        prog = coverage_outputs["prog"]
        d0 = coverage_outputs["prog_d0"]
        c1_min = np.asarray(prog["C1_min"])
        c1_d0 = np.asarray(d0["C1"])
        b = BOUNDS["tumor_no_regression_tolerance"]
        ratio = _safe_div(c1_min, c1_d0)
        assert_coverage(
            ratio, lower=b.lower, threshold=_resolve_threshold(b.bound_id),
            name=b.bound_id, units=b.units,
        )

    def test_exhaustion_worsening_tolerance(self, coverage_outputs):
        """CD8 exhaustion fraction must not improve d0 → d90."""
        d0 = coverage_outputs["prog_d0"]
        d90 = coverage_outputs["prog_d90"]
        frac_d0 = _exh_fraction(np.asarray(d0["CD8"]), np.asarray(d0["CD8_exh"]))
        frac_d90 = _exh_fraction(np.asarray(d90["CD8"]), np.asarray(d90["CD8_exh"]))
        # legacy: frac_d90 >= frac_d0 - tol
        # equivalently: (frac_d0 - frac_d90) <= tol
        delta = frac_d0 - frac_d90
        b = BOUNDS["exhaustion_worsening_tolerance"]
        assert_coverage(
            delta, upper=b.upper, threshold=_resolve_threshold(b.bound_id),
            name=b.bound_id, units=b.units,
        )

    def test_ecm_concentration_stability(self, coverage_outputs):
        """ECM concentration ratio (d90 / d0) stays in [lower, upper]."""
        d0 = coverage_outputs["prog_d0"]
        d90 = coverage_outputs["prog_d90"]
        ecm0 = np.asarray(d0["collagen"])
        ecm90 = np.asarray(d90["collagen"])
        vt0 = np.asarray(d0["V_T"])
        vt90 = np.asarray(d90["V_T"])
        conc0 = _safe_div(ecm0, vt0)
        conc90 = _safe_div(ecm90, vt90)
        ratio = _safe_div(conc90, conc0)
        b = BOUNDS["ecm_concentration_stability"]
        assert_coverage(
            ratio, lower=b.lower, upper=b.upper,
            threshold=_resolve_threshold(b.bound_id),
            name=b.bound_id, units=b.units,
        )


# ===========================================================================
# TIER 3: Treatment-response bounds (GVAX+nivo)
# ===========================================================================

class TestTreatmentResponseCoverage:
    """Coverage versions of the treatment-effect bounds. All require
    include_treatment=True in build_coverage_outputs."""

    def test_checkpoint_release_fold(self, coverage_outputs):
        """k_C_Tcell_eff at tx_d14 must be ≥ ``lower``× prog_d0 (PD-1 release)."""
        prog = coverage_outputs.get("prog_d0", {})
        tx14 = coverage_outputs.get("tx_d14", {})
        if "k_C_Tcell_eff" not in prog or "k_C_Tcell_eff" not in tx14:
            pytest.skip("k_C_Tcell_eff observable missing")
        k_base = np.asarray(prog["k_C_Tcell_eff"])
        k_tx = np.asarray(tx14["k_C_Tcell_eff"])
        fold = _safe_div(k_tx, k_base)
        b = BOUNDS["checkpoint_fold_increase_min"]
        assert_coverage(
            fold, lower=b.lower, threshold=_resolve_threshold(b.bound_id),
            name=b.bound_id, units=b.units,
        )

    def test_cd8_increases_d0_to_d14(self, coverage_outputs):
        """CD8 should expand from tx_d0 to tx_d14 under GVAX+nivo (relational)."""
        d0 = coverage_outputs.get("tx_d0", {})
        d14 = coverage_outputs.get("tx_d14", {})
        if "CD8" not in d0 or "CD8" not in d14:
            pytest.skip("CD8 series at tx_d0/d14 not available")
        assert_relational_coverage(
            np.asarray(d14["CD8"]), np.asarray(d0["CD8"]),
            op=">", threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="cd8_infiltration_increases_d14",
        )

    def test_ecm_treatment_tolerance(self, coverage_outputs):
        """ECM at tx_d21 should not exceed ``upper`` × untreated d30 ECM."""
        tx21 = coverage_outputs.get("tx_d21", {})
        prog30 = coverage_outputs.get("prog_d30", {})
        if not tx21 or "collagen" not in tx21 or "collagen" not in prog30:
            pytest.skip("ECM treatment-comparison data unavailable")
        ecm_tx = np.asarray(tx21["collagen"])
        ecm_prog = np.asarray(prog30["collagen"])
        ratio = _safe_div(ecm_tx, ecm_prog)
        b = BOUNDS["ecm_treatment_tolerance"]
        assert_coverage(
            ratio, upper=b.upper, threshold=_resolve_threshold(b.bound_id),
            name=b.bound_id, units=b.units,
        )


# ===========================================================================
# TIER 4: GVAX+nivo monotonic responses (no YAML bound; pure structural
# relational checks). These are 'kind: structural' invariants — fold-changes
# and direction-of-change predictions for the treatment cascade.
# ===========================================================================

class TestTreatmentMonotonicity:
    """Coverage versions of the legacy TestTreatmentResponse tier."""

    def test_total_cd8_increases_d0_to_d21(self, coverage_outputs):
        """Total CD8 (active + exhausted) should expand under GVAX+nivo."""
        d0 = coverage_outputs.get("tx_d0", {})
        d21 = coverage_outputs.get("tx_d21", {})
        if not d0 or "CD8" not in d0 or "CD8" not in d21:
            pytest.skip("CD8 series unavailable")
        total_d0 = np.asarray(d0["CD8"]) + np.asarray(d0.get("CD8_exh", np.zeros_like(d0["CD8"])))
        total_d21 = np.asarray(d21["CD8"]) + np.asarray(d21.get("CD8_exh", np.zeros_like(d21["CD8"])))
        assert_relational_coverage(
            total_d21, total_d0, op=">",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="total_cd8_increases_tx_d0_to_d21",
        )

    @pytest.mark.xfail(strict=True, reason="M1/M2 polarization cluster; tracked in #34")
    def test_m1_m2_ratio_improves_under_treatment(self, coverage_outputs):
        """M1/M2 ratio should rise from tx_d0 to tx_d21 (IFNg-driven repolarization)."""
        d0 = coverage_outputs.get("tx_d0", {})
        d21 = coverage_outputs.get("tx_d21", {})
        if not d0 or "Mac_M1" not in d0:
            pytest.skip("Mac series unavailable")
        ratio_d0 = _safe_div(np.asarray(d0["Mac_M1"]), np.asarray(d0["Mac_M2"]))
        ratio_d21 = _safe_div(np.asarray(d21["Mac_M1"]), np.asarray(d21["Mac_M2"]))
        assert_relational_coverage(
            ratio_d21, ratio_d0, op=">",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="m1_m2_ratio_improves_under_treatment",
        )

    def test_exhaustion_fraction_decreases_under_treatment(self, coverage_outputs):
        """CD8 exhaustion fraction should fall from tx_d0 to tx_d21 (PD-1 blockade)."""
        d0 = coverage_outputs.get("tx_d0", {})
        d21 = coverage_outputs.get("tx_d21", {})
        if not d0 or "CD8" not in d0:
            pytest.skip("CD8 series unavailable")
        frac_d0 = _exh_fraction(np.asarray(d0["CD8"]), np.asarray(d0["CD8_exh"]))
        frac_d21 = _exh_fraction(np.asarray(d21["CD8"]), np.asarray(d21["CD8_exh"]))
        assert_relational_coverage(
            frac_d0, frac_d21, op=">",  # d0 > d21 (decreased)
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="exhaustion_fraction_decreases_under_treatment",
        )


# ===========================================================================
# TIER 5: GVAX cascade structural fixes (regression guards from #44 / #47).
# Each is a pure structural relational check protecting against silent
# re-breakage of the cDC1 antigen-transfer / niche-scaled-cap fixes.
# ===========================================================================

class TestGvaxCascadeFixes:
    """Coverage versions of the GVAX cascade structural-regression guards."""

    @pytest.mark.xfail(strict=True, reason="GVAX cascade fires only in upper tail; tracked in #60")
    def test_gvax_drives_mcDC1_at_least_2x(self, coverage_outputs):
        """V_LN.mcDC1 should rise ≥ 2× under GVAX (cDC1 antigen-transfer fires)."""
        d0 = coverage_outputs.get("tx_d0", {})
        d21 = coverage_outputs.get("tx_d21", {})
        if not d0 or "VLN_mcDC1" not in d0:
            pytest.skip("V_LN.mcDC1 unavailable")
        ratio = _safe_div(np.asarray(d21["VLN_mcDC1"]), np.asarray(d0["VLN_mcDC1"]))
        assert_coverage(
            ratio, lower=2.0, threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="gvax_drives_mcDC1_2x", units="dimensionless (fold-change)",
        )

    @pytest.mark.xfail(strict=True, reason="GVAX cascade fires only in upper tail; tracked in #60")
    def test_gvax_drives_cd8_infiltration_at_least_2x(self, coverage_outputs):
        """V_T.CD8 should rise ≥ 2× under GVAX+Cy+nivo (cascade propagates to V_T)."""
        d0 = coverage_outputs.get("tx_d0", {})
        d21 = coverage_outputs.get("tx_d21", {})
        if not d0 or "CD8" not in d0:
            pytest.skip("CD8 series unavailable")
        ratio = _safe_div(np.asarray(d21["CD8"]), np.asarray(d0["CD8"]))
        assert_coverage(
            ratio, lower=2.0, threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="gvax_drives_cd8_2x", units="dimensionless (fold-change)",
        )

    @pytest.mark.xfail(strict=True, reason="GVAX cascade fires only in upper tail; tracked in #60")
    def test_gvax_expands_th_pool_vs_untreated(self, coverage_outputs):
        """V_T.Th under GVAX (tx_d21) should exceed untreated (prog_d21) by ≥ 1.10×."""
        tx21 = coverage_outputs.get("tx_d21", {})
        prog21 = coverage_outputs.get("prog_d21", {})
        if not tx21 or "Th" not in tx21 or "Th" not in prog21:
            pytest.skip("Th series at tx_d21/prog_d21 unavailable")
        ratio = _safe_div(np.asarray(tx21["Th"]), np.asarray(prog21["Th"]))
        assert_coverage(
            ratio, lower=1.10, threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="gvax_expands_Th_pool_vs_untreated",
            units="dimensionless (tx_d21 / prog_d21)",
        )

    @pytest.mark.xfail(strict=True, reason="GVAX cascade fires only in upper tail; tracked in #60")
    def test_cy_depletes_tregs_under_gvax(self, coverage_outputs):
        """V_T.Treg should fall to ≤ 0.80× from tx_d0 to tx_d21 (Cy depletion)."""
        d0 = coverage_outputs.get("tx_d0", {})
        d21 = coverage_outputs.get("tx_d21", {})
        if not d0 or "Treg" not in d0:
            pytest.skip("Treg series unavailable")
        ratio = _safe_div(np.asarray(d21["Treg"]), np.asarray(d0["Treg"]))
        assert_coverage(
            ratio, upper=0.80, threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="cy_depletes_tregs_under_gvax",
            units="dimensionless (tx_d21 / tx_d0)",
        )

    def test_th_treg_ratio_rises_under_treatment(self, coverage_outputs):
        """Th/Treg ratio should rise from tx_d0 to tx_d21 (Th expansion + Cy)."""
        d0 = coverage_outputs.get("tx_d0", {})
        d21 = coverage_outputs.get("tx_d21", {})
        if not d0 or "Th" not in d0:
            pytest.skip("Th/Treg series unavailable")
        ratio_d0 = _safe_div(np.asarray(d0["Th"]), np.asarray(d0["Treg"]))
        ratio_d21 = _safe_div(np.asarray(d21["Th"]), np.asarray(d21["Treg"]))
        assert_relational_coverage(
            ratio_d21, ratio_d0, op=">",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="th_treg_ratio_rises_under_treatment",
        )


# ===========================================================================
# TIER 6: Untreated progression direction (parametrized, multi-species).
# Mirrors legacy TestProgressionDirection / TestProgressionTimeSeries.
# ===========================================================================

PROGRESSION_INCREASES = [
    "C_total", "V_T", "collagen", "Treg", "Mac_M2", "MDSC",
    "Mac_M1", "iCAF", "myCAF",
]
# Legacy CD8 and IFNg are xfailed (ECM-exclusion mechanism, see legacy
# docstring for test_species_increases_d0_to_d90). Mirror the xfail.
PROGRESSION_INCREASES_XFAIL = ["CD8", "IFNg"]


@pytest.mark.parametrize("species", PROGRESSION_INCREASES)
def test_species_increases_d0_to_d90(coverage_outputs, species):
    """Coverage version of TestProgressionDirection.test_progression_increases.

    Each species should grow over the 90d untreated progression in the
    majority of valid prior draws.
    """
    d0 = coverage_outputs.get("prog_d0", {})
    d90 = coverage_outputs.get("prog_d90", {})
    if species not in d0 or species not in d90:
        pytest.skip(f"{species} unavailable")
    assert_relational_coverage(
        np.asarray(d90[species]), np.asarray(d0[species]), op=">",
        threshold=DEFAULT_COVERAGE_THRESHOLD,
        name=f"prog_d0_to_d90_{species}_increases",
    )


@pytest.mark.parametrize("species", PROGRESSION_INCREASES_XFAIL)
@pytest.mark.xfail(
    reason=(
        "Legacy xfail mirrored: ECM-barrier exclusion drops CD8 over 90d "
        "after the LOX-crosslinking shield fix (2026-04-22). IFNg is "
        "downstream. Coverage test inherits the same expected failure; "
        "revisit after M1/M2 polarization fix (#34)."
    ),
    strict=False,
)
def test_species_increases_d0_to_d90_xfail(coverage_outputs, species):
    d0 = coverage_outputs.get("prog_d0", {})
    d90 = coverage_outputs.get("prog_d90", {})
    if species not in d0 or species not in d90:
        pytest.skip(f"{species} unavailable")
    assert_relational_coverage(
        np.asarray(d90[species]), np.asarray(d0[species]), op=">",
        threshold=DEFAULT_COVERAGE_THRESHOLD,
        name=f"prog_d0_to_d90_{species}_increases",
    )


@pytest.mark.xfail(strict=True, reason="myCAF dominance shortfall; tracked in #59")
def test_mycaf_dominates_icaf_at_d0(coverage_outputs):
    """myCAF > iCAF at diagnosis (TGFb-rich PDAC favors myCAF phenotype)."""
    d0 = coverage_outputs.get("prog_d0", {})
    if "myCAF" not in d0 or "iCAF" not in d0:
        pytest.skip("CAF subtype series unavailable")
    assert_relational_coverage(
        np.asarray(d0["myCAF"]), np.asarray(d0["iCAF"]), op=">",
        threshold=DEFAULT_COVERAGE_THRESHOLD,
        name="mycaf_dominates_icaf_at_d0",
    )


# ===========================================================================
# TIER 7: Treatment vs untreated comparisons (tx_d21 vs prog_d30).
# ===========================================================================

class TestTreatmentVsUntreated:
    """Coverage versions of TestTreatmentVsUntreated."""

    def test_treatment_slows_tumor_C_total(self, coverage_outputs):
        """C_total should be lower under treatment at d21 vs untreated d30."""
        tx = coverage_outputs.get("tx_d21", {})
        prog = coverage_outputs.get("prog_d30", {})
        if not tx or "C_total" not in tx:
            pytest.skip("C_total comparison unavailable")
        assert_relational_coverage(
            np.asarray(tx["C_total"]), np.asarray(prog["C_total"]), op="<",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="treatment_slows_C_total",
        )

    def test_treatment_reduces_volume(self, coverage_outputs):
        """V_T at tx_d21 should be smaller than untreated d30."""
        tx = coverage_outputs.get("tx_d21", {})
        prog = coverage_outputs.get("prog_d30", {})
        if not tx or "V_T" not in tx:
            pytest.skip("V_T comparison unavailable")
        assert_relational_coverage(
            np.asarray(tx["V_T"]), np.asarray(prog["V_T"]), op="<",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="treatment_reduces_V_T",
        )

    def test_treatment_reduces_m2(self, coverage_outputs):
        """Mac_M2 should be lower under treatment at d21 vs untreated d30."""
        tx = coverage_outputs.get("tx_d21", {})
        prog = coverage_outputs.get("prog_d30", {})
        if not tx or "Mac_M2" not in tx:
            pytest.skip("Mac_M2 comparison unavailable")
        assert_relational_coverage(
            np.asarray(tx["Mac_M2"]), np.asarray(prog["Mac_M2"]), op="<",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="treatment_reduces_Mac_M2",
        )

    def test_treatment_reduces_tregs(self, coverage_outputs):
        """Treg should be lower under treatment at d21 vs untreated d30."""
        tx = coverage_outputs.get("tx_d21", {})
        prog = coverage_outputs.get("prog_d30", {})
        if not tx or "Treg" not in tx:
            pytest.skip("Treg comparison unavailable")
        assert_relational_coverage(
            np.asarray(tx["Treg"]), np.asarray(prog["Treg"]), op="<",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="treatment_reduces_Treg",
        )


# ===========================================================================
# TIER 8: Treatment cascade ordering (temporal structure of the GVAX dose).
# ===========================================================================

class TestTreatmentCascadeOrdering:

    def test_gvax_cells_decay_d7_d14_d21(self, coverage_outputs):
        """V_ID.GVAX_cells should decay monotonically d7 → d14 → d21."""
        d7 = coverage_outputs.get("tx_d7", {})
        d14 = coverage_outputs.get("tx_d14", {})
        d21 = coverage_outputs.get("tx_d21", {})
        if not d7 or "VID_GVAX_cells" not in d7:
            pytest.skip("GVAX_cells series unavailable")
        g7 = np.asarray(d7["VID_GVAX_cells"])
        g14 = np.asarray(d14["VID_GVAX_cells"])
        g21 = np.asarray(d21["VID_GVAX_cells"])
        # require g7 > g14 AND g14 > g21 jointly across draws
        finite = np.isfinite(g7) & np.isfinite(g14) & np.isfinite(g21)
        satisfied = finite & (g7 > g14) & (g14 > g21)
        frac = float(satisfied.mean())
        if frac < DEFAULT_COVERAGE_THRESHOLD:
            raise AssertionError(
                f"[gvax_cells_decay_d7_d14_d21] coverage {frac*100:.1f}% < "
                f"threshold {DEFAULT_COVERAGE_THRESHOLD*100:.0f}%\n"
                f"  bound: GVAX_cells d7 > d14 > d21\n"
                f"  N: {g7.size} ({int(finite.sum())} finite); satisfying: "
                f"{int(satisfied.sum())}/{g7.size}"
            )

    @pytest.mark.xfail(strict=True, reason="mAPC peak heterogeneity; tracked in #62")
    def test_mapc_peak_at_d14(self, coverage_outputs):
        """V_ID.mAPC peaks transiently around d14: d14 > d0 AND d14 > d21."""
        d0 = coverage_outputs.get("tx_d0", {})
        d14 = coverage_outputs.get("tx_d14", {})
        d21 = coverage_outputs.get("tx_d21", {})
        if not d14 or "VID_mAPC" not in d14:
            pytest.skip("mAPC series unavailable")
        m0 = np.asarray(d0["VID_mAPC"])
        m14 = np.asarray(d14["VID_mAPC"])
        m21 = np.asarray(d21["VID_mAPC"])
        finite = np.isfinite(m0) & np.isfinite(m14) & np.isfinite(m21)
        satisfied = finite & (m14 > m0) & (m14 > m21)
        frac = float(satisfied.mean())
        if frac < DEFAULT_COVERAGE_THRESHOLD:
            raise AssertionError(
                f"[mapc_peak_at_d14] coverage {frac*100:.1f}% < "
                f"threshold {DEFAULT_COVERAGE_THRESHOLD*100:.0f}%\n"
                f"  bound: mAPC d14 > d0 AND mAPC d14 > d21\n"
                f"  N: {m0.size} ({int(finite.sum())} finite); satisfying: "
                f"{int(satisfied.sum())}/{m0.size}"
            )

    def test_ifng_increases_by_d14(self, coverage_outputs):
        """IFNg should increase from tx_d0 to tx_d14 (CD8 reactivation)."""
        d0 = coverage_outputs.get("tx_d0", {})
        d14 = coverage_outputs.get("tx_d14", {})
        if not d0 or "IFNg" not in d0:
            pytest.skip("IFNg series unavailable")
        assert_relational_coverage(
            np.asarray(d14["IFNg"]), np.asarray(d0["IFNg"]), op=">",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="ifng_increases_tx_d0_to_d14",
        )


# ===========================================================================
# TIER 9: Treatment time-series comparisons against untreated baseline.
# Mirrors legacy TestTreatmentTimeSeriesComparison.
# ===========================================================================

class TestTreatmentTimeSeriesComparison:

    def test_k_C_Tcell_eff_higher_with_treatment(self, coverage_outputs):
        prog = coverage_outputs.get("prog_d0", {})
        tx = coverage_outputs.get("tx_d14", {})
        if "k_C_Tcell_eff" not in prog or "k_C_Tcell_eff" not in tx:
            pytest.skip("k_C_Tcell_eff observable unavailable")
        assert_relational_coverage(
            np.asarray(tx["k_C_Tcell_eff"]), np.asarray(prog["k_C_Tcell_eff"]), op=">",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="k_C_Tcell_eff_higher_with_treatment",
        )

    def test_ifng_higher_with_treatment(self, coverage_outputs):
        prog = coverage_outputs.get("prog_d10", {})  # closest to tx_d14
        tx = coverage_outputs.get("tx_d14", {})
        if not prog or "IFNg" not in prog:
            pytest.skip("IFNg comparison unavailable")
        assert_relational_coverage(
            np.asarray(tx["IFNg"]), np.asarray(prog["IFNg"]), op=">",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="ifng_higher_with_treatment_d14_vs_progd10",
        )

    def test_cd8_higher_with_treatment(self, coverage_outputs):
        prog = coverage_outputs.get("prog_d10", {})
        tx = coverage_outputs.get("tx_d14", {})
        if not prog or "CD8" not in prog:
            pytest.skip("CD8 comparison unavailable")
        assert_relational_coverage(
            np.asarray(tx["CD8"]), np.asarray(prog["CD8"]), op=">",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="cd8_higher_with_treatment_d14_vs_progd10",
        )

    def test_tumor_lower_with_treatment_at_d21(self, coverage_outputs):
        prog = coverage_outputs.get("prog_d21", {})
        tx = coverage_outputs.get("tx_d21", {})
        if "C_total" not in prog or "C_total" not in tx:
            pytest.skip("C_total comparison unavailable")
        assert_relational_coverage(
            np.asarray(tx["C_total"]), np.asarray(prog["C_total"]), op="<",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="tumor_lower_with_treatment_at_d21",
        )

    def test_treg_lower_with_treatment_at_d21(self, coverage_outputs):
        prog = coverage_outputs.get("prog_d21", {})
        tx = coverage_outputs.get("tx_d21", {})
        if "Treg" not in prog or "Treg" not in tx:
            pytest.skip("Treg comparison unavailable")
        assert_relational_coverage(
            np.asarray(tx["Treg"]), np.asarray(prog["Treg"]), op="<",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="treg_lower_with_treatment_at_d21",
        )


# ===========================================================================
# TIER 10: Hill function audit at diagnosis. Coverage version of
# test_qualitative_behaviors.TestHillFunctionAudit. Reuses HILL_AUDIT to
# parametrize over the three Hill categories:
#   - graded:           sensitive-range coverage (lo < H < hi, n-dependent)
#   - switch_high:      H > 0.5 (biological switch active in PDAC)
#   - constitutive_pdac: H > 0.8 (saturated by elevated upstream ligand)
# Hills flagged in #35 are pre-marked xfail(strict=True) so a future model
# tuning that pushes them back into range turns them green automatically.
# ===========================================================================

# Hills failing their category check across the bulk of prior draws. Sourced
# from test_qualitative_behaviors._GRADED_XFAIL / _SWITCH_XFAIL — same
# operating-point issues, just expressed in coverage form. Tracked in #35.
# Two cohorts:
#   1. Legacy median-test xfails (mirrored from test_qualitative_behaviors):
#      H_IL10, H_IL6_*, H_CCL5_Treg, H_pore_APC, H_P1_apCAF.
#   2. Coverage-view discoveries (legacy median was in-band, but bulk of
#      draws is not). Expressed as wide-prior failures; the diagnostic
#      p05/p95 in each assertion message tells the story:
#        - graded H_IL12: median 0.18 just inside sensitive lo; bulk
#          saturated low (PDAC has low IL-12) — likely miscategorized as
#          graded, candidate for constitutive_low.
#        - graded H_CXCL12_Texcl, H_pore_T, H_stiff_Texh, H_NO,
#          H_ArgI_Teff: median in-band, p05/p95 escape both sides — wide
#          priors on EC50 / pore-size / stiffness scaling.
#        - constitutive_pdac H_TGFb*: medians >0.85 (saturated as
#          intended), but ~half of draws fall below 0.8 — wide TGFb
#          secretion / EC50 priors prevent reliable saturation across
#          the prior support.
_HILL_COVERAGE_XFAIL: dict[str, str] = {
    # Cohort 1 — legacy median-test xfails
    "H_IL10":      "IL-10 EC50 too low at posterior; tracked in #35",
    "H_IL6_iCAF":  "IL-6 EC50 too low post-iCAF feedback; tracked in #35",
    "H_IL6_M2":    "IL-6 EC50 too low at posterior; tracked in #35",
    "H_IL6_MDSC":  "IL-6 EC50 too low at posterior; tracked in #35",
    "H_CCL5_Treg": "CCL5 EC50 too low at posterior; tracked in #35",
    "H_pore_APC":  "d_crit_APC too high (pore exclusion inactive); tracked in #35",
    "H_P1_apCAF":  "P1_apCAF Hill near 0 at posterior; tracked in #35",
    # Cohort 2 — coverage-view discoveries (median in-band, bulk out)
    "H_IL12":         "graded label likely wrong: IL-12 low in PDAC, bulk saturated low; tracked in #35",
    "H_CXCL12_Texcl": "wide CXCL12 / EC50 priors push bulk out of sensitive range; tracked in #35",
    "H_pore_T":       "wide collagen / pore-size priors push bulk to both extremes; tracked in #35",
    "H_stiff_Texh":   "wide stiffness scaling priors push bulk to both extremes; tracked in #35",
    "H_NO":           "borderline at N=30 (~76%); wide NO_50 prior; tracked in #35",
    "H_ArgI_Teff":    "borderline at N=30 (~79%); wide ArgI_50 prior; tracked in #35",
    "H_TGFb":         "wide TGFb secretion/EC50 priors miss saturation in ~half of draws; tracked in #35",
    "H_TGFb_Teff":    "wide TGFb secretion/EC50 priors miss saturation in ~half of draws; tracked in #35",
    "H_TGFb_APC":     "wide TGFb secretion/EC50 priors miss saturation in ~half of draws; tracked in #35",
}


def _hill_params_for(category: str) -> list:
    out = []
    for name, info in HILL_AUDIT.items():
        if info["cat"] != category:
            continue
        marks = []
        if name in _HILL_COVERAGE_XFAIL:
            marks.append(pytest.mark.xfail(
                strict=True, reason=_HILL_COVERAGE_XFAIL[name],
            ))
        out.append(pytest.param(name, info["axis"], info["n"],
                                marks=marks, id=name))
    return out


_HILL_GRADED = _hill_params_for("graded")
_HILL_SWITCH_HIGH = _hill_params_for("switch_high")
_HILL_CONSTITUTIVE = _hill_params_for("constitutive_pdac")


class TestHillFunctionAudit:
    """Coverage version of test_qualitative_behaviors.TestHillFunctionAudit.

    A median-θ Hill audit collapses three failure modes into one — value
    saturated, EC50 misaligned, or upstream species miscalibrated. The
    coverage view distinguishes them: if p05/p95 straddle the sensitive
    range but the bulk sits outside, the EC50 is the wrong order of
    magnitude (prior-structure); if every draw saturates, the upstream
    operating point is structurally off (model deficiency).
    """

    @pytest.mark.parametrize("hill_name,axis,n", _HILL_GRADED)
    def test_graded_modulator_sensitive(self, coverage_outputs, hill_name, axis, n):
        """Graded modulator H should sit in n-dependent sensitive range
        (≥``threshold`` of draws), so the pathway can respond to perturbations."""
        hill = coverage_outputs.get("hill", {})
        if hill_name not in hill:
            pytest.skip(f"{hill_name} unavailable")
        lo, hi = _sensitive_range(n)
        assert_coverage(
            np.asarray(hill[hill_name]),
            lower=lo, upper=hi,
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name=f"hill_graded_sensitive_{hill_name}",
            units=f"dimensionless (axis: {axis})",
        )

    @pytest.mark.parametrize("hill_name,axis,n", _HILL_SWITCH_HIGH)
    def test_switch_high_active(self, coverage_outputs, hill_name, axis, n):
        """Biological switch H should be active (> 0.5) in PDAC."""
        hill = coverage_outputs.get("hill", {})
        if hill_name not in hill:
            pytest.skip(f"{hill_name} unavailable")
        assert_coverage(
            np.asarray(hill[hill_name]),
            lower=0.5,
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name=f"hill_switch_active_{hill_name}",
            units=f"dimensionless (axis: {axis})",
        )

    @pytest.mark.parametrize("hill_name,axis,n", _HILL_CONSTITUTIVE)
    def test_constitutive_pdac_saturated(self, coverage_outputs, hill_name, axis, n):
        """Constitutively-elevated PDAC axis should saturate (H > 0.8) at
        diagnosis. Failure means upstream ligand has dropped >5× below EC50,
        i.e. the secretion/clearance balance is structurally broken."""
        hill = coverage_outputs.get("hill", {})
        if hill_name not in hill:
            pytest.skip(f"{hill_name} unavailable")
        assert_coverage(
            np.asarray(hill[hill_name]),
            lower=0.8,
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name=f"hill_constitutive_saturated_{hill_name}",
            units=f"dimensionless (axis: {axis})",
        )


# ===========================================================================
# TIER 11: Directional perturbation coverage. Coverage versions of legacy
# TestDirectionalPerturbations / TestCascadeCoherence / TestParameterSensitivity.
# Each perturbation zeroes a small set of priors-CSV columns (see
# _cpp_helper.PERTURBATIONS), routes through evolve_to_diagnosis under
# the blockade, and snapshots at d30. Tests compare to prog_d30 (the
# unperturbed reference) and assert directional shifts in the bulk of
# prior draws.
# ===========================================================================


def _ratio(num: np.ndarray, den: np.ndarray) -> np.ndarray:
    return _safe_div(num, den)


class TestDirectionalPerturbations:
    """Coverage version of legacy TestDirectionalPerturbations.

    Each pathway is zeroed at the rate-constant level (see PERTURBATIONS in
    _cpp_helper) and the model is evolved to diagnosis under the blockade.
    Tests compare pert_<id> at d30 to prog_d30 for the expected directional
    consequence.
    """

    def test_tgfb_blockade_shifts_caf_balance(self, coverage_outputs):
        """TGFb blockade should increase the iCAF fraction (loss of myCAF
        differentiation drive — Biffi 2019)."""
        ref = coverage_outputs.get("prog_d30", {})
        pert = coverage_outputs.get("pert_tgfb", {})
        if not pert or "iCAF" not in pert:
            pytest.skip("pert_tgfb unavailable")
        ref_frac = _ratio(np.asarray(ref["iCAF"]),
                          np.asarray(ref["iCAF"]) + np.asarray(ref["myCAF"]))
        pert_frac = _ratio(np.asarray(pert["iCAF"]),
                           np.asarray(pert["iCAF"]) + np.asarray(pert["myCAF"]))
        assert_relational_coverage(
            pert_frac, ref_frac, op=">",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="tgfb_blockade_increases_icaf_fraction",
        )

    def test_cxcl12_blockade_increases_cd8(self, coverage_outputs):
        """CXCL12 blockade should increase V_T.CD8 (loss of T cell exclusion
        barrier — Feig 2013)."""
        ref = coverage_outputs.get("prog_d30", {})
        pert = coverage_outputs.get("pert_cxcl12", {})
        if not pert or "CD8" not in pert:
            pytest.skip("pert_cxcl12 unavailable")
        assert_relational_coverage(
            np.asarray(pert["CD8"]), np.asarray(ref["CD8"]), op=">",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="cxcl12_blockade_increases_cd8",
        )

    def test_il10_blockade_shifts_macrophage_polarization(self, coverage_outputs):
        """IL-10 blockade should increase the M1/M2 ratio (loss of M2-skewing
        suppression — Mantovani 2004)."""
        ref = coverage_outputs.get("prog_d30", {})
        pert = coverage_outputs.get("pert_il10", {})
        if not pert or "Mac_M1" not in pert:
            pytest.skip("pert_il10 unavailable")
        ref_ratio = _safe_div(np.asarray(ref["Mac_M1"]), np.asarray(ref["Mac_M2"]))
        pert_ratio = _safe_div(np.asarray(pert["Mac_M1"]), np.asarray(pert["Mac_M2"]))
        assert_relational_coverage(
            pert_ratio, ref_ratio, op=">",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="il10_blockade_increases_m1_m2_ratio",
        )

    def test_ecm_blockade_reduces_stroma(self, coverage_outputs):
        """ECM-deposition blockade (k_col_myCAF_sec=0) should reduce collagen
        (degradation clears existing — Provenzano 2012)."""
        ref = coverage_outputs.get("prog_d30", {})
        pert = coverage_outputs.get("pert_ecm", {})
        if not pert or "collagen" not in pert:
            pytest.skip("pert_ecm unavailable")
        assert_relational_coverage(
            np.asarray(pert["collagen"]), np.asarray(ref["collagen"]), op="<",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="ecm_blockade_reduces_collagen",
        )

    def test_ifng_blockade_shifts_macrophages_to_m2(self, coverage_outputs):
        """IFNg blockade should decrease the M1/M2 ratio (loss of M2->M1
        repolarization — Mills 2000, Murray 2014)."""
        ref = coverage_outputs.get("prog_d30", {})
        pert = coverage_outputs.get("pert_ifng", {})
        if not pert or "Mac_M1" not in pert:
            pytest.skip("pert_ifng unavailable")
        ref_ratio = _safe_div(np.asarray(ref["Mac_M1"]), np.asarray(ref["Mac_M2"]))
        pert_ratio = _safe_div(np.asarray(pert["Mac_M1"]), np.asarray(pert["Mac_M2"]))
        assert_relational_coverage(
            pert_ratio, ref_ratio, op="<",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="ifng_blockade_decreases_m1_m2_ratio",
        )


class TestCascadeCoherence:
    """Coverage version of legacy TestCascadeCoherence — coupled-pathway
    coherence checks. Reuses the same pert_* snapshots as TestDirectional-
    Perturbations; each test asserts a *downstream* effect of the same
    perturbation (e.g. TGFb blockade → less ECM, fewer Tregs)."""

    def test_ecm_tgfb_coupling(self, coverage_outputs):
        """TGFb blockade should reduce collagen (TGFb → myCAF → collagen)."""
        ref = coverage_outputs.get("prog_d30", {})
        pert = coverage_outputs.get("pert_tgfb", {})
        if not pert or "collagen" not in pert:
            pytest.skip("pert_tgfb unavailable")
        assert_relational_coverage(
            np.asarray(pert["collagen"]), np.asarray(ref["collagen"]), op="<",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="tgfb_blockade_reduces_collagen",
        )

    @pytest.mark.xfail(strict=True, reason=(
        "Evolve-with-blockade form: TME compensates (apCAF-induced Tregs, "
        "CCL5 recruitment) once TGFb-driven CD8 suppression is also gone, "
        "leaving Tregs not reduced (50% coverage at N=100, median direction "
        "flipped). Legacy MATLAB used a post-evolve protocol that this port "
        "doesn't currently support. Tracked in #67."
    ))
    def test_tgfb_blockade_reduces_tregs(self, coverage_outputs):
        """TGFb blockade should reduce V_T.Treg (TGFb is a primary Treg
        differentiation/survival signal)."""
        ref = coverage_outputs.get("prog_d30", {})
        pert = coverage_outputs.get("pert_tgfb", {})
        if not pert or "Treg" not in pert:
            pytest.skip("pert_tgfb unavailable")
        assert_relational_coverage(
            np.asarray(pert["Treg"]), np.asarray(ref["Treg"]), op="<",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="tgfb_blockade_reduces_tregs",
        )

    def test_il10_blockade_reduces_m2(self, coverage_outputs):
        """IL-10 blockade should reduce V_T.Mac_M2 (loss of M2-promoting
        signal)."""
        ref = coverage_outputs.get("prog_d30", {})
        pert = coverage_outputs.get("pert_il10", {})
        if not pert or "Mac_M2" not in pert:
            pytest.skip("pert_il10 unavailable")
        assert_relational_coverage(
            np.asarray(pert["Mac_M2"]), np.asarray(ref["Mac_M2"]), op="<",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="il10_blockade_reduces_mac_m2",
        )

    def test_cxcl12_blockade_increases_cd8_cascade(self, coverage_outputs):
        """CXCL12 blockade should increase V_T.CD8 via H_CXCL12_Texcl exclusion
        relief — duplicate of TestDirectionalPerturbations test, kept here
        because the legacy file kept the cascade-coherence redundancy."""
        ref = coverage_outputs.get("prog_d30", {})
        pert = coverage_outputs.get("pert_cxcl12", {})
        if not pert or "CD8" not in pert:
            pytest.skip("pert_cxcl12 unavailable")
        assert_relational_coverage(
            np.asarray(pert["CD8"]), np.asarray(ref["CD8"]), op=">",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="cxcl12_blockade_increases_cd8_cascade",
        )


class TestParameterSensitivity:
    """Coverage version of legacy TestParameterSensitivity — smoke tests for
    parameter→species coupling. Currently a single test (legacy class is
    sparsely populated)."""

    def test_ecm_blockade_improves_apc_migration(self, coverage_outputs):
        """ECM-deposition blockade should reduce collagen, which feeds the
        H_pore_APC migration-inhibition Hill. Asserted at the upstream
        (collagen) level — the Hill check is implicit through the parameter
        sensitivity chain."""
        ref = coverage_outputs.get("prog_d30", {})
        pert = coverage_outputs.get("pert_ecm", {})
        if not pert or "collagen" not in pert:
            pytest.skip("pert_ecm unavailable")
        assert_relational_coverage(
            np.asarray(pert["collagen"]), np.asarray(ref["collagen"]), op="<",
            threshold=DEFAULT_COVERAGE_THRESHOLD,
            name="ecm_blockade_reduces_collagen_sensitivity",
        )
