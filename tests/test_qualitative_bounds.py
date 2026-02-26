"""Tests for qualitative bounds YAML schema, PMID/DOI provenance.

Fast tests (no network):
    pytest tests/test_qualitative_bounds.py -m "not slow"

DOI/PMID validation (network required, ~1 req/sec):
    pytest tests/test_qualitative_bounds.py -m slow -v
"""

import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from metadata.qualitative_bounds import (
    load_bounds,
    validate_all_provenance,
    check_snapshot_bounds,
    is_valid_snapshot,
    filter_valid_snapshots,
    BoundCheckResult,
    SNAPSHOT_OBSERVABLES,
    VOL_CELL_ML,
)

BOUNDS = load_bounds()


# ---------------------------------------------------------------------------
# Fast schema tests
# ---------------------------------------------------------------------------


class TestBoundsSchema:
    """Verify the YAML loads, validates, and covers expected categories."""

    def test_loads_without_error(self):
        assert len(BOUNDS) > 0

    def test_no_duplicate_ids(self):
        # load_bounds raises on duplicates; this confirms it didn't
        assert len(BOUNDS) == len(set(BOUNDS.keys()))

    def test_every_bound_has_rationale(self):
        for bid, b in BOUNDS.items():
            assert b.rationale.strip(), f"{bid}: empty rationale"

    def test_lower_le_upper_when_both_set(self):
        for bid, b in BOUNDS.items():
            if b.lower is not None and b.upper is not None:
                assert b.lower <= b.upper, (
                    f"{bid}: lower ({b.lower}) > upper ({b.upper})"
                )

    def test_expected_categories_present(self):
        cats = {b.category for b in BOUNDS.values()}
        for expected in [
            "baseline_tme",
            "clinical_range",
            "cell_composition",
            "temporal_dynamics",
            "treatment_response",
            "qss_consistency",
        ]:
            assert expected in cats, f"Missing category: {expected}"

    def test_all_biology_bounds_have_source(self):
        """Every bound except pure numerical checks should have a source."""
        no_source = [
            bid
            for bid, b in BOUNDS.items()
            if b.primary_data_source is None
            and b.category != "qss_consistency"
        ]
        assert no_source == [], (
            f"Bounds without primary_data_source: {no_source}"
        )

    def test_null_doi_bounds_have_pmid(self):
        """Every biology bound with doi=null must have a pmid."""
        missing = [
            bid
            for bid, b in BOUNDS.items()
            if b.primary_data_source is not None
            and b.primary_data_source.doi is None
            and b.pmid is None
        ]
        assert missing == [], (
            f"Bounds with null DOI and no PMID: {missing}"
        )

    def test_pmid_format(self):
        """PMIDs should be numeric strings."""
        for bid, b in BOUNDS.items():
            if b.pmid is not None:
                assert b.pmid.isdigit(), (
                    f"{bid}: pmid '{b.pmid}' is not numeric"
                )


# ---------------------------------------------------------------------------
# Slow DOI validation (network)
# ---------------------------------------------------------------------------


def _bounds_with_doi():
    """Parametrize list of bound_ids that have a resolvable DOI."""
    return [
        pytest.param(bid, id=bid)
        for bid, b in BOUNDS.items()
        if b.primary_data_source and b.primary_data_source.doi
    ]


@pytest.mark.slow
class TestDOIValidation:
    """Resolve each DOI via CrossRef and check metadata matches."""

    @pytest.mark.parametrize("bid", _bounds_with_doi())
    def test_doi_resolves_and_matches(self, bid):
        result = BOUNDS[bid].validate_provenance()
        assert result.ok, (
            f"{bid}: provenance validation failed — {result.errors}"
        )
        if result.warnings:
            print(f"  {bid} warnings: {result.warnings}")


# ---------------------------------------------------------------------------
# Slow PMID validation (network)
# ---------------------------------------------------------------------------


def _bounds_with_pmid():
    """Parametrize list of bound_ids that have a PMID."""
    return [
        pytest.param(bid, id=bid)
        for bid, b in BOUNDS.items()
        if b.pmid is not None
    ]


@pytest.mark.slow
class TestPMIDValidation:
    """Resolve each PMID via NCBI and check metadata matches."""

    @pytest.mark.parametrize("bid", _bounds_with_pmid())
    def test_pmid_resolves_and_matches(self, bid):
        result = BOUNDS[bid].validate_provenance()
        assert result.ok, (
            f"{bid}: provenance validation failed — {result.errors}"
        )
        if result.warnings:
            print(f"  {bid} warnings: {result.warnings}")


# ---------------------------------------------------------------------------
# Fast snapshot checker tests
# ---------------------------------------------------------------------------

# Species dict that satisfies all 19 snapshot bounds (values from cached sim).
_GOOD_SPECIES = {
    "CD8": 858660619.0,
    "CD8_exh": 380031770.0,
    "Treg": 225589162.0,
    "C1": 763948633.0,
    "V_T": 17.19,
    "cDC1": 2533786.91,
    "cDC2": 11850078.8,
    "mcDC1": 181777.58,
    "mcDC2": 637609.46,
    "pO2": 2.60,
    "glc": 316.89,
    "lactate": 24149.70,
    "VEGF": 11530.10,
    "HIF": 0.878,
    "aPSC_total": 1702399750.0,
    "C_total": 763948633.0,
    "myCAF": 1267672100.0,
    "iCAF": 427426495.0,
    "apCAF": 7301155.4,
    "Mac_M1": 108228911.0,
    "Mac_M2": 197186917.0,
    "T_total": 1084620510.0,
}


class TestSnapshotChecker:
    """Unit tests for the snapshot bounds checking functions."""

    def test_passing_species_dict(self):
        """Known-good species dict passes all snapshot bounds."""
        results = check_snapshot_bounds(_GOOD_SPECIES, bounds=BOUNDS)
        failures = [r for r in results if not r.passed]
        assert not failures, (
            "Expected all to pass:\n"
            + "\n".join(f"  {r.bound_id}: {r.message}" for r in failures)
        )

    def test_failing_species_dict_high_pO2(self):
        """Species dict with pO2 above clinical max fails pO2 bound."""
        bad = {**_GOOD_SPECIES, "pO2": 999.0}
        results = check_snapshot_bounds(bad, bounds=BOUNDS)
        pO2_results = [r for r in results if "pO2" in r.bound_id]
        assert any(not r.passed for r in pO2_results), (
            "pO2=999 should violate at least one pO2 bound"
        )

    def test_failing_species_dict_zero_lactate(self):
        """Species dict with zero lactate fails lactate_min_diagnosis."""
        bad = {**_GOOD_SPECIES, "lactate": 0.0}
        results = check_snapshot_bounds(bad, bounds=BOUNDS)
        lac_fails = [r for r in results if not r.passed and "lactate" in r.bound_id]
        assert len(lac_fails) > 0, "lactate=0 should fail lactate lower bounds"

    def test_failing_species_dict_high_cd8_treg_ratio(self):
        """Very high CD8:Treg ratio should fail cd8_treg_ratio_max_diagnosis."""
        bad = {**_GOOD_SPECIES, "CD8": 1e12, "Treg": 1.0}
        results = check_snapshot_bounds(bad, bounds=BOUNDS)
        ratio_fails = [r for r in results if not r.passed and "cd8_treg_ratio" in r.bound_id]
        assert len(ratio_fails) > 0, "CD8:Treg=1e12 should fail ratio bound"

    def test_missing_species_skipped(self):
        """Missing species -> bound is skipped (not failed)."""
        minimal = {"pO2": 2.6}  # Only pO2 present
        results = check_snapshot_bounds(minimal, bounds=BOUNDS)
        for r in results:
            if "pO2" not in r.bound_id:
                assert r.passed, (
                    f"{r.bound_id} should be skipped (passed=True) "
                    f"when required species are missing, got: {r.message}"
                )

    def test_empty_species_dict_all_skipped(self):
        """Empty dict -> all bounds skipped, none failed."""
        results = check_snapshot_bounds({}, bounds=BOUNDS)
        assert all(r.passed for r in results)

    def test_is_valid_snapshot_true(self):
        """is_valid_snapshot returns True for good data."""
        assert is_valid_snapshot(_GOOD_SPECIES, bounds=BOUNDS)

    def test_is_valid_snapshot_false(self):
        """is_valid_snapshot returns False when a bound is violated."""
        bad = {**_GOOD_SPECIES, "pO2": 999.0}
        assert not is_valid_snapshot(bad, bounds=BOUNDS)

    def test_filter_valid_snapshots(self):
        """filter_valid_snapshots returns correct indices."""
        bad = {**_GOOD_SPECIES, "pO2": 999.0}
        dicts = [_GOOD_SPECIES, bad, _GOOD_SPECIES]
        valid = filter_valid_snapshots(dicts, bounds=BOUNDS)
        assert valid == [0, 2]

    def test_result_dataclass_fields(self):
        """BoundCheckResult has expected fields."""
        results = check_snapshot_bounds(_GOOD_SPECIES, bounds=BOUNDS)
        r = results[0]
        assert isinstance(r, BoundCheckResult)
        assert isinstance(r.bound_id, str)
        assert isinstance(r.value, float)
        assert isinstance(r.passed, bool)
        assert isinstance(r.message, str)

    def test_snapshot_observables_count(self):
        """Registry should have exactly 19 entries."""
        assert len(SNAPSHOT_OBSERVABLES) == 19