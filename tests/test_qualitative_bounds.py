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

from metadata.qualitative_bounds import load_bounds, validate_all_provenance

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