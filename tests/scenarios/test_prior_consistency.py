"""Tests for prior distribution consistency.

These tests verify that the prior CSV files have internally consistent values.

Usage:
    pytest tests/scenarios/test_prior_consistency.py
"""

import pytest
import numpy as np
import pandas as pd
from pathlib import Path


REPO_ROOT = Path(__file__).parent.parent.parent
PRIORS_CSV = REPO_ROOT / "scenarios" / "pdac_priors.csv"


class TestPriorConsistency:
    """Test that prior CSV files have internally consistent values."""

    @pytest.fixture(scope="class")
    def priors_df(self) -> pd.DataFrame:
        """Load the priors CSV file."""
        if not PRIORS_CSV.exists():
            pytest.skip(f"Priors file not found: {PRIORS_CSV}")
        return pd.read_csv(PRIORS_CSV)

    def test_lognormal_expected_value_matches_median(self, priors_df: pd.DataFrame):
        """For lognormal distributions, expected_value should equal exp(mu).

        The median of a lognormal distribution is exp(mu).
        """
        lognormal_priors = priors_df[priors_df["distribution"] == "lognormal"].copy()

        if lognormal_priors.empty:
            pytest.skip("No lognormal priors found")

        lognormal_priors["computed_median"] = np.exp(lognormal_priors["dist_param1"])

        lognormal_priors["rel_error"] = np.abs(
            lognormal_priors["expected_value"] - lognormal_priors["computed_median"]
        ) / lognormal_priors["expected_value"]

        # Allow 1% relative error for floating point
        tolerance = 0.01
        mismatches = lognormal_priors[lognormal_priors["rel_error"] >= tolerance]

        if not mismatches.empty:
            details = mismatches[[
                "name", "expected_value", "dist_param1", "computed_median", "rel_error"
            ]].copy()
            details.columns = ["name", "expected", "mu", "exp(mu)", "rel_error"]

            pytest.fail(
                f"\n{len(mismatches)} lognormal prior(s) have expected_value that doesn't "
                f"match median exp(mu):\n\n"
                f"{details.to_string(index=False)}\n\n"
                f"The mu (dist_param1) value should be ln(expected_value)."
            )
