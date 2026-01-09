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
PRIORS_FILES = [
    REPO_ROOT / "scenarios" / "pdac_priors.csv",
    REPO_ROOT / "scenarios" / "pdac_priors_wide.csv",
    REPO_ROOT / "scenarios" / "pdac_priors_tuned.csv",
]


class TestPriorConsistency:
    """Test that prior CSV files have internally consistent values."""

    @pytest.fixture(scope="class", params=PRIORS_FILES, ids=lambda p: p.name)
    def priors_df(self, request) -> pd.DataFrame:
        """Load each priors CSV file."""
        priors_file = request.param
        if not priors_file.exists():
            pytest.skip(f"Priors file not found: {priors_file}")
        return pd.read_csv(priors_file)

    def test_lognormal_median_matches_exp_mu(self, priors_df: pd.DataFrame):
        """For lognormal distributions, median should equal exp(mu).

        The median of a lognormal distribution is exp(mu).
        """
        lognormal_priors = priors_df[priors_df["distribution"] == "lognormal"].copy()

        if lognormal_priors.empty:
            pytest.skip("No lognormal priors found")

        lognormal_priors["computed_median"] = np.exp(lognormal_priors["dist_param1"])

        lognormal_priors["rel_error"] = np.abs(
            lognormal_priors["median"] - lognormal_priors["computed_median"]
        ) / lognormal_priors["median"]

        # Allow 1% relative error for floating point
        tolerance = 0.01
        mismatches = lognormal_priors[lognormal_priors["rel_error"] >= tolerance]

        if not mismatches.empty:
            details = mismatches[[
                "name", "median", "dist_param1", "computed_median", "rel_error"
            ]].copy()
            details.columns = ["name", "median", "mu", "exp(mu)", "rel_error"]

            pytest.fail(
                f"\n{len(mismatches)} lognormal prior(s) have median that doesn't "
                f"match exp(mu):\n\n"
                f"{details.to_string(index=False)}\n\n"
                f"The mu (dist_param1) value should be ln(median)."
            )
