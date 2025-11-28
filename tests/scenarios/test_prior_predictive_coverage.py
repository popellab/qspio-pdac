"""Tests for prior predictive coverage of test statistics.

These tests verify that prior predictive simulations produce 95% confidence
intervals that cover the observed test statistic values. This is a fundamental
validation that the priors are calibrated appropriately for the observed data.

Usage:
    # Run slow tests (includes these):
    pytest -m slow

    # Skip slow tests (default):
    pytest -m "not slow"
"""

import pytest
import numpy as np
import pandas as pd
from pathlib import Path


# Paths relative to repo root
REPO_ROOT = Path(__file__).parent.parent.parent
PRIORS_CSV = REPO_ROOT / "scenarios" / "priors" / "baseline_no_treatment.csv"
TEST_STATS_CSV = REPO_ROOT / "scenarios" / "test_statistics" / "baseline_no_treatment.csv"
MODEL_SCRIPT = "immune_oncology_model_PDAC"
MODEL_VERSION = "baseline_pdac_ppc_test"

# Number of simulations for prior predictive check
# More simulations = more stable 95% CI estimates, but slower
N_PRIOR_PREDICTIVE_SIMS = 200


@pytest.mark.slow
class TestPriorPredictiveCoverage:
    """Test that 95% CI from prior predictive simulations covers observed values.

    These tests run actual MATLAB QSP simulations and can take several minutes.
    They are marked as 'slow' and will be skipped unless explicitly run with:
        pytest -m slow
    """

    @pytest.fixture(scope="class")
    def coverage_table(self) -> pd.DataFrame:
        """Run prior predictive simulations and compute coverage table.

        This fixture is scoped to the class to avoid re-running simulations
        for each test method.

        Returns:
            DataFrame with columns: test_statistic_id, median, observed,
            pct_diff, ci_lower, ci_upper, covers_observed
        """
        # Import here to avoid import errors when qsp_hpc is not installed
        from qsp_hpc import QSPSimulator

        # Verify files exist
        if not PRIORS_CSV.exists():
            pytest.skip(f"Priors file not found: {PRIORS_CSV}")
        if not TEST_STATS_CSV.exists():
            pytest.skip(f"Test statistics file not found: {TEST_STATS_CSV}")

        # Create simulator
        qsp_sim = QSPSimulator(
            test_stats_csv=str(TEST_STATS_CSV),
            priors_csv=str(PRIORS_CSV),
            model_script=MODEL_SCRIPT,
            model_version=MODEL_VERSION,
            project_name="pdac_2025",
            use_hpc=False,  # Run locally for tests
        )

        # Run prior predictive simulations
        # This samples from the prior and runs MATLAB simulations
        theta, x = qsp_sim(N_PRIOR_PREDICTIVE_SIMS)

        # Load test statistics metadata
        test_stats_df = pd.read_csv(TEST_STATS_CSV)

        # Compute coverage table using the new method
        coverage_df = qsp_sim.compute_test_statistics_table(
            test_stats=x,
            test_stats_df=test_stats_df,
            n_sims=N_PRIOR_PREDICTIVE_SIMS,
        )

        return coverage_df

    def test_all_observed_covered_by_95ci(self, coverage_table: pd.DataFrame):
        """All observed test statistics should fall within the prior predictive 95% CI.

        This is the core prior predictive check. If a test statistic's observed
        value falls outside the 95% CI of prior predictive simulations, it
        indicates that the prior is miscalibrated for that observable.
        """
        # Filter to only rows with valid coverage assessment
        valid_rows = coverage_table[
            ~coverage_table["observed"].isna() & ~coverage_table["ci_lower"].isna()
        ]

        not_covered = valid_rows[~valid_rows["covers_observed"]]

        if not not_covered.empty:
            # Build detailed error message
            details = not_covered[
                ["test_statistic_id", "observed", "ci_lower", "ci_upper", "median"]
            ].copy()
            details["gap"] = details.apply(
                lambda r: (
                    r["observed"] - r["ci_upper"]
                    if r["observed"] > r["ci_upper"]
                    else r["ci_lower"] - r["observed"]
                ),
                axis=1,
            )

            msg = (
                f"\n{len(not_covered)} test statistic(s) have 95% CI that do not "
                f"cover observed values:\n\n{details.to_string(index=False)}\n\n"
                f"This indicates the priors may be miscalibrated for these observables."
            )
            pytest.fail(msg)

    def test_no_nan_medians(self, coverage_table: pd.DataFrame):
        """No test statistics should have NaN median values from simulations.

        NaN medians indicate that all simulations failed to compute that
        observable, which suggests a problem with the test statistic code
        or the model configuration.
        """
        nan_medians = coverage_table[coverage_table["median"].isna()]

        if not nan_medians.empty:
            pytest.fail(
                f"Test statistics with NaN medians (all simulations failed):\n"
                f"{nan_medians['test_statistic_id'].tolist()}"
            )

    def test_reasonable_percentage_differences(self, coverage_table: pd.DataFrame):
        """Check that median simulated values are reasonably close to observed.

        While the 95% CI coverage is the primary check, extremely large
        percentage differences (even if covered) may indicate issues.
        """
        valid_rows = coverage_table[~coverage_table["pct_diff"].isna()]

        # Flag statistics with >1000% difference (10x off)
        extreme_diff = valid_rows[valid_rows["pct_diff"].abs() > 1000]

        if not extreme_diff.empty:
            details = extreme_diff[
                ["test_statistic_id", "median", "observed", "pct_diff"]
            ]
            pytest.fail(
                f"Test statistics with extreme (>1000%) percentage difference:\n"
                f"{details.to_string(index=False)}\n\n"
                f"While these may still be covered by 95% CI, the large difference "
                f"suggests the prior mode may need adjustment."
            )

    def test_coverage_summary(self, coverage_table: pd.DataFrame):
        """Log coverage summary for visibility (informational, does not fail)."""
        valid_rows = coverage_table[
            ~coverage_table["observed"].isna() & ~coverage_table["ci_lower"].isna()
        ]

        covered_count = valid_rows["covers_observed"].sum()
        total_count = len(valid_rows)
        coverage_pct = (covered_count / total_count * 100) if total_count > 0 else 0

        print(f"\n{'='*60}")
        print(f"Prior Predictive Coverage Summary")
        print(f"{'='*60}")
        print(f"Total test statistics: {len(coverage_table)}")
        print(f"Valid for coverage assessment: {total_count}")
        print(f"Covered by 95% CI: {covered_count}/{total_count} ({coverage_pct:.1f}%)")
        print(f"NaN medians: {coverage_table['median'].isna().sum()}")
        print(f"{'='*60}")

        # This test always passes - it's just for logging
        assert True
