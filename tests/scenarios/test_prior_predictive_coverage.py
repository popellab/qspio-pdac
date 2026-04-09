"""Tests for prior predictive coverage of test statistics.

These tests verify that prior predictive simulations produce 95% confidence
intervals that cover the observed test statistic values.

Usage:
    pytest -m slow tests/scenarios/test_prior_predictive_coverage.py -v
"""

import pytest
import pandas as pd
from pathlib import Path

REPO_ROOT = Path(__file__).parent.parent.parent
PRIORS_CSV = REPO_ROOT / "scenarios" / "pdac_priors.csv"
SPECIES_UNITS_FILE = REPO_ROOT / "batch_jobs" / "input_data" / "species_units.json"
MODEL_SCRIPT = "immune_oncology_model_PDAC"
N_SIMS = 25

SCENARIOS = {
    "baseline": {
        "test_stats_csv": REPO_ROOT / "scenarios" / "test_statistics" / "baseline_no_treatment.csv",
        "scenario": "baseline_no_treatment",
        "model_version": "baseline_ppc_test",
    },
    "gvax_nivo_zheng2022": {
        "test_stats_csv": REPO_ROOT / "scenarios" / "test_statistics" / "gvax_nivo_neoadjuvant_zheng2022.csv",
        "scenario": "gvax_nivo_neoadjuvant_zheng2022",
        "model_version": "gvax_nivo_zheng_ppc_test",
    },
}


@pytest.fixture(scope="module", params=list(SCENARIOS.keys()))
def coverage_result(request):
    """Run prior predictive simulations and compute coverage table for each scenario."""
    from qsp_hpc import QSPSimulator

    scenario_name = request.param
    config = SCENARIOS[scenario_name]

    if not PRIORS_CSV.exists():
        pytest.skip(f"Priors file not found: {PRIORS_CSV}")
    if not config["test_stats_csv"].exists():
        pytest.skip(f"Test statistics file not found: {config['test_stats_csv']}")

    qsp_sim = QSPSimulator(
        test_stats_csv=str(config["test_stats_csv"]),
        species_units_file=str(SPECIES_UNITS_FILE),
        priors_csv=str(PRIORS_CSV),
        model_script=MODEL_SCRIPT,
        model_version=config["model_version"],
        scenario=config["scenario"],
        project_root=str(REPO_ROOT),
    )

    _, x = qsp_sim.run_local_simulation(n_sims=N_SIMS)
    test_stats_df = pd.read_csv(config["test_stats_csv"])
    coverage_df = qsp_sim.compute_test_statistics_table(
        test_stats=x, test_stats_df=test_stats_df, n_sims=N_SIMS
    )

    return scenario_name, coverage_df


@pytest.mark.matlab
class TestPriorPredictiveCoverage:
    """Test that 95% CI from prior predictive simulations covers observed values."""

    def test_all_observed_covered_by_95ci(self, coverage_result):
        scenario_name, coverage_df = coverage_result
        valid = coverage_df[~coverage_df["observed"].isna() & ~coverage_df["ci_lower"].isna()]
        not_covered = valid[~valid["covers_observed"]]

        if not not_covered.empty:
            details = not_covered[["test_statistic_id", "observed", "ci_lower", "ci_upper", "median"]].copy()
            details["gap"] = details.apply(
                lambda r: r["observed"] - r["ci_upper"] if r["observed"] > r["ci_upper"] else r["ci_lower"] - r["observed"],
                axis=1,
            )
            pytest.fail(f"\n[{scenario_name}] {len(not_covered)} not covered:\n\n{details.to_string(index=False)}")

    def test_no_nan_medians(self, coverage_result):
        scenario_name, coverage_df = coverage_result
        nan_medians = coverage_df[coverage_df["median"].isna()]

        if not nan_medians.empty:
            pytest.fail(f"[{scenario_name}] NaN medians: {nan_medians['test_statistic_id'].tolist()}")

    def test_reasonable_log_ratios(self, coverage_result):
        scenario_name, coverage_df = coverage_result
        valid = coverage_df[~coverage_df["log_ratio"].isna()]
        # |log_ratio| > 3 means >1000x difference (10^3)
        extreme = valid[valid["log_ratio"].abs() > 3]

        if not extreme.empty:
            details = extreme[["test_statistic_id", "median", "observed", "log_ratio"]]
            pytest.fail(f"[{scenario_name}] >1000x difference:\n{details.to_string(index=False)}")

    def test_coverage_summary(self, coverage_result):
        scenario_name, coverage_df = coverage_result
        valid = coverage_df[~coverage_df["observed"].isna() & ~coverage_df["ci_lower"].isna()]
        covered = valid["covers_observed"].sum()
        total = len(valid)

        print(f"\n[{scenario_name}] Covered: {covered}/{total} ({100*covered/total:.1f}%)")
        assert True
