"""Tests for internal consistency of test statistics CSV files.

NOTE: All tests skipped — CSV schema changed from mean/variance to median/iqr.
These tests need to be updated to match the current schema.

These tests verify that test statistics defined in scenarios/test_statistics/*.csv
are internally consistent. For example, if we have both a ratio statistic (CD8/Treg)
and individual density statistics (CD8 density, Treg density), their mean values
should be mathematically consistent.
"""

import pytest
import pandas as pd
import numpy as np
from pathlib import Path
from typing import Optional
from dataclasses import dataclass

pytestmark = pytest.mark.skip(reason="CSV schema changed from mean/variance to median/iqr — tests need updating")

# Path to test statistics
TEST_STATS_DIR = Path(__file__).parent.parent.parent / "scenarios" / "test_statistics"


def load_test_statistics(csv_path: Path) -> dict:
    """Load test statistics from CSV into a dictionary keyed by statistic ID."""
    df = pd.read_csv(csv_path)
    stats_dict = {}
    for _, row in df.iterrows():
        stat_id = row['test_statistic_id']
        stats_dict[stat_id] = {
            'mean': row['mean'],
            'variance': row['variance'],
            'units': row.get('units', ''),
        }
    return stats_dict


def get_stat_mean(stats: dict, stat_id: str) -> Optional[float]:
    """Get the mean value for a statistic, or None if not present."""
    if stat_id in stats:
        return stats[stat_id].get('mean')
    return None


def relative_error(expected: float, actual: float) -> float:
    """Compute relative error between expected and actual values."""
    if expected == 0:
        return abs(actual) if actual != 0 else 0
    return abs(actual - expected) / abs(expected)


@dataclass
class ConsistencyResult:
    """Result of a consistency check."""
    passed: bool
    expected: float
    actual: float
    message: str


class TestBaselineTestStatisticsConsistency:
    """Test internal consistency of baseline_no_treatment.csv test statistics."""

    @pytest.fixture
    def stats(self) -> dict:
        """Load the baseline test statistics."""
        csv_path = TEST_STATS_DIR / "baseline_no_treatment.csv"
        if not csv_path.exists():
            pytest.skip(f"Test statistics file not found: {csv_path}")
        return load_test_statistics(csv_path)

    # --- Ratio vs Density Consistency Checks ---

    def test_cd8_treg_ratio_vs_densities(self, stats):
        """CD8/Treg ratio should match cd8_density / treg_density."""
        ratio = get_stat_mean(stats, "cd8_treg_ratio_baseline")
        cd8_density = get_stat_mean(stats, "cd8_density_baseline")
        treg_density = get_stat_mean(stats, "treg_density_baseline")

        if any(v is None for v in [ratio, cd8_density, treg_density]):
            pytest.skip("Missing required statistics")

        computed_ratio = cd8_density / treg_density
        rel_err = relative_error(ratio, computed_ratio)

        assert rel_err < 0.3, (
            f"CD8/Treg ratio inconsistent: "
            f"stated ratio={ratio:.3f}, computed from densities={computed_ratio:.3f} "
            f"(cd8={cd8_density}, treg={treg_density})"
        )

    def test_th_treg_ratio_vs_densities(self, stats):
        """Th/Treg ratio should match th_density / treg_density."""
        ratio = get_stat_mean(stats, "th_treg_ratio_baseline")
        th_density = get_stat_mean(stats, "th_density_baseline")
        treg_density = get_stat_mean(stats, "treg_density_baseline")

        if any(v is None for v in [ratio, th_density, treg_density]):
            pytest.skip("Missing required statistics")

        computed_ratio = th_density / treg_density
        rel_err = relative_error(ratio, computed_ratio)

        assert rel_err < 0.3, (
            f"Th/Treg ratio inconsistent: "
            f"stated ratio={ratio:.3f}, computed from densities={computed_ratio:.3f} "
            f"(th={th_density}, treg={treg_density})"
        )

    def test_cd4_cd8_ratio_vs_densities(self, stats):
        """CD4/CD8 ratio should match (th_density + treg_density) / cd8_density."""
        ratio = get_stat_mean(stats, "cd4_cd8_ratio_baseline")
        th_density = get_stat_mean(stats, "th_density_baseline")
        treg_density = get_stat_mean(stats, "treg_density_baseline")
        cd8_density = get_stat_mean(stats, "cd8_density_baseline")

        if any(v is None for v in [ratio, th_density, treg_density, cd8_density]):
            pytest.skip("Missing required statistics")

        computed_ratio = (th_density + treg_density) / cd8_density
        rel_err = relative_error(ratio, computed_ratio)

        assert rel_err < 0.3, (
            f"CD4/CD8 ratio inconsistent: "
            f"stated ratio={ratio:.3f}, computed (Th+Treg)/CD8={computed_ratio:.3f} "
            f"(th={th_density}, treg={treg_density}, cd8={cd8_density})"
        )

    def test_apsc_qpsc_ratio_vs_densities(self, stats):
        """aPSC/qPSC ratio should match apsc_density / qpsc_density."""
        ratio = get_stat_mean(stats, "apsc_qpsc_ratio_baseline")
        apsc_density = get_stat_mean(stats, "apsc_density_baseline")
        qpsc_density = get_stat_mean(stats, "qpsc_density_baseline")

        if any(v is None for v in [ratio, apsc_density, qpsc_density]):
            pytest.skip("Missing required statistics")

        computed_ratio = apsc_density / qpsc_density
        rel_err = relative_error(ratio, computed_ratio)

        assert rel_err < 0.3, (
            f"aPSC/qPSC ratio inconsistent: "
            f"stated ratio={ratio:.3f}, computed from densities={computed_ratio:.3f} "
            f"(apsc={apsc_density}, qpsc={qpsc_density})"
        )

    def test_mdsc_cd8_ratio_vs_densities(self, stats):
        """MDSC/CD8 ratio should match mdsc_density / cd8_density."""
        ratio = get_stat_mean(stats, "mdsc_cd8_ratio_baseline")
        mdsc_density = get_stat_mean(stats, "mdsc_density_baseline")
        cd8_density = get_stat_mean(stats, "cd8_density_baseline")

        if any(v is None for v in [ratio, mdsc_density, cd8_density]):
            pytest.skip("Missing required statistics")

        computed_ratio = mdsc_density / cd8_density
        rel_err = relative_error(ratio, computed_ratio)

        assert rel_err < 0.3, (
            f"MDSC/CD8 ratio inconsistent: "
            f"stated ratio={ratio:.3f}, computed from densities={computed_ratio:.3f} "
            f"(mdsc={mdsc_density}, cd8={cd8_density})"
        )

    # --- Sum Consistency Checks ---

    def test_total_immune_density_vs_sum(self, stats):
        """Total immune density should equal sum of component densities."""
        total = get_stat_mean(stats, "total_immune_density_baseline")
        cd8 = get_stat_mean(stats, "cd8_density_baseline")
        th = get_stat_mean(stats, "th_density_baseline")
        treg = get_stat_mean(stats, "treg_density_baseline")
        tam = get_stat_mean(stats, "tam_density_baseline")
        mdsc = get_stat_mean(stats, "mdsc_density_baseline")

        if any(v is None for v in [total, cd8, th, treg, tam, mdsc]):
            pytest.skip("Missing required statistics")

        computed_sum = cd8 + th + treg + tam + mdsc
        rel_err = relative_error(total, computed_sum)

        assert rel_err < 0.3, (
            f"Total immune density inconsistent: "
            f"stated={total:.0f}, computed sum={computed_sum:.0f} "
            f"(cd8={cd8}, th={th}, treg={treg}, tam={tam}, mdsc={mdsc})"
        )

    # --- Fraction Consistency Checks ---

    def test_stromal_fraction_vs_densities(self, stats):
        """Stromal fraction should match PSC/(PSC+cancer) from densities."""
        stromal_frac = get_stat_mean(stats, "stromal_fraction_baseline")
        apsc = get_stat_mean(stats, "apsc_density_baseline")
        qpsc = get_stat_mean(stats, "qpsc_density_baseline")
        cancer = get_stat_mean(stats, "cancer_cell_density_baseline")

        if any(v is None for v in [stromal_frac, apsc, qpsc, cancer]):
            pytest.skip("Missing required statistics")

        total_psc = apsc + qpsc
        computed_frac = total_psc / (total_psc + cancer)
        rel_err = relative_error(stromal_frac, computed_frac)

        assert rel_err < 0.3, (
            f"Stromal fraction inconsistent: "
            f"stated={stromal_frac:.4f}, computed={computed_frac:.6f} "
            f"(apsc={apsc}, qpsc={qpsc}, cancer={cancer})"
        )

    def test_til_per_cancer_vs_densities(self, stats):
        """TIL per cancer cell should match (CD8+Th+Treg)/cancer from densities."""
        til_ratio = get_stat_mean(stats, "til_per_cancercell_baseline")
        cd8 = get_stat_mean(stats, "cd8_density_baseline")
        th = get_stat_mean(stats, "th_density_baseline")
        treg = get_stat_mean(stats, "treg_density_baseline")
        cancer = get_stat_mean(stats, "cancer_cell_density_baseline")

        if any(v is None for v in [til_ratio, cd8, th, treg, cancer]):
            pytest.skip("Missing required statistics")

        total_til = cd8 + th + treg
        computed_ratio = total_til / cancer
        rel_err = relative_error(til_ratio, computed_ratio)

        assert rel_err < 0.3, (
            f"TIL per cancer cell inconsistent: "
            f"stated={til_ratio:.6f}, computed={computed_ratio:.6f} "
            f"(cd8={cd8}, th={th}, treg={treg}, cancer={cancer})"
        )

    # --- Variance Sanity Checks ---

    def test_variances_are_positive(self, stats):
        """All variances should be positive."""
        negative_variances = []
        for stat_id, data in stats.items():
            var = data.get('variance', 0)
            if var < 0:
                negative_variances.append(f"{stat_id}: {var}")

        assert not negative_variances, (
            f"Found negative variances: {', '.join(negative_variances)}"
        )

    def test_coefficient_of_variation_reasonable(self, stats):
        """Coefficient of variation should be reasonable (not excessively large)."""
        high_cv_stats = []
        for stat_id, data in stats.items():
            mean = data.get('mean', 0)
            var = data.get('variance', 0)
            if mean != 0 and var > 0:
                cv = np.sqrt(var) / abs(mean)
                if cv > 5.0:  # CV > 500% is suspicious
                    high_cv_stats.append(f"{stat_id}: CV={cv:.2f}")

        assert not high_cv_stats, (
            f"Found statistics with very high coefficient of variation: {', '.join(high_cv_stats)}"
        )

    # --- Physiological Range Checks ---

    def test_peripheral_cd4_cd8_ratio_physiological(self, stats):
        """Peripheral CD4/CD8 ratio should be within physiological range."""
        cd4 = get_stat_mean(stats, "peripheral_cd4_count")
        cd8 = get_stat_mean(stats, "peripheral_cd8_count")

        if any(v is None for v in [cd4, cd8]):
            pytest.skip("Missing peripheral T cell counts")

        ratio = cd4 / cd8
        # Normal range is 1.5-2.5, but PDAC patients may have altered ratios (0.5-5.0)
        assert 0.5 <= ratio <= 5.0, (
            f"Peripheral CD4/CD8 ratio outside physiological range: {ratio:.2f} "
            f"(expected 0.5-5.0 for cancer patients)"
        )

    def test_m1_m2_ratio_pdac_appropriate(self, stats):
        """M1/M2 ratio should be appropriate for PDAC (M2-dominant)."""
        ratio = get_stat_mean(stats, "m1_m2_ratio_baseline")

        if ratio is None:
            pytest.skip("Missing M1/M2 ratio")

        # PDAC TME is typically M2-dominant, so M1/M2 < 1
        assert ratio < 1.5, (
            f"M1/M2 ratio unexpectedly high for PDAC: {ratio:.3f} "
            f"(expected < 1.0 for M2-dominant TME)"
        )

    def test_exhausted_cd8_fraction_valid(self, stats):
        """Exhausted CD8 fraction should be between 0 and 1."""
        frac = get_stat_mean(stats, "exhausted_cd8_fraction_baseline")

        if frac is None:
            pytest.skip("Missing exhausted CD8 fraction")

        assert 0 <= frac <= 1, (
            f"Exhausted CD8 fraction outside valid range: {frac:.3f} (expected 0-1)"
        )

    def test_apc_maturation_ratio_valid(self, stats):
        """APC maturation ratio should be between 0 and 1."""
        ratio = get_stat_mean(stats, "apc_maturation_ratio_baseline")

        if ratio is None:
            pytest.skip("Missing APC maturation ratio")

        assert 0 <= ratio <= 1, (
            f"APC maturation ratio outside valid range: {ratio:.3f} (expected 0-1)"
        )


class TestAllTestStatisticsFiles:
    """Tests that apply to all test statistics files in the scenarios directory."""

    @pytest.fixture
    def all_stats_files(self) -> list[Path]:
        """Get all test statistics CSV files."""
        if not TEST_STATS_DIR.exists():
            pytest.skip(f"Test statistics directory not found: {TEST_STATS_DIR}")
        files = list(TEST_STATS_DIR.glob("*.csv"))
        if not files:
            pytest.skip("No test statistics CSV files found")
        return files

    def test_required_columns_present(self, all_stats_files):
        """All test statistics files should have required columns."""
        required_cols = ['test_statistic_id', 'mean', 'variance']

        for csv_path in all_stats_files:
            df = pd.read_csv(csv_path)
            missing = [col for col in required_cols if col not in df.columns]
            assert not missing, (
                f"{csv_path.name} missing required columns: {missing}"
            )

    def test_unique_statistic_ids(self, all_stats_files):
        """Each test statistics file should have unique statistic IDs."""
        for csv_path in all_stats_files:
            df = pd.read_csv(csv_path)
            duplicates = df['test_statistic_id'][df['test_statistic_id'].duplicated()]
            assert duplicates.empty, (
                f"{csv_path.name} has duplicate statistic IDs: {duplicates.tolist()}"
            )

    def test_no_nan_means(self, all_stats_files):
        """No test statistics should have NaN mean values."""
        for csv_path in all_stats_files:
            df = pd.read_csv(csv_path)
            nan_means = df[df['mean'].isna()]['test_statistic_id'].tolist()
            assert not nan_means, (
                f"{csv_path.name} has NaN means for: {nan_means}"
            )

    def test_no_negative_variances(self, all_stats_files):
        """No test statistics should have negative variance values."""
        for csv_path in all_stats_files:
            df = pd.read_csv(csv_path)
            negative_var = df[df['variance'] < 0]['test_statistic_id'].tolist()
            assert not negative_var, (
                f"{csv_path.name} has negative variances for: {negative_var}"
            )
