"""Tests for OBED utility functions (from qsp_inference.inference.obed)."""

import numpy as np
import pytest

from qsp_inference.inference.obed import (
    classify_mpr,
    classify_recist,
    compute_orr,
    generate_tightened_theta_sets,
    mi_continuous_binary,
    mi_ksg,
    mi_sweep_binary,
    mi_sweep_continuous,
)


class TestResponseClassification:
    """Tests for MPR and RECIST classification."""

    def test_classify_mpr_all_responders(self):
        """Complete tumor shrinkage → all MPR."""
        traj = np.array([
            [100, 80, 30],  # 30% remaining → MPR
            [100, 50, 10],  # 10% remaining → MPR
        ])
        time = np.array([0, 10, 21])
        result = classify_mpr(traj, time, viable_threshold=0.35)
        assert np.all(result)

    def test_classify_mpr_mixed(self):
        """Mixed responders and non-responders."""
        traj = np.array([
            [100, 80, 30],   # 30% → MPR
            [100, 110, 120], # Growing → not MPR
            [100, 80, 50],   # 50% → not MPR
        ])
        time = np.array([0, 10, 21])
        result = classify_mpr(traj, time, viable_threshold=0.35)
        np.testing.assert_array_equal(result, [True, False, False])

    def test_classify_mpr_zero_baseline(self):
        """Zero baseline volume → not a responder."""
        traj = np.array([[0, 0, 0]])
        time = np.array([0, 10, 21])
        result = classify_mpr(traj, time)
        assert not result[0]

    def test_classify_recist_categories(self):
        """Test all four RECIST categories."""
        traj = np.array([
            [1000, 500, 0.5],     # CR: <1% of baseline
            [1000, 500, 300],     # PR: 70% decrease from baseline
            [1000, 1000, 1000],   # SD: no change
            [1000, 800, 2000],    # PD: 150% increase from nadir (800)
        ])
        time = np.array([0, 10, 21])
        result = classify_recist(traj, time)
        np.testing.assert_array_equal(result, ['CR', 'PR', 'SD', 'PD'])

    def test_compute_orr(self):
        cats = np.array(['CR', 'PR', 'SD', 'PD', 'SD'])
        assert compute_orr(cats) == pytest.approx(0.4)


class TestMutualInformation:
    """Tests for MI estimators."""

    def test_mi_ksg_independent(self):
        """MI of independent variables should be near zero."""
        rng = np.random.default_rng(42)
        x = rng.standard_normal(1000)
        y = rng.standard_normal(1000)
        mi = mi_ksg(x, y)
        assert mi < 0.1

    def test_mi_ksg_dependent(self):
        """MI of strongly dependent variables should be positive."""
        rng = np.random.default_rng(42)
        x = rng.standard_normal(1000)
        y = x + 0.1 * rng.standard_normal(1000)
        mi = mi_ksg(x, y)
        assert mi > 1.0

    def test_mi_ksg_nonnegative(self):
        """MI should always be non-negative."""
        rng = np.random.default_rng(42)
        x = rng.standard_normal(200)
        y = rng.standard_normal(200)
        mi = mi_ksg(x, y)
        assert mi >= 0.0

    def test_mi_continuous_binary_independent(self):
        """MI between independent continuous and binary should be near zero."""
        rng = np.random.default_rng(42)
        x = rng.standard_normal(2000)
        y = rng.choice([True, False], size=2000)
        mi = mi_continuous_binary(x, y)
        assert mi < 0.05

    def test_mi_continuous_binary_dependent(self):
        """MI when binary label is determined by continuous threshold."""
        rng = np.random.default_rng(42)
        x = rng.standard_normal(2000)
        y = x > 0
        mi = mi_continuous_binary(x, y)
        assert mi > 0.2

    def test_mi_continuous_binary_perfect(self):
        """MI when continuous perfectly separates binary."""
        x = np.concatenate([np.ones(500) * -1, np.ones(500) * 1])
        y = np.concatenate([np.zeros(500, dtype=bool), np.ones(500, dtype=bool)])
        mi = mi_continuous_binary(x, y)
        assert mi > 0.5

    def test_mi_continuous_binary_constant_label(self):
        """MI should be zero when label has no variance."""
        rng = np.random.default_rng(42)
        x = rng.standard_normal(100)
        y = np.ones(100, dtype=bool)
        mi = mi_continuous_binary(x, y)
        assert mi == 0.0


class TestMISweep:
    """Tests for MI sweep over multiple features."""

    def test_sweep_ranks_informative_first(self):
        """Informative feature should rank above noise."""
        rng = np.random.default_rng(42)
        n = 2000
        y = rng.choice([True, False], size=n)
        x_informative = np.where(y, rng.normal(2, 1, n), rng.normal(-2, 1, n))
        x_noise = rng.standard_normal(n)

        features = np.column_stack([x_noise, x_informative])
        names = ['noise', 'informative']

        df = mi_sweep_binary(features, y, feature_names=names)
        assert df.iloc[0]['feature'] == 'informative'
        assert df.iloc[0]['mi'] > df.iloc[1]['mi']

    def test_sweep_handles_nan(self):
        """Sweep should handle NaN columns gracefully."""
        rng = np.random.default_rng(42)
        n = 100
        y = rng.choice([True, False], size=n)
        features = np.column_stack([
            rng.standard_normal(n),
            np.full(n, np.nan),
        ])
        df = mi_sweep_binary(features, y, feature_names=['real', 'nan_col'])
        assert df[df['feature'] == 'nan_col']['mi'].iloc[0] == 0.0


class TestMISweepContinuous:
    """Tests for continuous-continuous MI sweep."""

    def test_sweep_ranks_correlated_first(self):
        """Feature correlated with outcome should rank higher than noise."""
        rng = np.random.default_rng(42)
        n = 500
        outcome = rng.standard_normal(n)
        x_correlated = outcome + 0.5 * rng.standard_normal(n)
        x_noise = rng.standard_normal(n)

        features = np.column_stack([x_noise, x_correlated])
        df = mi_sweep_continuous(features, outcome, feature_names=['noise', 'correlated'])
        assert df.iloc[0]['feature'] == 'correlated'
        assert df.iloc[0]['mi'] > df.iloc[1]['mi']

    def test_sweep_nonnegative(self):
        """All MI values should be non-negative."""
        rng = np.random.default_rng(42)
        n = 200
        outcome = rng.standard_normal(n)
        features = rng.standard_normal((n, 5))
        df = mi_sweep_continuous(features, outcome)
        assert (df['mi'] >= 0).all()

    def test_sweep_handles_nan(self):
        """Sweep should handle NaN columns gracefully."""
        rng = np.random.default_rng(42)
        n = 100
        outcome = rng.standard_normal(n)
        features = np.column_stack([rng.standard_normal(n), np.full(n, np.nan)])
        df = mi_sweep_continuous(features, outcome, feature_names=['real', 'nan_col'])
        assert df[df['feature'] == 'nan_col']['mi'].iloc[0] == 0.0


class TestGenerateTightenedThetaSets:
    """Tests for prior tightening theta set generation."""

    def test_baseline_unchanged(self):
        """Baseline key should contain unmodified samples."""
        rng = np.random.default_rng(42)
        samples = rng.standard_normal((200, 3))
        result = generate_tightened_theta_sets(
            samples, ["a", "b", "c"], ["b"], tightening_factor=0.5
        )
        np.testing.assert_array_equal(result["baseline"], samples)

    def test_clamp_reduces_spread(self):
        """Clamped parameter should have smaller spread than original."""
        rng = np.random.default_rng(42)
        samples = rng.standard_normal((500, 3))
        result = generate_tightened_theta_sets(
            samples, ["a", "b", "c"], ["b"],
            tightening_factor=0.5, method="clamp",
        )
        orig_std = np.std(samples[:, 1])
        tight_std = np.std(result["b"][:, 1])
        assert tight_std < orig_std

    def test_clamp_preserves_other_params(self):
        """Non-tightened parameters should be unchanged in clamp mode."""
        rng = np.random.default_rng(42)
        samples = rng.standard_normal((200, 3))
        result = generate_tightened_theta_sets(
            samples, ["a", "b", "c"], ["b"],
            tightening_factor=0.5, method="clamp",
        )
        np.testing.assert_array_equal(result["b"][:, 0], samples[:, 0])
        np.testing.assert_array_equal(result["b"][:, 2], samples[:, 2])

    def test_clamp_preserves_shape(self):
        """Clamp method should keep the same number of samples."""
        rng = np.random.default_rng(42)
        samples = rng.standard_normal((200, 4))
        result = generate_tightened_theta_sets(
            samples, ["a", "b", "c", "d"], ["b", "c"],
            tightening_factor=0.5, method="clamp",
        )
        assert result["b"].shape == samples.shape
        assert result["c"].shape == samples.shape

    def test_filter_reduces_count(self):
        """Filter method should have fewer samples than original."""
        rng = np.random.default_rng(42)
        samples = rng.standard_normal((500, 3))
        result = generate_tightened_theta_sets(
            samples, ["a", "b", "c"], ["b"],
            tightening_factor=0.5, method="filter",
        )
        assert result["b"].shape[0] < samples.shape[0]
        assert result["b"].shape[1] == samples.shape[1]

    def test_filter_preserves_correlations(self):
        """Filter method should keep original sample rows (not modify values)."""
        rng = np.random.default_rng(42)
        samples = rng.standard_normal((500, 3))
        result = generate_tightened_theta_sets(
            samples, ["a", "b", "c"], ["b"],
            tightening_factor=0.5, method="filter",
        )
        # Every row in the filtered result should exist in the original
        for row in result["b"]:
            assert any(np.allclose(row, orig_row) for orig_row in samples)

    def test_invalid_param_raises(self):
        """Unknown parameter name should raise ValueError."""
        samples = np.zeros((10, 2))
        with pytest.raises(ValueError, match="not_a_param"):
            generate_tightened_theta_sets(
                samples, ["a", "b"], ["not_a_param"]
            )

    def test_invalid_method_raises(self):
        """Invalid method should raise ValueError."""
        samples = np.zeros((10, 2))
        with pytest.raises(ValueError, match="method"):
            generate_tightened_theta_sets(
                samples, ["a", "b"], ["a"], method="invalid"
            )