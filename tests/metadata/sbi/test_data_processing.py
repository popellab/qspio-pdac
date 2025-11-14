"""Tests for qsp_sbi.inference.data_processing module."""

import pytest
import numpy as np
import torch
from qsp_sbi.inference.data_processing import (
    _filter_nans,
    _split_data,
    _transform_data,
    processed_simulator,
    prepare_observed_data,
    convert_posterior_samples_to_original_space
)


class TestFilterNans:
    """Tests for _filter_nans helper function."""

    def test_filter_nans_no_nans(self, sample_simulation_data):
        """Test that data without NaNs passes through unchanged."""
        theta, x = sample_simulation_data
        theta_filtered, x_filtered = _filter_nans(theta, x)

        assert theta_filtered.shape == theta.shape
        assert x_filtered.shape == x.shape
        np.testing.assert_array_equal(theta_filtered, theta)
        np.testing.assert_array_equal(x_filtered, x)

    def test_filter_nans_with_nans(self, sample_simulation_data_with_nans):
        """Test that rows with NaNs are correctly filtered out."""
        theta, x = sample_simulation_data_with_nans
        theta_filtered, x_filtered = _filter_nans(theta, x)

        # Should remove 2 rows (one with NaN in theta, one in x)
        assert theta_filtered.shape[0] == 8
        assert x_filtered.shape[0] == 8

        # Filtered data should not contain NaNs
        assert not np.isnan(theta_filtered).any()
        assert not np.isnan(x_filtered).any()

    def test_filter_nans_verbose(self, sample_simulation_data_with_nans, capsys):
        """Test verbose output when filtering NaNs."""
        theta, x = sample_simulation_data_with_nans
        _filter_nans(theta, x, verbose=True)

        captured = capsys.readouterr()
        assert "Filtering" in captured.out
        assert "NaNs" in captured.out


class TestSplitData:
    """Tests for _split_data helper function."""

    def test_split_data_fractions(self, sample_simulation_data):
        """Test that data is split according to test_fraction."""
        theta, x = sample_simulation_data
        test_fraction = 0.2

        theta_train, theta_test, x_train, x_test = _split_data(
            theta, x, test_fraction, seed=42
        )

        n_total = theta.shape[0]
        expected_test = int(n_total * test_fraction)
        expected_train = n_total - expected_test

        assert theta_train.shape[0] == expected_train
        assert theta_test.shape[0] == expected_test
        assert x_train.shape[0] == expected_train
        assert x_test.shape[0] == expected_test

    def test_split_data_reproducible(self, sample_simulation_data):
        """Test that same seed produces same split."""
        theta, x = sample_simulation_data

        theta_train1, theta_test1, x_train1, x_test1 = _split_data(
            theta, x, 0.2, seed=42
        )
        theta_train2, theta_test2, x_train2, x_test2 = _split_data(
            theta, x, 0.2, seed=42
        )

        np.testing.assert_array_equal(theta_train1, theta_train2)
        np.testing.assert_array_equal(theta_test1, theta_test2)

    def test_split_data_different_seeds(self, sample_simulation_data):
        """Test that different seeds produce different splits."""
        theta, x = sample_simulation_data

        theta_train1, _, _, _ = _split_data(theta, x, 0.2, seed=42)
        theta_train2, _, _, _ = _split_data(theta, x, 0.2, seed=123)

        # Should be different splits (very unlikely to be identical)
        assert not np.array_equal(theta_train1, theta_train2)


class TestTransformData:
    """Tests for _transform_data helper function."""

    def test_transform_data_shapes(self, sample_simulation_data):
        """Test that transformed data has correct shapes."""
        theta, x = sample_simulation_data
        theta_train, theta_test, x_train, x_test = _split_data(theta, x, 0.2, seed=42)

        theta_train_t, x_train_t, theta_test_t, x_test_t, obs_quantiles = _transform_data(
            theta_train, x_train, theta_test, x_test
        )

        # Should maintain shapes
        assert theta_train_t.shape == theta_train.shape
        assert theta_test_t.shape == theta_test.shape
        assert x_train_t.shape == x_train.shape
        assert x_test_t.shape == x_test.shape

    def test_transform_data_types(self, sample_simulation_data):
        """Test that transformed data are torch tensors with correct dtype."""
        theta, x = sample_simulation_data
        theta_train, theta_test, x_train, x_test = _split_data(theta, x, 0.2, seed=42)

        theta_train_t, x_train_t, theta_test_t, x_test_t, _ = _transform_data(
            theta_train, x_train, theta_test, x_test
        )

        assert isinstance(theta_train_t, torch.Tensor)
        assert isinstance(x_train_t, torch.Tensor)
        assert theta_train_t.dtype == torch.float32
        assert x_train_t.dtype == torch.float32

    def test_transform_data_log_parameters(self, sample_simulation_data):
        """Test that parameters are log-transformed."""
        theta, x = sample_simulation_data
        theta_train, theta_test, x_train, x_test = _split_data(theta, x, 0.2, seed=42)

        theta_train_t, _, _, _, _ = _transform_data(
            theta_train, x_train, theta_test, x_test
        )

        # Log-transformed values should be negative (since original are small positive)
        assert (theta_train_t < 0).all()

    def test_transform_data_observables_normalized(self, sample_simulation_data):
        """Test that observables are transformed to approximately standard normal."""
        theta, x = sample_simulation_data
        theta_train, theta_test, x_train, x_test = _split_data(theta, x, 0.2, seed=42)

        _, x_train_t, _, _, _ = _transform_data(
            theta_train, x_train, theta_test, x_test
        )

        # Transformed observables should be approximately standard normal
        # (mean near 0, std near 1, but with small sample size there's considerable variance)
        mean = x_train_t.mean(dim=0)
        std = x_train_t.std(dim=0)

        # With only 8 training samples, std can vary significantly from 1.0
        # Just check that transformation was applied (not the original scale)
        assert torch.allclose(mean, torch.zeros_like(mean), atol=2.0)
        assert (std > 0.5).all() and (std < 5.0).all()  # Reasonable range


class TestProcessedSimulator:
    """Tests for processed_simulator main function."""

    def test_processed_simulator_returns_correct_types(self, mock_qsp_simulator):
        """Test that processed_simulator returns correct data types."""
        theta_train, x_train, theta_test, x_test, obs_quantiles = processed_simulator(
            qsp_simulator=mock_qsp_simulator,
            num_simulations=20,
            test_fraction=0.2,
            split_seed=42
        )

        assert isinstance(theta_train, torch.Tensor)
        assert isinstance(x_train, torch.Tensor)
        assert isinstance(theta_test, torch.Tensor)
        assert isinstance(x_test, torch.Tensor)
        assert isinstance(obs_quantiles, np.ndarray)

    def test_processed_simulator_correct_split(self, mock_qsp_simulator):
        """Test that data is split correctly."""
        n_total = 20
        test_fraction = 0.2

        theta_train, x_train, theta_test, x_test, _ = processed_simulator(
            qsp_simulator=mock_qsp_simulator,
            num_simulations=n_total,
            test_fraction=test_fraction,
            split_seed=42
        )

        expected_test = int(n_total * test_fraction)
        expected_train = n_total - expected_test

        assert theta_train.shape[0] == expected_train
        assert theta_test.shape[0] == expected_test

    def test_processed_simulator_reproducible(self, mock_qsp_simulator):
        """Test that same seed produces reproducible results."""
        result1 = processed_simulator(
            qsp_simulator=mock_qsp_simulator,
            num_simulations=20,
            test_fraction=0.2,
            split_seed=42
        )

        result2 = processed_simulator(
            qsp_simulator=mock_qsp_simulator,
            num_simulations=20,
            test_fraction=0.2,
            split_seed=42
        )

        theta_train1, _, _, _, _ = result1
        theta_train2, _, _, _, _ = result2

        torch.testing.assert_close(theta_train1, theta_train2)


class TestConvertPosteriorSamples:
    """Tests for convert_posterior_samples_to_original_space."""

    def test_convert_posterior_samples_correct_transformation(self):
        """Test that log-space samples are correctly converted to original space."""
        # Create synthetic posterior samples in log space
        log_samples = torch.tensor([
            [-5.0, -6.0, -4.0],
            [-5.1, -5.9, -4.1],
            [-4.9, -6.1, -3.9]
        ])

        param_names = ['param1', 'param2', 'param3']

        samples_dict = convert_posterior_samples_to_original_space(
            log_samples, param_names
        )

        # Check structure
        assert isinstance(samples_dict, dict)
        assert set(samples_dict.keys()) == set(param_names)

        # Check values are exponentiated
        for i, name in enumerate(param_names):
            expected = np.exp(log_samples[:, i].detach().cpu().numpy())
            np.testing.assert_allclose(samples_dict[name], expected, rtol=1e-5)

    def test_convert_posterior_samples_correct_shapes(self):
        """Test that output shapes match input."""
        n_samples = 100
        n_params = 5
        log_samples = torch.randn(n_samples, n_params)
        param_names = [f'param{i}' for i in range(n_params)]

        samples_dict = convert_posterior_samples_to_original_space(
            log_samples, param_names
        )

        for name in param_names:
            assert samples_dict[name].shape == (n_samples,)
