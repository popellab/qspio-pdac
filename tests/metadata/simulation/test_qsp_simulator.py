"""Tests for metadata.simulation.qsp_simulator module."""

import pytest
import numpy as np
import torch
from pathlib import Path
from unittest.mock import Mock, MagicMock, patch
from metadata.simulation.qsp_simulator import QSPSimulator, qsp_simulator, get_observed_data


class TestQSPSimulatorInit:
    """Tests for QSPSimulator initialization."""

    def test_init_success(self, sample_priors_csv, sample_test_stats_csv):
        """Test successful initialization."""
        sim = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv,
            model_version='test_v1',
            seed=42
        )

        assert sim.test_stats_csv == sample_test_stats_csv
        assert sim.priors_csv == sample_priors_csv
        assert sim.model_version == 'test_v1'
        assert sim.seed == 42
        assert sim.cache_sampling_seed == 42  # Defaults to seed
        assert len(sim.param_names) == 3  # From fixture

    def test_init_with_cache_sampling_seed(self, sample_priors_csv, sample_test_stats_csv):
        """Test initialization with different cache_sampling_seed."""
        sim = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv,
            seed=42,
            cache_sampling_seed=123
        )

        assert sim.seed == 42
        assert sim.cache_sampling_seed == 123

    def test_init_missing_test_stats_csv(self, sample_priors_csv, tmp_dir):
        """Test that missing test_stats_csv raises FileNotFoundError."""
        with pytest.raises(FileNotFoundError, match="Test statistics CSV not found"):
            QSPSimulator(
                test_stats_csv=tmp_dir / "nonexistent.csv",
                priors_csv=sample_priors_csv
            )

    def test_init_missing_priors_csv(self, sample_test_stats_csv, tmp_dir):
        """Test that missing priors_csv raises FileNotFoundError."""
        with pytest.raises(FileNotFoundError, match="Priors CSV not found"):
            QSPSimulator(
                test_stats_csv=sample_test_stats_csv,
                priors_csv=tmp_dir / "nonexistent.csv"
            )

    def test_repr(self, sample_priors_csv, sample_test_stats_csv):
        """Test string representation."""
        sim = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv,
            model_version='test_v1',
            max_tasks=20
        )

        repr_str = repr(sim)
        assert "QSPSimulator" in repr_str
        assert "parameters=3" in repr_str
        assert "model_version='test_v1'" in repr_str
        assert "max_tasks=20" in repr_str


class TestGenerateParameters:
    """Tests for _generate_parameters helper method."""

    def test_generate_parameters_correct_shape(self, sample_priors_csv, sample_test_stats_csv):
        """Test that generated parameters have correct shape."""
        sim = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv,
            seed=42
        )

        params = sim._generate_parameters(n_samples=10)

        assert params.shape == (10, 3)  # 10 samples, 3 params
        assert isinstance(params, np.ndarray)

    def test_generate_parameters_reproducible(self, sample_priors_csv, sample_test_stats_csv):
        """Test that same seed produces same parameters."""
        sim1 = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv,
            seed=42
        )
        sim2 = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv,
            seed=42
        )

        params1 = sim1._generate_parameters(n_samples=10)
        params2 = sim2._generate_parameters(n_samples=10)

        np.testing.assert_array_equal(params1, params2)

    def test_generate_parameters_lognormal_distribution(self, sample_priors_csv, sample_test_stats_csv):
        """Test that parameters are drawn from lognormal distribution."""
        sim = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv,
            seed=42
        )

        params = sim._generate_parameters(n_samples=1000)

        # All values should be positive (lognormal property)
        assert (params > 0).all()

        # Log of values should be approximately normal
        log_params = np.log(params)
        # Expected mean from fixture: -4.605 to -6.908
        # Just check that log values are in reasonable range
        assert (log_params < 0).all()  # All should be negative (small values)


class TestCacheHelpers:
    """Tests for cache-related helper methods."""

    def test_get_cache_paths(self, sample_priors_csv, sample_test_stats_csv):
        """Test cache path generation."""
        sim = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv,
            model_version='test_v1',
            cache_dir='test_cache'
        )

        priors_hash = "abc123"
        test_stats_hash = "def456"

        cache_dir, cache_file, params_file = sim._get_cache_paths(priors_hash, test_stats_hash)

        assert isinstance(cache_dir, Path)
        assert "test_v1" in str(cache_dir)
        assert cache_file.name == "test_stats.npy"
        assert params_file.name == "params.npy"
        assert cache_file.parent == cache_dir
        assert params_file.parent == cache_dir

    def test_check_local_cache_no_cache(self, sample_priors_csv, sample_test_stats_csv, tmp_dir):
        """Test checking cache when no cache exists."""
        sim = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv
        )

        cache_file = tmp_dir / "test_stats.npy"
        params_file = tmp_dir / "params.npy"

        result = sim._check_local_cache(10, cache_file, params_file, verbose=False)

        assert result is None

    def test_check_local_cache_sufficient_data(self, sample_priors_csv, sample_test_stats_csv, tmp_dir):
        """Test cache hit with sufficient data."""
        sim = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv,
            cache_sampling_seed=42
        )

        # Create mock cache data
        params = np.random.randn(20, 3)
        test_stats = np.random.randn(20, 3)

        cache_file = tmp_dir / "test_stats.npy"
        params_file = tmp_dir / "params.npy"
        np.save(cache_file, test_stats)
        np.save(params_file, params)

        # Request 10 samples (less than 20 available)
        result = sim._check_local_cache(10, cache_file, params_file, verbose=False)

        assert result is not None
        cached_params, cached_test_stats = result
        assert cached_params.shape == (10, 3)
        assert cached_test_stats.shape == (10, 3)

    def test_check_local_cache_insufficient_data(self, sample_priors_csv, sample_test_stats_csv, tmp_dir):
        """Test cache miss when not enough data."""
        sim = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv
        )

        # Create mock cache with only 5 samples
        params = np.random.randn(5, 3)
        test_stats = np.random.randn(5, 3)

        cache_file = tmp_dir / "test_stats.npy"
        params_file = tmp_dir / "params.npy"
        np.save(cache_file, test_stats)
        np.save(params_file, params)

        # Request 10 samples (more than 5 available)
        result = sim._check_local_cache(10, cache_file, params_file, verbose=False)

        assert result is None

    def test_check_local_cache_missing_params_returns_none(self, sample_priors_csv, sample_test_stats_csv, tmp_dir):
        """Test that cache with test_stats but no params returns None (exception caught)."""
        sim = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv
        )

        # Create cache with test_stats only (old format)
        test_stats = np.random.randn(10, 3)
        cache_file = tmp_dir / "test_stats.npy"
        params_file = tmp_dir / "params.npy"  # Does not exist
        np.save(cache_file, test_stats)

        # Exception is caught and None is returned
        result = sim._check_local_cache(10, cache_file, params_file, verbose=False)
        assert result is None

    def test_save_to_cache(self, sample_priors_csv, sample_test_stats_csv, tmp_dir):
        """Test saving to cache."""
        sim = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv
        )

        params = np.random.randn(10, 3)
        test_stats = np.random.randn(10, 3)
        cache_dir = tmp_dir / "new_cache"

        sim._save_to_cache(params, test_stats, cache_dir, verbose=False)

        # Verify files were created
        assert (cache_dir / "test_stats.npy").exists()
        assert (cache_dir / "params.npy").exists()

        # Verify content
        loaded_test_stats = np.load(cache_dir / "test_stats.npy")
        loaded_params = np.load(cache_dir / "params.npy")
        np.testing.assert_array_equal(loaded_test_stats, test_stats)
        np.testing.assert_array_equal(loaded_params, params)


class TestHashComputation:
    """Tests for hash computation methods."""

    def test_compute_priors_hash(self, sample_priors_csv, sample_test_stats_csv):
        """Test priors hash computation."""
        sim = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv,
            model_version='test_v1',
            model_script='test_script'
        )

        hash_val = sim._compute_priors_hash()

        # Should be a valid hex string
        assert isinstance(hash_val, str)
        assert len(hash_val) == 64  # SHA256 hex length
        assert all(c in '0123456789abcdef' for c in hash_val)

    def test_compute_priors_hash_deterministic(self, sample_priors_csv, sample_test_stats_csv):
        """Test that priors hash is deterministic."""
        sim1 = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv,
            model_version='test_v1'
        )
        sim2 = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv,
            model_version='test_v1'
        )

        hash1 = sim1._compute_priors_hash()
        hash2 = sim2._compute_priors_hash()

        assert hash1 == hash2

    def test_compute_priors_hash_version_sensitivity(self, sample_priors_csv, sample_test_stats_csv):
        """Test that different model versions produce different hashes."""
        sim1 = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv,
            model_version='v1'
        )
        sim2 = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv,
            model_version='v2'
        )

        hash1 = sim1._compute_priors_hash()
        hash2 = sim2._compute_priors_hash()

        assert hash1 != hash2

    def test_compute_test_stats_hash(self, sample_priors_csv, sample_test_stats_csv):
        """Test test statistics hash computation."""
        sim = QSPSimulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv
        )

        hash_val = sim._compute_test_stats_hash()

        # Should be a valid hex string
        assert isinstance(hash_val, str)
        assert len(hash_val) == 64  # SHA256 hex length
        assert all(c in '0123456789abcdef' for c in hash_val)


class TestGetObservedData:
    """Tests for get_observed_data utility function."""

    def test_get_observed_data_with_mean_column(self, tmp_dir):
        """Test extracting observed data with mean column."""
        # Create test stats CSV with mean column
        csv_path = tmp_dir / "obs.csv"
        csv_content = """test_statistic_id,mean,std
tumor_day14,100.5,10.2
tumor_day28,150.8,15.3
cd8_max,50.2,5.1
"""
        csv_path.write_text(csv_content)

        obs_dict = get_observed_data(csv_path, value_column='mean')

        assert isinstance(obs_dict, dict)
        assert len(obs_dict) == 3
        assert 'tumor_day14' in obs_dict
        assert 'tumor_day28' in obs_dict
        assert 'cd8_max' in obs_dict

        # Check values and shapes
        assert obs_dict['tumor_day14'].shape == (1, 1)
        assert obs_dict['tumor_day14'][0, 0] == pytest.approx(100.5)
        assert obs_dict['tumor_day28'][0, 0] == pytest.approx(150.8)
        assert obs_dict['cd8_max'][0, 0] == pytest.approx(50.2)

    def test_get_observed_data_missing_file(self, tmp_dir):
        """Test that missing file raises FileNotFoundError."""
        with pytest.raises(FileNotFoundError, match="Test statistics CSV not found"):
            get_observed_data(tmp_dir / "nonexistent.csv")

    def test_get_observed_data_missing_value_column(self, tmp_dir):
        """Test that missing value column raises ValueError."""
        csv_path = tmp_dir / "obs.csv"
        csv_content = """test_statistic_id,std
tumor_day14,10.2
"""
        csv_path.write_text(csv_content)

        with pytest.raises(ValueError, match="Column 'mean' not found"):
            get_observed_data(csv_path, value_column='mean')

    def test_get_observed_data_missing_id_column(self, tmp_dir):
        """Test that missing ID column raises ValueError."""
        csv_path = tmp_dir / "obs.csv"
        csv_content = """name,mean
tumor_day14,100.5
"""
        csv_path.write_text(csv_content)

        with pytest.raises(ValueError, match="Column 'test_statistic_id' not found"):
            get_observed_data(csv_path)


class TestQSPSimulatorFactory:
    """Tests for qsp_simulator factory function."""

    def test_factory_returns_simulator(self, sample_priors_csv, sample_test_stats_csv):
        """Test that factory function returns QSPSimulator instance."""
        sim = qsp_simulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv,
            model_version='test_v1',
            seed=42
        )

        assert isinstance(sim, QSPSimulator)
        assert sim.model_version == 'test_v1'
        assert sim.seed == 42

    def test_factory_with_all_parameters(self, sample_priors_csv, sample_test_stats_csv):
        """Test factory with all parameters specified."""
        sim = qsp_simulator(
            test_stats_csv=sample_test_stats_csv,
            priors_csv=sample_priors_csv,
            model_script='test_model',
            model_version='baseline_v1',
            model_description='Test model configuration',
            cache_dir='custom_cache',
            seed=123,
            cache_sampling_seed=456,
            max_tasks=20,
            poll_interval=60,
            max_wait_time=3600,
            verbose=True
        )

        assert sim.model_script == 'test_model'
        assert sim.model_version == 'baseline_v1'
        assert sim.model_description == 'Test model configuration'
        assert sim.seed == 123
        assert sim.cache_sampling_seed == 456
        assert sim.max_tasks == 20
        assert sim.poll_interval == 60
        assert sim.max_wait_time == 3600
        assert sim.verbose is True
