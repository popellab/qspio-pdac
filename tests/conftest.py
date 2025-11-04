"""Shared pytest fixtures for qspio-pdac tests."""

import pytest
import numpy as np
from pathlib import Path
import tempfile


@pytest.fixture
def tmp_dir():
    """Create a temporary directory for test files."""
    with tempfile.TemporaryDirectory() as tmpdir:
        yield Path(tmpdir)


@pytest.fixture
def sample_priors_csv(tmp_dir):
    """Create a minimal priors CSV for testing."""
    csv_path = tmp_dir / "priors.csv"
    csv_content = """name,distribution,dist_param1,dist_param2
k_C1_growth,lognormal,-4.605,0.3
k_C1_death,lognormal,-6.908,0.3
k_CD8_activate,lognormal,-4.605,0.3
"""
    csv_path.write_text(csv_content)
    return csv_path


@pytest.fixture
def sample_test_stats_csv(tmp_dir):
    """Create minimal test statistics CSV for testing."""
    csv_path = tmp_dir / "test_stats.csv"
    csv_content = """test_statistic_id,test_statistic_name,model_output_code
tumor_day14,Tumor volume day 14,function out = tumor_day14(t, y)\nout = y(end, 1);\nend
tumor_day28,Tumor volume day 28,function out = tumor_day28(t, y)\nout = y(end, 1);\nend
cd8_max,Max CD8 T cells,function out = cd8_max(t, y)\nout = max(y(:, 2));\nend
"""
    csv_path.write_text(csv_content)
    return csv_path


@pytest.fixture
def sample_simulation_data():
    """Generate small synthetic simulation data for testing.

    Returns:
        tuple: (theta, x) where:
            - theta: Parameters array (10 x 3)
            - x: Observables array (10 x 3)
    """
    np.random.seed(42)
    n_sims = 10
    n_params = 3
    n_obs = 3

    # Generate lognormal parameters
    theta = np.random.lognormal(mean=-5, sigma=0.3, size=(n_sims, n_params))

    # Generate observables with some correlation to params
    x = np.random.randn(n_sims, n_obs) + theta[:, :n_obs] * 0.1

    return theta, x


@pytest.fixture
def sample_simulation_data_with_nans():
    """Generate simulation data with some NaN values for testing filtering.

    Returns:
        tuple: (theta, x) where some rows contain NaNs
    """
    np.random.seed(42)
    n_sims = 10
    n_params = 3
    n_obs = 3

    theta = np.random.lognormal(mean=-5, sigma=0.3, size=(n_sims, n_params))
    x = np.random.randn(n_sims, n_obs)

    # Introduce NaNs in 2 rows
    theta[2, 0] = np.nan
    x[5, 1] = np.nan

    return theta, x


@pytest.fixture
def mock_qsp_simulator():
    """Create a mock QSP simulator that returns synthetic data."""
    class MockSimulator:
        def __init__(self, n_params=3, n_obs=3):
            self.n_params = n_params
            self.n_obs = n_obs

        def __call__(self, n_simulations):
            """Generate synthetic simulation data."""
            np.random.seed(42)
            theta = np.random.lognormal(mean=-5, sigma=0.3, size=(n_simulations, self.n_params))
            x = np.random.randn(n_simulations, self.n_obs) + theta[:, :self.n_obs] * 0.1
            return theta, x

    return MockSimulator()


@pytest.fixture
def mock_hpc_config():
    """Create a mock HPC configuration for testing."""
    from metadata.batch.hpc_job_manager import BatchConfig

    return BatchConfig(
        ssh_host='test-hpc',
        ssh_user='testuser',
        simulation_pool_path='/home/testuser/simulations',
        hpc_venv_path='/home/testuser/venv',
        ssh_key='',
        remote_project_path='/home/testuser/qspio-pdac',
        partition='test',
        time_limit='01:00:00',
        memory_per_job='4G',
        matlab_module='matlab/R2024a'
    )


@pytest.fixture
def mock_ssh_exec(mocker):
    """Mock SSH execution for HPC operations.

    Returns a mock that can be configured per-test to return specific outputs.
    """
    return mocker.patch('metadata.batch.hpc_job_manager.HPCJobManager._ssh_exec')


@pytest.fixture
def mock_ssh_upload(mocker):
    """Mock SSH upload for HPC operations."""
    return mocker.patch('metadata.batch.hpc_job_manager.HPCJobManager._ssh_upload')


@pytest.fixture
def mock_ssh_download(mocker):
    """Mock SSH download for HPC operations."""
    return mocker.patch('metadata.batch.hpc_job_manager.HPCJobManager._ssh_download')


@pytest.fixture
def sample_cache_data(tmp_dir):
    """Create sample cached test statistics and parameters for testing.

    Returns:
        tuple: (cache_dir, params_file, test_stats_file)
    """
    cache_dir = tmp_dir / "cache"
    cache_dir.mkdir()

    # Create sample params
    params = np.random.lognormal(mean=-5, sigma=0.3, size=(10, 3))
    params_file = cache_dir / "params.npy"
    np.save(params_file, params)

    # Create sample test stats
    test_stats = np.random.randn(10, 3)
    test_stats_file = cache_dir / "test_stats.npy"
    np.save(test_stats_file, test_stats)

    return cache_dir, params_file, test_stats_file
