#!/usr/bin/env python3
"""
QSP Simulator for Simulation-Based Inference (SBI)

This module provides a simulator function that interfaces between Python SBI workflows
and MATLAB QSP models. It generates parameter samples from priors, runs QSP model
simulations via MATLAB, and returns model observables for training neural density estimators.

The simulator handles:
  - Parameter sampling from torch distributions
  - CSV generation for MATLAB interface
  - MATLAB batch execution (local or HPC)
  - Results caching and retrieval
  - Observable extraction and formatting

Usage:
    from metadata.qsp_simulator import qsp_simulator

    # For use with sbi.inference.simulate_for_sbi
    theta, x = simulate_for_sbi(qsp_simulator, prior, num_simulations)
"""

import csv
import tempfile
import subprocess
import numpy as np
import torch
import time
import re
import yaml
import hashlib
from pathlib import Path
from typing import Union, Tuple, Optional, Dict, List
from scipy.io import loadmat


class QSPSimulator:
    """
    QSP Simulator for SBI workflows.

    This class wraps MATLAB QSP model execution and provides a callable interface
    compatible with sbi.inference.simulate_for_sbi.

    Attributes:
        test_stats_csv: Path to test statistics CSV (defines observables)
        priors_csv: Path to priors CSV (defines parameter names)
        model_script: MATLAB model script name (optional)
        local_debug: Run locally (True) or on HPC (False)
        cache_dir: Directory for caching results
        seed: Random seed for reproducibility
        param_names: Parameter names (loaded from priors CSV)
    """

    def __init__(
        self,
        test_stats_csv: Union[str, Path],
        priors_csv: Union[str, Path],
        model_script: str = '',
        model_version: str = 'v1',
        model_description: str = '',
        local_debug: bool = True,
        cache_dir: Union[str, Path] = 'projects/pdac_2025/cache/sbi_simulations',
        seed: int = 2025,
        cache_sampling_seed: Optional[int] = None,
        max_tasks: int = 10,
        poll_interval: int = 30,
        max_wait_time: Optional[int] = None
    ):
        """
        Initialize QSP simulator.

        Args:
            test_stats_csv: Path to test statistics CSV defining observables
            priors_csv: Path to priors CSV defining parameter names and distributions
            model_script: MATLAB model script name (e.g., 'immune_oncology_model_PDAC')
            model_version: Descriptive version name (e.g., 'baseline_gvax')
            model_description: Brief description of model configuration
            local_debug: If True, run locally; if False, submit to HPC
            cache_dir: Directory for caching simulation results (base directory for all pools)
            seed: Random seed for reproducibility (used for new simulations)
            cache_sampling_seed: Fixed seed for reproducible cache sampling (default: None, uses seed)
                                When set, ensures consistent correlations across runs by sampling
                                the same subset from cache. Use different from seed to get diverse
                                parameter sets while maintaining reproducible analysis.
            max_tasks: Maximum number of parallel SLURM array tasks (default: 10)
                      Actual tasks may be less if fewer simulations needed
            poll_interval: Seconds between job status checks (default: 30)
            max_wait_time: Maximum wait time in seconds before timeout (default: None, no timeout)
        """
        self.test_stats_csv = Path(test_stats_csv)
        self.priors_csv = Path(priors_csv)
        self.model_script = model_script
        self.model_version = model_version
        self.model_description = model_description
        self.local_debug = local_debug
        self.cache_dir = Path(cache_dir)
        self.seed = seed
        self.cache_sampling_seed = cache_sampling_seed if cache_sampling_seed is not None else seed
        self.max_tasks = max_tasks
        self.poll_interval = poll_interval
        self.max_wait_time = max_wait_time
        self.batch_config = None  # Loaded lazily when needed

        if not self.test_stats_csv.exists():
            raise FileNotFoundError(f"Test statistics CSV not found: {self.test_stats_csv}")

        if not self.priors_csv.exists():
            raise FileNotFoundError(f"Priors CSV not found: {self.priors_csv}")

        # Load parameter names from priors CSV
        from metadata.load_sbi_priors import get_param_names
        self.param_names = get_param_names(self.priors_csv)

        # Random number generator for sampling from pool (use fixed seed for reproducibility)
        self.rng = np.random.default_rng(self.cache_sampling_seed)

    def __repr__(self) -> str:
        """Return string representation of simulator."""
        return (
            f"QSPSimulator(\n"
            f"  parameters={len(self.param_names)},\n"
            f"  model_version='{self.model_version}',\n"
            f"  test_stats_csv='{self.test_stats_csv}',\n"
            f"  priors_csv='{self.priors_csv}',\n"
            f"  model_script='{self.model_script}',\n"
            f"  local_debug={self.local_debug},\n"
            f"  max_tasks={self.max_tasks},\n"
            f"  seed={self.seed},\n"
            f"  cache_sampling_seed={self.cache_sampling_seed}\n"
            f")"
        )

    def _generate_parameters(self, n_samples: int) -> np.ndarray:
        """
        Generate parameter samples from priors.

        Args:
            n_samples: Number of parameter sets to generate

        Returns:
            numpy array of shape (n_samples, num_params)
        """
        import pandas as pd

        # Load priors CSV
        priors_df = pd.read_csv(self.priors_csv)
        param_names = priors_df['name'].tolist()
        dist_types = priors_df['distribution'].tolist()
        dist_param1 = priors_df['dist_param1'].values
        dist_param2 = priors_df['dist_param2'].values

        # Create RNG for parameter generation (use self.seed for new simulations)
        rng = np.random.default_rng(self.seed)

        # Generate samples
        samples = np.zeros((n_samples, len(param_names)))
        for i in range(len(param_names)):
            if dist_types[i] == 'lognormal':
                samples[:, i] = rng.lognormal(
                    mean=dist_param1[i],
                    sigma=dist_param2[i],
                    size=n_samples
                )
            else:
                raise ValueError(f"Unsupported distribution: {dist_types[i]}")

        return samples

    def __call__(self, batch_size: Union[int, Tuple[int, ...]]) -> Tuple[np.ndarray, np.ndarray]:
        """
        Run QSP simulations and return parameter-observable pairs.

        Workflow:
        1. Check local cache for params+observables
        2. Check HPC for full simulations
        3. Check HPC for derived test statistics (or derive them)
        4. Download and cache locally
        5. If new simulations needed, generate params and run
        6. Return actual (params, observables) used

        Args:
            batch_size: Number of simulations to run (int or tuple of ints)
                       If tuple, computes product of dimensions (e.g., (10,) -> 10, (10, 5) -> 50)

        Returns:
            Tuple of (params, observables):
            - params: numpy array of shape (batch_size, num_params)
            - observables: numpy array of shape (batch_size, num_observables)
        """
        # Handle both int and tuple batch_size (BayesFlow passes tuple)
        if isinstance(batch_size, tuple):
            num_simulations = int(np.prod(batch_size))
        else:
            num_simulations = int(batch_size)

        print(f"\n🔬 QSP Simulator: {self.model_version} ({num_simulations} simulations requested)")
        print(f"   Model: {self.model_script}")
        print(f"   Mode: {'Local debug' if self.local_debug else 'HPC'}")

        # Compute hash keys
        priors_hash = self._compute_priors_hash()
        test_stats_hash = self._compute_test_stats_hash()

        print(f"\n📋 Configuration hashes:")
        print(f"   Priors hash: {priors_hash[:16]}... (model version + priors + model script)")
        print(f"   Test stats hash: {test_stats_hash[:16]}... (test statistics CSV)")

        # 1. Check local cache first (fast path)
        local_cache_key = hashlib.sha256(
            (priors_hash + test_stats_hash + self.model_version).encode()
        ).hexdigest()[:16]
        local_cache_dir = self.cache_dir / f"{self.model_version}_{local_cache_key}"
        local_cache_file = local_cache_dir / "test_stats.npy"

        print(f"\n🔍 Step 1: Checking local cache...")
        print(f"   Cache location: {local_cache_file}")

        local_params_file = local_cache_dir / "params.npy"

        if local_cache_file.exists():
            try:
                cached_test_stats = np.load(local_cache_file)
                n_cached = cached_test_stats.shape[0]
                print(f"   ✓ Found local cache with {n_cached} test statistics")

                # Try to load cached params (may not exist for older caches)
                cached_params = None
                if local_params_file.exists():
                    cached_params = np.load(local_params_file)
                    print(f"   ✓ Found cached parameters: {cached_params.shape}")
                else:
                    print(f"   ⚠️  No cached parameters (older format)")

                if n_cached >= num_simulations:
                    # Require cached params (no backward compatibility)
                    if cached_params is None:
                        raise RuntimeError(
                            f"Cache has test statistics but no parameters. "
                            f"This is an older cache format that is no longer supported. "
                            f"Please delete the cache directory and re-run: {local_cache_dir}"
                        )

                    # Sample subset if we have more than needed (use same indices for params and test stats)
                    if n_cached > num_simulations:
                        print(f"   → Sampling {num_simulations} from {n_cached} available")
                        indices = self.rng.choice(n_cached, size=num_simulations, replace=False)
                        cached_test_stats = cached_test_stats[indices]
                        cached_params = cached_params[indices]
                    else:
                        print(f"   → Using all {n_cached} cached test statistics")

                    print(f"   ✅ Returning cached parameter-observable pairs (no simulations needed)")
                    return cached_params, cached_test_stats
                else:
                    print(f"   ⚠️  Local cache has only {n_cached}/{num_simulations} needed")
                    print(f"   → Will check HPC for more data")
            except Exception as e:
                print(f"   ⚠️  Failed to load local cache: {e}")
                print(f"   → Will proceed to check HPC")
        else:
            print(f"   ✗ No local cache found")
            print(f"   → Will check HPC for full simulations")

        # 2. Check HPC for full simulations (if not using local mode)
        if not self.local_debug:
            print(f"\n🔍 Step 2: Checking HPC for full simulations...")
            from core.batch.hpc_job_manager import HPCJobManager
            job_manager = HPCJobManager()

            hpc_pool_id = f"{self.model_version}_{priors_hash[:8]}"
            print(f"   HPC pool ID: {hpc_pool_id}")
            # HPC path will be shown by job_manager.check_hpc_full_simulations()

            has_full_sims, hpc_pool_path, n_available = job_manager.check_hpc_full_simulations(
                self.model_version, priors_hash, num_simulations
            )

            if has_full_sims:
                print(f"   ✓ HPC has {n_available} full simulations (need {num_simulations})")
                print(f"   → Full simulations already exist, no need to re-run expensive QSP sims!")
            elif n_available > 0:
                # Insufficient simulations: run additional ones to reach target
                n_additional = num_simulations - n_available
                print(f"   ⚠️  HPC has {n_available} simulations but need {num_simulations}")
                print(f"   → Will run {n_additional} additional simulations to accumulate in pool")
                print(f"   → After accumulation, will derive test stats from complete pool")

                # Run additional simulations (they'll be added to pool automatically)
                print(f"\n🔄 Running {n_additional} additional simulations...")

                # Generate parameters for additional simulations ONLY
                print(f"   → Generating {n_additional} parameter sets from prior")
                additional_theta = self._generate_parameters(n_additional)

                # Create temporary CSV for additional parameter samples
                with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False) as tmp:
                    samples_csv = tmp.name
                    writer = csv.writer(tmp)
                    writer.writerow(self.param_names)
                    for row in additional_theta:
                        writer.writerow(row)

                try:
                    # Run additional simulations (added to pool, test stats returned but discarded)
                    _ = self._run_matlab_simulation(samples_csv, n_additional)
                    print(f"   ✓ Additional simulations completed and added to pool")
                finally:
                    Path(samples_csv).unlink(missing_ok=True)

                # Pool should now have enough simulations - continue to derivation
                print(f"   → Pool should now have {num_simulations} simulations")
            else:
                print(f"   ✗ No full simulations found on HPC")
                print(f"   → Will run {num_simulations} new full simulations on HPC")

            # If we reach here in HPC mode, we have enough full sims (or just added them)
            # Proceed to derive test stats from complete pool
            if not self.local_debug and (has_full_sims or n_available > 0):
                # 3. Check HPC for derived test statistics
                print(f"\n🔍 Step 3: Checking HPC for derived test statistics...")
                print(f"   Test stats hash: {test_stats_hash[:16]}...")
                # Validate that derived test stats match requested simulation count
                # (prevents stale test stats from smaller pool being reused)
                has_test_stats = job_manager.check_hpc_test_stats(
                    hpc_pool_path, test_stats_hash, expected_n_sims=num_simulations
                )

                if not has_test_stats:
                    print(f"   ✗ Test statistics not yet derived for this configuration")
                    print(f"   → Test statistics have changed or are new")
                    print(f"   → Will derive test stats from full simulations on HPC")
                    print(f"\n📊 Launching test statistics derivation job on HPC...")
                    print(f"   This is ~100x faster than re-running simulations!")

                    # Launch derivation job
                    job_id = job_manager.submit_derivation_job(
                        hpc_pool_path,
                        str(self.test_stats_csv),
                        test_stats_hash
                    )

                    # Wait for derivation job to complete
                    print(f"   ⏳ Waiting for derivation to complete...")
                    self._wait_for_completion([job_id], num_simulations)
                    print(f"   ✓ Derivation jobs finished")

                    # Verify that test stats were actually created
                    print(f"   → Verifying derivation output...")
                    has_test_stats_now = job_manager.check_hpc_test_stats(hpc_pool_path, test_stats_hash)

                    if not has_test_stats_now:
                        # Derivation failed - check logs
                        print(f"   ✗ Derivation did not produce expected output!")
                        print(f"   → Checking derivation logs on HPC...")

                        # Try to get error logs from batch_jobs/logs directory
                        project_name = 'pdac_2025'  # Extract from self if needed
                        log_path = f"{job_manager.config.remote_project_path}/projects/{project_name}/batch_jobs/logs"
                        log_cmd = f'ls -lt "{log_path}"/qsp_derive_*.err 2>/dev/null | head -3'
                        status, log_output = job_manager._ssh_exec(log_cmd)

                        if status == 0 and log_output.strip():
                            print(f"   → Recent derivation error logs:")
                            print(f"     {log_output.strip()}")

                        raise RuntimeError(
                            f"Derivation job completed but did not produce test statistics. "
                            f"Check HPC logs at: {log_path}/qsp_derive_*.err"
                        )

                    print(f"   ✓ Derivation output verified")
                else:
                    print(f"   ✓ Test statistics already derived on HPC")
                    print(f"   → Will download and cache locally")

                # 4. Download and cache parameters and test statistics
                print(f"\n📥 Step 4: Downloading parameters and test statistics from HPC...")
                params, test_stats = job_manager.download_test_stats(
                    hpc_pool_path, test_stats_hash, local_cache_dir
                )

                print(f"   Downloaded {test_stats.shape[0]} test statistics")

                # Require parameters (no backward compatibility)
                if params is None:
                    raise RuntimeError(
                        f"HPC has test statistics but no parameters. "
                        f"This indicates older simulation data that is no longer supported. "
                        f"Please re-run simulations to generate parameter data."
                    )

                print(f"   Downloaded {params.shape[0]} parameter sets")

                # Cache locally
                print(f"   💾 Caching locally at: {local_cache_dir}")
                local_cache_dir.mkdir(parents=True, exist_ok=True)
                np.save(local_cache_file, test_stats)
                local_params_file = local_cache_dir / "params.npy"
                np.save(local_params_file, params)
                print(f"   💾 Parameters cached: {local_params_file}")

                # Sample if we have more than needed (use same indices for params and test stats)
                if test_stats.shape[0] > num_simulations:
                    print(f"   → Sampling {num_simulations} from {test_stats.shape[0]} available")
                    indices = self.rng.choice(test_stats.shape[0], size=num_simulations, replace=False)
                    test_stats = test_stats[indices]
                    params = params[indices]

                print(f"\n   ✅ Complete: Returning {test_stats.shape[0]} parameter-observable pairs")
                return params, test_stats

        # 5. Need to run new simulations (no full sims on HPC or local mode)
        if self.local_debug:
            print(f"\n🔄 Running {num_simulations} new simulations locally...")
            print(f"   → Local debug mode enabled")
        else:
            print(f"\n🔄 Running {num_simulations} new simulations on HPC...")
            print(f"   → Full simulations will be saved to HPC persistent storage")
            print(f"   → Future runs with same priors can reuse these simulations")

        # Generate parameters for new simulations
        print(f"   → Generating {num_simulations} parameter sets from prior")
        theta_np = self._generate_parameters(num_simulations)

        # Create temporary CSV file for parameter samples
        with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False) as tmp:
            samples_csv = tmp.name
            writer = csv.writer(tmp)

            # Write header with parameter names
            writer.writerow(self.param_names)

            # Write parameter samples
            for row in theta_np:
                writer.writerow(row)

        try:
            # Run MATLAB simulations (with full output saving enabled)
            observables_np = self._run_matlab_simulation(samples_csv, num_simulations)

            # Cache locally (both params and test stats)
            print(f"\n   💾 Caching locally at: {local_cache_dir}")
            local_cache_dir.mkdir(parents=True, exist_ok=True)
            np.save(local_cache_file, observables_np)
            np.save(local_params_file, theta_np)
            print(f"   💾 Cached {theta_np.shape[0]} parameter sets")
            print(f"   💾 Cached {observables_np.shape[0]} test statistics")

            print(f"\n   ✅ Complete: {observables_np.shape[0]} simulations finished")

            if not self.local_debug:
                print(f"\n💡 Next time you run with the same priors:")
                print(f"   • Full simulations will be reused from HPC")
                print(f"   • Only test statistics will be derived (if they change)")
                print(f"   • This will be ~100x faster!")

            return theta_np, observables_np

        finally:
            # Clean up temporary file
            Path(samples_csv).unlink(missing_ok=True)

    def simulate_with_parameters(
        self,
        theta: np.ndarray,
        pool_suffix: str = 'posterior_predictive'
    ) -> np.ndarray:
        """
        Run QSP simulations for given parameter samples with caching.

        This method provides the same caching and pooling benefits as __call__(),
        but accepts pre-specified parameter values (e.g., posterior samples).

        Workflow:
        1. Check local cache for this parameter set + pool suffix
        2. Check HPC for full simulations in this pool
        3. Check HPC for derived test statistics
        4. Download and cache if available
        5. Run new simulations only if needed

        Args:
            theta: Parameter matrix (n_samples, n_params)
            pool_suffix: Suffix for pool identification (default: 'posterior_predictive')
                        This creates a separate pool for posterior predictive sims
                        while still allowing reuse across multiple PPC runs

        Returns:
            Test statistics array (n_samples, n_test_stats)
        """
        n_samples = theta.shape[0]

        print(f"\n🔬 QSP Simulator (with parameter caching): {n_samples} samples")
        print(f"   Pool suffix: {pool_suffix}")
        print(f"   Mode: {'Local debug' if self.local_debug else 'HPC'}")

        # Compute hash keys (same as __call__)
        priors_hash = self._compute_priors_hash()
        test_stats_hash = self._compute_test_stats_hash()

        # Create pool ID with suffix to separate posterior predictive from training
        # But still allow reuse of posterior predictive runs
        pool_id_base = f"{self.model_version}_{priors_hash[:8]}_{pool_suffix}"

        print(f"\n📋 Configuration:")
        print(f"   Model version: {self.model_version}")
        print(f"   Pool ID: {pool_id_base}")

        # 1. Check local cache
        local_cache_key = hashlib.sha256(
            (priors_hash + test_stats_hash + self.model_version + pool_suffix).encode()
        ).hexdigest()[:16]
        local_cache_dir = self.cache_dir / f"{pool_id_base}_{local_cache_key}"
        local_cache_file = local_cache_dir / "test_stats.npy"
        local_params_file = local_cache_dir / "params.npy"

        print(f"\n🔍 Step 1: Checking local cache...")
        print(f"   Cache location: {local_cache_file}")

        if local_cache_file.exists() and local_params_file.exists():
            try:
                cached_test_stats = np.load(local_cache_file)
                cached_params = np.load(local_params_file)
                n_cached = cached_test_stats.shape[0]

                print(f"   ✓ Found local cache with {n_cached} simulations")

                if n_cached >= n_samples:
                    # Sample subset if we have more than needed
                    if n_cached > n_samples:
                        print(f"   → Sampling {n_samples} from {n_cached} available")
                        indices = self.rng.choice(n_cached, size=n_samples, replace=False)
                        cached_test_stats = cached_test_stats[indices]
                        cached_params = cached_params[indices]

                    print(f"   ✅ Returning cached results (no simulations needed)")
                    return cached_test_stats
                else:
                    print(f"   ⚠️  Cache has only {n_cached}/{n_samples} needed")
            except Exception as e:
                print(f"   ⚠️  Failed to load cache: {e}")

        # 2. Check HPC for full simulations (if not in local mode)
        if not self.local_debug:
            print(f"\n🔍 Step 2: Checking HPC simulation pool...")
            from core.batch.hpc_job_manager import HPCJobManager
            job_manager = HPCJobManager()

            pool_path = f"{job_manager.config.simulation_pool_path}/{pool_id_base}"
            print(f"   → Pool path: {pool_path}")

            has_full_sims, _, n_available = job_manager.check_hpc_full_simulations(
                self.model_version + f"_{pool_suffix}", priors_hash, n_samples
            )

            if has_full_sims:
                print(f"   ✓ HPC has {n_available} simulations (need {n_samples})")

                # Check for derived test statistics
                print(f"\n🔍 Step 3: Checking HPC for derived test statistics...")
                has_test_stats = job_manager.check_hpc_test_stats(
                    pool_path, test_stats_hash, expected_n_sims=n_samples
                )

                if not has_test_stats:
                    print(f"   → Deriving test statistics from full simulations...")
                    job_id = job_manager.submit_derivation_job(
                        pool_path, str(self.test_stats_csv), test_stats_hash
                    )
                    self._wait_for_completion([job_id], n_samples)

                # Download test stats
                print(f"\n📥 Step 4: Downloading from HPC...")
                params, test_stats = job_manager.download_test_stats(
                    pool_path, test_stats_hash, local_cache_dir
                )

                # Cache locally
                local_cache_dir.mkdir(parents=True, exist_ok=True)
                np.save(local_cache_file, test_stats)
                np.save(local_params_file, params)

                # Sample if needed
                if test_stats.shape[0] > n_samples:
                    indices = self.rng.choice(test_stats.shape[0], size=n_samples, replace=False)
                    test_stats = test_stats[indices]

                print(f"\n   ✅ Returned cached results from HPC")
                return test_stats

        # 3. Need to run new simulations
        print(f"\n🔄 Running {n_samples} new simulations...")
        print(f"   → Simulations will be saved to pool for future reuse")

        # Create temporary CSV with provided parameters
        with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False) as tmp:
            samples_csv = tmp.name
            writer = csv.writer(tmp)
            writer.writerow(self.param_names)
            for row in theta:
                writer.writerow(row)

        try:
            # Run MATLAB simulations with pooling enabled
            observables = self._run_matlab_simulation(samples_csv, n_samples)

            # Cache locally
            print(f"\n   💾 Caching locally at: {local_cache_dir}")
            local_cache_dir.mkdir(parents=True, exist_ok=True)
            np.save(local_cache_file, observables)
            np.save(local_params_file, theta)

            print(f"\n   ✅ Complete: {observables.shape[0]} simulations finished")
            return observables

        finally:
            Path(samples_csv).unlink(missing_ok=True)

    def _compute_priors_hash(self) -> str:
        """
        Compute hash of priors configuration (excludes test statistics).

        Returns:
            SHA256 hash (full hex string)
        """
        hasher = hashlib.sha256()

        # Hash priors CSV content
        priors_content = self.priors_csv.read_text()
        hasher.update(priors_content.encode('utf-8'))

        # Hash model script name
        hasher.update(self.model_script.encode('utf-8'))

        # Hash model version
        hasher.update(self.model_version.encode('utf-8'))

        return hasher.hexdigest()

    def _compute_test_stats_hash(self) -> str:
        """
        Compute hash of test statistics CSV.

        Returns:
            SHA256 hash (full hex string)
        """
        test_stats_content = self.test_stats_csv.read_text()
        return hashlib.sha256(test_stats_content.encode('utf-8')).hexdigest()

    def _run_matlab_simulation(self, samples_csv: str, num_simulations: int) -> np.ndarray:
        """
        Run MATLAB simulation for parameter samples.

        For HPC mode (local_debug=False): Uses Python job submission via HPCJobManager
        For local mode (local_debug=True): Calls batch_worker directly via Python

        NOTE: Caching is handled by SimulationPoolManager in __call__().
              This method only executes simulations.

        Args:
            samples_csv: Path to CSV file with parameter samples
            num_simulations: Number of simulations

        Returns:
            Numpy array of observables (num_simulations x num_observables)
        """
        # Get project root directory
        project_root = Path(__file__).parent.parent.absolute()

        from scipy.io import loadmat, savemat

        if not self.local_debug:
            # HPC mode: Use Python job submission (fast - no MATLAB startup)
            # Validate SSH connection before submitting jobs
            self._validate_hpc_connection()

            # Import HPC job manager
            from core.batch.hpc_job_manager import HPCJobManager

            # Create job manager (loads from batch_credentials.yaml)
            job_manager = HPCJobManager()

            # Extract project name from test_stats_csv path
            # Expected format: projects/{project_name}/...
            project_name = 'pdac_2025'  # Default
            test_stats_str = str(self.test_stats_csv)
            if 'projects/' in test_stats_str:
                parts = test_stats_str.split('projects/')[1].split('/')
                if parts:
                    project_name = parts[0]

            # Compute simulation pool ID for full simulations
            priors_hash = self._compute_priors_hash()
            simulation_pool_id = f"{self.model_version}_{priors_hash[:8]}"

            # Calculate jobs_per_chunk dynamically based on max_tasks
            # Ensure at least 1 simulation per task
            jobs_per_chunk = max(1, (num_simulations + self.max_tasks - 1) // self.max_tasks)
            n_tasks = (num_simulations + jobs_per_chunk - 1) // jobs_per_chunk
            print(f"   → Splitting {num_simulations} simulations into {n_tasks} tasks ({jobs_per_chunk} sims/task)")

            # Submit jobs via Python (no MATLAB startup!)
            job_info = job_manager.submit_jobs(
                samples_csv=samples_csv,
                test_stats_csv=str(self.test_stats_csv),
                model_script=self.model_script,
                num_simulations=num_simulations,
                project_name=project_name,
                seed=self.seed,
                jobs_per_chunk=jobs_per_chunk,
                skip_sync=False,  # Sync codebase first
                save_full_simulations=True,  # Enable full simulation saving
                simulation_pool_id=simulation_pool_id  # Pool ID for HPC storage
            )

            # Wait for jobs to complete
            self._wait_for_completion(job_info.job_ids, num_simulations)

            # Collect results via Python (no MATLAB needed!)
            observables_matrix = job_manager.collect_results(
                state_file=job_info.state_file
            )

            return observables_matrix

        else:
            # Local mode: Call batch_worker directly from Python
            import json
            import os
            import shutil

            # Set up batch_worker input directory
            project_name = 'pdac_2025'
            input_dir = project_root / 'projects' / project_name / 'batch_jobs' / 'input'
            output_dir = project_root / 'projects' / project_name / 'batch_jobs' / 'output'

            input_dir.mkdir(parents=True, exist_ok=True)
            output_dir.mkdir(parents=True, exist_ok=True)

            # Copy parameter samples to input directory
            params_dest = input_dir / 'params.csv'
            shutil.copy(samples_csv, params_dest)

            # Copy test statistics CSV to input directory
            test_stats_dest = input_dir / 'test_stats.csv'
            shutil.copy(self.test_stats_csv, test_stats_dest)

            # Create job_config.json for batch_worker
            job_config = {
                'project_name': project_name,
                'n_simulations': num_simulations,
                'seed': self.seed,
                'jobs_per_chunk': self.jobs_per_chunk,
                'model_script': self.model_script or 'immune_oncology_model_PDAC',
                'test_stats_csv': f'projects/{project_name}/batch_jobs/input/test_stats.csv',
                'param_csv': f'projects/{project_name}/batch_jobs/input/params.csv'
            }

            job_config_file = input_dir / 'job_config.json'
            with open(job_config_file, 'w') as f:
                json.dump(job_config, f, indent=2)

            # Set SLURM environment variables for local execution
            os.environ['SLURM_ARRAY_TASK_ID'] = '0'
            os.environ['SLURM_JOB_ID'] = 'local'
            os.environ['SLURMD_NODENAME'] = 'localhost'

            # Call batch_worker directly
            matlab_cmd = (
                f"cd('{project_root}'); "
                f"startup; "
                f"batch_worker('{project_name}'); "
                f"exit;"
            )

            # Run MATLAB from project root
            result = subprocess.run(
                ['matlab', '-batch', matlab_cmd],
                capture_output=True,
                text=True,
                cwd=str(project_root)
            )

            if result.returncode != 0:
                print(f"\n❌ MATLAB simulation failed")
                print(f"STDOUT:\n{result.stdout}")
                print(f"STDERR:\n{result.stderr}")
                raise RuntimeError(f"MATLAB simulation failed with return code {result.returncode}")

            # Load results from batch_worker output
            test_stats_output = output_dir / 'chunk_000_test_stats.csv'
            if not test_stats_output.exists():
                raise FileNotFoundError(f"Test statistics output not found: {test_stats_output}")

            observables_matrix = np.loadtxt(test_stats_output, delimiter=',', ndmin=2)
            # Ensure 2D shape (num_simulations, num_observables)
            if observables_matrix.ndim == 1:
                observables_matrix = observables_matrix.reshape(1, -1)

            return observables_matrix

    def _load_batch_config(self) -> Dict:
        """
        Load batch configuration from batch_credentials.yaml.

        Returns:
            Dictionary with SSH and cluster configuration
        """
        if self.batch_config is not None:
            return self.batch_config

        config_file = Path('batch_credentials.yaml')
        if not config_file.exists():
            raise FileNotFoundError(
                "batch_credentials.yaml not found. This file is required for HPC job monitoring."
            )

        with open(config_file, 'r') as f:
            config = yaml.safe_load(f)

        # Extract SSH settings
        ssh_config = config.get('ssh', {})
        self.batch_config = {
            'ssh_host': ssh_config.get('host', ''),
            'ssh_user': ssh_config.get('user', ''),
            'ssh_key': ssh_config.get('key', ''),
        }

        if not self.batch_config['ssh_host']:
            raise ValueError("SSH host not configured in batch_credentials.yaml")

        return self.batch_config

    def _validate_hpc_connection(self):
        """
        Validate SSH connection to HPC cluster (fast fail).

        Raises:
            RuntimeError: If SSH connection cannot be established
        """
        try:
            # Import HPC job manager
            from core.batch.hpc_job_manager import HPCJobManager

            # Create job manager (loads from batch_credentials.yaml)
            job_manager = HPCJobManager()

            # Validate SSH connection (fast - should return in 1-2s)
            job_manager.validate_ssh_connection(timeout=5)

        except FileNotFoundError as e:
            raise FileNotFoundError(str(e))
        except Exception as e:
            raise RuntimeError(f"HPC connection validation failed: {e}")

    def _check_job_status(self, job_id: str) -> Dict[str, int]:
        """
        Check status of SLURM job array via SSH.

        Args:
            job_id: SLURM job ID

        Returns:
            Dictionary with counts: {' completed': N, 'running': N, 'pending': N, 'failed': N}
        """
        config = self._load_batch_config()

        # Build SSH command base
        ssh_base = ['ssh']
        if config['ssh_key']:
            ssh_base.extend(['-i', config['ssh_key']])
        ssh_base.extend([
            '-o', 'BatchMode=yes',
            '-o', 'StrictHostKeyChecking=no'
        ])
        # Handle SSH config alias (user is empty) vs direct connection (user@host)
        if config['ssh_user']:
            ssh_base.append(f"{config['ssh_user']}@{config['ssh_host']}")
        else:
            ssh_base.append(config['ssh_host'])

        # Initialize status
        status = {
            'completed': 0,
            'running': 0,
            'pending': 0,
            'failed': 0
        }

        try:
            # First check squeue for active jobs (most reliable for running/pending)
            # Use --array flag to get one entry per array task
            ssh_cmd = ssh_base + [f'squeue -j {job_id} --array --format="%i %T" --noheader 2>/dev/null']
            result = subprocess.run(
                ssh_cmd,
                capture_output=True,
                text=True,
                timeout=30
            )

            # Parse squeue output (active jobs only)
            # Each line is "job_id state"
            if result.returncode == 0 and result.stdout.strip():
                lines = [line.strip() for line in result.stdout.split('\n') if line.strip()]
                for line in lines:
                    parts = line.split()
                    if len(parts) >= 2:
                        state_upper = parts[1].upper()
                        if 'RUNNING' in state_upper:
                            status['running'] += 1
                        elif 'PENDING' in state_upper:
                            status['pending'] += 1

            # Always check sacct for completed/failed jobs (not just when queue is empty)
            # Completed jobs disappear from squeue, so we need to check sacct in parallel
            # Use simple sacct query without time filter (job ID is enough to limit scope)
            ssh_cmd = ssh_base + [
                f'sacct -j {job_id} --format=JobID,State --noheader --parsable2'
            ]
            result = subprocess.run(
                ssh_cmd,
                capture_output=True,
                text=True,
                timeout=30
            )

            if result.returncode == 0 and result.stdout.strip():
                lines = [line.strip() for line in result.stdout.split('\n') if line.strip()]

                # Parse "jobid|state" format
                for line in lines:
                    parts = line.split('|')
                    if len(parts) >= 2:
                        job_part = parts[0]
                        state = parts[1]

                        # Only count main array tasks (format: 12345_0, 12345_1, ...)
                        # Skip: main job (12345), sub-steps (12345_0.batch, 12345_0.extern)
                        if '_' in job_part and '.' not in job_part:
                            state_upper = state.upper()
                            if 'COMPLETED' in state_upper:
                                status['completed'] += 1
                            elif 'FAILED' in state_upper or 'CANCELLED' in state_upper or 'TIMEOUT' in state_upper:
                                status['failed'] += 1
                            # Don't double-count running/pending from sacct if already counted in squeue
                            # (sacct may show them in RUNNING state even if not in squeue yet)

            return status

        except subprocess.TimeoutExpired:
            raise RuntimeError("SSH connection timeout while checking job status")
        except Exception as e:
            raise RuntimeError(f"Failed to check job status: {e}")

    def _wait_for_completion(self, job_ids: List[str], num_simulations: int):
        """
        Wait for HPC jobs to complete with progress updates.

        Args:
            job_ids: List of SLURM job IDs to monitor
            num_simulations: Expected number of simulations
        """
        print(f"\n   ⏳ Waiting for jobs to complete...")

        # Give SLURM a few seconds to register the jobs before first check
        time.sleep(5)

        start_time = time.time()
        max_tasks_seen = 0  # Track the maximum number of tasks we've seen

        while True:
            # Check status of all jobs
            total_status = {
                'completed': 0,
                'running': 0,
                'pending': 0,
                'failed': 0
            }

            for job_id in job_ids:
                try:
                    status = self._check_job_status(job_id)
                    for key in total_status:
                        total_status[key] += status[key]
                except Exception as e:
                    print(f"  ⚠️  Warning: Could not check status for job {job_id}: {e}")

            # Calculate progress
            total_tasks = sum(total_status.values())
            max_tasks_seen = max(max_tasks_seen, total_tasks)

            if total_tasks > 0:
                completed_pct = (total_status['completed'] / total_tasks) * 100
            else:
                completed_pct = 0

            # Show progress after every check
            elapsed = time.time() - start_time
            elapsed_str = f"{int(elapsed // 60)}m {int(elapsed % 60)}s"

            print(f"   📊 {total_status['completed']}/{total_tasks} done ({completed_pct:.1f}%) | "
                  f"Running: {total_status['running']}, Pending: {total_status['pending']}, "
                  f"Failed: {total_status['failed']} | {elapsed_str}")

            # Check if all jobs completed or failed
            active_jobs = total_status['running'] + total_status['pending']

            # Break conditions:
            # 1. We've seen tasks and they're all done (completed + failed = total)
            if total_tasks > 0 and active_jobs == 0:
                if total_status['failed'] > 0:
                    print(f"   ⚠️  {total_status['failed']} task(s) failed")
                break
            # 2. No tasks visible but we previously saw them (they completed and disappeared)
            elif total_tasks == 0 and max_tasks_seen > 0 and elapsed > 30:
                print(f"   ✅ All {max_tasks_seen} jobs completed (no longer visible in queue)")
                break
            # 3. Waited a while and never saw any tasks (possible monitoring failure, proceed anyway)
            elif total_tasks == 0 and elapsed > 120:
                print("   ⚠️  No jobs visible in queue after 2 minutes - proceeding to download")
                break

            # Check timeout
            if self.max_wait_time and (time.time() - start_time) > self.max_wait_time:
                raise TimeoutError(
                    f"Job monitoring timeout after {self.max_wait_time}s. "
                    f"Jobs may still be running on HPC."
                )

            # Wait before next check
            time.sleep(self.poll_interval)


def get_observed_data(
    test_stats_csv: Union[str, Path],
    value_column: str = 'mean'
) -> Dict[str, np.ndarray]:
    """
    Extract observed data from test statistics CSV as dictionary.

    Args:
        test_stats_csv: Path to test statistics CSV file
        value_column: Column name to use for observed values (default: 'mean')

    Returns:
        Dictionary with observable names as keys and 2D numpy arrays as values.
        Each array has shape (1, 1) for compatibility with BayesFlow workflow.

    Example:
        obs = get_observed_data('projects/pdac_2025/cache/test_stats.csv')
        posterior_samples = workflow.sample(conditions=obs, num_samples=1000)
    """
    import pandas as pd

    test_stats_csv = Path(test_stats_csv)
    if not test_stats_csv.exists():
        raise FileNotFoundError(f"Test statistics CSV not found: {test_stats_csv}")

    # Read CSV
    df = pd.read_csv(test_stats_csv)

    if value_column not in df.columns:
        raise ValueError(
            f"Column '{value_column}' not found in test statistics CSV. "
            f"Available columns: {', '.join(df.columns)}"
        )

    if 'test_statistic_id' not in df.columns:
        raise ValueError(
            f"Column 'test_statistic_id' not found in test statistics CSV. "
            f"Available columns: {', '.join(df.columns)}"
        )

    # Extract observable names and values
    observable_names = df['test_statistic_id'].tolist()
    observed_values = df[value_column].values

    # Build dictionary with 2D arrays (1, 1) for each observable
    obs_dict = {}
    for i, obs_name in enumerate(observable_names):
        obs_dict[obs_name] = observed_values[i:i+1].reshape(1, 1)

    return obs_dict


def qsp_simulator(
    test_stats_csv: Union[str, Path],
    priors_csv: Union[str, Path],
    model_script: str = '',
    model_version: str = 'v1',
    model_description: str = '',
    local_debug: bool = True,
    cache_dir: Union[str, Path] = 'projects/pdac_2025/cache/sbi_simulations',
    seed: int = 2025,
    cache_sampling_seed: Optional[int] = None,
    max_tasks: int = 10,
    poll_interval: int = 30,
    max_wait_time: Optional[int] = None
) -> QSPSimulator:
    """
    Create a QSP simulator for SBI workflows.

    This function returns a callable simulator that can be used with
    sbi.inference.simulate_for_sbi to generate training data for neural
    density estimators.

    Simulations are cached in pools organized by model version and configuration.
    Multiple runs with the same model version will accumulate and reuse simulations
    from the pool, enabling efficient iteration and exploration.

    Args:
        test_stats_csv: Path to test statistics CSV defining observables
        priors_csv: Path to priors CSV defining parameter names and distributions
        model_script: MATLAB model script name (e.g., 'immune_oncology_model_PDAC')
        model_version: Descriptive version name (e.g., 'baseline_gvax')
        model_description: Brief description of model configuration
        local_debug: If True, run locally; if False, submit to HPC
        cache_dir: Base directory for simulation pools (default: cache/sbi_simulations)
        seed: Random seed for reproducibility (used for new simulations)
        cache_sampling_seed: Fixed seed for reproducible cache sampling (default: None, uses seed)
                            Set to fixed value to ensure consistent correlations across runs
        max_tasks: Maximum number of parallel SLURM array tasks (default: 10)
        poll_interval: Seconds between job status checks when using HPC (default: 30)
        max_wait_time: Maximum wait time in seconds before timeout (default: None, no timeout)

    Returns:
        Callable simulator compatible with simulate_for_sbi

    Example:
        from sbi.inference import simulate_for_sbi
        from metadata.qsp_simulator import qsp_simulator
        from metadata.load_sbi_priors import load_prior

        # Load prior
        priors_csv = 'projects/pdac_2025/cache/pdac_sbi_priors.csv'
        prior = load_prior(priors_csv)

        # Create simulator (for HPC with max 20 parallel tasks)
        simulator = qsp_simulator(
            test_stats_csv='projects/pdac_2025/cache/test_stats.csv',
            priors_csv=priors_csv,
            model_script='immune_oncology_model_PDAC',
            model_version='baseline_gvax',
            model_description='PDAC baseline: 8 params, 12 obs, GVAX',
            local_debug=False,
            max_tasks=20,
            poll_interval=60  # Check every minute
        )

        # Generate training data (will reuse from pool if available)
        theta, x = simulate_for_sbi(simulator, prior, num_simulations=100)
    """
    return QSPSimulator(
        test_stats_csv=test_stats_csv,
        priors_csv=priors_csv,
        model_script=model_script,
        model_version=model_version,
        model_description=model_description,
        local_debug=local_debug,
        cache_dir=cache_dir,
        seed=seed,
        cache_sampling_seed=cache_sampling_seed,
        max_tasks=max_tasks,
        poll_interval=poll_interval,
        max_wait_time=max_wait_time
    )
