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
        jobs_per_chunk: int = 20,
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
            seed: Random seed for reproducibility
            jobs_per_chunk: Number of jobs per HPC array task (default: 20)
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
        self.jobs_per_chunk = jobs_per_chunk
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

        # Random number generator for sampling from pool
        self.rng = np.random.default_rng(seed)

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
            f"  jobs_per_chunk={self.jobs_per_chunk},\n"
            f"  seed={self.seed}\n"
            f")"
        )

    def __call__(self, theta: torch.Tensor) -> torch.Tensor:
        """
        Run QSP simulation for given parameter values.

        This method is called by sbi.inference.simulate_for_sbi to generate
        observables for parameter samples. Uses simulation pool for caching
        and reuse across runs.

        Args:
            theta: Parameter tensor of shape (num_simulations, num_params)
                   Each row is a parameter vector sampled from the prior

        Returns:
            Observables tensor of shape (num_simulations, num_observables)
            Each row contains model outputs (test statistics) for the corresponding parameters
        """
        # Convert theta to numpy
        theta_np = theta.cpu().numpy() if theta.is_cuda else theta.numpy()

        num_simulations = theta_np.shape[0]
        num_params = theta_np.shape[1]

        print(f"\n=== QSP Simulator Called ===")
        print(f"  Model version: {self.model_version}")
        print(f"  Parameter samples: {num_simulations} x {num_params}")
        print(f"  Test statistics CSV: {self.test_stats_csv}")
        print(f"  Local debug mode: {self.local_debug}")

        # Initialize simulation pool manager
        from metadata.simulation_pool import SimulationPoolManager
        pool_manager = SimulationPoolManager(
            cache_dir=self.cache_dir,
            model_version=self.model_version,
            model_description=self.model_description,
            priors_csv=self.priors_csv,
            test_stats_csv=self.test_stats_csv,
            model_script=self.model_script
        )

        # Check available simulations in pool
        available = pool_manager.get_available_simulations()
        print(f"  📦 Pool has {available} simulations")

        if available >= num_simulations:
            # Load from pool (randomly sample if more than needed)
            print(f"  ✅ Loading {num_simulations} from pool (no new simulations needed)")
            _, observables_np = pool_manager.load_simulations(num_simulations, self.rng)
            observables = torch.tensor(observables_np, dtype=torch.float32)
            print(f"  Observables: {observables.shape[0]} x {observables.shape[1]}")
            return observables

        # Need more simulations
        n_needed = num_simulations - available
        print(f"  🔄 Need {n_needed} more simulations")

        # Load existing from pool if any
        params_existing = None
        obs_existing = None
        if available > 0:
            print(f"  📥 Loading {available} existing simulations from pool")
            params_existing, obs_existing = pool_manager.load_simulations(available, self.rng)

        # Run new simulations for the gap
        # We need to use the corresponding parameter samples from theta
        # For simplicity, use the last n_needed samples (since prior is i.i.d.)
        theta_new = theta_np[-n_needed:]

        print(f"  🚀 Running {n_needed} new simulations...")

        # Create temporary CSV file for new parameter samples
        with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False) as tmp:
            samples_csv = tmp.name
            writer = csv.writer(tmp)

            # Write header with parameter names
            writer.writerow(self.param_names)

            # Write parameter samples
            for row in theta_new:
                writer.writerow(row)

        try:
            # Run MATLAB simulations
            obs_new = self._run_matlab_simulation(samples_csv, n_needed)

            # Add new batch to pool
            print(f"  💾 Adding {n_needed} simulations to pool...")
            batch_file = pool_manager.add_batch(theta_new, obs_new, self.seed)
            print(f"  ✅ Saved batch: {batch_file}")

            # Combine existing + new
            if obs_existing is not None:
                observables_np = np.vstack([obs_existing, obs_new])
            else:
                observables_np = obs_new

            # Convert to torch tensor
            observables = torch.tensor(observables_np, dtype=torch.float32)

            print(f"  ✅ Simulation complete")
            print(f"  Observables: {observables.shape[0]} x {observables.shape[1]}")

            return observables

        finally:
            # Clean up temporary file
            Path(samples_csv).unlink(missing_ok=True)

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

            # Submit jobs via Python (no MATLAB startup!)
            job_info = job_manager.submit_jobs(
                samples_csv=samples_csv,
                test_stats_csv=str(self.test_stats_csv),
                model_script=self.model_script,
                num_simulations=num_simulations,
                project_name=project_name,
                seed=self.seed,
                jobs_per_chunk=self.jobs_per_chunk,
                skip_sync=False  # Sync codebase first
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
            print(f"\n  🖥️  Running batch_worker locally...")
            print(f"  Project root: {project_root}")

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
            print(f"  ✓ Parameters copied to {params_dest}")

            # Copy test statistics CSV to input directory
            test_stats_dest = input_dir / 'test_stats.csv'
            shutil.copy(self.test_stats_csv, test_stats_dest)
            print(f"  ✓ Test statistics copied to {test_stats_dest}")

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
            print(f"  ✓ Job configuration created")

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
                print(f"\n  ❌ MATLAB simulation failed")
                print(f"  STDOUT:\n{result.stdout}")
                print(f"  STDERR:\n{result.stderr}")
                raise RuntimeError(f"MATLAB simulation failed with return code {result.returncode}")

            # Print MATLAB output
            if result.stdout:
                print(f"\n  batch_worker output:")
                for line in result.stdout.split('\n'):
                    if line.strip():
                        print(f"    {line}")

            # Load results from batch_worker output
            print(f"\n  📥 Loading results from batch_worker output...")
            test_stats_output = output_dir / 'chunk_000_test_stats.csv'
            if not test_stats_output.exists():
                raise FileNotFoundError(f"Test statistics output not found: {test_stats_output}")

            observables_matrix = np.loadtxt(test_stats_output, delimiter=',', ndmin=2)
            # Ensure 2D shape (num_simulations, num_observables)
            if observables_matrix.ndim == 1:
                observables_matrix = observables_matrix.reshape(1, -1)
            print(f"  ✓ Loaded {observables_matrix.shape[0]} simulations from batch_worker")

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
        print(f"\n  🔍 Validating HPC connection...")

        try:
            # Import HPC job manager
            from core.batch.hpc_job_manager import HPCJobManager

            # Create job manager (loads from batch_credentials.yaml)
            job_manager = HPCJobManager()

            # Validate SSH connection (fast - should return in 1-2s)
            job_manager.validate_ssh_connection(timeout=5)

            print(f"  ✅ HPC connection validated ({job_manager.config.ssh_host})")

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

            # If no active jobs in squeue, check sacct for completed/failed jobs
            # Use starttime filter to avoid picking up old jobs
            # Use --allocations flag to get only main job steps, not .batch/.extern sub-steps
            if status['running'] == 0 and status['pending'] == 0:
                ssh_cmd = ssh_base + [
                    f'sacct -j {job_id} --format=JobID,State --noheader --parsable2 '
                    f'--allocations --starttime=now-1hour 2>/dev/null'
                ]
                result = subprocess.run(
                    ssh_cmd,
                    capture_output=True,
                    text=True,
                    timeout=30
                )

                if result.returncode == 0 and result.stdout.strip():
                    lines = [line.strip() for line in result.stdout.split('\n') if line.strip()]
                    # Parse "jobid|state" format, skip sub-steps like ".batch"
                    for line in lines:
                        parts = line.split('|')
                        if len(parts) >= 2:
                            job_part = parts[0]
                            state = parts[1]
                            # Only count main array tasks, not sub-steps
                            if '_' in job_part and '.' not in job_part:
                                state_upper = state.upper()
                                if 'COMPLETED' in state_upper:
                                    status['completed'] += 1
                                elif 'FAILED' in state_upper or 'CANCELLED' in state_upper or 'TIMEOUT' in state_upper:
                                    status['failed'] += 1
                                elif 'RUNNING' in state_upper:
                                    status['running'] += 1
                                elif 'PENDING' in state_upper:
                                    status['pending'] += 1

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
        print(f"\n  ⏳ Waiting for HPC jobs to complete...")
        print(f"  📊 Monitoring {len(job_ids)} job(s)")

        # Give SLURM a few seconds to register the jobs before first check
        print(f"  ⏸️  Waiting 5s for job registration...")
        time.sleep(5)

        start_time = time.time()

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
            if total_tasks > 0:
                completed_pct = (total_status['completed'] / total_tasks) * 100
            else:
                completed_pct = 0

            # Show progress after every check
            elapsed = time.time() - start_time
            elapsed_str = f"{int(elapsed // 60)}m {int(elapsed % 60)}s"

            print(f"  📊 {total_status['completed']}/{total_tasks} done ({completed_pct:.1f}%) | "
                  f"Running: {total_status['running']}, Pending: {total_status['pending']}, "
                  f"Failed: {total_status['failed']} | Elapsed: {elapsed_str}")

            # Check if all jobs completed or failed
            active_jobs = total_status['running'] + total_status['pending']

            # Only break if we've seen tasks and they're all done
            if total_tasks > 0 and active_jobs == 0:
                print(f"  ✅ All jobs completed!")
                if total_status['failed'] > 0:
                    print(f"  ⚠️  Warning: {total_status['failed']} task(s) failed")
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
) -> torch.Tensor:
    """
    Extract observed data (x_o) from test statistics CSV.

    Args:
        test_stats_csv: Path to test statistics CSV file
        value_column: Column name to use for observed values (default: 'mean')

    Returns:
        Torch tensor of observed values with shape (num_observables,)

    Example:
        x_o = get_observed_data('projects/pdac_2025/cache/test_stats.csv')
        posterior_samples = posterior.sample((1000,), x=x_o)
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

    # Extract observed values
    observed_values = df[value_column].values

    # Convert to torch tensor
    x_o = torch.tensor(observed_values, dtype=torch.float32)

    return x_o


def qsp_simulator(
    test_stats_csv: Union[str, Path],
    priors_csv: Union[str, Path],
    model_script: str = '',
    model_version: str = 'v1',
    model_description: str = '',
    local_debug: bool = True,
    cache_dir: Union[str, Path] = 'projects/pdac_2025/cache/sbi_simulations',
    seed: int = 2025,
    jobs_per_chunk: int = 20,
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
        seed: Random seed for reproducibility
        jobs_per_chunk: Number of jobs per HPC array task (default: 20)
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

        # Create simulator (for HPC with 50 jobs per chunk)
        simulator = qsp_simulator(
            test_stats_csv='projects/pdac_2025/cache/test_stats.csv',
            priors_csv=priors_csv,
            model_script='immune_oncology_model_PDAC',
            model_version='baseline_gvax',
            model_description='PDAC baseline: 8 params, 12 obs, GVAX',
            local_debug=False,
            jobs_per_chunk=50,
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
        jobs_per_chunk=jobs_per_chunk,
        poll_interval=poll_interval,
        max_wait_time=max_wait_time
    )
