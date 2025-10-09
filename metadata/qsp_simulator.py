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
from pathlib import Path
from typing import Union, Tuple, Optional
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
        local_debug: bool = True,
        cache_dir: Union[str, Path] = 'projects/pdac_2025/cache/sbi_prior_simulations',
        seed: int = 2025,
        jobs_per_chunk: int = 20
    ):
        """
        Initialize QSP simulator.

        Args:
            test_stats_csv: Path to test statistics CSV defining observables
            priors_csv: Path to priors CSV defining parameter names and distributions
            model_script: MATLAB model script name (e.g., 'immune_oncology_model_PDAC')
            local_debug: If True, run locally; if False, submit to HPC
            cache_dir: Directory for caching simulation results
            seed: Random seed for reproducibility
            jobs_per_chunk: Number of jobs per HPC array task (default: 20)
        """
        self.test_stats_csv = Path(test_stats_csv)
        self.priors_csv = Path(priors_csv)
        self.model_script = model_script
        self.local_debug = local_debug
        self.cache_dir = Path(cache_dir)
        self.seed = seed
        self.jobs_per_chunk = jobs_per_chunk

        if not self.test_stats_csv.exists():
            raise FileNotFoundError(f"Test statistics CSV not found: {self.test_stats_csv}")

        if not self.priors_csv.exists():
            raise FileNotFoundError(f"Priors CSV not found: {self.priors_csv}")

        # Load parameter names from priors CSV
        from metadata.load_sbi_priors import get_param_names
        self.param_names = get_param_names(self.priors_csv)

    def __repr__(self) -> str:
        """Return string representation of simulator."""
        return (
            f"QSPSimulator(\n"
            f"  parameters={len(self.param_names)},\n"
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
        observables for parameter samples.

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
        print(f"  Parameter samples: {num_simulations} x {num_params}")
        print(f"  Test statistics CSV: {self.test_stats_csv}")
        print(f"  Local debug mode: {self.local_debug}")

        # Create temporary CSV file for parameter samples
        with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False) as tmp:
            samples_csv = tmp.name
            writer = csv.writer(tmp)

            # Write header with parameter names
            writer.writerow(self.param_names)

            # Write parameter samples
            for row in theta_np:
                writer.writerow(row)

        print(f"  Parameter samples written to: {samples_csv}")

        try:
            # Call MATLAB function to run simulations
            observables_np = self._run_matlab_simulation(samples_csv, num_simulations)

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

        Args:
            samples_csv: Path to CSV file with parameter samples
            num_simulations: Number of simulations

        Returns:
            Numpy array of observables (num_simulations x num_observables)
        """
        # Construct MATLAB command
        matlab_cmd = (
            f"[params_matrix, observables_matrix, metadata] = run_sbi_prior_simulations("
            f"'{samples_csv}', "
            f"'{self.test_stats_csv}', "
            f"{num_simulations}, "
            f"'seed', {self.seed}, "
            f"'model_script', '{self.model_script}', "
            f"'local_debug', {str(self.local_debug).lower()}, "
            f"'cache_dir', '{self.cache_dir}', "
            f"'jobs_per_chunk', {self.jobs_per_chunk}, "
            f"'use_cache', true); "
            f"exit;"
        )

        print(f"\n  Calling MATLAB simulation...")
        print(f"  Command: run_sbi_prior_simulations(...)")

        # Run MATLAB
        result = subprocess.run(
            ['matlab', '-batch', matlab_cmd],
            capture_output=True,
            text=True
        )

        if result.returncode != 0:
            print(f"\n  ❌ MATLAB simulation failed")
            print(f"  STDOUT:\n{result.stdout}")
            print(f"  STDERR:\n{result.stderr}")
            raise RuntimeError(f"MATLAB simulation failed with return code {result.returncode}")

        # Print MATLAB output
        if result.stdout:
            print(f"\n  MATLAB output:")
            for line in result.stdout.split('\n'):
                if line.strip():
                    print(f"    {line}")

        # Load results from cache
        # The MATLAB function saves results to cache and returns them
        # We need to load the observables from the output

        # Find the cache file from MATLAB output
        cache_key_line = [line for line in result.stdout.split('\n') if 'Results saved to:' in line]
        if cache_key_line:
            cache_file = cache_key_line[0].split('Results saved to:')[1].strip()
            print(f"\n  Loading results from cache: {cache_file}")

            # Load MATLAB .mat file
            mat_data = loadmat(cache_file)
            observables_matrix = mat_data['observables_matrix']

            return observables_matrix
        else:
            # Fallback: try to load from batch output directory
            output_dir = Path('projects/pdac_2025/batch_jobs/output')
            observables_file = output_dir / 'chunk_000_test_stats.csv'

            if observables_file.exists():
                print(f"  Loading observables from: {observables_file}")
                observables_matrix = np.loadtxt(observables_file, delimiter=',')
                return observables_matrix
            else:
                raise RuntimeError(
                    f"Could not find observables output. "
                    f"Expected cache file or {observables_file}"
                )


def qsp_simulator(
    test_stats_csv: Union[str, Path],
    priors_csv: Union[str, Path],
    model_script: str = '',
    local_debug: bool = True,
    cache_dir: Union[str, Path] = 'projects/pdac_2025/cache/sbi_prior_simulations',
    seed: int = 2025,
    jobs_per_chunk: int = 20
) -> QSPSimulator:
    """
    Create a QSP simulator for SBI workflows.

    This function returns a callable simulator that can be used with
    sbi.inference.simulate_for_sbi to generate training data for neural
    density estimators.

    Args:
        test_stats_csv: Path to test statistics CSV defining observables
        priors_csv: Path to priors CSV defining parameter names and distributions
        model_script: MATLAB model script name (e.g., 'immune_oncology_model_PDAC')
        local_debug: If True, run locally; if False, submit to HPC
        cache_dir: Directory for caching simulation results
        seed: Random seed for reproducibility
        jobs_per_chunk: Number of jobs per HPC array task (default: 20)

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
            local_debug=False,
            jobs_per_chunk=50
        )

        # Generate training data
        theta, x = simulate_for_sbi(simulator, prior, num_simulations=100)
    """
    return QSPSimulator(
        test_stats_csv=test_stats_csv,
        priors_csv=priors_csv,
        model_script=model_script,
        local_debug=local_debug,
        cache_dir=cache_dir,
        seed=seed,
        jobs_per_chunk=jobs_per_chunk
    )
