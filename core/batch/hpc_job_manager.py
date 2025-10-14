#!/usr/bin/env python3
"""
HPC Job Manager for QSP Simulations

This module handles all HPC job submission, monitoring, and result collection
for QSP simulations. It replaces the MATLAB-based batch_execute.m workflow
with pure Python for faster job submission and better error handling.

Key features:
- Fast SSH connection validation (1-2s)
- Rsync codebase syncing with exclusions
- SLURM job submission and management
- Job state tracking (Python pickle format)
- Result collection and aggregation

Usage:
    from metadata.hpc_job_manager import HPCJobManager

    manager = HPCJobManager(batch_config)
    manager.validate_ssh_connection()  # Fast validation

    job_info = manager.submit_jobs(
        samples_csv='path/to/samples.csv',
        model_config='path/to/model_config.mat',
        num_simulations=100,
        project_name='pdac_2025'
    )

    # Job info contains: job_ids, state_file
    # Use with qsp_simulator for monitoring
"""

import subprocess
import yaml
import pickle
import json
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Union
from dataclasses import dataclass, asdict
import numpy as np


@dataclass
class JobInfo:
    """Information about submitted HPC jobs."""
    job_ids: List[str]
    state_file: str
    n_jobs: int
    n_simulations: int
    project_name: str
    submission_time: str


@dataclass
class BatchConfig:
    """HPC batch configuration."""
    ssh_host: str
    ssh_user: str
    ssh_key: str = ''
    remote_project_path: str = ''
    partition: str = 'shared'
    time_limit: str = '20:00'
    memory_per_job: str = '2G'
    matlab_module: str = 'matlab/R2024a'
    jobs_per_chunk: int = 20


class HPCJobManager:
    """
    Manages HPC job submission and result collection for QSP simulations.

    This class provides a Python-based alternative to MATLAB's batch_execute.m,
    eliminating MATLAB startup overhead and enabling faster job submission.
    """

    def __init__(self, config: Union[Dict, BatchConfig, None] = None):
        """
        Initialize HPC job manager.

        Args:
            config: Batch configuration dict, BatchConfig object, or None to load from YAML
        """
        if config is None:
            config = self._load_config_from_yaml()
        elif isinstance(config, dict):
            config = BatchConfig(**config)

        self.config = config

        # Rsync exclusion patterns (from batch_execute.m)
        self.rsync_exclude_patterns = [
            '.git',
            '*.mat',
            '*.asv',
            '*.m~',
            '*.pdf',
            '*.xlsx',
            'venv/',
            'env/',
            '.venv/',
            'scratch/',
            'projects/*/batch_jobs/',
            'projects/*/cache/',
            '.DS_Store',
            '.vscode/',
            '.idea/',
            '*.swp',
            '*.swo',
            '__pycache__/',
            'node_modules/',
            'batch_credentials.yaml',
            'slurm_config.yaml'
        ]

    def _load_config_from_yaml(self) -> BatchConfig:
        """Load configuration from batch_credentials.yaml."""
        config_file = Path('batch_credentials.yaml')
        if not config_file.exists():
            raise FileNotFoundError(
                "batch_credentials.yaml not found. Required for HPC job submission."
            )

        with open(config_file, 'r') as f:
            yaml_config = yaml.safe_load(f)

        ssh = yaml_config.get('ssh', {})
        cluster = yaml_config.get('cluster', {})

        return BatchConfig(
            ssh_host=ssh.get('host', ''),
            ssh_user=ssh.get('user', ''),
            ssh_key=ssh.get('key', ''),
            remote_project_path=ssh.get('remote_project_path', ''),
            partition=cluster.get('partition', 'shared'),
            matlab_module=cluster.get('matlab_module', 'matlab/R2024a')
        )

    def validate_ssh_connection(self, timeout: int = 5) -> bool:
        """
        Quickly validate SSH connection to HPC cluster.

        Args:
            timeout: Connection timeout in seconds

        Returns:
            True if connection successful

        Raises:
            RuntimeError: If SSH connection fails
        """

        try:
            status, output = self._ssh_exec('echo "SSH_OK"', timeout=timeout)

            if status == 0 and 'SSH_OK' in output:
                return True
            else:
                raise RuntimeError(f"SSH connection failed: {output}")

        except subprocess.TimeoutExpired:
            raise RuntimeError(f"SSH connection timeout after {timeout}s")
        except Exception as e:
            raise RuntimeError(f"SSH connection error: {e}")

    def _ssh_exec(self, command: str, timeout: Optional[int] = 30) -> Tuple[int, str]:
        """
        Execute command on HPC cluster via SSH.

        Args:
            command: Shell command to execute
            timeout: Timeout in seconds

        Returns:
            Tuple of (return_code, output)
        """
        ssh_cmd = ['ssh']

        if self.config.ssh_key:
            ssh_cmd.extend(['-i', self.config.ssh_key])

        # Add connection options
        ssh_cmd.extend([
            '-o', 'ServerAliveInterval=30',
            '-o', 'ServerAliveCountMax=5',
            '-o', 'StrictHostKeyChecking=no',  # Trust host keys automatically
            '-o', 'BatchMode=yes'  # Prevent interactive prompts
        ])

        # Use SSH config alias if no user specified, otherwise use user@host
        if self.config.ssh_user:
            ssh_cmd.append(f"{self.config.ssh_user}@{self.config.ssh_host}")
        else:
            ssh_cmd.append(self.config.ssh_host)
        ssh_cmd.append(command)

        result = subprocess.run(
            ssh_cmd,
            capture_output=True,
            text=True,
            timeout=timeout
        )

        return result.returncode, result.stdout + result.stderr

    def _ssh_upload(self, local_path: str, remote_path: str) -> None:
        """Upload file to HPC cluster via SCP."""
        scp_cmd = ['scp']

        if self.config.ssh_key:
            scp_cmd.extend(['-i', self.config.ssh_key])

        # Use SSH config alias if no user specified, otherwise use user@host
        if self.config.ssh_user:
            remote_target = f"{self.config.ssh_user}@{self.config.ssh_host}:{remote_path}"
        else:
            remote_target = f"{self.config.ssh_host}:{remote_path}"

        scp_cmd.extend([
            '-o', 'StrictHostKeyChecking=no',
            '-o', 'BatchMode=yes',
            local_path,
            remote_target
        ])

        subprocess.run(scp_cmd, check=True, capture_output=True)

    def _ssh_download(self, remote_path: str, local_dir: str) -> None:
        """Download file from HPC cluster via SCP."""
        scp_cmd = ['scp']

        if self.config.ssh_key:
            scp_cmd.extend(['-i', self.config.ssh_key])

        # Use SSH config alias if no user specified, otherwise use user@host
        if self.config.ssh_user:
            remote_source = f"{self.config.ssh_user}@{self.config.ssh_host}:{remote_path}"
        else:
            remote_source = f"{self.config.ssh_host}:{remote_path}"

        scp_cmd.extend([
            '-o', 'StrictHostKeyChecking=no',
            remote_source,
            local_dir
        ])

        subprocess.run(scp_cmd, check=True, capture_output=True)

    def sync_codebase(self, skip_sync: bool = False) -> None:
        """
        Sync codebase to HPC using rsync.

        Args:
            skip_sync: If True, skip syncing (for testing)
        """
        if skip_sync:
            print("⚠️  Skipping codebase sync (skip_sync=True)")
            return

        print("📦 Syncing codebase to HPC...")

        local_root = Path.cwd()
        remote_path = self.config.remote_project_path

        # Ensure remote directory exists
        print("   Ensuring remote directory exists...")
        self._ssh_exec(f'mkdir -p {remote_path}')

        # Build rsync command
        rsync_cmd = [
            'rsync', '-avz', '--delete', '--progress',
            '-e'
        ]

        # SSH options
        ssh_opts = 'ssh -o ServerAliveInterval=30 -o ServerAliveCountMax=5'
        if self.config.ssh_key:
            ssh_opts = f'ssh -i {self.config.ssh_key} -o ServerAliveInterval=30 -o ServerAliveCountMax=5'

        rsync_cmd.append(ssh_opts)

        # Add exclusions
        for pattern in self.rsync_exclude_patterns:
            rsync_cmd.extend(['--exclude', pattern])

        # Use SSH config alias if no user specified, otherwise use user@host
        if self.config.ssh_user:
            remote_target = f'{self.config.ssh_user}@{self.config.ssh_host}:{remote_path}/'
            remote_display = f'{self.config.ssh_user}@{self.config.ssh_host}:{remote_path}'
        else:
            remote_target = f'{self.config.ssh_host}:{remote_path}/'
            remote_display = f'{self.config.ssh_host}:{remote_path}'

        # Add source and destination
        rsync_cmd.append(f'{local_root}/')
        rsync_cmd.append(remote_target)

        print(f"   Source: {local_root}")
        print(f"   Destination: {remote_display}")

        # Execute rsync
        result = subprocess.run(rsync_cmd, capture_output=True, text=True)

        if result.returncode == 0:
            print("✅ Codebase synced successfully")
        else:
            print(f"⚠️  Rsync encountered issues:\n{result.stderr}")

    def submit_jobs(
        self,
        samples_csv: str,
        test_stats_csv: str,
        model_script: str,
        num_simulations: int,
        project_name: str,
        seed: int = 2025,
        jobs_per_chunk: Optional[int] = None,
        skip_sync: bool = False
    ) -> JobInfo:
        """
        Submit batch jobs to HPC cluster.

        Args:
            samples_csv: Path to CSV file with parameter samples
            test_stats_csv: Path to test statistics CSV (defines scenario/observables)
            model_script: MATLAB model script name (e.g., 'immune_oncology_model_PDAC')
            num_simulations: Number of simulations
            project_name: Project name (e.g., 'pdac_2025')
            seed: Random seed
            jobs_per_chunk: Simulations per job (default from config)
            skip_sync: Skip codebase sync (for testing)

        Returns:
            JobInfo object with job IDs and state file
        """
        if jobs_per_chunk is None:
            jobs_per_chunk = self.config.jobs_per_chunk

        n_jobs = (num_simulations + jobs_per_chunk - 1) // jobs_per_chunk

        print(f"🚀 Submitting {num_simulations} simulations in {n_jobs} jobs...")
        print(f"   Jobs per chunk: {jobs_per_chunk}")

        # Sync codebase
        self.sync_codebase(skip_sync=skip_sync)

        # Setup remote directories
        self._setup_remote_directories(project_name)

        # Create and upload job config (JSON)
        self._upload_job_config(
            test_stats_csv=test_stats_csv,
            model_script=model_script,
            num_simulations=num_simulations,
            seed=seed,
            jobs_per_chunk=jobs_per_chunk,
            project_name=project_name
        )

        # Upload parameter CSV
        self._upload_parameter_csv(samples_csv, project_name)

        # Upload test statistics CSV and functions
        self._upload_test_statistics(test_stats_csv, project_name)

        # Submit SLURM job
        job_id = self._submit_slurm_job(n_jobs, project_name)

        # Save job state
        job_info = JobInfo(
            job_ids=[job_id],
            state_file='',  # Will be set below
            n_jobs=n_jobs,
            n_simulations=num_simulations,
            project_name=project_name,
            submission_time=time.strftime('%Y-%m-%d %H:%M:%S')
        )

        state_file = self._save_job_state(job_info, project_name)
        job_info.state_file = state_file

        print(f"   Job IDs: {', '.join(job_info.job_ids)}")
        print(f"   State file: {state_file}")

        return job_info

    def _setup_remote_directories(self, project_name: str) -> None:
        """Create necessary directories on remote cluster and clean old files."""
        remote_base = f"{self.config.remote_project_path}/projects/{project_name}/batch_jobs"
        dirs = ['input', 'output', 'scripts', 'logs']

        print(f"   Cleaning up old batch_jobs files...")

        for d in dirs:
            remote_dir = f"{remote_base}/{d}"
            # Remove all files in directory, then recreate it
            self._ssh_exec(f'rm -rf "{remote_dir}" && mkdir -p "{remote_dir}"')

    def _upload_job_config(
        self,
        test_stats_csv: str,
        model_script: str,
        num_simulations: int,
        seed: int,
        jobs_per_chunk: int,
        project_name: str
    ) -> None:
        """Create and upload job configuration as JSON."""
        # Create job config dictionary
        job_config = {
            'project_name': project_name,
            'n_simulations': num_simulations,
            'seed': seed,
            'jobs_per_chunk': jobs_per_chunk,
            'model_script': model_script,
            'test_stats_csv': f'projects/{project_name}/batch_jobs/input/test_stats.csv',  # Remote path
            'param_csv': f'projects/{project_name}/batch_jobs/input/params.csv'  # Remote path
        }

        # Write to temp file
        with tempfile.NamedTemporaryFile(mode='w', suffix='.json', delete=False) as f:
            json.dump(job_config, f, indent=2)
            temp_file = f.name

        try:
            remote_input_dir = f"{self.config.remote_project_path}/projects/{project_name}/batch_jobs/input"
            remote_file = f"{remote_input_dir}/job_config.json"

            print(f"📤 Uploading job config (JSON)...")
            self._ssh_upload(temp_file, remote_file)
            print(f"   ✓ Job config uploaded")
        finally:
            Path(temp_file).unlink()

    def _upload_parameter_csv(self, csv_path: str, project_name: str) -> None:
        """Upload parameter samples CSV."""
        remote_input_dir = f"{self.config.remote_project_path}/projects/{project_name}/batch_jobs/input"
        remote_file = f"{remote_input_dir}/params.csv"

        print(f"📤 Uploading parameter CSV...")
        self._ssh_upload(csv_path, remote_file)
        print(f"   ✓ Parameter CSV uploaded")

    def _upload_test_statistics(self, test_stats_csv: str, project_name: str) -> None:
        """Upload test statistics CSV and extract embedded functions."""
        remote_input_dir = f"{self.config.remote_project_path}/projects/{project_name}/batch_jobs/input"

        print(f"📤 Uploading test statistics...")

        # Upload CSV file
        remote_csv = f"{remote_input_dir}/test_stats.csv"
        self._ssh_upload(test_stats_csv, remote_csv)

        # Load CSV to extract embedded functions
        try:
            import pandas as pd
            test_stats_df = pd.read_csv(test_stats_csv)

            if 'model_output_code' in test_stats_df.columns:
                # Extract and upload each function
                n_functions = 0
                for idx, row in test_stats_df.iterrows():
                    test_stat_id = row['test_statistic_id']
                    func_code = row['model_output_code']

                    # Write function to temp file
                    with tempfile.NamedTemporaryFile(mode='w', suffix='.m', delete=False) as f:
                        f.write(func_code)
                        temp_func = f.name

                    try:
                        remote_func = f"{remote_input_dir}/test_stat_{test_stat_id}.m"
                        self._ssh_upload(temp_func, remote_func)
                        n_functions += 1
                    finally:
                        Path(temp_func).unlink()

                print(f"   ✓ Test statistics uploaded (CSV + {n_functions} functions)")
            else:
                print(f"   ✓ Test statistics CSV uploaded (no embedded functions)")

        except Exception as e:
            print(f"   ⚠️  Warning: Could not extract functions from test stats CSV: {e}")
            print(f"   ✓ Test statistics CSV uploaded")

    def _submit_slurm_job(self, n_jobs: int, project_name: str) -> str:
        """Generate and submit SLURM array job."""
        print(f"📤 Submitting SLURM array job with {n_jobs} tasks...")

        # Generate SLURM script
        script_content = self._generate_slurm_script(n_jobs, project_name)

        # Write to temp file
        with tempfile.NamedTemporaryFile(mode='w', suffix='.sh', delete=False) as f:
            f.write(script_content)
            temp_script = f.name

        try:
            # Upload script
            remote_script_dir = f"{self.config.remote_project_path}/projects/{project_name}/batch_jobs/scripts"
            remote_script = f"{remote_script_dir}/psa_array_job.sh"

            self._ssh_upload(temp_script, remote_script)

            # Submit job
            status, output = self._ssh_exec(f'sbatch "{remote_script}"')

            if status != 0:
                raise RuntimeError(f"SLURM submission failed: {output}")

            # Extract job ID
            import re
            match = re.search(r'Submitted batch job (\d+)', output)
            if not match:
                raise RuntimeError(f"Could not parse job ID from: {output}")

            job_id = match.group(1)
            print(f"   ✓ Array job submitted (ID: {job_id}, {n_jobs} tasks)")

            return job_id

        finally:
            Path(temp_script).unlink()

    def _generate_slurm_script(self, n_jobs: int, project_name: str) -> str:
        """Generate SLURM batch script."""
        project_path = self.config.remote_project_path
        log_dir = f"{project_path}/projects/{project_name}/batch_jobs/logs"

        script = f"""#!/bin/bash
#SBATCH --job-name=psa_array
#SBATCH --partition={self.config.partition}
#SBATCH --time={self.config.time_limit}
#SBATCH --mem={self.config.memory_per_job}
#SBATCH --array=0-{n_jobs-1}
#SBATCH --output={log_dir}/psa_array_%A_%a.out
#SBATCH --error={log_dir}/psa_array_%A_%a.err

echo "Starting PSA array job at $(date)"
echo "Array task ID: $SLURM_ARRAY_TASK_ID"
echo "Job ID: $SLURM_JOB_ID"
module load {self.config.matlab_module}
cd "{project_path}"
matlab -nodisplay -nodesktop -nosplash -r "batch_worker('{project_name}'); exit"
echo "Job completed at $(date)"
"""
        return script

    def _save_job_state(self, job_info: JobInfo, project_name: str) -> str:
        """Save job state to file."""
        state_dir = Path(f"projects/{project_name}/batch_jobs")
        state_dir.mkdir(parents=True, exist_ok=True)

        timestamp = time.strftime('%Y%m%d_%H%M%S')
        state_file = state_dir / f"job_state_{timestamp}.pkl"

        with open(state_file, 'wb') as f:
            pickle.dump(asdict(job_info), f)

        return str(state_file)

    def collect_results(
        self,
        state_file: str,
        save_local: bool = True,
        local_output_dir: Optional[str] = None
    ) -> np.ndarray:
        """
        Collect results from completed HPC jobs.

        Args:
            state_file: Path to job state file
            save_local: If True, save downloaded results to local directory (default: True)
            local_output_dir: Local directory to save results (default: projects/{project}/batch_jobs/local_results)

        Returns:
            Numpy array of observables (test statistics)
        """
        print(f"📥 Collecting results from HPC...")
        print(f"   State file: {state_file}")

        # Load job state
        with open(state_file, 'rb') as f:
            job_state = pickle.load(f)

        project_name = job_state['project_name']
        submission_time = job_state.get('submission_time', 'unknown')

        # Combine chunks on HPC
        print(f"   Combining CSV chunks on HPC...")
        self._combine_chunks_remotely(project_name)

        # Download combined results
        print(f"   Downloading combined results...")
        observables = self._download_combined_results(
            project_name,
            save_local=save_local,
            local_output_dir=local_output_dir,
            submission_time=submission_time
        )

        print(f"   ✅ Collected {observables.shape[0]} simulations")

        # Clean up state file
        Path(state_file).unlink(missing_ok=True)

        return observables

    def _combine_chunks_remotely(self, project_name: str) -> None:
        """Combine chunk CSV files on HPC."""
        remote_output = f"{self.config.remote_project_path}/projects/{project_name}/batch_jobs/output"

        # Check that chunk files exist
        check_cmd = f'cd "{remote_output}" && ls chunk_*_test_stats.csv 2>/dev/null | wc -l'
        status, output = self._ssh_exec(check_cmd)
        num_chunks = int(output.strip()) if output.strip().isdigit() else 0

        if num_chunks == 0:
            raise RuntimeError(
                f"No chunk output files found in {remote_output}. "
                "Jobs may have failed or not produced output files."
            )

        print(f"   Found {num_chunks} chunk file(s) to combine")

        # Combine test stats
        combine_cmd = f'cd "{remote_output}" && cat chunk_*_test_stats.csv > combined_test_stats.csv'
        status, output = self._ssh_exec(combine_cmd)

        if status != 0:
            raise RuntimeError(f"Failed to combine test stats: {output}")

        # Verify combined file was created and has content
        # Suppress stderr to avoid pollution from cluster scripts
        verify_cmd = f'cd "{remote_output}" && wc -l < combined_test_stats.csv 2>/dev/null'
        status, output = self._ssh_exec(verify_cmd)

        if status == 0 and output.strip():
            # Take only the first line and first number (in case of extra output)
            first_line = output.strip().split('\n')[0].strip()
            try:
                num_lines = int(first_line.split()[0])
                print(f"   ✓ CSV chunks combined ({num_lines} rows)")
            except (ValueError, IndexError):
                print(f"   ⚠️  Warning: Could not parse line count, but file exists")
        else:
            raise RuntimeError("Combined file verification failed")

    def _download_combined_results(
        self,
        project_name: str,
        save_local: bool = True,
        local_output_dir: Optional[str] = None,
        submission_time: str = 'unknown'
    ) -> np.ndarray:
        """Download and load combined results."""
        remote_output = f"{self.config.remote_project_path}/projects/{project_name}/batch_jobs/output"

        # Create temp directory
        temp_dir = Path(tempfile.mkdtemp())

        try:
            # Download combined CSV
            remote_file = f"{remote_output}/combined_test_stats.csv"
            self._ssh_download(remote_file, str(temp_dir))

            # Load CSV
            local_file = temp_dir / "combined_test_stats.csv"
            observables = np.loadtxt(local_file, delimiter=',', ndmin=2)
            # Ensure 2D shape (num_simulations, num_observables)
            if observables.ndim == 1:
                observables = observables.reshape(1, -1)

            # Save to local persistent directory if requested
            if save_local:
                if local_output_dir is None:
                    local_output_dir = f"projects/{project_name}/batch_jobs/local_results"

                output_path = Path(local_output_dir)
                output_path.mkdir(parents=True, exist_ok=True)

                # Create timestamped filename
                timestamp = submission_time.replace(' ', '_').replace(':', '-')
                saved_file = output_path / f"test_stats_{timestamp}.csv"

                # Get test statistic names from the original test_stats.csv
                # This ensures column headers match the test statistic order
                test_stat_names = self._get_test_statistic_names(project_name)

                # Save with headers
                self._save_with_headers(observables, saved_file, test_stat_names)
                print(f"   💾 Results saved to: {saved_file}")

            return observables

        finally:
            # Clean up temp directory
            import shutil
            shutil.rmtree(temp_dir)

    def _get_test_statistic_names(self, project_name: str) -> list:
        """Get test statistic names from the uploaded test_stats.csv on HPC."""
        remote_input = f"{self.config.remote_project_path}/projects/{project_name}/batch_jobs/input"
        remote_file = f"{remote_input}/test_stats.csv"

        # Download test_stats.csv to get column names
        temp_dir = Path(tempfile.mkdtemp())
        try:
            self._ssh_download(remote_file, str(temp_dir))
            test_stats_file = temp_dir / "test_stats.csv"

            # Read test statistic IDs (first column)
            import pandas as pd
            df = pd.read_csv(test_stats_file)
            test_stat_names = df['test_statistic_id'].tolist()

            return test_stat_names
        finally:
            import shutil
            shutil.rmtree(temp_dir)

    def _save_with_headers(self, data: np.ndarray, filepath: Path, column_names: list) -> None:
        """Save numpy array to CSV with column headers."""
        import pandas as pd

        # Create DataFrame with column names
        if data.ndim == 1:
            # Single simulation
            df = pd.DataFrame([data], columns=column_names)
        else:
            # Multiple simulations
            df = pd.DataFrame(data, columns=column_names)

        # Save to CSV
        df.to_csv(filepath, index=False)


# Convenience function
def create_hpc_manager(config_file: str = 'batch_credentials.yaml') -> HPCJobManager:
    """
    Create HPC job manager from config file.

    Args:
        config_file: Path to batch credentials YAML

    Returns:
        HPCJobManager instance
    """
    return HPCJobManager()
