#!/usr/bin/env python3
"""
Simulation Pool Manager for QSP-SBI Workflows

This module manages accumulation and reuse of QSP simulations across training runs.
Simulations are pooled by configuration (priors, observables, model version) rather than
by specific batch parameters (num_simulations, seed), enabling flexible reuse.

Architecture:
    cache/sbi_simulations/
    └── {model_version}_{config_hash[:8]}/
        ├── manifest.json          # Pool metadata + batch registry
        ├── batch_YYYYMMDD_HHMMSS_Nsims_seedN.mat
        └── ...

Key Features:
    - Content-based hashing: Pools are identified by priors, observables, and model version
    - Batch accumulation: Multiple simulation runs are accumulated into pools
    - Flexible reuse: Load arbitrary number of simulations from pool
    - Self-documenting: Manifest contains full configuration snapshot

Usage:
    pool = SimulationPoolManager(
        cache_dir='cache/sbi_simulations',
        model_version='baseline_gvax',
        model_description='PDAC baseline: 8 params, 12 obs',
        priors_csv='cache/priors.csv',
        test_stats_csv='cache/test_stats.csv',
        model_script='immune_oncology_model_PDAC'
    )

    # Check availability
    available = pool.get_available_simulations()

    # Load simulations
    params, obs = pool.load_simulations(n_requested=1000)

    # Add new batch
    pool.add_batch(new_params, new_obs, seed=42)
"""

import hashlib
import json
import numpy as np
from pathlib import Path
from datetime import datetime
from typing import Tuple, Optional, List, Dict, Union
from scipy.io import loadmat, savemat


class SimulationPoolManager:
    """
    Manages simulation pools for QSP-SBI workflows.

    Pools are identified by configuration hash (priors + observables + model version)
    rather than specific batch parameters, enabling accumulation and reuse across runs.

    Attributes:
        cache_dir: Base cache directory
        model_version: Descriptive version name (e.g., 'baseline_gvax')
        model_description: Brief description of model configuration
        priors_csv: Path to priors CSV file
        test_stats_csv: Path to test statistics CSV file
        model_script: MATLAB model script name
        config_hash: Hash of configuration (computed from file contents)
        pool_dir: Directory for this specific pool
        manifest_file: Path to manifest.json
    """

    def __init__(
        self,
        cache_dir: Union[str, Path],
        model_version: str,
        model_description: str,
        priors_csv: Union[str, Path],
        test_stats_csv: Union[str, Path],
        model_script: str
    ):
        """
        Initialize simulation pool manager.

        Args:
            cache_dir: Base cache directory for all simulation pools
            model_version: Descriptive version name (e.g., 'baseline_gvax')
            model_description: Brief description of model configuration
            priors_csv: Path to priors CSV file
            test_stats_csv: Path to test statistics CSV file
            model_script: MATLAB model script name
        """
        self.cache_dir = Path(cache_dir)
        self.model_version = model_version
        self.model_description = model_description
        self.priors_csv = Path(priors_csv)
        self.test_stats_csv = Path(test_stats_csv)
        self.model_script = model_script

        # Verify files exist
        if not self.priors_csv.exists():
            raise FileNotFoundError(f"Priors CSV not found: {self.priors_csv}")
        if not self.test_stats_csv.exists():
            raise FileNotFoundError(f"Test statistics CSV not found: {self.test_stats_csv}")

        # Compute configuration hash
        self.config_hash = self._compute_config_hash()

        # Pool directory: {model_version}_{config_hash[:8]}
        pool_name = f"{model_version}_{self.config_hash[:8]}"
        self.pool_dir = self.cache_dir / pool_name
        self.manifest_file = self.pool_dir / "manifest.json"

        # Ensure pool directory exists
        self.pool_dir.mkdir(parents=True, exist_ok=True)

        # Load or create manifest
        self._initialize_manifest()

    def _compute_config_hash(self) -> str:
        """
        Compute configuration hash from file contents and model version.

        Hash is based on:
        - Priors CSV content (parameter names, distributions, ranges)
        - Test statistics CSV content (observable definitions)
        - Model script name
        - Model version

        Returns:
            SHA256 hash (full 64-character hex string)
        """
        hasher = hashlib.sha256()

        # Hash priors CSV content
        priors_content = self.priors_csv.read_text()
        hasher.update(priors_content.encode('utf-8'))

        # Hash test statistics CSV content
        test_stats_content = self.test_stats_csv.read_text()
        hasher.update(test_stats_content.encode('utf-8'))

        # Hash model script name
        hasher.update(self.model_script.encode('utf-8'))

        # Hash model version
        hasher.update(self.model_version.encode('utf-8'))

        return hasher.hexdigest()

    def _initialize_manifest(self):
        """
        Load existing manifest or create new one if pool is empty.
        """
        if self.manifest_file.exists():
            # Load existing manifest
            with open(self.manifest_file, 'r') as f:
                self.manifest = json.load(f)
        else:
            # Create new manifest
            import pandas as pd

            # Load priors snapshot
            priors_df = pd.read_csv(self.priors_csv)
            priors_snapshot = {
                'n_params': len(priors_df),
                'param_names': priors_df['name'].tolist(),
                'distributions': priors_df['distribution'].tolist(),
                'dist_param1': priors_df['dist_param1'].tolist(),
                'dist_param2': priors_df['dist_param2'].tolist()
            }

            # Load test stats snapshot
            test_stats_df = pd.read_csv(self.test_stats_csv)

            # Try to find observable names from common column names
            observable_names = []
            if 'test_statistic_id' in test_stats_df.columns:
                observable_names = test_stats_df['test_statistic_id'].tolist()
            elif 'name' in test_stats_df.columns:
                observable_names = test_stats_df['name'].tolist()
            elif 'id' in test_stats_df.columns:
                observable_names = test_stats_df['id'].tolist()

            test_stats_snapshot = {
                'n_observables': len(test_stats_df),
                'observable_names': observable_names
            }

            # Create manifest structure
            now = datetime.utcnow().isoformat() + 'Z'
            self.manifest = {
                'config': {
                    'model_version': self.model_version,
                    'model_description': self.model_description,
                    'created': now,
                    'last_updated': now,
                    'model_script': self.model_script,
                    'priors_csv_path': str(self.priors_csv),
                    'test_stats_csv_path': str(self.test_stats_csv),
                    'priors_csv_hash': hashlib.sha256(self.priors_csv.read_bytes()).hexdigest(),
                    'test_stats_csv_hash': hashlib.sha256(self.test_stats_csv.read_bytes()).hexdigest(),
                    'config_hash': self.config_hash
                },
                'priors_snapshot': priors_snapshot,
                'test_stats_snapshot': test_stats_snapshot,
                'batches': [],
                'total_simulations': 0
            }

            # Save initial manifest
            self._save_manifest()

    def _save_manifest(self):
        """Save manifest to disk with atomic write."""
        # Write to temporary file first (atomic write)
        temp_file = self.manifest_file.with_suffix('.tmp')
        with open(temp_file, 'w') as f:
            json.dump(self.manifest, f, indent=2)

        # Atomic rename
        temp_file.replace(self.manifest_file)

    def get_available_simulations(self) -> int:
        """
        Get total number of simulations available in pool.

        Returns:
            Total number of simulations across all batches
        """
        return self.manifest['total_simulations']

    def load_simulations(
        self,
        n_requested: int,
        random_state: Optional[np.random.Generator] = None
    ) -> Tuple[np.ndarray, np.ndarray]:
        """
        Load simulations from pool by aggregating batches.

        If pool has more simulations than requested, randomly samples subset.
        If pool has fewer simulations than requested, returns all available.

        Args:
            n_requested: Number of simulations to load
            random_state: Random generator for sampling (default: creates new one)

        Returns:
            params_matrix: Parameter values (n_loaded, n_params)
            observables_matrix: Observable values (n_loaded, n_observables)
        """
        if random_state is None:
            random_state = np.random.default_rng()

        available = self.get_available_simulations()
        if available == 0:
            raise ValueError("Pool is empty, cannot load simulations")

        # Load all batches
        all_params = []
        all_observables = []

        for batch in self.manifest['batches']:
            batch_file = self.pool_dir / batch['file']
            if not batch_file.exists():
                print(f"  ⚠️  Warning: Batch file not found: {batch_file}")
                continue

            # Load batch data
            mat_data = loadmat(batch_file)
            params = mat_data['params_matrix']
            observables = mat_data['observables_matrix']

            # Ensure 2D shape
            if params.ndim == 1:
                params = params.reshape(1, -1)
            if observables.ndim == 1:
                observables = observables.reshape(1, -1)

            all_params.append(params)
            all_observables.append(observables)

        # Concatenate all batches
        params_all = np.vstack(all_params)
        observables_all = np.vstack(all_observables)

        n_loaded = params_all.shape[0]

        # Sample subset if we have more than requested
        if n_loaded > n_requested:
            indices = random_state.choice(n_loaded, size=n_requested, replace=False)
            params_all = params_all[indices]
            observables_all = observables_all[indices]
            n_loaded = n_requested

        return params_all, observables_all

    def add_batch(
        self,
        params_matrix: np.ndarray,
        observables_matrix: np.ndarray,
        seed: int
    ) -> str:
        """
        Add new batch of simulations to pool.

        Args:
            params_matrix: Parameter values (n_sims, n_params)
            observables_matrix: Observable values (n_sims, n_observables)
            seed: Random seed used for this batch

        Returns:
            batch_filename: Name of saved batch file
        """
        # Ensure 2D shape
        if params_matrix.ndim == 1:
            params_matrix = params_matrix.reshape(1, -1)
        if observables_matrix.ndim == 1:
            observables_matrix = observables_matrix.reshape(1, -1)

        n_sims = params_matrix.shape[0]

        # Generate batch filename with timestamp
        timestamp = datetime.now().strftime('%Y%m%d_%H%M%S')
        batch_filename = f"batch_{timestamp}_{n_sims}sims_seed{seed}.mat"
        batch_file = self.pool_dir / batch_filename

        # Save batch to .mat file
        savemat(batch_file, {
            'params_matrix': params_matrix,
            'observables_matrix': observables_matrix,
            'metadata': {
                'n_sims': n_sims,
                'seed': seed,
                'timestamp': timestamp
            }
        })

        # Compute checksums for verification
        params_sha256 = hashlib.sha256(params_matrix.tobytes()).hexdigest()
        obs_sha256 = hashlib.sha256(observables_matrix.tobytes()).hexdigest()

        # Update manifest
        batch_info = {
            'timestamp': datetime.utcnow().isoformat() + 'Z',
            'n_sims': int(n_sims),
            'seed': int(seed),
            'file': batch_filename,
            'params_sha256': params_sha256,
            'observables_sha256': obs_sha256
        }

        self.manifest['batches'].append(batch_info)
        self.manifest['total_simulations'] += n_sims
        self.manifest['config']['last_updated'] = datetime.utcnow().isoformat() + 'Z'

        # Save updated manifest
        self._save_manifest()

        return batch_filename

    def get_pool_info(self) -> Dict:
        """
        Get summary information about this pool.

        Returns:
            Dictionary with pool metadata
        """
        return {
            'pool_dir': str(self.pool_dir),
            'model_version': self.manifest['config']['model_version'],
            'model_description': self.manifest['config']['model_description'],
            'created': self.manifest['config']['created'],
            'last_updated': self.manifest['config']['last_updated'],
            'config_hash': self.manifest['config']['config_hash'],
            'n_params': self.manifest['priors_snapshot']['n_params'],
            'n_observables': self.manifest['test_stats_snapshot']['n_observables'],
            'total_simulations': self.manifest['total_simulations'],
            'n_batches': len(self.manifest['batches'])
        }

    @classmethod
    def list_pools(cls, cache_dir: Union[str, Path]) -> List[Dict]:
        """
        List all simulation pools in cache directory.

        Args:
            cache_dir: Base cache directory

        Returns:
            List of pool info dictionaries
        """
        cache_dir = Path(cache_dir)
        if not cache_dir.exists():
            return []

        pools = []
        for pool_dir in sorted(cache_dir.iterdir()):
            if not pool_dir.is_dir():
                continue

            manifest_file = pool_dir / 'manifest.json'
            if not manifest_file.exists():
                continue

            # Load manifest
            with open(manifest_file, 'r') as f:
                manifest = json.load(f)

            # Extract summary info
            pool_info = {
                'pool_dir': str(pool_dir),
                'pool_name': pool_dir.name,
                'model_version': manifest['config']['model_version'],
                'model_description': manifest['config']['model_description'],
                'created': manifest['config']['created'],
                'last_updated': manifest['config']['last_updated'],
                'config_hash': manifest['config']['config_hash'],
                'n_params': manifest['priors_snapshot']['n_params'],
                'n_observables': manifest['test_stats_snapshot']['n_observables'],
                'total_simulations': manifest['total_simulations'],
                'n_batches': len(manifest['batches'])
            }
            pools.append(pool_info)

        return pools
