#!/usr/bin/env python3
"""
Data Utilities for SBI/BayesFlow Workflows

Provides utility functions for data preprocessing, splitting, and filtering.
"""

import numpy as np
from typing import Dict, Tuple, Optional, Any


def split_simulations(
    data: Dict[str, Any],
    val_fraction: float = 0.1,
    test_fraction: float = 0.1,
    seed: Optional[int] = None,
    filter_nans: bool = True
) -> Tuple[Dict[str, Any], Dict[str, Any], Dict[str, Any]]:
    """
    Split simulated data into training, validation, and test sets.

    This function handles:
    - Optional NaN filtering across all arrays
    - Stratified random splitting with reproducible seeds
    - Preservation of dictionary structure across splits
    - Graceful handling of non-array values

    Args:
        data: Dictionary from workflow.simulate() with arrays for each key
        val_fraction: Fraction of data to use for validation (default: 0.1)
        test_fraction: Fraction of data to use for testing (default: 0.1)
        seed: Random seed for reproducibility
        filter_nans: If True, remove samples with NaNs in sim_data (default: True)

    Returns:
        Tuple of (training_data, validation_data, test_data):
        - training_data: Dictionary with training samples
        - validation_data: Dictionary with validation samples
        - test_data: Dictionary with test samples

    Raises:
        ValueError: If not enough samples remain after split calculations

    Examples:
        >>> data = workflow.simulate(num_simulations=1000)
        >>> train, val, test = split_simulations(data, seed=42)
        >>> print(f"Train: {len(train['sim_data'])}, Val: {len(val['sim_data'])}")
        Train: 800, Val: 100

        >>> # Custom split ratios with NaN filtering
        >>> train, val, test = split_simulations(
        ...     data,
        ...     val_fraction=0.15,
        ...     test_fraction=0.15,
        ...     filter_nans=True,
        ...     seed=2025
        ... )
    """
    rng = np.random.default_rng(seed)

    # Filter out samples with NaNs in any observable or parameter
    if filter_nans:
        # Get first array to determine sample count
        first_key = list(data.keys())[0]
        n_samples = len(data[first_key])

        # Check for NaNs across all arrays
        has_nan = np.zeros(n_samples, dtype=bool)
        for key, value in data.items():
            if isinstance(value, np.ndarray) and len(value) == n_samples:
                # Check for NaN in this array
                if value.ndim == 2:
                    has_nan |= np.any(np.isnan(value), axis=1)
                else:
                    has_nan |= np.isnan(value)

        valid_indices = np.where(~has_nan)[0]
        n_filtered = np.sum(has_nan)

        if n_filtered > 0:
            print(f"\n  🔍 Filtering NaN samples:")
            print(f"    Removed {n_filtered}/{n_samples} samples ({100*n_filtered/n_samples:.1f}%) with NaNs")
            print(f"    Remaining: {len(valid_indices)} valid samples")

            # Filter all data arrays to keep only valid samples
            filtered_data = {}
            for key, value in data.items():
                if isinstance(value, np.ndarray) and len(value) == n_samples:
                    filtered_data[key] = value[valid_indices]
                else:
                    filtered_data[key] = value
            data = filtered_data

    # Get total number of samples from first key
    first_key = list(data.keys())[0]
    n_total = len(data[first_key])
    n_val = max(1, int(n_total * val_fraction))
    n_test = max(1, int(n_total * test_fraction))
    n_train = n_total - n_val - n_test

    if n_train <= 0:
        raise ValueError(
            f"Not enough samples for train/val/test split. "
            f"Total: {n_total}, Val: {n_val}, Test: {n_test}, Train: {n_train}"
        )

    # Random permutation for shuffling
    indices = rng.permutation(n_total)
    train_idx = indices[:n_train]
    val_idx = indices[n_train:n_train + n_val]
    test_idx = indices[n_train + n_val:]

    # Split each array in the dictionary
    training_data = {}
    validation_data = {}
    test_data = {}

    for key, value in data.items():
        if isinstance(value, np.ndarray):
            training_data[key] = value[train_idx]
            validation_data[key] = value[val_idx]
            test_data[key] = value[test_idx]
        else:
            # If not numpy array, try indexing anyway (works for lists, torch tensors, etc.)
            try:
                training_data[key] = value[train_idx]
                validation_data[key] = value[val_idx]
                test_data[key] = value[test_idx]
            except Exception:
                # If indexing fails, just copy the value to all splits
                training_data[key] = value
                validation_data[key] = value
                test_data[key] = value

    return training_data, validation_data, test_data
