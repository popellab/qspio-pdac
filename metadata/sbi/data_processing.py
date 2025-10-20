#!/usr/bin/env python3
"""
Data Processing Pipeline for SBI Workflows

Functions for processing simulation data for neural posterior estimation,
including data splitting, filtering, and transformations.

Usage:
    from metadata.sbi.data_processing import processed_simulator

    # Generate and process simulations
    theta_train, x_train, theta_test, x_test, obs_quantiles = processed_simulator(
        qsp_simulator=qsp_sim,
        num_simulations=5000,
        test_fraction=0.1,
        split_seed=2027
    )
"""

import numpy as np
import torch
from metadata.sbi.gaussian_copula_transform import (
    compute_quantiles_from_array,
    transform_to_normal_from_array
)


def processed_simulator(qsp_simulator, num_simulations, test_fraction=0.1, split_seed=2027):
    """
    Generate simulations, split data, and apply all transformations for SBI.

    This function:
    1. Generates parameters and runs QSP simulations (returns theta, x as 2D arrays)
    2. Filters out rows with NaNs
    3. Splits data into train/test sets
    4. Computes Gaussian copula quantiles from training observables only
    5. Transforms observables to standard normal (prevents data leakage)
    6. Log-transforms parameters
    7. Converts to float32 torch tensors

    Args:
        qsp_simulator: Callable QSP simulator function
        num_simulations: Total number of simulations to generate
        test_fraction: Fraction of data to use for testing (default: 0.1)
        split_seed: Random seed for reproducible splits (default: 2027)

    Returns:
        tuple: (theta_train, x_train, theta_test, x_test, obs_quantiles)
            - theta_train: Training parameters (log-transformed, torch.Tensor float32)
            - x_train: Training observables (Gaussian copula transformed, torch.Tensor float32)
            - theta_test: Test parameters (log-transformed, torch.Tensor float32)
            - x_test: Test observables (Gaussian copula transformed, torch.Tensor float32)
            - obs_quantiles: Quantiles computed from training data (numpy array, for transforming new observations)
    """
    print(f"\n{'='*80}")
    print(f"PROCESSED SIMULATOR: Generating {num_simulations} simulations")
    print(f"{'='*80}")

    # Step 1: Generate simulations
    print(f"\n  1️⃣ Generating simulations...")
    theta, x = qsp_simulator(num_simulations)
    print(f"     theta shape: {theta.shape}, x shape: {x.shape}")

    # Step 1b: Filter out NaNs
    print(f"\n  1️⃣b Filtering out NaNs...")
    # Find rows with NaNs in either theta or x
    theta_has_nan = np.isnan(theta).any(axis=1)
    x_has_nan = np.isnan(x).any(axis=1)
    has_nan = theta_has_nan | x_has_nan

    n_nans = has_nan.sum()
    if n_nans > 0:
        print(f"     ⚠️  Found {n_nans} rows with NaNs ({100*n_nans/len(theta):.1f}%)")
        print(f"        - NaNs in theta: {theta_has_nan.sum()}")
        print(f"        - NaNs in x: {x_has_nan.sum()}")

        # Keep only rows without NaNs
        valid_idx = ~has_nan
        theta = theta[valid_idx]
        x = x[valid_idx]

        print(f"     ✓ Filtered data shape: theta {theta.shape}, x {x.shape}")
    else:
        print(f"     ✓ No NaNs found")

    print(f"     x stats: min={x.min():.4f}, max={x.max():.4f}, mean={x.mean():.4f}")
    print(f"     theta stats: min={theta.min():.4f}, max={theta.max():.4f}, mean={theta.mean():.4f}")

    # Step 2: Split data BEFORE transformation (prevents data leakage)
    print(f"\n  2️⃣ Splitting data (seed={split_seed})...")
    np.random.seed(split_seed)
    n_samples = theta.shape[0]
    indices = np.random.permutation(n_samples)

    n_test = int(n_samples * test_fraction)
    n_train = n_samples - n_test

    train_idx = indices[:n_train]
    test_idx = indices[n_train:]

    theta_train, theta_test = theta[train_idx], theta[test_idx]
    x_train, x_test = x[train_idx], x[test_idx]

    print(f"     Training: {n_train} samples")
    print(f"     Test: {n_test} samples")

    # Step 3: Compute Gaussian copula quantiles from TRAINING observables only
    print(f"\n  3️⃣ Computing Gaussian copula quantiles from training observables...")
    print(f"     x_train before transform: min={x_train.min():.4f}, max={x_train.max():.4f}, mean={x_train.mean():.4f}")
    obs_quantiles = compute_quantiles_from_array(x_train, n_quantiles=1000)
    print(f"     Quantiles shape: {obs_quantiles.shape}")
    print(f"     Quantiles[0] (min): {obs_quantiles[0, :3]}")  # First 3 features
    print(f"     Quantiles[-1] (max): {obs_quantiles[-1, :3]}")  # First 3 features

    # Step 4: Transform observables to standard normal (Gaussian copula)
    print(f"\n  4️⃣ Transforming observables to standard normal (Gaussian copula)...")
    x_train = transform_to_normal_from_array(x_train, obs_quantiles, debug=True)
    x_test = transform_to_normal_from_array(x_test, obs_quantiles, debug=False)
    print(f"     ✓ Observables transformed to standard normal")
    print(f"     x_train after transform: min={x_train.min():.4f}, max={x_train.max():.4f}, mean={x_train.mean():.4f}")

    # Step 5: Log-transform parameters
    print(f"\n  5️⃣ Log-transforming parameters...")
    theta_train = np.log(theta_train)
    theta_test = np.log(theta_test)
    print(f"     ✓ Parameters log-transformed")

    # Step 6: Convert to float32 torch tensors
    print(f"\n  6️⃣ Converting to float32 torch tensors...")
    theta_train = torch.tensor(theta_train, dtype=torch.float32)
    x_train = torch.tensor(x_train, dtype=torch.float32)
    theta_test = torch.tensor(theta_test, dtype=torch.float32)
    x_test = torch.tensor(x_test, dtype=torch.float32)
    print(f"     ✓ Converted to float32 torch tensors")

    print(f"\n{'='*80}")
    print(f"PROCESSED SIMULATOR: Complete")
    print(f"{'='*80}\n")

    return theta_train, x_train, theta_test, x_test, obs_quantiles
