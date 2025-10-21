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


def _filter_nans(theta, x, verbose=False):
    """Filter out rows with NaNs in either theta or x."""
    has_nan = np.isnan(theta).any(axis=1) | np.isnan(x).any(axis=1)
    n_nans = has_nan.sum()

    if n_nans > 0:
        if verbose:
            print(f"  Filtering {n_nans} rows with NaNs ({100*n_nans/len(theta):.1f}%)")
        theta = theta[~has_nan]
        x = x[~has_nan]

    return theta, x


def _split_data(theta, x, test_fraction, seed):
    """Split data into train/test sets."""
    np.random.seed(seed)
    n_samples = theta.shape[0]
    indices = np.random.permutation(n_samples)

    n_test = int(n_samples * test_fraction)
    n_train = n_samples - n_test

    train_idx = indices[:n_train]
    test_idx = indices[n_train:]

    return theta[train_idx], theta[test_idx], x[train_idx], x[test_idx]


def _transform_data(theta_train, x_train, theta_test, x_test):
    """Apply Gaussian copula and log transformations, convert to tensors."""
    # Compute quantiles from training data only (prevent leakage)
    obs_quantiles = compute_quantiles_from_array(x_train, n_quantiles=1000)

    # Transform observables to standard normal
    x_train = transform_to_normal_from_array(x_train, obs_quantiles)
    x_test = transform_to_normal_from_array(x_test, obs_quantiles)

    # Log-transform parameters
    theta_train = np.log(theta_train)
    theta_test = np.log(theta_test)

    # Convert to float32 torch tensors
    theta_train = torch.tensor(theta_train, dtype=torch.float32)
    x_train = torch.tensor(x_train, dtype=torch.float32)
    theta_test = torch.tensor(theta_test, dtype=torch.float32)
    x_test = torch.tensor(x_test, dtype=torch.float32)

    return theta_train, x_train, theta_test, x_test, obs_quantiles


def processed_simulator(qsp_simulator, num_simulations, test_fraction=0.1, split_seed=2027, verbose=False):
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
        verbose: If True, print detailed progress information (default: False)

    Returns:
        tuple: (theta_train, x_train, theta_test, x_test, obs_quantiles)
            - theta_train: Training parameters (log-transformed, torch.Tensor float32)
            - x_train: Training observables (Gaussian copula transformed, torch.Tensor float32)
            - theta_test: Test parameters (log-transformed, torch.Tensor float32)
            - x_test: Test observables (Gaussian copula transformed, torch.Tensor float32)
            - obs_quantiles: Quantiles computed from training data (numpy array, for transforming new observations)
    """
    # Generate simulations
    print(f"Processing {num_simulations} simulations...")
    theta, x = qsp_simulator(num_simulations)

    # Filter NaNs
    theta, x = _filter_nans(theta, x, verbose=verbose)

    # Split train/test
    theta_train, theta_test, x_train, x_test = _split_data(theta, x, test_fraction, split_seed)
    if verbose:
        print(f"  Train: {len(theta_train)} samples, Test: {len(theta_test)} samples")

    # Transform data (copula, log, tensors)
    theta_train, x_train, theta_test, x_test, obs_quantiles = _transform_data(
        theta_train, x_train, theta_test, x_test
    )

    print(f"  Processed: {theta_train.shape[0]} train, {theta_test.shape[0]} test samples")
    return theta_train, x_train, theta_test, x_test, obs_quantiles


def prepare_observed_data(test_stats_csv, observable_names, obs_quantiles):
    """
    Load observed data and transform for posterior sampling.

    Args:
        test_stats_csv: Path to test statistics CSV with observed data
        observable_names: List of observable names (in correct order)
        obs_quantiles: Precomputed quantiles from training data

    Returns:
        tuple: (obs_original, obs_transformed_tensor)
            - obs_original: Original observed data (dict format, for PPCs)
            - obs_transformed_tensor: Transformed data (torch tensor, for posterior sampling)
    """
    from metadata.simulation.qsp_simulator import get_observed_data

    # Get observed data in original space
    obs_original = get_observed_data(test_stats_csv=test_stats_csv)

    # Extract observable values as numpy array
    if isinstance(obs_original, dict):
        obs_values = np.array([np.squeeze(obs_original[name]) for name in observable_names])
    else:
        # Assume DataFrame or similar
        obs_values = obs_original[observable_names].values.flatten()

    # Transform to copula space for posterior sampling
    obs_transformed = transform_to_normal_from_array(obs_values[np.newaxis, :], obs_quantiles)[0]
    obs_transformed_tensor = torch.tensor(obs_transformed, dtype=torch.float32).unsqueeze(0)

    return obs_original, obs_transformed_tensor


def convert_posterior_samples_to_original_space(posterior_samples, param_names):
    """
    Convert posterior samples from log space to original parameter space.

    Args:
        posterior_samples: Posterior samples in log space (torch tensor)
        param_names: List of parameter names

    Returns:
        dict: Posterior samples in original space {param_name: samples_array}
    """
    # Exponentiate to get original space
    samples_exp = torch.exp(posterior_samples).detach().cpu().numpy()

    # Convert to dict format
    samples_dict = {param_names[i]: samples_exp[:, i] for i in range(len(param_names))}

    return samples_dict
