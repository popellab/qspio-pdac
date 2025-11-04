#!/usr/bin/env python3
"""
SBI Diagnostic Plots

Diagnostic functions for evaluating simulation-based inference (SBI) results.
Adapted from BayesFlow diagnostics for use with SBI/sbi package.
"""

import numpy as np
import torch
import matplotlib.pyplot as plt


def sbi_recovery(samples, theta_test, param_names, figsize=(16, 12), max_cols=4, param_indices=None):
    """
    Recovery plot: median of posterior samples vs true parameters.

    Args:
        samples: Posterior samples, shape (n_samples, n_test, n_params)
        theta_test: True test parameters, shape (n_test, n_params)
        param_names: List of parameter names (full list or subset)
        figsize: Figure size
        max_cols: Maximum columns in subplot grid
        param_indices: Optional list/array of parameter indices to plot (subset)

    Returns:
        fig, axes
    """
    # Convert to numpy if needed
    if torch.is_tensor(samples):
        samples = samples.detach().cpu().numpy()
    if torch.is_tensor(theta_test):
        theta_test = theta_test.detach().cpu().numpy()

    # Apply parameter subsetting if specified
    if param_indices is not None:
        param_indices = list(param_indices)
        samples = samples[:, :, param_indices]
        theta_test = theta_test[:, param_indices]
        if len(param_names) != len(param_indices):
            # Assume param_names is full list, subset it
            param_names = [param_names[i] for i in param_indices]

    n_params = theta_test.shape[1]

    # Compute median across posterior samples (axis 0)
    median_posterior = np.median(samples, axis=0)  # Shape: (n_test, n_params)

    # Create subplots
    n_cols = min(max_cols, n_params)
    n_rows = int(np.ceil(n_params / n_cols))

    fig, axes = plt.subplots(n_rows, n_cols, figsize=figsize)
    axes = np.atleast_1d(axes).flatten()

    for i in range(n_params):
        ax = axes[i]

        # Scatter plot: true vs predicted
        ax.scatter(theta_test[:, i], median_posterior[:, i], alpha=0.5, s=20)

        # Diagonal line (perfect recovery)
        min_val = min(theta_test[:, i].min(), median_posterior[:, i].min())
        max_val = max(theta_test[:, i].max(), median_posterior[:, i].max())
        ax.plot([min_val, max_val], [min_val, max_val], 'r--', lw=2)

        # Compute R^2
        from sklearn.metrics import r2_score
        r2 = r2_score(theta_test[:, i], median_posterior[:, i])

        # Break long parameter names for readability
        title = f'{param_names[i]} (R² = {r2:.3f})'
        if len(param_names[i]) > 20:
            # Break at underscore for long names
            if '_' in param_names[i][10:]:
                break_idx = param_names[i].index('_', 10)
                title = f'{param_names[i][:break_idx+1]}\n{param_names[i][break_idx+1:]} (R² = {r2:.3f})'
        ax.set_title(title, fontsize=18, fontweight='bold')
        ax.grid(alpha=0.3)

    # Hide unused subplots
    for i in range(n_params, len(axes)):
        axes[i].axis('off')

    plt.tight_layout()
    return fig, axes


def sbi_z_score_contraction(samples, theta_test, prior, param_names, figsize=(16, 12), max_cols=4, param_indices=None):
    """
    Z-score vs contraction plot: checks global model sensitivity.

    Posterior z-score: (posterior_mean - true_parameters) / posterior_std
    - Should center around 0 and spread roughly in [-3, 3]

    Posterior contraction: 1 - (posterior_variance / prior_variance)
    - Measures reduction in uncertainty from prior to posterior
    - Should tend toward 1 (high contraction = good learning)
    - Near 0 indicates posterior variance ≈ prior variance (weak learning)

    Args:
        samples: Posterior samples, shape (n_samples, n_test, n_params)
        theta_test: True test parameters, shape (n_test, n_params)
        prior: Prior distribution (to compute prior variance)
        param_names: List of parameter names (full list or subset)
        figsize: Figure size
        max_cols: Maximum columns in subplot grid
        param_indices: Optional list/array of parameter indices to plot (subset)

    Returns:
        fig, axes, z_scores, contractions
    """
    # Convert to numpy if needed
    if torch.is_tensor(samples):
        samples = samples.detach().cpu().numpy()
    if torch.is_tensor(theta_test):
        theta_test = theta_test.detach().cpu().numpy()

    # Compute prior variance for ALL parameters first (before subsetting)
    prior_samples = prior.sample((10000,))  # Large sample for stable variance estimate
    if torch.is_tensor(prior_samples):
        prior_samples = prior_samples.detach().cpu().numpy()
    prior_var = np.var(prior_samples, axis=0)  # Shape: (n_params,)

    # Apply parameter subsetting if specified
    if param_indices is not None:
        param_indices = list(param_indices)
        samples = samples[:, :, param_indices]
        theta_test = theta_test[:, param_indices]
        prior_var = prior_var[param_indices]
        if len(param_names) != len(param_indices):
            # Assume param_names is full list, subset it
            param_names = [param_names[i] for i in param_indices]

    n_samples, n_test, n_params = samples.shape

    # Compute posterior mean and variance across samples (axis 0)
    mean_posterior = np.mean(samples, axis=0)  # Shape: (n_test, n_params)
    var_posterior = np.var(samples, axis=0)    # Shape: (n_test, n_params)

    # Compute z-scores: (posterior_mean - true_parameters) / posterior_std
    z_scores = (mean_posterior - theta_test) / (np.sqrt(var_posterior) + 1e-10)  # Shape: (n_test, n_params)

    # Compute posterior contraction: 1 - (posterior_var / prior_var)
    # Shape: (n_test, n_params) - contraction for each test observation and parameter
    contractions = 1 - (var_posterior / prior_var[np.newaxis, :])

    # Create subplots
    n_cols = min(max_cols, n_params)
    n_rows = int(np.ceil(n_params / n_cols))

    fig, axes = plt.subplots(n_rows, n_cols, figsize=figsize)
    axes = np.atleast_1d(axes).flatten()

    for i in range(n_params):
        ax = axes[i]

        # Scatter plot: z-score vs contraction for this parameter
        ax.scatter(contractions[:, i], z_scores[:, i], alpha=0.5, s=20)

        # Reference lines
        ax.axhline(0, color='r', linestyle='-', lw=1.5, alpha=0.8)
        ax.axhline(-3, color='gray', linestyle='--', lw=0.8, alpha=0.5)
        ax.axhline(3, color='gray', linestyle='--', lw=0.8, alpha=0.5)

        # Shaded region for acceptable z-scores
        ax.axhspan(-3, 3, alpha=0.1, color='green')

        # Break long parameter names for readability
        title = param_names[i]
        if len(title) > 20 and '_' in title[10:]:
            break_idx = title.index('_', 10)
            title = f'{title[:break_idx+1]}\n{title[break_idx+1:]}'
        ax.set_title(title, fontsize=18, fontweight='bold')
        ax.grid(alpha=0.3)
        ax.set_ylim(-5, 5)
        ax.set_xlim(-0.1, 1.1)

    # Hide unused subplots
    for i in range(n_params, len(axes)):
        axes[i].axis('off')

    plt.tight_layout()
    return fig, axes, z_scores, contractions


def sbi_calibration_ecdf(samples, theta_test, param_names, figsize=(16, 12), max_cols=4, difference=True, param_indices=None):
    """
    Calibration check using empirical CDF (rank statistics).

    For each test observation, computes the percentile of the true value
    in the posterior samples. If well-calibrated, these percentiles should
    be uniformly distributed.

    Args:
        samples: Posterior samples, shape (n_samples, n_test, n_params)
        theta_test: True test parameters, shape (n_test, n_params)
        param_names: List of parameter names (full list or subset)
        figsize: Figure size
        max_cols: Maximum columns in subplot grid
        difference: If True, plot difference from uniform CDF
        param_indices: Optional list/array of parameter indices to plot (subset)

    Returns:
        fig, axes, ranks
    """
    # Convert to numpy if needed
    if torch.is_tensor(samples):
        samples = samples.detach().cpu().numpy()
    if torch.is_tensor(theta_test):
        theta_test = theta_test.detach().cpu().numpy()

    # Apply parameter subsetting if specified
    if param_indices is not None:
        param_indices = list(param_indices)
        samples = samples[:, :, param_indices]
        theta_test = theta_test[:, param_indices]
        if len(param_names) != len(param_indices):
            # Assume param_names is full list, subset it
            param_names = [param_names[i] for i in param_indices]

    n_samples, n_test, n_params = samples.shape

    # Compute rank statistics (percentile of true value in posterior)
    ranks = np.zeros((n_test, n_params))

    for i in range(n_test):
        for j in range(n_params):
            # Count how many samples are <= true value
            rank = (samples[:, i, j] <= theta_test[i, j]).sum() / n_samples
            ranks[i, j] = rank

    # Create subplots
    n_cols = min(max_cols, n_params)
    n_rows = int(np.ceil(n_params / n_cols))

    fig, axes = plt.subplots(n_rows, n_cols, figsize=figsize)
    axes = np.atleast_1d(axes).flatten()

    for j in range(n_params):
        ax = axes[j]

        # Get ranks for this parameter
        ranks_param = ranks[:, j]
        sorted_ranks = np.sort(ranks_param)
        ecdf = np.arange(1, len(sorted_ranks) + 1) / len(sorted_ranks)

        if difference:
            # Plot empirical CDF - uniform CDF
            diff = ecdf - sorted_ranks

            ax.plot(sorted_ranks, diff, 'b-', lw=2)
            ax.axhline(0, color='r', linestyle='--', lw=1.5)
            ax.fill_between([0, 1], -1.36/np.sqrt(len(ranks_param)), 1.36/np.sqrt(len(ranks_param)),
                            color='gray', alpha=0.3)
        else:
            # Plot empirical CDF vs uniform
            ax.plot(sorted_ranks, ecdf, 'b-', lw=2)
            ax.plot([0, 1], [0, 1], 'r--', lw=1.5)

        # Break long parameter names for readability
        title = param_names[j]
        if len(title) > 20 and '_' in title[10:]:
            break_idx = title.index('_', 10)
            title = f'{title[:break_idx+1]}\n{title[break_idx+1:]}'
        ax.set_title(title, fontsize=18, fontweight='bold')
        ax.grid(alpha=0.3)
        ax.set_xlim(0, 1)

    # Hide unused subplots
    for i in range(n_params, len(axes)):
        axes[i].axis('off')

    plt.tight_layout()
    return fig, axes, ranks
