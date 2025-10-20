#!/usr/bin/env python3
"""
Correlation Matrix Plotting for SBI/BayesFlow

Visualizes correlations between parameters and observables to help understand
parameter-observable relationships and diagnose inference issues.

Usage:
    from metadata.data.plot_correlation_matrix import plot_correlation_matrix

    # After workflow.simulate()
    training_data, validation_data, test_data = split_simulations(...)
    plot_correlation_matrix(training_data, param_names, observable_names)
"""

import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from typing import Optional, List, Dict, Union, Tuple
from pathlib import Path


def plot_correlation_matrix(
    data: Dict[str, np.ndarray],
    param_names: Optional[List[str]] = None,
    observable_names: Optional[List[str]] = None,
    observable_key: str = 'sim_data',
    method: str = 'pearson',
    figsize: Tuple[int, int] = (14, 10),
    save_path: Optional[Union[str, Path]] = None,
    show: bool = True,
    annot: bool = False,
    cmap: str = 'RdBu_r',
    vmin: float = -1.0,
    vmax: float = 1.0
):
    """
    Plot correlation matrix between parameters and observables.

    Shows which parameters correlate with which observables, useful for:
    - Understanding parameter-observable relationships
    - Identifying uninformative parameters
    - Diagnosing inference issues
    - Understanding sensitivity patterns

    Args:
        data: Dictionary from BayesFlow workflow (e.g., training_data)
              Contains keys: param_0, param_1, ..., and sim_data/inference_conditions
        param_names: List of parameter names (if None, uses param_0, param_1, ...)
        observable_names: List of observable names (if None, uses obs_0, obs_1, ...)
        observable_key: Key for observables in data dict (default: 'sim_data')
        method: Correlation method ('pearson', 'spearman', 'kendall')
        figsize: Figure size in inches (width, height)
        save_path: Path to save figure (if None, doesn't save)
        show: If True, display the plot
        annot: If True, annotate cells with correlation values
        cmap: Colormap name (default: 'RdBu_r' for diverging red-white-blue)
        vmin: Minimum value for colormap (default: -1.0)
        vmax: Maximum value for colormap (default: 1.0)

    Returns:
        fig, ax: Matplotlib figure and axes objects
        corr_matrix: Correlation matrix as numpy array

    Example:
        from metadata.data.plot_correlation_matrix import plot_correlation_matrix

        # Plot after splitting data
        fig, ax, corr = plot_correlation_matrix(
            training_data,
            param_names=['k_growth', 'k_death', 'k_migration'],
            observable_names=['log_growth', 'auc_tumor', 'peak_tumor']
        )
    """
    # Extract observables (either from combined key or individual columns)
    if observable_key in data:
        # Old format: combined observables in single array
        observables = data[observable_key]
        n_sims, n_obs = observables.shape
        # Create observable names if not provided
        if observable_names is None:
            observable_names = [f'obs_{i}' for i in range(n_obs)]
    elif 'inference_conditions' in data:
        # Old format: combined observables with different key
        observables = data['inference_conditions']
        n_sims, n_obs = observables.shape
        if observable_names is None:
            observable_names = [f'obs_{i}' for i in range(n_obs)]
    elif observable_names is not None:
        # New format: individual observable columns
        obs_list = []
        valid_obs_names = []
        for obs_name in observable_names:
            if obs_name in data:
                obs_list.append(data[obs_name].flatten())
                valid_obs_names.append(obs_name)
            else:
                print(f"Warning: Observable '{obs_name}' not found in data, skipping")

        if not obs_list:
            raise ValueError(
                f"No observable arrays found in data. "
                f"Available keys: {list(data.keys())}"
            )

        observables = np.column_stack(obs_list)
        n_sims, n_obs = observables.shape
        observable_names = valid_obs_names
    else:
        raise KeyError(
            f"Observable key '{observable_key}' not found in data and no observable_names provided. "
            f"Available keys: {list(data.keys())}"
        )

    # Extract parameters (look for keys matching param_names or param_0, param_1, ...)
    if param_names is None:
        # Auto-detect parameter keys
        param_keys = [k for k in sorted(data.keys()) if k.startswith('param_') or k not in [observable_key]]
        # Filter to only numeric arrays of correct length
        param_keys = [k for k in param_keys if isinstance(data[k], np.ndarray) and len(data[k]) == n_sims]
        param_names = param_keys
    else:
        # Use provided param_names as keys
        param_keys = param_names

    # Extract parameter arrays
    params_list = []
    valid_param_names = []
    for key in param_keys:
        if key in data:
            params_list.append(data[key].flatten())
            valid_param_names.append(key)
        else:
            print(f"Warning: Parameter '{key}' not found in data, skipping")

    if not params_list:
        raise ValueError("No parameter arrays found in data")

    params = np.column_stack(params_list)
    n_params = params.shape[1]

    # Combine parameters and observables
    # Shape: (n_sims, n_params + n_obs)
    combined = np.column_stack([params, observables])

    # Remove rows with NaNs (pairwise deletion)
    mask = ~np.any(np.isnan(combined), axis=1)
    combined_clean = combined[mask]

    n_removed = n_sims - combined_clean.shape[0]
    if n_removed > 0:
        print(f"Removed {n_removed}/{n_sims} samples ({100*n_removed/n_sims:.1f}%) with NaNs")

    if combined_clean.shape[0] == 0:
        raise ValueError("No valid samples remaining after removing NaNs")

    # Compute correlation matrix
    if method == 'pearson':
        corr_matrix_full = np.corrcoef(combined_clean.T)
    elif method == 'spearman':
        from scipy.stats import spearmanr
        corr_matrix_full, _ = spearmanr(combined_clean, axis=0)
    elif method == 'kendall':
        from scipy.stats import kendalltau
        n_vars = combined_clean.shape[1]
        corr_matrix_full = np.zeros((n_vars, n_vars))
        for i in range(n_vars):
            for j in range(n_vars):
                if i == j:
                    corr_matrix_full[i, j] = 1.0
                elif i < j:
                    corr, _ = kendalltau(combined_clean[:, i], combined_clean[:, j])
                    corr_matrix_full[i, j] = corr
                    corr_matrix_full[j, i] = corr
    else:
        raise ValueError(f"Unknown correlation method: {method}")

    # Extract parameter-observable correlations
    # Rows: parameters, Columns: observables
    corr_matrix = corr_matrix_full[:n_params, n_params:]

    # Create plot
    fig, ax = plt.subplots(figsize=figsize)

    # Plot heatmap
    sns.heatmap(
        corr_matrix,
        xticklabels=observable_names,
        yticklabels=valid_param_names,
        annot=annot,
        fmt='.2f' if annot else '',
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
        center=0,
        square=False,
        linewidths=0.5,
        cbar_kws={'label': f'{method.capitalize()} Correlation'},
        ax=ax
    )

    ax.set_xlabel('Observables (Test Statistics)', fontsize=12, fontweight='bold')
    ax.set_ylabel('Parameters', fontsize=12, fontweight='bold')
    ax.set_title(
        f'Parameter-Observable Correlation Matrix\n'
        f'({combined_clean.shape[0]} samples, {method} correlation)',
        fontsize=14,
        fontweight='bold',
        pad=20
    )

    # Rotate labels for better readability
    plt.setp(ax.get_xticklabels(), rotation=45, ha='right', rotation_mode='anchor')
    plt.setp(ax.get_yticklabels(), rotation=0)

    plt.tight_layout()

    # Save if requested
    if save_path is not None:
        save_path = Path(save_path)
        save_path.parent.mkdir(parents=True, exist_ok=True)
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"Saved correlation matrix to: {save_path}")

    # Show if requested
    if show:
        plt.show()

    return fig, ax, corr_matrix


def analyze_correlations(
    corr_matrix: np.ndarray,
    param_names: List[str],
    observable_names: List[str],
    threshold: float = 0.3
):
    """
    Analyze correlation matrix and print summary statistics.

    Args:
        corr_matrix: Correlation matrix (n_params x n_obs)
        param_names: List of parameter names
        observable_names: List of observable names
        threshold: Correlation threshold for "strong" correlations (default: 0.3)
    """
    n_params, n_obs = corr_matrix.shape

    print("\n" + "="*80)
    print("🔍 CORRELATION ANALYSIS")
    print("="*80)

    # Overall statistics
    abs_corr = np.abs(corr_matrix)
    mean_abs_corr = np.mean(abs_corr)
    max_abs_corr = np.max(abs_corr)

    print(f"\n📊 Overall Statistics:")
    print(f"   Mean |correlation|: {mean_abs_corr:.3f}")
    print(f"   Max |correlation|: {max_abs_corr:.3f}")

    # Strongest correlations
    print(f"\n🔝 Strongest Correlations (top 10):")
    flat_idx = np.argsort(abs_corr.flatten())[::-1]
    for rank, idx in enumerate(flat_idx[:10], 1):
        param_idx = idx // n_obs
        obs_idx = idx % n_obs
        corr_val = corr_matrix[param_idx, obs_idx]
        print(f"   {rank}. {param_names[param_idx]} ↔ {observable_names[obs_idx]}: {corr_val:+.3f}")

    # Parameters by average correlation strength
    print(f"\n📈 Parameters by Average |Correlation| (most informative):")
    param_avg_corr = np.mean(abs_corr, axis=1)
    sorted_params = np.argsort(param_avg_corr)[::-1]
    for rank, param_idx in enumerate(sorted_params[:10], 1):
        print(f"   {rank}. {param_names[param_idx]}: {param_avg_corr[param_idx]:.3f}")

    # Weakly correlated parameters (might be uninformative)
    weak_params = sorted_params[-5:]
    if len(weak_params) > 0:
        print(f"\n⚠️  Weakly Correlated Parameters (may be uninformative):")
        for param_idx in weak_params:
            print(f"   {param_names[param_idx]}: {param_avg_corr[param_idx]:.3f}")

    # Observables by average correlation strength
    print(f"\n📊 Observables by Average |Correlation| (most sensitive):")
    obs_avg_corr = np.mean(abs_corr, axis=0)
    sorted_obs = np.argsort(obs_avg_corr)[::-1]
    for rank, obs_idx in enumerate(sorted_obs[:10], 1):
        print(f"   {rank}. {observable_names[obs_idx]}: {obs_avg_corr[obs_idx]:.3f}")

    # Count strong correlations per parameter
    print(f"\n💪 Strong Correlations per Parameter (|r| > {threshold}):")
    strong_per_param = np.sum(abs_corr > threshold, axis=1)
    for param_idx in np.argsort(strong_per_param)[::-1][:10]:
        print(f"   {param_names[param_idx]}: {strong_per_param[param_idx]}/{n_obs} observables")

    print("\n" + "="*80 + "\n")


def main():
    """Command-line interface for standalone testing."""
    print("This module is designed to be imported and used within workflows.")
    print("\nExample usage:")
    print("  from metadata.data.plot_correlation_matrix import plot_correlation_matrix")
    print("  plot_correlation_matrix(training_data, param_names, observable_names)")


if __name__ == '__main__':
    main()
