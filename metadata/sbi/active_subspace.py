#!/usr/bin/env python3
"""
Active Subspace Analysis for SBI

This module implements active subspace methods for identifying low-dimensional
structure in parameter-to-observable mappings. Active subspaces reveal which
parameter combinations (directions) most affect observables, enabling:

1. Dimensionality reduction for high-dimensional parameter spaces
2. Sensitivity analysis (which parameters matter most)
3. Prior diagnostics (check if model can reach observations)
4. Identifiability analysis (which parameter combinations are identifiable)

Active Subspace Method:
    For a scalar-valued function f(θ) (observable), the active subspace is found by:

    1. Compute sensitivity matrix: M = E[∇f(θ) ∇f(θ)ᵀ]
       - Approximate with Monte Carlo: M ≈ (1/N) Σᵢ ∇f(θᵢ) ∇f(θᵢ)ᵀ
       - Gradients approximated via finite differences or autodiff

    2. Eigendecomposition: M = QΛQ⁻¹
       - Eigenvectors (Q) are the active directions
       - Eigenvalues (Λ) indicate importance of each direction

    3. Active variables: u = Qᵀθ
       - Large eigenvalues → active directions (f varies strongly)
       - Small eigenvalues → inactive directions (f varies weakly)

Usage:
    from metadata.sbi.active_subspace import (
        compute_active_subspace_gradients,
        compute_active_subspace,
        plot_eigenvalue_decay,
        plot_active_weights,
        plot_1d_active_subspace,
        plot_2d_active_subspace
    )

    # Generate samples from prior
    theta = prior.sample((1000,)).detach().numpy()
    observables = qsp_simulator.simulate_with_parameters(theta)

    # Compute active subspace for first observable
    eigenvalues, eigenvectors = compute_active_subspace(theta, observables[:, 0])

    # Visualize eigenvalue decay
    plot_eigenvalue_decay(eigenvalues)

    # Show parameter importance
    plot_active_weights(eigenvectors, eigenvalues, param_names, n_active=2)

    # Plot 1D active subspace
    plot_1d_active_subspace(
        theta, observables[:, 0], eigenvectors[:, 0],
        observable_name='tumor_volume',
        obs_original=500.0
    )

    # For 2D active subspace
    plot_2d_active_subspace(
        theta, observables[:, 0], eigenvectors,
        observable_name='tumor_volume',
        obs_original=500.0
    )

References:
    Constantine, P. G. (2015). Active Subspaces: Emerging Ideas for Dimension
    Reduction in Parameter Studies. SIAM.
"""

import numpy as np
import matplotlib.pyplot as plt
from typing import Dict, List, Optional, Tuple, Union
from scipy.stats import gaussian_kde
from scipy.signal import savgol_filter
from scipy.interpolate import griddata


def compute_active_subspace_gradients(
    theta: np.ndarray,
    observables: np.ndarray,
    method: str = 'finite_difference',
    epsilon: float = 1e-6
) -> np.ndarray:
    """
    Compute gradients of observables with respect to parameters.

    Args:
        theta: Parameter samples (n_samples, n_params)
        observables: Observable values (n_samples,)
        method: Gradient estimation method ('finite_difference' or 'local_linear')
        epsilon: Perturbation size for finite differences

    Returns:
        gradients: Gradient vectors (n_samples, n_params)
    """
    n_samples, n_params = theta.shape
    gradients = np.zeros((n_samples, n_params))

    if method == 'finite_difference':
        # Use central differences on existing samples
        # Find k-nearest neighbors for each sample
        from sklearn.neighbors import NearestNeighbors

        k = min(10, n_samples // 10)  # Use 10 neighbors or 10% of data
        nbrs = NearestNeighbors(n_neighbors=k+1).fit(theta)
        distances, indices = nbrs.kneighbors(theta)

        for i in range(n_samples):
            # Skip self (first neighbor)
            neighbor_idx = indices[i, 1:]
            neighbor_theta = theta[neighbor_idx]
            neighbor_obs = observables[neighbor_idx]

            # Fit local linear model: f(θ) ≈ f(θᵢ) + ∇f(θᵢ)ᵀ(θ - θᵢ)
            delta_theta = neighbor_theta - theta[i]
            delta_obs = neighbor_obs - observables[i]

            # Least squares: ∇f ≈ (ΔθᵀΔθ)⁻¹ Δθᵀ Δf
            try:
                grad = np.linalg.lstsq(delta_theta, delta_obs, rcond=None)[0]
                gradients[i] = grad
            except np.linalg.LinAlgError:
                # Singular matrix, use forward differences
                if len(neighbor_idx) > 0:
                    gradients[i] = delta_obs[0] / (np.linalg.norm(delta_theta[0]) + 1e-10) * \
                                   delta_theta[0] / (np.linalg.norm(delta_theta[0]) + 1e-10)

    elif method == 'local_linear':
        # Use local linear regression
        from sklearn.linear_model import LinearRegression
        from sklearn.neighbors import NearestNeighbors

        k = min(20, n_samples // 5)
        nbrs = NearestNeighbors(n_neighbors=k+1).fit(theta)
        distances, indices = nbrs.kneighbors(theta)

        for i in range(n_samples):
            neighbor_idx = indices[i, 1:]
            neighbor_theta = theta[neighbor_idx]
            neighbor_obs = observables[neighbor_idx]

            # Fit local linear model
            reg = LinearRegression().fit(neighbor_theta - theta[i], neighbor_obs - observables[i])
            gradients[i] = reg.coef_

    else:
        raise ValueError(f"Unknown gradient method: {method}")

    return gradients


def compute_active_subspace(
    theta: np.ndarray,
    observables: np.ndarray,
    method: str = 'finite_difference'
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Compute active subspace via eigendecomposition of gradient outer product matrix.

    Args:
        theta: Parameter samples (n_samples, n_params)
        observables: Observable values (n_samples,)
        method: Gradient estimation method

    Returns:
        eigenvalues: Eigenvalues in descending order (n_params,)
        eigenvectors: Eigenvectors (columns) corresponding to eigenvalues (n_params, n_params)
    """
    # Remove NaN values
    valid = ~np.isnan(observables)
    theta = theta[valid]
    observables = observables[valid]

    if len(observables) < 10:
        raise ValueError("Need at least 10 valid samples for active subspace analysis")

    # Compute gradients
    print(f"   Computing gradients using {method}...")
    gradients = compute_active_subspace_gradients(theta, observables, method=method)

    # Compute gradient outer product matrix: M = (1/N) Σᵢ ∇f(θᵢ) ∇f(θᵢ)ᵀ
    n_samples = gradients.shape[0]
    M = np.zeros((theta.shape[1], theta.shape[1]))
    for i in range(n_samples):
        grad = gradients[i]
        M += np.outer(grad, grad)
    M /= n_samples

    # Eigendecomposition (use eigh since M is symmetric)
    eigenvalues, eigenvectors = np.linalg.eigh(M)

    # Sort in descending order
    idx = eigenvalues.argsort()[::-1]
    eigenvalues = eigenvalues[idx]
    eigenvectors = eigenvectors[:, idx]

    return eigenvalues, eigenvectors


def plot_eigenvalue_decay(
    eigenvalues: np.ndarray,
    figsize: Tuple[int, int] = (8, 5),
    gap_threshold: float = 10.0,
    show: bool = True
) -> Tuple[plt.Figure, plt.Axes]:
    """
    Plot eigenvalue decay to identify active subspace dimension.

    A steep drop in eigenvalues indicates a low-dimensional active subspace.
    The gap_threshold parameter identifies significant drops.

    Args:
        eigenvalues: Eigenvalues in descending order
        figsize: Figure size
        gap_threshold: Ratio threshold for detecting significant eigenvalue gaps
        show: If True, display the plot

    Returns:
        fig, ax: Matplotlib figure and axes
    """
    fig, ax = plt.subplots(figsize=figsize)

    n_eigs = len(eigenvalues)
    indices = np.arange(1, n_eigs + 1)

    # Plot eigenvalues
    ax.semilogy(indices, eigenvalues, 'o-', linewidth=2, markersize=8, color='steelblue')

    # Add gap detection (where eigenvalue drops significantly)
    ratios = eigenvalues[:-1] / eigenvalues[1:]
    if np.any(ratios > gap_threshold):
        gap_idx = np.argmax(ratios > gap_threshold)
        ax.axvline(gap_idx + 1.5, color='red', linestyle='--', linewidth=2,
                   label=f'Suggested cutoff\n(gap at dim {gap_idx+1})')

        # Annotate the gap
        gap_ratio = ratios[gap_idx]
        ax.text(gap_idx + 1.5, eigenvalues[gap_idx],
                f'  {gap_ratio:.1f}× drop',
                verticalalignment='center', fontsize=10, color='red')

    ax.set_xlabel('Eigenvalue Index', fontsize=12, fontweight='bold')
    ax.set_ylabel('Eigenvalue (λ)', fontsize=12, fontweight='bold')
    ax.set_title('Active Subspace Eigenvalue Decay', fontsize=14, fontweight='bold')
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=10)

    plt.tight_layout()

    if show:
        plt.show()

    return fig, ax


def plot_active_weights(
    eigenvectors: np.ndarray,
    eigenvalues: np.ndarray,
    param_names: List[str],
    n_active: int = 2,
    figsize: Optional[Tuple[int, int]] = None,
    show: bool = True
) -> Tuple[plt.Figure, np.ndarray]:
    """
    Plot parameter weights for the first n_active eigenvectors.

    Shows which parameters contribute most to each active direction.
    Large magnitude weights indicate important parameters.

    Args:
        eigenvectors: Eigenvectors (columns) from active subspace (n_params, n_params)
        eigenvalues: Eigenvalues corresponding to eigenvectors
        param_names: List of parameter names
        n_active: Number of active directions to plot
        figsize: Figure size (auto-computed if None)
        show: If True, display the plot

    Returns:
        fig, axes: Matplotlib figure and axes
    """
    if figsize is None:
        figsize = (6 * n_active, 5)

    fig, axes = plt.subplots(1, n_active, figsize=figsize)
    if n_active == 1:
        axes = [axes]

    for i in range(n_active):
        ax = axes[i]
        weights = eigenvectors[:, i]

        # Sort by absolute weight
        sorted_idx = np.argsort(np.abs(weights))[::-1]
        sorted_weights = weights[sorted_idx]
        sorted_names = [param_names[j] for j in sorted_idx]

        # Bar plot with colors for positive/negative
        colors = ['red' if w < 0 else 'steelblue' for w in sorted_weights]
        ax.barh(range(len(sorted_names)), sorted_weights, color=colors, alpha=0.7)
        ax.set_yticks(range(len(sorted_names)))
        ax.set_yticklabels(sorted_names, fontsize=9)
        ax.set_xlabel('Weight', fontsize=11, fontweight='bold')
        ax.set_title(f'Active Direction {i+1}\n(λ = {eigenvalues[i]:.2e})',
                     fontsize=12, fontweight='bold')
        ax.axvline(0, color='black', linewidth=1)
        ax.grid(True, alpha=0.3, axis='x')

        # Add weight values for top parameters
        for j in range(min(3, len(sorted_weights))):
            weight = sorted_weights[j]
            x_pos = weight + (0.02 if weight > 0 else -0.02)
            ha = 'left' if weight > 0 else 'right'
            ax.text(x_pos, j, f'{weight:.3f}',
                   verticalalignment='center', horizontalalignment=ha,
                   fontsize=8, fontweight='bold')

    plt.tight_layout()

    if show:
        plt.show()

    return fig, axes


def plot_1d_active_subspace(
    theta: np.ndarray,
    observables: np.ndarray,
    eigenvector_1: np.ndarray,
    observable_name: str,
    obs_original: Optional[float] = None,
    figsize: Tuple[int, int] = (10, 6),
    show: bool = True
) -> Tuple[plt.Figure, plt.Axes]:
    """
    Plot observable vs. 1D active variable with trend line.

    The active variable is u = w₁ᵀθ, where w₁ is the first eigenvector.
    A clear trend indicates the observable depends mainly on this direction.

    Args:
        theta: Parameter samples (n_samples, n_params)
        observables: Observable values (n_samples,)
        eigenvector_1: First eigenvector (n_params,)
        observable_name: Name of observable for labeling
        obs_original: Observed value to mark on plot (optional)
        figsize: Figure size
        show: If True, display the plot

    Returns:
        fig, ax: Matplotlib figure and axes
    """
    # Project parameters onto first active direction
    active_var = theta @ eigenvector_1

    # Remove NaNs
    valid = ~np.isnan(observables)
    active_var = active_var[valid]
    observables = observables[valid]

    fig, ax = plt.subplots(figsize=figsize)

    # Scatter plot
    ax.scatter(active_var, observables, alpha=0.3, s=20, color='steelblue',
               edgecolors='none', label='Simulations')

    # Add smoothed trend (using Savitzky-Golay filter)
    try:
        sorted_idx = np.argsort(active_var)
        active_sorted = active_var[sorted_idx]
        obs_sorted = observables[sorted_idx]

        # Smooth with Savitzky-Golay filter
        if len(obs_sorted) > 50:
            window = min(51, len(obs_sorted) // 4)
            if window % 2 == 0:
                window += 1
            obs_smooth = savgol_filter(obs_sorted, window, 3)
            ax.plot(active_sorted, obs_smooth, 'r-', linewidth=3,
                    label='Trend', zorder=10)
    except Exception as e:
        print(f"   Warning: Could not compute trend line: {e}")

    # Add observed value if provided
    if obs_original is not None:
        ax.axhline(obs_original, color='green', linestyle='--',
                   linewidth=2.5, label=f'Observed: {obs_original:.2e}', zorder=5)

        # Check if observed value is within range
        obs_min, obs_max = observables.min(), observables.max()
        if obs_original < obs_min or obs_original > obs_max:
            coverage = "outside"
            color = "red"
        elif obs_original < np.percentile(observables, 5) or obs_original > np.percentile(observables, 95):
            coverage = "in tail"
            color = "orange"
        else:
            coverage = "well-covered"
            color = "green"

        ax.text(0.02, 0.98, f'Observed is {coverage}',
                transform=ax.transAxes, fontsize=10, fontweight='bold',
                verticalalignment='top', color=color,
                bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))

    ax.set_xlabel('Active Variable u₁ᵀθ', fontsize=12, fontweight='bold')
    ax.set_ylabel(observable_name, fontsize=12, fontweight='bold')
    ax.set_title(f'1D Active Subspace: {observable_name}',
                 fontsize=14, fontweight='bold')
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3)

    plt.tight_layout()

    if show:
        plt.show()

    return fig, ax


def plot_2d_active_subspace(
    theta: np.ndarray,
    observables: np.ndarray,
    eigenvectors: np.ndarray,
    observable_name: str,
    obs_original: Optional[float] = None,
    figsize: Tuple[int, int] = (10, 8),
    show: bool = True
) -> Tuple[plt.Figure, plt.Axes]:
    """
    Plot observable vs. 2D active variables with contours.

    Projects parameters onto first two active directions and shows
    how the observable varies across this 2D subspace.

    Args:
        theta: Parameter samples (n_samples, n_params)
        observables: Observable values (n_samples,)
        eigenvectors: Eigenvectors (columns) from active subspace (n_params, n_params)
        observable_name: Name of observable for labeling
        obs_original: Observed value to highlight (optional)
        figsize: Figure size
        show: If True, display the plot

    Returns:
        fig, ax: Matplotlib figure and axes
    """
    # Project onto first two active directions
    active_var_1 = theta @ eigenvectors[:, 0]
    active_var_2 = theta @ eigenvectors[:, 1]

    # Remove NaNs
    valid = ~np.isnan(observables)
    active_var_1 = active_var_1[valid]
    active_var_2 = active_var_2[valid]
    observables_clean = observables[valid]

    fig, ax = plt.subplots(figsize=figsize)

    # Create contour plot via interpolation
    try:
        # Create grid
        n_grid = 100
        grid_u1 = np.linspace(active_var_1.min(), active_var_1.max(), n_grid)
        grid_u2 = np.linspace(active_var_2.min(), active_var_2.max(), n_grid)
        grid_u1, grid_u2 = np.meshgrid(grid_u1, grid_u2)

        # Interpolate observables onto grid
        grid_obs = griddata((active_var_1, active_var_2), observables_clean,
                            (grid_u1, grid_u2), method='cubic')

        # Contour plot
        levels = 20
        contour = ax.contourf(grid_u1, grid_u2, grid_obs, levels=levels,
                              cmap='viridis', alpha=0.8)
        ax.contour(grid_u1, grid_u2, grid_obs, levels=levels,
                   colors='black', linewidths=0.5, alpha=0.3)

        # Add colorbar
        cbar = plt.colorbar(contour, ax=ax)
        cbar.set_label(observable_name, fontsize=11, fontweight='bold')

    except Exception as e:
        print(f"   Warning: Could not create contours: {e}")

    # Scatter original points
    scatter = ax.scatter(active_var_1, active_var_2, c=observables_clean, s=15,
                        cmap='viridis', edgecolors='black', linewidth=0.3,
                        alpha=0.6, label='Simulations')

    # Mark observed value if provided
    if obs_original is not None:
        # Find points closest to observed value
        diff = np.abs(observables_clean - obs_original)
        close_idx = diff < np.percentile(diff, 10)

        if np.any(close_idx):
            ax.scatter(active_var_1[close_idx], active_var_2[close_idx],
                       marker='x', s=100, color='red', linewidth=2.5,
                       label=f'Near observed ({obs_original:.2e})', zorder=10)
            ax.legend(fontsize=10)

    ax.set_xlabel('Active Variable u₁ᵀθ', fontsize=12, fontweight='bold')
    ax.set_ylabel('Active Variable u₂ᵀθ', fontsize=12, fontweight='bold')
    ax.set_title(f'2D Active Subspace: {observable_name}',
                 fontsize=14, fontweight='bold')
    ax.grid(True, alpha=0.3)

    plt.tight_layout()

    if show:
        plt.show()

    return fig, ax


def plot_active_inactive_variation(
    theta: np.ndarray,
    observables: np.ndarray,
    eigenvectors: np.ndarray,
    n_active: int = 1,
    figsize: Tuple[int, int] = (12, 5),
    show: bool = True
) -> Tuple[plt.Figure, np.ndarray]:
    """
    Compare variation in active vs inactive subspace.

    Active subspace should show clear trend with observable.
    Inactive subspace should show scatter (no trend).

    Args:
        theta: Parameter samples (n_samples, n_params)
        observables: Observable values (n_samples,)
        eigenvectors: Eigenvectors (columns) from active subspace (n_params, n_params)
        n_active: Dimension of active subspace
        figsize: Figure size
        show: If True, display the plot

    Returns:
        fig, axes: Matplotlib figure and axes
    """
    # Remove NaNs
    valid = ~np.isnan(observables)
    theta = theta[valid]
    observables = observables[valid]

    # Project onto active and inactive subspaces
    active_proj = theta @ eigenvectors[:, :n_active]
    inactive_proj = theta @ eigenvectors[:, n_active:]

    fig, axes = plt.subplots(1, 2, figsize=figsize)

    # Active subspace: should show trend
    if n_active == 1:
        axes[0].scatter(active_proj, observables, alpha=0.3, s=20, color='steelblue')
        axes[0].set_xlabel('Active Variable u₁ᵀθ', fontsize=11, fontweight='bold')
    else:
        # Use norm of projection for multi-D
        active_norm = np.linalg.norm(active_proj, axis=1)
        axes[0].scatter(active_norm, observables, alpha=0.3, s=20, color='steelblue')
        axes[0].set_xlabel('||Active Projection||', fontsize=11, fontweight='bold')

    axes[0].set_ylabel('Observable', fontsize=11, fontweight='bold')
    axes[0].set_title('Active Subspace\n(should show trend)', fontsize=12, fontweight='bold')
    axes[0].grid(True, alpha=0.3)

    # Inactive subspace: should show scatter (no trend)
    if inactive_proj.shape[1] > 0:
        inactive_norm = np.linalg.norm(inactive_proj, axis=1)
        axes[1].scatter(inactive_norm, observables, alpha=0.3, s=20, color='gray')
        axes[1].set_xlabel('||Inactive Projection||', fontsize=11, fontweight='bold')
        axes[1].set_ylabel('Observable', fontsize=11, fontweight='bold')
        axes[1].set_title('Inactive Subspace\n(should show scatter)', fontsize=12, fontweight='bold')
        axes[1].grid(True, alpha=0.3)
    else:
        axes[1].text(0.5, 0.5, 'No inactive subspace\n(all dimensions active)',
                     ha='center', va='center', transform=axes[1].transAxes,
                     fontsize=12, fontweight='bold')
        axes[1].set_xticks([])
        axes[1].set_yticks([])

    plt.tight_layout()

    if show:
        plt.show()

    return fig, axes


def plot_eigenvector_bootstrap(
    theta: np.ndarray,
    observables: np.ndarray,
    param_names: List[str],
    n_bootstrap: int = 100,
    method: str = 'finite_difference',
    figsize: Tuple[int, int] = (10, 6),
    show: bool = True
) -> Tuple[plt.Figure, plt.Axes]:
    """
    Bootstrap to get confidence intervals on eigenvector components.

    Assesses uncertainty in the active directions by resampling.
    Tight confidence intervals indicate robust active directions.

    Args:
        theta: Parameter samples (n_samples, n_params)
        observables: Observable values (n_samples,)
        param_names: List of parameter names
        n_bootstrap: Number of bootstrap samples
        method: Gradient estimation method
        figsize: Figure size
        show: If True, display the plot

    Returns:
        fig, ax: Matplotlib figure and axes
    """
    # Remove NaNs
    valid = ~np.isnan(observables)
    theta = theta[valid]
    observables = observables[valid]

    n_params = theta.shape[1]
    n_samples = theta.shape[0]

    print(f"   Running {n_bootstrap} bootstrap iterations...")

    # Bootstrap
    eigenvector_samples = []
    for b in range(n_bootstrap):
        if (b + 1) % 20 == 0:
            print(f"     Bootstrap iteration {b+1}/{n_bootstrap}")

        # Resample
        idx = np.random.choice(n_samples, n_samples, replace=True)
        theta_boot = theta[idx]
        obs_boot = observables[idx]

        # Compute active subspace
        try:
            eigenvalues, eigenvectors = compute_active_subspace(theta_boot, obs_boot, method=method)

            # Ensure consistent sign (align with first bootstrap sample)
            if len(eigenvector_samples) > 0:
                # Flip sign if dot product is negative
                if np.dot(eigenvectors[:, 0], eigenvector_samples[0]) < 0:
                    eigenvectors[:, 0] *= -1

            eigenvector_samples.append(eigenvectors[:, 0])
        except Exception as e:
            print(f"     Warning: Bootstrap iteration {b+1} failed: {e}")
            continue

    if len(eigenvector_samples) == 0:
        raise ValueError("All bootstrap iterations failed")

    eigenvector_samples = np.array(eigenvector_samples)

    # Compute mean and confidence intervals
    mean_weights = np.mean(eigenvector_samples, axis=0)
    lower_ci = np.percentile(eigenvector_samples, 2.5, axis=0)
    upper_ci = np.percentile(eigenvector_samples, 97.5, axis=0)

    # Plot
    fig, ax = plt.subplots(figsize=figsize)

    # Sort by absolute mean weight
    sorted_idx = np.argsort(np.abs(mean_weights))[::-1]

    y_pos = np.arange(n_params)
    colors = ['red' if mean_weights[i] < 0 else 'steelblue' for i in sorted_idx]
    ax.barh(y_pos, mean_weights[sorted_idx], color=colors, alpha=0.7)

    # Add error bars
    ax.errorbar(mean_weights[sorted_idx], y_pos,
                xerr=[mean_weights[sorted_idx] - lower_ci[sorted_idx],
                      upper_ci[sorted_idx] - mean_weights[sorted_idx]],
                fmt='none', ecolor='black', capsize=4, linewidth=2)

    ax.set_yticks(y_pos)
    ax.set_yticklabels([param_names[i] for i in sorted_idx], fontsize=9)
    ax.set_xlabel('Weight (95% CI)', fontsize=12, fontweight='bold')
    ax.set_title(f'First Active Direction (Bootstrap n={len(eigenvector_samples)})',
                 fontsize=14, fontweight='bold')
    ax.axvline(0, color='black', linewidth=1)
    ax.grid(True, alpha=0.3, axis='x')

    plt.tight_layout()

    if show:
        plt.show()

    return fig, ax
