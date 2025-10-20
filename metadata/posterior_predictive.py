#!/usr/bin/env python3
"""
Posterior Predictive Checks and Simulations for BayesFlow

This module provides utilities for generating posterior predictive samples
and posterior predictive simulations from trained BayesFlow models.

Posterior Predictive Checks (PPCs):
    - Sample parameters from posterior p(θ|x_obs)
    - Run QSP simulations for these parameters
    - Compute test statistics from simulations
    - Compare distribution of predictive test statistics to observed test statistics

Posterior Predictive Simulations:
    - Sample parameters from posterior p(θ|x_obs)
    - Run full QSP simulations to get complete time series
    - Visualize full trajectory distributions (spaghetti plots)

Simulation Pooling:
    Both PPCs and full simulations share the same simulation pool (identified by
    observed data hash). This means simulations can be reused between both functions:
    - Run PPCs first → generates simulations in pool
    - Run full sims later → reuses those simulations from pool
    - Or vice versa!

Usage:
    from metadata.posterior_predictive import (
        generate_posterior_predictive_checks,
        generate_posterior_predictive_simulations,
        plot_ppc_histograms,
        plot_posterior_predictive_spaghetti
    )
    from metadata.gaussian_copula_transform import transform_to_normal
    from metadata.qsp_simulator import get_observed_data

    # Get observed data in both spaces
    obs_original = get_observed_data(test_stats_csv)
    obs_transformed = transform_to_normal(obs_original.copy(), observable_names, quantiles)

    # Sample from posterior using TRANSFORMED data
    posterior_samples = workflow.sample(conditions=obs_transformed, num_samples=100)

    # Run PPCs using ORIGINAL data for comparison
    ppc_results = generate_posterior_predictive_checks(
        posterior_samples=posterior_samples,
        observed_data=obs_original,  # Original space!
        qsp_simulator=qsp_sim
    )

    # Visualize PPCs
    plot_ppc_histograms(ppc_results, figsize=(16, 12))

    # Run posterior predictive simulations
    pp_sims = generate_posterior_predictive_simulations(
        posterior_samples=posterior_samples,
        observed_data=obs_original,  # For cache hash only
        qsp_simulator=qsp_sim,
        species_of_interest=['V_T_C1', 'V_T_CD8']
    )

    # Visualize as spaghetti plots
    plot_posterior_predictive_spaghetti(pp_sims, figsize=(16, 8))
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Union
import tempfile
import csv


def generate_posterior_predictive_checks(
    posterior_samples: Dict[str, np.ndarray],
    observed_data: Dict[str, np.ndarray],
    qsp_simulator,
    seed: Optional[int] = None
) -> Dict:
    """
    Generate posterior predictive checks (PPCs).

    IMPORTANT: Pass observed_data in ORIGINAL space (not transformed).
    The posterior_samples should already be computed from the workflow using
    TRANSFORMED observed data for proper conditioning.

    This function:
    1. Extracts parameters from pre-computed posterior samples
    2. Runs QSP simulations for these posterior parameter samples
    3. Computes test statistics from the simulations (in original space)
    4. Compares to observed data (in original space)

    Args:
        posterior_samples: Pre-computed posterior samples from workflow.sample()
                          (dictionary with parameter arrays or 'inference_variables')
        observed_data: Dictionary of observed test statistics IN ORIGINAL SPACE
                      (from get_observed_data, NOT transformed)
        qsp_simulator: QSPSimulator instance for running simulations
        seed: Random seed for reproducibility

    Returns:
        Dictionary containing:
        - 'posterior_samples': Parameter samples from posterior (n_samples, n_params)
        - 'predictive_test_stats': Test statistics from posterior predictive sims (n_samples, n_test_stats)
        - 'observed_test_stats': Observed test statistics (1, n_test_stats)
        - 'test_stat_names': List of test statistic names
        - 'param_names': List of parameter names

    Example:
        # Sample from posterior using TRANSFORMED data
        obs_transformed = transform_to_normal(obs_original, observable_names, quantiles)
        posterior_samples = workflow.sample(conditions=obs_transformed, num_samples=100)

        # Run PPCs using ORIGINAL data for comparison
        ppc_results = generate_posterior_predictive_checks(
            posterior_samples=posterior_samples,
            observed_data=obs_original,  # Use original, not transformed!
            qsp_simulator=qsp_sim
        )
    """
    if seed is not None:
        np.random.seed(seed)

    # Infer n_samples from posterior_samples
    first_key = list(posterior_samples.keys())[0]
    n_samples = len(posterior_samples[first_key])

    print(f"\n🔮 Generating Posterior Predictive Checks ({n_samples} samples)")
    print(f"   Observed data: {len(observed_data)} test statistics")

    # Compute hash of observed data to ensure cache is specific to this dataset
    import hashlib
    obs_values = []
    for key in sorted(observed_data.keys()):  # Sort for deterministic hash
        val = observed_data[key]
        if isinstance(val, np.ndarray):
            val = val.flatten()[0]
        obs_values.append(float(val))
    obs_array = np.array(obs_values)
    obs_hash = hashlib.sha256(obs_array.tobytes()).hexdigest()[:8]

    print(f"   Observed data hash: {obs_hash} (ensures cache is dataset-specific)")

    # Extract parameter matrix (unstandardized)
    print(f"\n   🔍 Extracting parameters from posterior samples...")
    print(f"   → Posterior samples keys: {list(posterior_samples.keys())[:5]}...")

    if 'inference_variables' in posterior_samples:
        # Combined format: (num_samples, num_params)
        theta_posterior = posterior_samples['inference_variables']
        print(f"   → Using 'inference_variables' array: {theta_posterior.shape}")
        print(f"   → WARNING: Cannot verify parameter order with combined array!")
        print(f"   → Assuming order matches qsp_simulator.param_names")
    else:
        # Individual parameter format - need to stack
        # Get param names from qsp_simulator
        param_names_from_sim = qsp_simulator.param_names
        print(f"   → Stacking individual parameters...")
        print(f"   → Simulator expects {len(param_names_from_sim)} parameters")

        param_arrays = []
        missing_params = []
        for name in param_names_from_sim:
            if name in posterior_samples:
                arr = posterior_samples[name]
                if arr.ndim > 1:
                    arr = arr.flatten()
                param_arrays.append(arr)
            else:
                missing_params.append(name)

        if missing_params:
            print(f"   ⚠️  WARNING: {len(missing_params)} parameters missing from posterior!")
            print(f"   → Missing: {missing_params[:5]}")
            raise ValueError(f"Posterior samples missing parameters: {missing_params}")

        theta_posterior = np.column_stack(param_arrays)
        print(f"   ✓ Successfully extracted all {len(param_names_from_sim)} parameters")

    print(f"   ✓ Sampled posterior: {theta_posterior.shape}")

    # CRITICAL: Verify parameter order
    print(f"\n   🔍 Verifying parameter order...")
    print(f"   → Simulator expects parameters in this order:")
    print(f"      {qsp_simulator.param_names[:5]}... ({len(qsp_simulator.param_names)} total)")

    # Show sample values for first few parameters
    print(f"\n   → Sample 0 parameter values:")
    for i, param_name in enumerate(qsp_simulator.param_names[:5]):
        print(f"      {param_name}: {theta_posterior[0, i]:.2e}")
    if len(qsp_simulator.param_names) > 5:
        print(f"      ... ({len(qsp_simulator.param_names) - 5} more parameters)")

    # CRITICAL: Check if samples are in log space (from adapter transformation)
    # BayesFlow workflow.sample() should return samples in ORIGINAL space (with inverse transforms applied)
    # We only need exp() if samples have NEGATIVE values (clear sign of log space)
    # Note: Many biological parameters are < 1.0 naturally (rates, probabilities), so median < 1.0 is NOT a sign of log space!

    if np.any(theta_posterior < 0):
        # Negative values = definitely in log space
        print(f"\n   🔍 DETECTED NEGATIVE VALUES - samples are in LOG space")
        print(f"   → Back-transforming with exp() to original parameter space")
        theta_posterior_original = np.exp(theta_posterior)
        print(f"   → Median before exp(): {np.median(theta_posterior):.2e}")
        print(f"   → Median after exp(): {np.median(theta_posterior_original):.2e}")
    else:
        # No negative values - samples should already be in original space
        print(f"\n   ✓ Samples appear to be in ORIGINAL space (no negative values)")
        print(f"   → Median: {np.median(theta_posterior):.2e}")
        print(f"   → Range: [{theta_posterior.min():.2e}, {theta_posterior.max():.2e}]")
        theta_posterior_original = theta_posterior

    # Use the (possibly) back-transformed samples for simulations
    theta_posterior = theta_posterior_original

    # 2. Run QSP simulations for posterior samples (with caching!)
    print(f"\n2️⃣  Running {n_samples} QSP simulations for posterior samples...")
    print(f"   → Using cached simulation pool (will reuse if available)")

    # Use the new simulate_with_parameters method which checks cache first
    # Include observed data hash in pool suffix to ensure cache is dataset-specific
    # NOTE: This pool is shared with full posterior predictive sims for efficiency!
    pool_suffix = f'ppc_{obs_hash}'  # e.g., 'ppc_a1b2c3d4'
    observables_posterior = qsp_simulator.simulate_with_parameters(
        theta=theta_posterior,
        pool_suffix=pool_suffix
    )

    print(f"   ✓ Completed {observables_posterior.shape[0]} posterior predictive simulations")
    print(f"   ✓ Test statistics: {observables_posterior.shape[1]} observables")

    # Check for NaN issues
    n_nan_rows = np.sum(np.any(np.isnan(observables_posterior), axis=1))
    n_nan_total = np.sum(np.isnan(observables_posterior))
    if n_nan_rows > 0:
        print(f"\n   ⚠️  WARNING: {n_nan_rows}/{observables_posterior.shape[0]} simulations have NaN test statistics")
        print(f"   ⚠️  Total NaN values: {n_nan_total}/{observables_posterior.size} ({100*n_nan_total/observables_posterior.size:.1f}%)")

        # Check which test statistics have the most NaNs
        nan_counts = np.sum(np.isnan(observables_posterior), axis=0)
        test_stats_df = pd.read_csv(qsp_simulator.test_stats_csv)
        test_stat_names_local = test_stats_df['test_statistic_id'].tolist()

        print(f"\n   Test statistics with NaNs:")
        for i, count in enumerate(nan_counts):
            if count > 0:
                print(f"     {test_stat_names_local[i]}: {count}/{observables_posterior.shape[0]} ({100*count/observables_posterior.shape[0]:.1f}%)")

        # Check parameter ranges
        print(f"\n   Posterior parameter ranges:")
        for i, param_name in enumerate(qsp_simulator.param_names[:5]):  # Show first 5
            param_vals = theta_posterior[:, i]
            print(f"     {param_name}: [{param_vals.min():.2e}, {param_vals.max():.2e}]")
        if len(qsp_simulator.param_names) > 5:
            print(f"     ... ({len(qsp_simulator.param_names) - 5} more parameters)")

        print(f"\n   💡 Possible causes:")
        print(f"      1. Posterior samples in regions that cause simulation failures")
        print(f"      2. Numerical issues in QSP model with these parameter values")
        print(f"      3. Test statistic computation errors (e.g., log of negative values)")
        print(f"      4. Check posterior_samples to see if values are reasonable")

    # 3. Extract observed test statistics
    print(f"\n3️⃣  Extracting observed test statistics...")

    # Get test statistic names from qsp_simulator
    test_stats_df = pd.read_csv(qsp_simulator.test_stats_csv)
    test_stat_names = test_stats_df['test_statistic_id'].tolist()

    # Extract observed values from observed_data dict
    observed_values = []
    for name in test_stat_names:
        if name in observed_data:
            obs_val = observed_data[name]
            # Handle 2D arrays (1, 1)
            if isinstance(obs_val, np.ndarray):
                obs_val = obs_val.flatten()[0]
            observed_values.append(obs_val)
        else:
            print(f"   ⚠️  Warning: Test statistic '{name}' not found in observed_data")
            observed_values.append(np.nan)

    observed_test_stats = np.array(observed_values).reshape(1, -1)

    print(f"   ✓ Observed test statistics: {observed_test_stats.shape}")

    # 4. Return results
    results = {
        'posterior_samples': theta_posterior,
        'predictive_test_stats': observables_posterior,
        'observed_test_stats': observed_test_stats,
        'test_stat_names': test_stat_names,
        'param_names': qsp_simulator.param_names
    }

    print(f"\n✅ Posterior predictive checks complete!")
    print(f"   Posterior samples: {theta_posterior.shape}")
    print(f"   Predictive test stats: {observables_posterior.shape}")
    print(f"   Observed test stats: {observed_test_stats.shape}")

    return results


def generate_posterior_predictive_simulations(
    posterior_samples: Dict[str, np.ndarray],
    observed_data: Dict[str, np.ndarray],
    qsp_simulator,
    species_of_interest: Optional[List[str]] = None,
    seed: Optional[int] = None
) -> Dict:
    """
    Generate full posterior predictive simulations (complete time series).

    IMPORTANT: Pass observed_data in ORIGINAL space (not transformed).
    The posterior_samples should already be computed from the workflow using
    TRANSFORMED observed data for proper conditioning.

    This function:
    1. Extracts parameters from pre-computed posterior samples
    2. Runs full QSP simulations for these parameters (saves to HPC)
    3. Downloads full time series data for all species
    4. Returns complete trajectory data for visualization

    Args:
        posterior_samples: Pre-computed posterior samples from workflow.sample()
                          (dictionary with parameter arrays or 'inference_variables')
        observed_data: Dictionary of observed test statistics IN ORIGINAL SPACE
                      (used only for cache hash identification)
        qsp_simulator: QSPSimulator instance for running simulations
        species_of_interest: Optional list of species names to extract (default: all)
        seed: Random seed for reproducibility

    Returns:
        Dictionary containing:
        - 'posterior_samples': Parameter samples from posterior (n_samples, n_params)
        - 'time': Time vector (n_timepoints,)
        - 'simulations': Dict mapping species name to array (n_samples, n_timepoints)
        - 'param_names': List of parameter names
        - 'species_names': List of species names included

    Example:
        # Sample from posterior using TRANSFORMED data
        obs_transformed = transform_to_normal(obs_original, observable_names, quantiles)
        posterior_samples = workflow.sample(conditions=obs_transformed, num_samples=50)

        # Run full simulations
        pp_sims = generate_posterior_predictive_simulations(
            posterior_samples=posterior_samples,
            observed_data=obs_original,  # For cache hash only
            qsp_simulator=qsp_sim,
            species_of_interest=['V_T_C1', 'V_T_CD8']
        )
    """
    if seed is not None:
        np.random.seed(seed)

    # Infer n_samples from posterior_samples
    first_key = list(posterior_samples.keys())[0]
    n_samples = len(posterior_samples[first_key])

    print(f"\n🎬 Generating Full Posterior Predictive Simulations ({n_samples} samples)")

    # Compute hash of observed data to ensure cache is specific to this dataset
    import hashlib
    obs_values = []
    for key in sorted(observed_data.keys()):  # Sort for deterministic hash
        val = observed_data[key]
        if isinstance(val, np.ndarray):
            val = val.flatten()[0]
        obs_values.append(float(val))
    obs_array = np.array(obs_values)
    obs_hash = hashlib.sha256(obs_array.tobytes()).hexdigest()[:8]

    print(f"   Observed data hash: {obs_hash} (ensures cache is dataset-specific)")

    # Extract parameter matrix
    if 'inference_variables' in posterior_samples:
        theta_posterior = posterior_samples['inference_variables']
    else:
        param_names = qsp_simulator.param_names
        param_arrays = []
        for name in param_names:
            arr = posterior_samples[name]
            if arr.ndim > 1:
                arr = arr.flatten()
            param_arrays.append(arr)
        theta_posterior = np.column_stack(param_arrays)

    print(f"   ✓ Sampled posterior: {theta_posterior.shape}")

    # CRITICAL: Check if samples are in log space (from adapter transformation)
    # BayesFlow workflow.sample() should return samples in ORIGINAL space
    # Only apply exp() if there are NEGATIVE values (clear sign of log space)
    if np.any(theta_posterior < 0):
        print(f"\n   🔍 DETECTED NEGATIVE VALUES - samples are in LOG space")
        print(f"   → Back-transforming with exp() to original parameter space")
        theta_posterior_original = np.exp(theta_posterior)
        print(f"   → Median before exp(): {np.median(theta_posterior):.2e}")
        print(f"   → Median after exp(): {np.median(theta_posterior_original):.2e}")
    else:
        print(f"\n   ✓ Samples appear to be in ORIGINAL space (no negative values)")
        print(f"   → Median: {np.median(theta_posterior):.2e}")
        print(f"   → Range: [{theta_posterior.min():.2e}, {theta_posterior.max():.2e}]")
        theta_posterior_original = theta_posterior

    # Use the (possibly) back-transformed samples for simulations
    theta_posterior = theta_posterior_original

    # 2. Run full simulations with HPC storage enabled (with caching!)
    print(f"\n2️⃣  Running {n_samples} full QSP simulations (with time series saved)...")
    print(f"   → Using cached simulation pool (will reuse if available)")

    # Use the cached simulation method
    # Include observed data hash to ensure cache is dataset-specific
    # NOTE: Using same pool_suffix as PPCs to enable reuse of simulations!
    pool_suffix = f'ppc_{obs_hash}'  # Same as PPCs - enables simulation reuse
    _ = qsp_simulator.simulate_with_parameters(
        theta=theta_posterior,
        pool_suffix=pool_suffix
    )

    print(f"   ✓ Simulations complete - Parquet files in HPC pool")

    # 3. Download full time series from HPC
    print(f"\n3️⃣  Downloading full time series from HPC simulation pool...")

    # Import HPC job manager for downloads
    from core.batch.hpc_job_manager import HPCJobManager
    job_manager = HPCJobManager()

    # Determine pool path (matching the pool_suffix used above)
    priors_hash = qsp_simulator._compute_priors_hash()
    pool_id = f"{qsp_simulator.model_version}_{priors_hash[:8]}_{pool_suffix}"
    pool_path = f"{job_manager.config.simulation_pool_path}/{pool_id}"

    print(f"   → Pool path: {pool_path}")

    # Download most recent Parquet batch (contains posterior predictive sims)
    # Create temp directory for downloads
    local_cache = Path(tempfile.mkdtemp(prefix='pp_sims_'))

    try:
        # Download latest Parquet file
        downloaded_files = job_manager.download_latest_parquet_batch(
            pool_path=pool_path,
            local_dest=local_cache,
            n_files=1  # Download only the most recent batch
        )

        if not downloaded_files:
            raise RuntimeError("Failed to download Parquet files from HPC")

        # Parse Parquet file
        parquet_results = job_manager.parse_parquet_simulations(
            parquet_file=downloaded_files[0],
            species_of_interest=species_of_interest,
            max_simulations=n_samples
        )

        print(f"\n   ✅ Downloaded and parsed {parquet_results['n_simulations']} simulations")
        print(f"   ✅ Time series: {len(parquet_results['time'])} time points")
        print(f"   ✅ Species: {len(parquet_results['species_names'])} selected")

        # Build results dictionary
        results = {
            'posterior_samples': theta_posterior,
            'time': parquet_results['time'],
            'simulations': parquet_results['simulations'],
            'param_names': qsp_simulator.param_names,
            'species_names': parquet_results['species_names']
        }

        return results

    finally:
        # Clean up temp directory
        import shutil
        if local_cache.exists():
            shutil.rmtree(local_cache)


def plot_ppc_histograms(
    ppc_results: Dict,
    figsize: Tuple[int, int] = (16, 12),
    max_cols: int = 3,
    bins: int = 30,
    alpha: float = 0.6,
    show: bool = True,
    save_path: Optional[str] = None
):
    """
    Plot posterior predictive check histograms.

    For each test statistic:
    - Shows histogram of posterior predictive distribution
    - Overlays vertical line for observed value
    - Computes p-value (fraction of posterior predictive ≥ observed)

    Args:
        ppc_results: Output from generate_posterior_predictive_checks()
        figsize: Figure size in inches (width, height)
        max_cols: Maximum number of columns in subplot grid
        bins: Number of histogram bins
        alpha: Histogram transparency
        show: If True, display the plot
        save_path: Optional path to save figure

    Returns:
        fig, axes: Matplotlib figure and axes objects
    """
    predictive = ppc_results['predictive_test_stats']
    observed = ppc_results['observed_test_stats']
    test_stat_names = ppc_results['test_stat_names']

    n_test_stats = len(test_stat_names)
    n_cols = min(max_cols, n_test_stats)
    n_rows = int(np.ceil(n_test_stats / n_cols))

    fig, axes = plt.subplots(n_rows, n_cols, figsize=figsize)

    # Ensure axes is 2D
    if n_rows == 1 and n_cols == 1:
        axes = np.array([[axes]])
    elif n_rows == 1:
        axes = axes.reshape(1, -1)
    elif n_cols == 1:
        axes = axes.reshape(-1, 1)

    for idx, test_stat_name in enumerate(test_stat_names):
        row = idx // n_cols
        col = idx % n_cols
        ax = axes[row, col]

        # Get predictive and observed values
        y_pred = predictive[:, idx]
        y_obs = observed[0, idx]

        # Skip if all NaN
        if np.all(np.isnan(y_pred)) or np.isnan(y_obs):
            ax.text(0.5, 0.5, 'No data', ha='center', va='center', transform=ax.transAxes)
            ax.set_xlabel(test_stat_name, fontsize=10, fontweight='bold')
            continue

        # Remove NaN values for plotting
        y_pred_clean = y_pred[~np.isnan(y_pred)]

        if len(y_pred_clean) == 0:
            ax.text(0.5, 0.5, 'No valid data', ha='center', va='center', transform=ax.transAxes)
            ax.set_xlabel(test_stat_name, fontsize=10, fontweight='bold')
            continue

        # Plot histogram of posterior predictive distribution
        ax.hist(y_pred_clean, bins=bins, density=True, alpha=alpha,
               color='steelblue', edgecolor='black', linewidth=0.5,
               label='Posterior predictive')

        # Add KDE for smoother visualization
        from scipy.stats import gaussian_kde
        try:
            kde = gaussian_kde(y_pred_clean)
            x_range = np.linspace(y_pred_clean.min(), y_pred_clean.max(), 200)
            ax.plot(x_range, kde(x_range), 'b-', linewidth=2, alpha=0.8)
        except Exception:
            pass  # Skip KDE if it fails

        # Overlay observed value
        ax.axvline(y_obs, color='red', linestyle='--', linewidth=3,
                  label=f'Observed ({y_obs:.2e})')

        # Compute p-value (two-tailed: fraction of samples more extreme than observed)
        # More extreme = further from median
        median_pred = np.median(y_pred_clean)
        obs_distance = np.abs(y_obs - median_pred)
        pred_distances = np.abs(y_pred_clean - median_pred)
        p_value = np.mean(pred_distances >= obs_distance)

        # Add p-value to title
        ax.set_title(f'p = {p_value:.3f}', fontsize=10, fontweight='bold')
        ax.set_xlabel(test_stat_name, fontsize=9)
        ax.set_ylabel('Density', fontsize=9)
        ax.legend(fontsize=7)
        ax.grid(True, alpha=0.3)

    # Hide unused subplots
    for idx in range(n_test_stats, n_rows * n_cols):
        row = idx // n_cols
        col = idx % n_cols
        axes[row, col].set_visible(False)

    plt.suptitle('Posterior Predictive Checks', fontsize=16, fontweight='bold', y=0.995)
    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"   💾 Saved PPC plot to {save_path}")

    if show:
        plt.show()

    return fig, axes


def plot_posterior_predictive_spaghetti(
    pp_sim_results: Dict,
    species_to_plot: Optional[List[str]] = None,
    figsize: Tuple[int, int] = (16, 10),
    max_cols: int = 2,
    alpha: float = 0.2,
    show_median: bool = True,
    show_credible: bool = True,
    credible_level: float = 0.95,
    show: bool = True,
    save_path: Optional[str] = None
):
    """
    Plot posterior predictive simulations as spaghetti plots.

    For each species of interest:
    - Shows individual trajectories as semi-transparent lines
    - Optionally overlays median trajectory
    - Optionally shows credible interval band

    Args:
        pp_sim_results: Output from generate_posterior_predictive_simulations()
        species_to_plot: Optional list of species names to plot (default: all)
        figsize: Figure size in inches (width, height)
        max_cols: Maximum number of columns in subplot grid
        alpha: Line transparency for individual trajectories
        show_median: If True, overlay median trajectory
        show_credible: If True, show credible interval band
        credible_level: Credible interval level (default: 0.95)
        show: If True, display the plot
        save_path: Optional path to save figure

    Returns:
        fig, axes: Matplotlib figure and axes objects
    """
    time = pp_sim_results['time']
    simulations = pp_sim_results['simulations']
    species_names = pp_sim_results.get('species_names', list(simulations.keys()))

    # Determine which species to plot
    if species_to_plot is None:
        species_to_plot = species_names

    n_species = len(species_to_plot)
    n_cols = min(max_cols, n_species)
    n_rows = int(np.ceil(n_species / n_cols))

    fig, axes = plt.subplots(n_rows, n_cols, figsize=figsize)

    # Ensure axes is 2D
    if n_rows == 1 and n_cols == 1:
        axes = np.array([[axes]])
    elif n_rows == 1:
        axes = axes.reshape(1, -1)
    elif n_cols == 1:
        axes = axes.reshape(-1, 1)

    for idx, species_name in enumerate(species_to_plot):
        row = idx // n_cols
        col = idx % n_cols
        ax = axes[row, col]

        if species_name not in simulations:
            ax.text(0.5, 0.5, f'{species_name}\nNot available',
                   ha='center', va='center', transform=ax.transAxes)
            continue

        trajectories = simulations[species_name]  # (n_samples, n_timepoints)
        n_samples = trajectories.shape[0]

        # Plot individual trajectories
        for i in range(n_samples):
            ax.plot(time, trajectories[i, :], color='steelblue', alpha=alpha, linewidth=1)

        # Plot median trajectory
        if show_median:
            median_traj = np.median(trajectories, axis=0)
            ax.plot(time, median_traj, color='darkblue', linewidth=3,
                   label='Median', zorder=100)

        # Plot credible interval band
        if show_credible:
            lower_percentile = (1 - credible_level) / 2 * 100
            upper_percentile = (1 - (1 - credible_level) / 2) * 100

            lower_bound = np.percentile(trajectories, lower_percentile, axis=0)
            upper_bound = np.percentile(trajectories, upper_percentile, axis=0)

            ax.fill_between(time, lower_bound, upper_bound, color='steelblue',
                           alpha=0.3, label=f'{int(credible_level*100)}% CI')

        ax.set_xlabel('Time (days)', fontsize=10)
        ax.set_ylabel(species_name, fontsize=10, fontweight='bold')
        ax.grid(True, alpha=0.3)

        if show_median or show_credible:
            ax.legend(fontsize=8, loc='best')

        # Use log scale if values span many orders of magnitude
        if trajectories.max() / max(trajectories.min(), 1e-10) > 1000:
            ax.set_yscale('log')

    # Hide unused subplots
    for idx in range(n_species, n_rows * n_cols):
        row = idx // n_cols
        col = idx % n_cols
        axes[row, col].set_visible(False)

    plt.suptitle(f'Posterior Predictive Simulations ({n_samples} samples)',
                fontsize=16, fontweight='bold', y=0.995)
    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"   💾 Saved spaghetti plot to {save_path}")

    if show:
        plt.show()

    return fig, axes
