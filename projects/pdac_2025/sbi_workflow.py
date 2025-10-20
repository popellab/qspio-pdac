#!/usr/bin/env python3
"""
BayesFlow Workflow for PDAC QSP Model

This script implements a BayesFlow-based inference workflow for the PDAC QSP model.
BayesFlow uses amortized neural posterior estimation with summary networks for
handling complex, high-dimensional simulation outputs.

The workflow:
1. Creates combined simulator (generates params + runs QSP simulations)
2. Configures data adapter for neural network input
3. Defines inference neural network
4. Creates BayesFlow workflow
5. Trains on simulated data
6. Samples from posterior conditioned on observations

Usage:
    python projects/pdac_2025/bayesflow_workflow.py
"""

import sys
import time
from pathlib import Path
import numpy as np
import torch
import pandas as pd
import matplotlib.pyplot as plt

from sbi.inference import NPE

# Add project root to path before importing project modules
project_root = Path(__file__).parent.parent.parent
sys.path.insert(0, str(project_root))

from metadata.simulation.qsp_simulator import qsp_simulator, get_observed_data
from metadata.data.assess_normality import assess_normality, plot_normality_diagnostics
from metadata.sbi.posterior_predictive import (
    generate_posterior_predictive_checks,
    generate_posterior_predictive_simulations,
    plot_ppc_histograms,
    plot_posterior_predictive_spaghetti
)
from metadata.sbi.posterior_plots import (
    plot_posterior_marginals,
    plot_posterior_pairs
)

from metadata.priors.load_sbi_priors import load_prior
from metadata.sbi.diagnostics import (
    sbi_recovery,
    sbi_z_score_contraction,
    sbi_calibration_ecdf
)

# Configuration
MODEL_VERSION = 'baseline_pdac'  # Descriptive version name (bump when model changes)
MODEL_DESCRIPTION = 'PDAC baseline: 35 params, 9 observables, no therapy'
PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors.csv'

# PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors_testing.csv'
# PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors_testing_3_params.csv'
# PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors_testing_k_C1_growth_only.csv'
TEST_STATS_CSV = 'projects/pdac_2025/cache/PDAC_baseline_no_treatment_test_statistics_24664d08.csv'
MODEL_SCRIPT = 'immune_oncology_model_PDAC'

# Simulation configuration
NUM_TOTAL_SIMULATIONS = 5000  # Total simulations desired (will reuse from pool if available)
MAX_TASKS = 40  # Maximum number of parallel SLURM array tasks (actual may be less if fewer sims needed)

# Seeds for reproducibility
# NOTE: Parameters are now stored with observables in persistent storage (Parquet files).
# The simulator generates parameters internally and caches them alongside observables,
# ensuring parameter-observable pairing is maintained throughout the entire pipeline.
SIMULATION_SEED = int(time.time()) % (2**31)  # Unique seed per run (for diverse parameter generation on HPC)
CACHE_SAMPLING_SEED = 2025  # Fixed seed for reproducible cache sampling
SPLIT_SEED = 2027  # Fixed seed for reproducible train/val/test splits

# Training configuration
BATCH_SIZE = 32
EPOCHS = 500

BATCHES_PER_EPOCH = int(np.ceil(EPOCHS/BATCH_SIZE))

print(f"🎲 Simulation seed: {SIMULATION_SEED} (unique per run, used for parameter generation)")
print(f"🎲 Cache sampling seed: {CACHE_SAMPLING_SEED} (fixed for reproducible cache sampling)")
print(f"🎲 Split seed: {SPLIT_SEED} (fixed for reproducible train/val/test splits)")

# Load parameter names from priors CSV
priors_df = pd.read_csv(PRIORS_CSV)
param_names = priors_df['name'].tolist()
dist_types = priors_df['distribution'].tolist()
dist_param1 = priors_df['dist_param1'].values  # For lognormal: μ (log mean)
dist_param2 = priors_df['dist_param2'].values  # For lognormal: σ (log std)
num_params = len(param_names)

# Load observable names from test statistics CSV
test_stats_df = pd.read_csv(TEST_STATS_CSV)
observable_names = test_stats_df['test_statistic_id'].tolist()
num_observables = len(observable_names)

# Create QSP simulator
qsp_sim = qsp_simulator(
    test_stats_csv=TEST_STATS_CSV,
    priors_csv=PRIORS_CSV,
    model_script=MODEL_SCRIPT,
    model_version=MODEL_VERSION,
    model_description=MODEL_DESCRIPTION,
    max_tasks=MAX_TASKS,
    seed=SIMULATION_SEED,  # Use unique seed per run for diverse parameter sampling
    cache_sampling_seed=CACHE_SAMPLING_SEED  # Use fixed seed for reproducible cache sampling
)


# ============================================================================
# 1. Helper Functions for Prior Transformation
# ============================================================================
def transform_lognormal_prior_to_normal(lognormal_prior):
    """
    Transform a MultipleIndependent of LogNormal distributions to Normal distributions.

    When parameters are log-transformed, LogNormal(μ, σ) in original space
    becomes Normal(μ, σ) in log space, where μ and σ are the parameters of
    the underlying normal distribution.

    Args:
        lognormal_prior: sbi.utils.BoxUniform or MultipleIndependent with LogNormal distributions

    Returns:
        normal_prior: MultipleIndependent with Normal distributions in log space
    """
    from sbi.utils import MultipleIndependent
    import torch.distributions as dist

    # Extract the base distributions from MultipleIndependent
    if hasattr(lognormal_prior, 'dists'):
        # MultipleIndependent case
        base_dists = lognormal_prior.dists
    else:
        raise ValueError("Prior must be a MultipleIndependent distribution")

    # Transform each LogNormal to Normal
    normal_dists = []
    for d in base_dists:
        if isinstance(d, dist.LogNormal):
            # LogNormal has parameters: loc (μ) and scale (σ)
            # These are the mean and std of the underlying normal
            mu = d.loc
            sigma = d.scale

            # Create Normal distribution with same parameters
            normal_dists.append(dist.Normal(mu, sigma))
        else:
            raise ValueError(f"Expected LogNormal distribution, got {type(d)}")

    # Wrap in MultipleIndependent
    normal_prior = MultipleIndependent(normal_dists)

    return normal_prior


# ============================================================================
# 2. Processed Simulator with Data Splitting and Transformations
# ============================================================================
def compute_quantiles_from_array(data, n_quantiles=1000):
    """
    Compute quantiles for Gaussian copula transformation from 2D array.

    Args:
        data: 2D numpy array of shape (n_samples, n_features)
        n_quantiles: Number of quantiles to compute (default: 1000)

    Returns:
        quantiles: 2D array of shape (n_quantiles, n_features)
    """
    quantile_values = np.linspace(0, 1, n_quantiles)
    quantiles = np.quantile(data, quantile_values, axis=0)
    return quantiles


def transform_to_normal_from_array(data, quantiles, debug=False):
    """
    Transform data to standard normal using Gaussian copula with precomputed quantiles.

    Args:
        data: 2D numpy array of shape (n_samples, n_features)
        quantiles: 2D array of shape (n_quantiles, n_features)
        debug: If True, print debug information

    Returns:
        transformed_data: 2D array with standard normal marginals
    """
    from scipy import stats

    n_samples, n_features = data.shape
    n_quantiles = quantiles.shape[0]

    transformed = np.zeros_like(data)

    for i in range(n_features):
        # Compute empirical CDF values using precomputed quantiles
        # For each data point, find where it falls in the quantile array
        u = np.searchsorted(quantiles[:, i], data[:, i]) / n_quantiles

        if debug and i == 0:  # Debug first feature only
            print(f"     DEBUG feature 0:")
            print(f"       data range: [{data[:, i].min():.4f}, {data[:, i].max():.4f}]")
            print(f"       quantiles range: [{quantiles[:, i].min():.4f}, {quantiles[:, i].max():.4f}]")
            print(f"       u range before clip: [{u.min():.6f}, {u.max():.6f}]")
            print(f"       u unique values: {len(np.unique(u))}")

        # Clip to avoid infinities at boundaries
        u = np.clip(u, 1e-10, 1 - 1e-10)

        # Transform to standard normal using inverse CDF
        transformed[:, i] = stats.norm.ppf(u)

    return transformed


def processed_simulator(num_simulations, test_fraction=0.1, split_seed=2027):
    """
    Generate simulations, split data, and apply all transformations for SBI.

    This function:
    1. Generates parameters and runs QSP simulations (returns theta, x as 2D arrays)
    2. Splits data into train/test sets
    3. Computes Gaussian copula quantiles from training observables only
    4. Transforms observables to standard normal (prevents data leakage)
    5. Log-transforms parameters
    6. Converts to float32 torch tensors

    Args:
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
    theta, x = qsp_sim(num_simulations)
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

# ============================================================================
# 2. Generate Processed Data (with splitting and all transformations)
# ============================================================================
theta_train, x_train, theta_test, x_test, obs_quantiles = processed_simulator(
    num_simulations=NUM_TOTAL_SIMULATIONS,
    test_fraction=0.1,
    split_seed=SPLIT_SEED
)

# ============================================================================
# 2b. Check Normality of Processed Data
# ============================================================================
def plot_processed_data_normality(theta, x, param_names, observable_names, max_params=12):
    """
    Plot distributions of processed data to check normality.

    Args:
        theta: Parameters tensor (log-transformed)
        x: Observables tensor (Gaussian copula transformed)
        param_names: List of parameter names
        observable_names: List of observable names
        max_params: Maximum number of parameters to plot (default: 12)
    """
    from scipy import stats

    # Convert to numpy if tensors
    if torch.is_tensor(theta):
        theta = theta.detach().cpu().numpy()
    if torch.is_tensor(x):
        x = x.detach().cpu().numpy()

    n_params_to_plot = min(max_params, len(param_names))
    n_obs = len(observable_names)

    # Create figure with two sections: parameters and observables
    fig = plt.figure(figsize=(20, 4 + 3*n_params_to_plot//4 + 3*n_obs//4))

    # Plot parameters (log-transformed)
    print(f"\n📊 Plotting distributions for {n_params_to_plot} parameters (log-transformed)...")
    for i in range(n_params_to_plot):
        ax = plt.subplot(n_params_to_plot//4 + 1, 4, i + 1)

        # Histogram with normal overlay
        data = theta[:, i]
        ax.hist(data, bins=50, density=True, alpha=0.7, edgecolor='black')

        # Overlay normal distribution
        mu, sigma = data.mean(), data.std()
        x_range = np.linspace(data.min(), data.max(), 100)
        ax.plot(x_range, stats.norm.pdf(x_range, mu, sigma), 'r-', lw=2, label='Normal fit')

        ax.set_title(f'{param_names[i]}\n(log scale)', fontsize=9)
        ax.set_xlabel('Value')
        ax.set_ylabel('Density')
        ax.legend(fontsize=7)
        ax.grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig('projects/pdac_2025/figures/processed_params_normality.png', dpi=150, bbox_inches='tight')
    print(f"   ✓ Saved to projects/pdac_2025/figures/processed_params_normality.png")
    plt.show()

    # Plot observables (Gaussian copula transformed - should be standard normal)
    fig = plt.figure(figsize=(16, 3*n_obs//3))
    print(f"\n📊 Plotting distributions for {n_obs} observables (Gaussian copula transformed)...")

    for i in range(n_obs):
        ax = plt.subplot((n_obs + 2)//3, 3, i + 1)

        # Histogram with standard normal overlay
        data = x[:, i]
        ax.hist(data, bins=50, density=True, alpha=0.7, edgecolor='black')

        # Overlay standard normal distribution
        x_range = np.linspace(data.min(), data.max(), 100)
        ax.plot(x_range, stats.norm.pdf(x_range, 0, 1), 'r-', lw=2, label='N(0,1)')

        # Add mean/std text
        mu, sigma = data.mean(), data.std()
        ax.text(0.02, 0.98, f'μ={mu:.2f}\nσ={sigma:.2f}',
                transform=ax.transAxes, va='top', fontsize=8,
                bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

        ax.set_title(f'{observable_names[i]}', fontsize=9)
        ax.set_xlabel('Value')
        ax.set_ylabel('Density')
        ax.legend(fontsize=7)
        ax.grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig('projects/pdac_2025/figures/processed_observables_normality.png', dpi=150, bbox_inches='tight')
    print(f"   ✓ Saved to projects/pdac_2025/figures/processed_observables_normality.png")
    plt.show()


print("\n" + "="*80)
print("CHECKING NORMALITY OF PROCESSED DATA")
print("="*80)

plot_processed_data_normality(
    theta_train,
    x_train,
    param_names,
    observable_names,
    max_params=12
)

# ============================================================================
# 3. Set up SBI inference
# ============================================================================
print("\n" + "="*80)
print("SETTING UP SBI INFERENCE")
print("="*80)

# Load the prior (in original LogNormal space)
print("\n📊 Loading prior distributions...")
prior_lognormal = load_prior(PRIORS_CSV)
print(f"   Original prior (LogNormal space): {prior_lognormal}")

# Transform prior to Normal space (for log-transformed parameters)
print("\n🔄 Transforming prior from LogNormal to Normal (for log-space)...")
prior_normal = transform_lognormal_prior_to_normal(prior_lognormal)
print(f"   Transformed prior (Normal space): {prior_normal}")

print("\n✓ Data is preprocessed and ready for SBI:")
print(f"   - theta_train: {theta_train.shape}, x_train: {x_train.shape}")
print(f"   - theta_test: {theta_test.shape}, x_test: {x_test.shape}")
print(f"   - Prior: Transformed to Normal space for log-transformed parameters")

# ============================================================================
# 4. Define Neural Networks
# ============================================================================

# Summary network: extracts informative features from observables
# Helps when observables are low-dimensional relative to parameters
# summary_net = bf.networks.DenseSummary(
#     dense_kwargs={"units": [128, 128, 64], "activation": "relu"},
#     output_dim=32  # Compress to 32 summary features
# )
inference = NPE(prior=prior_normal)

inference = inference.append_simulations(theta_train, x_train)
estimator = inference.train()

posterior = inference.build_posterior()
print(f"   Posterior: {posterior}")

# ============================================================================
# 4. Sample from Posterior and Run Diagnostics
# ============================================================================
print("\n" + "="*80)
print("POSTERIOR SAMPLING AND DIAGNOSTICS")
print("="*80)

print(f"\n🔮 Sampling from posterior (100 samples per test observation)...")
samples = posterior.sample_batched((100,), x=x_test)
print(f"   Samples shape: {samples.shape}")

# Recovery plot
print(f"\n📊 Creating recovery plot...")
fig_recovery, axes_recovery = sbi_recovery(samples, theta_test, param_names)
fig_recovery.savefig('projects/pdac_2025/figures/sbi_recovery.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/sbi_recovery.png")
plt.show()

# Z-score contraction plot
print(f"\n📊 Creating z-score contraction plot...")
fig_zscore, axes_zscore, z_scores, contractions = sbi_z_score_contraction(
    samples, theta_test, prior_normal, param_names
)
fig_zscore.savefig('projects/pdac_2025/figures/sbi_z_score_contraction.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/sbi_z_score_contraction.png")
plt.show()

# Calibration ECDF plot
print(f"\n📊 Creating calibration ECDF plot...")
fig_calib, axes_calib, ranks = sbi_calibration_ecdf(
    samples, theta_test, param_names, difference=True
)
fig_calib.savefig('projects/pdac_2025/figures/sbi_calibration_ecdf.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/sbi_calibration_ecdf.png")
plt.show()

print("\n✓ Diagnostics complete")

# ============================================================================
# 5. Load Observed Data and Sample from Posterior
# ============================================================================
# CRITICAL: Keep both original and transformed versions
# - Original space: For PPCs (comparing model outputs to observed data)
# - Transformed space: For posterior sampling (conditioning on transformed data)

print("\n" + "="*80)
print("LOADING OBSERVED DATA AND SAMPLING POSTERIOR")
print("="*80)

# Get observed data in ORIGINAL space
obs_original = get_observed_data(test_stats_csv=TEST_STATS_CSV)
print(f"\n📊 Observed data (original space): {len(obs_original)} test statistics")

# Extract observable values as numpy array
# Handle both dict and DataFrame cases
if isinstance(obs_original, dict):
    obs_values = np.array([np.squeeze(obs_original[name]) for name in observable_names])
else:
    # Assume DataFrame or similar
    obs_values = obs_original[observable_names].values.flatten()

print(f"   obs_values shape: {obs_values.shape}, values: {obs_values}")

# Transform observed data for posterior sampling (TRANSFORMED space)
print(f"\n🔄 Transforming observed data to log/copula space...")
obs_transformed = transform_to_normal_from_array(obs_values[np.newaxis, :], obs_quantiles)
print(f"   obs_transformed shape before indexing: {obs_transformed.shape}")
obs_transformed = obs_transformed[0]
obs_transformed_tensor = torch.tensor(obs_transformed, dtype=torch.float32).unsqueeze(0)  # Shape: (1, n_obs)
print(f"   ✓ Transformed shape: {obs_transformed_tensor.shape}")

# Sample from posterior using TRANSFORMED data (correct conditioning)
print(f"\n🔮 Sampling from posterior conditioned on observed data...")
post_samples = posterior.sample((1000,), x=obs_transformed_tensor)  # Shape: (1000, n_params)
print(f"   ✓ Sampled {post_samples.shape[0]} posterior samples")

# Convert to dict format for plotting functions
# Note: These samples are in LOG space, need to exponentiate for original parameter space
post_samples_exp = torch.exp(post_samples).detach().cpu().numpy()
post_samples_dict = {param_names[i]: post_samples_exp[:, i] for i in range(len(param_names))}

# Plot posterior marginals
print("\n📊 Plotting posterior marginal distributions...")
fig_post, axes_post = plot_posterior_marginals(
    post_samples_dict,
    log_scale=False,
    priors_csv=PRIORS_CSV,
    credible_intervals=[0.95],
    figsize=(16, 12)
)
fig_post.savefig('projects/pdac_2025/figures/posterior_marginals.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/posterior_marginals.png")
plt.show()

# Plot posterior pairs for subset of parameters
print("\n📊 Creating pairs plot for selected parameters...")
selected_params = param_names[:6]  # Select first 6 parameters
fig_pairs, axes_pairs = plot_posterior_pairs(
    post_samples_dict,
    param_names_subset=selected_params,
    all_param_names=param_names,  # Needed for combined format
    priors_csv=PRIORS_CSV,
    log_scale=False,
    credible_intervals=[0.95],
    contour_levels=[0.68, 0.95]
)
fig_pairs.savefig('projects/pdac_2025/figures/posterior_pairs.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/posterior_pairs.png")
plt.show()

# ============================================================================
# Posterior Predictive Checks (PPCs)
# ============================================================================
print("\n" + "="*80)
print("POSTERIOR PREDICTIVE CHECKS")
print("="*80)

# Generate posterior predictive samples and compute test statistics
# IMPORTANT: Pass ORIGINAL space data for proper comparison
# Use subset of posterior samples for faster PPCs
print(f"\n🔮 Generating posterior predictive simulations (using 200 samples)...")
post_samples_dict_subset = {k: v[:200] for k, v in post_samples_dict.items()}
ppc_results = generate_posterior_predictive_checks(
    posterior_samples=post_samples_dict_subset,  # Dict format, in original parameter space
    observed_data=obs_original,  # Use ORIGINAL space for comparison
    qsp_simulator=qsp_sim
)

# Visualize PPCs as histograms
print("\n📊 Plotting posterior predictive check histograms...")
fig_ppc, axes_ppc = plot_ppc_histograms(
    ppc_results,
    figsize=(16, 12),
    max_cols=3,
    bins=30,
    clip_outliers=True,
    outlier_percentiles=(5, 95),  # Clip to 5th-95th percentile (adjust for skewed data)
    show=False,  # Don't show immediately, save first
    save_path='projects/pdac_2025/figures/posterior_predictive_checks.png'
)
plt.show()

# ============================================================================
# Posterior Predictive Simulations (Full Time Series)
# ============================================================================
print("\n" + "="*80)
print("POSTERIOR PREDICTIVE SIMULATIONS")
print("="*80)

# Generate full posterior predictive simulations
# Define species of interest for spaghetti plots
species_of_interest = [
    'V_T_C1',      # Tumor cancer cells
    'V_T_CD8',     # CD8+ T cells in tumor
    'V_T_Treg',    # Regulatory T cells in tumor
    'V_T_MDSC',    # MDSCs in tumor
    'V_T_Mac_M1',  # M1 macrophages in tumor
    'V_T_Mac_M2',  # M2 macrophages in tumor
]

# Reuse posterior samples from PPCs (or take subset if you want fewer)
# For full time series, you might want fewer samples since data can be large
n_full_sims = 50  # Adjust as needed (we have 1000 from post_samples)
print(f"\n🔮 Using {n_full_sims} posterior samples for full simulations...")

# Subset the existing posterior samples
post_samples_dict_fullsims = {k: v[:n_full_sims] for k, v in post_samples_dict.items()}

pp_sim_results = generate_posterior_predictive_simulations(
    posterior_samples=post_samples_dict_fullsims,  # Subset of posterior samples
    observed_data=obs_original,  # For cache hash only
    qsp_simulator=qsp_sim,
    species_of_interest=species_of_interest
)

# Visualize as spaghetti plots
print("\n📊 Plotting posterior predictive trajectories (spaghetti plots)...")
fig_spaghetti, axes_spaghetti = plot_posterior_predictive_spaghetti(
    pp_sim_results,
    species_to_plot=species_of_interest,
    figsize=(16, 10),
    max_cols=2,
    alpha=0.2,
    show_median=True,
    show_credible=True,
    credible_level=0.95,
    show=False,
    save_path='projects/pdac_2025/figures/posterior_predictive_spaghetti.png'
)
plt.show()

print("\n" + "="*80)
print("BAYESFLOW WORKFLOW COMPLETE")
print("="*80)

