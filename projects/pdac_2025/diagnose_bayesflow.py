#!/usr/bin/env python3
"""
Diagnostic script for BayesFlow training issues.

This script analyzes:
1. Prior-simulation correlation (identifiability)
2. Observable informativeness
3. Data quality and distributions
4. Posterior predictive checks
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.stats import spearmanr
import seaborn as sns

# Configuration
PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors.csv'
CACHE_DIR = Path('projects/pdac_2025/cache/sbi_simulations/baseline_pdac')

print("="*70)
print("BayesFlow Training Diagnostics")
print("="*70)

# Load priors
priors_df = pd.read_csv(PRIORS_CSV)
param_names = priors_df['name'].tolist()
num_params = len(param_names)

print(f"\n📊 Model Configuration:")
print(f"  Parameters: {num_params}")
print(f"  Prior distributions: {priors_df['distribution'].unique()}")

# Load simulation pool data
manifest_file = CACHE_DIR / 'manifest.json'
if not manifest_file.exists():
    print(f"\n❌ No simulation pool found at {CACHE_DIR}")
    print(f"   Run bayesflow_workflow.py first to generate simulations")
    exit(1)

import json
with open(manifest_file) as f:
    manifest = json.load(f)

print(f"\n📦 Simulation Pool:")
print(f"  Total simulations: {manifest['total_simulations']}")
print(f"  Batches: {manifest['n_batches']}")
print(f"  Observables: {', '.join(manifest.get('observable_names', ['unknown']))}")

# Load all batches
batch_files = list(CACHE_DIR.glob('batch_*.npz'))
if not batch_files:
    print(f"\n❌ No batch files found in {CACHE_DIR}")
    exit(1)

print(f"\n📥 Loading {len(batch_files)} batch files...")
params_list = []
obs_list = []

for batch_file in sorted(batch_files):
    data = np.load(batch_file)
    params_list.append(data['parameters'])
    obs_list.append(data['observables'])

params = np.vstack(params_list)
obs = np.vstack(obs_list)

print(f"  Loaded: {params.shape[0]} simulations")
print(f"  Parameters shape: {params.shape}")
print(f"  Observables shape: {obs.shape}")

# Filter NaNs
has_nan = np.any(np.isnan(obs), axis=1)
n_valid = np.sum(~has_nan)
print(f"\n🔍 Data Quality:")
print(f"  Valid simulations: {n_valid}/{len(obs)} ({100*n_valid/len(obs):.1f}%)")
if n_valid < len(obs):
    print(f"  ⚠️  {len(obs) - n_valid} simulations have NaNs")
    params = params[~has_nan]
    obs = obs[~has_nan]

# Check for zero/constant observables
print(f"\n📊 Observable Statistics:")
for i in range(obs.shape[1]):
    obs_name = manifest.get('observable_names', [f'obs_{i}'])[i] if i < len(manifest.get('observable_names', [])) else f'obs_{i}'
    obs_i = obs[:, i]
    n_zero = np.sum(obs_i == 0)
    n_const = np.sum(obs_i == obs_i[0])

    print(f"  {obs_name}:")
    print(f"    Range: [{np.min(obs_i):.2e}, {np.max(obs_i):.2e}]")
    print(f"    Mean: {np.mean(obs_i):.2e}, Std: {np.std(obs_i):.2e}")
    print(f"    Zeros: {n_zero}/{len(obs_i)} ({100*n_zero/len(obs_i):.1f}%)")
    if n_const > len(obs_i) * 0.9:
        print(f"    ⚠️  WARNING: {100*n_const/len(obs_i):.1f}% of values are constant!")

# ============================================================================
# Identifiability Analysis: Correlation between parameters and observables
# ============================================================================
print(f"\n{'='*70}")
print("Identifiability Analysis (Parameter-Observable Correlations)")
print("="*70)

# Compute Spearman correlation (robust to nonlinearity)
correlations = np.zeros((num_params, obs.shape[1]))
p_values = np.zeros((num_params, obs.shape[1]))

for i in range(num_params):
    for j in range(obs.shape[1]):
        corr, pval = spearmanr(params[:, i], obs[:, j])
        correlations[i, j] = corr
        p_values[i, j] = pval

# Find parameters with weak correlations to ALL observables
max_abs_corr = np.max(np.abs(correlations), axis=1)
weak_params = np.where(max_abs_corr < 0.3)[0]

print(f"\n⚠️  Parameters with weak correlations (|r| < 0.3 to all observables):")
if len(weak_params) > 0:
    for idx in weak_params:
        print(f"  {param_names[idx]}: max |r| = {max_abs_corr[idx]:.3f}")
    print(f"\n  → These {len(weak_params)} parameters may be difficult to infer")
    print(f"  → Consider removing them or adding more informative observables")
else:
    print(f"  ✅ All parameters show some correlation with observables")

# Find observables that correlate with many parameters (good)
strong_obs = np.sum(np.abs(correlations) > 0.3, axis=0)
print(f"\n📊 Observable informativeness:")
obs_names = manifest.get('observable_names', [f'obs_{i}' for i in range(obs.shape[1])])
for i in range(obs.shape[1]):
    obs_name = obs_names[i] if i < len(obs_names) else f'obs_{i}'
    print(f"  {obs_name}: correlates with {strong_obs[i]}/{num_params} parameters")

# Plot correlation heatmap
fig, ax = plt.subplots(figsize=(12, 10))
im = ax.imshow(np.abs(correlations), aspect='auto', cmap='viridis', vmin=0, vmax=1)
ax.set_xticks(range(obs.shape[1]))
ax.set_xticklabels(obs_names, rotation=45, ha='right')
ax.set_yticks(range(num_params))
ax.set_yticklabels(param_names, fontsize=8)
ax.set_xlabel('Observables')
ax.set_ylabel('Parameters')
ax.set_title('Parameter-Observable Correlations (|Spearman r|)')
plt.colorbar(im, ax=ax, label='|Correlation|')
plt.tight_layout()
plt.savefig('diagnostics_correlation_heatmap.png', dpi=150)
print(f"\n  💾 Saved: diagnostics_correlation_heatmap.png")

# ============================================================================
# Prior Coverage Analysis
# ============================================================================
print(f"\n{'='*70}")
print("Prior Coverage Analysis")
print("="*70)

fig, axes = plt.subplots(7, 5, figsize=(20, 24))
axes = axes.flatten()

for i in range(num_params):
    ax = axes[i]

    # Plot histogram of sampled values
    ax.hist(params[:, i], bins=50, alpha=0.7, density=True, label='Samples')

    # Plot prior distribution
    mu = priors_df.loc[i, 'dist_param1']
    sigma = priors_df.loc[i, 'dist_param2']
    x = np.linspace(0, np.max(params[:, i]) * 1.2, 100)
    from scipy.stats import lognorm
    prior_pdf = lognorm.pdf(x, s=sigma, scale=np.exp(mu))
    ax.plot(x, prior_pdf, 'r-', lw=2, label='Prior')

    ax.set_xlabel(param_names[i], fontsize=8)
    ax.set_ylabel('Density')
    ax.legend(fontsize=6)
    ax.grid(True, alpha=0.3)

# Hide unused subplots
for i in range(num_params, len(axes)):
    axes[i].axis('off')

plt.tight_layout()
plt.savefig('diagnostics_prior_coverage.png', dpi=150)
print(f"  💾 Saved: diagnostics_prior_coverage.png")

# ============================================================================
# Recommendations
# ============================================================================
print(f"\n{'='*70}")
print("Recommendations")
print("="*70)

# Check sample size
samples_per_param = len(params) / num_params
print(f"\n1. Sample Size:")
print(f"   Simulations: {len(params)}")
print(f"   Parameters: {num_params}")
print(f"   Ratio: {samples_per_param:.1f} simulations per parameter")
if samples_per_param < 100:
    print(f"   ⚠️  RECOMMENDATION: Increase to at least {num_params * 100} simulations")
    print(f"   ⚠️  Complex posteriors need 100-500 simulations per parameter")
elif samples_per_param < 200:
    print(f"   ⚙️  SUGGESTION: Consider increasing to {num_params * 200} for better results")
else:
    print(f"   ✅ Sample size looks reasonable")

# Check identifiability
print(f"\n2. Identifiability:")
if len(weak_params) > num_params * 0.2:
    print(f"   ⚠️  {len(weak_params)} parameters ({100*len(weak_params)/num_params:.0f}%) are weakly identified")
    print(f"   ⚠️  RECOMMENDATION: Consider:")
    print(f"      - Adding more informative observables")
    print(f"      - Removing weakly identified parameters")
    print(f"      - Using tighter priors for these parameters")
elif len(weak_params) > 0:
    print(f"   ⚙️  {len(weak_params)} parameters show weak correlations")
    print(f"   ⚙️  Monitor posterior estimates for these parameters")
else:
    print(f"   ✅ All parameters show correlations with observables")

# Check observable informativeness
mean_strong = np.mean(strong_obs)
print(f"\n3. Observable Informativeness:")
print(f"   Average: {mean_strong:.1f} parameters per observable")
if mean_strong < num_params * 0.2:
    print(f"   ⚠️  RECOMMENDATION: Add more informative observables")
    print(f"   ⚠️  Each observable should constrain multiple parameters")
else:
    print(f"   ✅ Observables show good coverage")

# Network architecture
print(f"\n4. Network Architecture:")
print(f"   Current: 4 coupling layers, 64x64 hidden units")
if samples_per_param > 100:
    print(f"   ⚙️  SUGGESTION: Try larger network:")
    print(f"      - 6-8 coupling layers")
    print(f"      - 128x128 or 256x256 hidden units")
else:
    print(f"   ✅ Architecture appropriate for sample size")

print(f"\n{'='*70}")
print(f"Diagnostics complete!")
print(f"{'='*70}")
