#!/usr/bin/env python3
"""
BayesFlow Workflow for PDAC QSP Model

This script implements a BayesFlow-based inference workflow for the PDAC QSP model.
BayesFlow uses amortized neural posterior estimation with summary networks for
handling complex, high-dimensional simulation outputs.

The workflow:
1. Defines prior distribution as a callable function
2. Wraps QSP simulator for BayesFlow API
3. Configures summary and inference neural networks
4. Creates BayesFlow workflow
5. Trains on simulated data
6. Samples from posterior conditioned on observations

Usage:
    python projects/pdac_2025/bayesflow_workflow.py
"""

# IMPORTANT: Set Keras backend to JAX before any Keras imports
import os
os.environ['KERAS_BACKEND'] = 'jax'

import sys
from pathlib import Path
import numpy as np
import torch
import bayesflow as bf

# Add project root to path before importing project modules
project_root = Path(__file__).parent.parent.parent
sys.path.insert(0, str(project_root))

from metadata.qsp_simulator import qsp_simulator, get_observed_data

# Configuration
PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors.csv'
TEST_STATS_CSV = 'projects/pdac_2025/cache/PDAC_baseline_no_treatment_test_statistics_24664d08.csv'
MODEL_SCRIPT = 'immune_oncology_model_PDAC'
NUM_SIMULATIONS = 1000  # Total simulations for training
LOCAL_DEBUG = False  # Set to False to run on HPC
JOBS_PER_CHUNK = 20  # Number of jobs per HPC array task
SEED = 2025
BATCH_SIZE = 64
EPOCHS = 100

# Set random seeds for reproducibility
torch.manual_seed(SEED)
np.random.seed(SEED)
RNG = np.random.default_rng(SEED)

# Load prior distribution parameters from CSV (same as SBI workflow)
import pandas as pd
priors_df = pd.read_csv(PRIORS_CSV)
param_names = priors_df['name'].tolist()
dist_types = priors_df['distribution'].tolist()
dist_param1 = priors_df['dist_param1'].values  # For lognormal: μ (log mean)
dist_param2 = priors_df['dist_param2'].values  # For lognormal: σ (log std)
num_params = len(param_names)

# Verify all distributions are lognormal (matching SBI workflow)
if not all(d.strip().lower() == 'lognormal' for d in dist_types):
    raise ValueError("BayesFlow workflow currently only supports lognormal distributions")

# Create QSP simulator
qsp_sim = qsp_simulator(
    test_stats_csv=TEST_STATS_CSV,
    priors_csv=PRIORS_CSV,
    model_script=MODEL_SCRIPT,
    local_debug=LOCAL_DEBUG,
    jobs_per_chunk=JOBS_PER_CHUNK,
    seed=SEED
)

print("="*70)
print("BayesFlow Workflow for PDAC QSP Model")
print("="*70)


# ============================================================================
# 1. Define Prior for BayesFlow (using numpy, matching SBI)
# ============================================================================
def prior_fn():
    """
    Prior function for BayesFlow.

    BayesFlow expects a function that returns a dict with parameter samples.
    Samples from independent lognormal distributions (same as SBI workflow).

    For lognormal: sample = exp(μ + σ * standard_normal)
    where μ = dist_param1 (log mean), σ = dist_param2 (log std)
    """
    # Sample from independent lognormal distributions
    theta = np.zeros(num_params)
    for i in range(num_params):
        # numpy.random.lognormal(mean, sigma) samples from lognormal
        # where mean and sigma are the mean and std of the underlying normal
        theta[i] = RNG.lognormal(mean=dist_param1[i], sigma=dist_param2[i])

    # Convert to dict (BayesFlow format)
    prior_dict = {f"param_{i}": val for i, val in enumerate(theta)}

    return prior_dict


# ============================================================================
# 2. Wrap QSP Simulator for BayesFlow
# ============================================================================
def bayesflow_simulator(prior_samples):
    """
    Simulator wrapper for BayesFlow.

    Args:
        prior_samples: Dict with parameter samples from prior_fn()

    Returns:
        Dict with 'sim_data' key containing simulation outputs (test statistics)
        BayesFlow 2.0 convention: use 'sim_data' which will be renamed to 'summary_variables'
    """
    # Extract parameters from dict and convert to tensor
    param_values = [prior_samples[f"param_{i}"] for i in range(len(prior_samples))]
    theta = torch.tensor(param_values, dtype=torch.float32).unsqueeze(0)

    # Run QSP simulation
    x = qsp_sim(theta)

    # Convert to numpy and return as dict
    # Use 'sim_data' as BayesFlow 2.0 convention
    return {"sim_data": x.squeeze().numpy()}


# Create BayesFlow simulator
simulator = bf.make_simulator([prior_fn, bayesflow_simulator])


# ============================================================================
# 3. Configure Data Adapter
# ============================================================================
# Adapter transforms data between simulator output and neural network input
# BayesFlow 2.0 uses specific naming conventions:
# - summary_variables: data to be summarized by summary network
# - inference_variables: parameters to infer
param_keys = [f"param_{i}" for i in range(num_params)]

adapter = (
    bf.adapters.Adapter()
    .convert_dtype("float64", "float32")  # Convert to float32 for neural nets
    .rename("sim_data", "summary_variables")  # BayesFlow 2.0 convention for observables
    .concatenate(param_keys, into="inference_variables")  # Combine all parameters
    .log(["inference_variables", "summary_variables"], p1=True)  # Log transform with +1 offset
)


# ============================================================================
# 4. Define Neural Networks
# ============================================================================
# Summary network: processes simulation outputs (observables)
# For QSP test statistics, we can use a simple MLP
summary_net = bf.networks.DeepSet(
    summary_dim=32,  # Dimension of summary statistics
    num_dense_s1=2,  # Layers in set encoder
    num_dense_s2=2,  # Layers after pooling
)

# Inference network: learns posterior p(theta|x)
# Using coupling flow (normalizing flow)
inference_net = bf.networks.CouplingFlow(
    num_params=num_params,  # Number of parameters to infer
    num_coupling_layers=6,
    coupling_design="affine",
    permutation="learnable"
)


# ============================================================================
# 5. Create BayesFlow Workflow
# ============================================================================
workflow = bf.BasicWorkflow(
    simulator=simulator,
    adapter=adapter,
    inference_network=inference_net,
    summary_network=summary_net
)

print(f"\nWorkflow created:")
print(f"  Parameters: {num_params}")
print(f"  Summary network: DeepSet (dim={32})")
print(f"  Inference network: CouplingFlow ({6} layers)")
print(f"  Adapter: log transform enabled")


# ============================================================================
# 6. Train Workflow
# ============================================================================
print(f"\n{'='*70}")
print(f"Training Phase")
print(f"{'='*70}")
print(f"  Generating {NUM_SIMULATIONS} training simulations...")

# Generate training data
training_data = workflow.simulate(NUM_SIMULATIONS)

print(f"  Training for {EPOCHS} epochs (batch size: {BATCH_SIZE})...")

# Train the workflow
history = workflow.fit_offline(
    data=training_data,
    epochs=EPOCHS,
    batch_size=BATCH_SIZE,
    validation_split=0.1,
    verbose=1
)

print(f"\n  ✅ Training complete!")


# ============================================================================
# 7. Generate Posterior Samples
# ============================================================================
print(f"\n{'='*70}")
print(f"Posterior Sampling")
print(f"{'='*70}")

# Extract observed data
x_o = get_observed_data(TEST_STATS_CSV)
print(f"  Observed data (x_o): {x_o.shape}")

# Prepare conditions for BayesFlow
# BayesFlow 2.0: use 'summary_variables' key (matching adapter output)
conditions = {"summary_variables": x_o.numpy()[None, :]}  # Add batch dimension

# Sample from posterior
print(f"  Sampling from posterior (1000 samples)...")
posterior_samples_dict = workflow.sample(
    conditions=conditions,
    num_samples=1000
)

# Extract parameter samples
posterior_samples = np.stack([
    posterior_samples_dict[f"param_{i}"]
    for i in range(num_params)
], axis=-1)

print(f"  ✅ Generated {posterior_samples.shape[0]} posterior samples")
print(f"  Sample shape: {posterior_samples.shape}")


# ============================================================================
# 8. Visualization
# ============================================================================
print(f"\n{'='*70}")
print(f"Visualization")
print(f"{'='*70}")

import matplotlib.pyplot as plt

# Plot training loss
fig, ax = plt.subplots(1, 1, figsize=(10, 4))
ax.plot(history.history['loss'], label='Training Loss')
if 'val_loss' in history.history:
    ax.plot(history.history['val_loss'], label='Validation Loss')
ax.set_xlabel('Epoch')
ax.set_ylabel('Loss')
ax.set_title('BayesFlow Training Loss')
ax.legend()
ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('bayesflow_training_loss.png', dpi=150)
print(f"  ✅ Saved training loss plot: bayesflow_training_loss.png")

# Plot posterior samples (pairplot for first 4 parameters)
try:
    from sbi.analysis import pairplot

    # Convert to torch tensor for pairplot
    samples_torch = torch.tensor(posterior_samples[:, :4], dtype=torch.float32)

    _ = pairplot(
        samples_torch,
        figsize=(8, 8),
        diag=["hist"],
        upper=["scatter", "contour"],
    )
    plt.savefig('bayesflow_posterior_pairplot.png', dpi=150)
    print(f"  ✅ Saved posterior pairplot: bayesflow_posterior_pairplot.png")
except Exception as e:
    print(f"  ⚠️  Could not create pairplot: {e}")

print(f"\n{'='*70}")
print(f"BayesFlow workflow complete!")
print(f"{'='*70}")
