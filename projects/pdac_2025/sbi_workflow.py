#!/usr/bin/env python3
"""
SBI Workflow for PDAC QSP Model

This script implements a simulation-based inference workflow using sequential
neural posterior estimation with restriction estimators for the PDAC QSP model.

The workflow:
1. Loads prior distributions from CSV
2. Creates a QSP simulator interface to MATLAB model
3. Runs sequential rounds of:
   - Sampling from proposal distribution
   - Running QSP simulations
   - Training restriction estimator
   - Restricting prior for next round
4. Trains final neural posterior estimator
5. Builds posterior for inference

Usage:
    python projects/pdac_2025/sbi_workflow.py
"""

import sys
from pathlib import Path
import torch
import numpy as np

# Add project root to path before importing project modules
project_root = Path(__file__).parent.parent.parent
sys.path.insert(0, str(project_root))

# Now import project modules
from sbi.inference import NPE
from sbi.utils import RestrictionEstimator
from sbi.analysis import plot_summary, pairplot
from metadata.load_sbi_priors import load_prior
from metadata.qsp_simulator import qsp_simulator, get_observed_data

# Configuration
PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors.csv'
TEST_STATS_CSV = 'projects/pdac_2025/cache/PDAC_baseline_no_treatment_test_statistics_24664d08.csv'
MODEL_SCRIPT = 'immune_oncology_model_PDAC'
NUM_ROUNDS = 3
SIMULATIONS_PER_ROUND = 100
LOCAL_DEBUG = False  # Set to False to run on HPC
JOBS_PER_CHUNK = 20  # Number of jobs per HPC array task
SEED = 2025

# Set random seeds for reproducibility (controls prior sampling)
torch.manual_seed(SEED)
np.random.seed(SEED)

# Load prior distributions and create simulator
prior = load_prior(PRIORS_CSV)
simulator = qsp_simulator(
    test_stats_csv=TEST_STATS_CSV,
    priors_csv=PRIORS_CSV,
    model_script=MODEL_SCRIPT,
    local_debug=LOCAL_DEBUG,
    jobs_per_chunk=JOBS_PER_CHUNK,
    seed=SEED
)

# theta = prior.sample((3,))
# x = simulator(theta)

# Initialize sequential restriction estimator
restriction_estimator = RestrictionEstimator(prior=prior)
proposals = [prior]

# Sequential rounds
for r in range(NUM_ROUNDS):
    print(f"Round {r+1}/{NUM_ROUNDS}: Generating {SIMULATIONS_PER_ROUND} simulations...")
    proposal = proposals[-1]
    theta = proposal.sample((SIMULATIONS_PER_ROUND,))
    x = simulator(theta)
    restriction_estimator.append_simulations(theta, x)

    if r < NUM_ROUNDS - 1:
        print("  Training restriction classifier...")
        classifier = restriction_estimator.train()
        restricted_prior = restriction_estimator.restrict_prior()
        proposals.append(restricted_prior)

# Train final posterior
print("\nTraining neural posterior estimator...")
all_theta, all_x, _ = restriction_estimator.get_simulations()
inference = NPE(prior=prior)
density_estimator = inference.append_simulations(all_theta, all_x).train()
posterior = inference.build_posterior()

# Extract observed data from test statistics CSV
x_o = get_observed_data(TEST_STATS_CSV)
print(f"\nObserved data (x_o): {x_o.shape}")

# Set default x for posterior (can also pass x= to sample())
posterior.set_default_x(x_o)

_ = plot_summary(
    inference,
    tags=["training_loss", "validation_loss"],
    figsize=(10, 2),
)

# Sample from posterior conditioned on observed data
posterior_samples = posterior.sample((1000,))

_ = pairplot(
    posterior_samples,
    limits=[[-3, 3] * 3],
    figsize=(5, 5),
    subset=[0, 2],
    diag=["hist", None],
    upper=["scatter", "contour"],
)
