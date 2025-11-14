#!/usr/bin/env python3
"""
Multi-Scenario SBI Workflow

This script demonstrates how to use the refactored QSPSimulator with scenario support
to perform joint parameter inference across multiple therapy protocols.

Usage:
    # Import and use interactively
    from projects.pdac_2025.multi_scenario_sbi_workflow import *

    # Or run sections directly
    python projects/pdac_2025/multi_scenario_sbi_workflow.py
"""

import sys
from pathlib import Path
import numpy as np

# Add project root to path
project_root = Path(__file__).parent.parent.parent
sys.path.insert(0, str(project_root))

from metadata.simulation.qsp_simulator import QSPSimulator
from metadata.simulation.simulation_pool import SimulationPoolManager

# ============================================================================
# Configuration
# ============================================================================

MODEL_VERSION = 'pdac_multi_scenario_v1'
MODEL_DESCRIPTION = 'PDAC multi-scenario: baseline observables, multiple therapies'
PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors.csv'
TEST_STATS_CSV = 'projects/pdac_2025/cache/PDAC_baseline_no_treatment_test_statistics_24664d08.csv'
MODEL_SCRIPT = 'immune_oncology_model_PDAC'
CACHE_DIR = 'projects/pdac_2025/cache/sbi_simulations'

# Scenarios to evaluate
SCENARIOS = ['control', 'gvax', 'gvax_anti_pd1']
NUM_SIMULATIONS_PER_SCENARIO = 1000

# Seeds
SEED = 2025
CACHE_SAMPLING_SEED = 2025

# ============================================================================
# Create Simulators
# ============================================================================

# Create simulator for control scenario
sim_control = QSPSimulator(
    test_stats_csv=TEST_STATS_CSV,
    priors_csv=PRIORS_CSV,
    model_script=MODEL_SCRIPT,
    model_version=MODEL_VERSION,
    model_description=MODEL_DESCRIPTION,
    scenario='control',
    cache_dir=CACHE_DIR,
    seed=SEED,
    cache_sampling_seed=CACHE_SAMPLING_SEED,
    max_tasks=10,
    verbose=True
)

# Create simulator for GVAX scenario
sim_gvax = QSPSimulator(
    test_stats_csv=TEST_STATS_CSV,
    priors_csv=PRIORS_CSV,
    model_script=MODEL_SCRIPT,
    model_version=MODEL_VERSION,
    model_description=MODEL_DESCRIPTION,
    scenario='gvax',
    cache_dir=CACHE_DIR,
    seed=SEED,
    cache_sampling_seed=CACHE_SAMPLING_SEED,
    max_tasks=10,
    verbose=True
)

# Create simulator for GVAX + anti-PD1 scenario
sim_gvax_anti_pd1 = QSPSimulator(
    test_stats_csv=TEST_STATS_CSV,
    priors_csv=PRIORS_CSV,
    model_script=MODEL_SCRIPT,
    model_version=MODEL_VERSION,
    model_description=MODEL_DESCRIPTION,
    scenario='gvax_anti_pd1',
    cache_dir=CACHE_DIR,
    seed=SEED,
    cache_sampling_seed=CACHE_SAMPLING_SEED,
    max_tasks=10,
    verbose=True
)

print("Simulators created:")
print(f"  Control: {sim_control}")
print(f"  GVAX: {sim_gvax}")
print(f"  GVAX+anti-PD1: {sim_gvax_anti_pd1}")

# ============================================================================
# Initialize Pool Manager (for inspection/loading)
# ============================================================================

pool = SimulationPoolManager(
    cache_dir=CACHE_DIR,
    model_version=MODEL_VERSION,
    model_description=MODEL_DESCRIPTION,
    priors_csv=PRIORS_CSV,
    test_stats_csv=TEST_STATS_CSV,
    model_script=MODEL_SCRIPT
)

print(f"\nPool initialized: {pool.pool_dir}")

# ============================================================================
# Inspect Pool Status
# ============================================================================

def check_pool_status():
    """Check current pool status for all scenarios."""
    scenarios = pool.list_scenarios()
    print(f"\nScenarios in pool: {scenarios}")

    for scenario in SCENARIOS:
        n_available = pool.get_available_simulations(scenario=scenario)
        status = "✓" if n_available >= NUM_SIMULATIONS_PER_SCENARIO else "✗"
        print(f"  {status} {scenario}: {n_available}/{NUM_SIMULATIONS_PER_SCENARIO} simulations")

    return scenarios

# ============================================================================
# Generate Simulations
# ============================================================================

# Generate simulations for control (uncomment to run)
# print("\n" + "="*80)
# print("Generating Control Simulations")
# print("="*80)
# params_control, obs_control = sim_control(NUM_SIMULATIONS_PER_SCENARIO)
# print(f"Control: {params_control.shape}, {obs_control.shape}")

# Generate simulations for GVAX (uncomment to run)
# print("\n" + "="*80)
# print("Generating GVAX Simulations")
# print("="*80)
# params_gvax, obs_gvax = sim_gvax(NUM_SIMULATIONS_PER_SCENARIO)
# print(f"GVAX: {params_gvax.shape}, {obs_gvax.shape}")

# Generate simulations for GVAX + anti-PD1 (uncomment to run)
# print("\n" + "="*80)
# print("Generating GVAX+anti-PD1 Simulations")
# print("="*80)
# params_combo, obs_combo = sim_gvax_anti_pd1(NUM_SIMULATIONS_PER_SCENARIO)
# print(f"GVAX+anti-PD1: {params_combo.shape}, {obs_combo.shape}")

# ============================================================================
# Load Multi-Scenario Data
# ============================================================================

def load_all_scenarios(n_per_scenario=None):
    """
    Load simulations for all scenarios.

    Args:
        n_per_scenario: Number of simulations to load per scenario (default: NUM_SIMULATIONS_PER_SCENARIO)

    Returns:
        Dictionary mapping scenario -> (params, observables)
    """
    if n_per_scenario is None:
        n_per_scenario = NUM_SIMULATIONS_PER_SCENARIO

    print(f"\nLoading {n_per_scenario} simulations per scenario...")

    multi_scenario_data = pool.load_multi_scenario(
        scenarios=SCENARIOS,
        n_requested=n_per_scenario,
        random_state=np.random.default_rng(CACHE_SAMPLING_SEED)
    )

    for scenario, (params, obs) in multi_scenario_data.items():
        print(f"  {scenario}: params={params.shape}, obs={obs.shape}")

    return multi_scenario_data

# ============================================================================
# Joint Inference Setup
# ============================================================================

def prepare_joint_training_data():
    """
    Prepare training data for joint multi-scenario inference.

    Returns:
        Stacked parameters and observables with scenario labels.
    """
    data = load_all_scenarios()

    # Stack all parameters (same parameters across scenarios)
    all_params = []
    all_obs = []
    scenario_labels = []

    for scenario, (params, obs) in data.items():
        all_params.append(params)
        all_obs.append(obs)
        scenario_labels.extend([scenario] * len(params))

    params_combined = np.vstack(all_params)
    obs_combined = np.vstack(all_obs)

    print(f"\nCombined data:")
    print(f"  Parameters: {params_combined.shape}")
    print(f"  Observables: {obs_combined.shape}")
    print(f"  Scenarios: {len(set(scenario_labels))} unique ({len(scenario_labels)} total)")

    return params_combined, obs_combined, scenario_labels

# ============================================================================
# Interactive Usage
# ============================================================================

print("\n" + "="*80)
print("Multi-Scenario SBI Workflow Ready")
print("="*80)
print("\nAvailable functions:")
print("  check_pool_status()           - Check current pool status")
print("  load_all_scenarios(n)         - Load n simulations per scenario")
print("  prepare_joint_training_data() - Prepare combined training data")
print("\nAvailable simulators:")
print("  sim_control, sim_gvax, sim_gvax_anti_pd1")
print("\nTo generate simulations, uncomment the generation blocks above or call:")
print("  params, obs = sim_control(1000)")
print("\nPool manager:")
print("  pool.get_available_simulations(scenario='gvax')")
print("  pool.list_scenarios()")
print("  pool.get_pool_info()")

# Check initial status
check_pool_status()
