#!/usr/bin/env python3
"""
Generate QSP simulation data for spider plot visualization.

This script:
1. Generates 100 virtual patient parameter sets from priors
2. Submits batch jobs to HPC cluster to run GVAX + Cyclophosphamide simulations
3. Saves full simulation trajectories (Parquet format)
4. Downloads and extracts tumor volume data for spider plotting

Usage:
    python projects/pdac_2025/generate_spider_plot_data.py
"""

import sys
import time
import numpy as np
import pandas as pd
from pathlib import Path

# Add project root to path
project_root = Path(__file__).parent.parent.parent
sys.path.insert(0, str(project_root))

from metadata.batch.hpc_job_manager import HPCJobManager
from metadata.priors.load_sbi_priors import load_prior

# ============================================================================
# Configuration
# ============================================================================

# Model and scenario
MODEL_SCRIPT = 'immune_oncology_model_PDAC'
MODEL_VERSION = 'gvax_cy_spider'
PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors.csv'

# Use scenario-based test statistics (GVAX + Cy therapy)
# We need to create a simple test stats CSV that just marks the scenario
TEST_STATS_CSV = 'projects/pdac_2025/cache/gvax_cy_test_stats.csv'

# Simulation parameters
NUM_PATIENTS = 100
SEED = int(time.time()) % (2**31)
JOBS_PER_CHUNK = 10  # 10 simulations per job = 10 jobs total

# Output location
OUTPUT_DIR = Path('projects/pdac_2025/cache/spider_plot_data')
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

print("="*80)
print("QSP SPIDER PLOT DATA GENERATION")
print("="*80)
print(f"Model: {MODEL_SCRIPT}")
print(f"Therapy: GVAX + Cyclophosphamide")
print(f"Virtual patients: {NUM_PATIENTS}")
print(f"Seed: {SEED}")
print(f"Output directory: {OUTPUT_DIR}")
print("="*80)

# ============================================================================
# Step 1: Create test statistics CSV (scenario-based)
# ============================================================================
print("\n[1/5] Creating test statistics CSV for GVAX + Cy scenario...")

# Create a simple test stats CSV that references the scenario
test_stats_content = """test_statistic_id,mean,variance,ci95_lower,ci95_upper,union_ci95_lower,union_ci95_upper,units,n_sources,raw_means,raw_variances,required_species,model_output_code
tumor_volume_baseline,100,1000,10,1000,10,1000,mm^3,1,100,1000,V_T.C1,"function test_statistic = compute_test_statistic(time, V_T_C1)
% Extract baseline tumor volume (t=0)
test_statistic = V_T_C1(1);
end
"
"""

# Write test stats CSV
with open(TEST_STATS_CSV, 'w') as f:
    f.write(test_stats_content)

print(f"   ✓ Created: {TEST_STATS_CSV}")

# Note: The actual therapy regimen is defined in the MATLAB model script
# (immune_oncology_model_PDAC.m) and will be applied during simulation

# ============================================================================
# Step 2: Generate parameter samples from priors
# ============================================================================
print("\n[2/5] Generating parameter samples from priors...")

# Load priors
prior_distribution = load_prior(PRIORS_CSV)
param_names = pd.read_csv(PRIORS_CSV)['name'].tolist()

# Sample parameters
np.random.seed(SEED)
theta_samples = prior_distribution.sample((NUM_PATIENTS,)).numpy()

# Create parameter CSV
params_df = pd.DataFrame(theta_samples, columns=param_names)
params_csv = OUTPUT_DIR / 'params.csv'
params_df.to_csv(params_csv, index=False)

print(f"   ✓ Generated {NUM_PATIENTS} parameter sets")
print(f"   ✓ Parameters: {len(param_names)} (e.g., {', '.join(param_names[:3])}, ...)")
print(f"   ✓ Saved to: {params_csv}")

# ============================================================================
# Step 3: Submit HPC batch job
# ============================================================================
print("\n[3/5] Submitting batch job to HPC...")

# Create HPC job manager
hpc_manager = HPCJobManager(verbose=True)

# Validate SSH connection
print("   Validating SSH connection...")
hpc_manager.validate_ssh_connection()
print("   ✓ SSH connection OK")

# Submit jobs with full simulation saving enabled
print(f"\n   Submitting {NUM_PATIENTS} simulations ({NUM_PATIENTS//JOBS_PER_CHUNK} jobs)...")

job_info = hpc_manager.submit_jobs(
    samples_csv=str(params_csv),
    test_stats_csv=TEST_STATS_CSV,
    model_script=MODEL_SCRIPT,
    num_simulations=NUM_PATIENTS,
    project_name='pdac_2025',
    seed=SEED,
    jobs_per_chunk=JOBS_PER_CHUNK,
    skip_sync=False,
    save_full_simulations=True,  # ← Enable full simulation saving
    simulation_pool_id=None  # Not using simulation pool for this analysis
)

print(f"\n   ✓ Job submitted!")
print(f"   Job IDs: {', '.join(job_info.job_ids)}")
print(f"   Number of tasks: {job_info.n_jobs}")

# Save job info
job_info_file = OUTPUT_DIR / 'job_info.txt'
with open(job_info_file, 'w') as f:
    f.write(f"Job IDs: {', '.join(job_info.job_ids)}\n")
    f.write(f"Number of tasks: {job_info.n_jobs}\n")
    f.write(f"Simulations: {job_info.n_simulations}\n")
    f.write(f"Submission time: {job_info.submission_time}\n")
    f.write(f"State file: {job_info.state_file}\n")

print(f"   ✓ Job info saved to: {job_info_file}")

# ============================================================================
# Step 4: Wait for job completion
# ============================================================================
print("\n[4/5] Waiting for HPC job to complete...")
print("   Monitor job status with:")
print(f"      ssh hpc 'squeue -j {job_info.job_ids[0]}'")
print("   Check logs with:")
print(f"      ssh hpc 'tail -f ~/qsp-simulations/qspio-pdac/projects/pdac_2025/batch_jobs/logs/qsp_batch_{job_info.job_ids[0]}_*.out'")
print("\n   ⏳ Waiting for completion (checking every 30 seconds)...")

# Poll for completion
max_wait_time = 3600  # 1 hour max
poll_interval = 30  # Check every 30 seconds
elapsed = 0

while elapsed < max_wait_time:
    time.sleep(poll_interval)
    elapsed += poll_interval

    # Check job status
    check_cmd = f"squeue -j {job_info.job_ids[0]} | grep {job_info.job_ids[0]} | wc -l"
    status, output = hpc_manager._ssh_exec(check_cmd, timeout=10)

    n_running = int(output.strip()) if output.strip().isdigit() else 0

    if n_running == 0:
        print(f"   ✓ Job completed after {elapsed/60:.1f} minutes")
        break
    else:
        print(f"   ... {n_running} tasks still running ({elapsed/60:.1f} min elapsed)")

if elapsed >= max_wait_time:
    print(f"   ⚠ Timeout after {max_wait_time/60:.0f} minutes")
    print("   Job may still be running. Check manually:")
    print(f"      ssh hpc 'squeue -j {job_info.job_ids[0]}'")
    sys.exit(1)

# ============================================================================
# Step 5: Download results
# ============================================================================
print("\n[5/5] Downloading simulation results from HPC...")

# Get the simulation pool path (results are saved there)
# Construct pool path from configuration hash
import hashlib

# Compute config hash (similar to simulation pool logic)
priors_df = pd.read_csv(PRIORS_CSV)
priors_content = priors_df.to_csv(index=False)

test_stats_df = pd.read_csv(TEST_STATS_CSV)
test_stats_content = test_stats_df.to_csv(index=False)

# Simple hash of configuration
config_string = f"{MODEL_VERSION}_{priors_content}_{test_stats_content}_{MODEL_SCRIPT}"
config_hash = hashlib.md5(config_string.encode()).hexdigest()[:8]

pool_name = f"{MODEL_VERSION}_{config_hash}"
pool_path = f"{hpc_manager.config.simulation_pool_path}/{pool_name}"

print(f"   Pool path: {pool_path}")

# Download most recent Parquet batch
parquet_files = hpc_manager.download_latest_parquet_batch(
    pool_path=pool_path,
    local_dest=OUTPUT_DIR,
    n_files=1  # Just download the most recent batch
)

print(f"   ✓ Downloaded {len(parquet_files)} Parquet file(s)")

# Parse Parquet to extract tumor volume
parquet_file = parquet_files[0]
print(f"\n   Parsing simulations from: {parquet_file.name}")

sim_data = hpc_manager.parse_parquet_simulations(
    parquet_file=parquet_file,
    species_of_interest=['V_T.C1'],  # Only extract tumor volume
    max_simulations=NUM_PATIENTS
)

print(f"   ✓ Extracted {sim_data['n_simulations']} successful simulations")
print(f"   ✓ Time points: {len(sim_data['time'])} ({sim_data['time'][0]:.0f} to {sim_data['time'][-1]:.0f} days)")

# ============================================================================
# Step 6: Export data for R spider plot
# ============================================================================
print("\n[6/6] Exporting data for spider plot...")

# Extract tumor volume trajectories
time = sim_data['time']
tumor_volumes = sim_data['simulations']['V_T.C1']  # Shape: (n_sims, n_timepoints)

# Create long-format DataFrame for R plotting
spider_data = []

for sim_idx in range(sim_data['n_simulations']):
    patient_id = f"VP{sim_idx+1:03d}"
    volumes = tumor_volumes[sim_idx, :]
    baseline = volumes[0]

    # Compute percent change from baseline
    percent_change = 100 * (volumes - baseline) / baseline

    # Compute RECIST category
    best_response = np.min(percent_change)
    worst_response = np.max(percent_change)

    if best_response <= -30:
        recist = "PR"
    elif worst_response >= 20:
        recist = "PD"
    else:
        recist = "SD"

    # Add all timepoints
    for t_idx, t in enumerate(time):
        spider_data.append({
            'Patient_ID': patient_id,
            'Time_Days': t,
            'Tumor_Volume_mm3': volumes[t_idx],
            'Percent_Change': percent_change[t_idx],
            'RECIST_Category': recist,
            'Baseline_Volume': baseline
        })

spider_df = pd.DataFrame(spider_data)

# Save to CSV
spider_csv = OUTPUT_DIR / 'spider_plot_data.csv'
spider_df.to_csv(spider_csv, index=False)

print(f"   ✓ Spider plot data saved: {spider_csv}")
print(f"   ✓ Total data points: {len(spider_df):,}")

# Print summary
print("\n" + "="*80)
print("SUMMARY")
print("="*80)

recist_summary = spider_df.groupby('Patient_ID')['RECIST_Category'].first().value_counts()
print(f"\nRESIST Response Distribution:")
for category, count in recist_summary.items():
    pct = 100 * count / NUM_PATIENTS
    print(f"   {category}: {count} patients ({pct:.1f}%)")

print(f"\nOutput files:")
print(f"   Parameters: {params_csv}")
print(f"   Spider data: {spider_csv}")
print(f"   Parquet: {parquet_file}")

print("\n✅ Data generation complete!")
print("\nNext steps:")
print("   1. Create R script to visualize spider plot from spider_plot_data.csv")
print("   2. Compare with existing synthetic plot")
print("="*80)