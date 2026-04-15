#!/bin/bash
#SBATCH --job-name=parfor_proto
#SBATCH --partition=shared
#SBATCH --time=00:45:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=120G
#SBATCH --output=logs/parfor_proto_%j.out
#SBATCH --error=logs/parfor_proto_%j.err

set -euo pipefail

mkdir -p logs
cd "$SLURM_SUBMIT_DIR"

module load matlab/R2024a

# Scaling test: 120 patients, 20 parfor workers (cpus-per-task=24 leaves
# 4 cores for MATLAB master + system). Amortizes parfor overhead better
# than the 12-patient shakedown.
# Production-like: 48 patients, 20 workers, WITH evolve_to_diagnosis init
# (mimics baseline_no_treatment scenario cost).
matlab -nodisplay -nosplash -batch "addpath('scripts'); test_parfor_prototype(48, 20, true)"