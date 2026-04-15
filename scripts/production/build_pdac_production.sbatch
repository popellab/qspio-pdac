#!/bin/bash
#SBATCH --job-name=pdac_build
#SBATCH --partition=shared
#SBATCH --time=01:30:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --output=logs/pdac_build_%j.out
#SBATCH --error=logs/pdac_build_%j.err
#
# One-session build: PDAC model → SF_evolve + SF_treat → accelerate → mcc.
# Consumes 1 MATLAB + 1 Compiler seat for the duration (~3-5 min expected).
# Submit from the pdac-build repo root.

set -euo pipefail
mkdir -p logs build
cd "$SLURM_SUBMIT_DIR"

module load matlab/R2024a

t0=$(date +%s)
matlab -nodisplay -nosplash -batch "startup; build_pdac_production"
t1=$(date +%s)
echo "[wall] build complete in $((t1 - t0))s"
ls -lh build/ | head -30
