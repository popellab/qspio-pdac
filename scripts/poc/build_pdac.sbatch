#!/bin/bash
#SBATCH --job-name=pdac_poc_build
#SBATCH --partition=shared
#SBATCH --time=01:30:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --output=logs/pdac_poc_build_%j.out
#SBATCH --error=logs/pdac_poc_build_%j.err
#
# Build the PDAC SimFunction + mcc-package in one MATLAB session.
# Budget generously — accelerate on the full model may be several minutes.
# Submit from the pdac-build repo root so the startup.m path setup works.

set -euo pipefail
mkdir -p logs build
cd "$SLURM_SUBMIT_DIR"

module load matlab/R2024a

t0=$(date +%s)
matlab -nodisplay -nosplash -batch "startup; build_pdac_deployed"
t1=$(date +%s)
echo "[wall] build+mcc complete in $((t1 - t0))s"
ls -lh build/ | head -30
