#!/bin/bash
#SBATCH --job-name=pdac_probe
#SBATCH --partition=shared
#SBATCH --time=00:20:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=logs/pdac_probe_%j.out
#SBATCH --error=logs/pdac_probe_%j.err

set -euo pipefail
mkdir -p logs
cd "$SLURM_SUBMIT_DIR"

module load matlab/R2024a
matlab -nodisplay -nosplash -batch "startup; probe_deployment_surface"