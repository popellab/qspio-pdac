#!/bin/bash
# Run a campaign post-processing step on a compute node.
#
#   MODULE=workflows.campaign.reduce_species ARGS="--pool-root ... --out ..." \
#     sbatch workflows/campaign/run.sbatch
#
# Not the login node, and not `transport.exec`: numpy and torch each default to
# every visible core, and exec has a 30s timeout whose retry re-runs the command
# rather than reattaching, so anything slower than that silently duplicates.
#SBATCH --job-name=vpop_campaign
#SBATCH --partition=shared
#SBATCH --account=apopel1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=%x-%j.out

set -euo pipefail

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export NUMEXPR_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}

REPO=${REPO:-/home/jeliaso2/qsp-projects/pdac-build}
VENV=${VENV:-/home/jeliaso2/qsp-projects/.venv/hpc-qsp}
MODULE=${MODULE:?set MODULE}
ARGS=${ARGS:-}

cd "$REPO"
echo "host $(hostname)  cpus ${SLURM_CPUS_PER_TASK:-?}  module $MODULE"
time PYTHONPATH="$REPO" "$VENV/bin/python" -m "$MODULE" $ARGS
