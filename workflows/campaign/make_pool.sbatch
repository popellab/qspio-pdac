#!/bin/bash
# Draw the campaign theta pool on a compute node.
#
# Not the login node: numpy and torch each default to every visible core, and on
# a shared 48-core login node that contends instead of parallelising. The thread
# pins below are the point of this script as much as the queue is.
#SBATCH --job-name=vpop_pool
#SBATCH --partition=shared
#SBATCH --account=apopel1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=%x-%j.out

set -euo pipefail

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
export NUMEXPR_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}

REPO=${REPO:-/home/jeliaso2/qsp-projects/pdac-build}
VENV=${VENV:-/home/jeliaso2/qsp-projects/.venv/hpc-qsp}
OUT=${OUT:?set OUT}
N_TOTAL=${N_TOTAL:-32768}

cd "$REPO"
echo "host $(hostname)  cpus ${SLURM_CPUS_PER_TASK:-?}  n_total $N_TOTAL"
time PYTHONPATH="$REPO" "$VENV/bin/python" -m workflows.campaign.make_pool \
  --root "$REPO" --out "$OUT" --n-total "$N_TOTAL"
