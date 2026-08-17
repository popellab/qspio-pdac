#!/bin/bash
# Train the surrogate, ONE ARM PER ARRAY TASK.
#
#   REPO=... VENV=... VPOP=... sbatch --array=0-4 campaign/sbatch/train_arms.sbatch
#
# RESCORE=1 re-scores the checkpoints on disk instead of refitting them, which is
# what you want whenever the METRIC changed and the nets did not -- most of the
# times anyone looks at a surrogate. Seconds per arm against minutes, and it can
# run on a login node.
#
# The arms are independent given the pool -- same X, different Y -- so the only
# thing making them sequential was a for loop. Parallelising them inside one job
# would not have helped: torch already takes every core it is given, and the last
# sequential run measured user 63m45s against real 8m22s on 8 cores, which is
# 7.6x. The cores are saturated; the parallelism has to come from more of them.
#
# --array=0-4 for the five arms. The index resolves against the same sorted arm
# list the aggregation reads, so a task and the gate cannot disagree about which
# arm is which. Ask for the number the reduce actually wrote:
#
#   ls artifacts/<campaign>/reduced/train_*.parquet | wc -l
#
# This applies NO gate. min_r2 is a statement about the campaign rather than
# about an arm, so it belongs in the climb that follows -- a task that refused
# its own arm would leave the other four running and the decision half made.
# slurm will chain the two:
#
#   jid=$(sbatch --parsable --array=0-4 campaign/sbatch/train_arms.sbatch)
#   STAGE=train REPO=... VENV=... VPOP=... \
#     sbatch --dependency=afterok:$jid --mem=8G campaign/sbatch/climb.sbatch
#
# 8G and 8 cores because that is what one arm measured: 2.0G peak on a
# 139,264-row pool, and the same 7.6x thread scaling. Per TASK, so an --array=0-4
# reserves 5 x 8 cores rather than 8.
#SBATCH --job-name=vpop_train_arm
#SBATCH --partition=shared
#SBATCH --account=apopel1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#SBATCH --output=%x-%A_%a.out

set -euo pipefail

# numpy, torch and jax each default to every visible core, which on a shared
# partition means oversubscribing whatever else is on the node -- and with an
# array, oversubscribing the other tasks of this same job.
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export NUMEXPR_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}

REPO=${REPO:?set REPO to the pdac-build checkout}
VENV=${VENV:?set VENV to the python environment}
VPOP=${VPOP:?set VPOP to the vpop checkout}
CONFIG=${CONFIG:-$REPO/campaign/campaign.yaml}
INDEX=${SLURM_ARRAY_TASK_ID:?this script is an array; pass --array=0-N}

echo "host $(hostname)  cpus ${SLURM_CPUS_PER_TASK:-?}  arm index $INDEX"
echo "pdac-build $(git -C "$REPO" rev-parse --short HEAD) $(git -C "$REPO" rev-parse --abbrev-ref HEAD)"
echo "vpop       $(git -C "$VPOP" rev-parse --short HEAD) $(git -C "$VPOP" rev-parse --abbrev-ref HEAD)"

cd "$REPO"
RESCORE=${RESCORE:-}
time PYTHONPATH="$REPO:$VPOP/src" "$VENV/bin/python" -u \
    -m campaign.stages.train --config "$CONFIG" --index "$INDEX" \
    ${RESCORE:+--rescore}
