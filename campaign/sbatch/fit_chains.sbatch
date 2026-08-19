#!/bin/bash
# The posterior, ONE CHAIN PER ARRAY TASK.
#
#   REPO=... VENV=... VPOP=... sbatch --array=0-3 campaign/sbatch/fit_chains.sbatch
#
# The chains are independent until R-hat, so nothing has to share a node: each
# task gets the whole core allocation and runs at the per-gradient speed one
# chain gets alone. Wall clock is one chain's, not four.
#
# The alternative is what this replaced -- four chains inside one process. It
# loses twice over on this node size. Measured on the driver this folder
# replaces: four chains on eight cores each run at roughly a third of one
# chain's speed, so the batch wins about 1.35x against 4x here. And it holds
# four tapes at once, which is why a 24G fit OOM-killed at 2:54 on a problem
# that fits comfortably per chain.
#
# --array=0-3 for the four chains in campaign.yaml. Ask for the number it
# declares; the task refuses an index outside it rather than sampling a chain
# the combine will not look for.
#
# The chains SHARE one metric rather than each building it. G = prior precision
# + J' V^-1 J is a deterministic function of the plug-in, so four tasks
# computing it get four identical answers and pay four Jacobians for one -- and
# a Jacobian over this corpus is a couple of minutes. Build it first, then the
# chains, then the combine; slurm chains all three:
#
#   m=$(sbatch --parsable --time=00:30:00 --mem=16G \
#         --wrap="cd $REPO && PYTHONPATH=$REPO:$VPOP/src $VENV/bin/python -u \
#                 -m campaign.stages.fit --metric")
#   jid=$(sbatch --parsable --dependency=afterok:$m --array=0-3 \
#           campaign/sbatch/fit_chains.sbatch)
#   STAGE=fit REPO=... VENV=... VPOP=... \
#     sbatch --dependency=afterok:$jid --mem=16G campaign/sbatch/climb.sbatch
#
# R-hat is computed by that climb and never by a task: a chain cannot say
# whether it agrees with the others, which is the whole of what convergence is.
#SBATCH --job-name=vpop_chain
#SBATCH --partition=shared
#SBATCH --account=apopel1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=%x-%A_%a.out

set -euo pipefail

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export NUMEXPR_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=true \
intra_op_parallelism_threads=${SLURM_CPUS_PER_TASK:-8}"

REPO=${REPO:?set REPO to the pdac-build checkout}
VENV=${VENV:?set VENV to the python environment}
VPOP=${VPOP:?set VPOP to the vpop checkout}
CONFIG=${CONFIG:-$REPO/campaign/campaign.yaml}
CHAIN=${SLURM_ARRAY_TASK_ID:?this script is an array; pass --array=0-N}

# One XLA cache per task. They compile the same thing, but a shared cache four
# processes write at once is a race nobody wants to debug from a job log.
export QSP_JAX_CACHE="${QSP_JAX_CACHE:-$REPO/artifacts/.jaxcache}/$CHAIN"

echo "host $(hostname)  cpus ${SLURM_CPUS_PER_TASK:-?}  chain $CHAIN"
echo "pdac-build $(git -C "$REPO" rev-parse --short HEAD) $(git -C "$REPO" rev-parse --abbrev-ref HEAD)"
echo "vpop       $(git -C "$VPOP" rev-parse --short HEAD) $(git -C "$VPOP" rev-parse --abbrev-ref HEAD)"

cd "$REPO"
time PYTHONPATH="$REPO:$VPOP/src" "$VENV/bin/python" -u \
    -m campaign.stages.fit --config "$CONFIG" --chain "$CHAIN"
