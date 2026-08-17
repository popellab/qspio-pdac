#!/bin/bash
# Climb the campaign ladder to one rung, on a compute node.
#
#   STAGE=fit REPO=... VENV=... VPOP=... sbatch campaign/sbatch/climb.sbatch
#
# ONE script for every rung, because the ladder already knows what a rung needs:
# it runs everything before the one you name and SKIPS whatever is current, so
# submitting STAGE=fit after `problem` has run costs the fit alone. There is
# nothing per-stage to keep in step, and no second place for a stage name to be
# wrong.
#
# The defaults below are sized for `fit`, which is the rung anyone actually
# submits. Override on the command line for the cheaper ones -- slurm's CLI beats
# a #SBATCH directive.
#
# MEASURED, as peak RSS over the 2026-08 campaign at 271 parameters and a
# 139,264-row pool. The request is roughly 4x the measurement, which is headroom
# for a bigger corpus rather than a guess:
#
#   corpus, prior, pool   sbatch --time=00:20:00 --mem=8G ...    0.9G, seconds
#   reduce                sbatch --time=02:00:00 --mem=8G ...    0.8G, 4 min
#   train                 sbatch --time=08:00:00 --mem=8G ...    2.0G, 8-12 min
#
# NOT yet measured -- these are estimates and should be replaced with the peak
# RSS the first real run reports (`sacct -j <id> --format=MaxRSS`):
#
#   problem               sbatch --time=02:00:00 --mem=32G ...   40k cloud, V^boot
#   basis                 sbatch --time=02:00:00 --mem=32G ...   one Jacobian
#   fit                   the defaults                           hours to a day
#   emit                  sbatch --time=01:00:00 --mem=16G ...
#
# Asking for far more than a stage uses is not free on a shared partition: the
# request is what is reserved, so it sits in the queue behind nothing and holds
# an allocation nothing else can use. The first three above were requested at
# 16-64G against measurements under 2G before anyone looked.
#
# `simulate` and `reduce` are BARRIERS: they run through qsp_hpc's own submission
# and this script cannot do them. Asking for a rung above one that has not run
# prints the command to run and exits 2, which in a batch job is the right
# failure -- the log holds the next command rather than a traceback.
#
# No REPO, VENV or VPOP default. A default pointing at one person's home
# directory is what makes a job file unrunnable by anyone else and unreviewable
# in a diff, and it fails at the first path rather than here.
#SBATCH --job-name=vpop_climb
#SBATCH --partition=shared
#SBATCH --account=apopel1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
# For `fit`, which is the only rung this default is right for and the one this
# script is normally submitted with. It is NOT measured -- see the table above --
# and it is deliberately the generous side of unknown, because a day-long fit
# killed at hour six costs more than a reservation nobody else could use. Replace
# it with the peak RSS the first completed fit reports; every cheaper rung should
# pass its own --mem rather than inherit this one.
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=%x-%j.out

set -euo pipefail

# numpy, torch and jax each default to every visible core, which on a shared
# partition means oversubscribing whatever else is on the node.
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export NUMEXPR_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
# jax picks its own thread pool independently of the above.
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=true \
intra_op_parallelism_threads=${SLURM_CPUS_PER_TASK:-8}"

STAGE=${STAGE:?set STAGE to a rung: prior corpus pool train mechanism problem basis fit emit}
REPO=${REPO:?set REPO to the pdac-build checkout}
VENV=${VENV:?set VENV to the python environment}
# vpop is not on PyPI yet, so it runs from a checkout. Which branch changes the
# answer -- the ladder, the assembly and the sampler all live there -- so it is
# named rather than inherited, and printed below.
VPOP=${VPOP:?set VPOP to the vpop checkout}
CONFIG=${CONFIG:-$REPO/campaign/campaign.yaml}
# Extra flags for the ladder: --force to rerun the target rung, --replan to
# print what would run and do nothing.
FLAGS=${FLAGS:-}

echo "host $(hostname)  cpus ${SLURM_CPUS_PER_TASK:-?}  mem ${SLURM_MEM_PER_NODE:-?}"
echo "stage $STAGE  config $CONFIG"
# Nothing downstream records which code produced an artifact beyond its
# fingerprint, and a fingerprint says an input moved rather than saying what
# read it. Print both commits so the job log does.
echo "pdac-build $(git -C "$REPO" rev-parse --short HEAD) $(git -C "$REPO" rev-parse --abbrev-ref HEAD)"
echo "vpop       $(git -C "$VPOP" rev-parse --short HEAD) $(git -C "$VPOP" rev-parse --abbrev-ref HEAD)"

cd "$REPO"
time PYTHONPATH="$REPO:$VPOP/src" "$VENV/bin/python" -u -m campaign.run \
    "$STAGE" --config "$CONFIG" $FLAGS
