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
VENV=${VENV:-/home/jeliaso2/qsp-projects/.venv/hpc-qsp-312}
OUT=${OUT:?set OUT}
# Both halves are iid since the Sobol design was retired, so neither size is
# constrained any more. Size N_TOTAL by what the SPECIES head needs: only rows
# that solve carry species, which is about one in five. See README "What the
# pool is".
N_TOTAL=${N_TOTAL:-32768}
N_SCORE=${N_SCORE:-4096}

# The width hedge, and NOT the model's prior on s. Read the width gate from
# --stage identify first: the pool has to reach the omega that gate asks for, or
# the emulator extrapolates in exactly the direction the sampler is pulled.
POOL_TAU_S=${POOL_TAU_S:-0.50}

# qsp-inference is a dependency of both scripts here, and since the pool started
# being drawn through the fit's own apply_margins and correlation, WHICH branch of
# it is installed changes the pool. Point QSPI at a checkout to shadow whatever
# the venv has; leave it unset to use the venv's copy.
QSPI=${QSPI:-}
PYTHONPATH="$REPO${QSPI:+:$QSPI/src}"

# The pool feeds the emulator, the emulator feeds the fit, and nothing downstream
# records which code drew it. Print both commits so the job log does.
echo "pdac-build   $(git -C "$REPO" rev-parse --short HEAD) $(git -C "$REPO" rev-parse --abbrev-ref HEAD)"
if [ -n "$QSPI" ]; then
  echo "qsp-inference $(git -C "$QSPI" rev-parse --short HEAD) $(git -C "$QSPI" rev-parse --abbrev-ref HEAD)"
else
  echo "qsp-inference (venv copy, not a checkout: set QSPI to pin a branch)"
fi

cd "$REPO"
echo "host $(hostname)  cpus ${SLURM_CPUS_PER_TASK:-?}  design $N_TOTAL  scoring $N_SCORE  pool_tau_s $POOL_TAU_S"
time PYTHONPATH="$PYTHONPATH" "$VENV/bin/python" -m workflows.campaign.make_pool \
  --root "$REPO" --out "$OUT" --n-total "$N_TOTAL" --n-score "$N_SCORE" \
  --pool-tau-s "$POOL_TAU_S"
