#!/bin/bash
# Run a campaign post-processing step on a compute node.
#
#   MODULE=workflows.campaign.reduce_species ARGS="--pool-root ... --out ..." \
#     sbatch workflows/campaign/run.sbatch
#
# Not the login node, and not `transport.exec`: numpy and torch each default to
# every visible core, and exec has a 30s timeout whose retry re-runs the command
# rather than reattaching, so anything slower than that silently duplicates.
#
# 8G because the reduce -- the only thing that runs through here -- peaked at
# 0.78G on 139,264 rows and 1,168 chunks per arm, and was being given 64G. On a
# shared partition the request is what is reserved. Override on the command line
# for a step that genuinely needs more.
#SBATCH --job-name=vpop_campaign
#SBATCH --partition=shared
#SBATCH --account=apopel1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=%x-%j.out

set -euo pipefail

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export NUMEXPR_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}

REPO=${REPO:-/home/jeliaso2/qsp-projects/pdac-build}
VENV=${VENV:-/home/jeliaso2/qsp-projects/.venv/hpc-qsp-312}
MODULE=${MODULE:?set MODULE}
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

ARGS=${ARGS:-}

cd "$REPO"
echo "host $(hostname)  cpus ${SLURM_CPUS_PER_TASK:-?}  module $MODULE"
# -u because stdout to a file is block-buffered otherwise, and the reduce prints
# one line per arm as it finishes it. Without this the log stays empty for the
# whole run and arrives at once at the end, which is indistinguishable from a
# hang on a step that legitimately takes ten minutes. climb.sbatch already does.
time PYTHONPATH="$PYTHONPATH" "$VENV/bin/python" -u -m "$MODULE" $ARGS
