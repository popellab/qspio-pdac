#!/bin/bash
# Run a population fit on a compute node.
#
#   REPO=... VENV=... OUT=... ARGS="--root . --stage nuts --pin" \
#     sbatch workflows/vpop_fit.sbatch
#
# The runs this has carried, so they are recoverable without the job files:
#
#   identify   ARGS="--root . --emulator-dir $V/emulator_2026-08c
#                    --pool-dir $V/train_2026-08c
#                    --pool-meta $V/pool_2026-08c/pool_meta.json --stage identify"
#   pdac pin   ... --stage nuts --pin --warmup 500 --samples 500 --chains 4
#                  --max-tree-depth 8 --adapt-mass off
#   toy pin    ARGS="--root examples/toy_corpus/root --stage nuts --pin ..."
#   toy full   the same without --pin
#
# No REPO or VENV default. A default that points at one person's home directory
# is the thing that makes a job file unrunnable by anyone else and unreviewable
# in a diff, and it fails at the first path rather than here.
#SBATCH --job-name=vpop_fit
#SBATCH --partition=shared
#SBATCH --account=apopel1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=%x-%j.out

set -euo pipefail

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export NUMEXPR_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}

REPO=${REPO:?set REPO to the pdac-build checkout}
VENV=${VENV:?set VENV to the python environment}
ARGS=${ARGS:?set ARGS for vpop_fit.py}
# Shadow the venv's qsp-inference with a checkout to pin a branch; unset uses
# whatever the venv has. The fit's answer depends on which, so it is printed.
QSPI=${QSPI:-}
PYTHONPATH="$REPO/workflows${QSPI:+:$QSPI/src}"

echo "host $(hostname)  cpus ${SLURM_CPUS_PER_TASK:-?}"
echo "pdac-build    $(git -C "$REPO" rev-parse --short HEAD) $(git -C "$REPO" rev-parse --abbrev-ref HEAD)"
if [ -n "$QSPI" ]; then
  echo "qsp-inference $(git -C "$QSPI" rev-parse --short HEAD) $(git -C "$QSPI" rev-parse --abbrev-ref HEAD)"
else
  echo "qsp-inference (venv copy, not a checkout: set QSPI to pin a branch)"
fi

cd "$REPO"
time PYTHONPATH="$PYTHONPATH" "$VENV/bin/python" -u workflows/vpop_fit.py $ARGS
