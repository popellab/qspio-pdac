#!/bin/bash
# One chain per array task. The chains are independent until R-hat, so nothing
# has to share a node: each task gets the whole core allocation and runs at the
# per-gradient speed one chain gets alone. Wall clock is one chain's, not four.
#
# The alternative was numpyro's chain_method="parallel" inside one process. It
# loses on this node size: four chains on eight cores each run at roughly a third
# of one chain's speed, so the batch wins only about 1.35x, against 4x here. It
# also needs the host device count set before JAX initialises, which the driver
# cannot do because it does not know --chains until argparse.
#
#   REPO=... VENV=... OUT=$SCRATCH/vpop/run1 \
#   ARGS="--root . --emulator-dir ... --pool-dir ... --pool-meta ... \
#         --stage nuts --pin --n-cloud 250 --warmup 300 --samples 300 \
#         --max-tree-depth 8 --mass laplace --adapt-mass off" \
#     sbatch --array=0-3 workflows/vpop_fit_array.sbatch
#
# Then merge, which is what computes R-hat across the four:
#
#   python workflows/merge_chains.py $OUT --out $OUT/post.npz
#
# Do NOT put --chains, --seed or --out in ARGS. This script sets all three from
# the array index, and a duplicate would either fight it or give two tasks the
# same seed, which looks like four chains and is one chain four times.
#SBATCH --job-name=vpop_chain
#SBATCH --partition=shared
#SBATCH --account=apopel1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=%x-%A_%a.out

set -euo pipefail

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export NUMEXPR_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}

REPO=${REPO:?set REPO to the pdac-build checkout}
VENV=${VENV:?set VENV to the python environment}
ARGS=${ARGS:?set ARGS for vpop_fit.py, without --chains/--seed/--out}
OUT=${OUT:?set OUT to the directory the per-chain npz files go in}
QSPI=${QSPI:-}
PYTHONPATH="$REPO/workflows${QSPI:+:$QSPI/src}"

TASK=${SLURM_ARRAY_TASK_ID:?this script is an array job; pass --array}
mkdir -p "$OUT"

# One XLA cache per task. They compile the same thing, but a shared cache written
# by four processes at once is a race nobody wants to debug from a job log.
export QSP_JAX_CACHE="${QSP_JAX_CACHE:-$OUT/.jaxcache}/$TASK"

echo "host $(hostname)  cpus ${SLURM_CPUS_PER_TASK:-?}  array task $TASK"
echo "pdac-build    $(git -C "$REPO" rev-parse --short HEAD) $(git -C "$REPO" rev-parse --abbrev-ref HEAD)"
if [ -n "$QSPI" ]; then
  echo "qsp-inference $(git -C "$QSPI" rev-parse --short HEAD) $(git -C "$QSPI" rev-parse --abbrev-ref HEAD)"
else
  echo "qsp-inference (venv copy, not a checkout: set QSPI to pin a branch)"
fi

cd "$REPO"
time PYTHONPATH="$PYTHONPATH" "$VENV/bin/python" -u workflows/vpop_fit.py $ARGS \
  --chains 1 --seed "$TASK" --out "$OUT/chain_${TASK}.npz"
