#!/bin/bash
# Compare vpop's tau against qsp-inference's, on the real corpus.
#
#   REPO=/home/jeliaso2/qsp-projects/pdac-build \
#   VENV=/home/jeliaso2/qsp-projects/.venv/hpc-qsp-312 \
#   VPOP_REPO=/home/jeliaso2/qsp-projects/vpop \
#   ARGS="--eligibility --gate $V/gates/gate_08d_wd1e-3.npz" \
#     sbatch workflows/campaign/tau_vs_vpop.sbatch
#
# Short and cheap: the problem cache makes the build seconds rather than the ten
# to twenty minutes it costs cold, and the comparison itself is two forward
# evaluations. The time and memory here are sized for a COLD cache, so a first
# run after an emulator change does not die at the wall.
#
# No REPO or VENV default, for vpop_fit.sbatch's reason: a default pointing at
# one person's home directory is what makes a job file unrunnable by anyone else.
#SBATCH --job-name=tau_vs_vpop
#SBATCH --partition=shared
#SBATCH --account=apopel1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=01:30:00
#SBATCH --output=/scratch4/apopel1/jeliaso2/vpop/%x-%j.out

set -euo pipefail

# -c 8 with the thread caps, never -n 8: eight TASKS of one CPU each is what
# makes Slurm co-schedule and JAX oversubscribe, at 2x per gradient.
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export NUMEXPR_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=true intra_op_parallelism_threads=${SLURM_CPUS_PER_TASK:-8}"

REPO=${REPO:?set REPO to the pdac-build checkout}
VENV=${VENV:?set VENV to the python environment}
VPOP_REPO=${VPOP_REPO:-}
ARGS=${ARGS:-}

# probe.py imports vpop_fit from workflows/, and the script imports probe from
# campaign/, so both are on the path.
PYTHONPATH="$REPO/workflows:$REPO/workflows/campaign${VPOP_REPO:+:$VPOP_REPO/src}"

echo "host $(hostname)  cpus ${SLURM_CPUS_PER_TASK:-?}"
echo "pdac-build    $(git -C "$REPO" rev-parse --short HEAD) $(git -C "$REPO" rev-parse --abbrev-ref HEAD)"
# Both packages' commits, because the answer is a comparison BETWEEN them: a
# result without either is unattributable.
if [ -n "$VPOP_REPO" ]; then
  echo "vpop          $(git -C "$VPOP_REPO" rev-parse --short HEAD) $(git -C "$VPOP_REPO" rev-parse --abbrev-ref HEAD)"
else
  echo "vpop          (venv copy, not a checkout: set VPOP_REPO to pin a branch)"
fi
echo "qsp-inference $("$VENV/bin/python" -c 'import qsp_inference,os;print(os.path.dirname(qsp_inference.__file__))')"

cd "$REPO"

# The toy first, always. It needs no emulator and no cache, so a break in the
# translation shows up in seconds instead of after the build.
echo; echo "######## toy cross-check"
PYTHONPATH="$PYTHONPATH" "$VENV/bin/python" -u workflows/campaign/tau_vs_vpop.py --toy

echo; echo "######## the real corpus"
time PYTHONPATH="$PYTHONPATH" "$VENV/bin/python" -u workflows/campaign/tau_vs_vpop.py $ARGS
