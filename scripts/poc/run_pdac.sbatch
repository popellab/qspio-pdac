#!/bin/bash
#SBATCH --job-name=pdac_poc_run
#SBATCH --partition=shared
#SBATCH --time=00:20:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=logs/pdac_poc_run_%j.out
#SBATCH --error=logs/pdac_poc_run_%j.err
#
# Run the compiled PDAC exe against the system MATLAB R2024a runtime libs.
# No license seat consumed at runtime.
#
# Args:
#   $1 = number of sims    (default 50)
#   $2 = stop_time in days (default 180)

set -euo pipefail
mkdir -p logs
cd "$SLURM_SUBMIT_DIR"

N_SIMS="${1:-50}"
STOP_TIME="${2:-180}"

MATLAB_ROOT=/data/apps/extern/matlab/R2024a
export LD_LIBRARY_PATH="$MATLAB_ROOT/runtime/glnxa64:$MATLAB_ROOT/bin/glnxa64:$MATLAB_ROOT/sys/os/glnxa64:$MATLAB_ROOT/sys/opengl/lib/glnxa64:${LD_LIBRARY_PATH:-}"
export XAPPLRESDIR="$MATLAB_ROOT/X11/app-defaults"

echo "[run] node: $SLURMD_NODENAME"
echo "[run] launching ./build/pdac_poc_main $N_SIMS $STOP_TIME at $(date)"
t0=$(date +%s.%N)

./build/pdac_poc_main "$N_SIMS" "$STOP_TIME"

t1=$(date +%s.%N)
echo "[run] wall: $(awk "BEGIN{printf \"%.3f\", $t1 - $t0}")s"
