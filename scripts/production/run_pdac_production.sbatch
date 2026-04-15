#!/bin/bash
#SBATCH --job-name=pdac_run
#SBATCH --partition=shared
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=logs/pdac_run_%j.out
#SBATCH --error=logs/pdac_run_%j.err
#
# Run the compiled PDAC sim exe against the system MATLAB R2024a runtime
# libraries. Consumes ZERO MATLAB license seats at runtime.
#
# Args:
#   $1 = params CSV path                       (required)
#   $2 = stop_time (treatment horizon, days)   default 180
#   $3 = target_diameter (cm)                  default 3.0
#   $4 = output .mat path                      default build/results.mat

set -euo pipefail
mkdir -p logs
cd "$SLURM_SUBMIT_DIR"

PARAMS_CSV="${1:?usage: params_csv [stop_time] [target_diameter] [output_mat]}"
STOP_TIME="${2:-180}"
TARGET_DIAM="${3:-3.0}"
OUTPUT_MAT="${4:-build/results_$SLURM_JOB_ID.mat}"

MATLAB_ROOT=/data/apps/extern/matlab/R2024a
export LD_LIBRARY_PATH="$MATLAB_ROOT/runtime/glnxa64:$MATLAB_ROOT/bin/glnxa64:$MATLAB_ROOT/sys/os/glnxa64:$MATLAB_ROOT/sys/opengl/lib/glnxa64:${LD_LIBRARY_PATH:-}"
export XAPPLRESDIR="$MATLAB_ROOT/X11/app-defaults"

echo "[run] node: $SLURMD_NODENAME"
echo "[run] params=$PARAMS_CSV stop=$STOP_TIME diam=$TARGET_DIAM out=$OUTPUT_MAT"
t0=$(date +%s.%N)
./build/pdac_sim_main "$PARAMS_CSV" "$STOP_TIME" "$TARGET_DIAM" "$OUTPUT_MAT"
t1=$(date +%s.%N)
echo "[run] wall: $(awk "BEGIN{printf \"%.3f\", $t1 - $t0}")s"
echo "[run] output: $OUTPUT_MAT ($(du -h $OUTPUT_MAT | cut -f1))"
