#!/usr/bin/env bash
# Launch the multi-scenario SBI run (10k sims, 5 scenarios, defaults otherwise).
set -euo pipefail
cd "$(dirname "$0")/.."

TS=$(date +%Y%m%d_%H%M%S)
LOG=/tmp/sbi_run_${TS}.log

nohup .venv/bin/python -m workflows.sbi_runner \
  --cpp-branch feature/tla-compartment \
  --num-total-simulations 10000 \
  > "$LOG" 2>&1 &

echo "PID=$!"
echo "$LOG"
echo "$LOG" > /tmp/sbi_run_latest.log
