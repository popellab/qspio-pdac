#!/usr/bin/env bash
# Run the misspecification audit against the latest multi-scenario SBI run
# (figures/sbi_multi by default). Prints the report to the terminal AND tees it
# to a timestamped log. Fast (seconds) unless --reach-sweep is passed.
#
# Extra flags pass straight through, e.g.:
#   scripts/run_misspec.sh --intended-fix IL10,tam_density,V_niche
#   scripts/run_misspec.sh --reach-sweep            # local qsp_sim driver sweep (~0.2s/sim)
#   scripts/run_misspec.sh --baseline figures/sbi_multi_prev   # emit a diff section
#
# Override the run dir without editing this file:
#   RUN=figures/sbi_stage2_current scripts/run_misspec.sh
set -euo pipefail
cd "$(dirname "$0")/.."

RUN=${RUN:-figures/sbi_multi}
TS=$(date +%Y%m%d_%H%M%S)
LOG=/tmp/misspec_audit_${TS}.log

.venv/bin/python scripts/misspec_audit.py --run "$RUN" "$@" 2>&1 | tee "$LOG"

echo "$LOG"
echo "$LOG" > /tmp/misspec_audit_latest.log
