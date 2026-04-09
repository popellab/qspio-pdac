#!/usr/bin/env bash
# Run MATLAB-dependent tests and generate a receipt for CI verification.
#
# Usage:
#   ./scripts/run_matlab_tests.sh
#
# The receipt (.matlab_test_receipt.json) records the commit SHA, timestamp,
# and pass/fail counts. CI checks this receipt to verify MATLAB tests were
# run against the current code before merging.

set -euo pipefail

REPO_ROOT="$(git rev-parse --show-toplevel)"
RECEIPT="$REPO_ROOT/.matlab_test_receipt.json"
VENV="$REPO_ROOT/.venv/bin"

# Check for uncommitted changes that would make the receipt misleading
if ! git diff --quiet HEAD 2>/dev/null; then
    echo "WARNING: You have uncommitted changes. Commit first so the receipt SHA is meaningful."
    echo "Proceeding anyway..."
fi

COMMIT_SHA="$(git rev-parse HEAD)"
TIMESTAMP="$(date -u +%Y-%m-%dT%H:%M:%SZ)"

echo "Running MATLAB tests at commit ${COMMIT_SHA:0:8}..."
echo ""

# Run matlab-marked tests, capture JSON report
REPORT_FILE="$(mktemp)"
"$VENV/pytest" tests/ -m matlab -v --tb=short \
    --json-report --json-report-file="$REPORT_FILE" 2>&1 || true

# Parse results — fall back to pytest exit code if no json-report plugin
if [ -f "$REPORT_FILE" ] && python3 -c "import json; json.load(open('$REPORT_FILE'))" 2>/dev/null; then
    PASSED=$(python3 -c "import json; r=json.load(open('$REPORT_FILE')); print(r['summary'].get('passed', 0))")
    FAILED=$(python3 -c "import json; r=json.load(open('$REPORT_FILE')); print(r['summary'].get('failed', 0))")
    SKIPPED=$(python3 -c "import json; r=json.load(open('$REPORT_FILE')); print(r['summary'].get('skipped', 0))")
    ERRORS=$(python3 -c "import json; r=json.load(open('$REPORT_FILE')); print(r['summary'].get('error', 0))")
else
    # No json-report plugin — run again and parse output
    OUTPUT=$("$VENV/pytest" tests/ -m matlab -v --tb=no 2>&1 || true)
    PASSED=$(echo "$OUTPUT" | grep -oP '\d+ passed' | grep -oP '\d+' || echo 0)
    FAILED=$(echo "$OUTPUT" | grep -oP '\d+ failed' | grep -oP '\d+' || echo 0)
    SKIPPED=$(echo "$OUTPUT" | grep -oP '\d+ skipped' | grep -oP '\d+' || echo 0)
    ERRORS=0
fi

rm -f "$REPORT_FILE"

# Write receipt
python3 -c "
import json
receipt = {
    'commit_sha': '$COMMIT_SHA',
    'timestamp': '$TIMESTAMP',
    'tests_passed': int('$PASSED'),
    'tests_failed': int('$FAILED'),
    'tests_skipped': int('$SKIPPED'),
    'tests_errored': int('$ERRORS'),
}
with open('$RECEIPT', 'w') as f:
    json.dump(receipt, f, indent=2)
    f.write('\n')
"

echo ""
echo "Receipt written to .matlab_test_receipt.json"
echo "  Commit:  ${COMMIT_SHA:0:8}"
echo "  Passed:  $PASSED"
echo "  Failed:  $FAILED"
echo "  Skipped: $SKIPPED"

if [ "$FAILED" -gt 0 ] || [ "$ERRORS" -gt 0 ]; then
    echo ""
    echo "MATLAB tests had failures — fix before merging."
    exit 1
fi
