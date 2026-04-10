#!/usr/bin/env bash
# Run slow tests (MATLAB, DOI/PMID validation, schema validation), generate a receipt for CI.
#
# Usage:
#   ./scripts/run_slow_tests.sh
#
# Runs tests marked @matlab or @slow (DOI/PMID validation, schema validation, etc.).
# The receipt (.slow_test_receipt.json) records the commit SHA, timestamp,
# and pass/fail counts. CI checks this receipt to verify these tests were
# run against the current code before merging.

set -euo pipefail

REPO_ROOT="$(git rev-parse --show-toplevel)"
RECEIPT="$REPO_ROOT/.slow_test_receipt.json"
VENV="$REPO_ROOT/.venv/bin"

# Check for uncommitted changes that would make the receipt misleading
if ! git diff --quiet HEAD 2>/dev/null; then
    echo "WARNING: You have uncommitted changes. Commit first so the receipt SHA is meaningful."
    echo "Proceeding anyway..."
fi

COMMIT_SHA="$(git rev-parse HEAD)"
TIMESTAMP="$(date -u +%Y-%m-%dT%H:%M:%SZ)"

echo "Running MATLAB + slow tests at commit ${COMMIT_SHA:0:8}..."
echo ""

# Run matlab and slow tests
OUTPUT=$("$VENV/pytest" tests/ -m "matlab or slow" -v --tb=short 2>&1) || true
echo "$OUTPUT"

# Parse results with Python (portable, no grep -P)
"$VENV/python" - "$OUTPUT" "$COMMIT_SHA" "$TIMESTAMP" "$RECEIPT" "$REPO_ROOT" <<'PYEOF'
import hashlib, json, pathlib, re, sys

output = sys.argv[1]
commit_sha = sys.argv[2]
timestamp = sys.argv[3]
receipt_path = sys.argv[4]
repo_root = pathlib.Path(sys.argv[5])

# Must match WATCHED_PATTERNS in .github/workflows/python-tests.yml
WATCHED_PATTERNS = [
    'parameters/',
    'calibration_targets/',
    'tests/',
    'core/',
    'scripts/immune_oncology_model_PDAC.m',
    'scripts/evolve_to_diagnosis.m',
    'scenarios/',
]

def content_hash():
    h = hashlib.sha256()
    files = []
    for pat in WATCHED_PATTERNS:
        p = repo_root / pat
        if p.is_dir():
            files.extend(sorted(p.rglob('*')))
        elif p.is_file():
            files.append(p)
    for f in sorted(set(files)):
        if f.is_file() and '.slow_test_receipt' not in f.name:
            h.update(str(f.relative_to(repo_root)).encode())
            h.update(f.read_bytes())
    return h.hexdigest()[:16]

def extract_count(pattern, text):
    m = re.search(pattern, text)
    return int(m.group(1)) if m else 0

passed = extract_count(r'(\d+) passed', output)
failed = extract_count(r'(\d+) failed', output)
skipped = extract_count(r'(\d+) skipped', output)
errors = extract_count(r'(\d+) error', output)

receipt = {
    'commit_sha': commit_sha,
    'content_hash': content_hash(),
    'timestamp': timestamp,
    'tests_passed': passed,
    'tests_failed': failed,
    'tests_skipped': skipped,
    'tests_errored': errors,
}
with open(receipt_path, 'w') as f:
    json.dump(receipt, f, indent=2)
    f.write('\n')

print(f'\nReceipt written to .slow_test_receipt.json')
print(f'  Commit:  {commit_sha[:8]}')
print(f'  Hash:    {receipt["content_hash"]}')
print(f'  Passed:  {passed}')
print(f'  Failed:  {failed}')
print(f'  Skipped: {skipped}')

if failed > 0 or errors > 0:
    print('\nTests had failures — fix before merging.')
    sys.exit(1)
PYEOF
