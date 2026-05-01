#!/usr/bin/env bash
# Spin up a debugging worktree with all the gitignored bits the agent loop
# expects. Mechanical companion to Section 1 of
# notes/workflows/iterative_model_debugging.md — keep in sync if rules change.
#
# Usage:
#   scripts/setup_debug_worktree.sh <short-label> [<base-branch>]
#
# Creates:
#   - branch:   feature/<short-label>     (forked from <base-branch>, default main)
#   - worktree: ../pdac-build-<short-label>
# Populates:
#   - cpp/sim/build/_deps  (seeded from primary if present, saves SUNDIALS clone)
#   - cpp/sim/build/qsp_sim (built via `make refresh-cpp`)
#   - .compare_cache/ snapshot
#   - .qsp-hpc/ credentials override
#   - .env (OpenAI key)
#   - .venv symlink to primary's venv
#
# See notes/workflows/iterative_model_debugging.md for rationale on each step
# (per-worktree cpp build, snapshot vs symlink rules, etc.).

set -euo pipefail

if [ $# -lt 1 ]; then
  echo "usage: $0 <short-label> [<base-branch>]" >&2
  exit 2
fi

LABEL="$1"
BASE_BRANCH="${2:-main}"

PRIMARY="$(git rev-parse --show-toplevel)"
NAME="feature/${LABEL}"
WT="$(dirname "$PRIMARY")/pdac-build-${LABEL}"

if [ -e "$WT" ]; then
  echo "error: worktree path already exists: $WT" >&2
  exit 1
fi

echo ">> Creating worktree at $WT (branch $NAME from $BASE_BRANCH)..."
git -C "$PRIMARY" worktree add -b "$NAME" "$WT" "$BASE_BRANCH"

echo ">> Seeding cpp/sim/build/_deps from primary (skips ~5-8 min FetchContent clones)..."
mkdir -p "$WT/cpp/sim/build"
if [ -d "$PRIMARY/cpp/sim/build/_deps" ]; then
  cp -r "$PRIMARY/cpp/sim/build/_deps" "$WT/cpp/sim/build/_deps"
else
  echo "   (primary has no cpp/sim/build/_deps yet; first build will fetch)"
fi

echo ">> Snapshotting .compare_cache/ (worktree owns it after copy)..."
SRC_CACHE="$PRIMARY/calibration_targets/submodel_targets/.compare_cache"
if [ -d "$SRC_CACHE" ]; then
  cp -r "$SRC_CACHE" "$WT/calibration_targets/submodel_targets/.compare_cache"
else
  echo "   (no .compare_cache/ in primary; next audit will rebuild)"
fi

echo ">> Copying .qsp-hpc/ credentials override..."
if [ -d "$PRIMARY/.qsp-hpc" ]; then
  cp -r "$PRIMARY/.qsp-hpc" "$WT/.qsp-hpc"
else
  echo "   WARNING: no .qsp-hpc/ in primary — sbi_runner will fall back to global creds" >&2
fi

echo ">> Copying .env (OpenAI key for maple extraction)..."
if [ -f "$PRIMARY/.env" ]; then
  cp "$PRIMARY/.env" "$WT/.env"
else
  echo "   WARNING: no .env in primary — staged_extraction.py will fail at LLM call" >&2
fi

echo ">> Symlinking .venv -> primary..."
ln -s "$PRIMARY/.venv" "$WT/.venv"

echo ">> Configuring cpp/sim/build with cmake (generates Makefile)..."
# `make refresh-cpp` runs `cmake --build cpp/sim/build` but does NOT
# configure the build dir first. Seeding _deps/ alone leaves the dir
# without a Makefile, so the subsequent build step fails with
# "Makefile: No such file or directory". Run cmake configure here so the
# Makefile exists by the time `make refresh-cpp` reaches its build step.
( cd "$WT" && cmake -S cpp/sim -B cpp/sim/build -DCMAKE_BUILD_TYPE=Release )

echo ">> Building qsp_sim via \`make -B refresh-cpp\` (forces SBML + model_structure.json regen)..."
# -B is required because git worktree add resets all mtimes to "now," so make
# would otherwise see source and generated files as in-sync and skip the
# regen. Force ensures the worktree starts with artifacts that actually
# match its current cpp/qsp/ source. Needs MATLAB.
( cd "$WT" && make -B refresh-cpp )

cat <<EOF

== Worktree ready ==
   path:   $WT
   branch: $NAME (from $BASE_BRANCH)

Next:
   cd $WT
   # ... edit, then:
   python -m workflows.sbi_runner --scenarios baseline_no_treatment \\
     --cpp-branch $NAME --with-submodel-sync --num-total-simulations 5000

Tear-down:
   git worktree remove $WT
   (reinstall any worktree-side editable installs from primary first —
    see feedback_editable_install_after_worktree_removal.md)
EOF
