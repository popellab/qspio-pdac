# Iterative model debugging runbook

Reference for the recurring touchpoints we hit when adjusting parameters,
forward models, or calibration targets. Edit freely — this is the canonical
checklist linked from auto-memory.

The four touchpoints, in the order you usually need them:

1. [Spin up a debugging worktree](#1-spin-up-a-debugging-worktree)
2. [Trace a single qsp-sim run with adjusted params](#2-trace-a-single-qsp-sim-run-with-adjusted-params)
3. [Refresh `submodel_priors.yaml` (full audit vs. priors-only)](#3-refresh-submodel_priorsyaml)
4. [Kick off an SBI verification run from the worktree](#4-kick-off-an-sbi-verification-run-from-the-worktree)

---

## 1. Spin up a debugging worktree

When the change spans more than a couple of files (calibration target rewrites,
prior re-anchoring, forward-model edits), do it in a worktree, not on a branch
in the primary checkout. See `feedback_worktree_for_hpc_tools_features.md`.

```bash
PRIMARY=/Users/joeleliason/Projects/pdac-build
NAME=feature/<short-label>
WT=/Users/joeleliason/Projects/pdac-build-<short-label>

git -C "$PRIMARY" worktree add -b "$NAME" "$WT" main

# 1a. Make the local C++ binary available. build/ is gitignored and not
#     copied by `git worktree add`, so the worktree starts without one.
#     Two cases:
#       - If your branch does NOT touch cpp/: symlink to the primary's build.
#         (Verify with: diff -rq "$PRIMARY/cpp/" "$WT/cpp/" | grep -v '^Only.*build$')
#       - If your branch DOES touch cpp/: build the worktree's own binary,
#         do NOT symlink — the symlink would silently use a stale binary
#         from main and the pool hash (which folds in binary bytes) would
#         disagree with what HPC builds from --cpp-branch.
#     Default (cpp/ unchanged):
ln -s "$PRIMARY/cpp/sim/build" "$WT/cpp/sim/build"
#     If cpp/ changed, build instead:
#         cd "$WT/cpp/sim" && mkdir -p build && cd build && cmake .. && make

# 1b. Copy the audit cache so submodel-priors regen is fast and doesn't
#     re-run every component on the next audit. .compare_cache/ is gitignored,
#     so the worktree starts empty without this step.
cp -r "$PRIMARY/calibration_targets/submodel_targets/.compare_cache" \
      "$WT/calibration_targets/submodel_targets/.compare_cache"
```

Tear-down at end of session: see `feedback_editable_install_after_worktree_removal.md`
— if you `pip install -e` anything from a worktree, reinstall from the primary
before removing it.

---

## 2. Trace a single qsp-sim run with adjusted params

Per `feedback_trace_before_proposing_fix.md`: run a forward sim before proposing
a parameter shift on analytical reasoning alone. Two paths:

### Multi-sim local smoke (existing, MATLAB-based)

```bash
.venv/bin/python scripts/test_local_simulation.py
```

Runs 3 sims locally via MATLAB, prints all observables per sim, and flags NaNs.
Good for verifying that the test-stat pipeline is wired up after schema changes.

### C++ trace with custom theta

For targeted parameter probes, write a 5-line script that builds a `CppSimulator`,
sets a single theta vector with the adjustments you want to study, and calls
`run_local_simulation(n_sims=1)`. Pattern (from `workflows/local_test.py`):

```python
from pathlib import Path
from qsp_hpc import QSPSimulator  # or CppSimulator depending on backend

sim = QSPSimulator(
    priors_csv='parameters/pdac_priors.csv',
    calibration_targets='calibration_targets/baseline_no_treatment',
    model_structure_file='model_structure.json',
    scenario='baseline_no_treatment',
    project_root=Path('.').resolve(),
    verbose=True,
    seed=42,
)
params, test_stats = sim.run_local_simulation(n_sims=1, seed=42)
```

To override a parameter, edit `parameters/pdac_priors.csv` (or pass an explicit
theta) before running. Drop XML traces under `/tmp/<label>_trace/` for later
re-runs of the same probe (see `Trace XMLs` mentioned in handoffs).

---

## 3. Refresh `submodel_priors.yaml`

Two tools, pick by need:

### `scripts/parameter_audit.py` — full audit (slow, includes PPC)

Use when you've **changed a submodel target YAML** (forward model, error model,
inputs, or new target file). The audit re-runs MCMC for affected components,
re-runs PPC across all observables, regenerates the report, and writes
`submodel_priors.yaml` at the end.

```bash
# Re-run ONLY components containing the named param(s) — others use cache.
.venv/bin/python scripts/parameter_audit.py --invalidate APC0_cDC2_T

# Several at once:
.venv/bin/python scripts/parameter_audit.py --invalidate q_CD8_T_in k_Mac_rec
```

Per `feedback_audit_is_cheap.md` — this is the canonical entry point; just run it.

### `scripts/regen_submodel_priors.py` — priors-only regen (fast, cache-only)

Use when **the cache is fresh** but `submodel_priors.yaml` is stale (e.g.,
right after killing an audit mid-PPC, or after copying `.compare_cache/` into
a new worktree). No MCMC, no PPC — just re-aggregate per-component samples
and rewrite the YAML.

```bash
.venv/bin/python scripts/regen_submodel_priors.py
```

Don't use this if a submodel target's forward model changed — the cached
posterior is stale and you need the audit's `--invalidate` to re-run.

---

## 4. Kick off an SBI verification run from the worktree

After model/calibration edits, the standard 5k baseline prior-PC run.

```bash
cd "$WT"
TS=$(date +%Y%m%d_%H%M%S)
LABEL=<short-label>

nohup "$PRIMARY/.venv/bin/python" workflows/sbi_workflow.py \
  --scenarios baseline_no_treatment \
  --cpp-branch "$NAME" \
  > /tmp/sbi_run_${LABEL}_${TS}.log 2>&1 &

echo "PID=$!"
echo "Log: /tmp/sbi_run_${LABEL}_${TS}.log"
```

Notes:

- **cwd = worktree** so the local Python reads the worktree's calibration target
  YAMLs, the worktree's `submodel_priors.yaml`, and the priors CSV.
- **`--cpp-branch <feature-branch>`** is explicit even when the C++ source is
  unchanged — keeps HPC builds traceable to the branch under test.
- **5000 sims is the default** (`RunConfig.num_total_simulations`); add
  `--num-total-simulations N` to override.
- **Pool `config_hash` flips** when `submodel_priors.yaml` or `pdac_priors.csv`
  changes — that means a fresh HPC pool, full 5k re-simulated. (Per CLAUDE.md.)
- **`test_stats_hash` flips** when calibration target observables change —
  cheap recompute against the existing pool when only formulas changed.
- Multi-scenario: `--scenarios baseline_no_treatment,gvax_neoadjuvant_zheng2022,...`.
- **The local C++ binary is required** even when sims run on HPC — the runner
  probes it on init. The symlink from step 1a covers this.

What to watch for in the log (once HPC returns):

```
3. PRIOR PREDICTIVE CHECK
  Per-observable prior predictive coverage:
    OUTSIDE: <obs>: obs=..., 90%CI=[...]
  Joint reachability (prior, sim within target empirical CI95):
    Least-jointly-reachable targets ...
```

`OUTSIDE` flags + reachability bottoms tell you which targets the change
affected. Compare to the pre-change baseline log to attribute movement to
your specific edit.

---

## Pitfalls / things we keep re-learning

- **Don't tune priors to match data.** See `feedback_no_prior_tuning.md`.
  Wrong priors → widen σ or fix the forward model. Don't shift μ to
  observed values.
- **Reachability ≠ prior PC.** Per `feedback_reachability_not_prior_coverage.md`,
  prior-PC misses are OK if reachable in the tail. Real failures are when
  observed data is unreachable under any prior draw.
- **Trace before recommending a fix.** Per `feedback_trace_before_proposing_fix.md`.
  Especially for analytical SS arguments — sim it first.
- **Worktree binary symlink invalidates pool caches if you rebuild.** The
  pool key folds in binary bytes; rebuilding `qsp_sim` in `cpp/sim/build/`
  orphans every pool that depended on the old binary across all worktrees.
- **`.compare_cache/` is gitignored** and not copied by `git worktree add` —
  copy it manually (step 1b) or accept that the next audit will re-run all
  components.
