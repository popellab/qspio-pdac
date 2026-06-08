# Structural-outlier autonomous loop — protocol

Operating protocol for the hands-off loop fixing the 9 estimator-independent
calibration misses in `notes/calibration/structural_outlier_worklist.md`. Each loop
iteration follows this. Read the companion runbook
`notes/workflows/iterative_model_debugging.md` (and `model_debugging_wisdom.md`)
before any model-side change — most wrong paths are already documented there.

## Goal & baseline

Move targets from outside → inside the model-predicted 90% CI without degrading the
rest. Reference baseline to beat: the MAF run at
`figures/sbi_multi_nkpin_30k_maf/diagnostics/posterior_predictive_coverage.csv`
= **52/61 inside** (9 outside). Total coverage must never regress; a fix that pulls
one target in while dropping others fails and is rolled back.

## Governance (hard rules)

1. **Every biological change is its own commit with a biological justification.**
   Biological = anything in `calibration_targets/**`, `core/modules/*.m`,
   `parameters/parameters_PDAC.m`, `scripts/immune_oncology_model_PDAC.m`,
   `parameters/pdac_priors.csv`, or `notes/calibration/submodel_priors.yaml`. The
   commit message must state *why the change is biologically supported* — the
   mechanism, the literature/source, and the trace/reachability evidence. No bundling
   unrelated biological edits.
2. **Commit often, small, on this branch** (`feature/structural-outlier-loop`) so any
   step is trivially revertable. Roll back rather than patch-over when a gate fails.
3. **Trace before editing.** Per the runbook, run a forward trace / reachability check
   to justify a change *before* making it — never on analytical reasoning alone.
4. **No editing submodel-target σ or observation noise to chase coverage** — those are
   data. (Widening `pdac_priors.csv` σ and, for genuine OOM-scale errors, shifting a
   CSV-only median ARE allowed — see Allowed moves.)

## Allowed moves (in preference order — cheapest/most-principled first)

1. **Fix a unit / mapping / denominator bug** in a calibration-target `compute_observable`
   or `derive_distribution`. Pool-preserving (only the test-statistic recompute changes).
   Strongest move when the gap is a clean OOM-ish ratio. Runbook §"sanity-check for unit bugs".
2. **Widen σ on a CSV-only prior param** (no `submodel_priors.yaml` entry) when
   reachability says obs is reachable in the prior tail. Pool-invalidating (fresh sims).
3. **Shift the median on a CSV-only prior param** only for a genuine OOM-scale error
   (obs unreachable at any draw AND off by ≥1 order of magnitude — the prior was simply
   centered on the wrong scale). Pool-invalidating. Document the scale argument.
4. **Re-source / fix a submodel target** (its forward model, inputs, or `marginal`) then
   `regen_submodel_priors.py --invalidate <param>`. For submodel-anchored params, editing
   the CSV is a no-op (σ is shadowed) — this is the only legitimate prior route.
5. **Model-code mechanism change** (`*_module.m` / params) — last resort, only when a
   trace proves the obs is unreachable under any prior because a mechanism is missing or
   mis-gated. Requires `make refresh-cpp` + `make parity` and a full re-sim. Gate-heavy.

## Per-iteration loop

1. **State.** `git log --oneline -5`; read current coverage + which targets are still
   outside from the latest run's `posterior_predictive_coverage.csv`. Pick the active
   target per the order below.
2. **Audit cheap context first.** For the active target: read its cal-target YAML
   (observable formula + units). If a driver is submodel-anchored, run
   `scripts/audit_submodel_target_context.py <param> --realized-target <yaml>` for
   marker/context mismatch before any model work.
3. **Trace.** `scripts/trace_at_posterior_overlay.py` (cloud, sweep, or `--split-by`)
   to see the actual posterior behavior and localize the binding gate. Use the
   compounding-gate / required-rate-gap analysis (runbook §3 diagnostic patterns).
4. **Classify via reachability.** `scripts/local_prior_pc_smoke.py --scenario <s>
   --targets <stem>` (or the HPC prior-PC joint-reachability log):
   - obs reachable in tail (≥5% in CI95) → prior-side move (widen σ / re-source submodel).
   - obs unreachable (<5%) + OOM-scale → median shift (CSV-only) or unit-bug fix.
   - obs unreachable + not scale → structural model change (mechanism).
5. **Make the cheapest legitimate move** per Allowed moves.
6. **Verify.** Pool-preserving change → re-run the test-stat / PPC against the existing
   pool. Prior/model change → scoped SBI re-fit (start baseline-only / fewer sims;
   the keystone touches all 4 scenarios). Then `plot_ppc_compare.py --pre-run-dir
   <baseline> --post-run-dir <new>` to see which targets flipped.
7. **Gate** (see Metrics). All pass + active target moved in + total didn't regress →
   commit (biological justification). Any fail → `git checkout -- <files>` / reset, log
   the dead end in the worklist, move on.
8. **Schedule the next iteration.**

## Metrics / gates (what to test against)

USE:
- **PPC coverage** — `figures/<run>/diagnostics/posterior_predictive_coverage.csv`
  (`in_90ci`, `p_value`). Primary objective; total must not regress.
- **OVL / Δlogscore** — `scripts/plot_ppc_grid.py` (and `plot_ppc_compare.py` for flips).
- **Reachability** — `scripts/local_prior_pc_smoke.py` / HPC joint-reachability log. The
  widen-vs-structural discriminator.
- **Parity** — `make parity` after any `refresh-cpp` (MATLAB↔C++ correctness gate).
- **Simulates without crashing** — `evolve_to_diagnosis` must not CVODE-crash at the
  posterior (submodel-median-underflow trap).

DO NOT USE at this stage (per user): `tests/qualitative_bounds.yaml` and the
qualitative-behavior / general pytest suites. A light YAML-load/schema check after
editing a cal-target file is fine to avoid shipping a broken file, but it is not a
fitness gate.

## Cost awareness

- **Pool-preserving** (cal-target formula, test-stat recompute): ~minutes. Prefer these.
- **Pool-invalidating** (priors CSV change, model-code → `refresh-cpp`): fresh sims,
  ~20-30 min+ each. Justify with a trace + reachability before paying.
- Exhaust cheap traces/reachability to *decide and justify* before any rebuild/re-sim.

## Target order (keystone-first)

1. **IL-10 baseline** (`PDAC_IL10`, 31× low) — likely a unit/mapping bug; cheap,
   pool-preserving, best proof-of-concept. Do first.
2. **Keystone: tumour_fold** (both arms; model grows, data shrinks) — the treatment
   under-response. Trace the killing/response gain; this likely cascades.
3. **Re-check the downstream cluster** after the keystone: cd8_fc, ifng_rises,
   mdsc_expands, exhaustion_worsens — several may move inside on their own. Only work
   the residual.
4. Whatever remains is the genuine independent structural list.

## Decision log

Append a one-line entry per iteration to the worklist (target, reachability verdict,
move made or dead-end, coverage before→after) so backtracking is informed.
