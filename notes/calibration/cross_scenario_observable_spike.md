---
status: design spike (Phase D-2 prerequisite)
date: 2026-04-27
author: Claude (with Joel)
owner_decision_required: yes
supersedes_section: qualitative_to_calibration_migration_plan.md §"Phase D – Cross-scenario observables — DESIGN DECISION" (the original D1/D2 framing)
---

# Cross-scenario observable design spike

## TL;DR

**Recommendation: Option D3 (post-process composer over the aligned scenario_meta dict).** D3 emerges from re-reading the actual sbi_runner code: scenarios are *already* sample_index-aligned and concatenated row-for-row before the joint NaN filter. A cross-scenario observable is therefore a function over the aligned `{scen_name: x_scen}` dict, evaluated **after** per-scenario `compute_test_statistics_batch` has run. No simulator-side change, no `compute_test_statistics_batch` signature change, no schema change to per-scenario cal targets. ~2-3 days of plumbing, fits cleanly into the existing pipeline. Detailed cost / risk comparison against D1 and D2 below.

D2 is still viable but pays a much larger engineering bill (touches `yaml_loader`, the derive worker, `CppSimulator`, the test-stats CSV cache key, the audit, and the multi-scenario workflow's joint NaN filter). The D2 cost is mostly invariant whether you have 5 cross-scenario targets or 50, so it only pencils out if the cross-scenario cohort grows past the ~25-30 estimated in the migration plan.

D1 (simulator-side derived species; run blocked + unblocked inside one sim) is rejected: it doubles per-sim cost, doesn't fit cleanly into the C++ scenario-YAML model, and the "derived species" abstraction is awkward when the perturbation is a parameter override rather than a species transformation.

## Why this spike is needed

The original migration plan (qualitative_to_calibration_migration_plan.md §"Phase D — Required infrastructure 2") proposed two options:
- **D1**: simulator-side derived species (one combined counterfactual sim emits ratio observable)
- **D2**: cal-target schema extension (observable receives a dict of `{scenario: species_dict}`)

…and recommended D2 with "~1-2 weeks engineering". That estimate predated the actual scenario-alignment plumbing that landed in sbi_runner.py during Phase B (see commit `0553fab` and the `shared_idx` block at sbi_runner.py:688-720). With that alignment in place, a third option opens up that the original framing missed.

## What we actually need a cross-scenario observable to do

The Phase D-2 cohort (~25-30 cal targets) has two flavors:

1. **Counterfactual fold-changes**: "iCAF fraction with TGFb blockade vs baseline" — observable = ratio of iCAF density between two scenarios at the same time point and same θ.
2. **Treatment-vs-untreated comparisons**: "tumor diameter at d90 with GVAX vs without" — observable = ratio across `gvax_neoadjuvant_longterm` and `clinical_progression_longterm` at the same θ.

Both reduce to: **given θ, evaluate observable f on `species_dict_A` from scenario A and `species_dict_B` from scenario B, return a scalar**.

Crucially, this is a function over **already-computed scenario outputs**, not over raw simulation timeseries. The species_dict could be replaced by a precomputed within-scenario observable from each side. That observation is what makes D3 feasible.

## Architectural facts the spike depends on

(Verified by reading the code today — see line refs.)

1. **Per-scenario CppSimulators run independently** with the same theta pool seed. `sbi_runner.py:573` instantiates one `CppSimulator` per scenario; `sbi_runner.py:610` and `:627` run them sequentially. Each emits its own `(theta, x_scen)` and `target_df_scen`.

2. **Cross-scenario row alignment is already a hard invariant** post-Phase B. `sbi_runner.py:688-720` intersects `sample_index` across scenarios; after this block, `scenario_meta[scen]['x_raw']` rows are the same θ across scenarios.

3. **Cal-target YAMLs are scoped to one scenario today.** `yaml_loader.load_calibration_targets()` (qsp-hpc-tools yaml_loader.py:99) returns a single `test_stats_df` and is called per-scenario via `CppSimulator.test_stats_csv`. Schema has no scenario field.

4. **`compute_test_statistics_batch`** (qsp-hpc-tools derive_test_stats_worker.py:121) takes one `sim_df` (one scenario's parquet) and one `test_stats_df`. It emits `(n_sims, n_test_stats)`. No multi-sim_df form exists.

5. **Test-stats CSV is part of the pool cache key.** Per the comment at yaml_loader.py:37-43, "the HPC test-stats pool is keyed by `compute_test_stats_hash(csv)` and any schema change invalidates every existing derived-stats cache." A schema change (D2) re-derives the stats column for every existing pool — manageable but painful.

6. **Per-scenario joint NaN filter is `axis=0` over rows.** Cross-scenario observables computed from per-scenario results inherit the joint NaN mask automatically — if either scenario's input went NaN for a θ, the cross-scenario observable is NaN for that row, which is the desired semantic.

## Three options, scored

### D1 — Simulator-side derived species

**Idea**: Run a "counterfactual" scenario YAML that internally simulates two model copies (blocked, unblocked) on the same θ, emit `ratio` as a derived species column in the parquet. Cal target is normal-shape, scoped to the new scenario.

**Touchpoints**:
- C++ qsp_sim: requires running two parameter sets in one sim and emitting derived columns. **Major rework**.
- Scenario YAML schema: needs a "counterfactual_overlay" block.
- `evolve_to_diagnosis` cache: would need to handle two parameter sets per θ.

**Cost**: ~2 weeks, mostly C++ side. **Doubles per-sim wall-clock** for the counterfactual scenarios.

**Pros**: cal-target schema unchanged.
**Cons**: cost; "derived species" is the wrong primitive for parameter overrides; HPC pool layout breaks (two parameter sets per row).

**Rejected.**

### D2 — Schema extension: cal target receives `{scenario: species_dict}`

**Idea**: Cal-target YAML grows a `scenarios: [A, B]` field. Observable signature changes to `compute_observable(time_dict, species_dict_dict, _constants, ureg)`. Test-stats CSV grows a `scenarios` column. `compute_test_statistics_batch` accepts a dict of `{scen: sim_df}`.

**Touchpoints** (concrete file list):
- `maple/src/maple/core/calibration/calibration_target_models.py` — schema change to allow scenario list; observable validator update.
- `qsp-hpc-tools/qsp_hpc/calibration/yaml_loader.py` — add scenarios column; wrapper-code generator handles dict-of-dicts; CSV column set widens (cache invalidation, see fact #5).
- `qsp-hpc-tools/qsp_hpc/batch/derive_test_stats_worker.py:121` — `compute_test_statistics_batch` accepts `Dict[str, pd.DataFrame]` and the `species_plan` becomes per-scenario.
- `qsp-hpc-tools/qsp_hpc/cpp/cpp_simulator.py` — needs a multi-scenario simulator construct, OR we keep per-scenario simulators and the worker is invoked outside them. Probably the latter, but then `CppSimulator.test_stats_csv` no longer fully describes the work.
- `pdac-build/workflows/sbi_runner.py:632-720` — joint NaN filter has to know which observables are cross-scenario.
- Audit (`scripts/parameter_audit.py` & `qsp-inference`'s PPC sections): assumes test stats are per-scenario.

**Cost**: ~1-2 weeks, touching 4 repos.

**Pros**: clean abstraction, reusable once paid for.
**Cons**: cache invalidation across all existing pools; multi-repo schema migration; per-scenario cal targets pay zero cost for the new field but still see the schema change.

### D3 — Post-process composer (recommended)

**Idea**: Cross-scenario observables are a separate object type — `CrossScenarioObservable` — composed *after* per-scenario `compute_test_statistics_batch` has run. They consume the aligned `scenario_meta[*]['x_raw']` dict (sample-index-aligned per fact #2) and emit one column appended to the concatenated `x` matrix.

**Schema sketch** (new YAML directory: `calibration_targets/cross_scenario/<observable_id>.yaml`):

```yaml
cross_scenario_target_id: tumor_diameter_fold_gvax_vs_untreated_d90
inputs:
  - scenario: clinical_progression_longterm
    test_statistic_id: tumor_diameter_day_90  # must exist in that scenario's per-scenario cal targets OR be added as a prediction target
    role: denominator
  - scenario: gvax_neoadjuvant_longterm
    test_statistic_id: tumor_diameter_day_90
    role: numerator
observable:
  code: |
    def compute(inputs, ureg):
        return inputs['numerator'] / inputs['denominator']
  units: dimensionless
empirical_data:
  median: [1.05]
  ci95: [[0.80, 1.35]]
  sample_size: nan
provenance: ...  # same calibration_target provenance schema
```

**Touchpoints** (concrete and minimal):
- New file: `qsp-hpc-tools/qsp_hpc/calibration/cross_scenario_loader.py` — loads the YAMLs, emits a `cross_scenario_df` parallel to `test_stats_df`.
- New function: `compute_cross_scenario_statistics(scenario_meta, cross_scenario_df, ureg) -> np.ndarray (n_sims, n_cross_targets)`. Reads each input row out of `scenario_meta[scen]['x_raw']` by `test_statistic_id`, calls the composer, fills NaN if any input is NaN.
- `pdac-build/workflows/sbi_runner.py`: insert the composer call between alignment (`sbi_runner.py:720`) and the per-observable NaN audit, then concatenate cross-scenario columns onto each scenario's `x_raw`. Or, cleaner, treat cross-scenario columns as their own pseudo-scenario block in the final concatenation at sbi_runner.py:860.
- `parameter_audit.py` / qsp-inference PPC: cross-scenario observables come through as additional columns in the same long-format CSV, identified by a `is_cross_scenario` marker. Audit's coverage tables don't need to know the difference; PRCC / shap views can group them separately.
- `maple`: optional — if we want maple-extracted provenance for cross-scenario YAMLs, we'd add a sibling `CrossScenarioCalibrationTarget` model. Can defer; first round can be hand-authored since perturbation literature claims are usually inequality-shaped rather than primary data.

**Cost**: ~2-3 days plumbing + ~1 day per ~10 cal targets. Total Phase D-2 work shrinks because the infra cost is small and the YAML authoring is the same regardless of option.

**What changes that originally drove the D2 recommendation**:
- The original argument for D2 was "Option D1 doubles simulation cost; D2 is the only clean abstraction". D3 was missed because it's neither simulator-side (D1) nor schema-extension (D2) — it lives in the post-process layer that didn't exist when the migration plan was authored. Phase B added the cross-scenario alignment block (`shared_idx`) for the joint NaN filter, and that same alignment is exactly what cross-scenario observables need.

**Pros**:
- Per-scenario cal-target schema, yaml_loader, derive worker, and pool cache keys are **unchanged** (no cache invalidation).
- Cross-scenario observables don't need to re-run any simulation — they're a function over already-computed per-scenario outputs.
- Composer is testable in isolation (pure function on a small dict).
- Maps naturally onto Phase B / E1's existing per-scenario "tumor_diameter_day_90" cal targets — they double as inputs to the cross-scenario observable.

**Cons / risks**:
- Requires that every input to a cross-scenario observable already exists as a per-scenario test_statistic_id (calibration or prediction). For perturbation scenarios specifically, this means we'd need a `tumor_diameter_day_90` etc. as a *prediction* target in the perturbation scenario, not a calibration target — which is fine since the perturbation scenario has no measurement. **Action**: spec out the prediction-target side when Phase D-2 starts.
- Cross-scenario observables can't see the full timeseries; only the per-scenario summary. For d90 fold ratios, fine. For more elaborate temporal compositions ("time-to-50%-tumor-shrinkage with vs without GVAX"), the per-scenario observable would need to emit the time itself as a scalar test statistic first. **Action**: keep cross-scenario composers operating on scalar inputs; if a future observable needs the full per-sim timeseries from two scenarios, escalate to D2 *for that subset*.
- The YAML "calibration_target" provenance schema doesn't quite fit since the input is a derived ratio not a primary measurement. We can either (a) extend `CalibrationTarget` with an optional `composition` block (small change to maple) or (b) define a sibling `CrossScenarioCalibrationTarget` model. (b) is cleaner.

## Decision matrix

| Axis | D1 | D2 | D3 |
|---|---|---|---|
| Engineering cost | ~2 weeks (C++) | ~1-2 weeks (4 repos) | ~2-3 days (1 repo + 1 helper file) |
| Per-sim wall-clock impact | 2× counterfactual scenarios | none | none |
| Pool cache invalidation | yes (new scenario) | yes (test-stats CSV column set) | no |
| Multi-repo schema migration | C++ side | maple + qsp-hpc-tools + pdac-build + audit | qsp-hpc-tools + pdac-build only |
| Reusable for non-fold cross-scenario observables (e.g. timeseries-level) | partial | yes | only for scalar compositions |
| Affects existing per-scenario cal targets | no | yes (schema field, even if unused) | no |
| Time to first working cross-scenario target | ~3 weeks | ~2 weeks | ~3-4 days |

D3 dominates D1 on every axis. D3 dominates D2 except on the "timeseries-level cross-scenario composers" row, which we don't need for the Phase D-2 cohort identified in the migration plan.

## Recommended path

1. **Land D3** as a 3-4 day sprint:
   1. Sibling YAML schema in maple (`CrossScenarioCalibrationTarget`).
   2. `cross_scenario_loader.py` + `compute_cross_scenario_statistics` in qsp-hpc-tools (one new file, ~150 lines).
   3. Wire into `sbi_runner.py` between alignment and concatenation (~30 lines).
   4. Add the perturbation scenarios as **prediction-only** scenarios (the 5 already in the migration plan: tgfb, cxcl12, il10, ecm, ifng blockade); their per-scenario "calibration_targets" dirs are empty, but they emit prediction targets that feed cross-scenario observables.
   5. Author 2-3 canonical cross-scenario cal targets to validate the wiring (e.g. iCAF fraction TGFb-blockade vs baseline, tumor diameter d90 GVAX vs untreated).

2. **Defer to D2 only if** a future cross-scenario observable genuinely needs the full per-sim timeseries from both scenarios. Document the escape hatch in this note's "Cons / risks" section.

3. **Update qualitative_to_calibration_migration_plan.md** §"Phase D — Required infrastructure 2" to point at this spike, mark D2 as deferred, and re-cost Phase D-2 from "1-3 weeks" down to "1 week" (3-4 days infra + ~3 days authoring 25-30 cal targets, half of which already exist in the migration plan as inlined thresholds).

## Open questions for owner

1. **Provenance for cross-scenario targets**: most counterfactual claims in the literature are qualitative ("TGFb blockade increases tumor T-cell infiltration"). Translation to a vague distribution (median 1.5, CI95 [1.1, 3.0]) is the same epistemic move as the mechanistic-prior cal targets we just landed in Phase E1. Are we comfortable applying that pattern at cross-scenario scale, or do we want a tighter rule for what qualifies?

2. **Perturbation scenarios as prediction-only vs calibration**: the 5 blockade scenarios have no real-patient measurement (you can't run a TGFb-blockade-only PDAC patient). They're purely model-counterfactuals. D3 is fine with that — they're prediction-only scenarios that *participate* in cross-scenario observables but contribute no per-scenario cal targets themselves. Good with this framing?

3. **Does the perturbation scenario count for HPC budget sizing?** Each blockade scenario is one extra `run_hpc(N)` call, sequentially, after the warm evolve cache populates. Should be a few minutes per scenario at production N. Confirm we're OK adding 5 sequential scenarios to the production SBI run when D-2 lands.

## References

- Migration plan: `notes/calibration/qualitative_to_calibration_migration_plan.md` §Phase D
- Aligned scenario_meta plumbing: `pdac-build/workflows/sbi_runner.py:688-720` and `:860`
- Per-scenario test-stats worker: `qsp-hpc-tools/qsp_hpc/batch/derive_test_stats_worker.py:121`
- Cal target loader: `qsp-hpc-tools/qsp_hpc/calibration/yaml_loader.py`
- Existing within-scenario fold targets shipped in Phase E1: `calibration_targets/mechanistic/{gvax,gvax_nivo}_neoadjuvant_longterm/tumor_diameter_fold_d90_*_mechanistic.yaml` — same shape but observable scoped to one scenario; D3 cross-scenario versions would compute the ratio across two scenarios for the same θ instead.
