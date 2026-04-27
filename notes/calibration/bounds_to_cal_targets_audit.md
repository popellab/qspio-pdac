---
date: 2026-04-27
status: audit complete; migration in progress
---

# Audit: qualitative bounds & qualitative tests → calibration targets + structural test layer

Methodology pivot: instead of maintaining a separate "qualitative bounds"
infrastructure, fold the literature-distribution content of each bound
into the calibration target framework. The PPC machinery in
`scripts/parameter_audit.py` handles validation for that role.

But the "qualitative tests" are bigger than the bounds — there are
~132 tests across 3 files, only ~50 of which actually depend on the
bounds YAML. The remaining ~82 are structural/dynamics validation
(Hill function audit, cascade coherence, treatment ordering,
counterfactual perturbations, regression guards) that PPC cannot
replace and that should survive the migration.

## Summary

| Group | Count | Disposition |
|---|---:|---|
| A — redundant with existing cal target | 16 | Drop bound; cal target already covers |
| B — static observable, no existing cal target | 2 | Construct vague-distribution cal target |
| D — dynamic/structural assertion (not a literature distribution) | 6 | Decide: convert to multi-timepoint cal target OR keep as direct pytest assertion |

Total 16 + 2 + 6 = 24.

## Group A — drop, redundant (16 bounds)

For each row: bound's information is already encoded by an existing
cal target with comparable or tighter empirical_data. The cal target
likelihood term during inference subsumes the bound; PPC checks the same
biology.

| Bound | Paired cal target | Source agreement |
|---|---|---|
| `cd8_exhaustion_fraction_min_diagnosis` | `cd8_exhausted_fraction_PDAC_deriv002` | both Shen2017 |
| `cd8_exhaustion_fraction_range` | `cd8_exhausted_fraction_PDAC_deriv002` | both Shen2017 |
| `cd8_treg_ratio_max_diagnosis` | `cd8_treg_ratio_PDAC_deriv002` | bound: Golesworthy2022; target: independent — same biology |
| `stromal_fraction_min_diagnosis` | `stromal_fraction_PDAC_deriv001` | both Erkan2012-area |
| `apc_maturation_max_diagnosis` | `apc_maturation_ratio_PDAC_deriv001` | both Hegde2020-area |
| `apc_maturation_min_diagnosis` | `apc_maturation_ratio_PDAC_deriv001` | both Hegde2020-area |
| `clinical_vegf_range` | `vegf_tissue_concentration_PDAC_deriv001` | bound: Haslene-Hox2014; target: independent |
| `mycaf_fraction_min` | `mycaf_fraction_of_caf_PDAC_deriv001` | both Elyada2019 |
| `icaf_fraction_range` | `icaf_fraction_of_caf_PDAC_deriv001` | both Elyada2019 |
| `apcaf_fraction_max` | `apcaf_fraction_of_caf_PDAC_deriv001` | both Elyada2019 |
| `m2_m1_ratio_range` | `m1_m2_ratio_PDAC_deriv001` (inverse) | bound: DiasCosta2022; target: same |
| `treg_fraction_min` | `treg_fraction_baseline_PDAC_deriv001`, `treg_fraction_cd4_PDAC_deriv001/002` | both Hiraoka2006 lineage |
| `treg_fraction_max_diagnosis` | `treg_fraction_baseline_PDAC_deriv001` | both Hiraoka2006 |
| `cd8_density_min_diagnosis` | `cd8_density_baseline_PDAC_deriv001` | both Jansen2021 (literally same paper) |
| `treg_density_max_diagnosis` | `treg_density_baseline_PDAC_deriv001` | both Liudahl/Sivagnanam2021 (same paper) |
| `ecm_fold_change_range_diagnosis` | `collagen1_protein_level_PDAC_deriv001` | bound: Tian2019; target: Xu2017 — same observable type |

**Action**: delete these from `tests/qualitative_bounds.yaml`. No new
cal-target work required. These two newly-added bounds
(`cd8_density_min_diagnosis`, `treg_density_max_diagnosis`) are
deletion candidates immediately — they were added to surface a pathology
the existing cal targets already encoded.

## Group B — construct vague cal target (2 bounds)

Static literature inequalities with no paired cal target.

### `caf_cancer_ratio_range` ([1, 5], Erkan2012)

PDAC has a 1:1 to 5:1 CAF:cancer-cell ratio. The model has CAF subtype
densities (iCAF, myCAF, apCAF) and cancer cell density (C1) as separate
species; the ratio is a derived observable.

**Construction**: cal target with observable
`(iCAF + myCAF + apCAF) / C1` at diagnosis. Lognormal empirical:
median ~2.5 (geometric mean of [1,5]), CI95 ~[1, 5]. Source: Erkan2012
(or extract a more recent specific quantification via maple).

**Effort**: ~30 min to construct YAML (no extraction); 1-2 hr if extracting from a paper for tighter distributional grounding.

### `tumor_diameter_range` ([2.5, 4.0] cm, Takahashi2018)

Tumor diameter at diagnosis. There's already an excluded cal target
`excluded/tumor_diameter_PDAC_deriv001.yaml` (median 3.0 cm, Tran 2022,
no CI95) — `exclusion_reason` is `None` in the YAML, so it was probably
parked. Either revive the excluded one with proper CI95, or construct
fresh from Takahashi2018.

**Construction**: Lognormal, median 3.0 cm, CI95 [2.0, 5.5] cm or
similar. Single-shot; no maple extraction needed.

**Effort**: ~30 min.

## Group D — dynamic/structural assertions (6 bounds)

These are NOT literature distributions — they're logical assertions
about how the model dynamics SHOULD behave. They don't fit the cal
target schema cleanly because there's no measured distribution to fit.

| Bound | Assertion |
|---|---|
| `tumor_dip_tolerance` | C1 should not dip below 95% of d0 during untreated progression |
| `tumor_no_regression_tolerance` | min(C1)/C1(d0) ≥ 0.99 untreated |
| `exhaustion_worsening_tolerance` | CD8 exhaustion fraction shouldn't improve untreated |
| `ecm_concentration_stability` | ECM/V_T ratio stable d0→d90 (structural; no longitudinal data) |
| `ecm_treatment_tolerance` | ECM ratio (treated/untreated) ≤ 1.5 (structural; no measurement) |
| `checkpoint_fold_increase_min` | k_C_Tcell_eff increases ≥ 2× post-nivo (structural) |

The rationale fields explicitly call several of these "structural guards
— no direct data exists." They're sanity checks on simulator output, not
calibration data.

**Two paths for D:**

1. **Convert to multi-timepoint cal targets** with constructed vague
   distributions encoding the inequality. E.g., `tumor_no_regression`
   becomes a cal target with observable `min(C1[t])/C1(0)`, lognormal
   centered at ~1.5 with CI95 lower bound ≥ 0.99. Same approach as B
   but on dynamic observables. Stretches the schema slightly.

2. **Keep as direct pytest assertions** on simulator output, in a
   separate `tests/model_dynamics_assertions.py` file (or similar).
   Cleaner separation of concerns: distributions in cal targets;
   logical invariants in tests.

**Recommendation**: path 2 for the 6 D bounds. They're structurally
different in kind from literature priors. Pytest assertions on
posterior-median (or posterior-predictive distribution) are cleaner
than constructing artificial cal targets. The PPC framework doesn't
naturally express inequality-over-trajectory checks; pytest does.

If we go with path 2, the migration becomes:
- Group A: 16 bounds deleted from YAML
- Group B: 2 bounds replaced by new cal target YAMLs in
  `calibration_targets/baseline_no_treatment/`
- Group D: 6 bounds re-implemented as direct pytest tests in a new
  `tests/test_model_dynamics_assertions.py`, fed by simulator output
  (not by `qual_bounds.yaml` plus a snapshot checker)
- `tests/qualitative_bounds.yaml` and the snapshot machinery in
  `tests/qualitative_bounds.py` retire

## Migration scope

| Phase | Effort | Output |
|---|---|---|
| 1: Delete Group A bounds from YAML, drop SNAPSHOT_OBSERVABLES entries | 30 min | smaller bounds yaml + py |
| 2: Construct Group B cal target YAMLs | 1-2 hr | 2 new cal targets in baseline_no_treatment/ |
| 3: Re-implement Group D as pytest assertions | 4-6 hr | new test file; logic ports cleanly |
| 4: Delete `qual_bounds.yaml`, `qualitative_bounds.py`, `test_qualitative_bounds.py`; remove snapshot bounds tests in `tests/scenarios/test_qualitative_behaviors.py` | 1 hr | retired infra |
| 5: Re-run `parameter_audit.py`, verify Group B targets show in PPC table | 1-2 hr (caches help) | confirmed PPC coverage |

Total: ~1-2 days of focused work, depending on how careful Group D
implementation is and whether maple extraction is wanted for B.

## Key implications

- **What "qual bound failure" means after migration**: PPC failure on
  the corresponding cal target. The diagnostic ladder
  (posterior-median fail vs tail fail; which targets conflict;
  log-likelihood contributions) applies cleanly because everything is
  now in one framework.
- **What the dynamics tests catch**: Trajectory-level pathologies
  (tumor regression, exhaustion improving, ECM blowing up under
  immunotherapy). Run against fitted-model simulations (posterior
  median or sampled draws), gate the OBED pipeline on passing.
- **`feedback_no_prior_tuning` continues to apply**: cal targets
  encode literature; we never tune priors against them or against
  bounds-now-targets. Inference does the work.

## Files

- Bounds inventory (this audit): generated by reading
  `tests/qualitative_bounds.yaml` via `load_bounds()`.
- Cal target inventory: `find calibration_targets/ -name "*.yaml"` minus
  `submodel_targets/` and `predictions/` and `to-review/` and `excluded/`.
- The two newly-added bounds (this session) are immediate Group A drops.

---

# Wider audit: all qualitative tests (132 tests, 3 files)

The bounds YAML is only one piece of the qualitative-testing surface.
A full inventory is required because:

- Many "qualitative tests" do not depend on the bounds YAML at all
  (Hill function audit, cascade coherence, counterfactual perturbations,
  regression guards) — these are independent structural validation.
- Some tests use bounds for *thresholds only* but test
  dynamics/ordering/relational properties that PPC cannot cover.

## Files

| File | Tests | Purpose |
|---|---:|---|
| `tests/test_qualitative_bounds.py` | 19 | Bounds YAML schema, DOI/PMID validation, snapshot checker tests |
| `tests/scenarios/test_qualitative_behaviors.py` | 68 | Single-point checks on posterior-median / fixture simulation |
| `tests/scenarios/test_qualitative_coverage.py` | 49 | Coverage-tier checks on prior-predictive ensemble (gh #57) |
| **Total** | **132** | |

## Per-file disposition

### `tests/test_qualitative_bounds.py` (19 tests)

All 19 retire when the bounds YAML retires.

| Class | N | Disposition |
|---|---:|---|
| TestBoundsSchema | 8 | DELETE — schema validation of bounds YAML |
| TestDOIValidation | 1 | DELETE — bounds-source DOI lookup |
| TestPMIDValidation | 1 | DELETE — bounds-source PMID lookup |
| TestSnapshotChecker | 9 | DELETE — tests snapshot-checker infrastructure |

**→ 19 deletions, no rework.**

### `tests/scenarios/test_qualitative_behaviors.py` (68 tests)

| Class | N | Uses BOUNDS | Disposition |
|---|---:|:---:|---|
| TestQualitativeBehaviorPrereqs | 4 | No | KEEP — file-existence checks |
| TestBaselineTME | 6 | Yes | DROP — biology covered by cal target PPC (M2 dominance, exhaustion, CD8/Treg ratio, myCAF, stromal fraction, M2/M1 ratio) |
| TestTemporalDynamics | 3 | Yes | KEEP/INLINE — tumor regression, exhaustion-worsening; thresholds inlined |
| TestTreatmentResponse | 3 | No | KEEP — checkpoint Hill function relational |
| TestGvaxCascadeFixes | 6 | No | KEEP — historical regression guards (cDC1 antigen transfer, niche-scaled fix etc.) |
| TestDirectionalPerturbations | 5 | No | KEEP — counterfactual mechanism tests (TGFb/CXCL12/IL10/ECM/IFNg blockade) |
| TestHillFunctionAudit | 4 | No | KEEP — Hill operating points at baseline |
| TestTreatmentHillFunctions | 1 | No | KEEP — Hill changes under treatment |
| TestHillFunctionIQR | 1 | No | KEEP — analytical Hill IQR |
| TestClinicalSpeciesRanges | 1 | No | KEEP — VEGF clinical range (gh #66) |
| TestCascadeCoherence | 4 | No | KEEP — coupled-pathway co-variation under perturbations |
| TestParameterSensitivity | 1 | No | KEEP — smoke test |
| TestCellComposition | 6 | Yes | DROP — covered by cal target PPC (CAF/cancer ratio, treg fraction, etc.) |
| TestProgressionDirection | 2 | Yes | KEEP/INLINE — directional tests on dynamics |
| TestTreatmentVsUntreated | 5 | Yes | KEEP/INLINE — treatment effects (CD8 expansion, Treg depletion, etc.) |
| TestProgressionTimeSeries | 3 | Yes | KEEP/INLINE — temporal directional tests |
| TestTreatmentCascadeOrdering | 5 | Yes | KEEP/INLINE — temporal ordering checks |
| TestTreatmentTimeSeriesComparison | 5 | No | KEEP — direct treatment-vs-untreated comparisons |
| TestSnapshotBoundsChecker | 3 | Yes | DELETE — checker infrastructure retires |

Summary:
- **DELETE: 3** (TestSnapshotBoundsChecker)
- **DROP — PPC subsumes: 12** (TestBaselineTME 6 + TestCellComposition 6)
- **KEEP/INLINE — uses BOUNDS thresholds, but test logic survives: 18** (TestTemporalDynamics + TestProgressionDirection + TestTreatmentVsUntreated + TestProgressionTimeSeries + TestTreatmentCascadeOrdering)
- **KEEP as-is — independent of bounds: 35**

### `tests/scenarios/test_qualitative_coverage.py` (49 tests)

| Class | N | Uses BOUNDS | Helpers | Disposition |
|---|---:|:---:|---|---|
| (module-level) | 4 | mixed | coverage | mixed: 1 keep (mycaf>icaf), 3 keep/inline |
| TestBaselineSnapshots | 11 | Yes | coverage | DROP — overlaps PPC (coverage versions of TestBaselineTME) |
| TestProgressionTolerances | 4 | Yes | coverage | KEEP/INLINE — coverage of progression dynamics |
| TestTreatmentResponseCoverage | 3 | Yes | cov+rel | KEEP/INLINE — coverage of treatment effects |
| TestTreatmentMonotonicity | 3 | No | rel | KEEP — relational ensemble checks |
| TestGvaxCascadeFixes | 5 | No | cov+rel | KEEP — coverage version of regression guards |
| TestTreatmentVsUntreated | 4 | No | rel | KEEP — relational ensemble |
| TestTreatmentCascadeOrdering | 3 | No | rel | KEEP — ordering ensemble |
| TestTreatmentTimeSeriesComparison | 5 | No | rel | KEEP — time-series ensemble |
| TestHillFunctionAudit | 3 | No | coverage | KEEP — Hill audit ensemble |

Summary:
- **DROP — overlaps PPC: 11** (TestBaselineSnapshots)
- **KEEP/INLINE — uses BOUNDS thresholds, dynamics: 7** (TestProgressionTolerances + TestTreatmentResponseCoverage + 3 module-level)
- **KEEP as-is — independent: 31**

## Aggregate disposition

| Disposition | N | What it means |
|---|---:|---|
| DELETE — bounds infra retires | 22 | All of `test_qualitative_bounds.py` (19) + TestSnapshotBoundsChecker (3) |
| DROP — covered by cal target PPC | 23 | TestBaselineTME, TestCellComposition, TestBaselineSnapshots |
| KEEP/INLINE — uses BOUNDS thresholds but tests dynamics/structure | 25 | Inline numerical thresholds OR move to small `tests/dynamic_assertions.yaml` |
| KEEP as-is — independent of bounds yaml | 62 | Hill audit, cascade coherence, regression guards, perturbations, treatment cascade |

Total: 22 + 23 + 25 + 62 = **132**.

## What "KEEP/INLINE" means

These 25 tests do things like:

```python
threshold = BOUNDS["tumor_no_regression_tolerance"].lower
assert ratio > threshold
```

They use the bounds YAML purely as a numerical-threshold registry, not
for the literature/provenance machinery. Two reasonable approaches:

1. **Inline the threshold**: `assert ratio > 0.99`. Simple. Loses the
   "edited bound = updated test" linkage but the threshold is implicit
   in the test's purpose anyway.

2. **Small test-thresholds YAML** (e.g., `tests/dynamic_assertions.yaml`)
   with just `bound_id: threshold: rationale:` schema — much smaller
   than `qual_bounds.yaml`, no DOI/source machinery. Tests load it via
   a single helper. Cleaner if we expect to keep tuning thresholds.

Path 1 is cheaper. Path 2 is more maintainable if we expect frequent
threshold adjustment. Either is fine; I'd default to Path 1 unless
there's a reason to keep the indirection.

## Updated migration scope

| Phase | Effort | Output |
|---|---|---|
| 1: Identify Group A bounds, drop their `SNAPSHOT_OBSERVABLES` entries, delete from YAML | 30 min | bounds yaml shrinks 24→8 (B + D groups) |
| 2: Construct Group B cal targets (caf_cancer_ratio, tumor_diameter) | 1-2 hr | 2 new YAMLs in baseline_no_treatment/ |
| 3: Inline thresholds in 25 KEEP/INLINE tests; remove `BOUNDS[...]` lookups | 2-3 hr | Tests no longer depend on bounds YAML |
| 4: Delete 23 DROP tests (TestBaselineTME, TestCellComposition, TestBaselineSnapshots — covered by PPC) | 1 hr | Test file shrinks |
| 5: Delete 22 infra tests + retire qual_bounds.{yaml,py}, test_qualitative_bounds.py | 1 hr | Bounds infra retires |
| 6: Re-implement 6 Group D dynamics-bounds (currently in qual_bounds.yaml) as direct pytest assertions in `tests/test_model_dynamics_assertions.py` (or merge into test_qualitative_behaviors.py) | 4-6 hr | Group D logic preserved without YAML schema |
| 7: Run `parameter_audit.py`, verify Group B cal targets in PPC | 1-2 hr | Verified |

Total: 1.5-2.5 days of focused work.

## Important: KEEP-as-is tests are still valuable

The 62 KEEP-as-is tests (and the 25 KEEP/INLINE after migration, total
**~87 surviving qualitative tests**) cover things that PPC and cal
target inference cannot:

- **Hill function operating regimes** — saturation, dynamic-range,
  dead-zone audits across baseline and treatment.
- **Counterfactual perturbations** — TGFb blockade increases iCAF
  fraction; CXCL12 blockade increases CD8 infiltration; IL-10 blockade
  shifts macrophage polarization. Mechanistic-pathway tests.
- **Cascade coherence** — coupled pathways co-vary under blockade.
- **Treatment cascade ordering** — GVAX cells decay → mAPC peaks → CD8
  infiltrates → tumor shrinks, in correct temporal sequence.
- **Regression guards** — historical bug fixes (cDC1 antigen transfer,
  niche-scaled CAF carrying capacity) that should not regress.

**These remain the structural model validation layer.** Cal target PPC
checks "does the model produce values consistent with literature
distributions"; the surviving qualitative tests check "does the model
behave like the right kind of dynamical system." Different jobs, both
needed.

## Recommendation

Proceed with the migration in the order above. The end state is:

- **Calibration targets + parameter_audit PPC**: distributional fits to
  literature data. Single inference framework for "did the model match
  literature?" Reviewer-defensible.
- **Surviving qualitative tests** (≈87): structural/dynamics/ordering
  assertions on simulator output. These run against fitted-model
  simulations and gate the OBED/clinical-prediction pipeline.
- **No more bounds YAML, no more snapshot-checker layer.**

Migration touches ~70 tests (22 delete + 23 drop + 25 inline + ~6 group
D assertions to add). The remaining 62 stay untouched.
