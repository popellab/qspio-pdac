---
date: 2026-04-27
status: proposed; awaiting Phase A kickoff
supersedes: notes/calibration/bounds_to_cal_targets_audit.md (which becomes the per-bound detail reference)
---

# Migration plan — qualitative tests → single calibration framework

## TL;DR

The repository currently maintains three parallel validation frameworks:

1. **Calibration targets + parameter_audit PPC** (literature distribution fits)
2. **Qualitative bounds + snapshot checker** (literature inequality thresholds)
3. **Qualitative behavior tests + coverage tier** (structural/dynamics/ordering invariants)

The goal of this migration is to **collapse all three into one
framework** centered on calibration targets, with a small auxiliary
restriction-phase filter for parameter-validity preconditions. The
single framework is principled (Bayesian inference using literature as
data, not as priors), reviewer-defensible (one canonical source of
truth for "what should the model do"), and avoids the prior-tuning
methodology debates that consumed the previous ~2 weeks of work.

The migration is phased:
- **Phase A (1-2 days)**: drop redundant bounds; surviving bounds become cal targets. Bounds YAML retires.
- **Phase B (2-3 days)**: treatment cascade ordering tests → multi-timepoint cal targets.
- **Phase C (2-3 days)**: Hill function audit → restriction-phase filter module.
- **Phase D (1-3 weeks)**: counterfactual perturbations + regression guards → cross-scenario fold-change cal targets. Largest phase, highest payoff for unification.

End state: ~50-60 new cal target YAMLs, ~5-10 new perturbation
scenarios, 1 new restriction-filter module, **zero qualitative-test
files**, **zero qual_bounds.yaml**.

## Motivation

The prior-tuning debate over the past sprint surfaced a structural
issue: maintaining bounds and cal targets as separate validation roles
creates double-dipping, Goodhart-on-coverage-metric, and OBED
miscalibration risks. The cleanest resolution is to make every literature
observation play exactly one statistical role — and that role should be
calibration target / likelihood data, not prior.

A second observation: the qualitative-test surface is ~5x larger than
the bounds YAML (132 tests vs 24 bounds). Many of these tests are
counterfactual / structural / dynamic invariants that PPC cannot replace
but that *can* be folded into calibration as cross-scenario or
multi-timepoint cal targets. By doing so, the model's structural
correctness becomes part of its likelihood, not part of a separate test
suite to maintain.

Companion methodology notes:
- `cd8_treg_fix_proposal.md` — path A (sanity check + fix root causes) vs metric tuning
- `bounds_to_cal_targets_audit.md` — per-bound disposition + full qual-test inventory

## End state vision

Three things remain:

1. **`calibration_targets/` directory** — distribution fits for literature
   observations. Includes:
   - Static-snapshot targets (existing) — TME densities, ratios at diagnosis
   - Treatment-endpoint targets (existing) — d21 GVAX/nivo observables
   - Multi-timepoint targets (new) — cascade ordering at d3/d7/d14/d21
   - Cross-scenario fold-change targets (new) — perturbation responses

2. **`scripts/parameter_audit.py` PPC report** — single source of truth for "did the model match literature?" Posterior-median PPC + tier-coverage statistics.

3. **`restriction_filters/` module** (new) — parameter-validity preconditions: evolve_to_diagnosis convergence (existing), Hill function operating regimes (new), other structural sanity rules. These are **hard filters** on the prior, not calibration data.

Retired:
- `tests/qualitative_bounds.yaml` and `tests/qualitative_bounds.py`
- `tests/test_qualitative_bounds.py`
- `tests/scenarios/test_qualitative_behaviors.py`
- `tests/scenarios/test_qualitative_coverage.py`
- `tests/scenarios/_coverage.py` (coverage assertion helpers)
- ~132 qualitative tests

## Current state inventory

132 qualitative tests across 3 files:

| File | Tests | Role |
|---|---:|---|
| `tests/test_qualitative_bounds.py` | 19 | bounds YAML schema + snapshot checker tests |
| `tests/scenarios/test_qualitative_behaviors.py` | 68 | single-point checks on posterior-median sim |
| `tests/scenarios/test_qualitative_coverage.py` | 49 | coverage-tier checks on prior-predictive ensemble |

Disposition by category:

| Category | N | Destination |
|---|---:|---|
| Bounds-infra tests | 22 | DELETE with bounds YAML (Phase A) |
| Static-snapshot biology (TestBaselineTME, TestCellComposition, TestBaselineSnapshots) | 23 | DROP — already covered by cal target PPC (Phase A) |
| Multi-timepoint dynamics + ordering (TestProgressionDirection, TestTreatmentCascadeOrdering, etc.) | 25 | Migrate to multi-timepoint cal targets (Phase B) |
| Hill function operating regimes (TestHillFunctionAudit + variants) | 7 | Migrate to restriction-filter module (Phase C) |
| Counterfactual perturbations (TestDirectionalPerturbations, TestCascadeCoherence) | 9 | Migrate to cross-scenario fold-change cal targets (Phase D) |
| Regression guards (TestGvaxCascadeFixes single-point + coverage versions) | 11 | Migrate to cross-scenario or multi-timepoint cal targets (Phase D) |
| Treatment time series + monotonicity | 13 | Some migrate to multi-timepoint cal targets (Phase B), some to Phase D |
| Misc independent (prereqs, parameter sensitivity smoke, VEGF clinical range) | 6 | DELETE or migrate as appropriate |
| Treatment-vs-untreated comparisons | 17 | Multi-scenario fold-change cal targets (Phase D) |

Total: 22 + 23 + 25 + 7 + 9 + 11 + 13 + 6 + 17 = 133 (rounding from earlier
counts; minor double-counts across single-point + coverage variants of the
same biology).

## Phase A — bounds YAML retirement (1-2 days)

**Status**: ready to start; per-bound dispositions in `bounds_to_cal_targets_audit.md`.

### Steps

1. Drop 16 Group A bounds from `tests/qualitative_bounds.yaml` (redundant with existing cal targets).
2. Construct 2 Group B vague-distribution cal targets:
   - `caf_cancer_ratio_range_PDAC_deriv001.yaml` — observable `(iCAF + myCAF + apCAF) / C1`, lognormal median 2.5 CI95 [1, 5]
   - `tumor_diameter_baseline_PDAC_deriv001.yaml` — observable tumor diameter at diagnosis, lognormal median 3.0 cm CI95 [2.0, 5.5] cm
3. Delete the 23 static-snapshot tests (TestBaselineTME, TestCellComposition, TestBaselineSnapshots).
4. Inline thresholds in 25 KEEP/INLINE tests that use `BOUNDS[...]` purely as a numerical-threshold registry. (Some of these will be migrated in Phase B/D and deleted entirely; inlining is a temporary compatibility step.)
5. Delete `tests/test_qualitative_bounds.py` and `TestSnapshotBoundsChecker`.
6. Delete `tests/qualitative_bounds.yaml` and `tests/qualitative_bounds.py` once no test imports remain.
7. Re-run `parameter_audit.py`; verify the 2 new Group B targets appear in PPC.

### Deliverables

- 16 bounds removed
- 2 new cal targets
- 23 tests deleted
- 22 tests deleted (bounds infra)
- ~25 tests inlined-threshold (temporary)
- bounds YAML + py + tests file gone

### Estimated test count after Phase A

132 → 87 (45 deletions: 22 infra + 23 PPC-covered).

## Phase B — multi-timepoint cal targets (2-3 days)

**Goal**: replace temporal-dynamics + cascade-ordering tests with cal targets at multiple time points within already-existing scenarios.

### Targets to add

For each treatment scenario that currently has only a d21 endpoint cal target, add intermediate timepoint targets:

- `gvax_neoadjuvant_zheng2022` (currently d21): add d3, d7, d14
- `gvax_nivo_neoadjuvant_zheng2022` (currently d21): add d3, d7, d14
- `clinical_progression` (currently sparse): add d10, d30, d60, d90 for tumor diameter, exhaustion fraction, and a few core species

For each new timepoint, candidate observables:
- mAPC fold change vs baseline (cascade ordering: peak at d14)
- CD8 fold change vs baseline (cascade ordering: rise at d14-21)
- Tumor diameter fold change vs baseline (cascade outcome: shrinkage by d21)
- IFNg fold change (effector cytokine activation)
- Treg fold change (Cy depletion under GVAX)

### Estimated work

- 10-15 new cal target YAMLs
- Each target: define observable code (already-supported pattern), pick lognormal/normal distribution from literature when available or vague-but-grounded when not
- Most observables are simple time-series fold changes — code reuse from existing d21 fold-change targets

No architectural changes. Schema already supports.

### Tests deleted by Phase B

- TestTemporalDynamics (3)
- TestProgressionDirection (2)
- TestProgressionTimeSeries (3)
- TestTreatmentCascadeOrdering (5 single-point + 3 coverage)
- TestTreatmentTimeSeriesComparison (5 + 5 coverage)
- TestTreatmentMonotonicity (3 coverage)
- module-level test_species_increases_d0_to_d90 + xfail (2)

≈ 31 tests retired. Test count 87 → 56.

## Phase C — Hill audit as restriction filter (2-3 days)

**Goal**: replace `TestHillFunctionAudit` (7 tests) with a structural filter on the prior parameter space. Hill saturation/dead-zone is a model-design issue (parameters become unidentifiable in those regimes), not a calibration issue, so it belongs in the restriction phase alongside `evolve_to_diagnosis`.

### Architecture

Add `restriction_filters/hill_audit.py` to the qsp-inference (or pdac-build) package:

```python
def hill_audit_filter(species_dict_at_diagnosis, hill_definitions) -> bool:
    """Return True if all named Hill functions are in identifiable range
    [0.05, 0.95] at diagnosis. False otherwise."""
    for name, hill_value in hill_definitions.items():
        v = compute_hill_at_diagnosis(name, species_dict_at_diagnosis)
        if v < 0.05 or v > 0.95:
            return False
    return True
```

Wire it into the restriction classifier training:
- For each prior-draw simulation, evaluate `hill_audit_filter`
- Training data for the classifier becomes (theta, evolve_to_diagnosis_passes AND hill_audit_filter_passes)
- Result: prior is pre-conditioned on Hill identifiability

### Hill definitions inventory

The existing `TestHillFunctionAudit` tests already enumerate the relevant Hill functions and their expected operating regimes. Port that list directly:

- Graded modulators (n-dependent sensitive range) — should be in [0.1, 0.9]
- Biological switches — should be > 0.5 (active)
- Constitutive-PDAC Hills — should be > 0.8 (saturated)

Plus the treatment-time variants for treated scenarios.

### Tests deleted by Phase C

- TestHillFunctionAudit (4 + 3 coverage)
- TestTreatmentHillFunctions (1)
- TestHillFunctionIQR (1)

= 9 tests retired. Test count 56 → 47.

## Phase D — counterfactual + regression guards as cross-scenario cal targets (1-3 weeks)

**Goal**: fold counterfactual perturbation tests (TGFb blockade, CXCL12 blockade, etc.) and historical regression guards (cDC1 antigen transfer, niche-scaled CAF carrying capacity) into the calibration target framework.

### Required infrastructure

#### 1. Perturbation scenario YAMLs

New scenarios in `scenarios/`:

- `tgfb_blockade_baseline.yaml` — sets `f_active_TGFb` (or equivalent TGFb-availability parameter) to ~0
- `cxcl12_blockade_baseline.yaml` — disables CXCL12 secretion
- `il10_blockade_baseline.yaml` — disables IL10 production / signaling
- `ecm_blockade_baseline.yaml` — disables collagen secretion
- `ifng_blockade_baseline.yaml` — disables IFNg secretion / signaling
- (and corresponding treatment-on perturbation scenarios if regression guards require them)

Each is mechanically a copy of `baseline_no_treatment.yaml` with one parameter overridden. Authoring is fast; the engineering question is whether the scenario YAML schema supports parameter overrides cleanly (it should — most scenarios already use variants).

#### 2. Cross-scenario observables — DESIGN DECISION

The cal target schema currently scopes one observable to one scenario.
For "iCAF fraction with TGFb blockade / iCAF fraction baseline", we need
an observable that composes outputs from two scenarios on the same theta.

**Option D1: Simulator-side derived species.** Run a single combined
"counterfactual" simulation that internally evaluates the model twice
(blocked + unblocked) and emits the ratio as a derived species. The cal
target observable is a function of one simulation as today.
- Pros: no schema change; fits existing infrastructure
- Cons: hacky; doubles simulation cost per "counterfactual"; harder to
  cache and parallelize than two separate runs

**Option D2: Cal target schema extension.** Extend cal target YAML to
accept a list of scenarios and let the observable code receive a dict of
scenario → species_dict. The simulator runs each scenario for each theta
and the cal target composes the ratio.
- Pros: clean architecturally; natural for cross-scenario observables;
  reusable across all counterfactual targets
- Cons: schema change touches yaml_loader, the multi-scenario SBI workflow,
  the cpp simulator interface, and the audit; ~1-2 weeks engineering

**Recommendation: Option D2.** The schema change is bounded and the
result is a clean abstraction. The engineering cost is paid once and
amortizes across all ~25-30 cross-scenario cal targets.

#### 3. Cross-scenario cal target YAMLs

For each counterfactual / regression guard test, author a cal target with:
- Scenario list (e.g., `[baseline_no_treatment, tgfb_blockade_baseline]`)
- Observable code: ratio or fold-change between the two scenarios at same time
- Empirical data: literature-grounded vague distribution (e.g., median 2.0 with CI95 [1.2, 5.0] for "blockade increases iCAF fraction")
- Source: literature paper for the counterfactual claim

Estimate: ~25-30 new cal target YAMLs.

### Tests deleted by Phase D

- TestTreatmentResponse (3) — Hill function relational checks
- TestGvaxCascadeFixes (6 + 5 coverage)
- TestDirectionalPerturbations (5)
- TestCascadeCoherence (4)
- TestTreatmentVsUntreated (5 + 4 coverage)
- TestProgressionTolerances (4 coverage)
- TestTreatmentResponseCoverage (3 coverage)
- TestQualitativeBehaviorPrereqs (4) — fixture file existence; no longer needed once tests file deletes
- TestParameterSensitivity (1)
- TestClinicalSpeciesRanges (1)
- module-level test_n_valid_meets_floor + test_mycaf_dominates_icaf_at_d0 (2)

≈ 47 tests retired. Test count 47 → 0.

After Phase D: tests/scenarios/test_qualitative_behaviors.py and
test_qualitative_coverage.py and _coverage.py all delete.

## Phase ordering and dependencies

```
Phase A (bounds) ─┐
                  │
                  ├─ independent of B/C/D ─→ ship first
                  │
Phase B (multi-tp)│ ─ no architectural change required
                  │
Phase C (Hill)    │ ─ touches restriction classifier; independent of B
                  │
Phase D (xscene)  │ ─ requires schema decision (D1 vs D2);
                  │   also requires Phases A+B done so cal target
                  │   inventory is stable
```

Critical path: A → B → D. Phase C can run in parallel with B.

## Open design decisions

1. **D1 vs D2 (cross-scenario observable architecture)** — needs a
   1-2 day design spike before Phase D starts. The decision affects
   how 25-30 cal targets are authored and how the simulator
   parallelizes.

2. **Restriction filter granularity** — the Hill audit filter could be
   binary (any saturation rejects) or graded (count of saturated Hills
   contributes to a soft score). Binary is simpler; graded gives the
   classifier more signal. Default to binary; revisit if the prior is
   over-restricted post-Phase-C.

3. **Translation_sigma for vague cal targets** — Phase B and Phase D
   add many new cal targets with literature-grounded but vague
   distributions (CI95 spans an order of magnitude or more). The
   translation_sigma mechanism is designed for in-vitro→in-vivo drift;
   it may need re-tuning for these "literature inequality" targets to
   avoid them dominating the likelihood with their wide tails. Audit
   per-source-translation-sigma after Phase B/D.

4. **Should we also fold the existing submodel targets into a unified
   cal target schema?** Out of scope for this migration but worth
   asking: the SubmodelTarget schema is parallel to CalibrationTarget,
   and the audit handles both. They could plausibly unify. Defer to a
   later sprint.

## Risks

- **Phase D engineering creep**: cross-scenario observable architecture
  could expand if it reveals issues in the cpp simulator or the audit
  pipeline. Budget +1 week buffer.
- **Sim cost increase**: cross-scenario cal targets multiply simulation
  cost per theta. With ~30 perturbation cal targets and ~5 unique
  perturbation scenarios, sim cost roughly doubles. The simulation pool
  cache helps mitigate but expect retraining cycles to be slower.
- **Vague-cal-target overfit**: if many new cal targets have vague CI95s
  (~OOM), they may not constrain the posterior much but still add
  computational overhead. Worth a sensitivity check after Phase B.
- **Test coverage gap**: deleting all qualitative test files removes a
  layer of CI-level model validation. Cal target PPC + restriction
  filters are the replacement; if either fails to catch regressions
  that the qualitative tests caught, we'd find out late. Mitigation:
  during each phase, run `parameter_audit.py` and verify previously-flagged
  pathologies (e.g., the M2/M1 cascade) still surface in PPC failures.

## Success criteria

The migration succeeds when all of the following hold:

1. `tests/qualitative_bounds.yaml` is deleted.
2. `tests/scenarios/test_qualitative_behaviors.py` is deleted.
3. `tests/scenarios/test_qualitative_coverage.py` is deleted.
4. `parameter_audit.py` PPC report covers ≥ 95% of the literature
   observations previously encoded as bounds + qualitative test
   thresholds.
5. The restriction classifier training accepts the new Hill audit
   filter without unduly restricting valid prior draws (>50% acceptance
   rate on prior).
6. End-to-end NPE training on the unified cal target set produces a
   posterior whose median simulations satisfy the structural-correctness
   properties previously checked by qualitative tests (verified by
   spot-checking ~10 randomly-selected ex-qual-test predicates).

## References

- Per-bound disposition: `notes/calibration/bounds_to_cal_targets_audit.md`
- Methodology debate (path A vs metric tuning): `notes/calibration/cd8_treg_fix_proposal.md`
- Structural Treg-CD8-M2-APC vortex (motivating example): `notes/calibration/structural_treg_vortex.md`
- Stage 1 value analysis (composite prior is net-negative): `notes/calibration/stage1_value_analysis.md`
- k_PSC_to_apCAF audit overfit (parameterizer artifact case study): `notes/calibration/k_PSC_to_apCAF_audit_overfit.md`

## Branch state at plan creation

- Current branch: `ci/skip-slow-by-default`
- Behind origin/main by 3 commits
- Unstaged: `tests/qualitative_bounds.{py,yaml}` (the 2 added bounds — both Group A drops in Phase A)
- This plan and the accompanying audit note are net-additive notes; safe to commit independently of the implementation work.
