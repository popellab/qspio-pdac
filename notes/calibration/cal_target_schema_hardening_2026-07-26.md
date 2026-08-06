# Calibration-target schema hardening — porting the submodel discipline

2026-07-26. Companion to `treg_cd4_denominator_audit_2026-07-26.md`, which is the
bug that prompted it.

## The gap in one sentence

`CalibrationTarget` validates the **provenance of numbers**; it does not validate the
**correspondence between the measured population and the model species**, and that
correspondence is where the Treg bug lived.

Every defective target in the Treg audit passed all ~15 `CalibrationTarget`
validators. The DOI resolved, the author and year matched CrossRef, the value
appeared verbatim in `value_snippet`, the units parsed, the code returned a scalar.
What was wrong was a claim written in a Python comment:

```
# Th0 is excluded (bystander CD4+ with no model equivalent —
#  V_T.Th = activated effectors only).
```

Half a statement about the paper, half a statement about the model, unverifiable on
both sides, and false.

## The discipline already exists — on the submodel side

`submodel_target.py` carries roughly **50 model validators** against
`calibration_target_models.py`'s **~15**. Several solve precisely this class of
problem. Both schemas already receive `model_structure` in the pydantic validation
context (`info.context["model_structure"]`), so the plumbing for model-aware checks
is present on both sides; only the submodel schema built on it.

`CalibrationTarget` already has: `validate_species_exist`,
`validate_observable_code_units`, snippet-contains-value, DOI/title/author/year
resolution, scalar-output, aggregation/support consistency.

## Tier 1 — straight ports

Already written and battle-tested against the submodel corpus.

| submodel validator | catches | Treg-audit relevance |
|---|---|---|
| `validate_no_assumed_or_uncertainty_inputs` | inputs named `assumed_*`; CV/sigma/uncertainty names on non-measurement input types | **catches Kiryu's `assumed_cv_fraction = 1.0`** |
| `validate_no_hardcoded_values_in_observation_code` | magic numbers in code; forces them to be declared inputs carrying provenance | — |
| `validate_snippets_against_pdfs` | snippet text not actually present in the source PDF | — |
| `validate_center_channel_sem_scale` | SEM-vs-SD conflation | known repo-wide issue |
| `validate_low_tme_compatibility_notes` | experimental system a poor match for the TME must carry written justification | nearest existing analogue to the denominator problem |
| `validate_pharmacological_perturbation_justification`, `validate_genetic_perturbation_justification` | context deviations must be justified | — |
| `validate_source_quality_peer_reviewed` | source quality floor | — |

**Migration cost, measured not guessed:** porting the assumed-input ban breaks
**exactly one** existing calibration target — `treg_fraction_baseline`, on
`assumed_cv_fraction`. Which is the live bug. Everything else in the corpus passes.

## Tier 2 — the structural pattern worth stealing

Submodel forward models are a **discriminated union with typed, resolvable roles** —
sixteen types:

```
first_order_decay   exponential_growth   logistic          michaelis_menten
two_state           saturation           batch_accumulation power_law
algebraic           direct_fit           custom_ode
steady_state_density        steady_state_fraction      steady_state_concentration
steady_state_ratio          steady_state_proliferation_index
```

Each declares named slots — `rate_constant: ParameterRole`,
`carrying_capacity: ParameterRole` — where a `ParameterRole` binds to a QSP
parameter, an `input_ref`, or a `reference_ref`, and
`validate_structured_model_roles_resolvable` checks every one resolves. Free Python
is the explicit escape hatch (`type: custom`), and even there magic numbers are
banned.

### The denominator is already solved over there

The submodel schema treats "what is the denominator" as a first-class, required,
typed field — never as an expression with a comment.

`SteadyStateFractionModel`:

```python
parent_density: ParameterRole = Field(
    description="Total parent population density (e.g., CD45+ cells/mL). "
                "Provides dimensional anchor for absolute rate inference.")
```

with the docstring making the stakes explicit:

> CRITICAL: parent_density provides the dimensional anchor. Without it, the model
> constrains only the ratio target_rate/loss_rate, which is incommensurable with
> absolute-rate targets.

`SteadyStateRatioModel` goes further and names both halves —
`rate_numerator` / `rate_denominator`, plus `drive_numerator` / `drive_denominator` —
and documents *why* the shape matters:

> Confounding factors (total density, section geometry, staining efficiency) cancel
> in the ratio, making this the most robust observable type.

`BaseSteadyStateModel` even makes the unit-mismatch trap a typed slot with a default
(`unit_conversion_factor: ParameterRole`) rather than an inline constant.

So on the submodel side the denominator is required, named, type-checked, and
resolvability-validated. On the calibration side the same quantity is an anonymous
Python sum whose justification lives in a `#` comment. That asymmetry *is* the Treg
bug.

**Caveat on reuse:** these are not copy-pasteable. The steady-state family is
parameterised by *rates* — it infers parameters from steady-state relations — while a
calibration observable reads *species* out of a simulation trace. The shapes differ.
What transfers is the pattern: a discriminated union, denominators as named typed
slots, roles that must resolve, and free code demoted to a declared escape hatch.
That makes Tier 2 a **lift of a proven design**, not a design exercise, which lowers
its cost and risk relative to the ordering suggested below.

**Calibration observables have no typed option at all** — always free-form `code`.
That gap is exactly where the Treg bug lived: a denominator expressed as a Python
sum, with the justification for what it excluded sitting in a comment nobody diffs.

The analogue is a small vocabulary of observable shapes:

```yaml
observable:
  type: fraction_of
  numerator:   [V_T.Treg]
  denominator: [V_T.Treg, V_T.Th, V_T.Th_exh]
  measured_population: "CD3+ CD8- Foxp3+ / CD4+"   # the paper's gate, verbatim
```

alongside `density`, `ratio`, `fold_change`, and `custom`. Three things fall out:

1. Liudahl and Hiraoka differ **visibly in the YAML diff** rather than invisibly
   inside Python.
2. Duplicate-expression detection becomes a slot comparison instead of AST analysis.
3. `measured_population` becomes machine-checkable against the denominator, once a
   model-semantics registry exists.

## Tier 3 — genuinely new, neither schema has it

- **Cross-target validation.** Neither schema does *any*. Two targets compiling to
  the same expression and asserting different values is currently invisible. The
  detector should not auto-resolve: a real replication pair (which Liudahl and
  Hiraoka become, still 2.5x apart) needs surfacing for human adjudication, not
  silent averaging. An explicit `replicates:` declaration is the escape hatch.
- **A model-semantics registry.** Declares what each species *represents*, so a
  validator can check the paper's gate against it. This is the piece that would say
  "the model carries no polarization axis, so a gate referencing T-bet cannot map
  here." It is also the hardest to specify, because it requires writing down
  semantics that currently exist only in module comments and people's heads.

## Tier 4 — pipeline, not schema

`epistemic_basis` is defined and validated in maple (it is what permits
`primary_data_source: null`) but is read by **nothing** downstream — not
`workflows/`, not `scripts/`, not `qsp-inference`. A mechanistic soft prior asserted
at `sample_size: 1` enters the NPE loss at the same weight as Li 2022 at n=962.

The 2026-07-26 ablation quantified the cost: dropping all 14 mechanistic rails
(`figures/sbi_flat_nomech`) changed **no** empirical target's coverage — 50/52 both
ways, zero flips — and moved no parameter more than 2%, while cutting joint D2 from
4585 to 2402. They contributed tension without contributing information. All 22
mechanistic targets in the corpus carry `sample_size: 1`; all 52 others carry a real
n, so the split is cleanly machine-detectable.

## Suggested order

1. **Tier 1 ports.** Mechanical, one migration, catches a live bug. Pure maple work.
2. **Tier 4 weighting.** Small in code, material in effect.
3. **Tier 2 vocabulary.** The actual fix. Cheaper than it first looked — the
   discriminated-union-with-typed-roles design already exists and is in production on
   the submodel side, so this is a port of a proven pattern rather than new design.
   The cost is the coordinated pdac migration of ~60 targets, not the schema work.
4. **Tier 3 registry.** Depends on the vocabulary existing first.

## The one-line version

Every problem in the Treg audit — fabricated spread, an unjustified denominator, an
unverifiable claim about what a model species means — has an existing solution on the
submodel side. Calibration targets were never held to the same standard.

---

# Work checklist

Shape census of the 110 live calibration targets (crude regex, indicative only):
`fold_change` ~48, `fraction_of` ~21, `density` 8, `ratio` 4, genuine `custom` tail
~29. Four or five shapes plus an escape hatch covers the corpus.

## Tier 1 — port existing `submodel_target.py` validators onto `CalibrationTarget`

All land in `maple/src/maple/core/calibration/calibration_target_models.py`. The
plumbing is already there: both schemas receive `info.context["model_structure"]`.

- [x] `validate_no_assumed_or_uncertainty_inputs` — **DONE**, `3b6f4b5` on
      `feature/cal-target-validator-ports` (worktree `~/Projects/maple-cal-schema`).
      Rejects inputs named `assumed_*` regardless of type, and `cv` / `sigma` /
      `uncertainty` / `fold_uncertainty` / `translation_sd` on non-measurement types.
      Reported spread (`sd_*`, `sem_*`, `*_q3`) stays legal. Measured first: 449
      inputs, 1 violation (`treg_fraction_baseline`), 0 false positives. Verified it
      fails the real target and passes the control. 381 tests green.
      *Gotcha for the next item:* the pre-commit `pytest` hook is
      `language: system`, so it uses whatever venv is on PATH. Commit from the
      worktree with `VIRTUAL_ENV=$PWD/.venv PATH=$PWD/.venv/bin:$PATH` or it silently
      tests against `~/Projects/maple` (main) instead.
**The remaining five landed together in `0c8c5eb` (2026-07-27), same branch.**
408 tests green. Each was measured against the 52 live targets before it was
written, which changed the design of two of them.

- [x] `validate_source_quality_peer_reviewed` → folded into
      `validate_source_relevance_warnings`, which now walks primary **and**
      secondary sources via a new `_all_source_relevances()` helper (parity with
      the submodel side). The old version inspected the primary alone, so a
      secondary could be a wiki, a preprint or an unreviewed database and never
      be reported. **1 live hit:** the UniProt CCL2 molecular-weight lookup on
      `pdac_tumor_ccl2_mcp1_concentration_ghassemzadeh2017`. Stays a warning —
      a database constant is a legitimate secondary — but the message now says
      whether that source supplies values used in the derivation.
- [x] Context-mismatch justification → `validate_context_mismatch_justified`.
      Pharmacological / genetic perturbation must carry `perturbation_relevance`;
      `tme_compatibility: low` must carry notes. Both **raise** now (the
      calibration side only warned, and a warning does not survive a batch load
      — nobody reads 50 targets' worth of stderr). Both cover secondary sources.
      **0 live hits, so the escalation was free.**
- [x] `validate_center_channel_sem_scale` → `_check_center_channel_is_not_population`,
      called from inside `validate_derivation_code` where the executed `samples`
      array and the reported `ci95` are both already in scope. **26 live hits.**
      See the section below — this one found a real defect, not a style problem.
- [x] `validate_no_hardcoded_values_in_observation_code` →
      `validate_no_hardcoded_values_in_distribution_code`, **scoped to
      non-integer floats.** The submodel allowlist (`{0,1,2,1.96,1.645}`) fails
      **50 of 50** live targets, because `distribution_code` is Monte-Carlo
      statistics: seeds (`42` ×49), draw counts (`10000` ×22), percentile
      arguments (`2.5`/`97.5`/`25`/`75`), IQR→SD factors (`1.349`). A ban that
      flags every target gets switched off. Scoped to non-integer floats it
      flags **5, all real**: `apcaf_fraction_of_caf` reads its 2 %–21 % range
      straight out of the paper into `np.log()` with no input declared, and the
      four `cd8_fc` / `cd8gzmb_fc` siblings hardcode a detection floor (`0.001`)
      and an ABC tolerance band (`0.005`) that belong in `assumptions`.
      *Known gap, documented on the validator:* an integer-valued measurement
      would pass. In this corpus every integer is a count, index or bound.
- [x] `validate_snippets_against_pdfs` — ported as-is, guarded on
      `context["papers_dir"]`, so it costs nothing until the extraction pipeline
      passes one. Closes a real loop: `validate_input_values_in_snippets` checks
      the VALUE against the SNIPPET, but both are LLM-written and can be jointly
      invented. Mechanistic targets exempt.

### The centre-channel finding — 26 targets double-encode their spread

Worth its own heading because it is a modelling defect, not schema hygiene.

An `across_patient` target uses two channels. `samples` carries the population
spread that hierarchical inference reads as omega. `median` + `ci95` pin the
CENTRE, so that interval must shrink with n. 26 of the 49 population targets
return the population's own 2.5th / 97.5th percentiles as `ci95`. The check does
not infer this — it compares the two and finds them **identical**:

```
tam_density  n=113   ci95     [18.64, 698.9]
                     samples  [18.64, 698.9]   <- 2.5/97.5 percentiles
```

So the same width goes into omega AND into the flat likelihood as measurement
noise. The target is weighted as though one simulated patient could land
anywhere in the cohort, and constrains far less than its n justifies. This is
the repo's own stated position (`project_submodel_error_model_sem_plus_tau` —
biological variability is the theta term, not the noise) made enforceable.

**The trap is `population.summarize()`**, whose `ci95_lower`/`ci95_upper` ARE
`np.percentile(samples, 2.5/97.5)` by construction. It is the obvious helper to
call and it silently produces a population-scale centre channel.

Fixed at the source: `summarize()` now takes `n=` / `rng=` / `n_boot=`. With `n`
it subsample-bootstraps the median — draw n patients from the population sample,
take the median, repeat — which is shape-agnostic and therefore right for the
skewed lognormal marginals the density targets use. Verified on `tam_density`:

```
population channel (samples)   median 110.4   IQR [59.8, 205.5]   UNCHANGED
centre  summarize(samples)          ci95 [18.6, 698.9]   log-width 3.62
centre  summarize(samples, n=113)   ci95 [89.2, 135.2]   log-width 0.42
                                    8.7x narrower; sqrt(113) = 10.6
```

8.7× rather than 10.6× is correct, not a bug: the standard error of a median is
about 1.25·sd/√n, not sd/√n.

Without that helper change the error message had no actionable fix for 24 of the
26 — `bootstrap_median` needs per-patient values they do not have, only a
published median and IQR. The only other way to clear the error would have been
`population_spread: center_only`, which **deletes the omega channel**. The error
text now leads with `summarize(n=...)` and marks the `center_only` route as the
rare case, with an explicit warning about what it destroys.

**Migration (not done):** 26 targets need `n=` threaded into their
`summarize()` call, plus their `ci95` field recomputed. Mechanical, one line
each. It changes `x_obs` widths for 26 of 52 targets, so it changes the flat
run — do it as one batch with a fresh flat run, alongside the Treg
re-derivations in `treg_cd4_denominator_audit_2026-07-26.md` (same bucket: target
edits, no resimulation, no `MODEL_VERSION` bump). 5 more need their hardcoded
values declared. `circulating_cd8_count_baseline`, `treg_fraction_baseline` and
`cd8_intla_number_invariance` fail for pre-existing reasons unrelated to this
work.

**Do not bump the pdac-side maple pin until that migration is done** — 31 of 52
targets will not load.

## Tier 2 — the denominator audit ALREADY EXISTS (2026-07-26 correction)

This tier was mis-scoped. `Observable` already carries the denominator audit
(`src/maple/core/calibration/observable.py:476-500`):

```python
experimental_denominator: Optional[str]           # the paper's denominator, in words
model_denominator_species: Optional[List[str]]    # the species forming the model's
unmodeled_denominator_components: Optional[str]   # what the model is missing
```

with two rules only: setting `experimental_denominator` requires
`model_denominator_species` (`:517`), and *density-unit* observables must declare an
`experimental_denominator` (`:530`). Corpus coverage: **43 targets declare an audit,
67 do not**; 36 of the non-declaring ones divide by a composed denominator.

**And the Treg targets declare it. Correctly. The contradiction is written out in
English, in adjacent fields, and nothing compares them:**

```
treg_fraction_cd4 (Liudahl)
  experimental_denominator : "...(Treg + Th1 + Th2 + Th17), excluding Th0 bystanders"
  model_denominator_species: [V_T.Treg, V_T.Th, V_T.Th_exh]

treg_fraction_cd4_hiraoka2006
  experimental_denominator : "CD4+ tumor-infiltrating T lymphocytes..."
  model_denominator_species: [V_T.Treg, V_T.Th, V_T.Th_exh]      <- identical
  unmodeled_denominator_components: "Experimental CD4+ denominator includes
                                     undifferentiated/bystander CD4+ T cells..."
```

Same model denominator, mutually exclusive experimental denominators — one says
*excluding* Th0, the other says it *includes* them. The extraction agent got this
right and wrote it down. The failure is purely the absence of a cross-target check,
which makes Tier 3 the high-value item rather than this one.

### Why the audit fields did not catch it

`Observable.validate_denominator_fields` does exactly two things:

```python
if self.experimental_denominator and not self.model_denominator_species:
    raise ...                      # pairing
is_density = (units != "dimensionless" and "/" in units
              and support in ("positive", "non_negative"))
if is_density and not self.experimental_denominator:
    raise ...                      # presence
```

Four reasons that let the conflict through.

1. **Presence, never content.** Both targets filled both fields, so both pass.
   Nothing reads the strings; "excluding Th0 bystanders" and "includes
   undifferentiated/bystander CD4+ T cells" are two non-empty strings.
2. **Single-target.** Even a content check would not help — the contradiction exists
   only *between* two targets, and maple has no cross-target validation on either
   schema.
3. **The fraction branch never fires.** `is_density` demands `"/" in units` and units
   != `dimensionless`. Both Treg fractions are dimensionless, so the required-audit
   rule never applied — they declared voluntarily. The field docstring says "Required
   when the observable is a density or fraction" but the code implements density
   only. That doc/code gap is also why 67 targets carry no audit and 36 of those
   divide by a composed denominator.
4. **`unmodeled_denominator_components` is a confession with no consequence.**
   Hiraoka's declares that the experimental denominator includes bystander CD4+ cells
   the model lacks — exactly the "expected direction and magnitude of systematic
   bias" the field asks for — and the target then entered the likelihood at full
   weight. A declared bias is currently invisible at inference time.

**Systemic lesson:** these fields were designed as documentation for a human
reviewer, and no human ever diffed two target YAMLs side by side. A field only a
reader can check is not a control — the same failure mode as the `# Th0 is excluded`
comment, one level more structured.

### Validators A-E

| id | validator | catches the Treg bug? |
|----|-----------|----------------------|
| **A** | **Cross-target denominator conflict.** Group targets in a scenario by (numerator species, `model_denominator_species`). On collision, compare `experimental_denominator`; require matching semantics or an explicit `replicates:` declaration with justification, else fail. | **yes, directly** |
| **B** | **Extend the required-audit rule to fractions and ratios** — `support == "unit_interval"`, or any code that divides. Currently density-only. | no (they declared anyway) — but catches the other 36 |
| **C** | **Give `unmodeled_denominator_components` teeth.** Non-null = declared bias. At minimum surface it in run diagnostics; decide whether it downweights the target or gates it out of the joint until reconciled. | **effectively yes** — the confession would have been heard |
| **D** | **Declared-vs-actual species (AST).** `model_denominator_species` must match what `code` actually divides by. | no — but catches `treg_fraction_baseline`, which declares `[V_T.Treg, V_T.CD8, V_T.Th, V_T.CD8_exh, V_T.Th_exh]` while its code uses `CD8_total_T` (also carries `CD8_pex`, `CD8_vic`) |
| **E** | **Denominator ⊇ numerator.** For a fraction, every numerator species must appear in the denominator. | no — cheap sanity check regardless |

- [ ] **A** — cross-target denominator conflict *(highest value; see also Tier 3)*
- [ ] **B** — required audit for fractions and ratios
- [ ] **C** — consequences for `unmodeled_denominator_components`
- [ ] **D** — declared-vs-actual denominator species via AST
- [ ] **E** — denominator ⊇ numerator
- [ ] Optional: a structured `measured_population` gate
      (`"CD3+ CD8- Foxp3+ / CD4+"`). `experimental_denominator` is prose and works
      for A, but a structured gate would be machine-comparable rather than
      semantically compared.

**A is the one that matters. C is the sleeper** — the target told us it was biased
and the pipeline had no way to hear it.

Deferred, and no longer urgent given the above: the full `ObservableSpec`
discriminated union with `SpeciesRole` slots. Worth revisiting only if the audit
fields prove insufficient.

## Tier 3 — new to both schemas

- [ ] **Cross-target duplicate detection** at load (`load_calibration_targets`).
      **Now the highest-value item**, and cheaper than first scoped: the signal is
      already structured. Compare `model_denominator_species` plus numerator across
      targets in a scenario; on a collision, require either matching
      `experimental_denominator` semantics or an explicit `replicates:` declaration.
      Must *surface* for adjudication, never auto-average — Liudahl and Hiraoka are a
      real replication pair still 2.5x apart.
- [ ] **Model-semantics registry** — what each species represents, so
      `measured_population` becomes checkable. Hardest item, depends on Tier 2. This
      is the piece that would say "no polarization axis exists, so a T-bet gate
      cannot map here."

## Tier 4 — downstream, not maple

- [ ] **Consume `epistemic_basis`** in `qsp-inference` / `workflows`. Defined and
      validated in maple, read by nothing. Mechanistic `sample_size: 1` rails weight
      like n=962 data; the ablation showed they cost 48% of joint D2 for zero
      parameter movement. Clean split: 22 mechanistic vs 52 with a real n.
- [ ] **`population_spread` coverage** — schema landed (maple #52/53/62/63) but only
      ~7/160 targets declare one. Data work, not schema work.

## Known gaps in this checklist

Migration cost was measured only for the first Tier 1 item. The shape census is a
crude regex, not a real classification — treat the per-shape counts as indicative
when scoping the Tier 2 migration.
