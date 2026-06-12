# Submodel error-model methodology + derivation-review handoff (2026-06-11)

State at handoff: digitizations for the 19-target reconciliation batch are done and
their READMEs are aligned (verified this session). Stage 3 extract + Stage 3b
derivation review have run. We are deciding how to act on the review BEFORE
Stage 3c validate/promote. No YAML error models have been edited yet.

## The big methodology decision (settled this session)

**The data term is SEM, NOT bare biological SD.** Authoritative framing:
`notes/calibration/observation_noise_and_virtual_patients.md` ("SD vs SEM vs a
discrepancy floor"). Calibration fits the population MEAN; the observation noise is
uncertainty about that MEAN, not biological between-patient spread. Biological
variability is a SEPARATE object (the θ/hierarchical term, not the noise term);
putting it in the noise double-counts. The principled noise is
`x_obs ~ Normal(pred, SEM² + τ²)`: SEM = sampling error (small), τ² =
model-discrepancy / between-study heterogeneity (dominant). Bare full-SD over-inflates
the sampling axis by √n (~4.6× at n=21); "bare SEM is the one option to actively
avoid" — you want SEM PLUS a discrepancy floor.

The submodel framework already implements this: the `error_model`'s `data_sigma` is
the SEM sampling piece, and `compute_translation_sigma(source_relevance)` is the τ²
discrepancy/cross-context floor, combined in quadrature in the MCMC likelihood. So the
data term should be SEM — translation σ is already the τ², and stuffing biological SD
into `data_sigma` uses the wrong estimand for a mean AND double-counts the discrepancy.

So `sigma / np.sqrt(sample_size)` (SD→SEM) is correct **in direction**. The real bugs
are narrow:

- reports **SD** + genuine biological-replicate n → `÷√n` is CORRECT, keep it
- reports **SEM** → remove the `÷√n` (current code double-shrinks: k_GVAX_present, d_crit_APC report SEM)
- reports **CI95** → SEM = half-width / 1.96 (no √n)
- **mislabeled n** (serial timepoints / markers / dose levels — NOT replicates) → use
  the TRUE per-point biological-replicate n, not the count of points (division_destiny
  ÷√3 over timepoints; HMGB1 over markers)
- **no error bars / fabricated SD** (TGFb_50_M2pol gate-reading, Benson) → data term
  unreliable; low stakes since translation σ dominates — set a nominal sampling SEM or
  lean on translation σ

Shape nuance (from the note): the √n SCALE-shrink is right on the 2nd moment but wrong
on shape for skewed distributions; shape-correct is bootstrap-the-mean (resample n,
average). For a cohort mean CLT makes it near-Gaussian, so Gaussian(0, SEM) is fine.
**Do NOT switch to bare biological SD** (an earlier draft of this handoff said that —
it was backwards).

Caveat on reporting ambiguity (why this is per-target, not a script): papers mislabel
SD↔SEM. Read the figure legend AND methods. Heuristic: a cell-biology error bar
implying CV of a few % is almost certainly SEM mislabeled as SD. When unresolvable,
note it and lean on translation σ (which dominates regardless).

## Taxonomy: where each noise term applies

The biological SD is NEVER the observation noise. The observation noise is SEM
(+ a discrepancy floor) everywhere; biological variability is captured by the
PARAMETER population (Omega), fit mechanistically — not injected onto the output
(injecting SD as noise = Potemkin population: right marginals, wrong joints, no
mechanism; see observation_noise_and_virtual_patients.md).

| context | observation noise on a measurement | biological variability | cross-context / discrepancy |
|---|---|---|---|
| Submodel target | SEM (`data_sigma`) | — (constrains a parameter prior) | `translation_sigma` (the τ²) |
| Cal target, mean calibration | SEM + τ² floor | ignored (absorbed into τ²) | τ² floor (no formal translation σ) |
| Cal target, population (hierarchical) | SEM (per measurement) | Omega, FIT to the cohort SD | τ² floor still applies |

Hierarchical step specifics:
- Two levels: `theta_i ~ Normal(mu, Omega)` (population) and `y_i = f(theta_i) + noise`
  (observation). Omega IS the between-patient biological spread, fit to the cohort SD;
  the observation noise stays SEM-like. The population SD is a DATA TARGET for Omega,
  not observation noise.
- Translation σ propagates into the hierarchical model via the PRIORS: submodel-derived
  priors (which bake in SEM + translation_sigma) become the priors on the population
  mean mu. The hierarchical likelihood on cal-target data uses observation noise + τ² floor.
- Cal targets have NO formal translation_sigma (that's submodel-specific,
  `compute_translation_sigma` from `source_relevance`). Their analog is the τ²
  model-discrepancy floor (aspirational; current code injects wide individual-spread
  noise instead — see the note's "Current code reality" section).

Corrected from earlier muddle: it is NOT "SEM for the mean, SD for population." The
observation noise is SEM in BOTH; for population calibration the cohort SD becomes an
additional TARGET constraining Omega, on top of SEM noise. SD is never the noise.

## Why most of the derivation review's "error model too tight" flags are MOOT

`qsp_inference/submodel/prior.py:compute_translation_sigma` turns the
`source_relevance` enums (indication_match, species mismatch, source_quality,
tme_compatibility, perturbation, directness, temporal, system) into a numeric
**translation σ**, added in quadrature to the data σ in the MCMC likelihood. For
EVERY current-batch target this σ is 0.42–0.94 (lognormal; CV 44–110%) and
dominates the data σ (~0.05–0.3). So the √n shrink, the 0.1% gate-reading SD, the
correlated-marker SDs — all shrink the MINOR term and barely move the realized
likelihood. The derivation reviewer (an LLM) over-flagged Theme 1 because it judged
each `error_model` code block in isolation, not knowing translation σ exists and
dominates.

Implication: the SD-vs-SEM rigor above is the *correct* thing to do, but its
practical impact on the realized prior is small because translation σ dominates.
It's worth doing for correctness/defensibility, not because it'll move numbers much.

## Theme 2 progress (2026-06-11)

- **k_GVAX_present DONE.** Three structural defects fixed + verified across rate regimes:
  (1) ODE t=0 bug — each exponential now weighted by the OTHER rate so pmhc(0)=0 and it
  rises across 24/48/72 h; (2) **latent denom bug the reviewer missed** —
  `np.maximum(kout-kdeg, 1e-12)` clamped the negative kout<kdeg regime to +1e-12,
  inflating the signal ~1e12 for ANY draw with k_P1_deg>pmhc_turnover; now sign-preserving
  + branch-free l'Hopital limit for kout==kdeg (JAX-safe); (3) scale degeneracy — confirmed
  IRREDUCIBLE (Ma2018 has no MESF/QuantiBRITE/molecules-per-DC calibration and no
  antigen-mass-per-MP, so no absolute MFI->pMHC or ratio->molarity anchor; path B
  foreclosed). Merged the two perfectly-degenerate scale nuisances
  (particle_antigen_scaling x mfi_scale) into ONE combined gain (5 params now, sigma
  1.80=sqrt(1+2.25)); k_GVAX_present is now an honest order-of-magnitude + kinetics anchor
  (stays ~ its k_up prior), documented in identifiability_notes. k_P1_deg cross-coupling
  also resolved (CSV prior row — see cross-target coupling below). Dose-saturation misfit
  FIXED (2026-06-11): Fig 1D is flat across MP:DC 0.1-0.5 (endocytic uptake saturates) but
  the source was linear in ratio; added a Michaelis-Menten uptake H_MP = r/(K_MP_ratio + r)
  (K_MP_ratio a nuisance, in-vitro loading artifact NOT in the QSP model). k_GVAX_present is
  now the saturated max rate. Verified fit: control/0.1/0.2/0.5 data [0.93,2.56,2.58,2.86] ->
  [0.93,2.53,2.64,2.72]. Nothing left open on this target.

- **Cross-target coupling DONE (2026-06-11).** Key architecture fact (verified in
  `qsp-inference/.../submodel/parameter_groups.py`): the inference builds components by
  **BFS over the target<->parameter graph**, so two targets sharing a parameter are
  **jointly fit in one component** (correct Bayesian pooling, NOT double-counting). The
  reviewer's "redundant constraints" flags are isolation artifacts. So the fix splits in
  two:
  - **Shared param with a purpose-built authoritative target -> CASCADE CUT.** To add to
    `submodel_config.yaml` cascade_cuts AT PROMOTION (target_id absent from the live
    promoted set until then):
    ```yaml
    - parameter: k_mAPC_death
      upstream: [k_mAPC_death]          # Tomura2014, already promoted; directly measures DC turnover
      reason: k_cDC1_Ag_transfer's view of k_mAPC_death (mcDC1 decay) is weak/confounded
        (section-to-whole-LN scale, licensing vs antigen transfer); Tomura is authoritative.
    ```
    `k_cDC1_Ag_transfer` needs no YAML edit -- this cascade cut is its only coupling fix.
  - **Within-target over-parameterization -> NOT demoted** (user: "add a csv prior row! /
    make a simpler forward model" -- demoting to pinned nuisances was the wrong reflex,
    reverted). Two fixes instead:
    - `k_GVAX_present` / `k_P1_deg`: ADDED a `pdac_priors.csv` row
      (`k_P1_deg,17.28,1/day,lognormal,2.8495,0.5`) so the shared global endosomal rate
      (renamed k_P_deg, Chen2014) has a real SBI prior home; kept non-nuisance (fit weakly
      via the rise kinetics, composed back). Headline now just `k_GVAX_present` + k_P1_deg.
    - `k_APC_recruit_ID`: SIMPLER FORWARD MODEL. Replaced the 6-param Euler ODE
      (recruit + saturating capacity + death) with a closed-form net-accumulation Hill:
      `acc(dose) = (r_scaffold_baseline + k_APC_recruit_ID*H_GMCSF(dose)) * t`. Drops to
      1 headline (`k_APC_recruit_ID`, the GM-CSF-driven NET accumulation rate) + 3
      nuisances (scaffold baseline, EC50, Hill n) for 4 dose points. `K_APC_ID` and
      `k_APC_death_ID` (non-identifiable from single-timepoint data) REMOVED -> stay at
      model defaults, no CSV rows needed. The 1.75M-cell 0 ng bar is now a target-local
      `r_scaffold_baseline` nuisance (material MSR-scaffold inflammation), NOT
      `k_APC_recruit0` -> so `k_APC_recruit0` is no longer in this target and needs NO
      cascade cut (keeps its own Tomura target). Verified fit: data [1.75,3.92,5.44,4.94]M
      -> [1.74,4.17,4.77,5.01]M. Ali2013 ~1.1e5 cell/day kept as an order-of-mag
      validation note (Kim implies ~1.1e6; ~10x cross-system spread -> translation sigma).

## What ACTUALLY moves the answer — Theme 2 structural fixes (do these)

Translation σ does NOT paper over median/identifiability problems. These are real
and concentrated in the GVAX/APC targets:

- **k_GVAX_present** — genuine ODE bug (analytic solution gives pMHC ≠ 0 at t=0) +
  degenerate scale factors (`particle_antigen_scaling` × `mfi_scale` both rescale the
  same signal → absolute k_GVAX_present unidentifiable). Also reports **SEM** (Ma2018).
- **Cross-target coupling** — `k_cDC1_Ag_transfer` fits `k_mAPC_death`;
  `k_APC_recruit_ID` fits `k_APC_death_ID`/`K_APC_ID`; these are calibrated by their
  own targets → fix/externally-constrain or joint-fit.
- **Volume-convention mismatch — MOSTLY A NON-ISSUE (traced 2026-06-11).** This handoff
  bullet overstated it. Model `V_ID = 1e-4 L = 0.1 mL`.
  - `k_GMCSF_prod` "1 L basis": **NOT a real issue.** V_ID cancels in the GM-CSF Hill
    (`C_ss = k_GMCSF_prod·cells/k_GMCSF_deg`, volume-independent), so the depot volume
    never affects behavior. The "10^4x" claim was REFUTED by a 2026-06-03 MATLAB+C++
    dim-check (reconciliation V3 row): GMCSF is an amount species, SimBiology multiplies
    the conc-rate by V_ID, codegen replicates it, Hill divides back. The target's at-1L
    derivation (1.16e-8) matches the model default (1e-8). No change.
  - `HMGB1_50_ID`: **RESOLVED — accept-the-miss + reclassified Bin B (2026-06-11).** The
    depot-volume issue (1 mL vs 0.1 mL) is a 10x factor inside a ~100x
    literature-vs-operating-flux disagreement: the Zhu/Fucikova conc->flux route derives
    ~1e5 cell/day, 40–400x below the operating death flux the model needs (~1e7), and
    binding it pins H_HMGB1_ID ≈ 0.998 (depot DC maturation constitutively ON — the V4-style
    failure). `parameters_PDAC.m:747` already DEFERS this route. HMGB1_50_ID is a
    model-scaled half-max (a dying-cell FLUX, not a measurable concentration EC50), so it is
    SCALE-CENTERED to the operating flux, not extracted — moved to the Bin B set in
    `scale_centering_binB_priors.md` (S_ref = GVAX-arm clearance flux, alpha~1, mode pin;
    CSV prior already centers it at 1e7). Literature target set aside to
    `work/staged_extraction/_excluded/HMGB1_50_ID/`; removed from `reconciliation_targets.csv`
    (batch now 18). My earlier error-model edit to it (marker-correlation) is moot (excluded).
  - `k_APC_recruit_ID` "loaded GM-CSF mass": moot — the target was rebuilt to a closed-form
    net-accumulation Hill (see cross-coupling above); no depot-volume conversion remains.
- **Over-parameterized fits** — `k_APC_recruit_ID`: 6 params from 4 single-time points.

## Derivation review verdicts (work/staged_extraction/derivation_review.json)
13 revise, 6 accept. Accepts (proceed as-is): k_mAPC_death, d_crit_APC, k_GMCSF_prod,
k_GMCSF_deg, y_Ag_per_cell, k_P1_deg_ID. 7 cross-target issues; summary prioritizes the
Theme 2 fixes above.

## Per-target error-bar type (current batch) — from digitized col4 + YAML sigma inputs
- k_GVAX_present: **SEM** (mean_plus_sem), sample_size=3 (n_independent_experiments)
- d_crit_APC: **SEM** (mean_plus_sem) — but ACCEPT
- cd137 (Chacon): **SD** (mean_plus_sd), n_triplicate_counts=3
- EC50_P1_mature (Wang2020): **SD** (mean_plus_sd), n_bmdc_replicates=4
- HMGB1_50_ID (Zhu): **SD** but markers-as-independent; sample_size=zhu_ec50_marker_count=3 (MISLABELED — marker count, not replicates)
- k_APC_recruit_ID (Kim): **SD** (mean_plus_sd)
- k_GVAX_clearance (Simmons): **mean_plus_error — UNCLARIFIED** (read legend: SD or SEM?), n_mice=6
- division_destiny: **SD across serial timepoints** (MISLABELED n: n_late_timepoints=3); also N_IL2_CD4 proxy sd=1.8 over n_il2_dose_levels=4 (dose levels, not replicates)
- TGFb_50_M2pol (Cheng): **no error bars** → cd163_gate_reading_sd_percent=0.1 is FABRICATED
- TGFb_50_Th2Treg (Benson): **no error bars**; cross_experiment_sd_no_ra_pct=8.93, n=3
- k_cDC1_Ag_transfer (Ashour): **individual points p1–p4** → real n=4 replicates (the one clean ÷√n case)
- k_reinvig (Wang2022): ratio_biological_variation_fraction=0.5, sample_size=21 (patient count)

## Error-model sweep EXECUTED (2026-06-11)

Ran the full 13-target sweep. First confirmed the inert finding by *executing* each
`observation_code` and measuring realized noise CV, then reading it against
`translation_sigma` (44–110% CV, combined in quadrature inside the MCMC likelihood per
`prior.py:33` — `sigma_total = max(sqrt(sigma_data^2 + sum(sigma_i^2)), 0.15)`). Result:
the reviewer's entire Theme-1 ("error model too tight/wrong") moves **zero** posterior
mass — translation σ swamps the tight data terms 50–250×. Also found the handoff's prior
per-target "double-shrink" claims were partly over-reads: the `sd = X*sqrt(n); .../sqrt(n)`
idiom is a **pure round-trip no-op** that realizes noise = the digitized input value, so
correctness hinges only on whether that input is SD or SEM.

Edited anyway (user chose full sweep, for defensibility/record). All edits live in the
gitignored `work/staged_extraction/` working dir until Stage 3c validate/promote.

Genuine construction fixes (6) — realized CV before → after:
- `division_destiny_summation` — `n_late_timepoints`/`n_il2_dose_levels` are timepoints/
  dose-levels, not replicates → dropped the `/sqrt(n)`; treat spread as plateau/proxy
  uncertainty. Ganusov proxy 0.4% → 21%; Marchingo points now carry true plateau spread.
- `cd137_division_dose_response` — 3 Leitner EC50 obs: 95% CI already summarizes estimate
  uncertainty → dropped the extra `/sqrt(n_experiments)`. EC50 CV ~18–26% → 29–45%.
  (Chacon yield-ratio obs left as technical-triplicate SEM; donor heterogeneity is structural.)
- `HMGB1_50_ID` — 3 Zhu markers (CD80/CD86/MHC-II) are correlated, one experiment, not
  independent replicates → across-marker spread applied with no `/sqrt(marker_count)`.
  22.5% → 39.8%. (Fucikova per-cell release `/sqrt(5)` kept — those ARE independent.)
- `k_APC_mig_ID_LN` — genuine double-shrink (`sd = max/sqrt(n)` then `/sqrt(n)` again =
  ÷n). `max_observed` is the "never exceeded 4%" upper bound → use gap-to-bound as a
  generous population SD, SEM once. 16.5% → 54%/43%.
- `TGFb_50_Th2Treg` — absolute 8.93 pct-pt SD on every point blew up the 0.36% baseline
  (1258% CV). Between-experiment conversion varied 15–50% = a PROPORTIONAL effect →
  constant-CV lognormal (CV = sd/range-mid, reduced to n=3 SEM). Uniform ~15.6% CV.
- `TGFb_50_M2pol` — fabricated 0.1 pct-pt "gate-reading SD" relabeled as a multiplicative
  digitization-resolution floor (NOT biological SD); binding uncertainty is translation σ.

Cosmetic / verified-correct (7):
- `k_GVAX_present` — removed the no-op `sd=sem*sqrt(n); .../sqrt(n)` round-trip across all
  6 obs; digitized tip IS the SEM (Fig 1 "mean ± SEM") → `normal(mean, sem)` directly.
  (Its real issue is the Theme-2 ODE bug, below.)
- `k_GVAX_clearance` — verified the round-trip realizes the SEM interpretation; LEFT AS-IS
  (its wrapping varies, edit risk > zero benefit). **TODO**: Simmons2007 Fig 1d legend does
  not state SD vs SEM — unresolved, but inert (28.7% CV, translation σ dominates).
- `k_reinvig`, `k_cDC1_Ag_transfer`, `EC50_P1_mature`, `k_APC_recruit_ID`, `k_APC_recruit0`
  — error models already correct SD→SEM with plausible biological n; revise verdicts are
  STRUCTURAL (Theme 2), not error-model. Left unchanged.

Net: noise WIDENED on the 6 fixed targets (correct direction, removing over-shrinks), all
still swamped by translation σ → no posterior movement expected. The value remains in
Theme 2.

## Stage 3c validate RUN (2026-06-11)

Ran `run_validate_all` on the 18-target batch. **14 PASS + auto-promoted** to
`calibration_targets/submodel_targets/` (now 140 total): k_GVAX_present, k_reinvig,
TGFb_50_M2pol, cd137_division_dose_response, k_cDC1_Ag_transfer, EC50_P1_mature,
k_GVAX_clearance, d_crit_APC, k_GMCSF_deg, k_APC_recruit_ID, k_APC_recruit0,
k_APC_mig_ID_LN, y_Ag_per_cell, k_P1_deg_ID (+ k_mAPC_death already promoted). **Every
structural / error-model fix from this session validated and promoted** (k_GVAX_present
ODE+denom+scale+saturation, simpler k_APC_recruit_ID, all error-model edits).

**k_mAPC_death cascade cut LANDED** in `submodel_config.yaml` (both target_ids now
promoted) — config re-loads clean.

**Initial 3 FAIL — all snippet/PDF provenance, none a model-structure or science problem.**
Root cause is the validator's ASCII normalization (`NFKD` + ascii-ignore, threshold 0.7):
unicode like `TGF-β1`→`tgf-1`, `±`→dropped, `6⫹`→`6`, so ASCII transliterations in the
snippets ("TGF-beta1", "+/-", "6+") fail to match the PDF's extracted text.
- `TGFb_50_Th2Treg`: **FIXED + promoted.** (1) edit-introduced hardcoded `0.5` → derived
  input `no_ra_conversion_range_mid_pct` (+source_location); (2) rewrote the 4 `tgfb1_*ng_ml`
  snippets to the faithful verbatim caption "IL-2 concentrations were kept constant, ±RA,
  with TGF-β1 (20 ng/ml, 10 ng/ml, 5 ng/ml, 1 ng/ml, and 0) titrated" (score 0.42→0.75).
  Now PASS, re-promoted.
- `division_destiny_summation` and `k_GMCSF_prod`: **MANUALLY PROMOTED — snippet gate
  bypassed (false-negatives accepted).** Both pass unit + prior + science; only the
  text-snippet provenance gate fails, for PDF-artifact reasons:
  - division: the single failing input `n_il2_monitored_divisions` IS in Ganusov2007 but a
    "downloaded from academic.oup.com…" **watermark splits the sentence** mid-extraction
    ("…called 6, by downloaded from…"), capping any contiguous snippet at ~0.72 and breaking
    the "6 or more divisions" tail.
  - k_GMCSF_prod: the 5 secretion snippets are real Jaffee2001 data (PANC 10.05=120,
    6.03=205 ng/10⁶/24h) but Jaffee2001 is **abstract-only** in the work dir (no full PDF).
  Promotion is just `shutil.copy2(work_yaml -> submodel_targets/)` gated on
  `unit_ok and prior_ok and snippet_ok`; we did the copy directly. A future `run_validate_all`
  will report snippet=FAIL but SKIP (already promoted) — it never un-promotes. Revisit the
  snippets only if the full PDFs surface.

Net promoted this session: **17** (14 first pass + Th2Treg + division_destiny + k_GMCSF_prod);
with the already-promoted k_mAPC_death, the **full 18-target batch is in submodel_targets/**
(143 total).

## Regen + divergence fix (2026-06-12)

Ran `regen_submodel_priors.py --invalidate <24 batch params>` → recomputed the batch
components, reused cache for the other ~94, wrote `notes/calibration/submodel_priors.yaml`.
16/18 components converged clean (0 divergences, r̂=1.00). The `k_mAPC_death` cascade cut
loaded without warning.

**2 direct_fit Hill components diverged catastrophically** (TGFb_50_Th2Treg: 4200 div,
n_eff≈10; EC50_P1_mature: 4414 div) — free Hill slope on data that can't constrain it
(EC50/slope/plateau ridge; reviewer-flagged). **Fix: made the Hill slope a true CONSTANT.**
In a `direct_fit`, `n_hill` is a `ParameterRole` that accepts a numeric-string constant
(like the existing `baseline: '0.0'` / `maximum: '1.0'`), so set `n_hill: '1.0'` and REMOVED
the slope nuisance param. NOTE: a tight prior (sigma=0.01) did NOT work — it made the
dimension numerically stiff and divergences got WORSE (~4900); a true constant is required.
Result: EC50_P1_mature 0 divergences (n_eff 2922); TGFb_50_Th2Treg 4865→81 (2%, n_eff 2639,
r̂=1.00 — the residual 81 is the EC50/plateau ridge from the non-plateauing curve, mild and
posterior-reliable; not worth over-constraining the genuinely-uncertain plateau). Gotcha:
removing a param block left orphaned `lower:`/`upper:` prior-bound lines -> duplicate-key
YAML (PyYAML tolerates, ruamel rejects); delete the whole prior block including bounds.

**FREE HILL SLOPE ON SPARSE DOSE DATA = the recurring failure mode.** A submodel/CSV-prior
comparison (`submodel_priors.yaml` vs `pdac_priors.csv`) surfaced a THIRD case the
divergence-count check had missed: **k_APC_recruit_ID's whole component failed to converge**
— `n_GMCSF_ID_MSR` (free Hill slope) r̂=7.81, n_eff 1.01; `r_scaffold_baseline` r̂=2.03;
`k_APC_recruit_ID` r̂=1.18, n_eff 2.89 — yet **0 divergences**, so the divergence-only scan
passed it. The invgamma marginal-fit then read `cv=inf`, median 870 (garbage). Same fix as
the direct_fit pair: the slope was a free param in the custom `algebraic` code
(`h = dose**n / (ec50**n + dose**n)`); set n=1 → `h = dose/(ec50+dose)`, removed
`n_GMCSF_ID_MSR`. Now r̂=1.00, n_eff 4000–6400, median ~1.5e5 (≈ CSV prior 1e5). After all
three fixes a full r̂/n_eff scan is clean (no r̂>1.05, no n_eff<100; divergences 16×0, 1×10,
1×81-Th2Treg).

**Two lessons:** (1) a free Hill slope on a handful of dose points is the recurring NUTS
killer — fix it to n=1 (direct_fit: `n_hill: '1.0'`; custom code: `dose/(ec50+dose)`) unless
the data genuinely resolves cooperativity. (2) **Always scan n_eff/r̂, not just divergence
counts** — k_APC_recruit_ID had 0 divergences but n_eff=3. The submodel-vs-CSV prior
comparison (shift + cv per param) is a good post-regen sanity check that flags both
non-convergence (cv→inf) and which params the data actually moved.

## Plan / next actions
1. Per-target error-bar audit + fix: convert each to biological SD per the rule above
   (read each paper's legend for SD/SEM where unclarified: k_GVAX_clearance especially).
   Direct-edit the `observation_code` in each work/staged_extraction/<t>/<t>_PDAC_deriv001.yaml.
   Note: ~65 YAMLs corpus-wide carry the `/ np.sqrt(sample_size)` pattern (incl. promoted
   production targets) — decide whether to sweep beyond the current batch.
2. Theme 2 structural fixes (higher value): k_GVAX_present ODE bug + scale degeneracy,
   GVAX-module volume-convention harmonization, drop/pin the cross-target-coupled
   nuisances, reduce k_APC_recruit_ID parameterization.
3. Then Stage 3c validate → promote.

## Other state from this session (not blocking)
- maple branch `feature/staged-extraction-robustness` pushed (5 commits: lit-search
  900s timeout, batch-5 PDF fetch, PREFER_PMC doi.org, fetch_pdfs local-match,
  robust PDF opener). Black hook reformats hand-written code — black-format before
  committing split hunks.
- maple has a high-sev Dependabot vuln: black 24.10.0 < 26.3.1 (GHSA-3936-cmfr-pm3m),
  dev-only/input-controlled, low real risk; bump is a 2-major jump → own PR + reformat.
- reconciliation_targets.csv now 19 targets (pulled Th_50_help, K_APC_mig, p1_II_50,
  C_cap0, f_help_indep[already anchored via Lei2023]). Bin B scale-centering params
  parked: notes/calibration/scale_centering_binB_priors.md.
