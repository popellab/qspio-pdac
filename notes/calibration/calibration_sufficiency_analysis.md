# Calibration Sufficiency Analysis

Date: 2026-03-25

## Question

When is parameter calibration "enough" for a QSP paper? Do we have sufficient submodel targets and calibration targets?

---

## Current State (as of 2026-03-25)

### Active Calibration Targets: 83 (updated 2026-03-25)

| Scenario | Count | Type |
|----------|-------|------|
| Baseline TME (diagnosis) | 22 | Full-model (IHC densities, ratios, fractions) |
| GVAX monotherapy (day 21) | 6 | Full-model (treatment response) |
| GVAX+nivo (day 21) | 9 | Full-model (treatment response) |
| Clinical progression (90d) | 1 | Full-model (tumor doubling time) |
| Submodel targets | 45 | Isolated-system (in vitro/ex vivo + clinical IHC) |

### Parameter Coverage: 217 total params in priors

| Category | Count | % |
|----------|-------|---|
| With submodel targets | 45 | 21% |
| In hierarchical groups | 21 | 10% |
| **Total directly/indirectly constrained** | **~57** | **~26%** |
| Unconstrained (SBI with broad priors) | 160 | 74% |

### Module Coverage (updated 2026-03-25)

| Module | Params | With targets | % | Notes |
|--------|--------|-------------|---|-------|
| Fibroblast/CAF | 63 | 19 + 8 in groups | 43% | Best-covered module |
| T cell | 23 | 4 (n_CD8_clones, k_C1_growth, q_CD8_T_in, N_IL2_CD8) | 17% | Trafficking + IL-2 division now covered |
| Macrophage | 14 | 4 (k_M1_pol, k_M2_pol, k_Mac_death, k_Mac_rec) | 29% | Was 0%, now well-covered |
| MDSC | 7 | 2 (k_MDSC_rec, k_MDSC_death) | 29% | Was 0% |
| APC/DC | 13 | 2 | 15% | |
| NK cells | 6 | 0 | 0% | Low priority (small effect in PDAC) |
| GVAX | 5 | 1 | 20% | |
| Checkpoint | 4 | 0 | 0% | Treatment-mechanism; constrained by treatment-response targets |
| CXCL9/recruitment | 7 | 0 | 0% | Treatment-mechanism; IFNg-CXCL9 loop dormant at baseline, activated by immunotherapy. Constrained by GVAX+nivo treatment-response targets in SBI |

---

## Published QSP-IO Calibration Norms

### No gold standard exists

The field has no prescribed ratio of targets to parameters. Key references:

- **Azer et al. 2021** (PMC8821410): "no 'gold standard' for model development and assessment"; universal calibration recommendations are impractical
- **Chelliah et al. 2021** (PMC7983940): QSP parameters should be "based on experimental data on individual interactions, rather than statistically inferred"; focus on plausible ranges, not identifiability
- **Gadkar et al. 2016** (PMC4879472): six-stage workflow avoids numerical prescriptions; calibration "must constrain the relevant biological mechanisms sufficiently to have confidence in subsequent predictions"
- **Tanten et al. 2025** (arxiv 2505.02750): "sloppy parameters" perspective shows models with largely unconstrained parameters can still make precise predictions because predictions depend on a low-dimensional manifold in parameter space

### What published Popel lab models actually do

| Model | Total params | Params varied | Acceptance/calibration endpoints | Ratio |
|-------|-------------|---------------|----------------------------------|-------|
| Wang 2023 (NSCLC, 255 params) | 255 | 30 | 3 acceptance + ~8 categories | ~0.3:1 |
| Arulraj 2023 (TNBC, 737 params) | 737 | 127 | ~5-6 clinical/transcriptomic | ~0.04:1 |
| Milberg 2019 (melanoma) | ~300+ | ~7 | ~4-5 clinical endpoints | ~0.7:1 |
| Sove 2020 (QSP-IO toolbox) | ~280 eqs | "several hundred" | hand-tuned + LHS | N/A |

**Practical norms:**
- Total parameters: 200-750
- Parameters varied for VPop: 7-130 (10-30% of total)
- Explicit calibration endpoints: 3-10 *categories*
- Ratio of acceptance criteria to varied parameters: ~0.1:1 to 0.5:1
- Models are always heavily underdetermined
- Most parameters set from literature; only a subset varied; acceptance criteria filter plausible virtual patients

### Our model in context

With ~80 targets for 217 parameters (~0.4:1), we are at the **upper end** of what published QSP-IO models achieve. The combination of submodel targets (constraining individual parameters) + full-model calibration targets + hierarchical parameter groups is substantially more rigorous than standard practice (hand-tuning + LHS + acceptance criteria). No published Popel lab model has submodel-level parameter constraints -- that's our methodological contribution.

---

## Submodel Target Selection Rationale

Reviewers may ask: "Why did you extract submodel targets for these parameters but not others?"

Three nested selection criteria (to be stated explicitly in the paper):

### 1. Novel module, novel parameters first

The fibroblast/ECM module is a major mechanistic contribution. These parameters don't exist in the base QSP-IO framework -- no inherited defaults, no prior calibration from NSCLC/melanoma. Every fibroblast parameter was a blank slate. That's why ~24/42 targets are fibroblast/ECM. Macrophage and T cell modules inherit plausible ranges from Wang 2023, Arulraj 2023, etc.

### 2. Extractability as isolated-system targets

Not every parameter *can* be constrained by an in vitro/ex vivo experiment:
- **Extractable**: Rate constants measurable in cell culture (proliferation, death, secretion rates), EC50s from dose-response curves, physical constants (pore size, stiffness)
- **Not extractable as submodel targets**: Trafficking rates (require in vivo imaging), feedback-loop parameters (macrophage polarization depends on full cytokine milieu), emergent properties

Parameters not amenable to submodel targets are instead constrained by full-model calibration targets (cell densities, ratios, fold changes).

### 3. PRCC sensitivity screening

Parameters that don't appear in top PRCC tiers for any observable are practically non-identifiable. No value in extracting submodel targets for them.

### Suggested paper framing

> Submodel targets were prioritized for parameters meeting three criteria: (i) **novel to this model** -- parameters introduced in the PDAC-specific fibroblast/ECM module lack prior calibration from existing QSP-IO frameworks; (ii) **amenable to isolated-system calibration** -- the parameter can be linked to a measurable quantity in an in vitro/ex vivo assay describable by a low-dimensional ODE; and (iii) **sensitive** -- PRCC analysis identified the parameter as influential on at least one calibration observable. Parameters inherited from prior models, embedded in multi-parameter feedback loops, or insensitive to model outputs were constrained through full-model calibration targets or left at literature-derived prior ranges.

---

## Three-Paper Strategy

1. **MAPLE methods paper** -- extraction framework, submodel targets as a concept, Bayesian calibration pipeline. The 42+ submodel targets + 7 hierarchical groups are the proof-of-concept dataset.

2. **PDAC application paper** -- 38 full-model calibration targets across 4 scenarios, SBI with NPE, posterior predictive validation, qualitative bounds. Demonstrates the workflow on a real model.

3. **Clinical/translational PDAC paper** -- predictions, virtual trials, treatment optimization. Consumes the calibrated model.

---

## Assessment: Stop Calibrating?

**Yes, with one caveat.** The current target set is sufficient for both the methods and application papers. The main vulnerability is the macrophage module at 0% coverage. There are 27 old-schema submodel targets in `to-review/` covering 12 net-new parameters (including `k_M1_pol` x7 and `k_Mac_rec` x3). Converting these would:

- Break the "macrophage = 0%" gap (biggest reviewer concern)
- Cover Tier 1 trafficking params (`q_CD8_T_in`, `q_Treg_T_in`)
- Touch metabolism (`hypoxic_fraction`)
- Extend the CAF death rate hierarchical group

After converting to-review targets: ~69 submodel targets, ~51 params covered, broad module coverage with only principled gaps remaining (checkpoint and CXCL9 -- treatment-mechanism params best constrained by treatment-response data).

**Remaining gaps are explicitly "future work":**
- Checkpoint module (4 params) -- constrain when anti-PD-1 monotherapy calibration begins
- CXCL9/recruitment (7 params) -- constrain with treatment-response fold changes
- Cytokine concentrations (12 deferred) -- extract after sensitivity analysis
- Metabolism (9 params) -- indirect constraint via tumor growth and hypoxia targets

---

## Audit of `to-review/` Old-Schema Submodel Targets

Date: 2026-03-25

50 YAML files in `to-review/`. ~15 are duplicates of already-promoted targets. 27 files cover 12 net-new parameters. Audited for source quality, forward model correctness, and biological plausibility.

### Tier A — Definitely convert (high quality, fills critical gaps)

| Target | Source | System | Why keep |
|--------|--------|--------|----------|
| k_M1_pol deriv001 | Watkins 2007 | Mouse LLC TAMs, IL-12 in vivo | Solid: "<90 min" reprogramming, clean first-order half-life model |
| k_M1_pol deriv003 | Yates 2020 | Mouse BMDMs, RP-182 peptide | 30-min CD86 upregulation, constrains upper bound well |
| k_M1_pol deriv004 | Gu 2023 | **Human PDAC** IHC | Direct PDAC M1:M2 ratio (CD86/CD163, n=42). Constrains k_M1_pol/k_M2_pol jointly |
| k_M1_pol deriv006 | De Simoni 2023 | **Human PDAC** IHC | Direct PDAC iNOS+:CD163+ ratio ~1:18 (n=38) |
| k_Mac_rec deriv001 | Gu 2023 | **Human PDAC** IHC | CD86+ M1 density → steady-state recruitment. Exact indication match |
| k_Mac_rec deriv002 | Chen 2015 | **Human PDAC** IHC | CD68+ total TAM density, retrospective cohort |
| q_CD8_T_in deriv001 | Boissonnas 2007 + De Boer 2003 | Mouse EG7 intravital imaging | Quantitative (327±50 cells/mm2), clean steady-state derivation, 10x translation uncertainty |
| N_IL2_CD4 | Gett & Hodgkin 1998 | Mouse naive CD4+, CFSE | Classic division-tracking: 7-8 generations under IL-2 |
| N_IL2_CD8 | Castro 2012 | Mouse OT-I CD8+, IL-2 complexes | 40-70x expansion → 5-6 extra divisions. In vivo, quantitative |
| ECM_density | Kai 2023 + Antoine 2014 | Human PDAC CT + collagen review | ECV at F3 fibrosis = 42.5%, clever two-source approach |
| PDGF_50_prolif | Bachem 1993 | Rat HSCs, PDGF dose-response | 2-point dose-response (2 and 10 ng/mL). Sparse but right experiment |

**= ~11 targets, 7 net-new parameters**

### Tier B — Convert with caveats (moderate quality, useful for breadth)

| Target | Source | Caveat |
|--------|--------|--------|
| k_MDSC_rec deriv001 | Hong 2015, mouse B16/LLC | Fix Wikipedia citation for tumor cell density |
| k_MDSC_rec deriv002 | Oo 2022, OSCC Transwell | Effective volume is guessed (0.01 mL); order-of-magnitude constraint only |
| q_Treg_T_in deriv001 | Tremblay 2017, mouse HPV cancer MRI | Qualitative timing (24h appearance) → loose prior anchor |
| k_apsc_death deriv001 | Estaras, rat PSCs + melatonin | Upper-bound only (pharmacological stimulus, supraphysiological dose) |
| k_M1_pol deriv002 | Horhold 2020, mouse PECs siRNA | Non-physiological mechanism (TF knockdown, not cytokine-driven) |
| k_CCL2_sec deriv001 | Fujita 2010, human prostate stroma | BPH proxy, assumes 1 mL medium volume (not reported) |
| hypoxic_fraction | PIMO-PANC study, **human PDAC** | Excellent source but needs pO2/pO2_50/n_HIF species in model |

**= ~7 targets, 4 more parameters**

### Tier C — Skip (source too distant or weak)

| Target | Why skip |
|--------|----------|
| k_M1_pol deriv005 | Manfroi 2021 DLBCL, n=3 cases, completely different TME |
| k_M1_pol deriv007 | Herwig 2013 uveal melanoma, eye tumor, n=20 |
| k_CCL2_sec deriv002 | Steube 1999 leukemia cell lines — different biology |
| k_Mac_rec deriv003 | Chang 2021 — mislabeled, actually M2/M1 ratio (duplicate of k_M1_pol ratio targets) |

### Schema Changes Required

Old schema → current schema differences:
- `observation_code`: old uses `(inputs, sample_size, rng, n_bootstrap)` with bootstrap sampling → new uses `(inputs, sample_size)` returning `{value, sd, sd_uncertain, n}` dict
- `figure_excerpt` field on inputs: removed in current schema
- `batch_accumulation` forward model type: may need conversion to `algebraic`
- `observable` blocks inside error_model: restructured in current schema
- Missing `empirical_data` top-level field in some old targets