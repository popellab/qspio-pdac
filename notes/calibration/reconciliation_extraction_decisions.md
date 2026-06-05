# Reconciliation submodel-target extraction decisions

Extraction outcomes for the new parameters introduced on
`feature/consensus-hvasc-symmetry` (see `notes/reconciliation_targets.csv`),
worked one at a time after the Stage-2b plan review
(`work/staged_extraction/plan_review.json`). Targets land in `to-review/`
before promotion to `calibration_targets/submodel_targets/`.

## Summary

| Param | Decision | Source | Result |
|-------|----------|--------|--------|
| `Emax_ArgI_Treg` | **Extracted** | Van de Velde 2021, Fig 5H (digitized) | Emax ~ 0.94 (fold 1.94x, +TGFb, 1% vs 100% L-arginine) |
| `phi_col_max` | **Extracted** | Erstad 2020 (text CPA) | ceiling ~ 0.89 (cohort-max bootstrap, CI95 [0.84, 0.97]) |
| `k_GVAX_present` | **Deferred** | (none viable) | keep k_up-centered prior (median 14.4, sigma 1.0) |
| `f_help_indep` | **Extracted** | Lei 2023, Fig 2d (digitized) | floor ~ 0.226 (no-help/full-help ratio, CI95 [0.12, 0.41]); upper bound |
| `C_cap0` | Deferred (plan review) | — | structural/volume-budget param, not lit-extractable |
| `Th_50_help` | Deferred (plan review) | — | model-scale, trace-centered to 1500 cells; no clean lit anchor |

## k_GVAX_present — DEFERRED (2026-06-04)

**Parameter:** vaccine-antigen presentation rate into the shared endosomal pMHC
pool (1/day/cell), parallel to tumor-antigen uptake `k_up = 14.4`
(`gvax_module.m`, audit consensus #2). The quantity wanted is a presentation
*efficiency*, ideally the ratio `R = k_GVAX_present / k_up`.

**Why no submodel target was built (evidence-based, not assessment-based):**

1. **Ma2018 (the plan-review primary)** — Fig 1D-E is H-2Kb-OVA **MFI** (arbitrary
   fluorescence units) vs **OVA-microparticle:DC ratio** at 24/48/72 h. No
   soluble-antigen comparison arm, no absolute pMHC calibration. Converting MFI
   to an absolute 1/day/cell rate, or to a ratio `R != 1`, requires an arbitrary
   scale on both axes (MFI is not pMHC molecules; MP:DC is not nM). Mouse
   melanoma/OVA microparticles, not GVAX, not PDAC.

2. **Simmons2007 (the actual GVAX paper)** — looked at the figures directly. It
   has **no antigen-presentation-rate readout** (no pMHC, no antigen-loaded-DC
   quantification). Every quantitative readout is either a *different* mechanism
   (GM-CSF-driven APC recruitment Fig 3; DC maturation markers) or a
   *downstream-confounded* output (CTL %lysis Fig 5; IFNg ELISPOT Fig 6).
   Critically, **no Simmons arm varies antigen-presentation efficiency**: HBSS /
   irradiated B16F10 / F10GM (GM-CSF) / B16F10+rGM-CSF all use the same B16
   antigen, so `k_GVAX_present` is constant across conditions and differs only in
   GM-CSF. It enters CTL only through the absolute magnitude (the product
   persistence x GM-CSF x recruitment x maturation x presentation x priming), so
   it is **fully degenerate** with the other absolute rates -> marginal posterior
   ~ prior, contraction ~ 0. Embedding it in a multi-parameter GVAX-depot
   forward model would look data-anchored but would not be.

3. **Model construction already implies R ~ 1.** GVAX = irradiated tumor cells =
   the same particulate tumor antigen the in-situ pathway (`k_up`) uptakes. The
   `k_up`-centered prior is the mechanistically-correct position; no literature
   data can sharpen it without arbitrary scaling, so forcing a target would
   violate the no-invented-uncertainty rule.

**Action:** keep `k_GVAX_present` at its `k_up`-centered SBI prior (median 14.4,
sigma 1.0 lognormal). SBI still varies it; it is simply not submodel-anchored.

**Future-target note (Simmons2007):** Simmons2007 *does* cleanly quantify other
GVAX-module quantities that are currently unanchored and worth a future
"GVAX-depot" submodel target (separate parameter set, not in this reconciliation
batch):
- vaccine-cell **persistence** ~21 days (Fig 1-2)
- local **GM-CSF kinetics** (Fig 1C-D)
- **GM-CSF-driven APC recruitment** (Fig 3, CD11c+/MHC-II+/Langerin+ counts at
  days 1/4/8)

`k_GVAX_present` could ride along in that model to capture joint *correlations*
with the GM-CSF/recruitment params (useful for joint SBI if those are
SBI-varied), but it would remain degenerate in its marginal.
