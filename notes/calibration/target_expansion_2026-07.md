# Calibration target expansion — literature sweep (2026-07)

Motivation: model quality is data-limited; expand the full-model (`CalibrationTarget`)
coverage into axes that are currently unconstrained. Companion input CSV:
`notes/cal_targets_expansion_2026-07.csv` (cal-mode schema for `scripts/staged_extraction.py`).

## Tier 1 — runnable now (clean species mapping, scenario exists)

All map to `baseline_no_treatment` (treatment-naive diagnosis snapshot) and to existing
model species, so they go straight through the staged extraction pipeline.

| target_id | model quantity | why it matters |
|---|---|---|
| `circulating_cd8_count_baseline` | `V_C.CD8 / V_C_vol` (cells/uL) | Anchors the **source** end of the CD8 trafficking chain. Every current CD8 target is at the tumor end → blood-vs-tumor magnitude is degenerate between production and transport. |
| `circulating_treg_fraction_cd4_baseline` | `V_C.Treg / V_C CD4 pool` (%) | Systemic Treg set-point independent of tumor. |
| `tdln_treg_fraction_cd4_baseline` | `V_LN.Treg(+aTreg) / V_LN CD4 pool` (%) | **Stretch** (sparser data). First-ever constraint on the LN priming hub that drives the GVAX CD8 fold-change (cd8_fc). Fallback: TDLN cDC1/cDC2 density. |

### Status (2026-07-13)

Extracted, derivation-reviewed, revised, and re-validated — ready to promote to
`calibration_targets/baseline_no_treatment/`:

- **`circulating_cd8_count_baseline`** (Sierzega2016, BD Trucount whole-blood). Reconstruction
  switched to a two-piece (split) lognormal per NLR stratum that honors the reported median +
  both quartiles exactly (a symmetric lognormal put the median at √(q25·q75)=463 ≠ 421). Cohort
  = 39/54, 15/54 mixture → median 357, CI95 [100, 1771] cells/µL. 5 L V_C volume re-provenanced
  to `reference_values.yaml` `blood_volume` (was mis-tagged to Sierzega). Yang2026 evaluated and
  rejected: cryopreserved-PBMC subset *frequencies* cannot yield absolute cells/µL, so Trucount
  is the correct source — the "plan deviation" was actually the right call.
- **`circulating_treg_fraction_cd4_baseline`** (Tang2014). Denominator VERIFIED from Fig 1C
  legend ("Treg gated on CD4+ T cells") — the observable's %-of-CD4 mapping was already correct;
  "in PBMCs" denotes the source, not the denominator. ±0.145 kept as SEM (SD would give a 2.5% CV);
  encoded `center_only`. Documentation-only fixes.
- **`tdln_treg_fraction_cd4_baseline`** (Hiraoka2006, Fig 4L). CD4 denominator now includes all
  V_LN CD4 states (nCD4+Th+aTh+Treg+aTreg) and the FOXP3+ numerator both resting+activated Treg
  (Treg+aTreg), matching activation-agnostic IHC. Digitization uncertainty (~0.4 pp mean, ~0.5 pp
  SD) propagated into the beta reconstruction → median 8.88, CI95 [3.9, 16.1] %. Nodal-mix
  documented.

**Dropped: `vascular_area_fraction_baseline`** (was Tier 1). Derivation review rejected it
(source is CD34+ hotspot vessel *counts*, not area fraction; `K_vasc` is a Hahnfeldt carrying
capacity in *cell-equivalents*, so no image maps to it without a stereologic bridge). Sensitivity
analysis then confirmed it isn't worth building a better forward model: `K_initial` (the absolute
`K_vasc` level a static vascular target would pin) is **rank 183, p=0.70, non-significant** — the
tumor re-equilibrates to carrying capacity regardless. The sensitive vascular params
(`k_vas_growth` rank 21, `k_vas_decay` rank 49) are *rates*, which need a dynamic/perturbation
target (e.g. DCE-MRI perfusion response to anti-angiogenic — functional readout, not anatomical
MVD), not a diagnosis snapshot. Vascular axis stays constrained indirectly via the VEGF-concentration
target + tumor size; encode PDAC hypovascularity as a qualitative bound if desired.

### To run
`scripts/staged_extraction.py` hardcodes `TARGET_KIND` and the input path. For this batch:
1. Set `TARGET_KIND = "cal"` (reads `notes/cal_targets.csv`, writes to `calibration_targets/<scenario>/`).
2. Point the cal-mode `TARGETS_CSV` at `notes/cal_targets_expansion_2026-07.csv` (or copy its rows into `notes/cal_targets.csv`).
3. Extracted YAMLs land in `work/staged_extraction_cal/<target_id>/` for review, then move to `calibration_targets/baseline_no_treatment/`.

## Tier 2 — blocked on a prerequisite (NOT in the CSV)

These were high-value in the review but cannot be a `CalibrationTarget` against the current
model as-is. Each needs a structural prerequisite first.

- **Spatial CD8 exclusion** (intraepithelial vs stromal CD8 ratio; PDAC's signature).
  Blocker: `V_T` is well-mixed — exclusion is represented as a *rate throttle* (`H_pore_T`,
  CXCL12 axis), not two spatial pools, so there is no species to bind the observable to.
  Fix first: tag intraepithelial vs stromal CD8 sub-pools in `V_T` (same pattern as the
  `CD8_vic` / `CD8_TLA` sub-pools in `tla_module.m`). Then extract the ratio.

- **Chemotherapy response** (FOLFIRINOX / gem-nab; Cy-driven Treg depletion, tumor shrinkage).
  Blocker: no standalone chemo scenario (`gvax_nivo_sbrt` bundles Cy+SBRT+GVAX+nivo). The
  model does carry cyclophosphamide (`V_C.Cy`). Fix first: author a chemo scenario YAML
  (+ PK), then add treatment-response targets (tumor fold, Treg fold at cycle end).

- **Checkpoint-monotherapy negative control** (anti-PD-1 / anti-CTLA-4 ~0% ORR in PDAC).
  Blocker: no mono scenario, and outcome endpoints (ORR/OS/RECIST) are deliberately held out
  in `calibration_targets/predictions/`. This is a cheap *structural falsification* target but
  belongs in the held-out/validation set, not calibration.

## Deferred (unchanged)
- Absolute cytokine/chemokine concentrations (TGFb, IFNg, CXCL9/12, CCL5, arginase, PDGF, IL-12):
  see `notes/calibration/pdac_cytokine_chemokine_targets.csv`. IHC/RNA -> nM unit bridge is
  awkward; let sensitivity screening decide which matter before spending extraction effort.
- Metabolism (lactate/glucose/pO2): dropped — no longer model species (lactate target is in `excluded/`).
- `circulating_cd8_treg_ratio_baseline`: DROPPED 2026-07-13 after lit search. A direct same-cohort
  blood CD8/Treg ratio in strictly untreated PDAC is uncommon, and the pipeline warned against
  synthesizing it by pairing a CD8-only with a Treg-only paper. The 2026 iScience cohort
  (`isci.2026.115034`) reports CD8 and Treg together, so the ratio falls out of
  `circulating_cd8_count_baseline` + `circulating_treg_fraction_cd4_baseline` — compute downstream
  rather than extract (avoids a likelihood-correlated third target).
