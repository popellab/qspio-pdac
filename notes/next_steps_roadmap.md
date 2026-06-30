# PDAC model: next steps and platform roadmap

Notes from the 2026-06-09 lab-meeting prep. Captures where the model stands and the
work ahead, in rough dependency order. The current calibration is a finished,
self-contained piece; everything below is follow-on.

## Where things stand

The neoadjuvant GVAX +/- nivolumab model is calibrated and in good shape. The
structural defects found this spring are fixed (growth-rate/carrying-capacity floor,
the IL-2 niche correction, the cytokine-source and TGF-beta gate work, and the
checkpoint and trafficking additions), inference runs through the two-stage
submodel-prior plus NPE pipeline, and the production fit (`figures/sbi_fsyn_30k_maf`,
30k draws, small MAF) covers all 61 targets once measurement error is folded in. This
is paper #1 and it does not depend on any of the work below.

## Progress checklist (updated 2026-06-12)

Done:

- [x] **Track C Stage 1 — urelumab / CD137 (4-1BB) agonist module + Arm-C
  scenario.** Mechanism and the `gvax_nivo_urelumab_neoadjuvant_heumann2023`
  day-21 scenario are built and simulate. *Validation against Heumann's
  primary endpoint (intratumoral CD8+CD137+ density in TLAs, 3.72/0.18/27.9%)
  is still blocked* — the model has no TLA compartment, and Arm C currently
  reuses the gvax_nivo day-21 panel as a placeholder, so `CD137_50` /
  `N_div_CD137` are unidentified (urelumab shifts the bulk observables <=2.3%).
  Arm C is a forward prediction, not a calibrated arm, until the Heumann
  S3/S4/S5 paired targets are extracted.
- [x] **urelumab submodel anchors.** `CD137_50`
  (`cd137_division_dose_response`, Leitner EC50) and the division-destiny
  `N_div_*` axis (`division_destiny_summation`) that CD137 plugs into.
- [x] **GVAX / intradermal submodel anchoring — load-bearing set.** The 06-09
  gap below ("only 8 of ~28 anchored, core vaccine machinery prior-only") is
  largely closed by the 2026-06-11 reconciliation batch. Newly anchored:
  `k_GVAX_present`, `k_GVAX_clearance`, `k_GMCSF_prod`, `k_GMCSF_deg`,
  `EC50_P1_mature`, `k_P1_deg_ID`, `k_APC_recruit_ID`, `k_APC_recruit0`,
  `k_APC_mig_ID_LN`, `y_Ag_per_cell`, `k_cDC1_Ag_transfer` (on top of
  `EC50_GMCSF` / `k_APC_mature_ID` already on main). Remaining prior-only:
  `K_APC_mig`, `k_APC_death_ID`, `k_mAPC_death_ID`, `K_APC_ID`,
  `sigma_P1_per_mAPC`.

Still open — near-term (paper #1: Track A validation + Track B virtual
populations), rough dependency order:

- [ ] **Treatment-scenario PRCC** (on `gvax_nivo_neoadjuvant` and Arm C) —
  moved to the front. Ranks the treatment-axis params worth anchoring, and
  confirms whether the CD137 params register at all on the bulk d21
  observables (we already see urelumab shifts them <=2.3%, so PRCC will likely
  show CD137 is bulk-invisible — which is the motivation for the TLA
  compartment below).
- [ ] Internal hold-out refit + predict held-out targets.
- [ ] Clinical predictive uncertainty (`run_ppc_clinical` on promoted posterior).
- [ ] Public single-cell cross-check (Peng 2019, Steele 2020) — external
  never-fit check of the baseline immune composition against two human-PDAC
  scRNA-seq atlases.
- [ ] Independent-cohort validation — Lutz 2014: CD8/Treg densities
  (compartment-free, can do now) + TLA prevalence (33/39 vaccinated vs 0/54;
  needs the TLA compartment below).
- [ ] **Hierarchical SBI -> virtual populations** (Track B). Infer the
  population mean + between-patient spread (mu, omega) and sample virtual
  patients, instead of one posterior over a single representative patient.
  `workflows/hierarchical_sbi_workflow.py` is the starting point but the
  parameter set / observable mapping / prior structure have all moved since it
  was last exercised — budget real time.
- [ ] Write-up (paper #1).

Still open — Arm C / TLA (completes Track C Stage 1). These are coupled and
gated on one structural addition:

- [ ] **Simple TLA compartment** — a GVAX-primed tertiary-lymphoid-aggregate
  niche. The linchpin: it unblocks the Arm-C primary endpoint *and* the Lutz
  TLA-prevalence validation, and it is the prerequisite for ever identifying
  `CD137_50` / `N_div_CD137`, since the CD137 effect is invisible on the bulk
  d21 readouts. Lutz 2014 is both the founding TLA dataset and the validation
  cohort for it.
- [ ] **Arm-C calibration targets** — Heumann 2023 S3/S4/S5 bulk d21 readouts
  + the published primary endpoint (intratumoral CD8+CD137+ density in TLAs,
  3.72 / 0.18 / 27.9% across arms A/B/C). Turns Arm C from a forward
  prediction into a calibrated arm. The TLA-density endpoint depends on the
  compartment above; the bulk S3/S4/S5 readouts can be extracted independently.

Parked (separate branches):

- Bin-B structural EC50s (`X_50 = alpha * S_ref`) — `feature/binb-structural-ec50s`.
- Carrying-capacity / VDT redesign (the one real `tumor_fold` misspecification)
  — `notes/HANDOFF_growth_carrying_capacity_redesign.md`.
- Track C Stage 2 (resection / debulk + adjuvant) — `feature/post-soc-mrd-baseline`.

## Track A: finish and validate the current model

Near-term, before any model extension:

- Internal hold-out: drop a subset of calibration targets, refit on the rest, and
  predict the held-out ones. Shows the fit captures structure rather than memorizing
  points.
- Independent cohort: Lutz 2014 (Cancer Immunol Res). It is currently only a
  qualitative citation in the provenance, so its quantitative readouts are already
  held out. Extract them as validation targets, starting with the tertiary lymphoid
  aggregate prevalence (33/39 vaccinated vs 0/54 unvaccinated) and the CD8/Treg
  densities. Optionally scrub the three secondary-citation mentions in the cd8_fc and
  tumor_fold targets so "never fit" is literally true.
- Public single-cell: cross-check immune composition against Peng 2019 and Steele 2020.
- Clinical predictive uncertainty: the OBED / `run_ppc_clinical` machinery is already
  in place; run it on the promoted posterior.
- Firm up the GVAX / intradermal-compartment data. Of the ~28 free parameters in the
  GVAX module, only 8 are submodel-anchored, and 5 of those are cyclophosphamide PK/PD
  (`k_Cy_on`, `k_Cy_clear`, `k_Cy_eff_decay`, `Cy_eff_50`, `Emax_Cy_Treg`); the others
  are `EC50_GMCSF`, `k_APC_mature_ID`, and `J_mature_ID`. The core vaccine machinery is
  essentially prior-only: APC recruitment / migration / death in the intradermal depot
  (`k_APC_recruit_ID`, `k_APC_recruit0`, `k_APC_mig_ID_LN`, `K_APC_mig`, `k_APC_death_ID`,
  `k_mAPC_death_ID`, `K_APC_ID`), antigen loading and transfer (`sigma_P1_per_mAPC`,
  `y_Ag_per_cell`, `k_cDC1_Ag_transfer`, `EC50_P1_mature`, `k_P1_deg_ID`), GM-CSF
  production / degradation, and GVAX clearance / presentation. Extract submodel targets
  for the load-bearing ones (DC recruitment/maturation kinetics in a GM-CSF depot,
  antigen uptake per DC) before leaning on the vaccine arm for prediction — and
  especially before adding urelumab, which acts downstream of exactly this
  GVAX-primed APC -> T-cell expansion axis.
- Submodel-anchoring coverage audit (2026-06-10). Of the 236 varied parameters,
  134 (57%) are submodel-anchored (listed under `parameters:` in
  `submodel_priors.yaml`). Coverage is good on the structural/baseline axes
  (macrophage/MDSC ~77%, cancer growth/vasculature ~70%, CD8 numbers/exhaustion
  ~69%, fibroblast/ECM ~67%) and thin on the treatment-response axes (cytokine/
  chemokine ~52%, Treg ~47%, APC/DC priming ~44%, Th/CD4 ~29%, GVAX/intradermal
  ~25%, NK ~12% — the NK module is almost entirely prior-only). Two importance
  lenses, and they disagree:
    - PRCC (trustworthy but baseline-only) flags these unanchored baseline-TME
      drivers: `q_CD8_T_in` (#6, CD8 trafficking into tumor — top driver, and
      central to the effector-delivery / killing question), `d_crit_APC` (#15),
      `k_CD4_death` (#25), `N_IL2_CD4` (#38), `vol_myCAFcell` (#47),
      `N_div_costim` (#50), `k_IL10_sec` (#64).
    - PRCC is structurally BLIND to treatment-axis params: it was computed only
      on `baseline_no_treatment`, so vaccine/checkpoint/costim params that are
      inert without treatment never register (`k_GVAX_present` and `PD1_50` are
      absent from the ranking; `EC50_GMCSF` is #214). These are exactly the
      poorly-anchored, urelumab-relevant ones.
  Meta-finding + highest-leverage fix: there is no treatment-scenario sensitivity
  analysis. Run PRCC on `gvax_nivo_neoadjuvant` (and, once built, arm C) — same
  machinery, different `SCENARIO`/targets — to get a ranked list of the
  treatment-axis params worth anchoring. Priority anchoring once that list
  exists: CD8 trafficking (`q_*_T_in`), division-destiny/costim (`N_div_costim`,
  `N_IL2_CD4`, `CD28_CD8X_50` — the axis CD137 plugs into), GVAX/APC priming,
  then the NK and Th/CD4 module gaps if the treatment-PRCC says they matter.
- Write up.

## Track B: virtual populations via hierarchical SBI

The goal is proper virtual-patient generation: instead of one posterior over a single
representative patient, infer the population-level mean and between-patient spread,
then sample virtual patients from that population. `workflows/hierarchical_sbi_workflow.py`
is the starting point (it infers a population mu and omega), but it will need a fair
amount of work to be production-grade for this model. The parameter set, the observable
mapping, and the prior structure have all moved since it was last exercised, so budget
real time here. This is a calibration extension with a different inference target, not
a config change.

## Track C: build out the full Heumann platform trial

The model today represents only a thin slice of NCT02451982: a single neoadjuvant
priming cycle (cyclophosphamide on day 1, GVAX on day 2, with or without nivolumab)
read out at the day-21 resection snapshot, for arms A and B. The actual platform trial
is a neoadjuvant -> resection -> adjuvant architecture spanning about a year, with a
third arm and a long-horizon survival endpoint. Because the hard infrastructure already
exists (the mechanistic model, the SBI pipeline, the long-horizon engine that already
runs to 1095 days, the MATLAB-to-C++ codegen), this is additive and can be staged.

Stage 1, small and high-value: add urelumab (the CD137 agonist) and arm C at the
existing day-21 endpoint. The exhaustion machinery it acts on is already present from
the anti-PD-1 reinvigoration work. Validates directly against Heumann's published
primary endpoint, the intratumoral CD8+CD137+ density in tertiary lymphoid aggregates
(3.72%, 0.18%, 27.9% across arms A/B/C).

Stage 2, medium: add the surgical resection event and the adjuvant vaccine cycles, then
run the existing long-horizon engine to predict per-arm disease-free and overall
survival (median DFS 13.9/15.0/33.5 months; OS 23.6/27.0/35.6 months). The genuinely new
pieces are the resection event (debulk the tumor at resection time and perturb the
immune compartments) and a recurrence threshold that maps residual-disease regrowth to
DFS/OS.

Stage 3, heaviest, last: standard-of-care adjuvant chemotherapy, which in the trial was
not one regimen but several (mFOLFIRINOX, gemcitabine+capecitabine,
gemcitabine+nab-paclitaxel, gemcitabine alone, distributed differently by arm), plus
optional chemoradiation. This is the largest new chunk because it means cytotoxic-chemo
pharmacology for several agents, but cytotoxic PD is standard QSP territory and not new
biology.

Throughout, tertiary lymphoid aggregates are the natural mechanism to add as the GVAX
priming niche, and Lutz 2014 is both the founding TLA dataset and the validation cohort
for it.

## Track D: model freeze and a large reference posterior

Once the model is structurally final for whatever scope we are committing to (at minimum
the current model plus the virtual-population work), freeze it: bump the model version,
lock the prior and structure, and run a large simulation campaign on the order of 100k
draws or more. Train and promote the resulting posterior as the canonical reference.
Everything downstream (clinical predictive uncertainty, virtual-patient cohorts, scenario
predictions, sensitivity analyses) then runs against that single promoted reference
posterior rather than ad hoc smaller runs.

The sequencing point that matters: the freeze should come after the structural work we
intend to include, not before. Adding a platform mechanism after the freeze invalidates
the frozen posterior and forces a re-run of the 100k campaign. So the open decision is
whether the big freeze happens on the current-plus-VP model (paper #1 plus virtual
populations), with the platform build as a later, separately-frozen expansion, or whether
we wait and freeze once after some of the platform stages land. The cheaper path is
almost certainly to freeze the current-plus-VP model first, get the reference posterior
and the downstream results, and treat the platform as its own later cycle with its own
freeze.

## Rough dependency order

1. Track A validation and write-up. Can proceed now; gates nothing.
2. Track B virtual-population hierarchical SBI. Calibration extension.
3. Track D freeze and the 100k reference posterior, once B is done.
4. Track C platform stages, as a later expansion. Each stage would eventually want its
   own re-freeze.
