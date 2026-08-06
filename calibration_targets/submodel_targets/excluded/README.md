# Excluded submodel targets

YAMLs here pass Pydantic schema validation but target **parameters that are
not currently in the active PDAC model** — their upstream modules (e.g.,
`chemotaxis_module`, `NK_module`, `hypoxia_module`) exist in `core/modules/`
but are not wired into `scripts/immune_oncology_model_PDAC.m`.

Retained for provenance so the literature extractions aren't lost. If you
wire the module back in, move the YAML back to `../` and re-run
`make check-submodel-sync`.

Scanned and skipped by:
- `scripts/check_submodel_sync.py`
- `tests/scenarios/test_calibration_targets.py`
- the submodel-posterior aggregator that produces `submodel_priors.yaml`

Wrong-quantity source — niche threshold is phenomenological (moved 2026-06-15):
- `CXCL13_50_TLA_PDAC_deriv001.yaml` — Cosgrove 2020 measures B-cell *chemotaxis*
  dose-response (the CXCL13 concentration for half-maximal B-cell migration, ~0.1
  nM on real CXCL13). The QSP `CXCL13_50_TLA` is a different quantity: the threshold
  for tertiary-lymphoid-aggregate *niche formation* in `tla_module.m`
  (`H_CXCL13 = CXCL13/(CXCL13 + CXCL13_50_TLA)` driving `d(TLA)/dt`). And it lives
  on a different scale — the model's CXCL13 is an abstract organizer signal that
  runs ~500× below real biochemical CXCL13, because the FDC-like / CXCL13⁺
  fibroblast organizer cell that concentrates the chemokine isn't modeled. No
  honest translation_sigma bridges 500× between a real-concentration chemotaxis
  EC50 and a model-internal phenomenological threshold. After exclusion,
  `CXCL13_50_TLA` falls back to a CSV-only prior recentered at the phenomenological
  niche-formation value (~2e-4 nM, wide σ) so SBI fits it against the realized
  within-TLA CD8 targets. Retained for provenance — if the organizer cell is added
  to the model (so the model's CXCL13 carries real biochemical units), the Cosgrove
  chemotaxis anchor can be re-introduced. See
  `notes/model/tla_cxcl13_urelumab_investigation.md` §9.

Wrong-scale source — chemokine EC50 vs phenomenological model chemokine (moved 2026-06-23):
- `CXCL9_50_Trec_PDAC_deriv001.yaml` — Loetscher 1998 measures CXCR3⁺ T-cell
  *transwell chemotaxis* dose-response on real CXCL9 (half-max ~1 nM). The QSP
  `CXCL9_50_Trec` gates IFNγ-induced CD8/Th/NK recruitment into the tumor
  (`H_CXCL9_Trec = CXCL9/(CXCL9 + CXCL9_50_Trec)` in `chemotaxis_module.m`), but the
  model's `V_T.CXCL9` runs ~4000× below real biochemical CXCL9 (~3e-4 nM vs ~1 nM)
  because the activated-endothelium / local-gradient concentrating structure that
  produces the real chemotactic field isn't modeled — same pathology as
  `CXCL13_50_TLA`. With the anchor at 1 nM, `H_CXCL9_Trec ≈ 0.0002` and the entire
  CXCR3 recruitment route is dead, so the treated CD8 fold-change had no working
  conduit (cd8_fc ~1.3x vs observed 6.6x). After exclusion, `CXCL9_50_Trec` falls
  back to a CSV-only prior recentered at the model's CXCL9 operating scale (~3e-4 nM,
  wide σ) so SBI fits it against the realized recruitment / fold targets. Retained for
  provenance — if a CXCL9-concentrating compartment is added (so the model's CXCL9
  carries real biochemical units), the Loetscher anchor can be re-introduced. See
  `notes/model/cd8_treatment_fold_restructure_plan.md`.

Removed param — CD137 mechanism refactored to TLA (moved 2026-06-15):
- `cd137_division_dose_response_PDAC_deriv001.yaml` — `target_id:
  cd137_division_dose_response` (Leitner/Chacon reporter expansion dose-response).
  Its forward model is `added_divisions = N_div_CD137 * C / (CD137_50 + C)`, built
  on `N_div_CD137`, which is **retired** from the model — the 4-1BB/urelumab effect
  was moved out of the `N_aT` division-destiny rule (`cytokine_tcell_module.m:149`,
  no CD137 term) into within-TLA CD8 activation in `tla_module.m`. `N_div_CD137`
  is gone from `parameters_PDAC.m` (retirement note ~line 470) and `pdac_priors.csv`.
  The target stayed dormant until the new standalone `CD137_50` target merged with
  it (shared `CD137_50`) and the regen surfaced the dead `N_div_CD137` reference,
  dropping the whole merged component. `CD137_50` is now anchored by its own
  dedicated target (Leitner Table 1 EC50 + Chin cross-check) and `k_CD137_act`
  covers the activation kinetics. Re-extract against the TLA params if the
  reporter expansion data is still wanted.

Current contents — module not active (moved 2026-04-21):
- `VEGF_norm_50_PDAC_deriv001.yaml` — hypoxia/VEGF module

Removed param — generic `TGFb_50` split (moved 2026-06-06):
- `TGFb_50_PDAC_deriv001.yaml` — `target_id: TGFb_50` (Chen2003 TGFb dose-response
  on Th->Treg / M1->M2). The generic `TGFb_50` was split into context-specific
  EC50s (mid-tier #13, `cytokine_tcell_module.m:103`) and no longer exists in the
  model or `pdac_priors.csv`. The orphaned target was still in the active dir,
  failing validation (`Foxp3_TGFb0p2` error model: zero bootstrap spread) and
  breaking the `TGFb_EC50_immune` group's `base_prior` derivation (member
  `TGFb_50` not in priors CSV). Also removed `TGFb_50` from that group in
  `submodel_config.yaml`. If the Chen2003 dose-response is still wanted, re-extract
  it against a surviving EC50 (e.g. `TGFb_50_APC` for the Th->Treg Hill).

Reactivated 2026-05-17 (chemotaxis module wired back in):
- `CXCL9_50_Trec_PDAC_deriv001.yaml` → moved back to `../`
- `IFNg_50_CXCL9_PDAC_deriv001.yaml` → moved back to `../`

Reactivated 2026-05-31 (NK module wired back in 2026-05-13, commit 8ef0aae):
- `k_NK_kill_PDAC_deriv001.yaml` → moved back to `../`
- `TGFb_50_NK_PDAC_deriv001.yaml` → moved back to `../` (kept standalone, not
  re-pooled into the TGFb_EC50_immune group — it has its own direct target)
- `IL10_50_NK_PDAC_deriv001.yaml` → moved back to `../` after a units fix: the
  2026-04-23 extraction declared `IL10_50_NK` in `ng/mL` and fit its shared
  cytotox/IFNg Hill in ng/mL space; the current schema requires `nanomolarity`.
  Added IL-10 monomer MW 18.6 kDa + derived nM dose inputs (IL10_50_M2/APC/Treg
  convention) and pointed the Hill at the nM doses, so the fitted EC50 is now in
  nM. Carson1995 Fig 6B added separately as the deriv002 multi-source anchor.

Current contents — parameter-semantic mismatch (moved 2026-04-28):
- `k_C1_growth_kim2017_PDAC_deriv001.yaml` — Kim 2017 reports 2D-monolayer
  population doubling time on PDAC primary cell lines, which measures
  intrinsic cell-cycle proliferation. The QSP `k_C1_growth` parameter
  semantically represents the *net effective in-vivo growth rate*
  (the role TVDT-derived deriv001/deriv002 fill). Combining the 2D
  cell-cycle target with the TVDT-derived ones produced a composite
  posterior at 0.111/day that pushed evolve_to_diagnosis below the
  120-day natural-history floor (~38% sim failure rate), since the
  model parameter can't disentangle a fast cell-cycle from in-vivo
  death, hypoxia, and stromal accumulation. Retained for provenance —
  if a PDX/in-vivo cancer-cell-only target is later extracted (e.g.,
  human-mitochondrial or human-cytokeratin-quantified PDX growth),
  this upper-bound 2D anchor can be re-introduced alongside it.

Current contents — wrong-indication source (moved 2026-04-29):
- `q_CD8_T_in_PDAC_deriv001.yaml` — Boissonnas 2007 reports OT1 transgenic
  CD8 transfer kinetics in a mouse melanoma model. The cross-species
  translation to human PDAC TIL trafficking is off by ~3 OOM (the
  composed Boissonnas-pulled prior 95th-pct of 3.78e-4 caps `cd8_density`
  at ~2.3 cells/mm² vs obs 139 — joint reachability 1.27% in the
  feature/cd8-in-tumor-expansion 5k prior PC). Even after adding the
  in-tumor TIL proliferation mechanism (k_CD8_T_pro), the trafficking
  ceiling imposed by this submodel target is the binding constraint.
  Action: excluded the YAML and widened the CSV-only prior on
  q_CD8_T_in from σ_log=0.7 to σ_log=2.0 (95th-pct ratio over CSV
  median: 4× → 50×, accommodating the 60× density gap distributed
  across q_CD8_T_in + k_CD8_T_pro + upstream priming levers). Retained
  for provenance — if a primary human PDAC TIL trafficking measurement
  becomes available (intravital microscopy, adoptive transfer kinetics
  in PDX, or quantitative migration-rate inference from spatial mIHC
  gradients), this mouse-OT1 anchor can be re-introduced as one
  component of a multi-source extraction with appropriate
  translation_sigma.

Current contents — parameter-semantic mismatch (moved 2026-05-02):
- `APC0_cDC1_T_PDAC_deriv001.yaml` and `APC0_cDC2_T_PDAC_deriv001.yaml` —
  Plesca 2022 reports realized intratumoral cDC1/cDC2 density via mIHC. The
  forward models in these targets equate the QSP parameter `APC0_cDC{1,2}_T`
  directly to that realized density (cDC1 target uses a stale `H_ECM_APC_mig`
  with assumed occupancy ~0.6; cDC2 target asserts `H_pore_APC ~ 0` at
  baseline). At default ECM, `H_pore_APC ≈ 0.98` in the active model and
  the maturation drain (`k_APC_mat_cDC1 = 2.0/day` vs `k_APC_death ~ 0.4/day`)
  attenuates realized density ~50–200× below the parameter. Plus the
  literature consensus (Hegde 2020, Lin 2020, Salmon 2016, Böttcher 2018,
  Liu 2007/2009) is that intratumoral cDC1/cDC2 are recruitment-and-apoptosis
  dominated, not homeostatically defended — the V_T equation form is recruit
  + first-order death (NOT homeostatic relaxation), so the parameter is a
  *recruitment-target density* (`k_recruit / k_APC_death` numerator), not a
  realized density. The same Plesca data is anchored correctly by the
  full-model calibration targets at
  `calibration_targets/baseline_no_treatment/cdc{1,2}_density_baseline_*.yaml`,
  which evaluate the realized-density observable against the model's full
  attenuation chain. Renamed `APC0_cDC{1,2}_T → cDC{1,2}_recruit_target_T`
  in the same change; widened σ from 0.7 to 2.0 to allow the prior to reach
  Plesca-scale realized density via SBI. See
  `notes/model/cdc1_homeostasis_vs_recruitment.md` for the biology rationale.

Current contents — marker-definition mismatch (moved 2026-05-18):
- `k_M1_pol_PDAC_deriv002.yaml` — De Simoni 2023 reports PDAC TAM density
  by IHC using **iNOS (M1) vs CD163 (M2)**, yielding CD163:iNOS ≈ 18:1.
  This anchors the `k_M2_pol / k_M1_pol` ratio at iNOS-strict-marker
  accounting. The realized calibration targets it conflicts with use
  looser multi-marker panels:
    - `baseline_no_treatment/m1_m2_ratio_PDAC_deriv001.yaml` (Costa 2022)
      uses mIF panel (CD68, CD163, IRF5, CD86, CD206) → ratio ~1:1
    - `gvax_nivo_neoadjuvant/m1_m2_ratio_gvax_nivo_d21_PDAC_deriv001.yaml`
      (Li 2022) uses mIHC → ratio ~1:1
  The YAML's own `key_study_limitations` flags this: *"iNOS is a stricter
  M1 marker than CD86. Some CD86+ macrophages would not be iNOS+,
  explaining the higher M2:M1 ratio here. The nuisance Hill terms
  partially absorb this."* The nuisance Hills in the in-vitro forward
  model do not in fact carry the marker bias forward into k_M2_pol /
  k_M1_pol — the inferred ratio (~12×) was baked into the SBI prior and
  produced Mac_M2/Mac_M1 ≈ 7.3 at submodel medians vs target ~1.0. Even
  saturating `k_IFNg_NK_sec ×1000` only drops M2:M1 to 4.7, because the
  rate-constant imbalance dominates Hill engagement. After exclusion,
  k_M2_pol stays anchored by `k_M2_pol_PDAC_deriv001.yaml` (Unuvar-Purcu
  2022, in-vitro IL-10-induced kinetics — not a ratio target), and
  k_M1_pol falls back to the CSV-only prior (median 0.045/day, σ=1.0).
  Retained for provenance — if Gu 2023 (CD86-marked, 2.3:1) is later
  extracted as a parallel anchor with translation_sigma absorbing the
  marker spread, both can be re-introduced as a multi-source target.
  See trace at `/tmp/m2_cluster_trace_2026-05-18/`.

Current contents — wrong-indication / wrong-system source (moved 2026-05-18):
- `p1_50_PDAC_deriv001.yaml` — Sykulev 1996 measures the agonist pMHC
  density at half-maximal cytolysis for the **2C transgenic TCR** vs
  **QL9 strong-agonist peptide** on **T2-Ld TAP-deficient** target
  cells. The composed posterior (lognormal median 8.5e-4 molecule/μm²,
  σ_log=0.73) anchors p1_50 ~32× above the CSV start (2.6e-5) and
  ~100× above the value needed to release the multiplicative
  `H_P1 × k_CD8_T_pro` gate on V_T.CD8 expansion (sweep at
  `/tmp/cd8_sweep_2026-05-18/`). The CTL-sensitivity biophysics in this
  system is not representative of polyclonal endogenous TCRs against
  weak PDAC neoantigens (typically 2–3 OOM less sensitive). At
  submodel-median p1_50, H_P1 ≈ 0.07 throughout simulation, gating
  local CD8 proliferation to ≈0.006/day vs k_CD8_death = 0.05/day
  (net decay of -0.044/day, sustained only by trafficking). After
  exclusion, p1_50 falls back to the CSV-only prior (median 2.6e-5
  molecule/μm², σ_log=1.0), whose tail reaches ~1e-5 and engages
  H_P1 ~ 0.9. Retained for provenance — if a primary PDAC-relevant
  polyclonal TCR sensitivity measurement becomes available (e.g.,
  patient-derived TIL TCR-pMHC affinity panels with quantified
  agonist density), this in-vitro 2C anchor can be re-introduced as
  one component of a multi-source target with appropriate
  translation_sigma. See `/tmp/handoff_cd8-sweep-complete_2026-05-18.md`
  for the diagnostic sweep.

Current contents — parameter-semantic mismatch (moved 2026-04-29):
- `f_stroma_max_torphy2018_PDAC_deriv001.yaml` — Torphy 2018 reports tumor
  stroma density (TSD = stromal area / total tumor area, median 0.60 in
  Denmark cohort n=123). The forward model is identity:
  `f_stroma_max = TSD/(1-TSD)` (stroma:epithelium *area* ratio). But the
  QSP `f_stroma_max` is a CAF *count* ratio (= aPSC_total / C_total at
  saturation). The YAML's own text correctly notes that "stroma includes
  acellular ECM (~40-60% of stromal area in PDAC) plus immune and
  vascular cells" and "the effective CAF:cancer ratio is roughly 0.3×
  the stroma:epithelium ratio," but the code applies no such correction
  and there is no implemented translation_sigma. The target therefore
  pushed the joint Ogawa+Torphy posterior to fs ≈ 2.43 — ~8× above the
  Ogawa-alone prior-median value (0.285) and the back-of-envelope cellular
  count ratio derived from Bengtsson + Ogawa area data (~0.3). With
  Ogawa2021 alone, joint NPE has the freedom to reach the single-observable
  optimum for stromal_fraction (~0.5). Retained for provenance — if a
  CAF-fraction-of-stroma submodel is added to apply the 0.3× correction
  with proper uncertainty propagation, this TSD anchor can be re-introduced
  in that revised form.

Current contents — parameter-semantic mismatch, unblocked by C_cap0 (moved 2026-06-02):
- `k_C1_growth_intrinsic_PDAC_deriv001.yaml` — Usman 2022 (DOI
  10.1038/s41525-022-00342-9) reports ~7-day doubling of patient-derived PDAC
  organoids, which measures *intrinsic cell-cycle proliferation* (same class
  as the excluded Kim2017 2D-monolayer anchor above). The QSP `k_C1_growth` is
  the *net effective in-vivo growth rate* (the role the TVDT-derived deriv001
  Ahn / deriv002 Jang targets fill). The organoid target pulled the composite
  posterior to ~0.0495/day — ~6× the clinical-VDT value (~0.008).

  Unlike Kim2017, this inflation was previously **load-bearing**: the old
  stroma-proportional carrying capacity (C_max ∝ C_total, headroom C_max/C
  pinned ~1.9× at every size) could not grow a 3.2 cm tumor at the clinical
  rate — it self-limited at ~1.5 cm — so the inflated intrinsic rate was the
  only way `evolve_to_diagnosis` reached diagnosis size. Excluding it alone
  collapsed sim success (most draws stalled below 3.2 cm).

  The `C_cap0` carrying-capacity floor (parameters_PDAC.m; fibroblast_module_
  enhanced.m C_max rule, commit f11118a) removes that dependency: at
  C_cap0 ≈ 1.7e9 the model reaches 3.2 cm at the clinical k_C1_growth = 0.008
  with realized net VDT ~145 d and stromal_fraction preserved. With the floor
  in place the organoid target is now excludable, returning the k_C1_growth
  posterior to the clinical-VDT value. Retained for provenance — if a
  PDX/in-vivo cancer-cell-only growth target is later extracted it can be
  re-introduced as an upper-bound intrinsic-rate anchor alongside the TVDT
  targets. See notes/HANDOFF_growth_carrying_capacity_redesign.md (Q1 results).

Double use against a population-inference row (moved 2026-08-05):
- `k_C1_growth_PDAC_deriv001.yaml` — Ahn 2017 clinical tumour volume doubling
  time, `vdtime_mean = 132.3 d`, `vdtime_sd = 132.1 d`, n=100. Not a
  parameter-semantic problem: this is the right quantity for `k_C1_growth` and
  it is the sibling of the Jang2015 target that stays. It is excluded because
  the *same two numbers* are the observed statistics of
  `clinical_progression/tumor_doubling_time_PDAC_deriv001.yaml` on cohort
  `ahn2017_tvdt`, which the population fit scores. Feeding them to both the
  stage-1 prior and the likelihood counts one study twice, and the draft's
  eq:muprior is a prior on `mu` only if the stage-1 sources are disjoint from
  the fitted cohorts. Sweeping `source_ref` across all 160 submodel targets
  against the registry's `source_tag` found 3 overlaps in 156 distinct sources;
  this was the only one carrying information. Ogawa2021 overlaps but stage-1
  learned nothing from it (σ 0.700 → 0.712); Li2022 overlaps on a different
  measurement (arm A LA versus the fitted nonLA rows).

  Effect, measured rather than assumed: `k_C1_growth` median 0.007275 → 0.007178,
  so the value the C_cap0 work anchored is preserved, and σ 0.4525 → 0.5330,
  which is the double count coming out. The `copula` block is byte-identical, so
  `L_R` and the emulator's parameter ordering are unaffected. The width gate is
  unmoved: mean shortfall -0.223 → -0.226 log units, max |z| 7.74 either way.
  `k_C1_growth` also leaves the `population` block, so it has no measured-omega
  entry; inert today, since `vpop_fit.build_prior` declares every width assumed,
  but it matters once eq:omegameas is wired.

  Retained for provenance — re-introduce it if `tumor_doubling_time` is ever
  dropped from the calibration corpus. The two are mutually exclusive rather
  than independently good or bad.

Wrong-scale source, and a slope the model cannot hold (moved 2026-08-05):
- `K_C_exh_PDAC_deriv001.yaml` — Cornberg 2013 measures loss of NP396-specific
  CD8 polyfunctionality across LCMV clone 13 inocula (2e4, 2e5, 2e6 pfu) at day
  13. The QSP `K_C_exh` is a cancer cell number: `C_total/(C_total + K_C_exh +
  cell)` gates basal CD8 and Th exhaustion (ODE_system.cpp:3277, :3559). The
  target fits an EC50 in pfu and hands it to a parameter in cells, 2.3 decades
  from the CSV prior at 1e8. Its own `identifiability_notes` acknowledged this
  and deferred to translation sigma, but translation sigma is ~0.33 decades and
  it widens a likelihood rather than recentring one.

  A free pfu-to-cell conversion `s` is not the fix: `s*d/(s*d + K)` equals
  `d/(d + K/s)`, so only `K/s` is identified and the target would return the
  prior. The slope rules it out independently. The two usable points imply a
  Hill coefficient of 0.130, while the model's term is strictly n=1 with no
  coefficient parameter to fit (`QSP_enum.h` has no `n_C_exh`). An n=1 curve
  pinned to the medium dose predicts 0.899 exhaustion at the high dose against
  0.546 observed. A scale factor slides a Hill sideways; it cannot flatten one,
  so no `(s, K)` pair fits both points. Freeing the coefficient anyway would fit
  two observables with two parameters — zero residual degrees of freedom, and
  coverage 1.00 by construction — while returning a half-max off a curve almost
  eight times shallower than the one the simulator consumes.

  Before exclusion the target covered 0/2 either way; the reflected declarative
  hill it shipped with scored better only because a term evaluated three decades
  off its EC50 returns nearly 1.0, so the orientation and scale errors partly
  cancelled. This was the only target fitting `K_C_exh`, which now falls back to
  its CSV-only prior. That prior is hand-set (`parameters_PDAC.m` records
  `derivedFrom = {'estimated'}`), not derived, so `K_C_exh` is now a
  prior-carried parameter. `k_CD8_basal_exh` and `k_Th_basal_exh` reference the
  term only to assert it saturates in advanced PDAC (`C_total >> K_C_exh`) and
  state that `K_C_exh` is not constrained by them, which is a one-sided bound
  consistent with 1e8 against `C_cap0 = 1.7e9`.

  Retained for provenance — re-introduce it only with an independent pfu-to-
  antigen-load mapping, and only if the exhaustion term gains a Hill
  coefficient. The quantity that would actually identify `K_C_exh` is exhaustion
  fraction against tumour burden in cells, in a syngeneic tumour model.

## `EC50_P1_mature_PDAC_deriv001.yaml`

An assay concentration that is not the model's antigen scale (moved 2026-08-05)

  The target reads a BMDC maturation dose-response against whole ovalbumin at
  10 to 10000 ug/mL, converted to 226 to 225733 nM, and fits `EC50_P1_mature`
  to it. The simulator applies that parameter to `V_ID.P1_GVAX / V_ID`, an
  antigen species whose steady state `parameters_PDAC.m` records as about
  0.009 nM. The two concentrations differ by roughly five orders of magnitude
  and are not the same quantity: one is the bulk protein a dish was fed, the
  other the model's free antigen in the injection depot.

  The consequence is silent. The fitted posterior of 2197 nM leaves the
  maturation Hill at 0.009 / (0.009 + 2197), about 4e-6, so GVAX-derived
  antigen contributes nothing to APC maturation and the pathway proceeds
  entirely through the GMCSF and baseline terms. That is the exact failure
  `parameters_PDAC.m` records fixing on 2026-04-21, when the value was lowered
  from 10 nM to 0.1 nM; the extraction reintroduced it four orders further out.
  The Notes on that fix already marked the parameter a candidate for submodel
  extraction, so the target was written in good faith against the wrong scale.

  This was the only target fitting `EC50_P1_mature`, whose CSV prior returns to
  the model's 0.1 nM with a log-scale sigma of 1.0. That value is an estimate in
  the nanomolar-affinity range rather than a sourced measurement, so the
  parameter is now prior-carried; the sigma keeps the Hill factor between about
  0.011 and 0.39 across the prior, which leaves the pathway live in both tails.

  Re-introduce it only with a dose-response measured against the same free
  antigen concentration the model tracks, not against bulk protein fed to a
  culture.
