# PDAC Model Development Log

Working notes on model development decisions, observations, and reasoning. More granular than git commits — captures the *why* and cross-commit narrative.

See `notes/pdac_changelog.md` for the structured module-level changelog.

---

## 2026-02-20 14:00 — Gompertzian growth, vasculature fixes, and simulation stability

Switched cancer growth from logistic to Gompertzian (`d07ae18`) to get realistic evolution from healthy tissue to diagnosis. Logistic growth was too slow early on — tumors couldn't reach diagnosis size in reasonable timeframes. Gompertzian's fast-early/slow-late profile matches PDAC doubling time literature much better. Also moved the ECM-dependent carrying capacity rule from gvax_module to fibroblast_module_enhanced where it belongs, and added glucose-dependent cancer proliferation.

Immediately hit parameter problems (`971c3d6`): k_K_g was 50x too high (7.37 → 0.15) because it was inherited from the HCC model — PDAC is hypovascular compared to HCC. k_K_d was 10x too low (4e-5 → 4e-4) for stromal vessel compression. And k_lac_Csec had a 1000x unit error (5e-4 → 5e-7) from confusing µmol with nmol — lactate was running away to absurd concentrations. After fixes, diagnosis time went from 174 to 473 days which is more realistic for PDAC. Also guarded all fractional exponents against transient negative species values (`a06dddf`) — the ODE solver trial steps were producing complex numbers that silently corrupted trajectories, firing millions of warnings on HPC.

## 2026-02-20 20:00 — Surrogate sensitivity analysis and restriction estimator tuning

Built the surrogate sensitivity pipeline (`9b67cdc`): PRCC + random forest importance across all 177 parameters and 31 calibration targets, reusing the restriction estimator simulation pool. Key design decision: replaced the split-half ranking stability approach with a permutation null test (`7418da2`, 1000 permutations, BH FDR < 0.05). Split-half was answering "is the ranking stable?" but what we actually need is "should this parameter be calibrated at all?" The permutation test answers that directly — 97/177 parameters are significant, which becomes the SA-restricted parameter set for SBI.

Also increased restriction estimator capacity (hidden_features=512, num_blocks=4, longer training) and added 2x oversampling to handle the ~43% NaN rate from failed simulations.

## 2026-02-22 10:00 — NPE diagnostics pipeline

Added a comprehensive NPE diagnostics suite to sbi_workflow.py (`4ecede5`, `632a2ec`): posterior predictive checks, R² recovery per parameter, posterior z-scores, coverage calibration, learning curves, and seed stability analysis. The diagnostics revealed several problems — boundary piling on cDC1 fraction and TAM:cDC1 ratio targets, poor R² on some parameters, and prior-data conflict on a few observables. These findings drove the model and calibration target changes that followed.

Built a Marp presentation (`967fe7a`) summarizing results for lab meeting.

## 2026-02-24 09:00 — Model mechanism updates from SA interpretation

Three mechanistic changes motivated by interpreting the sensitivity analysis results and reviewing scRNA-seq literature:

**CXCL12 reassigned from myCAF to iCAF** (`97bba8b`). The SA showed CXCL12 exclusion axis is significant (rank 23/40), but we had CXCL12 secretion attributed to myCAFs. Elyada 2019 and Ogawa 2021 scRNA-seq data consistently show CXCL12 as an iCAF marker, not myCAF. This matters because it couples T cell exclusion to the inflammatory (not desmoplastic) CAF axis.

**IL-6/JAK/STAT3 autocrine feedback on iCAF phenotype** (`97bba8b`). Biffi 2019 showed IL-1α from tumor cells initiates NF-κB → IL-6 → JAK/STAT3 → iCAF program. Previously the model had iCAF/myCAF balance driven only by TGFb. Added H_IL6_iCAF Hill function that amplifies both qPSC→iCAF activation and myCAF→iCAF interconversion. Reduced base iCAF activation rate from 0.4 to 0.2 to compensate for the feedback amplification.

**Tumor-local Treg proliferation** (`97bba8b`). Tregs are 30-60% Ki67+ in PDAC TME (Balli 2017, Plitas 2016) but the model only had peripheral Treg recruitment. Added logistic proliferation reaction with density-limited carrying capacity that grows with tumor volume.

## 2026-02-24 10:00 — Calibration target remapping and cleanup

Structural model review (`notes/structural_model_review.md`) identified several calibration target issues:

**PSC activation ratio remapped to myCAF-only** (`dce879d`). The Drifka 2016 assay uses α-SMA IHC, which is the defining myCAF marker. iCAFs are FAP+/α-SMA-low (Öhlund 2017) and wouldn't stain. Was previously mapped as (iCAF+myCAF)/total — corrected to myCAF/total. Cross-validated against Ogawa 2021 (n=215): ACTA2-dominant fibroblasts = 71.7% of total CAFs.

**Excluded two problematic DC targets** — cDC1_fraction_of_dc and tam_to_cdc1_ratio both showed boundary piling in NPE diagnostics. The cDC1 fraction had a denominator bug (immature-only vs total DCs in the IHC data). The TAM:cDC1 ratio conflates two independently varying axes. Moved to excluded/ for reformulation.

**Added cDC2 density target** from Plesca 2022 to replace the excluded targets with a cleaner observable.

Also moved working notes and digitization results out of the gitignored calibration_targets/sources/ into notes/ for proper version control.

## 2026-02-24 11:00 — SBI diagnostics extensions and test infrastructure

Added dimensionality sweep to sbi_workflow.py (`27256c8`) — retrains NPE at top-N parameter subsets (8, 15, 20, 30, 50) by SA ranking. This answers "how many parameters do we actually need?" without manual guessing, and helps identify where adding more parameters stops helping. Also added prior predictive histograms and PRCC heatmaps for visual diagnostics.

Started qualitative behavior tests (`ee9c920`) — pytest tests that validate structural model properties (immune cold baseline, stromal barrier effects) without requiring full calibration. These are meant to catch regressions when mechanisms are modified.

## 2026-02-24 — Devlog initialized

Set up DEVLOG.md and `/devlog` slash command for quick session logging.