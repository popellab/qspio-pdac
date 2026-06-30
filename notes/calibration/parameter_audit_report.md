---
format:
  html:
    theme:
      light: flatly
      dark: darkly
---

# Parameter Coverage Audit

**[=============-------] 166/260 parameters covered (64%)**

---

## What should I extract next?

Ranked by impact (sigma × PRCC × effective-coverage). **#obs** = count of observables where this param is PRCC-significant (informs where to look for constraining data). **S1 eff** = how much submodel inference actually contracted the posterior from the prior; low values mean the existing target is ineffective and the param re-enters the priority list.

### New target — literature extraction

| # | Parameter | Type | Sigma | PRCC | #obs | Targets | Score | Models |
|--:|-----------|------|------:|-----:|----:|:-------:|------:|-------:|
| 1 | `rho_Treg_max` | fraction | 0.63 (S2) | #11 | 15 | --- | 0.60 | --- |
| 2 | `k_P1_up_apCAF` | rate | 1.16 (S2) | #111 | 5 | --- | 0.50 | --- |
| 3 | `k_IFNg_NK_sec` | secretion | 1.94 (S2) | #131 | 3 | --- | 0.49 | --- |
| 4 | `q_NK_P_in` | trafficking | 1.50 | #132 | --- | --- | 0.49 | --- |
| 5 | `phi_cross_50` | EC50 | 1.87 (S2) |  | --- | --- | 0.45 | --- |
| 6 | `f_apCAF_of_total` | fraction | 17.00 (S2) |  | --- | --- | 0.45 | --- |
| 7 | `f_iCAF_of_non_apCAF` | fraction | 5.62 (S2) |  | --- | --- | 0.45 | --- |
| 8 | `rho_pex_max` | fraction | 1.50 |  | --- | --- | 0.45 | --- |
| 9 | `p1_II_50` | EC50 | 1.92 (S2) |  | --- | --- | 0.45 | --- |
| 10 | `k_Treg_act` | activation | 0.98 (S2) | #109 | 5 | --- | 0.44 | --- |
| 11 | `CXCL13_50_TLA` | EC50 | 1.44 (S2) |  | --- | --- | 0.43 | --- |
| 12 | `k_APC_mat_cDC2` | rate | 0.66 (S2) | #70 | 2 | --- | 0.43 | --- |
| 13 | `P1_50_apCAF` | EC50 | 1.16 (S2) | #125 | 7 | --- | 0.42 | --- |
| 14 | `k_CD4_death` | death | 0.46 (S2) | #25 | 10 | --- | 0.41 | --- |
| 15 | `k_Cy_Treg_deplete` | rate | 0.99 (S2) | #116 | 3 | --- | 0.40 | --- |
| 16 | `rho_Thexh_max` | fraction | 1.30 (S2) |  | --- | --- | 0.39 | --- |
| 17 | `TGFb_baseline` | rate | 0.69 (S2) | #95 | 6 | --- | 0.36 | 6/6 |
| 18 | `K_apCAF_Treg` | rate | 1.00 | #134 | 2 | --- | 0.31 | --- |
| 19 | `k_apCAF_Treg` | rate | 1.00 | #136 | 3 | --- | 0.30 | --- |
| 20 | `HMGB1_50_ID` | EC50 | 1.00 |  | --- | --- | 0.30 | --- |
| | *...74 more* | | | | | |

### Improve existing — ineffective target (S1 eff < 30%)

These params have at least one submodel target, but stage-1 inference barely moved the posterior. Likely causes: target is wrong, forward-model code is wrong, or the prior needs widening. Extract new data, re-audit existing target, or widen the prior — not the same action as the *new target* list above.

| # | Parameter | Type | Sigma | PRCC | #obs | Targets | S1 eff | Score | Models |
|--:|-----------|------|------:|-----:|----:|:-------:|-----:|------:|-------:|
| 1 | `k_iCAF_to_myCAF` | rate | 0.91 (S2) | #23 | 14 | 2 | 0% | 0.81 | --- |
| 2 | `k_cell_clear` | degradation | 0.84 (S2) | #9 | 16 | 1 | 0% | 0.80 | --- |
| 3 | `k_apCAF_prolif` | proliferation | 0.86 (S2) | #17 | 16 | 1 | 0% | 0.79 | --- |
| 4 | `IL1_50` | EC50 | 0.97 (S2) | #42 | 13 | 4 | 0% | 0.77 | --- |
| 5 | `k_M1_pol` | polarization | 0.97 (S2) | #46 | 13 | 1 | 0% | 0.75 | 5/6 |
| 6 | `IL6_50_iCAF` | EC50 | 1.95 (S2) | #100 | 3 | 1 | 0% | 0.73 | --- |
| 7 | `k_CD8_exh_death` | death | 0.91 (S2) | #53 | 6 | 1 | 0% | 0.67 | --- |
| 8 | `k_CAF_encounter` | rate | 0.97 (S2) | #78 | 13 | 1 | 0% | 0.59 | 1/6 |
| 9 | `k_stroma_support` | rate | 0.68 (S2) | #33 | 17 | 2 | 0% | 0.57 | --- |
| 10 | `k_CD8_basal_exh` | exhaustion | 0.82 (S2) | #61 | 10 | 1 | 0% | 0.57 | --- |
| 11 | `n_CD4_clones` | count | 0.86 (S2) | #69 | 9 | 1 | 0% | 0.56 | 6/6 |
| 12 | `k_PSC_to_iCAF` | rate | 1.06 (S2) | #104 | 2 | 1 | 0% | 0.49 | --- |
| 13 | `f_stroma_max` | fraction | 0.49 (S2) | #1 | 19 | 1 | 0% | 0.49 | --- |
| 14 | `K_C_exh` | rate | 1.01 (S2) | #106 | 6 | 1 | 0% | 0.46 | --- |
| 15 | `TGFb_50_IL1R1` | EC50 | 0.67 (S2) | #72 | 12 | 1 | 0% | 0.43 | --- |
| | *...51 more* | | | | | |

### Low-hanging fruit

EC50s → `direct_fit` (Hill curve from dose-response). Secretion rates → `batch_accumulation` (ELISA).

| Parameter | Type | Sigma | PRCC | Units |
|-----------|------|------:|-----:|-------|
| `IL1_50` | EC50 | 0.97 | #42 | nanomolarity |
| `IL6_50_iCAF` | EC50 | 1.95 | #100 | nanomolarity |
| `ArgI_50_Treg` | EC50 | 0.98 | #86 | nanomolarity |
| `k_IFNg_NK_sec` | secretion | 1.94 | #131 | nanomole/cell/day |
| `k_TGFb_sec_myCAF` | secretion | 0.73 | #18 | nanomolarity*liter/(cell*day) |
| `phi_cross_50` | EC50 | 1.87 |  | dimensionless |
| `p1_II_50` | EC50 | 1.92 |  | molarity |
| `CXCL13_50_TLA` | EC50 | 1.44 |  | nanomolarity |
| `TGFb_50_IL1R1` | EC50 | 0.67 | #72 | nanomolarity |
| `TGFb_50_CAF_act` | EC50 | 0.72 | #81 | nanomolarity |
| `P1_50_apCAF` | EC50 | 1.16 | #125 | molarity |
| `k_IL2_sec` | secretion | 0.67 | #30 | nanomole/cell/hour |
| `k_col_myCAF_sec` | secretion | 0.61 | #4 | milligram/(cell*day) |
| `TGFb_50_APC` | EC50 | 0.64 | #41 | nanomolarity |
| `CXCL12_50_Texcl` | EC50 | 0.63 | #16 | nanomolarity |

### Parameter group gaps

Extracting one member constrains the whole group via partial pooling.

| Group | Coverage | Still needed |
|-------|:--------:|-------------|
| CAF_death_rates | 1/4 | `k_qpsc_death`, `k_iCAF_death`, `k_apCAF_death` |

*Remaining by type: **rate** 78 | **EC50** 48 | **secretion** 28 | **fraction** 18 | **degradation** 17 | **death** 17 | **trafficking** 13 | **count** 12 | **proliferation** 9 | **exhaustion** 6 | **biophysical** 6 | **activation** 4 | **polarization** 2 | **killing** 2*

---

## Are my existing targets working?

### Inference DAG

![Inference DAG](parameter_audit_report_files/inference_dag.svg)

### Weak targets

These have submodel targets but the data barely moved the prior. The target may be uninformative, or the translation sigma is too large.

| Parameter | Contraction | Targets |
|-----------|:-----------:|---------|
| `k_PSC_to_iCAF` | -345% | k_PSC_to_apCAF |
| `K_APC_mig` | -150% | k_APC_mig_ID_LN |
| `k_qpsc_death` | -150% |  |
| `k_iCAF_death` | -102% |  |
| `k_apCAF_death` | -94% |  |
| `IFNg_50_CXCL9` | -67% | ifng_50_cxcl9_antonelli2010 |
| `n_IL1` | -60% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023 |
| `k_apCAF_prolif` | -46% | k_apCAF_prolif |
| `k_myCAF_death` | -35% | k_myCAF_death_kisseleva2012 |
| `IL6_50_MDSC` | -34% | IL6_50_MDSC |
| `TGFb_50_CAF_act` | -34% | TGFb_50_CAF_act_bachem1992, caf_interconversion_biffi2019, k_psc_activation_myCAF_bachem1993, psc_activation_myCAF_biffi2019 |
| `TGFb_50_NK` | -34% | TGFb_50_NK, TGFb_50_NK_lee2014 |
| `IL6_50_M2` | -31% | IL6_50_M2_fernando2014 |
| `TGFb_50_Th2Treg` | -27% | TGFb_50_Th2Treg |
| `IL6_50_iCAF` | -27% | IL6_50_iCAF_donahue2024 |
| `TGFb_50_IL1R1` | -26% | caf_interconversion_biffi2019 |
| `k_APC_recruit_ID` | -22% | k_APC_recruit_ID |
| `TGFb_50_APC` | -20% | TGFb_50_APC_PDAC_deriv001 |
| `E_50_Texh` | -18% | E_50_Texh_IFNg_saitakis2017, E_50_Texh_TNFa_saitakis2017, k_stiff_CD8_exh |
| `n_CD4_clones` | -17% | n_CD4_clones |
| `IL1_50` | -15% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023, IL1_50, caf_interconversion_biffi2019 |
| `k_Th_to_Treg` | -14% | k_Th_to_Treg |
| `rho_Th_max` | -12% | rho_Th_max_ihc_karakhanova2015 |
| `k_cell_clear` | -9% | k_cell_clear |
| `f_stroma_max` | -4% | f_stroma_max_ogawa2021_PDAC_deriv001 |
| `K_C_exh` | -3% | K_C_exh |
| `TGFb_50_col_sec` | -3% | TGFb_50_col_sec |
| `k_stroma_support` | -2% | k_stroma_support, k_stroma_support_hwang2008_PDAC_deriv001 |
| `k_CD8_basal_exh` | -2% | k_CD8_basal_exh |
| `k_CD8_exh_death` | -1% | k_CD8_exh_death |
| `k_P1_deg` | -1% | k_GVAX_present_ma2018_ova_mp_pmhc |
| `IL12_50` | -1% | IL12_50 |
| `k_M1_pol` | -0% | k_Mac_rec_Chen2015_CD68_PDAC_IHC |
| `k_CAF_encounter` | -0% | k_CAF_encounter |
| `k_iCAF_to_myCAF` | -0% | caf_interconversion_biffi2019, k_myCAF_to_iCAF |
| `k_MMP_M2` | 0% | k_MMP_M2 |
| `ArgI_50_Treg` | 0% | ArgI_50_Treg |
| `EC50_P1_mature` | 1% | EC50_P1_mature |
| `k_APC_mature_ID` | 1% | k_APC_mature_ID_dc_maturation_kinetics |
| `TGFb_50_Teff` | 2% | TGFb_50_Teff |
| `k_CD137_act` | 2% | k_CD137_act |
| `n_Texh` | 3% | E_50_Texh_IFNg_saitakis2017, E_50_Texh_TNFa_saitakis2017, k_stiff_CD8_exh |
| `n_PD1` | 6% | PD1_50_takehara2021 |
| `TGFb_50_Th_exh` | 7% | k_TGFb_Th_exh+TGFb_50_Th_exh |
| `k_TLA_form` | 7% | k_TLA_form |
| `k_CXCL12_deg` | 7% | k_CXCL12_sec_cancer, k_CXCL12_sec_iCAF_PDAC_deriv001, k_CXCL12_sec_iCAF_PDAC_deriv002 |
| `TGFb_50_M2pol` | 8% | TGFb_50_M2pol_Cheng2020_CD163_dose_response |
| `E_50_fib` | 8% | E_50_fib_YAP_chang2025 |
| `k_TLA_decay` | 10% | k_TLA_decay, k_TLA_form |

> Joint MCMC had **144 divergences** — may indicate prior-model conflict.

### Posterior predictive coverage

**292/419** observables covered by 95% CI (70%)

![PPC Histograms](parameter_audit_report_files/ppc_coverage.png)

### Contraction summary

| Parameter | Prior Sigma | Post Sigma | Median | Contraction | n_eff | r_hat |
|-----------|:----------:|:---------:|-------:|:-----------:|------:|------:|
| `k_PSC_to_apCAF` | 1.00 | 0.02 | 0.04884 | **100%** | --- | --- |
| `Emax_Cy_Treg` | 2.00 | 0.19 | 0.7848 | **99%** | 5649 | 1.000 |
| `k_GVAX_clearance` | 1.00 | 0.13 | 0.3492 | **98%** | 3146 | 1.000 |
| `k_PSC_to_myCAF` | 1.00 | 0.21 | 0.1866 | **96%** | --- | --- |
| `k_myCAF_prolif` | 1.00 | 0.21 | 0.7657 | **96%** | 3952 | 1.001 |
| `k_CCL5_sec_iCAF` | 1.20 | 0.27 | 5.233e-10 | **95%** | 4876 | 1.000 |
| `n_CD8_clones` | 1.00 | 0.26 | 11.06 | **93%** | 2598 | 1.000 |
| `k_M2_pol` | 1.00 | 0.26 | 0.4975 | **93%** | 9999 | 1.000 |
| `k_CD8_T_pro` | 2.00 | 0.53 | 0.07892 | **93%** | 5866 | 1.001 |
| `y_Ag_per_cell` | 1.50 | 0.42 | 5.038e-10 | **92%** | 2981 | 1.000 |
| `k_CXCL9_sec` | 2.00 | 0.62 | 1.388e-09 | **90%** | 2456 | 1.000 |
| `IFNg_50_ind` | 3.00 | 0.94 | 254.3 | **90%** | 2680 | 1.000 |
| `N_IL2_CD8` | 0.50 | 0.16 | 5.915 | **89%** | 2396 | 1.001 |
| `rho_CD8_max` | 1.50 | 0.50 | 1.467e+07 | **89%** | 3315 | 1.000 |
| `IL10_50_APC` | 1.20 | 0.43 | 218.2 | **87%** | 1770 | 1.000 |
| `IL10_50_Treg` | 2.00 | 0.74 | 256.5 | **86%** | 3266 | 1.001 |
| `k_vas_Csec` | 0.70 | 0.27 | 0.00351 | **85%** | 2457 | 1.000 |
| `k_APC_death` | 0.70 | 0.28 | 0.1624 | **84%** | --- | --- |
| `n_pore` | 0.50 | 0.20 | 3.601 | **84%** | 6875 | 1.000 |
| `k_col_deg` | 1.20 | 0.49 | 0.00418 | **83%** | 7128 | 1.000 |
| `PD1_50` | 2.00 | 0.85 | 20.06 | **82%** | 3064 | 1.000 |
| `phi_col_ref` | 0.50 | 0.22 | 0.03501 | **81%** | 12429 | 1.000 |
| `d_crit_T` | 0.50 | 0.22 | 4.522 | **80%** | 5971 | 1.002 |
| `k_CAF_const` | 1.00 | 0.45 | 2.744e+05 | **80%** | 6180 | 1.000 |
| `k_stiff_CD8_exh` | 1.00 | 0.45 | 0.05324 | **79%** | 7271 | 1.000 |
| `k_IL10_sec` | 1.80 | 0.82 | 7.852e-12 | **79%** | 3108 | 1.001 |
| `k_CXCL12_sec_cancer` | 1.20 | 0.55 | 8.582e-11 | **79%** | 9090 | 1.000 |
| `E_ref` | 0.50 | 0.23 | 0.6848 | **78%** | 11670 | 1.000 |
| `V_niche` | 1.50 | 0.71 | 4.132e-06 | **78%** | 2596 | 1.000 |
| `k_CXCL12_sec_iCAF` | 1.20 | 0.57 | 2.563e-10 | **78%** | 9417 | 1.000 |
| `k_Mac_death` | 0.70 | 0.33 | 0.05308 | **77%** | 12077 | 1.000 |
| `k_IL10_deg` | 1.50 | 0.72 | 2.585 | **77%** | 3019 | 1.001 |
| `k_C_CD8_exh` | 1.00 | 0.48 | 0.02768 | **77%** | 2212 | 1.000 |
| `d_crit_APC` | 0.50 | 0.25 | 2.225 | **75%** | 3703 | 1.000 |
| `k_vas_myCAF_sec` | 1.00 | 0.50 | 0.00514 | **75%** | 5462 | 1.000 |
| `k_IL2_cons` | 1.50 | 0.76 | 2.879e-11 | **74%** | 4745 | 1.000 |
| `k_T_activation_per_APC` | 1.50 | 0.78 | 0.0003169 | **73%** | 2720 | 1.001 |
| `k_NK_kill` | 1.50 | 0.78 | 1.516 | **73%** | 2146 | 1.000 |
| `CXCL12_50_Texcl` | 1.20 | 0.63 | 6.205 | **73%** | 2933 | 1.000 |
| `k_reinvig` | 1.00 | 0.54 | 0.06433 | **70%** | 2728 | 1.000 |
| `k_IL1_sec` | 1.00 | 0.55 | 4.329e-11 | **70%** | 5272 | 1.000 |
| `CD137_50` | 1.00 | 0.56 | 0.5307 | **69%** | 2814 | 1.000 |
| `k_iCAF_prolif` | 1.00 | 0.56 | 0.2409 | **68%** | 5016 | 1.000 |
| `k_nCD8_death` | 1.20 | 0.68 | 0.00105 | **68%** | 7621 | 1.000 |
| `k_CXCL13_sec` | 1.00 | 0.57 | 2.103e-09 | **68%** | 2387 | 1.001 |
| `k_nTreg_death` | 1.20 | 0.69 | 0.001159 | **67%** | 7563 | 1.000 |
| `phi_col_max` | 0.50 | 0.29 | 0.7386 | **66%** | 2639 | 1.000 |
| `k_IFNg_Tsec` | 0.70 | 0.42 | 1.523e-12 | **65%** | 3156 | 1.000 |
| `k_APC_recruit0` | 1.00 | 0.60 | 88.62 | **64%** | 2619 | 1.001 |
| `k_GMCSF_prod` | 1.00 | 0.60 | 1.038e-08 | **63%** | 2778 | 1.000 |
| `k_col_myCAF_sec` | 1.00 | 0.61 | 4.026e-08 | **63%** | 5349 | 1.000 |
| `IL2_50` | 0.50 | 0.31 | 0.3173 | **61%** | 5358 | 1.000 |
| `k_M1_phago` | 0.70 | 0.44 | 0.4712 | **60%** | 8311 | 1.000 |
| `phi_col_50_Kmax` | 0.70 | 0.45 | 1.573 | **59%** | 1960 | 1.000 |
| `k_CXCL13_ff` | 1.00 | 0.64 | 3.288e-10 | **59%** | 2828 | 1.000 |
| `d_pore_ref` | 0.50 | 0.32 | 6.133 | **59%** | 10982 | 1.000 |
| `k_C1_growth` | 0.70 | 0.45 | 0.00721 | **58%** | 2494 | 1.000 |
| `rho_collagen` | 0.70 | 0.46 | 0.2126 | **58%** | 11017 | 1.000 |
| `k_TGFb_Tsec` | 0.70 | 0.46 | 1.147e-11 | **57%** | 2738 | 1.000 |
| `n_stiff` | 0.50 | 0.33 | 0.607 | **57%** | 11563 | 1.000 |
| `IL12_50_NK` | 1.00 | 0.66 | 0.001768 | **57%** | 2548 | 1.000 |
| `k_Treg_death` | 0.50 | 0.33 | 0.07458 | **57%** | 9459 | 1.000 |
| `Ve_T` | 0.50 | 0.33 | 0.3624 | **56%** | 2411 | 1.001 |
| `k_P1_deg_ID` | 1.00 | 0.66 | 11.15 | **56%** | 2492 | 1.002 |
| `k_TLA_seq` | 0.50 | 0.33 | 0.6712 | **55%** | 9910 | 1.000 |
| `k_IL12_sec` | 0.70 | 0.47 | 7.337e-11 | **55%** | 2714 | 1.002 |
| `k_mAPC_death` | 0.50 | 0.33 | 0.6452 | **55%** | 5652 | 1.000 |
| `k_IL2_sec` | 1.00 | 0.67 | 2.256e-11 | **54%** | 3026 | 1.001 |
| `q_nCD8_P_out` | 0.50 | 0.34 | 7.318 | **54%** | 1671 | 1.002 |
| `k_Th_basal_exh` | 1.00 | 0.68 | 0.01629 | **53%** | 2362 | 1.000 |
| `k_Mac_rec` | 0.70 | 0.48 | 8.473e+05 | **53%** | 10207 | 1.000 |
| `k_Th_pro_tumor` | 0.80 | 0.55 | 0.1712 | **53%** | 5290 | 1.001 |
| `CD28_CD8X_50` | 1.00 | 0.69 | 160.3 | **52%** | 6814 | 1.000 |
| `k_CD8_death` | 0.50 | 0.36 | 0.05073 | 49% | 10129 | 1.000 |
| `N_div_base` | 0.50 | 0.36 | 1.763 | 48% | 9281 | 1.000 |
| `k_APC_mat_cDC1` | 0.70 | 0.51 | 3.254 | 47% | 3006 | 1.000 |
| `k_TGFb_sec_myCAF` | 1.00 | 0.73 | 3.48e-09 | 47% | 3188 | 1.000 |
| `VEGF_50` | 0.70 | 0.52 | 2036 | 45% | 2588 | 1.000 |
| `k_Treg_pro_tumor` | 0.70 | 0.52 | 0.1331 | 45% | 4711 | 1.000 |
| `k_TLA_release` | 0.50 | 0.38 | 0.1615 | 44% | 9717 | 1.000 |
| `k_GMCSF_deg` | 0.50 | 0.38 | 5.343 | 43% | 2499 | 1.001 |
| `f_col_basal` | 0.50 | 0.38 | 0.2498 | 43% | 5294 | 1.000 |
| `k_CCL2_sec` | 0.70 | 0.53 | 1.275e-10 | 42% | 2872 | 1.000 |
| `k_Cy_clear` | 0.50 | 0.38 | 2.071 | 41% | 2899 | 1.000 |
| `IL10_50_M2` | 0.70 | 0.54 | 7.245 | 40% | 2455 | 1.001 |
| `XCL1_50_cDC1` | 1.00 | 0.78 | 9.999 | 39% | 2648 | 1.000 |
| `q_Treg_T_in` | 0.70 | 0.55 | 8.563e-05 | 39% | 5901 | 1.000 |
| `k_TGFb_Th_exh` | 1.00 | 0.79 | 0.138 | 38% | 5430 | 1.000 |
| `k_C1_death` | 0.70 | 0.55 | 0.005163 | 38% | 5400 | 1.000 |
| `k_IL2_deg` | 0.77 | 0.61 | 0.09116 | 38% | 2470 | 1.001 |
| `k_CD8_pro` | 0.50 | 0.39 | 1.116 | 38% | 2390 | 1.000 |
| `q_CD8_P_in` | 0.50 | 0.40 | 0.2768 | 36% | 2790 | 1.002 |
| `k_IL6_sec_iCAF` | 0.70 | 0.56 | 7.015e-11 | 36% | 7166 | 1.000 |
| `f_IL6_iCAF` | 0.70 | 0.56 | 1.599 | 35% | 6226 | 1.000 |
| `k_TLA_egress` | 0.50 | 0.40 | 0.05559 | 35% | 8775 | 1.000 |
| `f_help_indep` | 0.50 | 0.40 | 0.2062 | 35% | 2508 | 1.000 |
| `K_M1_phago` | 1.00 | 0.81 | 1.595 | 34% | 8308 | 1.000 |
| `q_Treg_P_in` | 0.50 | 0.41 | 0.2764 | 32% | 2574 | 1.001 |
| `k_APC_mig` | 0.70 | 0.58 | 2.2 | 31% | 4737 | 1.001 |
| `k_CXCL13_deg` | 0.50 | 0.42 | 15.32 | 30% | 2113 | 1.001 |
| `k_vas_growth` | 1.00 | 0.85 | 0.1291 | 28% | 2301 | 1.001 |
| `EC50_GMCSF` | 0.70 | 0.59 | 0.002996 | 28% | 2695 | 1.000 |
| `CCL2_50` | 0.70 | 0.60 | 0.2391 | 28% | 2470 | 1.001 |
| `IL10_50_NK` | 2.00 | 1.71 | 0.032 | 27% | 7213 | 1.000 |
| `k_cDC1_Ag_transfer` | 1.00 | 0.86 | 4.669e-07 | 26% | 5930 | 1.000 |
| `k_MDSC_rec` | 0.70 | 0.60 | 9.848e+04 | 25% | 9967 | 1.000 |
| `N_div_costim` | 0.50 | 0.43 | 2.828 | 25% | 8797 | 1.000 |
| `k_APC_mig_ID_LN` | 1.00 | 0.87 | 3.121 | 25% | --- | --- |
| `N_IL2_CD4` | 0.50 | 0.44 | 8.172 | 24% | 9251 | 1.000 |
| `k_IL6_deg` | 0.50 | 0.44 | 6.491 | 23% | 8799 | 1.000 |
| `Emax_ArgI_Treg` | 1.00 | 0.88 | 0.7127 | 23% | 3210 | 1.002 |
| `k_MDSC_death` | 0.70 | 0.62 | 0.02433 | 22% | 9639 | 1.000 |
| `k_IL1_deg` | 0.50 | 0.45 | 2.687 | ~19%~ | 5234 | 1.000 |
| `n_fib` | 0.50 | 0.45 | 0.6288 | ~19%~ | 5733 | 1.000 |
| `k_GVAX_present` | 1.00 | 0.90 | 7.769 | ~18%~ | 5496 | 1.000 |
| `k_Cy_eff_decay` | 0.70 | 0.63 | 0.06472 | ~18%~ | 5300 | 1.000 |
| `k_myCAF_to_iCAF` | 0.70 | 0.65 | 0.04952 | ~13%~ | 5678 | 1.000 |
| `k_Treg_CD8_exh` | 1.00 | 0.94 | 0.08923 | ~12%~ | 2763 | 1.000 |
| `q_nCD8_LN_in` | 0.50 | 0.47 | 0.07303 | ~11%~ | 2540 | 1.002 |
| `k_vas_decay` | 1.00 | 0.95 | 9.294e-05 | ~10%~ | 3007 | 1.001 |
| `k_TLA_decay` | 0.50 | 0.47 | 0.0628 | ~10%~ | 5821 | 1.000 |
| `E_50_fib` | 0.70 | 0.67 | 6.13 | ~8%~ | 5428 | 1.000 |
| `TGFb_50_M2pol` | 0.70 | 0.67 | 0.07548 | ~8%~ | 6413 | 1.000 |
| `k_CXCL12_deg` | 0.50 | 0.48 | 1.708 | ~7%~ | 11204 | 1.000 |
| `k_TLA_form` | 0.50 | 0.48 | 0.4936 | ~7%~ | 4815 | 1.000 |
| `TGFb_50_Th_exh` | 1.00 | 0.97 | 0.1565 | ~7%~ | 5480 | 1.000 |
| `n_PD1` | 0.60 | 0.58 | 1.368 | ~6%~ | 906 | 1.003 |
| `n_Texh` | 0.50 | 0.49 | 0.7133 | ~3%~ | 5372 | 1.000 |
| `k_CD137_act` | 0.50 | 0.50 | 0.9714 | ~2%~ | 4829 | 1.000 |
| `TGFb_50_Teff` | 0.70 | 0.69 | 0.06555 | ~2%~ | 7703 | 1.000 |
| `k_APC_mature_ID` | 0.70 | 0.70 | 2.801 | ~1%~ | 2249 | 1.000 |
| `EC50_P1_mature` | 1.00 | 1.00 | 0.09856 | ~1%~ | 2923 | 1.000 |
| `ArgI_50_Treg` | 1.00 | 1.00 | 0.3624 | ~0%~ | 6115 | 1.000 |
| `k_MMP_M2` | 1.20 | 1.20 | 1.106e-08 | ~0%~ | 6125 | 1.000 |
| `k_iCAF_to_myCAF` | 1.00 | 1.00 | 0.09773 | _-0%_ | 4578 | 1.000 |
| `k_CAF_encounter` | 1.00 | 1.00 | 1.008e+06 | _-0%_ | 6477 | 1.000 |
| `k_M1_pol` | 1.00 | 1.00 | 0.04609 | _-0%_ | 6139 | 1.000 |
| `IL12_50` | 0.70 | 0.70 | 14.23 | _-1%_ | 6324 | 1.000 |
| `k_P1_deg` | 0.50 | 0.50 | 17.12 | _-1%_ | 7725 | 1.000 |
| `k_CD8_exh_death` | 1.00 | 1.01 | 0.1658 | _-1%_ | 5711 | 1.000 |
| `k_CD8_basal_exh` | 1.00 | 1.01 | 0.05048 | _-2%_ | 6168 | 1.000 |
| `k_stroma_support` | 0.70 | 0.71 | 1.024 | _-2%_ | 5692 | 1.000 |
| `TGFb_50_col_sec` | 0.70 | 0.71 | 0.07175 | _-3%_ | 5744 | 1.000 |
| `K_C_exh` | 1.00 | 1.02 | 9.545e+07 | _-3%_ | 2404 | 1.001 |
| `f_stroma_max` | 0.70 | 0.72 | 1.399 | _-4%_ | 4990 | 1.001 |
| `k_cell_clear` | 1.00 | 1.04 | 0.103 | _-9%_ | 3065 | 1.000 |
| `rho_Th_max` | 0.70 | 0.74 | 8.477e+06 | _-12%_ | 2058 | 1.001 |
| `k_Th_to_Treg` | 0.70 | 0.75 | 0.02601 | _-14%_ | 4899 | 1.000 |
| `IL1_50` | 1.00 | 1.07 | 0.03066 | _-15%_ | --- | --- |
| `n_CD4_clones` | 1.00 | 1.08 | 35.29 | _-17%_ | 3194 | 1.000 |
| `E_50_Texh` | 0.70 | 0.76 | 3.256 | _-18%_ | 6979 | 1.000 |
| `TGFb_50_APC` | 0.70 | 0.77 | 0.02477 | _-20%_ | 7591 | 1.000 |
| `k_APC_recruit_ID` | 1.00 | 1.11 | 1.463e+05 | _-22%_ | 4124 | 1.000 |
| `TGFb_50_IL1R1` | 0.70 | 0.78 | 0.06219 | _-26%_ | --- | --- |
| `IL6_50_iCAF` | 2.00 | 2.25 | 0.008911 | _-27%_ | 3710 | 1.000 |
| `TGFb_50_Th2Treg` | 0.70 | 0.79 | 0.1019 | _-27%_ | 2640 | 1.000 |
| `IL6_50_M2` | 0.70 | 0.80 | 0.0157 | _-31%_ | 7298 | 1.000 |
| `TGFb_50_NK` | 1.00 | 1.16 | 0.1631 | _-34%_ | 2355 | 1.002 |
| `TGFb_50_CAF_act` | 0.70 | 0.81 | 0.01779 | _-34%_ | --- | --- |
| `IL6_50_MDSC` | 0.70 | 0.81 | 0.01557 | _-34%_ | 7694 | 1.000 |
| `k_myCAF_death` | 0.70 | 0.81 | 0.02721 | _-35%_ | 5666 | 1.000 |
| `k_apCAF_prolif` | 1.00 | 1.21 | 0.04848 | _-46%_ | --- | --- |
| `n_IL1` | 0.50 | 0.63 | 0.5702 | _-60%_ | 3990 | 1.000 |
| `IFNg_50_CXCL9` | 1.00 | 1.29 | 0.005826 | _-67%_ | 178 | 1.010 |
| `k_apCAF_death` | 0.70 | 0.97 | 0.024 | _-94%_ | 7219 | 1.000 |
| `k_iCAF_death` | 0.70 | 0.99 | 0.02429 | _-102%_ | 6794 | 1.000 |
| `k_qpsc_death` | 0.50 | 0.79 | 0.01453 | _-150%_ | 6203 | 1.000 |
| `K_APC_mig` | 1.00 | 1.58 | 6.372e+04 | _-150%_ | --- | --- |
| `k_PSC_to_iCAF` | 1.00 | 2.11 | 0.0001636 | _-345%_ | --- | --- |

### Prior vs posterior marginals

![Prior vs posterior marginals](parameter_audit_report_files/prior_vs_posterior_marginals.png)

---

## Component diagnostics

**124 components** (119 NUTS, 5 NPE) — **144 total divergences** — **292/419** PPC observables covered

### Components with issues

**NUTS components:**

| Params | Divergences | PPC | Parameters |
|:------:|:-----------:|:---:|-----------|
| 2 | **81** | 3/4 | `TGFb_50_Th2Treg`, `foxp3_plateau_no_ra_pct` |
| 3 | **41** | 6/6 | `IL2_max`, `PD1_50`, `n_PD1` |
| 3 | **10** | 4/4 | `CD163_TGFb_Emax_percent`, `CD163_baseline_M2_percent`, `TGFb_50_M2pol` |
| 3 | **4** | 3/3 | `f_M2_eff`, `k_MMP_M2`, `k_col_deg` |
| 5 | **4** | 12/12 | `K_well`, `k_iCAF_prolif`, `k_myCAF_prolif`, `k_qPSC_prolif`, `n_logistic` |
| 10 | **3** | 6/8 | `Emax_IL6_MDSC`, `IL6_50_M2`, `IL6_50_M2__z`, `IL6_50_MDSC`, `IL6_50_MDSC__z`, `IL6_EC50s__base`, +4 more |
| 5 | **1** | 5/9 | `E_50_Texh`, `IFNg_max`, `TNFa_max`, `k_stiff_CD8_exh`, `n_Texh` |
| 7 | 0 | 5/18 | `H_CCL2_eff`, `H_anti_inflam_eff`, `H_pro_inflam_eff`, `k_M1_pol`, `k_M2_pol`, `k_Mac_death`, +1 more |
| 2 | 0 | 3/6 | `k_CCL5_deg_invitro`, `k_CCL5_sec_iCAF` |
| 6 | 0 | 0/2 | `H_CCL2_MDSC_eff`, `H_IL6_MDSC_eff`, `k_MDSC_death`, `k_MDSC_rec`, `r_LLC_B16`, `total_cell_density` |
| 2 | 0 | 1/2 | `f_col_basal`, `k_col_myCAF_sec` |
| 1 | 0 | 0/1 | `k_IL12_sec` |
| 1 | 0 | 0/1 | `k_CXCL13_sec` |
| 4 | 0 | 1/2 | `k_IL6_deg`, `k_IL6_sec_basal`, `k_IL6_sec_iCAF`, `v_media_mL` |
| 1 | 0 | 0/1 | `k_TGFb_Tsec` |
| 7 | 0 | 4/6 | `TGFb_50_APC`, `TGFb_50_APC__z`, `TGFb_50_Teff`, `TGFb_50_Teff__z`, `TGFb_EC50_immune__base`, `baseline_unsupp_Teff`, +1 more |
| 10 | 0 | 0/1 | `CAF_death_rates__base`, `CAF_death_rates__tau`, `k_apCAF_death`, `k_apCAF_death__z`, `k_iCAF_death`, `k_iCAF_death__z`, +4 more |
| 2 | 0 | 2/4 | `IL6_50_iCAF`, `IL6_fold_max` |
| 1 | 0 | 0/1 | `n_CD4_clones` |
| 1 | 0 | 0/1 | `k_CXCL13_deg` |
| 3 | 0 | 2/3 | `IL1_50`, `max_iCAF_induction`, `n_IL1_iCAF` |
| 1 | 0 | 0/2 | `K_C_exh` |
| 1 | 0 | 5/10 | `IL10_50_APC` |
| 4 | 0 | 4/5 | `TGFb_50_Th_exh`, `k_TGFb_Th_exh`, `scale_Park2016_PD1`, `t_exp_days_Th_exh_invitro` |
| 1 | 0 | 1/2 | `k_IFNg_Tsec` |
| 6 | 0 | 2/4 | `k_Treg_death`, `k_nCD8_death`, `k_nCD8_death__z`, `k_nTreg_death`, `k_nTreg_death__z`, `naive_T_death_rates__base` |
| 4 | 0 | 8/9 | `d_crit_APC`, `d_crit_T`, `n_pore`, `pmax_passage_frac` |
| 3 | 0 | 0/3 | `donor_section_to_whole_ln_scale`, `k_cDC1_Ag_transfer`, `k_mAPC_death` |
| 1 | 0 | 1/4 | `XCL1_50_cDC1` |
| 1 | 0 | 0/10 | `EC50_P1_mature` |
| 3 | 0 | 3/4 | `k_CAF_const`, `k_CAF_encounter`, `psc_frac_scale` |
| 2 | 0 | 0/3 | `F_inf`, `k_Th_to_Treg` |
| 1 | 0 | 0/1 | `k_TGFb_sec_myCAF` |
| 1 | 0 | 0/1 | `k_cell_clear` |
| 4 | 0 | 4/6 | `CXCL8_fold_max`, `IL1_50`, `IL6_fold_max`, `n_IL1` |
| 1 | 0 | 0/8 | `TGFb_50_NK` |
| 9 | 0 | 4/5 | `CXCL12_secretion_rates__base`, `k_CXCL12_deg`, `k_CXCL12_sec_cancer`, `k_CXCL12_sec_cancer__z`, `k_CXCL12_sec_iCAF`, `k_CXCL12_sec_iCAF__z`, +3 more |
| 1 | 0 | 0/1 | `k_CXCL13_ff` |
| 1 | 0 | 3/5 | `k_GVAX_clearance` |
| 5 | 0 | 8/13 | `IL10_50_NK`, `NK_IFNg_max_foldchange`, `NK_cytotox_max_foldchange`, `NK_cytotox_max_foldchange_carson`, `n_IL10_NK` |
| 6 | 0 | 8/11 | `K_M1_phago`, `alpha_Hepa`, `alpha_Huh7`, `beta_pdac_phago`, `k_M1_phago`, `logit_H_Mac_C` |
| 3 | 0 | 2/3 | `E_50_fib`, `YAP_max`, `n_fib` |
| 1 | 0 | 0/3 | `k_Th_basal_exh` |
| 2 | 0 | 2/3 | `k_iCAF_to_myCAF`, `k_myCAF_to_iCAF` |
| 3 | 0 | 0/1 | `caf_density_per_mm2`, `cancer_density_per_mm2`, `f_stroma_max` |
| 3 | 0 | 2/4 | `alpha_endpoint_mass`, `k_stroma_support`, `rho_C1_baseline_density` |
| 1 | 0 | 1/2 | `k_mAPC_death` |
| 4 | 0 | 6/8 | `IFNg_50_CXCL9`, `cxcl10_maximum`, `cxcl9_maximum`, `ifng_specific_activity` |
| 3 | 0 | 3/4 | `GMCSF_50_ID_MSR_ng`, `k_APC_recruit_ID`, `r_scaffold_baseline` |
| 1 | 0 | 1/2 | `k_vas_Csec` |
| 6 | 0 | 5/8 | `E_ref`, `d_pore_ref`, `n_stiff`, `phi_col_ref`, `protein_per_wet_volume_pancreas`, `rho_collagen` |
| 1 | 0 | 0/1 | `rho_Th_max` |
| 2 | 0 | 0/2 | `k_APC_mig`, `k_mAPC_death` |

<details><summary><b>81 divergences</b> — `TGFb_50_Th2Treg`, `foxp3_plateau_no_ra_pct`</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `TGFb_50_Th2Treg` | 2640 | 0.9998 | -240% | 0.71 |
| `foxp3_plateau_no_ra_pct` | 1524 | 1.0010 | 91% | 1.23 |

</details>

<details><summary><b>41 divergences</b> — `IL2_max`, `PD1_50`, `n_PD1`</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `IL2_max` | 4267 | 1.0000 | 5% | 0.04 |
| `PD1_50` | 3064 | 1.0000 | 96% | 0.05 |
| `n_PD1` | 906 | 1.0034 | 53% | 0.47 |

</details>

<details><summary><b>10 divergences</b> — `CD163_TGFb_Emax_percent`, `CD163_baseline_M2_percent`, `TGFb_50_M2pol`</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `CD163_TGFb_Emax_percent` | 7104 | 0.9999 | 35% | 0.16 |
| `CD163_baseline_M2_percent` | 6007 | 0.9998 | 62% | 0.07 |
| `TGFb_50_M2pol` | 6413 | 1.0001 | 6% | 0.06 |

</details>

<details><summary><b>4 divergences</b> — `f_M2_eff`, `k_MMP_M2`, `k_col_deg`</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `f_M2_eff` | 5393 | 1.0000 | -7% | 0.06 |
| `k_MMP_M2` | 6125 | 1.0002 | 34% | 0.01 |
| `k_col_deg` | 7128 | 0.9998 | 99% | 0.38 |

</details>

<details><summary><b>4 divergences</b> — `K_well`, `k_iCAF_prolif`, `k_myCAF_prolif`, `k_qPSC_prolif`, ...</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `K_well` | 3584 | 1.0000 | -16% | 0.01 |
| `k_iCAF_prolif` | 5016 | 0.9999 | 74% | 0.37 |
| `k_myCAF_prolif` | 3952 | 1.0008 | 71% | 1.67 |
| `k_qPSC_prolif` | 7440 | 1.0003 | 92% | 0.34 |
| `n_logistic` | 5885 | 0.9999 | 3% | 0.02 |

</details>

<details><summary><b>3 divergences</b> — `Emax_IL6_MDSC`, `IL6_50_M2`, `IL6_50_M2__z`, `IL6_50_MDSC`, ...</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `Emax_IL6_MDSC` | 10126 | 0.9999 | 36% | 0.13 |
| `IL6_50_M2` | 7298 | 1.0003 | -97% | 0.17 |
| `IL6_50_M2__z` | --- | --- | --- | --- |
| `IL6_50_MDSC` | 7694 | 1.0002 | -86% | 0.16 |
| `IL6_50_MDSC__z` | --- | --- | --- | --- |
| `IL6_EC50s__base` | --- | --- | --- | --- |
| `baseline_arginase` | 11321 | 0.9998 | 33% | 0.07 |
| `k_MDSC_gen_baseline` | 13018 | 0.9998 | 59% | 0.10 |
| `max_arginase` | 13562 | 0.9999 | 89% | 0.86 |
| `n_IL6_M2` | 9664 | 0.9998 | 0% | 0.07 |

</details>

<details><summary><b>1 divergences</b> — `E_50_Texh`, `IFNg_max`, `TNFa_max`, `k_stiff_CD8_exh`, ...</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `E_50_Texh` | 6979 | 0.9999 | 27% | 0.22 |
| `IFNg_max` | 6583 | 1.0000 | 99% | 1.02 |
| `TNFa_max` | 7614 | 0.9998 | 91% | 0.70 |
| `k_stiff_CD8_exh` | 7271 | 0.9998 | 54% | 0.61 |
| `n_Texh` | 5372 | 1.0001 | 43% | 0.51 |

</details>

**NPE components:**

**1 params** (`k_APC_death`) — PPC 10/12

**5 params** (`TGFb_50_CAF_act`, `k_PSC_to_apCAF`, `k_PSC_to_iCAF`, `k_PSC_to_myCAF`, `k_myCAF_prolif`) — PPC 15/26

SBC failures:

| Parameter | Issue | KS p-value |
|-----------|-------|:----------:|
| `TGFb_50_CAF_act` | miscalibrated | 1.51e-04 |
| `k_PSC_to_apCAF` | biased_high | 3.98e-15 |
| `k_PSC_to_iCAF` | underconfident | 1.84e-04 |
| `k_PSC_to_myCAF` | miscalibrated | 6.77e-04 |
| `k_myCAF_prolif` | underconfident | 6.79e-10 |

**7 params** (`IL1_50`, `TGFb_50_CAF_act`, `TGFb_50_IL1R1`, `k_iCAF_prolif`, `k_iCAF_to_myCAF`, `k_myCAF_prolif`, +1 more) — PPC 10/11

SBC failures:

| Parameter | Issue | KS p-value |
|-----------|-------|:----------:|
| `k_iCAF_prolif` | biased_high | 6.22e-12 |
| `k_iCAF_to_myCAF` | miscalibrated | 6.87e-09 |
| `k_myCAF_prolif` | miscalibrated | 8.04e-06 |

### Healthy components (68)

68 components with 0 divergences, full PPC coverage, and passing SBC.

---

## What's left before stage 2?

**166/260** parameters have submodel targets (64%).

Of **113 PRCC-significant** parameters, **90** have targets (80%).

### Covered (166)

| Parameter | Type | Targets | Group | PRCC |
|-----------|------|:-------:|-------|-----:|
| `ArgI_50_Treg` | EC50 | 1 |  | #86 |
| `CCL2_50` | EC50 | 1 |  | #138 |
| `CD137_50` | EC50 | 1 |  |  |
| `CD28_CD8X_50` | EC50 | 1 |  | #101 |
| `CXCL12_50_Texcl` | EC50 | 1 |  | #16 |
| `EC50_GMCSF` | EC50 | 1 |  | #214 |
| `EC50_P1_mature` | EC50 | 1 |  | #152 |
| `E_50_Texh` | EC50 | 3 |  | #122 |
| `E_50_fib` | EC50 | 1 |  | #153 |
| `E_ref` | biophysical | 2 |  | #170 |
| `Emax_ArgI_Treg` | rate | 1 |  |  |
| `Emax_Cy_Treg` | rate | 1 |  |  |
| `IFNg_50_CXCL9` | EC50 | 1 |  | #208 |
| `IFNg_50_ind` | EC50 | 1 |  |  |
| `IL10_50_APC` | EC50 | 1 |  |  |
| `IL10_50_M2` | EC50 | 1 |  |  |
| `IL10_50_NK` | EC50 | 2 |  | #129 |
| `IL10_50_Treg` | EC50 | 1 |  |  |
| `IL12_50` | EC50 | 1 |  | #108 |
| `IL12_50_NK` | EC50 | 1 |  | #173 |
| `IL1_50` | EC50 | 4 |  | #42 |
| `IL2_50` | EC50 | 2 |  | #160 |
| `IL6_50_M2` | EC50 | 1 | IL6_EC50s | #147 |
| `IL6_50_MDSC` | EC50 | 1 | IL6_EC50s | #115 |
| `IL6_50_iCAF` | EC50 | 1 |  | #100 |
| `K_APC_mig` | rate | 1 |  | #191 |
| `K_C_exh` | rate | 1 |  | #106 |
| `K_M1_phago` | rate | 1 |  | #98 |
| `N_IL2_CD4` | count | 1 |  | #38 |
| `N_IL2_CD8` | count | 1 |  | #22 |
| `N_div_base` | count | 1 |  | #71 |
| `N_div_costim` | count | 1 |  | #50 |
| `PD1_50` | EC50 | 1 |  |  |
| `TGFb_50_APC` | EC50 | 1 | TGFb_EC50_immune | #41 |
| `TGFb_50_CAF_act` | EC50 | 4 |  | #81 |
| `TGFb_50_IL1R1` | EC50 | 1 |  | #72 |
| `TGFb_50_M2pol` | EC50 | 1 |  |  |
| `TGFb_50_NK` | EC50 | 2 |  | #182 |
| `TGFb_50_Teff` | EC50 | 1 | TGFb_EC50_immune | #204 |
| `TGFb_50_Th2Treg` | EC50 | 1 |  |  |
| `TGFb_50_Th_exh` | EC50 | 1 |  |  |
| `TGFb_50_col_sec` | EC50 | 1 |  | #178 |
| `VEGF_50` | EC50 | 1 |  | #102 |
| `V_niche` | rate | 1 |  |  |
| `Ve_T` | rate | 1 |  |  |
| `XCL1_50_cDC1` | EC50 | 1 |  | #216 |
| `d_crit_APC` | biophysical | 1 |  | #15 |
| `d_crit_T` | biophysical | 1 |  | #167 |
| `d_pore_ref` | biophysical | 1 |  | #19 |
| `f_IL6_iCAF` | fraction | 1 |  | #52 |
| `f_col_basal` | fraction | 2 |  | #110 |
| `f_help_indep` | fraction | 1 |  |  |
| `f_stroma_max` | fraction | 1 |  | #1 |
| `k_APC_death` | death | 1 |  | #45 |
| `k_APC_mat_cDC1` | rate | 1 |  | #54 |
| `k_APC_mature_ID` | rate | 1 |  | #205 |
| `k_APC_mig` | rate | 1 |  | #58 |
| `k_APC_mig_ID_LN` | rate | 1 |  | #198 |
| `k_APC_recruit0` | rate | 1 |  | #176 |
| `k_APC_recruit_ID` | rate | 1 |  | #149 |
| `k_C1_death` | death | 1 |  | #36 |
| `k_C1_growth` | rate | 2 |  | #3 |
| `k_CAF_const` | rate | 1 |  | #82 |
| `k_CAF_encounter` | rate | 1 |  | #78 |
| `k_CCL2_sec` | secretion | 1 |  | #114 |
| `k_CCL5_sec_iCAF` | secretion | 1 |  | #179 |
| `k_CD137_act` | activation | 1 |  |  |
| `k_CD8_T_pro` | proliferation | 1 |  |  |
| `k_CD8_basal_exh` | exhaustion | 1 |  | #61 |
| `k_CD8_death` | death | 4 |  | #31 |
| `k_CD8_exh_death` | death | 1 |  | #53 |
| `k_CD8_pro` | proliferation | 1 |  | #68 |
| `k_CXCL12_deg` | degradation | 3 |  | #65 |
| `k_CXCL12_sec_cancer` | secretion | 1 | CXCL12_secretion_rates | #44 |
| `k_CXCL12_sec_iCAF` | secretion | 2 | CXCL12_secretion_rates | #60 |
| `k_CXCL13_deg` | degradation | 1 |  |  |
| `k_CXCL13_ff` | rate | 1 |  |  |
| `k_CXCL13_sec` | secretion | 1 |  |  |
| `k_CXCL9_sec` | secretion | 1 |  | #180 |
| `k_C_CD8_exh` | exhaustion | 1 |  | #66 |
| `k_Cy_clear` | degradation | 1 |  | #210 |
| `k_Cy_eff_decay` | rate | 1 |  |  |
| `k_GMCSF_deg` | degradation | 1 |  | #127 |
| `k_GMCSF_prod` | rate | 1 |  | #171 |
| `k_GVAX_clearance` | rate | 1 |  | #215 |
| `k_GVAX_present` | rate | 1 |  |  |
| `k_IFNg_Tsec` | secretion | 1 |  | #105 |
| `k_IL10_deg` | degradation | 1 |  |  |
| `k_IL10_sec` | secretion | 1 |  | #64 |
| `k_IL12_sec` | secretion | 1 |  | #113 |
| `k_IL1_deg` | degradation | 1 |  | #75 |
| `k_IL1_sec` | secretion | 1 |  | #39 |
| `k_IL2_cons` | rate | 1 |  | #35 |
| `k_IL2_deg` | degradation | 1 |  | #206 |
| `k_IL2_sec` | secretion | 1 |  | #30 |
| `k_IL6_deg` | degradation | 1 |  | #97 |
| `k_IL6_sec_iCAF` | secretion | 1 |  | #89 |
| `k_M1_phago` | killing | 1 |  | #166 |
| `k_M1_pol` | polarization | 1 |  | #46 |
| `k_M2_pol` | polarization | 2 |  | #20 |
| `k_MDSC_death` | death | 1 |  | #56 |
| `k_MDSC_rec` | trafficking | 1 |  | #55 |
| `k_MMP_M2` | rate | 1 |  |  |
| `k_Mac_death` | death | 2 |  | #14 |
| `k_Mac_rec` | trafficking | 1 |  | #12 |
| `k_NK_kill` | killing | 1 |  | #142 |
| `k_P1_deg` | degradation | 1 |  |  |
| `k_P1_deg_ID` | rate | 1 |  | #145 |
| `k_PSC_to_apCAF` | rate | 1 |  | #63 |
| `k_PSC_to_iCAF` | rate | 1 |  | #104 |
| `k_PSC_to_myCAF` | rate | 4 |  | #85 |
| `k_TGFb_Th_exh` | exhaustion | 1 |  |  |
| `k_TGFb_Tsec` | secretion | 1 |  | #87 |
| `k_TGFb_sec_myCAF` | secretion | 1 |  | #18 |
| `k_TLA_decay` | rate | 2 |  |  |
| `k_TLA_egress` | rate | 1 |  |  |
| `k_TLA_form` | rate | 1 |  |  |
| `k_TLA_release` | rate | 1 |  |  |
| `k_TLA_seq` | rate | 1 |  |  |
| `k_T_activation_per_APC` | activation | 1 |  | #26 |
| `k_Th_basal_exh` | exhaustion | 1 |  |  |
| `k_Th_pro_tumor` | proliferation | 1 |  | #29 |
| `k_Th_to_Treg` | rate | 1 |  | #88 |
| `k_Treg_CD8_exh` | exhaustion | 1 |  | #93 |
| `k_Treg_death` | death | 2 |  | #2 |
| `k_Treg_pro_tumor` | proliferation | 1 |  | #7 |
| `k_apCAF_prolif` | proliferation | 1 |  | #17 |
| `k_cDC1_Ag_transfer` | rate | 1 |  |  |
| `k_cell_clear` | degradation | 1 |  | #9 |
| `k_col_deg` | degradation | 2 |  | #73 |
| `k_col_myCAF_sec` | secretion | 1 |  | #4 |
| `k_iCAF_prolif` | proliferation | 2 |  | #43 |
| `k_iCAF_to_myCAF` | rate | 2 |  | #23 |
| `k_mAPC_death` | death | 3 |  | #34 |
| `k_myCAF_death` | death | 1 | CAF_death_rates | #59 |
| `k_myCAF_prolif` | proliferation | 5 |  | #5 |
| `k_myCAF_to_iCAF` | rate | 2 |  | #37 |
| `k_nCD8_death` | death | 1 | naive_T_death_rates | #28 |
| `k_nTreg_death` | death | 1 | naive_T_death_rates | #83 |
| `k_reinvig` | rate | 1 |  |  |
| `k_stiff_CD8_exh` | exhaustion | 1 |  | #103 |
| `k_stroma_support` | rate | 2 |  | #33 |
| `k_vas_Csec` | secretion | 1 |  | #62 |
| `k_vas_decay` | rate | 1 |  | #49 |
| `k_vas_growth` | rate | 1 |  | #21 |
| `k_vas_myCAF_sec` | secretion | 1 |  | #155 |
| `n_CD4_clones` | count | 1 |  | #69 |
| `n_CD8_clones` | count | 1 |  | #32 |
| `n_IL1` | count | 2 |  | #40 |
| `n_PD1` | count | 1 |  |  |
| `n_Texh` | count | 3 |  | #187 |
| `n_fib` | count | 1 |  | #177 |
| `n_pore` | count | 2 |  | #79 |
| `n_stiff` | count | 1 |  | #157 |
| `phi_col_50_Kmax` | EC50 | 1 |  | #96 |
| `phi_col_max` | biophysical | 1 |  |  |
| `phi_col_ref` | biophysical | 4 |  | #48 |
| `q_CD8_P_in` | trafficking | 1 |  |  |
| `q_Treg_P_in` | trafficking | 1 |  |  |
| `q_Treg_T_in` | trafficking | 1 |  | #74 |
| `q_nCD8_LN_in` | trafficking | 1 |  | #8 |
| `q_nCD8_P_out` | trafficking | 1 |  | #10 |
| `rho_CD8_max` | fraction | 1 |  |  |
| `rho_Th_max` | fraction | 1 |  | #84 |
| `rho_collagen` | fraction | 1 |  | #67 |
| `y_Ag_per_cell` | rate | 1 |  | #135 |

### Stage 2 runs available

- **sbi_baseline_allparams** — 194 parameters
- **sbi_baseline_no_treatment** — 250 parameters
- **sbi_baseline_no_treatment_5k_postfix_20260502** — 193 parameters
- **sbi_baseline_no_treatment_kpro_sigma2_blowup_20260503** — 193 parameters
- **sbi_baseline_no_treatment_pre_kpro_widen_20260502** — 193 parameters
- **sbi_baseline_no_treatment_pre_multisource_20260503** — 193 parameters
- **sbi_baseline_no_treatment_pre_tau05_20260501** — 193 parameters
- **sbi_baseline_no_treatment_tier1** — 30 parameters
- **sbi_baseline_sa97** — 97 parameters
- **sbi_baseline_tier1** — 30 parameters
- **sbi_cytokine_control_20k** — 220 parameters
- **sbi_diag_drop_m2tam** — 218 parameters
- **sbi_diag_drop_tumor_min** — 218 parameters
- **sbi_diag_drop_tumor_min_and_mapc_peak** — 218 parameters
- **sbi_fsyn_30k_maf** — 236 parameters
- **sbi_fsyn_smoke_5k** — 236 parameters
- **sbi_gvax_neoadjuvant_zheng2022_tier1** — 30 parameters
- **sbi_gvax_nivo_neoadjuvant_zheng2022_tier1** — 29 parameters
- **sbi_gvax_nivo_urelumab_neoadjuvant_heumann2023** — 238 parameters
- **sbi_multi** — 261 parameters
- **sbi_multi_128x7_s2025** — 217 parameters
- **sbi_multi_128x7_s2029** — 217 parameters
- **sbi_multi_192x9_s2025** — 217 parameters
- **sbi_multi_256x11_s2025** — 217 parameters
- **sbi_multi_64x5** — 217 parameters
- **sbi_multi_droptest** — 216 parameters
- **sbi_multi_nkpin_30k** — 235 parameters
- **sbi_multi_nkpin_30k_empnoise** — 235 parameters
- **sbi_multi_nkpin_30k_maf** — 235 parameters
- **sbi_multi_nomech_30k_maf** — 235 parameters
- **sbi_multi_tier1** — 29 parameters
- **sbi_multi_tier2** — 69 parameters
- **sbi_multi_tier3** — 116 parameters
- **sbi_multi_tier3_smallnn** — 116 parameters
- **sbi_prune_cytokine_20k** — 216 parameters
- **sbi_stage2_current** — 261 parameters
- **sbi_th_fix_verify** — 216 parameters
- **sbi_tla_areafix** — 250 parameters
- **sbi_tla_crossinput** — 250 parameters
- **sbi_tpex** — 255 parameters
- **sbi_tpex_full** — 255 parameters
- **sbi_tsnpe_shakeout** — 258 parameters

---

## Stage 2: NPE posterior shifts

Run: `sbi_stage2_current` — contraction + shift against pre-stage-1 prior (`pdac_priors.csv`) and post-stage-1 prior (`submodel_priors.yaml`).

6 scenarios · n_train=6643

shell-local: **7/260** contraction ≥50%, **183** below 10% (identifiability near x_obs — the trustworthy metric; table sorted by this column).

vs pre (single-point at x_obs): **16** with |z|>2.

| Parameter | σ pre | σ S1 | σ post | Median pre | Median S1 | Median post | z (pre) | Contr (pre) | z (S1) | Contr (S1) | Contr global | Contr local-shell | KS p local | z̄ SBC | Flags |
|-----------|:----:|:----:|:-----:|-----------:|----------:|------------:|:------:|:-----------:|:------:|:----------:|:------------:|:-----------------:|:---------:|:-----:|:-----:|
| `rho_Treg_max` | 1.50 | --- | 0.66 | 1.3e+06 | --- | 1.368e+06 | 0.03 | **80%** | --- | --- | 82% | **82%** | 0.17 | 0.73 |  |
| `k_IL10_deg` | 1.50 | --- | 0.71 | 2.5 | --- | 2.487 | 0.00 | **78%** | --- | --- | --- | --- | --- | --- |  |
| `rho_Mac_max` | 0.70 | --- | 0.52 | 1e+07 | --- | 4.711e+06 | 1.06 | 45% | --- | --- | 69% | **70%** | 1.1e-05 | 0.69 | miscal |
| `k_TLA_release` | 0.50 | --- | 0.30 | 0.1 | --- | 0.1657 | 1.02 | **63%** | --- | --- | 64% | **67%** | 0.16 | 0.83 |  |
| `initial_tumour_diameter` | 0.31 | --- | 0.19 | 3.2 | --- | 2.43 | 0.89 | **64%** | --- | --- | 59% | **62%** | 0.27 | 0.81 |  |
| `k_C1_growth` | 0.70 | --- | 0.28 | 0.008 | --- | 0.008496 | 0.09 | **84%** | --- | --- | 59% | **60%** | 0.3 | 0.76 |  |
| `f_stroma_max` | 0.70 | --- | 0.57 | 2.43 | --- | 1.466 | 0.73 | 35% | --- | --- | 51% | **50%** | 0.7 | 0.78 |  |
| `Ve_T` | 0.50 | --- | 0.28 | 0.37 | --- | 0.3963 | 0.14 | **69%** | --- | --- | 43% | 47% | 0.37 | 0.77 |  |
| `k_NK_rec` | 2.00 | --- | 1.39 | 4.5e+04 | --- | 1.666e+04 | 0.51 | **52%** | --- | --- | 44% | 44% | 0.25 | 0.74 |  |
| `k_CD137_act` | 0.50 | --- | 0.45 | 1 | --- | 1.769 | 1.17 | 21% | --- | --- | 42% | 44% | 0.01 | 0.83 | miscal |
| `f_iCAF_of_non_apCAF` | 7.00 | --- | 0.72 | 0.222 | --- | 0.1793 | 0.53 | **99%** | --- | --- | 34% | 36% | 0.21 | 0.79 |  |
| `N_IL2_CD4` | 0.50 | --- | 0.33 | 8.5 | --- | 6.984 | 0.40 | **57%** | --- | --- | 32% | 35% | 0.37 | 0.75 |  |
| `k_TLA_egress` | 0.50 | --- | 0.32 | 0.03 | --- | 0.03773 | 0.45 | **59%** | --- | --- | 29% | 34% | 0.011 | 0.79 | miscal |
| `f_act_base` | 0.50 | --- | 0.36 | 0.0015 | --- | 0.001582 | 0.11 | 47% | --- | --- | 34% | 34% | 0.83 | 0.76 |  |
| `cDC1_recruit_target_T` | 0.60 | --- | 0.52 | 5.4e+05 | --- | 6.626e+05 | 0.34 | 26% | --- | --- | 31% | 34% | 0.86 | 0.75 |  |
| `k_CD8_basal_exh` | 1.00 | --- | 0.94 | 0.05 | --- | 0.06017 | 0.16 | ~11%~ | --- | --- | 31% | 33% | 0.028 | 0.74 | miscal |
| `k_cell_clear` | 1.00 | --- | 0.80 | 0.1 | --- | 0.04842 | 0.73 | 36% | --- | --- | 28% | 30% | 0.43 | 0.81 |  |
| `k_C1_death` | 0.70 | --- | 0.47 | 0.003 | --- | 0.004203 | 0.45 | **54%** | --- | --- | 29% | 29% | 0.19 | 0.85 |  |
| `k_CD8_T_pro` | 2.00 | --- | 0.43 | 0.05 | --- | 0.07185 | 0.18 | **95%** | --- | --- | 35% | 28% | 0.57 | 0.87 |  |
| `CD137_50` | 1.00 | --- | 0.47 | 0.3 | --- | 0.2926 | 0.03 | **78%** | --- | --- | 27% | 27% | 0.54 | 0.78 |  |
| `k_col_myCAF_sec` | 1.00 | --- | 0.53 | 5e-08 | --- | 2.515e-08 | 0.69 | **72%** | --- | --- | 25% | 27% | 0.053 | 0.76 |  |
| `k_apCAF_prolif` | 1.00 | --- | 0.96 | 0.05 | --- | 0.06931 | 0.35 | ~9%~ | --- | --- | 26% | 26% | 0.15 | 0.76 | weak_pre |
| `n_CD4_clones` | 1.00 | --- | 0.89 | 30 | --- | 36.26 | 0.19 | 20% | --- | --- | 21% | 26% | 0.54 | 0.79 |  |
| `rho_Thexh_max` | 1.50 | --- | 1.15 | 5e+06 | --- | 1.955e+07 | 0.92 | 42% | --- | --- | 26% | 25% | 0.011 | 0.83 | miscal |
| `k_TLA_seq` | 0.50 | --- | 0.28 | 0.5 | --- | 0.7009 | 0.66 | **69%** | --- | --- | 22% | 24% | 0.19 | 0.80 |  |
| `k_vas_growth` | 1.00 | --- | 0.88 | 0.15 | --- | 0.1427 | 0.03 | 22% | --- | --- | 23% | 24% | 0.048 | 0.85 | miscal |
| `k_IL2_cons` | 1.50 | --- | 0.77 | 5e-11 | --- | 1.876e-11 | 0.66 | **74%** | --- | --- | 19% | 22% | 0.11 | 0.83 |  |
| `k_TGFb_Th_exh` | 1.00 | --- | 0.72 | 0.3 | --- | 0.2466 | 0.19 | 49% | --- | --- | 21% | 21% | 0.067 | 0.83 |  |
| `cDC2_recruit_target_T` | 0.60 | --- | 0.52 | 2e+05 | --- | 2.212e+05 | 0.14 | 24% | --- | --- | 19% | 20% | 0.24 | 0.76 |  |
| `f_active_TGFb` | 0.70 | --- | 0.58 | 0.1 | --- | 0.1185 | 0.23 | 32% | --- | --- | 19% | ~20%~ | 0.27 | 0.77 |  |
| `f_col_basal` | 0.50 | --- | 0.36 | 0.15 | --- | 0.2886 | 1.31 | 48% | --- | --- | 19% | ~19%~ | 0.28 | 0.83 |  |
| `d_crit_APC` | 0.50 | --- | 0.23 | 2.1 | --- | 2.215 | 0.11 | **79%** | --- | --- | 19% | ~19%~ | 0.23 | 0.82 | artifact |
| `f_IL6_iCAF` | 0.70 | --- | 0.52 | 3 | --- | 1.623 | 0.87 | 44% | --- | --- | 16% | ~18%~ | 0.5 | 0.83 |  |
| `d_pore_ref` | 0.50 | --- | 0.30 | 3.5 | --- | 6.532 | 1.24 | **64%** | --- | --- | 16% | ~18%~ | 0.97 | 0.81 | artifact |
| `k_CCL2_deg` | 0.50 | --- | 0.51 | 0.06 | --- | 0.07375 | 0.39 | _-5%_ | --- | --- | 15% | ~17%~ | 0.83 | 0.86 | weak_pre |
| `TGFb_50_APC` | 0.70 | --- | 0.70 | 0.07 | --- | 0.0186 | 1.89 | _-0%_ | --- | --- | 16% | ~17%~ | 0.76 | 0.78 | weak_pre |
| `k_CD8_exh_death` | 1.00 | --- | 0.85 | 0.15 | --- | 0.2703 | 0.58 | 27% | --- | --- | 19% | ~17%~ | 0.93 | 0.82 |  |
| `k_myCAF_to_iCAF` | 0.70 | --- | 0.61 | 0.05 | --- | 0.05852 | 0.21 | 24% | --- | --- | 17% | ~17%~ | 0.66 | 0.84 |  |
| `k_iCAF_to_myCAF` | 1.00 | --- | 0.79 | 0.1 | --- | 0.09142 | 0.10 | 38% | --- | --- | 16% | ~17%~ | 0.095 | 0.82 |  |
| `k_M2_pol` | 1.00 | --- | 0.24 | 0.1 | --- | 0.4461 | 1.49 | **94%** | --- | --- | 16% | ~17%~ | 0.49 | 0.81 | artifact |
| `p_T_kill_per_contact` | 0.70 | --- | 0.66 | 0.45 | --- | 0.3845 | 0.23 | ~12%~ | --- | --- | 13% | ~16%~ | 0.18 | 0.87 |  |
| `k_IL10_sec` | 1.80 | --- | 0.77 | 3e-12 | --- | 7.898e-12 | 0.54 | **82%** | --- | --- | 17% | ~16%~ | 0.37 | 0.79 | artifact |
| `K_NK_C` | 1.50 | --- | 1.33 | 10 | --- | 10.47 | 0.03 | 21% | --- | --- | 16% | ~16%~ | 0.85 | 0.80 |  |
| `k_TGFb_sec_myCAF` | 1.00 | --- | 0.67 | 2e-10 | --- | 3.962e-09 | 2.97 | **56%** | --- | --- | 15% | ~15%~ | 0.54 | 0.81 | artifact, shift_pre |
| `q_CD8_P_in` | 0.50 | --- | 0.42 | 0.25 | --- | 0.2246 | 0.21 | 28% | --- | --- | 13% | ~15%~ | 0.028 | 0.87 | miscal |
| `k_Th_to_Treg` | 0.70 | --- | 0.72 | 0.022 | --- | 0.02164 | 0.01 | _-7%_ | --- | --- | 16% | ~15%~ | 0.45 | 0.85 | weak_pre |
| `V_niche` | 1.50 | --- | 0.69 | 4.189e-06 | --- | 3.944e-06 | 0.04 | **79%** | --- | --- | 11% | ~14%~ | 0.22 | 0.89 | artifact |
| `k_CD4_death` | 0.50 | --- | 0.53 | 0.1 | --- | 0.1055 | 0.08 | _-14%_ | --- | --- | 16% | ~14%~ | 0.55 | 0.86 | weak_pre |
| `k_apCAF_death` | 0.70 | --- | 0.65 | 0.03 | --- | 0.02465 | 0.27 | ~14%~ | --- | --- | 14% | ~14%~ | 0.33 | 0.78 |  |
| `k_reinvig` | 1.00 | --- | 0.53 | 0.0375 | --- | 0.06716 | 0.60 | **72%** | --- | --- | 10% | ~14%~ | 0.0094 | 0.83 | artifact, non-id, miscal |
| `k_CD137_deact` | 0.90 | --- | 0.86 | 0.05 | --- | 0.0338 | 0.42 | ~9%~ | --- | --- | 14% | ~14%~ | 0.55 | 0.83 | weak_pre |
| `k_stiff_CD8_exh` | 1.00 | --- | 0.45 | 0.02 | --- | 0.05185 | 0.96 | **80%** | --- | --- | 14% | ~14%~ | 0.094 | 0.85 | artifact |
| `vol_myCAFcell` | 0.30 | --- | 0.29 | 3500 | --- | 3264 | 0.23 | ~8%~ | --- | --- | 11% | ~13%~ | 0.54 | 0.82 | weak_pre |
| `k_Mac_death` | 0.70 | --- | 0.34 | 0.05 | --- | 0.05523 | 0.14 | **77%** | --- | --- | 12% | ~13%~ | 0.075 | 0.78 | artifact |
| `k_MDSC_rec` | 0.70 | --- | 0.61 | 3.5e+04 | --- | 1.144e+05 | 1.74 | 23% | --- | --- | 12% | ~13%~ | 0.95 | 0.79 |  |
| `Emax_IL1R1` | 0.70 | --- | 0.63 | 5 | --- | 5.44 | 0.14 | 20% | --- | --- | 11% | ~13%~ | 0.79 | 0.88 |  |
| `rho_collagen` | 0.70 | --- | 0.43 | 0.103 | --- | 0.2394 | 1.19 | **61%** | --- | --- | 15% | ~12%~ | 0.28 | 0.81 | artifact |
| `d_crit_T` | 0.50 | --- | 0.21 | 2.3 | --- | 4.584 | 1.38 | **82%** | --- | --- | 12% | ~12%~ | 0.15 | 0.83 | artifact |
| `k_CCL2_sec` | 0.70 | --- | 0.56 | 2e-10 | --- | 1.194e-10 | 0.72 | 36% | --- | --- | 14% | ~12%~ | 0.014 | 0.78 | miscal |
| `phi_cross_50` | 2.00 | --- | 1.96 | 0.03 | --- | 0.08818 | 0.54 | ~4%~ | --- | --- | 12% | ~12%~ | 0.4 | 0.85 | weak_pre |
| `k_iCAF_prolif` | 1.00 | --- | 0.61 | 0.1 | --- | 0.2347 | 0.87 | **63%** | --- | --- | 8% | ~12%~ | 0.51 | 0.82 | artifact, non-id |
| `k_CXCR3_Th_rec` | 1.00 | --- | 1.08 | 0.1 | --- | 0.09328 | 0.06 | _-18%_ | --- | --- | 11% | ~12%~ | 0.52 | 0.85 | weak_pre |
| `rho_CD8_max` | 1.50 | --- | 0.50 | 5e+06 | --- | 1.428e+07 | 0.70 | **89%** | --- | --- | 11% | ~12%~ | 0.41 | 0.84 | artifact |
| `k_Th_pro_tumor` | 0.80 | --- | 0.51 | 0.15 | --- | 0.154 | 0.02 | **59%** | --- | --- | 11% | ~12%~ | 0.12 | 0.84 | artifact |
| `k_CXCR3_NK_rec` | 1.00 | --- | 1.04 | 4.5e+04 | --- | 3.674e+04 | 0.19 | _-9%_ | --- | --- | 10% | ~12%~ | 0.53 | 0.84 | weak_pre |
| `k_TLA_decay` | 0.50 | --- | 0.48 | 0.05 | --- | 0.0625 | 0.41 | ~7%~ | --- | --- | 10% | ~12%~ | 0.28 | 0.88 | weak_pre |
| `k_Treg_pro_tumor` | 0.70 | --- | 0.48 | 0.2 | --- | 0.1382 | 0.54 | **52%** | --- | --- | 8% | ~11%~ | 0.75 | 0.86 | artifact, non-id |
| `k_MDSC_death` | 0.70 | --- | 0.62 | 0.07 | --- | 0.02223 | 1.65 | 23% | --- | --- | 11% | ~11%~ | 0.78 | 0.81 |  |
| `APC0_cDC2_LN` | 0.70 | --- | 0.74 | 9.6e+05 | --- | 1.018e+06 | 0.07 | _-12%_ | --- | --- | 7% | ~11%~ | 0.83 | 0.81 | weak_pre, non-id |
| `k_APC_mat_cDC2` | 0.70 | --- | 0.66 | 1.5 | --- | 1.269 | 0.26 | ~10%~ | --- | --- | 10% | ~11%~ | 0.91 | 0.81 |  |
| `p1_50` | 1.00 | --- | 0.95 | 2.645e-05 | --- | 2.325e-05 | 0.15 | ~9%~ | --- | --- | 7% | ~11%~ | 0.76 | 0.80 | weak_pre, non-id |
| `k_IL6_sec_iCAF` | 0.70 | --- | 0.52 | 2e-11 | --- | 7.051e-11 | 1.77 | 45% | --- | --- | 13% | ~11%~ | 0.011 | 0.79 | miscal |
| `E_ref` | 0.50 | --- | 0.23 | 1 | --- | 0.6784 | 0.77 | **79%** | --- | --- | 9% | ~11%~ | 0.79 | 0.81 | artifact, non-id |
| `f_apCAF_of_total` | 18.00 | --- | 0.60 | 0.1 | --- | 0.09139 | 0.24 | **100%** | --- | --- | 8% | ~11%~ | 0.14 | 0.79 | artifact, non-id |
| `k_vas_decay` | 1.00 | --- | 0.88 | 0.0001 | --- | 7.767e-05 | 0.25 | 23% | --- | --- | 8% | ~11%~ | 0.093 | 0.81 | non-id |
| `k_nCD8_death` | 1.20 | --- | 0.62 | 0.002 | --- | 0.001029 | 0.56 | **73%** | --- | --- | 6% | ~11%~ | 0.79 | 0.82 | artifact, non-id |
| `k_CAF_const` | 1.00 | --- | 0.43 | 2e+06 | --- | 3.099e+05 | 1.87 | **81%** | --- | --- | 11% | ~10%~ | 0.73 | 0.85 | artifact |
| `k_vas_deg` | 0.50 | --- | 0.44 | 16.6 | --- | 17.81 | 0.12 | 22% | --- | --- | 9% | ~10%~ | 0.37 | 0.72 | non-id |
| `N_div_costim` | 0.50 | --- | 0.47 | 3 | --- | 3.785 | 0.46 | ~13%~ | --- | --- | 17% | ~10%~ | 0.85 | 0.79 |  |
| `Emax_Cy_Treg` | 2.00 | --- | 0.16 | 0.8 | --- | 0.7609 | 4.14 | **99%** | --- | --- | 8% | ~10%~ | 0.89 | 0.81 | artifact, shift_pre, non-id |
| `v_T_search_volume` | 1.00 | --- | 0.90 | 0.0001 | --- | 8.587e-05 | 0.17 | ~19%~ | --- | --- | 10% | ~10%~ | 0.31 | 0.85 |  |
| `k_Cy_clear` | 0.50 | --- | 0.40 | 2.5 | --- | 2.158 | 0.29 | 37% | --- | --- | 4% | ~10%~ | 0.95 | 0.86 | non-id |
| `w_IL2_help` | 0.70 | --- | 0.66 | 5 | --- | 5.411 | 0.09 | ~11%~ | --- | --- | 7% | ~10%~ | 0.86 | 0.79 | non-id |
| `k_stroma_myCAF` | 0.30 | --- | 0.29 | 1.4 | --- | 1.416 | 0.01 | ~9%~ | --- | --- | 6% | ~9%~ | 0.22 | 0.88 | weak_pre, non-id |
| `k_myCAF_death` | 0.70 | --- | 0.86 | 0.015 | --- | 0.02693 | 0.87 | _-53%_ | --- | --- | 8% | ~9%~ | 0.59 | 0.84 | weak_pre, non-id |
| `N_div_base` | 0.50 | --- | 0.38 | 2 | --- | 2.075 | 0.07 | 41% | --- | --- | 14% | ~9%~ | 0.25 | 0.85 |  |
| `vol_apCAFcell` | 0.30 | --- | 0.33 | 2500 | --- | 2441 | 0.07 | _-21%_ | --- | --- | 8% | ~9%~ | 0.88 | 0.85 | weak_pre, non-id |
| `k_IFNg_Tsec` | 0.70 | --- | 0.38 | 2e-13 | --- | 1.479e-12 | 2.87 | **70%** | --- | --- | 6% | ~9%~ | 0.63 | 0.82 | artifact, shift_pre, non-id |
| `k_CXCL9_sec` | 2.00 | --- | 0.62 | 1.43e-09 | --- | 1.462e-09 | 0.01 | **90%** | --- | --- | 10% | ~9%~ | 0.24 | 0.84 | artifact |
| `q_nCD8_LN_in` | 0.50 | --- | 0.50 | 0.076 | --- | 0.09313 | 0.38 | ~0%~ | --- | --- | 7% | ~9%~ | 0.0092 | 0.83 | weak_pre, non-id, miscal |
| `f_help_indep` | 0.50 | --- | 0.37 | 0.2 | --- | 0.1937 | 0.05 | 44% | --- | --- | 8% | ~9%~ | 0.98 | 0.80 | non-id |
| `APC0_cDC1_LN` | 0.70 | --- | 0.67 | 2.4e+05 | --- | 2.432e+05 | 0.00 | ~8%~ | --- | --- | 7% | ~9%~ | 0.077 | 0.91 | weak_pre, non-id |
| `HMGB1_50` | 1.00 | --- | 0.89 | 1e+06 | --- | 1.041e+06 | 0.06 | 21% | --- | --- | 8% | ~9%~ | 0.71 | 0.84 | non-id |
| `k_IFNg_response` | 1.00 | --- | 0.99 | 0.2 | --- | 0.1907 | 0.05 | ~3%~ | --- | --- | 10% | ~9%~ | 0.087 | 0.87 | weak_pre |
| `ArgI_50_Teff` | 1.00 | --- | 1.06 | 50 | --- | 43.67 | 0.10 | _-12%_ | --- | --- | 7% | ~9%~ | 0.23 | 0.87 | weak_pre, non-id |
| `IFNg_50_ind` | 3.00 | --- | 0.96 | 2.96 | --- | 236.2 | 1.45 | **90%** | --- | --- | 10% | ~9%~ | 0.79 | 0.85 | artifact, non-id |
| `k_P1_deg_ID` | 1.00 | --- | 0.64 | 10 | --- | 10.64 | 0.05 | **59%** | --- | --- | 9% | ~9%~ | 0.75 | 0.84 | artifact, non-id |
| `k_IL10_sec_MDSC` | 1.00 | --- | 1.00 | 1e-12 | --- | 1.074e-12 | 0.08 | ~0%~ | --- | --- | 13% | ~9%~ | 0.93 | 0.78 | weak_pre |
| `r_PDL1_IFNg` | 0.70 | --- | 0.71 | 6 | --- | 6.515 | 0.11 | _-3%_ | --- | --- | 6% | ~9%~ | 0.62 | 0.84 | weak_pre, non-id |
| `k_CCL5_sec_iCAF` | 1.20 | --- | 0.26 | 3e-11 | --- | 5.234e-10 | 2.39 | **95%** | --- | --- | 9% | ~9%~ | 0.75 | 0.85 | artifact, shift_pre, non-id |
| `Th_50_help` | 1.00 | --- | 1.10 | 1500 | --- | 1452 | 0.05 | _-21%_ | --- | --- | 9% | ~8%~ | 0.34 | 0.83 | weak_pre, non-id |
| `n_PD1` | 0.60 | --- | 0.53 | 2 | --- | 1.091 | 1.01 | 21% | --- | --- | 7% | ~8%~ | 0.78 | 0.77 | non-id |
| `k_myCAF_prolif` | 1.00 | --- | 0.20 | 0.15 | --- | 0.7831 | 1.65 | **96%** | --- | --- | 9% | ~8%~ | 0.8 | 0.87 | artifact, non-id |
| `k_M1_phago` | 0.70 | --- | 0.45 | 0.33 | --- | 0.4911 | 0.56 | **58%** | --- | --- | 8% | ~8%~ | 0.82 | 0.80 | artifact, non-id |
| `p1_II_50` | 2.00 | --- | 2.30 | 1e-11 | --- | 1.844e-11 | 0.30 | _-32%_ | --- | --- | 8% | ~8%~ | 0.37 | 0.80 | weak_pre, non-id |
| `k_CCR5_Treg_rec` | 1.20 | --- | 1.14 | 0.0001 | --- | 0.0001082 | 0.07 | ~9%~ | --- | --- | 3% | ~8%~ | 0.61 | 0.83 | weak_pre, non-id |
| `k_CD4_pro` | 0.50 | --- | 0.47 | 1 | --- | 1.005 | 0.01 | ~13%~ | --- | --- | 9% | ~8%~ | 0.63 | 0.82 | non-id |
| `k_MMP_M2` | 1.20 | --- | 1.07 | 1e-08 | --- | 1.763e-08 | 0.46 | ~20%~ | --- | --- | 7% | ~8%~ | 0.088 | 0.84 | non-id |
| `k_stroma_apCAF` | 0.30 | --- | 0.28 | 0.07 | --- | 0.07026 | 0.02 | ~12%~ | --- | --- | 5% | ~8%~ | 0.36 | 0.83 | non-id |
| `k_APC_recruit_ID` | 1.00 | --- | 1.11 | 1e+05 | --- | 1.605e+05 | 0.49 | _-22%_ | --- | --- | 4% | ~8%~ | 0.65 | 0.78 | weak_pre, non-id |
| `PD1_50` | 2.00 | --- | 0.81 | 6 | --- | 13.57 | 0.41 | **84%** | --- | --- | 10% | ~8%~ | 0.27 | 0.76 | artifact, non-id |
| `TGFb_50_IL1R1` | 0.70 | --- | 0.86 | 0.07 | --- | 0.06632 | 0.08 | _-50%_ | --- | --- | 8% | ~8%~ | 0.16 | 0.87 | weak_pre, non-id |
| `K_stiff_niche` | 1.00 | --- | 0.95 | 1e+05 | --- | 1.032e+05 | 0.05 | ~10%~ | --- | --- | 3% | ~8%~ | 0.71 | 0.77 | weak_pre, non-id |
| `k_NK_death` | 1.00 | --- | 0.95 | 0.07 | --- | 0.1008 | 0.36 | ~10%~ | --- | --- | 7% | ~7%~ | 0.33 | 0.80 | non-id |
| `k_CD8_death` | 0.50 | --- | 0.33 | 0.1 | --- | 0.04642 | 1.54 | **57%** | --- | --- | 3% | ~7%~ | 0.74 | 0.84 | artifact, non-id |
| `CXCL13_50_TLA` | 1.50 | --- | 1.30 | 0.0002 | --- | 0.0002487 | 0.14 | 25% | --- | --- | 6% | ~7%~ | 0.19 | 0.91 | non-id |
| `k_Th_seed` | 0.50 | --- | 0.54 | 1e+05 | --- | 1.107e+05 | 0.17 | _-17%_ | --- | --- | 7% | ~7%~ | 0.4 | 0.86 | weak_pre, non-id |
| `k_nTreg_death` | 1.20 | --- | 0.64 | 0.002 | --- | 0.001143 | 0.45 | **71%** | --- | --- | 8% | ~7%~ | 0.43 | 0.85 | artifact, non-id |
| `TGFb_50_M2pol` | 0.70 | --- | 0.69 | 0.07 | --- | 0.08541 | 0.27 | ~4%~ | --- | --- | 5% | ~7%~ | 0.47 | 0.82 | weak_pre, non-id |
| `k_vas_Csec` | 0.70 | --- | 0.28 | 0.1 | --- | 0.003468 | 4.80 | **84%** | --- | --- | 6% | ~7%~ | 0.66 | 0.82 | artifact, shift_pre, non-id |
| `TGFb_50_NK` | 1.00 | --- | 1.08 | 0.5 | --- | 0.1619 | 1.10 | _-16%_ | --- | --- | 5% | ~7%~ | 0.49 | 0.83 | weak_pre, non-id |
| `k_IL1_sec` | 1.00 | --- | 0.51 | 1e-12 | --- | 4.434e-11 | 3.80 | **74%** | --- | --- | 7% | ~7%~ | 0.72 | 0.84 | artifact, shift_pre, non-id |
| `k_ArgI_sec` | 0.70 | --- | 0.79 | 1.1e-10 | --- | 1.206e-10 | 0.11 | _-29%_ | --- | --- | 8% | ~7%~ | 0.31 | 0.84 | weak_pre, non-id |
| `q_nCD8_P_out` | 0.50 | --- | 0.36 | 5.1 | --- | 8.107 | 0.92 | 48% | --- | --- | 5% | ~7%~ | 0.67 | 0.84 | non-id |
| `k_P1_up_apCAF` | 1.20 | --- | 1.24 | 1.44 | --- | 1.667 | 0.12 | _-6%_ | --- | --- | 5% | ~7%~ | 0.54 | 0.84 | weak_pre, non-id |
| `k_pex_death` | 0.50 | --- | 0.50 | 0.06 | --- | 0.06459 | 0.16 | ~0%~ | --- | --- | 2% | ~7%~ | 0.49 | 0.82 | weak_pre, non-id |
| `k_pex_reflux` | 1.00 | --- | 0.97 | 0.005 | --- | 0.004606 | 0.09 | ~7%~ | --- | --- | 4% | ~7%~ | 0.96 | 0.80 | weak_pre, non-id |
| `n_Texh` | 0.50 | --- | 0.56 | 1 | --- | 0.7236 | 0.64 | _-26%_ | --- | --- | 4% | ~7%~ | 0.54 | 0.86 | weak_pre, non-id |
| `CD28_CD8X_50` | 1.00 | --- | 0.61 | 200 | --- | 165.8 | 0.17 | **62%** | --- | --- | 4% | ~7%~ | 0.38 | 0.86 | artifact, non-id |
| `vol_qPSCcell` | 0.30 | --- | 0.30 | 1500 | --- | 1534 | 0.08 | ~2%~ | --- | --- | 6% | ~7%~ | 0.16 | 0.82 | weak_pre, non-id |
| `CCL2_50` | 0.70 | --- | 0.63 | 0.23 | --- | 0.2488 | 0.14 | ~18%~ | --- | --- | 7% | ~6%~ | 0.62 | 0.82 | non-id |
| `N_IL2_CD8` | 0.50 | --- | 0.15 | 11 | --- | 6.048 | 1.20 | **91%** | --- | --- | 8% | ~6%~ | 0.35 | 0.78 | artifact, non-id |
| `k_IL10_sec_Treg` | 1.00 | --- | 0.98 | 1.5e-12 | --- | 1.475e-12 | 0.01 | ~4%~ | --- | --- | 11% | ~6%~ | 0.35 | 0.83 | weak_pre |
| `phi_col_ref` | 0.50 | --- | 0.24 | 0.046 | --- | 0.03578 | 0.49 | **78%** | --- | --- | 5% | ~6%~ | 0.19 | 0.82 | artifact, non-id |
| `k_CCL5_sec` | 0.70 | --- | 0.71 | 1e-12 | --- | 1.052e-12 | 0.08 | _-3%_ | --- | --- | 5% | ~6%~ | 0.62 | 0.79 | weak_pre, non-id |
| `k_IFNg_NK_sec` | 2.00 | --- | 2.12 | 1e-12 | --- | 1.172e-12 | 0.11 | _-12%_ | --- | --- | 4% | ~6%~ | 0.18 | 0.83 | weak_pre, non-id |
| `k_IL6_sec_C` | 1.00 | --- | 1.14 | 5e-12 | --- | 4.94e-12 | 0.01 | _-30%_ | --- | --- | 6% | ~6%~ | 0.59 | 0.77 | weak_pre, non-id |
| `TGFb_50_Teff` | 0.70 | --- | 0.73 | 0.14 | --- | 0.06528 | 1.09 | _-10%_ | --- | --- | 1% | ~6%~ | 0.49 | 0.83 | weak_pre, non-id |
| `k_APC_mature_ID` | 0.70 | --- | 0.68 | 2.728 | --- | 2.725 | 0.00 | ~7%~ | --- | --- | 8% | ~6%~ | 0.011 | 0.87 | weak_pre, non-id, miscal |
| `k_NK_kill` | 1.50 | --- | 0.79 | 0.05 | --- | 1.501 | 2.26 | **72%** | --- | --- | 6% | ~6%~ | 0.79 | 0.84 | artifact, shift_pre, non-id |
| `P1_50_apCAF` | 1.20 | --- | 1.13 | 1e-09 | --- | 1.087e-09 | 0.04 | ~12%~ | --- | --- | 7% | ~6%~ | 0.3 | 0.83 | non-id |
| `IFNg_50_CXCL9` | 1.00 | --- | 1.46 | 0.005 | --- | 0.006208 | 0.25 | _-114%_ | --- | --- | 3% | ~6%~ | 0.26 | 0.78 | weak_pre, non-id |
| `XCL1_50_cDC1` | 1.00 | --- | 0.81 | 1 | --- | 10.08 | 2.30 | 35% | --- | --- | 5% | ~6%~ | 0.18 | 0.81 | shift_pre, non-id |
| `k_vas_Msec` | 0.70 | --- | 0.70 | 0.05 | --- | 0.05009 | 0.01 | ~0%~ | --- | --- | 7% | ~6%~ | 0.3 | 0.81 | weak_pre, non-id |
| `NO_50_Teff` | 1.50 | --- | 1.48 | 1500 | --- | 1463 | 0.04 | ~3%~ | --- | --- | 6% | ~6%~ | 0.91 | 0.84 | weak_pre, non-id |
| `k_M1_pol` | 1.00 | --- | 0.99 | 0.045 | --- | 0.06141 | 0.31 | ~3%~ | --- | --- | 5% | ~6%~ | 0.7 | 0.80 | weak_pre, non-id |
| `E_50_Texh` | 0.70 | --- | 0.72 | 4 | --- | 3.188 | 0.35 | _-5%_ | --- | --- | 5% | ~6%~ | 0.01 | 0.82 | weak_pre, non-id, miscal |
| `CXCL12_50_Texcl` | 1.20 | --- | 0.63 | 2 | --- | 7.096 | 1.07 | **72%** | --- | --- | 4% | ~6%~ | 0.59 | 0.83 | artifact, non-id |
| `CCL5_50_Treg` | 0.70 | --- | 0.67 | 1 | --- | 1.112 | 0.16 | ~7%~ | --- | --- | 7% | ~6%~ | 0.49 | 0.82 | weak_pre, non-id |
| `R50_Treg` | 1.00 | --- | 1.03 | 0.31 | --- | 0.2796 | 0.11 | _-7%_ | --- | --- | 6% | ~6%~ | 0.79 | 0.85 | weak_pre, non-id |
| `k_CAF_encounter` | 1.00 | --- | 1.02 | 1e+06 | --- | 1.011e+06 | 0.01 | _-5%_ | --- | --- | -1% | ~6%~ | 0.63 | 0.80 | weak_pre, non-id |
| `IL1_50` | 1.00 | --- | 1.16 | 0.01 | --- | 0.03271 | 1.18 | _-35%_ | --- | --- | 4% | ~5%~ | 0.75 | 0.79 | weak_pre, non-id |
| `EC50_GMCSF` | 0.70 | --- | 0.61 | 0.00294 | --- | 0.00278 | 0.07 | 24% | --- | --- | 4% | ~5%~ | 0.71 | 0.78 | non-id |
| `k_Mac_rec` | 0.70 | --- | 0.47 | 4.5e+05 | --- | 6.938e+05 | 0.61 | **55%** | --- | --- | 5% | ~5%~ | 0.82 | 0.81 | artifact, non-id |
| `k_stroma_support` | 0.70 | --- | 0.75 | 1 | --- | 1.037 | 0.06 | _-15%_ | --- | --- | 2% | ~5%~ | 0.16 | 0.83 | weak_pre, non-id |
| `phi_col_50_Kmax` | 0.70 | --- | 0.40 | 2 | --- | 1.499 | 0.40 | **67%** | --- | --- | 4% | ~5%~ | 0.38 | 0.83 | artifact, non-id |
| `k_Treg_death` | 0.50 | --- | 0.33 | 0.1 | --- | 0.07273 | 0.66 | **57%** | --- | --- | 5% | ~5%~ | 0.49 | 0.81 | artifact, non-id |
| `k_CXCR3_rec` | 1.00 | --- | 0.98 | 0.1 | --- | 0.1159 | 0.15 | ~4%~ | --- | --- | 4% | ~5%~ | 0.82 | 0.81 | weak_pre, non-id |
| `k_CCL5_deg` | 0.70 | --- | 0.66 | 1.5 | --- | 1.491 | 0.02 | ~12%~ | --- | --- | 3% | ~5%~ | 0.64 | 0.83 | non-id |
| `kappa_IL2_Treg` | 0.70 | --- | 0.67 | 1 | --- | 1.034 | 0.04 | ~9%~ | --- | --- | 3% | ~5%~ | 0.41 | 0.82 | weak_pre, non-id |
| `k_TGFb_Tsec` | 0.70 | --- | 0.47 | 1.2e-10 | --- | 1.13e-11 | 3.37 | **55%** | --- | --- | 3% | ~5%~ | 0.22 | 0.78 | artifact, shift_pre, non-id |
| `E_50_fib` | 0.70 | --- | 0.70 | 5 | --- | 6.825 | 0.45 | ~1%~ | --- | --- | 5% | ~5%~ | 0.77 | 0.83 | weak_pre, non-id |
| `n_fib` | 0.50 | --- | 0.45 | 1 | --- | 0.6527 | 0.84 | ~18%~ | --- | --- | 2% | ~5%~ | 0.3 | 0.79 | non-id |
| `k_APC_mig` | 0.70 | --- | 0.54 | 4 | --- | 2.211 | 0.85 | 39% | --- | --- | 6% | ~5%~ | 0.16 | 0.88 | non-id |
| `k_IL2_deg` | 0.77 | --- | 0.58 | 0.0908 | --- | 0.08414 | 0.11 | 42% | --- | --- | 3% | ~5%~ | 0.29 | 0.81 | non-id |
| `k_CD8_pro` | 0.50 | --- | 0.39 | 1 | --- | 1.307 | 0.55 | 40% | --- | --- | 6% | ~5%~ | 0.41 | 0.79 | non-id |
| `IL6_50_iCAF` | 2.00 | --- | 1.95 | 0.015 | --- | 0.008789 | 0.25 | ~5%~ | --- | --- | 7% | ~5%~ | 0.2 | 0.82 | weak_pre, non-id |
| `k_GVAX_present` | 1.00 | --- | 0.76 | 14.4 | --- | 7.765 | 0.63 | 42% | --- | --- | 2% | ~5%~ | 0.15 | 0.80 | non-id |
| `k_APC_death` | 0.70 | --- | 0.28 | 0.15 | --- | 0.1703 | 0.17 | **84%** | --- | --- | 2% | ~4%~ | 0.38 | 0.83 | artifact, non-id |
| `k_TGFb_Msec` | 0.70 | --- | 0.74 | 2e-11 | --- | 2.064e-11 | 0.03 | _-11%_ | --- | --- | 3% | ~4%~ | 0.044 | 0.83 | weak_pre, non-id, miscal |
| `k_mAPC_death` | 0.50 | --- | 0.33 | 0.3 | --- | 0.65 | 1.54 | **56%** | --- | --- | 6% | ~4%~ | 0.36 | 0.78 | artifact, non-id |
| `phi_col_max` | 0.50 | --- | 0.31 | 0.5 | --- | 0.7303 | 0.77 | **62%** | --- | --- | 2% | ~4%~ | 0.52 | 0.80 | artifact, non-id |
| `ArgI_50_Treg` | 1.00 | --- | 1.03 | 0.36 | --- | 0.3519 | 0.06 | _-6%_ | --- | --- | 5% | ~4%~ | 0.13 | 0.84 | weak_pre, non-id |
| `k_IL6_deg` | 0.50 | --- | 0.44 | 16 | --- | 6.48 | 1.83 | 22% | --- | --- | 6% | ~4%~ | 0.0074 | 0.81 | non-id, miscal |
| `n_stiff` | 0.50 | --- | 0.31 | 1.8 | --- | 0.5754 | 2.28 | **61%** | --- | --- | 4% | ~4%~ | 0.93 | 0.83 | artifact, shift_pre, non-id |
| `k_APC_recruit0` | 1.00 | --- | 0.52 | 100 | --- | 83.03 | 0.18 | **73%** | --- | --- | 4% | ~4%~ | 0.1 | 0.85 | artifact, non-id |
| `k_P1_deg` | 0.50 | --- | 0.48 | 17.28 | --- | 17.22 | 0.02 | ~8%~ | --- | --- | 1% | ~4%~ | 0.51 | 0.84 | weak_pre, non-id |
| `VEGF_50` | 0.70 | --- | 0.50 | 2410 | --- | 1914 | 0.35 | 49% | --- | --- | 7% | ~4%~ | 0.17 | 0.86 | non-id |
| `k_Treg_pro` | 0.70 | --- | 0.69 | 0.05 | --- | 0.05024 | 0.03 | ~3%~ | --- | --- | 5% | ~4%~ | 0.54 | 0.85 | weak_pre, non-id |
| `k_vas_myCAF_sec` | 1.00 | --- | 0.51 | 0.002 | --- | 0.005062 | 0.92 | **74%** | --- | --- | 3% | ~4%~ | 0.72 | 0.80 | artifact, non-id |
| `TGFb_50_Th2Treg` | 0.70 | --- | 0.86 | 0.07 | --- | 0.1031 | 0.57 | _-51%_ | --- | --- | 6% | ~4%~ | 0.61 | 0.83 | weak_pre, non-id |
| `Emax_XCL1` | 0.70 | --- | 0.73 | 3 | --- | 3.191 | 0.07 | _-8%_ | --- | --- | 4% | ~4%~ | 0.4 | 0.84 | weak_pre, non-id |
| `k_pex_diff` | 0.75 | --- | 0.81 | 0.1 | --- | 0.1006 | 0.01 | _-16%_ | --- | --- | 2% | ~4%~ | 0.32 | 0.84 | weak_pre, non-id |
| `k_IFNg_deg` | 0.50 | --- | 0.55 | 7.68 | --- | 6.987 | 0.21 | _-19%_ | --- | --- | 1% | ~3%~ | 0.98 | 0.80 | weak_pre, non-id |
| `k_APC_mat_cDC1` | 0.70 | --- | 0.46 | 2 | --- | 3.211 | 0.69 | **57%** | --- | --- | 2% | ~3%~ | 0.34 | 0.79 | artifact, non-id |
| `NK_P_steady` | 1.00 | --- | 1.02 | 5e+06 | --- | 4.744e+06 | 0.02 | _-3%_ | --- | --- | 1% | ~3%~ | 0.43 | 0.82 | weak_pre, non-id |
| `k_IL2_sec` | 1.00 | --- | 0.59 | 1e-11 | --- | 2.779e-11 | 1.02 | **66%** | --- | --- | 5% | ~3%~ | 0.69 | 0.82 | artifact, non-id |
| `TGFb_50_Th_exh` | 1.00 | --- | 0.93 | 0.14 | --- | 0.1597 | 0.15 | ~14%~ | --- | --- | 2% | ~3%~ | 0.018 | 0.81 | non-id, miscal |
| `IL10_50_NK` | 2.00 | --- | 1.64 | 0.05 | --- | 0.03229 | 0.23 | 33% | --- | --- | 3% | ~3%~ | 1 | 0.79 | non-id |
| `k_Treg_act` | 1.00 | --- | 0.96 | 5 | --- | 4.77 | 0.04 | ~9%~ | --- | --- | 3% | ~3%~ | 0.5 | 0.84 | weak_pre, non-id |
| `n_CD8_clones` | 1.00 | --- | 0.25 | 30 | --- | 11.2 | 0.98 | **94%** | --- | --- | -0% | ~3%~ | 0.77 | 0.82 | artifact, non-id |
| `k_iCAF_death` | 0.70 | --- | 0.64 | 0.05 | --- | 0.04848 | 0.02 | ~16%~ | --- | --- | 6% | ~3%~ | 0.053 | 0.82 | non-id |
| `K_M1_phago` | 1.00 | --- | 0.77 | 2 | --- | 1.576 | 0.24 | 41% | --- | --- | 3% | ~3%~ | 0.51 | 0.85 | non-id |
| `k_Treg_CD8_exh` | 1.00 | --- | 0.88 | 0.1 | --- | 0.0939 | 0.06 | 22% | --- | --- | 4% | ~3%~ | 0.57 | 0.80 | non-id |
| `n_pore` | 0.50 | --- | 0.19 | 4 | --- | 3.612 | 0.22 | **86%** | --- | --- | 1% | ~2%~ | 0.89 | 0.81 | artifact, non-id |
| `IL10_50_APC` | 1.20 | --- | 0.40 | 8 | --- | 215.2 | 2.74 | **89%** | --- | --- | -1% | ~2%~ | 0.5 | 0.77 | artifact, shift_pre, non-id |
| `k_Cy_Treg_deplete` | 1.00 | --- | 1.12 | 0.15 | --- | 0.1754 | 0.15 | _-26%_ | --- | --- | 3% | ~2%~ | 0.11 | 0.83 | weak_pre, non-id |
| `k_NO_sec` | 0.70 | --- | 0.66 | 4.8e-07 | --- | 4.61e-07 | 0.06 | ~12%~ | --- | --- | 0% | ~2%~ | 0.043 | 0.81 | non-id, miscal |
| `IL6_50_MDSC` | 0.70 | --- | 0.74 | 0.015 | --- | 0.015 | 0.04 | _-12%_ | --- | --- | 2% | ~2%~ | 0.77 | 0.80 | weak_pre, non-id |
| `IL10_50_Treg` | 2.00 | --- | 0.83 | 8 | --- | 240.5 | 1.72 | **83%** | --- | --- | 4% | ~2%~ | 0.92 | 0.81 | artifact, non-id |
| `n_IL1` | 0.50 | --- | 0.66 | 1 | --- | 0.6501 | 0.83 | _-76%_ | --- | --- | 4% | ~2%~ | 0.48 | 0.83 | weak_pre, non-id |
| `IL2_50` | 0.50 | --- | 0.29 | 0.32 | --- | 0.304 | 0.11 | **67%** | --- | --- | 3% | ~2%~ | 0.23 | 0.79 | artifact, non-id |
| `IL6_50_M2` | 0.70 | --- | 0.76 | 0.015 | --- | 0.0177 | 0.25 | _-17%_ | --- | --- | 4% | ~2%~ | 0.49 | 0.84 | weak_pre, non-id |
| `Q_nCD8_thym` | 1.00 | --- | 1.01 | 3e+06 | --- | 3.355e+06 | 0.11 | _-2%_ | --- | --- | 3% | ~2%~ | 0.91 | 0.85 | weak_pre, non-id |
| `k_APC_mig_ID_LN` | 1.00 | --- | 0.83 | 0.7 | --- | 4.165 | 1.78 | 32% | --- | --- | -1% | ~2%~ | 0.43 | 0.77 | non-id |
| `TGFb_baseline` | 0.70 | --- | 0.66 | 0.016 | --- | 0.01721 | 0.10 | ~12%~ | --- | --- | 0% | ~2%~ | 0.61 | 0.79 | non-id |
| `K_APC_mig` | 1.00 | --- | 1.49 | 1e+05 | --- | 5.78e+04 | 0.55 | _-123%_ | --- | --- | -1% | ~2%~ | 0.63 | 0.80 | weak_pre, non-id |
| `k_col_deg` | 1.20 | --- | 0.50 | 0.007 | --- | 0.004392 | 0.39 | **83%** | --- | --- | 0% | ~1%~ | 0.063 | 0.82 | artifact, non-id |
| `k_CXCL13_deg` | 0.50 | --- | 0.41 | 10 | --- | 15.44 | 0.89 | 32% | --- | --- | 0% | ~1%~ | 0.49 | 0.80 | non-id |
| `vol_iCAFcell` | 0.30 | --- | 0.29 | 2000 | --- | 1918 | 0.12 | ~8%~ | --- | --- | -3% | ~0%~ | 0.047 | 0.80 | weak_pre, non-id, miscal |
| `k_XCL1_deg` | 1.00 | --- | 1.05 | 10 | --- | 10.9 | 0.06 | _-11%_ | --- | --- | -2% | ~0%~ | 0.55 | 0.81 | weak_pre, non-id |
| `k_CXCL13_sec` | 1.00 | --- | 0.57 | 1e-06 | --- | 2.119e-09 | 6.16 | **67%** | --- | --- | -1% | ~0%~ | 0.73 | 0.82 | artifact, shift_pre, non-id |
| `k_T_activation_per_APC` | 1.50 | --- | 0.75 | 0.00032 | --- | 0.0003226 | 0.01 | **75%** | --- | --- | 2% | ~0%~ | 0.064 | 0.83 | artifact, non-id |
| `k_IL6_sec_TAM` | 1.00 | --- | 1.01 | 1e-11 | --- | 1.07e-11 | 0.01 | _-3%_ | --- | --- | -0% | ~0%~ | 0.68 | 0.83 | weak_pre, non-id |
| `k_CXCL12_sec_iCAF` | 1.20 | --- | 0.56 | 1e-10 | --- | 2.376e-10 | 0.71 | **79%** | --- | --- | -1% | ~0%~ | 0.17 | 0.80 | artifact, non-id |
| `k_CXCL13_ff` | 1.00 | --- | 0.72 | 1e-07 | --- | 3.438e-10 | 5.69 | 48% | --- | --- | 2% | ~0%~ | 0.25 | 0.86 | shift_pre, non-id |
| `k_CXCL12_deg` | 0.50 | --- | 0.51 | 2 | --- | 1.633 | 0.43 | _-5%_ | --- | --- | 1% | _-0%_ | 0.5 | 0.80 | weak_pre, non-id |
| `IL12_50` | 0.70 | --- | 0.69 | 15 | --- | 14.15 | 0.09 | ~2%~ | --- | --- | -1% | _-0%_ | 0.55 | 0.82 | weak_pre, non-id |
| `EC50_P1_mature` | 1.00 | --- | 0.95 | 0.1 | --- | 0.07591 | 0.28 | ~11%~ | --- | --- | -1% | _-0%_ | 0.73 | 0.80 | non-id |
| `rho_Th_max` | 0.70 | --- | 0.74 | 5e+06 | --- | 7.366e+06 | 0.56 | _-11%_ | --- | --- | 4% | _-1%_ | 0.0065 | 0.85 | weak_pre, non-id, miscal |
| `k_qpsc_death` | 0.50 | --- | 0.47 | 0.005 | --- | 0.004458 | 0.20 | ~12%~ | --- | --- | -0% | _-1%_ | 0.62 | 0.88 | non-id |
| `k_GMCSF_deg` | 0.50 | --- | 0.38 | 5 | --- | 5.528 | 0.19 | 43% | --- | --- | -4% | _-1%_ | 0.34 | 0.83 | non-id |
| `HMGB1_50_ID` | 1.00 | --- | 0.96 | 1e+07 | --- | 1.078e+07 | 0.07 | ~7%~ | --- | --- | -1% | _-1%_ | 0.87 | 0.79 | weak_pre, non-id |
| `k_apCAF_Treg` | 1.00 | --- | 1.01 | 0.03 | --- | 0.03036 | 0.02 | _-2%_ | --- | --- | 3% | _-1%_ | 0.8 | 0.82 | weak_pre, non-id |
| `IL10_50_M2` | 0.70 | --- | 0.48 | 8 | --- | 7.446 | 0.10 | **54%** | --- | --- | 1% | _-1%_ | 0.96 | 0.80 | artifact, non-id |
| `k_C_CD8_exh` | 1.00 | --- | 0.49 | 0.1 | --- | 0.02615 | 1.33 | **76%** | --- | --- | -1% | _-1%_ | 0.85 | 0.83 | artifact, non-id |
| `CXCL9_50_Trec` | 2.00 | --- | 1.97 | 1 | --- | 0.9746 | 0.02 | ~3%~ | --- | --- | -2% | _-1%_ | 0.72 | 0.77 | weak_pre, non-id |
| `IL12_50_NK` | 1.00 | --- | 0.69 | 0.002 | --- | 0.001695 | 0.16 | **53%** | --- | --- | -0% | _-1%_ | 0.88 | 0.84 | artifact, non-id |
| `K_apCAF_Treg` | 1.00 | --- | 1.02 | 1e+08 | --- | 7.377e+07 | 0.28 | _-4%_ | --- | --- | -2% | _-1%_ | 0.94 | 0.82 | weak_pre, non-id |
| `k_cDC1_Ag_transfer` | 1.00 | --- | 0.88 | 1e-07 | --- | 5.159e-07 | 1.62 | 23% | --- | --- | 2% | _-1%_ | 0.21 | 0.82 | non-id |
| `K_C2_recruit` | 1.00 | --- | 1.00 | 2.02e+07 | --- | 1.933e+07 | 0.03 | _-1%_ | --- | --- | -5% | _-2%_ | 0.12 | 0.81 | weak_pre, non-id |
| `TGFb_50_col_sec` | 0.70 | --- | 0.73 | 0.07 | --- | 0.08259 | 0.23 | _-8%_ | --- | --- | -1% | _-2%_ | 0.54 | 0.82 | weak_pre, non-id |
| `K_C_exh` | 1.00 | --- | 1.18 | 1e+08 | --- | 1.076e+08 | 0.07 | _-40%_ | --- | --- | -3% | _-2%_ | 0.42 | 0.79 | weak_pre, non-id |
| `k_CXCL12_sec_cancer` | 1.20 | --- | 0.55 | 5e-11 | --- | 8.102e-11 | 0.40 | **79%** | --- | --- | -0% | _-2%_ | 0.21 | 0.79 | artifact, non-id |
| `rho_pex_max` | 1.50 | --- | 1.33 | 1e+07 | --- | 8.808e+06 | 0.08 | 21% | --- | --- | -6% | _-3%_ | 0.88 | 0.77 | non-id |
| `k_stroma_iCAF` | 0.30 | --- | 0.30 | 0.28 | --- | 0.2814 | 0.03 | _-3%_ | --- | --- | -2% | _-3%_ | 0.37 | 0.81 | weak_pre, non-id |
| `k_GVAX_clearance` | 1.00 | --- | 0.12 | 0.1 | --- | 0.3492 | 1.25 | **98%** | --- | --- | -6% | _-3%_ | 0.91 | 0.81 | artifact, non-id |
| `Emax_ArgI_Treg` | 1.00 | --- | 0.93 | 0.75 | --- | 0.6775 | 0.08 | ~13%~ | --- | --- | -2% | _-3%_ | 0.57 | 0.78 | non-id |
| `k_Cy_eff_decay` | 0.70 | --- | 0.61 | 0.05 | --- | 0.06294 | 0.31 | 23% | --- | --- | 1% | _-3%_ | 0.65 | 0.85 | non-id |
| `Cy_50_Treg` | 0.70 | --- | 0.73 | 50 | --- | 49.53 | 0.00 | _-9%_ | --- | --- | -0% | _-3%_ | 0.33 | 0.84 | weak_pre, non-id |
| `q_Treg_P_in` | 0.50 | --- | 0.38 | 0.25 | --- | 0.282 | 0.24 | 41% | --- | --- | -6% | _-3%_ | 0.38 | 0.82 | non-id |
| `k_XCL1_NK` | 2.00 | --- | 2.19 | 5e-13 | --- | 4.725e-13 | 0.01 | _-20%_ | --- | --- | -4% | _-4%_ | 0.88 | 0.79 | weak_pre, non-id |
| `k_PSC_to_apCAF` | 1.00 | --- | 0.01 | 0.05 | --- | 0.0488 | 0.02 | **100%** | --- | --- | -3% | _-4%_ | 0.93 | 0.83 | artifact, non-id |
| `K_initial` | 0.70 | --- | 0.70 | 1.03e+04 | --- | 1.109e+04 | 0.10 | ~1%~ | --- | --- | -2% | _-4%_ | 0.36 | 0.78 | weak_pre, non-id |
| `k_CXCL9_deg` | 1.00 | --- | 1.01 | 10 | --- | 8.817 | 0.14 | _-1%_ | --- | --- | -4% | _-5%_ | 0.75 | 0.81 | weak_pre, non-id |
| `f_epitope_spread` | 0.50 | --- | 0.51 | 4 | --- | 4.496 | 0.26 | _-5%_ | --- | --- | --- | --- | --- | --- | weak_pre |
| `q_Treg_T_in` | 0.70 | --- | 0.54 | 5.8e-05 | --- | 7.789e-05 | 0.44 | 40% | --- | --- | -3% | _-5%_ | 0.2 | 0.82 | non-id |
| `TGFb_50_CAF_act` | 0.70 | --- | 0.90 | 0.07 | --- | 0.01871 | 1.89 | _-66%_ | --- | --- | -2% | _-5%_ | 0.58 | 0.78 | weak_pre, non-id |
| `k_IL12_sec` | 0.70 | --- | 0.46 | 8.5e-12 | --- | 7.27e-11 | 3.07 | **57%** | --- | --- | -5% | _-5%_ | 0.59 | 0.79 | artifact, shift_pre, non-id |
| `k_IL1_deg` | 0.50 | --- | 0.46 | 6.93 | --- | 2.5 | 2.01 | ~17%~ | --- | --- | -6% | _-5%_ | 0.94 | 0.80 | shift_pre, non-id |
| `k_Th_reflux` | 1.00 | --- | 1.03 | 0.01 | --- | 0.009709 | 0.04 | _-6%_ | --- | --- | -5% | _-5%_ | 0.099 | 0.80 | weak_pre, non-id |
| `q_NK_P_in` | 1.50 | --- | 1.32 | 0.05 | --- | 0.05343 | 0.04 | 22% | --- | --- | -5% | _-6%_ | 0.37 | 0.79 | non-id |
| `f_nTreg` | 0.50 | --- | 0.46 | 0.25 | --- | 0.2352 | 0.12 | ~16%~ | --- | --- | -5% | _-7%_ | 0.5 | 0.80 | non-id |
| `k_Th_basal_exh` | 1.00 | --- | 0.69 | 0.05 | --- | 0.01842 | 1.01 | **52%** | --- | --- | -3% | _-7%_ | 0.22 | 0.80 | artifact, non-id |
| `k_IL12_Msec` | 0.70 | --- | 0.71 | 5e-13 | --- | 5.049e-13 | 0.02 | _-2%_ | --- | --- | -6% | _-7%_ | 0.48 | 0.81 | weak_pre, non-id |
| `k_GMCSF_prod` | 1.00 | --- | 0.63 | 1e-08 | --- | 1.102e-08 | 0.10 | **60%** | --- | --- | -5% | _-7%_ | 0.19 | 0.81 | artifact, non-id |
| `y_Ag_per_cell` | 1.50 | --- | 0.43 | 1e-09 | --- | 5.011e-10 | 0.46 | **92%** | --- | --- | -7% | _-8%_ | 0.89 | 0.81 | artifact, non-id |
| `k_TLA_form` | 0.50 | --- | 0.46 | 0.5 | --- | 0.5013 | 0.01 | ~17%~ | --- | --- | -5% | _-10%_ | 0.34 | 0.78 | non-id |
| `k_PSC_to_iCAF` | 1.00 | --- | 2.01 | 0.2 | --- | 0.0001956 | 6.97 | _-305%_ | --- | --- | -5% | _-11%_ | 0.53 | 0.79 | weak_pre, shift_pre, non-id |
| `k_PSC_to_myCAF` | 1.00 | --- | 0.20 | 0.2 | --- | 0.1881 | 0.06 | **96%** | --- | --- | -4% | _-12%_ | 0.27 | 0.79 | artifact, non-id |

> **pre** = `pdac_priors.csv` (pre-stage-1 baseline). **S1** = `submodel_priors.yaml` (post-stage-1; empty when the parameter has no stage-1 target). **z (pre/S1)** and **Contr (pre/S1)** are _local_ metrics at the observed data: `|μ_post − μ_ref|/σ_ref` and `1 − (σ_post/σ_ref)²` on posterior samples at x_obs. **Contr global** = mean contraction across `theta_test` ~ prior (from `local_calibration.csv`, fallback `z_score_contraction.csv` median) — identifiability under the prior. **Contr local-shell** = mean contraction across `theta_test_local` (shell near x_obs) from `local_calibration.csv` — identifiability in the neighborhood of the observation. **KS p local** = p-value of KS test on posterior z-scores in the shell around x_obs (`ks_pval_local`) — calibration check; low p ⇒ posterior ranks deviate from uniform, flagged `miscal`. **z̄ SBC** = mean |z-score| over `theta_test ~ prior` (`z_score_abs_mean`) — global bias; values >1 flagged `biased` (posterior mean systematically offset from truth). **`artifact`** flag = single-point posterior at x_obs looks tight (`Contr (pre) ≥ 50%`) but fails to hold up under shell averaging (`Contr local-shell < 20%`) — the concentration is a flow artifact, not genuine identification.

---

## Appendix: Cross-model parameter comparison

Values used for the same parameter across QSPIO cancer models (TNBC, CRC, UM, NSCLC, HCC, PDAC). Parameters where our PDAC value differs substantially from other models may warrant validation.

| Parameter | Ref name | TNBC | CRC | UM | NSCLC | HCC | PDAC (ref) | PDAC (current) | Unit |
|-----------|----------|------|-----|-----|-------|-----|------------|:--------------:|------|
| `E_50_Texh` | `ECM_50_T_exh` | --- | --- | --- | --- | 1000000 | --- | **3.256** | nanomolarity |
| `N_IL2_CD4` |  | 7 - 10 | 8 | 8 | 5 - 11 | 8 | 7 - 10 | **8.172** | dimensionless |
| `N_IL2_CD8` |  | 10 - 12 | 11 | 11 | 9 - 13 | 8 | 10 - 12 | **5.915** | dimensionless |
| `TGFb_baseline` | `TGFbase` | 0.016 | 0.02 | 0.016 | 0.016 | 0.016 | 0.016 | 0.016 | nanomolarity |
| `Ve_T` |  | 0.37 | 0.37 | 0.37 | 0.75 | 1 | 0.017-0.529 | **0.3624** | dimensionless |
| `initial_tumour_diameter` |  | 2.5 | 2 | 1.1 | 2.64 | 5 | 1.43-3.03 9 | 3.2 | centimeter |
| `k_ArgI_sec` |  | 0.014 | 0.014 | 0.014 | 0.014 | 0.014 | 0.014 | 1.1e-10 | (mU*microliter)/cell/day |
| `k_C1_growth` |  | 0.0075 (Gompertzia | 0.005 (Logistic) | 0.002 (Logistic) | 0.013 | 0.012 | 0.0066 3 | **0.00721** | 1/day |
| `k_CAF_const` | `k_fib_const` | --- | --- | --- | --- | 2000000 | --- | **2.744e+05** | cell/milliliter |
| `k_CAF_encounter` | `k_fib_rec` | --- | --- | --- | --- | 1000000 | --- | **1.008e+06** | cell/(milliliter*day) |
| `k_CCL2_sec` |  | 1.7e-12 | 1.5e-12 | 1.7e-12 | 1.7e-12 | 1.7e-12 | 1.7e-12 | **1.275e-10** | nanomole/cell/day |
| `k_IFNg_Tsec` |  | 4e-13 | NA | NA | 4e-13 | 4e-13 | 4e-13 | **1.523e-12** | nanomole/cell/day |
| `k_IL10_sec` |  | 3e-12 | NA | 3e-12 | 3e-12 | 3e-12 | 3e-12 | **7.852e-12** | nanomole/cell/day |
| `k_IL12_Msec` |  | 5e-13 | NA | 5e-13 | 5e-13 | 5e-13 | 5e-13 | 5e-13 | nanomole/cell/day |
| `k_IL12_sec` |  | 8.5e-12 | NA | 8.5e-12 | 8.5e-12 | 8.5e-12 | 8.5e-12 | **7.337e-11** | nanomole/cell/day |
| `k_M1_pol` |  | 0.045 | NA | 0.001 | 0.02 | 0.02 | 0.05 18 | **0.04609** | 1/day |
| `k_MDSC_rec` | `k_MDSC_mig` | 11000 | 1.2 (1/day) | 11000 | 2000 | 25000 | 21000 11 | **9.848e+04** | cell/(milliliter*day) |
| `k_Mac_rec` | `k_Mac_mig` | 170000 | NA | 170000 | 200000 | 170000 | 175000 17 | **8.473e+05** | cell/(milliliter*day) |
| `k_NO_sec` |  | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | nanomole/cell/day |
| `k_TGFb_Msec` |  | 2e-11 | NA | 2e-11 | 2e-11 | 2e-11 | 2e-11 | 2e-11 | nanomole/cell/day |
| `k_TGFb_Tsec` |  | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | **1.147e-11** | nanomole/cell/day |
| `k_Th_to_Treg` | `k_Th_Treg` | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | **0.02601** | 1/day |
| `k_col_deg` | `k_ECM_deg` | --- | --- | --- | --- | 0.035 | --- | **0.00418** | 1/day |
| `k_col_myCAF_sec` | `k_ECM_CAF_sec` | --- | --- | --- | --- | 3.45e-06 | --- | **4.026e-08** | nanomole/cell/day |
| `k_myCAF_death` | `k_CAF_death` | --- | --- | --- | --- | 0.0165 | --- | **0.02721** | 1/day |
| `k_qpsc_death` | `k_fib_death` | --- | --- | --- | --- | 0.0165 | --- | 0.005 | 1/day |
| `k_vas_Msec` |  | 1.7e-05 | NA | 1.7e-05 | 1.7e-05 | 1.7e-05 | 1.7e-05 | 0.05 | picogram/cell/day |
| `n_CD4_clones` | `n_T1_clones` | 63 | 63 | 17 | 92 | 100 | 21-208 16 | **35.29** | dimensionless |
| `n_CD8_clones` | `n_T0_clones` | 63 | 63 | 17 | 100 | 100 | 63 9 | **11.06** | dimensionless |
| `q_Treg_T_in` | `q_T1_T_in` | 5.8e-05 | 5.8e-05 | 0.000145 | 0.000145 | 0.0005973 | 0.0001305 | **8.563e-05** | 1/(centimeter^3*minute) |
| `vol_myCAFcell` | `vol_CAFcell` | --- | --- | --- | --- | 1600 | --- | 3500 | micrometer^3/cell |
| `vol_qPSCcell` | `vol_Fibcell` | --- | --- | --- | --- | 1600 | --- | 1500 | micrometer^3/cell |

> **Bold** PDAC (current) values are posterior medians from submodel inference; plain values are prior medians.

### Fixed / derived parameters

Cancer-type-specific parameters not varied in SBI (constants, PK params, or derived quantities).

| Parameter | TNBC | CRC | UM | NSCLC | HCC | PDAC (ref) | Unit |
|-----------|------|-----|-----|-------|-----|------------|------|
| `APC_PDL1_base` | 5e4 - 2.7e5 | 270000 | 180000 | 5e4 - 2.7e5 | --- | 0-10e4 15 | molecule |
| `A_cell` | 907.9202768874502 | 907.9202768874502 | 907.9202768874502 | 897.2702777917808 | 500 | 572.555 | micrometer^2 |
| `C1_CD80_total` | 80000 | NA | 80000 | 80000 | 80000 | 80000 | molecule |
| `C1_CD86_total` | 860000 | NA | 860000 | 860000 | 860000 | 860000 | molecule |
| `C_CD47` | 100 - 700 | NA | 500 | 50 - 150 | 400 | 147-665 20 | molecule/micrometer^2 |
| `C_max` | 27000 (Gompertzian | NA | NA | 150000000000 | 250000000000 | 1e10 13 | cell |
| `ECM_50_T_mot` | --- | --- | --- | --- | 500000 | --- | nanomolarity |
| `ECM_MW` | --- | --- | --- | --- | 300000 | --- | gram/mole |
| `ECM_base` | --- | --- | --- | --- | 200000 | --- | nanomolarity |
| `ECM_density` | --- | --- | --- | --- | 1.2 | --- | gram/milliliter |
| `ECM_level` | --- | --- | --- | --- | 200000 | --- | nanomolarity |
| `ECM_max` | --- | --- | --- | --- | 5000000 | --- | nanomolarity |
| `M_PD1_total` | 1.5e3 - 6.2e4 | NA | 12500 | 1.5e3 - 6.2e4 | 1.5e3 - 6.2e4 | 1.5e3 - 6.2e4 | molecule |
| `PDL1_C1_baseline` | 5e4 - 2.7e5 | 180000 | 180000 | 5e4 - 2.7e5 | 5e4 - 2.7e5 | 5e4 - 2.7e5 | molecule |
| `T_CD28_total` | 184000 | 184000 | 184000 | 184000 | 184000 | 184000 | molecule |
| `T_CTLA4_syn` | 8000 | 8000 | 8000 | 8000 | 8000 | 8000 | molecule |
| `T_PD1_total` | 1.2e4 - 6.2e4 | 62000 | 62000 | 1.2e4 - 6.2e4 | 1.2e4 - 6.2e4 | 0-400 19 | molecule |
| `T_PDL1_total` | 79980 | 186000 | 186000 | 79980 | 79980 | 79980 | molecule |
| `V_LN` | 1112.647398 | 1112.647398 | 1112.647398 | 1374.4467859455344 | 50000 | 916.2979-1357.58 6 | millimeter^3 |
| `gamma_T_TCE` | NA | 0.522 | 0.522 | --- | --- | --- | dimensionless |
| `gamma_T_aCTLA4` | 0.522 | NA | NA | 0.2 | 0.718 | 0.446-0.918 | dimensionless |
| `gamma_T_aPD1` | 0.522 | NA | NA | 0.2 | 0.718 | 0.446-0.918 | dimensionless |
| `gamma_T_aPDL1` | 0.522 | 0.522 | NA | 0.2 | 0.718 | 0.446-0.918 | dimensionless |
| `k_ECM_fib_sec` | --- | --- | --- | --- | 1.15e-06 | --- | nanomole/cell/day |
| `k_IFNg_Thsec` | 80.29521142666667 | 4E-13 (nanomole/ce | 5E-13 (nanomole/ce | 80.29521142666667 | 80.29521142666667 | 80.29521142666667 | 1/day |
| `k_P0_d1` | 1e-07 | 1e-07 | 1e-07 | 1e-07 | --- | 1e-07 | molarity |
| `k_P1_d1` | 27 | 10 | 10 | 40 | 40 | 100 8 | nanomolarity |
| `k_caf_tran` | --- | --- | --- | --- | 0.2 | --- | 1/day |
| `k_in_PDL1` | 1 | 1 | 1 | 1 | 1 | 1 | 1/day |
| `k_out_PDL1` | 50000 | 50000 | 50000 | 50000 | 50000 | 50000 | molecule/day |
| `q_CD8_T_in` | 5.8e-05 | 5.8e-05 | 0.000145 | 0.000145 | 0.00069 | 2.5-6.5% 14 | 1/(centimeter^3*minute) |
| `q_P_TCE` | NA | fitted | fitted | --- | --- | --- | liter/second |
| `q_P_aCTLA4` | fitted | NA | NA | --- | 1.74e-7 | --- | liter/second |
| `q_P_aPD1` | fitted | NA | NA | --- | 0.000000173655 | --- | liter/second |
| `q_P_aPDL1` | fitted | fitted | NA | --- | 0.000000173655 | --- | liter/second |
| `q_T_TCE` | NA | 8.52e-06 | 0.001 | --- | --- | --- | 1/second |
| `q_T_aCTLA4` | assumed to be cons | NA | NA | --- | 8.52e-6 | --- | milliliter/second |
| `q_T_aPD1` | assumed to be cons | NA | NA | --- | 8.52e-06 | --- | milliliter/second |
| `q_T_aPDL1` | assumed to be cons | 8.52e-05 | NA | --- | 8.52e-06 | --- | milliliter/second |
| `r_PDL2APC` | 0.07 | 0.07 | 0.07 | 0.07 | 0.025 | 0.07 | dimensionless |
| `r_PDL2C1` | 0.07 | 0.07 | 0.07 | 0.07 | 0.07 | 0.07 | dimensionless |
| `vol_cell` | 2572.4407845144424 | 2572.4407845144424 | 2572.4407845144424 | 2527.3112824468485 | 2325 | 2642.08 | micrometer^3/cell |
