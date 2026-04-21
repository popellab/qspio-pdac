---
format:
  html:
    theme:
      light: flatly
      dark: darkly
---

# Parameter Coverage Audit

**[===========---------] 117/217 parameters covered (54%)**

---

## What should I extract next?

Ranked by impact (sigma × PRCC × effective-coverage). **#obs** = count of observables where this param is PRCC-significant (informs where to look for constraining data). **S1 eff** = how much submodel inference actually contracted the posterior from the prior; low values mean the existing target is ineffective and the param re-enters the priority list.

### New target — literature extraction

| # | Parameter | Type | Sigma | PRCC | #obs | Targets | Score | Models |
|--:|-----------|------|------:|-----:|----:|:-------:|------:|-------:|
| 1 | `q_nTreg_P_out` | trafficking | 1.20 | #120 | 4 | --- | 0.46 | --- |
| 2 | `k_APC_mat_cDC2` | rate | 0.69 (S2) | #70 | 2 | --- | 0.45 | --- |
| 3 | `K_C_exh` | rate | 0.97 (S2) | #106 | 6 | --- | 0.44 | --- |
| 4 | `k_Treg_act` | activation | 1.00 | #109 | 5 | --- | 0.44 | --- |
| 5 | `k_P1_up_apCAF` | rate | 1.00 | #111 | 5 | --- | 0.43 | --- |
| 6 | `P1_50_apCAF` | EC50 | 1.19 (S2) | #125 | 7 | --- | 0.43 | --- |
| 7 | `k_Cy_Treg_deplete` | rate | 1.00 | #116 | 3 | --- | 0.41 | --- |
| 8 | `N_IL2_CD4` | count | 0.50 | #38 | 8 | --- | 0.40 | 6/6 |
| 9 | `k_Th_to_Treg` | rate | 0.69 (S2) | #88 | 6 | --- | 0.38 | 6/6 |
| 10 | `K_apCAF_Treg` | rate | 1.20 | #134 | 2 | --- | 0.38 | --- |
| 11 | `d_crit_APC` | biophysical | 0.41 (S2) | #15 | 15 | --- | 0.38 | --- |
| 12 | `k_CD4_death` | death | 0.42 (S2) | #25 | 10 | --- | 0.37 | --- |
| 13 | `PDL1_C1_baseline` | rate | 1.00 | #124 | 3 | --- | 0.37 | 6/6 |
| 14 | `k_PDL1_HIF` | rate | 0.70 | #94 | 7 | --- | 0.36 | --- |
| 15 | `TGFb_baseline` | rate | 0.70 | #95 | 6 | --- | 0.36 | 6/6 |
| 16 | `N_div_costim` | count | 0.48 (S2) | #50 | 15 | --- | 0.36 | --- |
| 17 | `k_Th_act` | activation | 0.69 (S2) | #99 | 5 | --- | 0.34 | --- |
| 18 | `q_NK_P_in` | trafficking | 1.00 | #132 | --- | --- | 0.32 | --- |
| 19 | `N_div_base` | count | 0.50 | #71 | 14 | --- | 0.32 | --- |
| 20 | `y_Ag_per_cell` | rate | 1.00 | #135 | 2 | --- | 0.31 | --- |
| | *...80 more* | | | | | |

### Improve existing — ineffective target (S1 eff < 30%)

These params have at least one submodel target, but stage-1 inference barely moved the posterior. Likely causes: target is wrong, forward-model code is wrong, or the prior needs widening. Extract new data, re-audit existing target, or widen the prior — not the same action as the *new target* list above.

| # | Parameter | Type | Sigma | PRCC | #obs | Targets | S1 eff | Score | Models |
|--:|-----------|------|------:|-----:|----:|:-------:|-----:|------:|-------:|
| 1 | `k_CAF_encounter` | rate | 0.95 (S2) | #78 | 13 | 1 | 0% | 0.57 | 1/6 |
| 2 | `k_CD8_exh_death` | death | 0.77 (S2) | #53 | 6 | 1 | 0% | 0.56 | --- |
| 3 | `ArgI_50_Treg` | EC50 | 1.00 (S2) | #86 | 7 | 1 | 0% | 0.56 | --- |
| 4 | `k_cell_clear` | degradation | 0.52 (S2) | #9 | 16 | 1 | 0% | 0.50 | --- |
| 5 | `n_IL1` | count | 0.61 (S2) | #40 | 13 | 2 | 0% | 0.49 | --- |
| 6 | `k_myCAF_death` | death | 0.99 (S2) | #59 | 13 | 1 | 0% | 0.49 | 1/6 |
| 7 | `TGFb_50_IL1R1` | EC50 | 0.70 (S2) | #72 | 12 | 1 | 0% | 0.44 | --- |
| 8 | `TGFb_50_CAF_act` | EC50 | 0.69 (S2) | #81 | 8 | 4 | 0% | 0.40 | --- |
| 9 | `k_CD8_death` | death | 0.47 (S2) | #31 | 18 | 1 | 0% | 0.40 | --- |
| 10 | `rho_Th_max` | fraction | 0.69 (S2) | #84 | 8 | 1 | 0% | 0.40 | --- |
| 11 | `TGFb_50_APC` | EC50 | 0.65 (S2) | #41 | 12 | 1 | 0% | 0.36 | --- |
| 12 | `IL10_50_NK` | EC50 | 1.00 (S1) | #129 | 2 | 1 | 0% | 0.34 | --- |
| 13 | `IL12_50` | EC50 | 0.71 (S1) | #108 | 5 | 1 | 0% | 0.32 | --- |
| 14 | `TGFb_50` | EC50 | 0.71 (S2) | #90 | 6 | 1 | 0% | 0.27 | --- |
| 15 | `E_50_Texh` | EC50 | 0.71 (S2) | #122 | 4 | 2 | 0% | 0.27 | 1/6 |
| | *...30 more* | | | | | |

### Low-hanging fruit

EC50s → `direct_fit` (Hill curve from dose-response). Secretion rates → `batch_accumulation` (ELISA).

| Parameter | Type | Sigma | PRCC | Units |
|-----------|------|------:|-----:|-------|
| `IL1_50` | EC50 | 0.93 | #42 | nanomolarity |
| `ArgI_50_Treg` | EC50 | 1.00 | #86 | nanomolarity |
| `k_TGFb_sec_myCAF` | secretion | 0.87 | #18 | nanomolarity*liter/(cell*day) |
| `TGFb_50_IL1R1` | EC50 | 0.70 | #72 | nanomolarity |
| `P1_50_apCAF` | EC50 | 1.19 | #125 | molarity |
| `TGFb_50_CAF_act` | EC50 | 0.69 | #81 | nanomolarity |
| `k_col_myCAF_sec` | secretion | 0.65 | #4 | milligram/(cell*day) |
| `TGFb_50_APC` | EC50 | 0.65 | #41 | nanomolarity |
| `k_IL2_sec` | secretion | 0.66 | #30 | nanomole/cell/hour |
| `CXCL12_50_Texcl` | EC50 | 0.64 | #16 | nanomolarity |
| `IL10_50_NK` | EC50 | 1.00 | #129 | nanomolarity |
| `IL12_50` | EC50 | 0.71 | #108 | picomolarity |
| `k_lac_Csec` | secretion | 0.70 | #117 | micromole/cell/day |
| `DAMP_50` | EC50 | 1.00 | #141 | cell/day |
| `k_TGFb_Msec` | secretion | 0.70 | #118 | nanomole/cell/day |

### Parameter group gaps

Extracting one member constrains the whole group via partial pooling.

| Group | Coverage | Still needed |
|-------|:--------:|-------------|
| CAF_death_rates | 1/4 | `k_qpsc_death`, `k_iCAF_death`, `k_apCAF_death` |
| IL6_EC50s | 2/3 | `IL6_50_iCAF` |

*Remaining by type: **rate** 59 | **EC50** 43 | **secretion** 24 | **death** 16 | **degradation** 15 | **trafficking** 14 | **count** 12 | **fraction** 10 | **proliferation** 8 | **biophysical** 5 | **exhaustion** 4 | **activation** 3 | **polarization** 2 | **killing** 2*

---

## Are my existing targets working?

### Inference DAG

![Inference DAG](parameter_audit_report_files/inference_dag.svg)

### Weak targets

These have submodel targets but the data barely moved the prior. The target may be uninformative, or the translation sigma is too large.

| Parameter | Contraction | Targets |
|-----------|:-----------:|---------|
| `k_iCAF_death` | -440% |  |
| `k_apCAF_death` | -429% |  |
| `TGFb_50_CAF_act` | -348% | TGFb_50_CAF_act_bachem1992, caf_interconversion_biffi2019, k_psc_activation_myCAF_bachem1993, psc_activation_myCAF_biffi2019 |
| `k_qpsc_death` | -313% |  |
| `TGFb_50` | -153% | TGFb_50 |
| `TGFb_50_NK` | -88% | TGFb_50_NK |
| `k_CD8_death` | -60% | k_CD8_basal_exh |
| `TGFb_50_APC` | -59% | TGFb_50_APC_PDAC_deriv001 |
| `IL6_50_M2` | -46% | IL6_50_M2_fernando2014 |
| `IL6_50_MDSC` | -46% | IL6_50_MDSC |
| `IL6_50_iCAF` | -42% |  |
| `TGFb_50_IL1R1` | -30% | caf_interconversion_biffi2019 |
| `n_IL1` | -26% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023 |
| `k_myCAF_death` | -24% | k_myCAF_death_kisseleva2012 |
| `E_50_Texh` | -15% | E_50_Texh_IFNg_saitakis2017, E_50_Texh_TNFa_saitakis2017 |
| `k_CAF_encounter` | -6% | k_CAF_encounter |
| `rho_Th_max` | -3% | rho_Th_max_ihc_karakhanova2015 |
| `k_CD8_exh_death` | -3% | k_CD8_exh_death |
| `ArgI_50_Treg` | -3% | ArgI_50_Treg |
| `k_cell_clear` | -3% | k_cell_clear |
| `TGFb_50_Teff` | -3% | TGFb_50_Teff |
| `TGFb_50_col_sec` | -2% | TGFb_50_col_sec |
| `IL12_50` | -2% | IL12_50 |
| `IL10_50_NK` | -1% | IL10_50_NK |
| `IFNg_50_CXCL9` | -0% | ifng_50_cxcl9_antonelli2010 |
| `n_T_expansion_burst` | 1% | n_T_expansion_burst_Butz1998 |
| `k_MMP_M2` | 1% | k_MMP_M2 |
| `IL1_50` | 1% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023, IL1_50, caf_interconversion_biffi2019 |
| `k_CD8_basal_exh` | 3% | k_CD8_basal_exh |
| `k_stroma_support` | 4% | k_stroma_support |
| `k_iCAF_to_myCAF` | 4% | caf_interconversion_biffi2019, k_myCAF_to_iCAF |
| `k_APC_mature_ID` | 5% | k_APC_mature_ID_dc_maturation_kinetics |
| `E_50_fib` | 5% | E_50_fib_YAP_chang2025 |
| `k_CXCL12_deg` | 5% | k_CXCL12_sec_cancer, k_CXCL12_sec_iCAF_PDAC_deriv001, k_CXCL12_sec_iCAF_PDAC_deriv002 |
| `n_Texh` | 7% | E_50_Texh_IFNg_saitakis2017, E_50_Texh_TNFa_saitakis2017 |
| `n_stiff` | 8% | stiffness_collagen_power_law_rubiano2018 |
| `IL2_50_Treg` | 8% | k_IL2_cons |
| `k_apCAF_prolif` | 9% | k_apCAF_prolif |

> Joint MCMC had **25 divergences** — may indicate prior-model conflict.

### Posterior predictive coverage

**240/282** observables covered by 95% CI (85%)

![PPC Histograms](parameter_audit_report_files/ppc_coverage.png)

### Contraction summary

| Parameter | Prior Sigma | Post Sigma | Median | Contraction | n_eff | r_hat |
|-----------|:----------:|:---------:|-------:|:-----------:|------:|------:|
| `k_PSC_to_apCAF` | 1.00 | 0.02 | 0.05123 | **100%** | --- | --- |
| `k_PSC_to_myCAF` | 1.00 | 0.14 | 0.1118 | **98%** | --- | --- |
| `k_myCAF_prolif` | 1.00 | 0.21 | 0.7714 | **95%** | 4243 | 1.000 |
| `k_CCL5_sec_iCAF` | 1.20 | 0.27 | 5.579e-10 | **95%** | 4865 | 1.000 |
| `N_IL2_CD8` | 0.50 | 0.16 | 5.98 | **90%** | 2657 | 1.000 |
| `APC0_cDC2_T` | 0.70 | 0.24 | 5.539e+05 | **88%** | 1623 | 1.000 |
| `k_mAPC_death` | 1.20 | 0.42 | 1 | **88%** | 4910 | 1.001 |
| `k_APC_death` | 0.70 | 0.25 | 0.1913 | **87%** | --- | --- |
| `n_CD8_clones` | 0.70 | 0.25 | 14.22 | **87%** | 2771 | 1.001 |
| `k_vas_Csec` | 0.70 | 0.28 | 0.002171 | **84%** | 1532 | 1.000 |
| `k_col_deg` | 1.20 | 0.50 | 0.004225 | **83%** | 6929 | 1.000 |
| `k_Treg_death` | 1.20 | 0.54 | 0.05778 | **80%** | 4621 | 1.000 |
| `n_pore` | 0.50 | 0.22 | 3.476 | **80%** | 3471 | 1.000 |
| `k_stiff_CD8_exh` | 1.00 | 0.46 | 0.0526 | **79%** | 2844 | 1.000 |
| `k_CAF_const` | 1.00 | 0.46 | 2.712e+05 | **79%** | 4599 | 1.000 |
| `k_CXCL12_sec_iCAF` | 1.20 | 0.56 | 2.552e-10 | **78%** | 9460 | 1.000 |
| `d_crit_T` | 0.50 | 0.23 | 4.644 | **78%** | 2649 | 1.000 |
| `k_CXCL12_sec_cancer` | 1.20 | 0.57 | 8.577e-11 | **78%** | 8781 | 1.000 |
| `k_vas_myCAF_sec` | 1.00 | 0.49 | 0.006392 | **76%** | 4955 | 1.000 |
| `k_C_CD8_exh` | 1.00 | 0.50 | 0.02779 | **75%** | 1277 | 1.001 |
| `E_ref` | 0.50 | 0.26 | 0.9988 | **74%** | 7202 | 1.001 |
| `phi_col_ref` | 0.50 | 0.26 | 0.1377 | **73%** | 4969 | 1.000 |
| `VEGF_norm_50` | 1.00 | 0.53 | 2.609e+04 | **72%** | 2513 | 1.000 |
| `CXCL12_50_Texcl` | 1.20 | 0.64 | 6.183 | **71%** | 1652 | 1.002 |
| `k_col_myCAF_sec` | 1.20 | 0.65 | 1.187e-08 | **70%** | 4821 | 1.001 |
| `q_nCD8_P_out` | 1.20 | 0.66 | 10.78 | **70%** | 751 | 1.000 |
| `k_nTreg_death` | 1.20 | 0.67 | 0.001127 | **69%** | 3821 | 1.000 |
| `k_nCD8_death` | 1.20 | 0.67 | 0.001045 | **69%** | 3709 | 1.000 |
| `k_IL2_cons` | 1.50 | 0.84 | 2.999e-11 | **68%** | 4390 | 1.000 |
| `k_IL1_sec` | 1.00 | 0.56 | 4.396e-11 | **68%** | 3755 | 1.000 |
| `q_CD8_T_in` | 1.20 | 0.68 | 0.0003946 | **68%** | 6140 | 1.000 |
| `k_PSC_to_iCAF` | 1.00 | 0.57 | 0.02388 | **68%** | --- | --- |
| `k_TGFb_sec_myCAF` | 1.50 | 0.87 | 2.057e-08 | **66%** | 2576 | 1.001 |
| `k_iCAF_prolif` | 1.00 | 0.58 | 0.2384 | **66%** | 6238 | 1.000 |
| `rho_Treg_max` | 1.00 | 0.59 | 2.645e+07 | **65%** | 1477 | 1.000 |
| `k_IFNg_Tsec` | 0.70 | 0.42 | 4.527e-12 | **65%** | 2738 | 1.001 |
| `q_Treg_T_in` | 1.20 | 0.73 | 0.0001131 | **63%** | 2816 | 1.000 |
| `IL2_50` | 0.50 | 0.31 | 0.308 | **60%** | 2584 | 1.000 |
| `k_M1_phago` | 0.70 | 0.44 | 0.4691 | **60%** | 8165 | 1.000 |
| `CXCL9_50_Trec` | 0.70 | 0.44 | 1.245 | **60%** | 6879 | 1.000 |
| `k_M2_pol` | 1.00 | 0.64 | 0.2333 | **59%** | 7565 | 1.000 |
| `k_C1_growth` | 0.70 | 0.45 | 0.008104 | **58%** | 2687 | 1.001 |
| `k_IL10_sec` | 1.00 | 0.65 | 1.158e-11 | **58%** | 2469 | 1.000 |
| `k_APC_mig` | 1.20 | 0.79 | 1.311 | **57%** | 4906 | 1.000 |
| `d_pore_ref` | 0.50 | 0.33 | 4.045 | **57%** | 8427 | 1.000 |
| `phi_col_50_Kmax` | 0.70 | 0.46 | 1.578 | **57%** | 1100 | 1.000 |
| `k_TGFb_Tsec` | 0.70 | 0.46 | 1.168e-11 | **56%** | 1501 | 1.000 |
| `k_IL2_sec` | 1.00 | 0.66 | 2.283e-11 | **56%** | 2643 | 1.000 |
| `IFNg_50` | 1.00 | 0.69 | 1092 | **53%** | 2516 | 1.001 |
| `q_nCD8_LN_in` | 1.20 | 0.83 | 0.06868 | **52%** | 1447 | 1.000 |
| `EC50_GMCSF` | 1.10 | 0.76 | 0.00299 | **52%** | 2648 | 1.000 |
| `k_IL12_sec` | 0.70 | 0.49 | 7.439e-11 | **52%** | 1504 | 1.000 |
| `k_NK_kill` | 0.93 | 0.65 | 5.625 | **52%** | 2470 | 1.000 |
| `CD28_CD8X_50` | 1.00 | 0.70 | 160.4 | **51%** | 3519 | 1.000 |
| `k_Th_pro_tumor` | 0.80 | 0.56 | 0.1744 | **50%** | 1995 | 1.000 |
| `APC0_cDC1_T` | 0.70 | 0.50 | 5.052e+05 | 49% | 1490 | 1.000 |
| `k_Mac_death` | 0.70 | 0.52 | 0.007742 | 45% | 8865 | 1.000 |
| `IL10_50` | 0.70 | 0.52 | 7.218 | 44% | 2585 | 1.000 |
| `VEGF_50` | 0.70 | 0.52 | 2032 | 44% | 1459 | 1.001 |
| `k_APC_mat_cDC1` | 0.70 | 0.52 | 3.255 | 44% | 1509 | 1.000 |
| `f_col_basal` | 0.50 | 0.38 | 0.5943 | 43% | 5436 | 1.000 |
| `k_Mac_rec` | 0.70 | 0.53 | 9.238e+05 | 43% | 9129 | 1.000 |
| `k_Treg_pro_tumor` | 0.70 | 0.54 | 0.1342 | 41% | 2251 | 1.000 |
| `k_CCL2_sec` | 0.70 | 0.54 | 1.287e-10 | 40% | 1509 | 1.000 |
| `k_IL2_deg` | 0.77 | 0.60 | 0.0922 | 39% | 2760 | 1.001 |
| `k_C1_death` | 0.70 | 0.55 | 0.0052 | 38% | 4878 | 1.000 |
| `k_CD8_pro` | 0.50 | 0.40 | 1.137 | 37% | 5617 | 1.001 |
| `k_IL6_sec_iCAF` | 0.70 | 0.56 | 9.325e-11 | 36% | 6499 | 1.000 |
| `K_M1_phago` | 1.00 | 0.82 | 1.58 | 33% | 7971 | 1.000 |
| `k_vas_growth` | 1.00 | 0.82 | 0.1347 | 33% | 1289 | 1.003 |
| `f_IL6_iCAF` | 0.70 | 0.57 | 1.597 | 33% | 2772 | 1.002 |
| `f_stroma_max` | 0.70 | 0.58 | 2.417 | 31% | 1506 | 1.000 |
| `n_fib` | 0.70 | 0.59 | 0.4787 | 29% | 4318 | 1.001 |
| `k_IL6_deg` | 0.50 | 0.43 | 5.036 | 26% | 7868 | 1.000 |
| `k_MDSC_rec` | 0.70 | 0.61 | 9.865e+04 | 23% | 10274 | 1.000 |
| `k_MDSC_death` | 0.70 | 0.62 | 0.02469 | 21% | 8561 | 1.000 |
| `k_M1_pol` | 1.00 | 0.91 | 0.03409 | ~18%~ | 6800 | 1.001 |
| `n_CD4_clones` | 1.20 | 1.09 | 168.1 | ~17%~ | 1204 | 1.002 |
| `k_IL1_deg` | 0.50 | 0.46 | 2.679 | ~16%~ | 3755 | 1.000 |
| `k_Treg_CD8_exh` | 1.00 | 0.94 | 0.08717 | ~12%~ | 2278 | 1.000 |
| `k_T_activation_per_APC` | 1.00 | 0.94 | 0.0001241 | ~12%~ | 4498 | 1.000 |
| `k_myCAF_to_iCAF` | 0.70 | 0.66 | 0.04931 | ~11%~ | 4739 | 1.000 |
| `k_vas_decay` | 1.00 | 0.95 | 0.003947 | ~10%~ | 2163 | 1.000 |
| `k_apCAF_prolif` | 1.00 | 0.95 | 0.04724 | ~9%~ | --- | --- |
| `IL2_50_Treg` | 0.50 | 0.48 | 0.3415 | ~8%~ | 4974 | 1.000 |
| `n_stiff` | 0.50 | 0.48 | 1.54 | ~8%~ | 4592 | 1.001 |
| `n_Texh` | 0.70 | 0.67 | 0.4933 | ~7%~ | 5489 | 1.000 |
| `k_CXCL12_deg` | 0.50 | 0.49 | 1.705 | ~5%~ | 11667 | 1.000 |
| `E_50_fib` | 0.70 | 0.68 | 5.736 | ~5%~ | 5833 | 1.000 |
| `k_APC_mature_ID` | 0.85 | 0.83 | 2.808 | ~5%~ | 2289 | 1.001 |
| `k_iCAF_to_myCAF` | 1.00 | 0.98 | 0.09895 | ~4%~ | 5200 | 1.000 |
| `k_stroma_support` | 0.70 | 0.69 | 1.006 | ~4%~ | 2612 | 1.000 |
| `k_CD8_basal_exh` | 1.00 | 0.98 | 0.05061 | ~3%~ | 4895 | 1.000 |
| `IL1_50` | 1.00 | 0.99 | 0.01711 | ~1%~ | --- | --- |
| `k_MMP_M2` | 1.20 | 1.20 | 1.078e-08 | ~1%~ | 6008 | 1.000 |
| `n_T_expansion_burst` | 0.70 | 0.70 | 799.3 | ~1%~ | 6111 | 1.000 |
| `IFNg_50_CXCL9` | 0.70 | 0.70 | 0.000498 | _-0%_ | 7374 | 1.000 |
| `IL10_50_NK` | 1.00 | 1.00 | 0.01005 | _-1%_ | 3869 | 1.000 |
| `IL12_50` | 0.70 | 0.71 | 14.76 | _-2%_ | 3517 | 1.000 |
| `TGFb_50_col_sec` | 0.70 | 0.71 | 0.07258 | _-2%_ | 5384 | 1.000 |
| `TGFb_50_Teff` | 0.70 | 0.71 | 0.04533 | _-3%_ | 6617 | 1.000 |
| `k_cell_clear` | 1.00 | 1.01 | 0.1034 | _-3%_ | 1337 | 1.000 |
| `ArgI_50_Treg` | 1.00 | 1.02 | 0.3537 | _-3%_ | 2872 | 1.000 |
| `k_CD8_exh_death` | 1.00 | 1.02 | 0.168 | _-3%_ | 4624 | 1.001 |
| `rho_Th_max` | 0.70 | 0.71 | 8.851e+06 | _-3%_ | 2463 | 1.000 |
| `k_CAF_encounter` | 1.00 | 1.03 | 1.018e+06 | _-6%_ | 3237 | 1.000 |
| `E_50_Texh` | 0.70 | 0.75 | 3.334 | _-15%_ | 6586 | 1.000 |
| `k_myCAF_death` | 1.00 | 1.11 | 0.03246 | _-24%_ | 6363 | 1.000 |
| `n_IL1` | 0.70 | 0.79 | 0.3135 | _-26%_ | 1928 | 1.000 |
| `TGFb_50_IL1R1` | 0.70 | 0.80 | 0.08345 | _-30%_ | --- | --- |
| `IL6_50_iCAF` | 0.70 | 0.84 | 0.1192 | _-42%_ | 8024 | 1.000 |
| `IL6_50_MDSC` | 0.70 | 0.85 | 0.1225 | _-46%_ | 7663 | 1.000 |
| `IL6_50_M2` | 0.70 | 0.85 | 0.1237 | _-46%_ | 8080 | 1.000 |
| `TGFb_50_APC` | 0.70 | 0.88 | 0.01836 | _-59%_ | 6791 | 1.000 |
| `k_CD8_death` | 0.50 | 0.63 | 0.1713 | _-60%_ | 6654 | 1.000 |
| `TGFb_50_NK` | 0.70 | 0.96 | 0.02044 | _-88%_ | 7164 | 1.000 |
| `TGFb_50` | 0.70 | 1.11 | 0.03103 | _-153%_ | 5569 | 1.000 |
| `k_qpsc_death` | 0.50 | 1.02 | 0.01542 | _-313%_ | 5501 | 1.000 |
| `TGFb_50_CAF_act` | 0.70 | 1.48 | 0.002345 | _-348%_ | --- | --- |
| `k_apCAF_death` | 0.50 | 1.15 | 0.02524 | _-429%_ | 6567 | 1.000 |
| `k_iCAF_death` | 0.50 | 1.16 | 0.02543 | _-440%_ | 7384 | 1.000 |

### Prior vs posterior marginals

![Prior vs posterior marginals](parameter_audit_report_files/prior_vs_posterior_marginals.png)

---

## Component diagnostics

**85 components** (81 NUTS, 4 NPE) — **25 total divergences** — **240/282** PPC observables covered

### Components with issues

**NUTS components:**

| Params | Divergences | PPC | Parameters |
|:------:|:-----------:|:---:|-----------|
| 3 | **16** | 3/3 | `E_50_Texh`, `k_stiff_CD8_exh`, `n_Texh` |
| 5 | **5** | 12/12 | `K_well`, `k_iCAF_prolif`, `k_myCAF_prolif`, `k_qPSC_prolif`, `n_logistic` |
| 4 | **2** | 4/6 | `E_50_Texh`, `IFNg_max`, `TNFa_max`, `n_Texh` |
| 4 | **1** | 6/6 | `E_ref`, `d_pore_ref`, `n_stiff`, `phi_col_ref` |
| 13 | **1** | 6/8 | `Emax_IL6_MDSC`, `IL6_50_M2`, `IL6_50_M2__z`, `IL6_50_MDSC`, `IL6_50_MDSC__z`, `IL6_50_iCAF`, +7 more |
| 2 | 0 | 5/6 | `k_CCL5_deg_invitro`, `k_CCL5_sec_iCAF` |
| 6 | 0 | 0/2 | `H_CCL2_MDSC_eff`, `H_IL6_MDSC_eff`, `k_MDSC_death`, `k_MDSC_rec`, `r_LLC_B16`, `total_cell_density` |
| 2 | 0 | 2/3 | `d_crit_T`, `n_pore` |
| 1 | 0 | 0/1 | `k_IL12_sec` |
| 4 | 0 | 1/2 | `k_IL6_deg`, `k_IL6_sec_basal`, `k_IL6_sec_iCAF`, `v_media_mL` |
| 1 | 0 | 0/1 | `k_TGFb_Tsec` |
| 10 | 0 | 0/1 | `CAF_death_rates__base`, `CAF_death_rates__tau`, `k_apCAF_death`, `k_apCAF_death__z`, `k_iCAF_death`, `k_iCAF_death__z`, +4 more |
| 3 | 0 | 2/3 | `IL1_50`, `max_iCAF_induction`, `n_IL1_iCAF` |
| 6 | 0 | 2/4 | `k_Treg_death`, `k_nCD8_death`, `k_nCD8_death__z`, `k_nTreg_death`, `k_nTreg_death__z`, `naive_T_death_rates__base` |
| 12 | 0 | 7/9 | `TGFb_50`, `TGFb_50_APC`, `TGFb_50_APC__z`, `TGFb_50_NK`, `TGFb_50_NK__z`, `TGFb_50_Teff`, +6 more |
| 3 | 0 | 3/4 | `k_CAF_const`, `k_CAF_encounter`, `psc_frac_scale` |
| 3 | 0 | 1/3 | `f_M2_eff`, `k_MMP_M2`, `k_col_deg` |
| 1 | 0 | 0/1 | `k_cell_clear` |
| 4 | 0 | 4/6 | `CXCL8_fold_max`, `IL1_50`, `IL6_fold_max`, `n_IL1` |
| 9 | 0 | 4/5 | `CXCL12_secretion_rates__base`, `k_CXCL12_deg`, `k_CXCL12_sec_cancer`, `k_CXCL12_sec_cancer__z`, `k_CXCL12_sec_iCAF`, `k_CXCL12_sec_iCAF__z`, +3 more |
| 4 | 0 | 5/8 | `IL10_50_NK`, `NK_IFNg_max_foldchange`, `NK_cytotox_max_foldchange`, `n_IL10_NK` |
| 6 | 0 | 9/11 | `K_M1_phago`, `alpha_Hepa`, `alpha_Huh7`, `beta_pdac_phago`, `k_M1_phago`, `logit_H_Mac_C` |
| 3 | 0 | 2/3 | `E_50_fib`, `YAP_max`, `n_fib` |
| 2 | 0 | 2/3 | `k_iCAF_to_myCAF`, `k_myCAF_to_iCAF` |
| 4 | 0 | 5/8 | `IFNg_50_CXCL9`, `cxcl10_maximum`, `cxcl9_maximum`, `ifng_specific_activity` |

<details><summary><b>16 divergences</b> — `E_50_Texh`, `k_stiff_CD8_exh`, `n_Texh`</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `E_50_Texh` | 3051 | 1.0002 | 23% | 0.05 |
| `k_stiff_CD8_exh` | 2844 | 1.0003 | 55% | 0.61 |
| `n_Texh` | 2645 | 1.0021 | 14% | 0.00 |

</details>

<details><summary><b>5 divergences</b> — `K_well`, `k_iCAF_prolif`, `k_myCAF_prolif`, `k_qPSC_prolif`, ...</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `K_well` | 4398 | 1.0001 | -11% | 0.01 |
| `k_iCAF_prolif` | 6238 | 0.9999 | 74% | 0.37 |
| `k_myCAF_prolif` | 4243 | 1.0003 | 68% | 1.69 |
| `k_qPSC_prolif` | 7363 | 0.9999 | 92% | 0.34 |
| `n_logistic` | 6073 | 0.9998 | 2% | 0.01 |

</details>

<details><summary><b>2 divergences</b> — `E_50_Texh`, `IFNg_max`, `TNFa_max`, `n_Texh`</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `E_50_Texh` | 6586 | 1.0004 | 24% | 0.20 |
| `IFNg_max` | 8107 | 0.9999 | 99% | 1.00 |
| `TNFa_max` | 7589 | 0.9999 | 91% | 0.69 |
| `n_Texh` | 5489 | 0.9999 | 70% | 0.61 |

</details>

<details><summary><b>1 divergences</b> — `E_ref`, `d_pore_ref`, `n_stiff`, `phi_col_ref`</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `E_ref` | 7202 | 1.0006 | 80% | 0.17 |
| `d_pore_ref` | 8427 | 1.0000 | 55% | 0.14 |
| `n_stiff` | 4592 | 1.0008 | 37% | 0.29 |
| `phi_col_ref` | 4969 | 1.0000 | 70% | 0.11 |

</details>

<details><summary><b>1 divergences</b> — `Emax_IL6_MDSC`, `IL6_50_M2`, `IL6_50_M2__z`, `IL6_50_MDSC`, ...</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `Emax_IL6_MDSC` | 9783 | 1.0000 | 37% | 0.11 |
| `IL6_50_M2` | 8080 | 0.9999 | -18% | 0.37 |
| `IL6_50_M2__z` | --- | --- | --- | --- |
| `IL6_50_MDSC` | 7663 | 1.0003 | -889% | 1.57 |
| `IL6_50_MDSC__z` | --- | --- | --- | --- |
| `IL6_50_iCAF` | 8024 | 1.0003 | -183% | 0.41 |
| `IL6_50_iCAF__z` | --- | --- | --- | --- |
| `IL6_EC50s__base` | --- | --- | --- | --- |
| `IL6_EC50s__tau` | --- | --- | --- | --- |
| `baseline_arginase` | 9670 | 1.0000 | 38% | 0.11 |
| `k_MDSC_gen_baseline` | 11656 | 0.9999 | 59% | 0.07 |
| `max_arginase` | 11395 | 0.9998 | 87% | 0.82 |
| `n_IL6_M2` | 8878 | 1.0000 | 11% | 0.13 |

</details>

**NPE components:**

**1 params** (`k_APC_death`) — PPC 11/12

**5 params** (`TGFb_50_CAF_act`, `k_PSC_to_apCAF`, `k_PSC_to_iCAF`, `k_PSC_to_myCAF`, `k_myCAF_prolif`) — PPC 19/26

SBC failures:

| Parameter | Issue | KS p-value |
|-----------|-------|:----------:|
| `k_PSC_to_apCAF` | underconfident | 5.21e-20 |
| `k_PSC_to_iCAF` | miscalibrated | 4.30e-03 |
| `k_myCAF_prolif` | biased_low | 2.42e-21 |

**7 params** (`IL1_50`, `TGFb_50_CAF_act`, `TGFb_50_IL1R1`, `k_iCAF_prolif`, `k_iCAF_to_myCAF`, `k_myCAF_prolif`, +1 more) — PPC 11/11

SBC failures:

| Parameter | Issue | KS p-value |
|-----------|-------|:----------:|
| `k_iCAF_prolif` | miscalibrated | 2.20e-09 |
| `k_iCAF_to_myCAF` | miscalibrated | 3.23e-06 |
| `k_myCAF_prolif` | miscalibrated | 3.67e-05 |

### Healthy components (57)

57 components with 0 divergences, full PPC coverage, and passing SBC.

---

## What's left before stage 2?

**117/217** parameters have submodel targets (54%).

Of **113 PRCC-significant** parameters, **90** have targets (80%).

### Covered (117)

| Parameter | Type | Targets | Group | PRCC |
|-----------|------|:-------:|-------|-----:|
| `APC0_cDC1_T` | rate | 1 |  | #24 |
| `APC0_cDC2_T` | rate | 1 |  | #51 |
| `ArgI_50_Treg` | EC50 | 1 |  | #86 |
| `CD28_CD8X_50` | EC50 | 1 |  | #101 |
| `CXCL12_50_Texcl` | EC50 | 1 |  | #16 |
| `CXCL9_50_Trec` | EC50 | 1 |  | #165 |
| `EC50_GMCSF` | EC50 | 1 |  | #214 |
| `E_50_Texh` | EC50 | 2 |  | #122 |
| `E_50_fib` | EC50 | 1 |  | #153 |
| `E_ref` | biophysical | 2 |  | #170 |
| `IFNg_50` | EC50 | 1 |  | #107 |
| `IFNg_50_CXCL9` | EC50 | 1 |  | #208 |
| `IL10_50` | EC50 | 1 |  | #57 |
| `IL10_50_NK` | EC50 | 1 |  | #129 |
| `IL12_50` | EC50 | 1 |  | #108 |
| `IL1_50` | EC50 | 4 |  | #42 |
| `IL2_50` | EC50 | 1 |  | #160 |
| `IL2_50_Treg` | EC50 | 1 |  | #164 |
| `IL6_50_M2` | EC50 | 1 | IL6_EC50s | #147 |
| `IL6_50_MDSC` | EC50 | 1 | IL6_EC50s | #115 |
| `K_M1_phago` | rate | 1 |  | #98 |
| `N_IL2_CD8` | count | 1 |  | #22 |
| `TGFb_50` | EC50 | 1 | TGFb_EC50_immune | #90 |
| `TGFb_50_APC` | EC50 | 1 | TGFb_EC50_immune | #41 |
| `TGFb_50_CAF_act` | EC50 | 4 |  | #81 |
| `TGFb_50_IL1R1` | EC50 | 1 |  | #72 |
| `TGFb_50_NK` | EC50 | 1 | TGFb_EC50_immune | #182 |
| `TGFb_50_Teff` | EC50 | 1 | TGFb_EC50_immune | #204 |
| `TGFb_50_col_sec` | EC50 | 1 |  | #178 |
| `VEGF_50` | EC50 | 1 |  | #102 |
| `VEGF_norm_50` | EC50 | 1 |  | #119 |
| `d_crit_T` | biophysical | 1 |  | #167 |
| `d_pore_ref` | biophysical | 1 |  | #19 |
| `f_IL6_iCAF` | fraction | 1 |  | #52 |
| `f_col_basal` | fraction | 2 |  | #110 |
| `f_stroma_max` | fraction | 1 |  | #1 |
| `k_APC_death` | death | 1 |  | #45 |
| `k_APC_mat_cDC1` | rate | 1 |  | #54 |
| `k_APC_mature_ID` | rate | 1 |  | #205 |
| `k_APC_mig` | rate | 1 |  | #58 |
| `k_C1_death` | death | 1 |  | #36 |
| `k_C1_growth` | rate | 2 |  | #3 |
| `k_CAF_const` | rate | 1 |  | #82 |
| `k_CAF_encounter` | rate | 1 |  | #78 |
| `k_CCL2_sec` | secretion | 1 |  | #114 |
| `k_CCL5_sec_iCAF` | secretion | 1 |  | #179 |
| `k_CD8_basal_exh` | exhaustion | 1 |  | #61 |
| `k_CD8_death` | death | 1 |  | #31 |
| `k_CD8_exh_death` | death | 1 |  | #53 |
| `k_CD8_pro` | proliferation | 1 |  | #68 |
| `k_CXCL12_deg` | degradation | 3 |  | #65 |
| `k_CXCL12_sec_cancer` | secretion | 1 | CXCL12_secretion_rates | #44 |
| `k_CXCL12_sec_iCAF` | secretion | 2 | CXCL12_secretion_rates | #60 |
| `k_C_CD8_exh` | exhaustion | 1 |  | #66 |
| `k_IFNg_Tsec` | secretion | 1 |  | #105 |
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
| `k_M1_pol` | polarization | 2 |  | #46 |
| `k_M2_pol` | polarization | 2 |  | #20 |
| `k_MDSC_death` | death | 1 |  | #56 |
| `k_MDSC_rec` | trafficking | 1 |  | #55 |
| `k_MMP_M2` | rate | 1 |  |  |
| `k_Mac_death` | death | 2 |  | #14 |
| `k_Mac_rec` | trafficking | 2 |  | #12 |
| `k_NK_kill` | killing | 1 |  | #142 |
| `k_PSC_to_apCAF` | rate | 1 |  | #63 |
| `k_PSC_to_iCAF` | rate | 1 |  | #104 |
| `k_PSC_to_myCAF` | rate | 4 |  | #85 |
| `k_TGFb_Tsec` | secretion | 1 |  | #87 |
| `k_TGFb_sec_myCAF` | secretion | 1 |  | #18 |
| `k_T_activation_per_APC` | activation | 1 |  | #26 |
| `k_Th_pro_tumor` | proliferation | 1 |  | #29 |
| `k_Treg_CD8_exh` | exhaustion | 1 |  | #93 |
| `k_Treg_death` | death | 2 |  | #2 |
| `k_Treg_pro_tumor` | proliferation | 1 |  | #7 |
| `k_apCAF_prolif` | proliferation | 1 |  | #17 |
| `k_cell_clear` | degradation | 1 |  | #9 |
| `k_col_deg` | degradation | 2 |  | #73 |
| `k_col_myCAF_sec` | secretion | 1 |  | #4 |
| `k_iCAF_prolif` | proliferation | 2 |  | #43 |
| `k_iCAF_to_myCAF` | rate | 2 |  | #23 |
| `k_mAPC_death` | death | 2 |  | #34 |
| `k_myCAF_death` | death | 1 | CAF_death_rates | #59 |
| `k_myCAF_prolif` | proliferation | 5 |  | #5 |
| `k_myCAF_to_iCAF` | rate | 2 |  | #37 |
| `k_nCD8_death` | death | 1 | naive_T_death_rates | #28 |
| `k_nTreg_death` | death | 1 | naive_T_death_rates | #83 |
| `k_stiff_CD8_exh` | exhaustion | 1 |  | #103 |
| `k_stroma_support` | rate | 1 |  | #33 |
| `k_vas_Csec` | secretion | 1 |  | #62 |
| `k_vas_decay` | rate | 1 |  | #49 |
| `k_vas_growth` | rate | 1 |  | #21 |
| `k_vas_myCAF_sec` | secretion | 1 |  | #155 |
| `n_CD4_clones` | count | 1 |  | #69 |
| `n_CD8_clones` | count | 1 |  | #32 |
| `n_IL1` | count | 2 |  | #40 |
| `n_T_expansion_burst` | count | 1 |  | #27 |
| `n_Texh` | count | 2 |  | #187 |
| `n_fib` | count | 1 |  | #177 |
| `n_pore` | count | 1 |  | #79 |
| `n_stiff` | count | 1 |  | #157 |
| `phi_col_50_Kmax` | EC50 | 1 |  | #96 |
| `phi_col_ref` | biophysical | 2 |  | #48 |
| `q_CD8_T_in` | trafficking | 1 |  | #6 |
| `q_Treg_T_in` | trafficking | 1 |  | #74 |
| `q_nCD8_LN_in` | trafficking | 1 |  | #8 |
| `q_nCD8_P_out` | trafficking | 1 |  | #10 |
| `rho_Th_max` | fraction | 1 |  | #84 |
| `rho_Treg_max` | fraction | 1 |  | #11 |

### Stage 2 runs available

- **sbi_baseline_allparams** — 194 parameters
- **sbi_baseline_no_treatment_tier1** — 30 parameters
- **sbi_baseline_sa97** — 97 parameters
- **sbi_baseline_tier1** — 30 parameters
- **sbi_gvax_neoadjuvant_zheng2022_tier1** — 30 parameters
- **sbi_gvax_nivo_neoadjuvant_zheng2022_tier1** — 29 parameters
- **sbi_multi** — 177 parameters
- **sbi_multi_128x7_s2025** — 217 parameters
- **sbi_multi_128x7_s2029** — 217 parameters
- **sbi_multi_192x9_s2025** — 217 parameters
- **sbi_multi_256x11_s2025** — 217 parameters
- **sbi_multi_64x5** — 217 parameters
- **sbi_multi_tier1** — 29 parameters
- **sbi_multi_tier2** — 69 parameters
- **sbi_multi_tier3** — 116 parameters
- **sbi_multi_tier3_smallnn** — 116 parameters
- **sbi_stage2_current** — 177 parameters

---

## Stage 2: NPE posterior shifts

Run: `sbi_stage2_current` — contraction + shift against pre-stage-1 prior (`pdac_priors.csv`) and post-stage-1 prior (`submodel_priors.yaml`).

4 scenarios · n_train=48880 · 19 params with stage-1 posterior

shell-local: **9/177** contraction ≥50%, **136** below 10% (identifiability near x_obs — the trustworthy metric; table sorted by this column).

vs pre (single-point at x_obs): **3** with |z|>2.

vs stage-1 (18 params): **2** ≥50%, **11** below 10%, **1** with |z|>2.

| Parameter | σ pre | σ S1 | σ post | Median pre | Median S1 | Median post | z (pre) | Contr (pre) | z (S1) | Contr (S1) | Contr global | Contr local-shell | KS p local | z̄ SBC | Flags |
|-----------|:----:|:----:|:-----:|-----------:|----------:|------------:|:------:|:-----------:|:------:|:----------:|:------------:|:-----------------:|:---------:|:-----:|:-----:|
| `k_M2_pol` | 1.00 | --- | 0.70 | 0.1 | --- | 0.1344 | 0.32 | **51%** | --- | --- | 76% | **76%** | 0.19 | --- |  |
| `APC0_cDC2_T` | 0.70 | --- | 0.30 | 2.16e+06 | --- | 4.552e+05 | 2.15 | **81%** | --- | --- | 74% | **76%** | 3.9e-06 | --- | shift_pre, miscal |
| `k_cell_clear` | 1.00 | --- | 0.63 | 0.1 | --- | 0.02965 | 1.21 | **60%** | --- | --- | 74% | **73%** | 0.021 | --- | miscal |
| `f_stroma_max` | 0.70 | 0.57 | 0.36 | 3 | 2.391 | 1.134 | 1.36 | **74%** | 1.26 | **61%** | 69% | **68%** | 0.065 | --- |  |
| `k_C_CD8_exh` | 1.00 | --- | 0.61 | 0.1 | --- | 0.2375 | 0.86 | **63%** | --- | --- | 71% | **67%** | 0.0058 | --- | miscal |
| `k_Mac_rec` | 0.70 | --- | 0.53 | 4.5e+05 | --- | 5.776e+05 | 0.34 | 44% | --- | --- | 63% | **62%** | 0.078 | --- |  |
| `APC0_cDC1_T` | 0.70 | 0.50 | 0.21 | 5.4e+05 | 4.999e+05 | 2.084e+06 | 1.93 | **91%** | 2.84 | **82%** | 57% | **62%** | 1.6e-05 | --- | shift_S1, miscal |
| `k_Th_pro_tumor` | 0.80 | --- | 0.58 | 0.15 | --- | 0.2006 | 0.30 | 47% | --- | --- | 56% | **58%** | 0.0016 | --- | miscal |
| `k_MMP_M2` | 1.20 | --- | 0.91 | 1e-08 | --- | 4.855e-09 | 0.65 | 42% | --- | --- | 58% | **53%** | 0.2 | --- |  |
| `rho_Treg_max` | 1.00 | --- | 0.87 | 1e+07 | --- | 1.309e+07 | 0.33 | 24% | --- | --- | 55% | 47% | 0.035 | --- | miscal |
| `k_Treg_death` | 1.20 | --- | 0.96 | 0.1 | --- | 0.09067 | 0.17 | 36% | --- | --- | 47% | 46% | 0.76 | --- |  |
| `k_MDSC_rec` | 0.70 | --- | 0.47 | 3.5e+04 | --- | 1.541e+05 | 2.01 | **55%** | --- | --- | 46% | 45% | 0.27 | --- | shift_pre |
| `k_CD8_exh_death` | 1.00 | --- | 0.71 | 0.15 | --- | 0.3519 | 0.74 | 50% | --- | --- | 36% | 41% | 0.65 | --- |  |
| `k_vas_myCAF_sec` | 1.00 | --- | 0.85 | 0.005 | --- | 0.001511 | 1.15 | 27% | --- | --- | 44% | 41% | 0.1 | --- |  |
| `k_stroma_support` | 0.70 | --- | 0.53 | 1 | --- | 2.556 | 1.35 | 44% | --- | --- | 40% | 40% | 0.077 | --- |  |
| `k_APC_mig` | 1.20 | --- | 1.01 | 4 | --- | 1.214 | 0.95 | 29% | --- | --- | 31% | 39% | 0.036 | --- | miscal |
| `k_PSC_to_apCAF` | 1.00 | --- | 0.94 | 0.01 | --- | 0.02583 | 0.86 | ~11%~ | --- | --- | 38% | 36% | 0.1 | --- |  |
| `k_vas_deg` | 0.50 | --- | 0.38 | 16.6 | --- | 27.27 | 0.97 | 43% | --- | --- | 33% | 35% | 0.23 | --- |  |
| `d_crit_APC` | 0.50 | --- | 0.45 | 2.1 | --- | 1.529 | 0.69 | ~20%~ | --- | --- | 35% | 34% | 0.26 | --- |  |
| `k_C1_growth` | 0.70 | 0.46 | 0.38 | 0.01 | 0.008033 | 0.01203 | 0.26 | **71%** | 0.87 | 31% | 29% | 33% | 0.34 | --- |  |
| `k_Mac_death` | 0.70 | --- | 0.82 | 0.02 | --- | 0.02168 | 0.03 | _-36%_ | --- | --- | 31% | 29% | 0.042 | --- | weak_pre, miscal |
| `rho_collagen` | 0.30 | --- | 0.25 | 0.025 | --- | 0.03244 | 0.85 | 33% | --- | --- | 26% | 29% | 0.00029 | --- | miscal |
| `k_CD4_death` | 0.50 | --- | 0.43 | 0.1 | --- | 0.1482 | 0.78 | 26% | --- | --- | 30% | 28% | 0.32 | --- |  |
| `k_MDSC_death` | 0.70 | --- | 0.59 | 0.07 | --- | 0.0189 | 1.79 | 30% | --- | --- | 31% | 28% | 0.29 | --- |  |
| `k_iCAF_to_myCAF` | 1.00 | --- | 0.83 | 0.1 | --- | 0.08294 | 0.21 | 31% | --- | --- | 22% | 26% | 0.24 | --- |  |
| `k_apCAF_prolif` | 1.00 | --- | 0.90 | 0.05 | --- | 0.06501 | 0.18 | ~19%~ | --- | --- | 24% | 25% | 0.35 | --- |  |
| `n_IL1` | 0.70 | --- | 0.66 | 1 | --- | 0.8776 | 0.17 | ~11%~ | --- | --- | 27% | 23% | 0.16 | --- |  |
| `k_col_myCAF_sec` | 1.20 | 0.64 | 0.55 | 5e-09 | 1.183e-08 | 1.483e-08 | 0.90 | **79%** | 0.34 | 26% | 22% | 22% | 0.73 | --- |  |
| `q_nCD8_LN_in` | 1.20 | --- | 1.09 | 0.076 | --- | 0.1107 | 0.29 | ~18%~ | --- | --- | 13% | ~17%~ | 0.53 | --- |  |
| `k_CD8_basal_exh` | 1.00 | --- | 0.81 | 0.05 | --- | 0.02227 | 0.79 | 34% | --- | --- | 10% | ~16%~ | 0.62 | --- |  |
| `q_CD8_T_in` | 1.20 | --- | 1.17 | 5.8e-05 | --- | 6.446e-05 | 0.13 | ~5%~ | --- | --- | 12% | ~16%~ | 0.54 | --- | weak_pre |
| `d_pore_ref` | 0.50 | 0.33 | 0.32 | 3.5 | 4.042 | 4.419 | 0.45 | **59%** | 0.24 | ~5%~ | 16% | ~15%~ | 0.23 | --- | artifact |
| `k_nCD8_death` | 1.20 | --- | 1.11 | 0.002 | --- | 0.001785 | 0.15 | ~15%~ | --- | --- | 8% | ~15%~ | 0.66 | --- |  |
| `k_TGFb_sec_myCAF` | 1.50 | 0.72 | 0.63 | 1e-09 | 1.038e-09 | 7.58e-10 | 0.16 | **82%** | 0.39 | 24% | 14% | ~15%~ | 0.21 | --- | artifact |
| `k_CAF_const` | 1.00 | --- | 0.90 | 2e+06 | --- | 3.841e+06 | 0.60 | ~18%~ | --- | --- | 15% | ~14%~ | 0.76 | --- |  |
| `TGFb_50_APC` | 0.70 | 0.60 | 0.52 | 0.07 | 0.03289 | 0.04264 | 0.70 | 45% | 0.45 | 26% | 13% | ~14%~ | 0.84 | --- |  |
| `q_nCD8_P_out` | 1.20 | --- | 1.09 | 5.1 | --- | 6.299 | 0.15 | ~17%~ | --- | --- | 8% | ~13%~ | 0.057 | --- |  |
| `k_C1_death` | 0.70 | --- | 0.68 | 0.003 | --- | 0.002307 | 0.44 | ~6%~ | --- | --- | 12% | ~13%~ | 0.24 | --- | weak_pre |
| `k_vas_Csec` | 0.70 | --- | 0.58 | 0.004 | --- | 0.00275 | 0.53 | 30% | --- | --- | 10% | ~13%~ | 0.21 | --- |  |
| `IL1_50` | 1.00 | --- | 0.94 | 0.01 | --- | 0.009201 | 0.05 | ~11%~ | --- | --- | 13% | ~13%~ | 0.16 | --- |  |
| `vol_myCAFcell` | 0.30 | --- | 0.30 | 1600 | --- | 1387 | 0.45 | _-3%_ | --- | --- | 13% | ~11%~ | 0.049 | --- | weak_pre, miscal |
| `k_Treg_pro_tumor` | 0.70 | --- | 0.64 | 0.2 | --- | 0.2062 | 0.04 | ~17%~ | --- | --- | 12% | ~10%~ | 0.44 | --- |  |
| `k_CD8_death` | 0.50 | --- | 0.45 | 0.1 | --- | 0.08129 | 0.41 | ~20%~ | --- | --- | 7% | ~10%~ | 0.069 | --- |  |
| `k_myCAF_prolif` | 1.00 | 0.61 | 0.61 | 0.15 | 0.2366 | 0.2003 | 0.30 | **63%** | 0.26 | ~2%~ | 9% | ~9%~ | 0.17 | --- | artifact |
| `k_CAF_encounter` | 1.00 | --- | 0.94 | 1e+06 | --- | 1.359e+06 | 0.34 | ~12%~ | --- | --- | 9% | ~9%~ | 0.14 | --- |  |
| `k_IL1_sec` | 1.00 | --- | 0.93 | 1e-12 | --- | 1.175e-12 | 0.13 | ~13%~ | --- | --- | 8% | ~9%~ | 0.38 | --- |  |
| `n_T_expansion_burst` | 0.70 | --- | 0.70 | 800 | --- | 1018 | 0.32 | ~0%~ | --- | --- | 6% | ~9%~ | 0.35 | --- | weak_pre |
| `k_apCAF_death` | 0.50 | --- | 0.50 | 0.0165 | --- | 0.01451 | 0.23 | ~1%~ | --- | --- | 10% | ~8%~ | 0.024 | --- | weak_pre, miscal |
| `CD28_CD8X_50` | 1.00 | --- | 1.00 | 200 | --- | 194.9 | 0.06 | ~0%~ | --- | --- | 2% | ~7%~ | 0.74 | --- | weak_pre |
| `k_CXCL12_deg` | 0.50 | --- | 0.47 | 2 | --- | 2.049 | 0.04 | ~10%~ | --- | --- | 6% | ~7%~ | 0.76 | --- | weak_pre |
| `N_div_costim` | 0.50 | --- | 0.52 | 3 | --- | 3.69 | 0.41 | _-9%_ | --- | --- | 9% | ~7%~ | 0.089 | --- | weak_pre |
| `k_nTreg_death` | 1.20 | --- | 1.17 | 0.002 | --- | 0.001777 | 0.05 | ~5%~ | --- | --- | 6% | ~7%~ | 0.75 | --- | weak_pre |
| `IL2_50` | 0.50 | --- | 0.51 | 0.32 | --- | 0.2968 | 0.12 | _-3%_ | --- | --- | 6% | ~6%~ | 0.17 | --- | weak_pre |
| `K_C_exh` | 1.00 | --- | 0.98 | 1e+06 | --- | 9.096e+05 | 0.11 | ~4%~ | --- | --- | 6% | ~6%~ | 0.3 | --- | weak_pre |
| `k_CCL2_sec` | 0.70 | --- | 0.70 | 2e-10 | --- | 1.971e-10 | 0.04 | _-0%_ | --- | --- | 7% | ~6%~ | 0.082 | --- | weak_pre |
| `N_IL2_CD8` | 0.50 | --- | 0.50 | 11 | --- | 11.72 | 0.09 | _-2%_ | --- | --- | 8% | ~6%~ | 0.23 | --- | weak_pre |
| `f_IL6_iCAF` | 0.70 | --- | 0.66 | 3 | --- | 2.83 | 0.05 | ~11%~ | --- | --- | 5% | ~6%~ | 0.46 | --- |  |
| `d_crit_T` | 0.50 | --- | 0.10 | 2.3 | --- | 3.939 | 1.07 | **96%** | --- | --- | 6% | ~5%~ | 0.3 | --- | artifact |
| `k_CCR5_Treg_rec` | 1.20 | --- | 1.21 | 0.0001 | --- | 9.266e-05 | 0.10 | _-2%_ | --- | --- | 5% | ~5%~ | 0.016 | --- | weak_pre, miscal |
| `CXCL12_50_Texcl` | 1.20 | --- | 1.15 | 2 | --- | 1.722 | 0.07 | ~7%~ | --- | --- | 1% | ~5%~ | 0.46 | --- | weak_pre |
| `n_CD4_clones` | 1.20 | --- | 1.16 | 100 | --- | 107.9 | 0.07 | ~7%~ | --- | --- | 4% | ~5%~ | 0.67 | --- | weak_pre |
| `k_myCAF_to_iCAF` | 0.70 | --- | 0.63 | 0.05 | --- | 0.05095 | 0.00 | ~18%~ | --- | --- | 3% | ~5%~ | 0.18 | --- |  |
| `E_50_fib` | 0.70 | --- | 0.72 | 5 | --- | 5.177 | 0.04 | _-4%_ | --- | --- | 5% | ~5%~ | 0.72 | --- | weak_pre |
| `k_Th_to_Treg` | 0.70 | --- | 0.69 | 0.022 | --- | 0.02399 | 0.09 | ~3%~ | --- | --- | 3% | ~4%~ | 0.27 | --- | weak_pre |
| `n_stiff` | 0.50 | 0.47 | 0.48 | 1.8 | 1.537 | 1.526 | 0.31 | ~9%~ | 0.00 | _-2%_ | 3% | ~4%~ | 0.14 | --- | weak_pre |
| `EC50_P1_mature` | 1.00 | --- | 1.02 | 10 | --- | 11.58 | 0.10 | _-4%_ | --- | --- | 3% | ~4%~ | 0.7 | --- | weak_pre |
| `f_col_basal` | 0.50 | 0.38 | 0.38 | 0.5 | 0.6005 | 0.5668 | 0.28 | 44% | 0.12 | ~1%~ | 3% | ~4%~ | 0.082 | --- |  |
| `CCL2_50` | 0.70 | --- | 0.70 | 0.23 | --- | 0.207 | 0.12 | ~1%~ | --- | --- | 3% | ~4%~ | 0.3 | --- | weak_pre |
| `TGFb_50_CAF_act` | 0.70 | --- | 0.68 | 0.07 | --- | 0.07 | 0.01 | ~4%~ | --- | --- | 2% | ~4%~ | 0.37 | --- | weak_pre |
| `k_Th_act` | 0.70 | --- | 0.66 | 10 | --- | 9.178 | 0.08 | ~12%~ | --- | --- | 4% | ~4%~ | 0.0043 | --- | miscal |
| `k_CXCL12_sec_cancer` | 1.20 | --- | 1.14 | 5e-11 | --- | 4.847e-11 | 0.03 | ~10%~ | --- | --- | 1% | ~4%~ | 0.41 | --- | weak_pre |
| `k_col_deg` | 1.20 | 0.54 | 0.53 | 0.007 | 0.003985 | 0.003927 | 0.47 | **81%** | 0.01 | ~4%~ | 3% | ~3%~ | 0.98 | --- | artifact |
| `K_APC_mig` | 1.00 | --- | 1.00 | 1e+05 | --- | 9.882e+04 | 0.05 | ~1%~ | --- | --- | 3% | ~3%~ | 0.37 | --- | weak_pre |
| `k_apCAF_Treg` | 1.00 | --- | 0.99 | 0.03 | --- | 0.02747 | 0.05 | ~2%~ | --- | --- | 2% | ~3%~ | 0.75 | --- | weak_pre |
| `k_CCL5_sec_iCAF` | 1.20 | --- | 1.22 | 1e-10 | --- | 1.087e-10 | 0.07 | _-3%_ | --- | --- | 3% | ~3%~ | 0.32 | --- | weak_pre |
| `k_CXCL12_sec_iCAF` | 1.20 | --- | 1.19 | 1e-10 | --- | 9.755e-11 | 0.01 | ~2%~ | --- | --- | -0% | ~3%~ | 0.27 | --- | weak_pre |
| `k_qpsc_death` | 0.50 | --- | 0.52 | 0.0165 | --- | 0.01703 | 0.04 | _-8%_ | --- | --- | 3% | ~3%~ | 0.74 | --- | weak_pre |
| `n_pore` | 0.50 | --- | 0.11 | 4 | --- | 8.347 | 1.48 | **95%** | --- | --- | 3% | ~3%~ | 0.058 | --- | artifact |
| `k_IL2_deg` | 0.77 | 0.54 | 0.54 | 0.0908 | 0.09115 | 0.08441 | 0.08 | **51%** | 0.12 | ~1%~ | 2% | ~3%~ | 0.37 | --- | artifact |
| `phi_col_50_Kmax` | 0.70 | --- | 0.67 | 2 | --- | 2.251 | 0.21 | ~8%~ | --- | --- | 3% | ~3%~ | 0.35 | --- | weak_pre |
| `ArgI_50_Teff` | 0.70 | --- | 0.69 | 0.42 | --- | 0.4011 | 0.03 | ~3%~ | --- | --- | 2% | ~3%~ | 0.28 | --- | weak_pre |
| `NO_50_Teff` | 0.70 | --- | 0.73 | 1.5 | --- | 1.421 | 0.03 | _-7%_ | --- | --- | 4% | ~3%~ | 0.12 | --- | weak_pre |
| `k_stiff_CD8_exh` | 1.00 | --- | 0.93 | 0.02 | --- | 0.01757 | 0.10 | ~14%~ | --- | --- | 3% | ~3%~ | 0.21 | --- |  |
| `CCL5_50_Treg` | 0.70 | --- | 0.69 | 0.15 | --- | 0.1292 | 0.19 | ~3%~ | --- | --- | 3% | ~3%~ | 0.25 | --- | weak_pre |
| `IL6_50_iCAF` | 0.70 | --- | 0.66 | 0.015 | --- | 0.01549 | 0.00 | ~10%~ | --- | --- | 2% | ~2%~ | 0.61 | --- |  |
| `IL6_50_MDSC` | 0.70 | --- | 0.71 | 0.015 | --- | 0.01336 | 0.15 | _-3%_ | --- | --- | 1% | ~2%~ | 0.71 | --- | weak_pre |
| `k_myCAF_death` | 1.00 | 0.50 | 0.47 | 0.0165 | 0.01758 | 0.01801 | 0.09 | **78%** | 0.06 | ~12%~ | 2% | ~2%~ | 0.57 | --- | artifact |
| `k_P1_deg_ID` | 1.00 | --- | 0.98 | 10 | --- | 9.58 | 0.03 | ~5%~ | --- | --- | 1% | ~2%~ | 0.35 | --- | weak_pre |
| `v_T_search_volume` | 1.00 | --- | 1.04 | 1e-05 | --- | 9.501e-06 | 0.08 | _-8%_ | --- | --- | 4% | ~2%~ | 0.00075 | --- | weak_pre, miscal |
| `k_GMCSF_prod` | 1.00 | --- | 0.96 | 1e-08 | --- | 1.03e-08 | 0.03 | ~7%~ | --- | --- | 3% | ~2%~ | 0.79 | --- | weak_pre |
| `k_CCL5_sec` | 0.70 | --- | 0.70 | 2e-12 | --- | 2.098e-12 | 0.03 | _-0%_ | --- | --- | 1% | ~2%~ | 0.75 | --- | weak_pre |
| `K_M1_phago` | 1.00 | --- | 1.00 | 2 | --- | 2.538 | 0.24 | _-1%_ | --- | --- | 2% | ~2%~ | 0.041 | --- | weak_pre, miscal |
| `k_APC_mat_cDC2` | 0.70 | --- | 0.74 | 1.5 | --- | 2.587 | 0.65 | _-13%_ | --- | --- | 4% | ~2%~ | 0.77 | --- | weak_pre |
| `k_vas_Msec` | 0.70 | --- | 0.72 | 1.7e-05 | --- | 1.752e-05 | 0.07 | _-5%_ | --- | --- | 1% | ~2%~ | 0.22 | --- | weak_pre |
| `rho_Th_max` | 0.70 | 0.22 | 0.22 | 5e+06 | 1.156e+07 | 1.208e+07 | 1.25 | **90%** | 0.16 | _-2%_ | 1% | ~2%~ | 0.67 | --- | artifact |
| `K_initial` | 0.70 | --- | 0.71 | 1.03e+04 | --- | 1.033e+04 | 0.00 | _-2%_ | --- | --- | 1% | ~2%~ | 0.11 | --- | weak_pre |
| `n_CD8_clones` | 0.70 | 0.25 | 0.26 | 120 | 14.14 | 14.63 | 3.00 | **87%** | 0.14 | _-3%_ | 2% | ~2%~ | 0.65 | --- | artifact, shift_pre |
| `k_T_activation_per_APC` | 1.00 | --- | 0.99 | 0.0001 | --- | 8.671e-05 | 0.13 | ~2%~ | --- | --- | 0% | ~1%~ | 0.27 | --- | weak_pre |
| `k_APC_recruit0` | 1.00 | --- | 1.03 | 100 | --- | 108 | 0.04 | _-5%_ | --- | --- | 2% | ~1%~ | 0.47 | --- | weak_pre |
| `P1_50_apCAF` | 1.20 | --- | 1.17 | 1e-09 | --- | 8.558e-10 | 0.12 | ~4%~ | --- | --- | 2% | ~1%~ | 0.38 | --- | weak_pre |
| `k_mAPC_death` | 1.20 | --- | 1.16 | 0.3 | --- | 0.2571 | 0.18 | ~6%~ | --- | --- | 2% | ~1%~ | 0.13 | --- | weak_pre |
| `k_PSC_to_myCAF` | 1.00 | --- | 0.66 | 0.4 | --- | 0.06162 | 1.86 | **57%** | --- | --- | 1% | ~1%~ | 0.17 | --- | artifact |
| `k_iCAF_prolif` | 1.00 | --- | 1.02 | 0.1 | --- | 0.0897 | 0.15 | _-4%_ | --- | --- | -0% | ~1%~ | 0.75 | --- | weak_pre |
| `k_IL12_sec` | 0.70 | --- | 0.70 | 8.5e-12 | --- | 9.001e-12 | 0.06 | _-0%_ | --- | --- | 1% | ~1%~ | 0.86 | --- | weak_pre |
| `IL6_50_M2` | 0.70 | --- | 0.68 | 0.015 | --- | 0.01494 | 0.01 | ~5%~ | --- | --- | 3% | ~1%~ | 0.0054 | --- | weak_pre, miscal |
| `k_M1_phago` | 0.70 | --- | 0.68 | 0.33 | --- | 0.3021 | 0.09 | ~6%~ | --- | --- | 3% | ~1%~ | 0.66 | --- | weak_pre |
| `p_T_kill_per_contact` | 0.70 | --- | 0.70 | 0.45 | --- | 0.3996 | 0.15 | _-0%_ | --- | --- | 2% | ~1%~ | 0.8 | --- | weak_pre |
| `k_APC_death` | 0.70 | --- | 0.66 | 0.15 | --- | 0.1676 | 0.22 | ~12%~ | --- | --- | -2% | ~1%~ | 0.19 | --- |  |
| `n_fib` | 0.70 | --- | 0.70 | 1 | --- | 0.9454 | 0.02 | ~1%~ | --- | --- | 1% | ~1%~ | 0.11 | --- | weak_pre |
| `TGFb_50_col_sec` | 0.70 | --- | 0.69 | 0.07 | --- | 0.06365 | 0.11 | ~4%~ | --- | --- | -0% | ~1%~ | 0.81 | --- | weak_pre |
| `k_IL6_sec_iCAF` | 0.70 | --- | 0.70 | 4e-11 | --- | 4.524e-11 | 0.14 | _-0%_ | --- | --- | 1% | ~1%~ | 0.84 | --- | weak_pre |
| `k_APC_mat_cDC1` | 0.70 | --- | 0.69 | 2 | --- | 1.912 | 0.06 | ~4%~ | --- | --- | 0% | ~0%~ | 0.14 | --- | weak_pre |
| `k_CD4_pro` | 0.50 | --- | 0.50 | 1 | --- | 1.051 | 0.06 | ~0%~ | --- | --- | 0% | ~0%~ | 0.68 | --- | weak_pre |
| `q_Treg_T_in` | 1.20 | --- | 1.15 | 5.8e-05 | --- | 6.701e-05 | 0.04 | ~9%~ | --- | --- | -0% | ~0%~ | 0.25 | --- | weak_pre |
| `k_TGFb_Msec` | 0.70 | --- | 0.70 | 2e-11 | --- | 2.176e-11 | 0.17 | ~1%~ | --- | --- | -1% | ~0%~ | 0.31 | --- | weak_pre |
| `EC50_GMCSF` | 1.10 | 0.78 | 0.74 | 0.00294 | 0.002928 | 0.002788 | 0.05 | **55%** | 0.07 | ~9%~ | 0% | ~0%~ | 0.81 | --- | artifact |
| `TGFb_50_IL1R1` | 0.70 | --- | 0.69 | 0.07 | --- | 0.06969 | 0.03 | ~3%~ | --- | --- | -0% | ~0%~ | 0.57 | --- | weak_pre |
| `k_APC_mature_ID` | 0.85 | 0.83 | 0.79 | 2.728 | 2.811 | 2.729 | 0.00 | ~13%~ | 0.03 | ~9%~ | 0% | ~0%~ | 0.91 | --- |  |
| `K_stiff_niche` | 1.00 | --- | 1.02 | 1e+05 | --- | 9.488e+04 | 0.06 | _-3%_ | --- | --- | -0% | ~0%~ | 0.69 | --- | weak_pre |
| `k_CCL2_deg` | 0.50 | --- | 0.52 | 0.06 | --- | 0.06131 | 0.06 | _-9%_ | --- | --- | 1% | ~0%~ | 0.14 | --- | weak_pre |
| `VEGF_50` | 0.70 | --- | 0.70 | 2410 | --- | 2293 | 0.06 | ~0%~ | --- | --- | 1% | _-0%_ | 0.53 | --- | weak_pre |
| `ArgI_50_Treg` | 1.00 | --- | 1.03 | 0.36 | --- | 0.3366 | 0.08 | _-6%_ | --- | --- | 1% | _-0%_ | 1 | --- | weak_pre |
| `vol_iCAFcell` | 0.30 | --- | 0.29 | 1600 | --- | 1488 | 0.21 | ~4%~ | --- | --- | -1% | _-0%_ | 0.2 | --- | weak_pre |
| `k_vas_decay` | 1.00 | --- | 1.02 | 0.004 | --- | 0.003133 | 0.21 | _-3%_ | --- | --- | -0% | _-0%_ | 0.045 | --- | weak_pre, miscal |
| `APC0_cDC2_LN` | 0.70 | --- | 0.68 | 9.6e+05 | --- | 9.561e+05 | 0.03 | ~5%~ | --- | --- | -1% | _-0%_ | 0.07 | --- | weak_pre |
| `vol_apCAFcell` | 0.30 | --- | 0.30 | 1600 | --- | 1556 | 0.04 | _-3%_ | --- | --- | 0% | _-0%_ | 0.38 | --- | weak_pre |
| `Cy_50_Treg` | 0.70 | --- | 0.69 | 50 | --- | 57.23 | 0.13 | ~3%~ | --- | --- | 0% | _-0%_ | 0.5 | --- | weak_pre |
| `K_apCAF_Treg` | 1.20 | --- | 1.23 | 1e+07 | --- | 1.12e+07 | 0.02 | _-5%_ | --- | --- | -1% | _-0%_ | 0.17 | --- | weak_pre |
| `k_Cy_Treg_deplete` | 1.00 | --- | 1.04 | 0.5 | --- | 0.4545 | 0.07 | _-8%_ | --- | --- | -0% | _-0%_ | 0.97 | --- | weak_pre |
| `k_CD8_pro` | 0.50 | --- | 0.50 | 1 | --- | 0.8785 | 0.25 | _-1%_ | --- | --- | -1% | _-0%_ | 0.54 | --- | weak_pre |
| `k_NO_sec` | 0.70 | --- | 0.72 | 4.8e-07 | --- | 4.547e-07 | 0.06 | _-5%_ | --- | --- | -1% | _-0%_ | 0.71 | --- | weak_pre |
| `E_ref` | 0.50 | 0.25 | 0.26 | 1 | 1.001 | 1.02 | 0.03 | **74%** | 0.06 | _-1%_ | 0% | _-1%_ | 0.2 | --- | artifact |
| `n_Texh` | 0.70 | --- | 0.68 | 1 | --- | 0.9897 | 0.01 | ~5%~ | --- | --- | -0% | _-1%_ | 0.36 | --- | weak_pre |
| `DAMP_50` | 1.00 | --- | 0.98 | 1e+04 | --- | 1.065e+04 | 0.02 | ~5%~ | --- | --- | -0% | _-1%_ | 0.61 | --- | weak_pre |
| `R50_Treg` | 1.00 | --- | 0.98 | 0.31 | --- | 0.2792 | 0.09 | ~4%~ | --- | --- | -0% | _-1%_ | 0.038 | --- | weak_pre, miscal |
| `k_IL1_deg` | 0.50 | --- | 0.51 | 6.93 | --- | 6.502 | 0.07 | _-2%_ | --- | --- | -1% | _-1%_ | 0.33 | --- | weak_pre |
| `k_Cy_clear` | 0.70 | --- | 0.67 | 0.5 | --- | 0.5009 | 0.00 | ~9%~ | --- | --- | 0% | _-1%_ | 0.11 | --- | weak_pre |
| `k_APC_recruit_ID` | 1.00 | --- | 1.01 | 1e+05 | --- | 1.031e+05 | 0.04 | _-3%_ | --- | --- | -1% | _-1%_ | 0.38 | --- | weak_pre |
| `TGFb_baseline` | 0.70 | --- | 0.68 | 0.016 | --- | 0.01469 | 0.09 | ~5%~ | --- | --- | -2% | _-1%_ | 0.29 | --- | weak_pre |
| `k_iCAF_death` | 0.50 | --- | 0.49 | 0.0165 | --- | 0.01682 | 0.03 | ~5%~ | --- | --- | -2% | _-1%_ | 0.31 | --- | weak_pre |
| `k_IL12_Msec` | 0.70 | --- | 0.74 | 5e-13 | --- | 4.961e-13 | 0.01 | _-11%_ | --- | --- | -0% | _-1%_ | 0.062 | --- | weak_pre |
| `k_IL6_deg` | 0.50 | --- | 0.50 | 10 | --- | 9.323 | 0.14 | _-1%_ | --- | --- | -2% | _-1%_ | 0.75 | --- | weak_pre |
| `r_PDL1_IFNg` | 0.70 | --- | 0.72 | 6 | --- | 6.062 | 0.03 | _-6%_ | --- | --- | -1% | _-2%_ | 0.88 | --- | weak_pre |
| `IFNg_50` | 1.00 | --- | 1.01 | 1000 | --- | 971.5 | 0.02 | _-3%_ | --- | --- | -2% | _-2%_ | 0.064 | --- | weak_pre |
| `N_IL2_CD4` | 0.50 | --- | 0.49 | 8.5 | --- | 8.389 | 0.01 | ~3%~ | --- | --- | -2% | _-2%_ | 0.48 | --- | weak_pre |
| `k_PSC_to_iCAF` | 1.00 | --- | 0.97 | 0.2 | --- | 0.1745 | 0.11 | ~6%~ | --- | --- | -4% | _-2%_ | 0.4 | --- | weak_pre |
| `N_div_base` | 0.50 | --- | 0.51 | 2 | --- | 2.281 | 0.24 | _-4%_ | --- | --- | 3% | _-2%_ | 0.037 | --- | weak_pre, miscal |
| `IL10_50` | 0.70 | --- | 0.72 | 8 | --- | 9.908 | 0.27 | _-5%_ | --- | --- | -1% | _-2%_ | 0.29 | --- | weak_pre |
| `APC0_cDC1_LN` | 0.70 | --- | 0.66 | 2.4e+05 | --- | 2.362e+05 | 0.05 | ~11%~ | --- | --- | -1% | _-2%_ | 0.068 | --- |  |
| `K_C2_recruit` | 1.00 | --- | 1.06 | 2.02e+07 | --- | 2.115e+07 | 0.02 | _-11%_ | --- | --- | -1% | _-2%_ | 0.067 | --- | weak_pre |
| `IL2_50_Treg` | 0.50 | --- | 0.49 | 0.32 | --- | 0.3064 | 0.12 | ~3%~ | --- | --- | -2% | _-2%_ | 0.053 | --- | weak_pre |
| `k_APC_mig_ID_LN` | 1.00 | --- | 1.00 | 0.7 | --- | 0.6297 | 0.09 | _-0%_ | --- | --- | -4% | _-3%_ | 0.88 | --- | weak_pre |
| `phi_col_ref` | 0.50 | --- | 0.27 | 0.12 | --- | 0.1427 | 0.33 | **71%** | --- | --- | -3% | _-3%_ | 0.55 | --- | artifact |
| `k_Treg_act` | 1.00 | --- | 0.98 | 5 | --- | 5.004 | 0.01 | ~4%~ | --- | --- | -2% | _-3%_ | 0.23 | --- | weak_pre |
| `k_P1_up_apCAF` | 1.00 | --- | 1.03 | 1.44 | --- | 1.366 | 0.02 | _-6%_ | --- | --- | -4% | _-3%_ | 0.059 | --- | weak_pre |
| `k_IFNg_Tsec` | 0.70 | --- | 0.72 | 4e-12 | --- | 3.702e-12 | 0.03 | _-5%_ | --- | --- | -4% | _-3%_ | 0.71 | --- | weak_pre |
| `k_IFNg_deg` | 0.50 | --- | 0.50 | 7.68 | --- | 7.518 | 0.02 | _-1%_ | --- | --- | -4% | _-3%_ | 0.79 | --- | weak_pre |
| `k_IL10_sec` | 1.00 | --- | 0.99 | 3e-12 | --- | 1.605e-12 | 0.63 | ~3%~ | --- | --- | 2% | _-3%_ | 0.18 | --- | weak_pre |
| `Q_nCD8_thym` | 1.00 | --- | 0.94 | 3e+06 | --- | 3.306e+06 | 0.11 | ~11%~ | --- | --- | -4% | _-3%_ | 0.26 | --- |  |
| `k_vas_growth` | 1.00 | --- | 1.05 | 0.15 | --- | 0.1999 | 0.23 | _-10%_ | --- | --- | -3% | _-3%_ | 0.39 | --- | weak_pre |
| `TGFb_50` | 0.70 | --- | 0.72 | 0.07 | --- | 0.06874 | 0.00 | _-6%_ | --- | --- | -2% | _-4%_ | 0.12 | --- | weak_pre |
| `y_Ag_per_cell` | 1.00 | --- | 1.02 | 1.7e-08 | --- | 1.549e-08 | 0.07 | _-5%_ | --- | --- | -4% | _-4%_ | 0.1 | --- | weak_pre |
| `E_50_Texh` | 0.70 | --- | 0.67 | 4 | --- | 4.321 | 0.09 | ~8%~ | --- | --- | -4% | _-4%_ | 0.0093 | --- | weak_pre, miscal |
| `k_Treg_pro` | 1.20 | --- | 1.18 | 0.05 | --- | 0.04594 | 0.05 | ~3%~ | --- | --- | -4% | _-5%_ | 0.59 | --- | weak_pre |
| `k_IL2_sec` | 1.00 | --- | 1.01 | 1e-11 | --- | 1.467e-11 | 0.38 | _-2%_ | --- | --- | -4% | _-5%_ | 0.31 | --- | weak_pre |
| `k_ArgI_sec` | 0.70 | --- | 0.76 | 1.1e-10 | --- | 1.112e-10 | 0.03 | _-19%_ | --- | --- | -3% | _-5%_ | 0.036 | --- | weak_pre, miscal |
| `f_nTreg` | 0.70 | --- | 0.74 | 0.25 | --- | 0.2517 | 0.01 | _-13%_ | --- | --- | -5% | _-5%_ | 0.79 | --- | weak_pre |
| `k_CCL5_deg` | 0.70 | --- | 0.69 | 1.5 | --- | 1.489 | 0.01 | ~3%~ | --- | --- | -5% | _-5%_ | 0.21 | --- | weak_pre |
| `TGFb_50_Teff` | 0.70 | --- | 0.70 | 0.14 | --- | 0.1338 | 0.08 | ~0%~ | --- | --- | -5% | _-5%_ | 0.76 | --- | weak_pre |
| `k_GMCSF_deg` | 0.50 | --- | 0.51 | 5 | --- | 4.805 | 0.01 | _-2%_ | --- | --- | -4% | _-5%_ | 0.0085 | --- | weak_pre, miscal |
| `k_Treg_CD8_exh` | 1.00 | --- | 1.17 | 0.1 | --- | 0.06355 | 0.49 | _-36%_ | --- | --- | 7% | _-5%_ | 0.67 | --- | weak_pre |
| `vol_qPSCcell` | 0.30 | --- | 0.30 | 1600 | --- | 1588 | 0.04 | ~2%~ | --- | --- | -4% | _-5%_ | 0.21 | --- | weak_pre |
| `k_GVAX_clearance` | 1.00 | --- | 0.99 | 0.1 | --- | 0.106 | 0.00 | ~2%~ | --- | --- | -6% | _-7%_ | 0.054 | --- | weak_pre |
| `IL12_50` | 0.70 | --- | 0.73 | 15 | --- | 14.79 | 0.02 | _-8%_ | --- | --- | -6% | _-7%_ | 0.72 | --- | weak_pre |
| `k_IL2_cons` | 1.50 | --- | 1.52 | 5e-11 | --- | 4.796e-11 | 0.08 | _-2%_ | --- | --- | -6% | _-7%_ | 0.52 | --- | weak_pre |
| `k_TGFb_Tsec` | 0.70 | --- | 0.70 | 1.2e-10 | --- | 1.264e-10 | 0.03 | _-1%_ | --- | --- | -7% | _-9%_ | 0.072 | --- | weak_pre |
| `k_M1_pol` | 1.00 | --- | 1.33 | 0.045 | --- | 0.04693 | 0.09 | _-76%_ | --- | --- | -4% | _-13%_ | 0.011 | --- | weak_pre, miscal |

> **pre** = `pdac_priors.csv` (pre-stage-1 baseline). **S1** = `submodel_priors.yaml` (post-stage-1; empty when the parameter has no stage-1 target). **z (pre/S1)** and **Contr (pre/S1)** are _local_ metrics at the observed data: `|μ_post − μ_ref|/σ_ref` and `1 − (σ_post/σ_ref)²` on posterior samples at x_obs. **Contr global** = mean contraction across `theta_test` ~ prior (from `local_calibration.csv`, fallback `z_score_contraction.csv` median) — identifiability under the prior. **Contr local-shell** = mean contraction across `theta_test_local` (shell near x_obs) from `local_calibration.csv` — identifiability in the neighborhood of the observation. **KS p local** = p-value of KS test on posterior z-scores in the shell around x_obs (`ks_pval_local`) — calibration check; low p ⇒ posterior ranks deviate from uniform, flagged `miscal`. **z̄ SBC** = mean |z-score| over `theta_test ~ prior` (`z_score_abs_mean`) — global bias; values >1 flagged `biased` (posterior mean systematically offset from truth). **`artifact`** flag = single-point posterior at x_obs looks tight (`Contr (pre) ≥ 50%`) but fails to hold up under shell averaging (`Contr local-shell < 20%`) — the concentration is a flow artifact, not genuine identification.

---

## Clinical predictive uncertainty

Posterior-predictive summaries for long-horizon clinical endpoints (OS/DFS landmarks, RECIST 1.1, tumor diameter, TTP). CI95 width → remaining uncertainty; Spearman(posterior, endpoint) → parameters driving that spread.

Inputs: 2000 posterior draws · 3 scenarios (`clinical_progression`, `gvax_neoadjuvant_longterm`, `gvax_nivo_neoadjuvant_longterm`) · 12 endpoints.

**15 / 36** endpoint-scenario pairs have CI95 width ≥ 50% of |median| (broad); **0** are below 10% (tight); **21** are undefined (|median| ≈ 0, so the ratio is meaningless — consult absolute width).

| Scenario | Endpoint | n_ok | p05 | median | p95 | CI95 width | CI95/|med| |
|----------|----------|-----:|----:|-------:|----:|----------:|----------:|
| `clinical_progression` | `dfs_at_12mo` | 1974 | 0 | 0 | 0 | 0 | --- |
| `clinical_progression` | `dfs_at_24mo` | 1974 | 0 | 0 | 0 | 0 | --- |
| `clinical_progression` | `os_at_12mo` | 1974 | 0 | 1 | 1 | 1 | 100% |
| `clinical_progression` | `os_at_24mo` | 1974 | 0 | 0 | 1 | 1 | --- |
| `clinical_progression` | `os_at_36mo` | 1974 | 0 | 0 | 1 | 1 | --- |
| `clinical_progression` | `recist_cr_at_day_90` | 1974 | 0 | 0 | 0 | 0 | --- |
| `clinical_progression` | `recist_pd_at_day_90` | 1974 | 0 | 1 | 1 | 1 | 100% |
| `clinical_progression` | `recist_pr_at_day_90` | 1974 | 0 | 0 | 0 | 0 | --- |
| `clinical_progression` | `recist_sd_at_day_90` | 1974 | 0 | 0 | 1 | 1 | --- |
| `clinical_progression` | `time_to_progression` | 1974 | 39.39 | 73.85 | 163.7 | 124.3 | 168% |
| `clinical_progression` | `tumor_diameter_day_365` | 1772 | 4.544 | 7.187 | 10.22 | 5.673 | 79% |
| `clinical_progression` | `tumor_diameter_day_730` | 528 | 4.3 | 8.539 | 11.35 | 7.05 | 83% |
| `gvax_neoadjuvant_longterm` | `dfs_at_12mo` | 1974 | 0 | 0 | 0 | 0 | --- |
| `gvax_neoadjuvant_longterm` | `dfs_at_24mo` | 1974 | 0 | 0 | 0 | 0 | --- |
| `gvax_neoadjuvant_longterm` | `os_at_12mo` | 1974 | 0 | 1 | 1 | 1 | 100% |
| `gvax_neoadjuvant_longterm` | `os_at_24mo` | 1974 | 0 | 0 | 1 | 1 | --- |
| `gvax_neoadjuvant_longterm` | `os_at_36mo` | 1974 | 0 | 0 | 1 | 1 | --- |
| `gvax_neoadjuvant_longterm` | `recist_cr_at_day_90` | 1974 | 0 | 0 | 0 | 0 | --- |
| `gvax_neoadjuvant_longterm` | `recist_pd_at_day_90` | 1974 | 0 | 1 | 1 | 1 | 100% |
| `gvax_neoadjuvant_longterm` | `recist_pr_at_day_90` | 1974 | 0 | 0 | 0 | 0 | --- |
| `gvax_neoadjuvant_longterm` | `recist_sd_at_day_90` | 1974 | 0 | 0 | 1 | 1 | --- |
| `gvax_neoadjuvant_longterm` | `time_to_progression` | 1974 | 39.39 | 73.85 | 163.7 | 124.3 | 168% |
| `gvax_neoadjuvant_longterm` | `tumor_diameter_day_365` | 1772 | 4.544 | 7.187 | 10.22 | 5.673 | 79% |
| `gvax_neoadjuvant_longterm` | `tumor_diameter_day_730` | 528 | 4.3 | 8.539 | 11.35 | 7.05 | 83% |
| `gvax_nivo_neoadjuvant_longterm` | `dfs_at_12mo` | 1974 | 0 | 0 | 0 | 0 | --- |
| `gvax_nivo_neoadjuvant_longterm` | `dfs_at_24mo` | 1974 | 0 | 0 | 0 | 0 | --- |
| `gvax_nivo_neoadjuvant_longterm` | `os_at_12mo` | 1974 | 0 | 1 | 1 | 1 | 100% |
| `gvax_nivo_neoadjuvant_longterm` | `os_at_24mo` | 1974 | 0 | 0 | 1 | 1 | --- |
| `gvax_nivo_neoadjuvant_longterm` | `os_at_36mo` | 1974 | 0 | 0 | 1 | 1 | --- |
| `gvax_nivo_neoadjuvant_longterm` | `recist_cr_at_day_90` | 1974 | 0 | 0 | 0 | 0 | --- |
| `gvax_nivo_neoadjuvant_longterm` | `recist_pd_at_day_90` | 1974 | 0 | 1 | 1 | 1 | 100% |
| `gvax_nivo_neoadjuvant_longterm` | `recist_pr_at_day_90` | 1974 | 0 | 0 | 0 | 0 | --- |
| `gvax_nivo_neoadjuvant_longterm` | `recist_sd_at_day_90` | 1974 | 0 | 0 | 1 | 1 | --- |
| `gvax_nivo_neoadjuvant_longterm` | `time_to_progression` | 1974 | 40.23 | 77.34 | 256.1 | 215.9 | 279% |
| `gvax_nivo_neoadjuvant_longterm` | `tumor_diameter_day_365` | 1792 | 4.113 | 6.933 | 10.03 | 5.916 | 85% |
| `gvax_nivo_neoadjuvant_longterm` | `tumor_diameter_day_730` | 578 | 3.766 | 8.418 | 11.31 | 7.547 | 90% |


### Driver attribution (top 5 PRCC-significant drivers per endpoint)

| Scenario | Endpoint | Driver (ρ) |
|----------|----------|-----------|
| `clinical_progression` | `dfs_at_12mo` | `k_stroma_support` (-0.14) · `k_C1_growth` (+0.09) · `CD28_CD8X_50` (+0.07) · `f_stroma_max` (-0.06) · `k_APC_mig` (+0.05) |
| `clinical_progression` | `dfs_at_24mo` | `k_stroma_support` (-0.12) · `k_C1_growth` (+0.07) · `k_IL10_sec` (-0.06) · `k_IL2_sec` (+0.05) · `CD28_CD8X_50` (+0.05) |
| `clinical_progression` | `os_at_12mo` | `k_stroma_support` (-0.17) · `k_vas_growth` (+0.14) · `f_stroma_max` (-0.14) · `k_C1_death` (-0.12) · `k_C1_growth` (-0.10) |
| `clinical_progression` | `os_at_24mo` | `k_stroma_support` (-0.26) · `f_stroma_max` (-0.23) · `k_vas_decay` (-0.15) · `rho_collagen` (-0.14) · `k_C1_growth` (+0.13) |
| `clinical_progression` | `os_at_36mo` | `k_stroma_support` (-0.32) · `k_C1_growth` (+0.20) · `k_vas_decay` (-0.18) · `f_stroma_max` (-0.15) · `k_vas_growth` (+0.11) |
| `clinical_progression` | `recist_pd_at_day_90` | `f_stroma_max` (+0.20) · `k_C1_death` (+0.11) · `k_stroma_support` (+0.09) · `k_myCAF_prolif` (+0.08) · `rho_collagen` (+0.08) |
| `clinical_progression` | `recist_sd_at_day_90` | `f_stroma_max` (-0.20) · `k_C1_death` (-0.11) · `k_stroma_support` (-0.09) · `k_myCAF_prolif` (-0.08) · `rho_collagen` (-0.08) |
| `clinical_progression` | `time_to_progression` | `f_stroma_max` (-0.23) · `k_C1_death` (-0.17) · `k_C1_growth` (-0.12) · `k_stroma_support` (-0.10) · `k_vas_decay` (+0.09) |
| `clinical_progression` | `tumor_diameter_day_365` | `f_stroma_max` (+0.28) · `k_stroma_support` (+0.16) · `k_C1_death` (+0.13) · `vol_myCAFcell` (-0.10) · `rho_collagen` (+0.10) |
| `clinical_progression` | `tumor_diameter_day_730` | `k_stroma_support` (+0.38) · `k_C1_growth` (-0.27) · `phi_col_50_Kmax` (+0.13) · `k_myCAF_death` (-0.11) · `k_C1_death` (+0.11) |
| `gvax_neoadjuvant_longterm` | `dfs_at_12mo` | `k_stroma_support` (-0.14) · `k_C1_growth` (+0.09) · `CD28_CD8X_50` (+0.07) · `f_stroma_max` (-0.06) · `k_APC_mig` (+0.05) |
| `gvax_neoadjuvant_longterm` | `dfs_at_24mo` | `k_stroma_support` (-0.12) · `k_C1_growth` (+0.07) · `k_IL10_sec` (-0.06) · `k_IL2_sec` (+0.05) · `CD28_CD8X_50` (+0.05) |
| `gvax_neoadjuvant_longterm` | `os_at_12mo` | `k_stroma_support` (-0.17) · `k_vas_growth` (+0.14) · `f_stroma_max` (-0.14) · `k_C1_death` (-0.12) · `k_C1_growth` (-0.10) |
| `gvax_neoadjuvant_longterm` | `os_at_24mo` | `k_stroma_support` (-0.26) · `f_stroma_max` (-0.23) · `k_vas_decay` (-0.15) · `rho_collagen` (-0.14) · `k_C1_growth` (+0.13) |
| `gvax_neoadjuvant_longterm` | `os_at_36mo` | `k_stroma_support` (-0.32) · `k_C1_growth` (+0.20) · `k_vas_decay` (-0.18) · `f_stroma_max` (-0.15) · `k_vas_growth` (+0.11) |
| `gvax_neoadjuvant_longterm` | `recist_pd_at_day_90` | `f_stroma_max` (+0.20) · `k_C1_death` (+0.11) · `k_stroma_support` (+0.09) · `k_myCAF_prolif` (+0.08) · `rho_collagen` (+0.08) |
| `gvax_neoadjuvant_longterm` | `recist_sd_at_day_90` | `f_stroma_max` (-0.20) · `k_C1_death` (-0.11) · `k_stroma_support` (-0.09) · `k_myCAF_prolif` (-0.08) · `rho_collagen` (-0.08) |
| `gvax_neoadjuvant_longterm` | `time_to_progression` | `f_stroma_max` (-0.23) · `k_C1_death` (-0.17) · `k_C1_growth` (-0.12) · `k_stroma_support` (-0.10) · `k_vas_decay` (+0.09) |
| `gvax_neoadjuvant_longterm` | `tumor_diameter_day_365` | `f_stroma_max` (+0.28) · `k_stroma_support` (+0.16) · `k_C1_death` (+0.13) · `vol_myCAFcell` (-0.10) · `rho_collagen` (+0.10) |
| `gvax_neoadjuvant_longterm` | `tumor_diameter_day_730` | `k_stroma_support` (+0.38) · `k_C1_growth` (-0.27) · `phi_col_50_Kmax` (+0.13) · `k_myCAF_death` (-0.11) · `k_C1_death` (+0.11) |
| `gvax_nivo_neoadjuvant_longterm` | `dfs_at_12mo` | `k_stroma_support` (-0.13) · `k_C1_growth` (+0.07) · `k_C1_death` (-0.06) · `K_M1_phago` (-0.06) · `k_PSC_to_iCAF` (-0.04) |
| `gvax_nivo_neoadjuvant_longterm` | `dfs_at_24mo` | `k_stroma_support` (-0.11) · `k_C1_growth` (+0.07) · `k_C1_death` (-0.06) · `k_IL10_sec` (-0.05) · `CD28_CD8X_50` (+0.05) |
| `gvax_nivo_neoadjuvant_longterm` | `os_at_12mo` | `k_stroma_support` (-0.17) · `f_stroma_max` (-0.13) · `k_vas_growth` (+0.13) · `k_C1_death` (-0.11) · `k_C1_growth` (-0.09) |
| `gvax_nivo_neoadjuvant_longterm` | `os_at_24mo` | `k_stroma_support` (-0.25) · `f_stroma_max` (-0.22) · `rho_collagen` (-0.14) · `k_vas_decay` (-0.13) · `k_vas_growth` (+0.12) |
| `gvax_nivo_neoadjuvant_longterm` | `os_at_36mo` | `k_stroma_support` (-0.31) · `k_C1_growth` (+0.19) · `k_vas_decay` (-0.17) · `f_stroma_max` (-0.14) · `k_vas_growth` (+0.12) |
| `gvax_nivo_neoadjuvant_longterm` | `recist_pd_at_day_90` | `f_stroma_max` (+0.19) · `k_C1_death` (+0.12) · `rho_collagen` (+0.09) · `k_stroma_support` (+0.08) · `K_M1_phago` (+0.07) |
| `gvax_nivo_neoadjuvant_longterm` | `recist_pr_at_day_90` | `rho_Th_max` (+0.05) · `k_iCAF_to_myCAF` (-0.05) · `N_IL2_CD8` (+0.05) · `APC0_cDC2_T` (+0.05) · `k_mAPC_death` (+0.05) |
| `gvax_nivo_neoadjuvant_longterm` | `recist_sd_at_day_90` | `f_stroma_max` (-0.19) · `k_C1_death` (-0.12) · `rho_collagen` (-0.09) · `k_stroma_support` (-0.08) · `K_M1_phago` (-0.07) |
| `gvax_nivo_neoadjuvant_longterm` | `time_to_progression` | `f_stroma_max` (-0.22) · `k_C1_death` (-0.17) · `k_C1_growth` (-0.11) · `k_stroma_support` (-0.09) · `rho_collagen` (-0.09) |
| `gvax_nivo_neoadjuvant_longterm` | `tumor_diameter_day_365` | `f_stroma_max` (+0.26) · `k_stroma_support` (+0.15) · `k_C1_death` (+0.13) · `rho_collagen` (+0.11) · `vol_myCAFcell` (-0.08) |
| `gvax_nivo_neoadjuvant_longterm` | `tumor_diameter_day_730` | `k_stroma_support` (+0.33) · `k_C1_growth` (-0.24) · `phi_col_50_Kmax` (+0.12) · `k_myCAF_death` (-0.12) · `k_IL1_deg` (+0.11) |

> CSV artifacts: `ppc_endpoint_ci.csv` (CI stats) · `ppc_endpoint_correlations.csv` (per-(endpoint, param) Spearman). Paths relative to the report's output dir.

---

## Appendix: Cross-model parameter comparison

Values used for the same parameter across QSPIO cancer models (TNBC, CRC, UM, NSCLC, HCC, PDAC). Parameters where our PDAC value differs substantially from other models may warrant validation.

| Parameter | Ref name | TNBC | CRC | UM | NSCLC | HCC | PDAC (ref) | PDAC (current) | Unit |
|-----------|----------|------|-----|-----|-------|-----|------------|:--------------:|------|
| `E_50_Texh` | `ECM_50_T_exh` | --- | --- | --- | --- | 1000000 | --- | **3.334** | nanomolarity |
| `N_IL2_CD4` |  | 7 - 10 | 8 | 8 | 5 - 11 | 8 | 7 - 10 | 8.5 | dimensionless |
| `N_IL2_CD8` |  | 10 - 12 | 11 | 11 | 9 - 13 | 8 | 10 - 12 | **5.98** | dimensionless |
| `PDL1_C1_baseline` | `C1_PDL1_base` | 5e4 - 2.7e5 | 180000 | 180000 | 5e4 - 2.7e5 | 5e4 - 2.7e5 | 5e4 - 2.7e5 | 1.2e+05 | molecule |
| `TGFb_baseline` | `TGFbase` | 0.016 | 0.02 | 0.016 | 0.016 | 0.016 | 0.016 | 0.016 | nanomolarity |
| `k_ArgI_sec` |  | 0.014 | 0.014 | 0.014 | 0.014 | 0.014 | 0.014 | 1.1e-10 | (mU*microliter)/cell/day |
| `k_C1_growth` |  | 0.0075 (Gompertzia | 0.005 (Logistic) | 0.002 (Logistic) | 0.013 | 0.012 | 0.0066 3 | **0.008104** | 1/day |
| `k_CAF_const` | `k_fib_const` | --- | --- | --- | --- | 2000000 | --- | **2.712e+05** | cell/milliliter |
| `k_CAF_encounter` | `k_fib_rec` | --- | --- | --- | --- | 1000000 | --- | **1.018e+06** | cell/(milliliter*day) |
| `k_CCL2_sec` |  | 1.7e-12 | 1.5e-12 | 1.7e-12 | 1.7e-12 | 1.7e-12 | 1.7e-12 | **1.287e-10** | nanomole/cell/day |
| `k_IFNg_Tsec` |  | 4e-13 | NA | NA | 4e-13 | 4e-13 | 4e-13 | **4.527e-12** | nanomole/cell/day |
| `k_IL10_sec` |  | 3e-12 | NA | 3e-12 | 3e-12 | 3e-12 | 3e-12 | **1.158e-11** | nanomole/cell/day |
| `k_IL12_Msec` |  | 5e-13 | NA | 5e-13 | 5e-13 | 5e-13 | 5e-13 | 5e-13 | nanomole/cell/day |
| `k_IL12_sec` |  | 8.5e-12 | NA | 8.5e-12 | 8.5e-12 | 8.5e-12 | 8.5e-12 | **7.439e-11** | nanomole/cell/day |
| `k_M1_pol` |  | 0.045 | NA | 0.001 | 0.02 | 0.02 | 0.05 18 | **0.03409** | 1/day |
| `k_MDSC_rec` | `k_MDSC_mig` | 11000 | 1.2 (1/day) | 11000 | 2000 | 25000 | 21000 11 | **9.865e+04** | cell/(milliliter*day) |
| `k_Mac_rec` | `k_Mac_mig` | 170000 | NA | 170000 | 200000 | 170000 | 175000 17 | **9.238e+05** | cell/(milliliter*day) |
| `k_NO_sec` |  | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | nanomole/cell/day |
| `k_TGFb_Msec` |  | 2e-11 | NA | 2e-11 | 2e-11 | 2e-11 | 2e-11 | 2e-11 | nanomole/cell/day |
| `k_TGFb_Tsec` |  | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | **1.168e-11** | nanomole/cell/day |
| `k_Th_to_Treg` | `k_Th_Treg` | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | 1/day |
| `k_col_deg` | `k_ECM_deg` | --- | --- | --- | --- | 0.035 | --- | **0.004225** | 1/day |
| `k_col_myCAF_sec` | `k_ECM_CAF_sec` | --- | --- | --- | --- | 3.45e-06 | --- | **1.187e-08** | nanomole/cell/day |
| `k_myCAF_death` | `k_CAF_death` | --- | --- | --- | --- | 0.0165 | --- | **0.03246** | 1/day |
| `k_qpsc_death` | `k_fib_death` | --- | --- | --- | --- | 0.0165 | --- | 0.0165 | 1/day |
| `k_vas_Msec` |  | 1.7e-05 | NA | 1.7e-05 | 1.7e-05 | 1.7e-05 | 1.7e-05 | 1.7e-05 | picogram/cell/day |
| `n_CD4_clones` | `n_T1_clones` | 63 | 63 | 17 | 92 | 100 | 21-208 16 | **168.1** | dimensionless |
| `n_CD8_clones` | `n_T0_clones` | 63 | 63 | 17 | 100 | 100 | 63 9 | **14.22** | dimensionless |
| `q_CD8_T_in` | `q_T0_T_in` | 5.8e-05 | 5.8e-05 | 0.000145 | 0.000145 | 0.00069 | 2.5-6.5% 14 | **0.0003946** | 1/(centimeter^3*minute) |
| `q_Treg_T_in` | `q_T1_T_in` | 5.8e-05 | 5.8e-05 | 0.000145 | 0.000145 | 0.0005973 | 0.0001305 | **0.0001131** | 1/(centimeter^3*minute) |
| `vol_myCAFcell` | `vol_CAFcell` | --- | --- | --- | --- | 1600 | --- | 1600 | micrometer^3/cell |
| `vol_qPSCcell` | `vol_Fibcell` | --- | --- | --- | --- | 1600 | --- | 1600 | micrometer^3/cell |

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
| `T_CD28_total` | 184000 | 184000 | 184000 | 184000 | 184000 | 184000 | molecule |
| `T_CTLA4_syn` | 8000 | 8000 | 8000 | 8000 | 8000 | 8000 | molecule |
| `T_PD1_total` | 1.2e4 - 6.2e4 | 62000 | 62000 | 1.2e4 - 6.2e4 | 1.2e4 - 6.2e4 | 0-400 19 | molecule |
| `T_PDL1_total` | 79980 | 186000 | 186000 | 79980 | 79980 | 79980 | molecule |
| `V_LN` | 1112.647398 | 1112.647398 | 1112.647398 | 1374.4467859455344 | 50000 | 916.2979-1357.58 6 | millimeter^3 |
| `Ve_T` | 0.37 | 0.37 | 0.37 | 0.75 | 1 | 0.017-0.529 | dimensionless |
| `gamma_T_TCE` | NA | 0.522 | 0.522 | --- | --- | --- | dimensionless |
| `gamma_T_aCTLA4` | 0.522 | NA | NA | 0.2 | 0.718 | 0.446-0.918 | dimensionless |
| `gamma_T_aPD1` | 0.522 | NA | NA | 0.2 | 0.718 | 0.446-0.918 | dimensionless |
| `gamma_T_aPDL1` | 0.522 | 0.522 | NA | 0.2 | 0.718 | 0.446-0.918 | dimensionless |
| `initial_tumour_diameter` | 2.5 | 2 | 1.1 | 2.64 | 5 | 1.43-3.03 9 | centimeter |
| `k_ECM_fib_sec` | --- | --- | --- | --- | 1.15e-06 | --- | nanomole/cell/day |
| `k_IFNg_Thsec` | 80.29521142666667 | 4E-13 (nanomole/ce | 5E-13 (nanomole/ce | 80.29521142666667 | 80.29521142666667 | 80.29521142666667 | 1/day |
| `k_P0_d1` | 1e-07 | 1e-07 | 1e-07 | 1e-07 | --- | 1e-07 | molarity |
| `k_P1_d1` | 27 | 10 | 10 | 40 | 40 | 100 8 | nanomolarity |
| `k_caf_tran` | --- | --- | --- | --- | 0.2 | --- | 1/day |
| `k_in_PDL1` | 1 | 1 | 1 | 1 | 1 | 1 | 1/day |
| `k_out_PDL1` | 50000 | 50000 | 50000 | 50000 | 50000 | 50000 | molecule/day |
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
