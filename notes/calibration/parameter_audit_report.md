# Parameter Coverage Audit

**[===========---------] 117/218 parameters covered (54%)**

> PRCC rankings are stale or missing. Run `python workflows/prcc_sensitivity.py` to update.

---

## What should I extract next?

Ranked by impact (sigma × PRCC × effective-coverage). **#obs** = count of observables where this param is PRCC-significant (informs where to look for constraining data). **S1 eff** = how much submodel inference actually contracted the posterior from the prior; low values mean the existing target is ineffective and the param re-enters the priority list.

### New target — literature extraction

| # | Parameter | Type | Sigma | PRCC | #obs | Targets | Score | Models |
|--:|-----------|------|------:|-----:|----:|:-------:|------:|-------:|
| 1 | `f_active_TGFb` | fraction | 1.50 |  | --- | --- | 0.45 | --- |
| 2 | `k_Treg_pro` | proliferation | 1.20 |  | --- | --- | 0.36 | --- |
| 3 | `q_nTreg_LN_in` | trafficking | 1.20 |  | --- | --- | 0.36 | --- |
| 4 | `q_nTreg_P_out` | trafficking | 1.20 |  | --- | --- | 0.36 | --- |
| 5 | `k_CCR5_Treg_rec` | trafficking | 1.20 |  | --- | --- | 0.36 | --- |
| 6 | `K_apCAF_Treg` | rate | 1.20 |  | --- | --- | 0.36 | --- |
| 7 | `P1_50_apCAF` | EC50 | 1.20 |  | --- | --- | 0.36 | --- |
| 8 | `K_stiff_niche` | rate | 1.00 |  | --- | --- | 0.30 | --- |
| 9 | `R50_Treg` | rate | 1.00 |  | --- | --- | 0.30 | --- |
| 10 | `k_XCL1_NK` | rate | 1.00 |  | --- | --- | 0.30 | --- |
| 11 | `XCL1_50_cDC1` | EC50 | 1.00 |  | --- | --- | 0.30 | --- |
| 12 | `DAMP_50` | EC50 | 1.00 |  | --- | --- | 0.30 | --- |
| 13 | `k_Treg_act` | activation | 1.00 |  | --- | --- | 0.30 | --- |
| 14 | `PDL1_C1_baseline` | rate | 1.00 |  | --- | --- | 0.30 | 6/6 |
| 15 | `Q_nTreg_thym` | rate | 1.00 |  | --- | --- | 0.30 | --- |
| 16 | `Q_nCD8_thym` | rate | 1.00 |  | --- | --- | 0.30 | --- |
| 17 | `K_C2_recruit` | rate | 1.00 |  | --- | --- | 0.30 | --- |
| 18 | `k_GVAX_clearance` | rate | 1.00 |  | --- | --- | 0.30 | --- |
| 19 | `k_GMCSF_prod` | rate | 1.00 |  | --- | --- | 0.30 | --- |
| 20 | `k_APC_recruit_ID` | rate | 1.00 |  | --- | --- | 0.30 | --- |
| | *...81 more* | | | | | |

### Improve existing — ineffective target (S1 eff < 30%)

These params have at least one submodel target, but stage-1 inference barely moved the posterior. Likely causes: target is wrong, forward-model code is wrong, or the prior needs widening. Extract new data, re-audit existing target, or widen the prior — not the same action as the *new target* list above.

| # | Parameter | Type | Sigma | PRCC | #obs | Targets | S1 eff | Score | Models |
|--:|-----------|------|------:|-----:|----:|:-------:|-----:|------:|-------:|
| 1 | `IL1_50` | EC50 | 1.52 (S1) |  | --- | 4 | 0% | 0.45 | --- |
| 2 | `k_MMP_M2` | rate | 1.20 (S1) |  | --- | 1 | 0% | 0.36 | --- |
| 3 | `k_apCAF_prolif` | proliferation | 1.09 (S1) |  | --- | 1 | 0% | 0.33 | --- |
| 4 | `k_CD8_exh_death` | death | 1.01 (S1) |  | --- | 1 | 0% | 0.30 | --- |
| 5 | `k_CAF_encounter` | rate | 1.00 (S1) |  | --- | 1 | 0% | 0.30 | 1/6 |
| 6 | `ArgI_50_Treg` | EC50 | 1.00 (S1) |  | --- | 1 | 0% | 0.30 | --- |
| 7 | `TGFb_50_IL1R1` | EC50 | 0.84 (S1) |  | --- | 1 | 0% | 0.25 | --- |
| 8 | `n_IL1` | count | 0.79 (S1) |  | --- | 2 | 0% | 0.24 | --- |
| 9 | `TGFb_50` | EC50 | 1.12 (S1) |  | --- | 1 | 0% | 0.24 | --- |
| 10 | `E_50_Texh` | EC50 | 0.76 (S1) |  | --- | 2 | 0% | 0.23 | 1/6 |
| 11 | `k_myCAF_death` | death | 1.04 (S1) |  | --- | 1 | 0% | 0.22 | 1/6 |
| 12 | `rho_Th_max` | fraction | 0.71 (S1) |  | --- | 1 | 0% | 0.21 | --- |
| 13 | `TGFb_50_col_sec` | EC50 | 0.71 (S1) |  | --- | 1 | 0% | 0.21 | --- |
| 14 | `TGFb_50_NK` | EC50 | 0.97 (S1) |  | --- | 1 | 0% | 0.20 | --- |
| 15 | `k_CD8_death` | death | 0.64 (S1) |  | --- | 1 | 0% | 0.19 | --- |
| | *...29 more* | | | | | |

### Low-hanging fruit

EC50s → `direct_fit` (Hill curve from dose-response). Secretion rates → `batch_accumulation` (ELISA).

| Parameter | Type | Sigma | PRCC | Units |
|-----------|------|------:|-----:|-------|
| `IL1_50` | EC50 | 1.52 |  | nanomolarity |
| `P1_50_apCAF` | EC50 | 1.20 |  | molarity |
| `ArgI_50_Treg` | EC50 | 1.00 |  | nanomolarity |
| `XCL1_50_cDC1` | EC50 | 1.00 |  | nanomolarity |
| `DAMP_50` | EC50 | 1.00 |  | cell/day |
| `EC50_P1_mature` | EC50 | 1.00 |  | nanomolarity |
| `IL10_50_NK` | EC50 | 1.00 |  | nanomolarity |
| `TGFb_50_IL1R1` | EC50 | 0.84 |  | nanomolarity |
| `TGFb_50` | EC50 | 1.12 |  | nanomolarity |
| `E_50_Texh` | EC50 | 0.76 |  | dimensionless |
| `TGFb_50_col_sec` | EC50 | 0.71 |  | nanomolarity |
| `CCL2_50` | EC50 | 0.70 |  | nanomolarity |
| `k_TGFb_Msec` | secretion | 0.70 |  | nanomole/cell/day |
| `k_IL12_Msec` | secretion | 0.70 |  | nanomole/cell/day |
| `k_NO_sec` | secretion | 0.70 |  | nanomole/cell/day |

### Parameter group gaps

Extracting one member constrains the whole group via partial pooling.

| Group | Coverage | Still needed |
|-------|:--------:|-------------|
| CAF_death_rates | 1/4 | `k_qpsc_death`, `k_iCAF_death`, `k_apCAF_death` |
| IL6_EC50s | 2/3 | `IL6_50_iCAF` |

*Remaining by type: **rate** 59 | **EC50** 43 | **secretion** 24 | **death** 16 | **degradation** 15 | **trafficking** 14 | **count** 12 | **fraction** 11 | **proliferation** 8 | **biophysical** 5 | **exhaustion** 4 | **activation** 3 | **polarization** 2 | **killing** 2*

---

## Are my existing targets working?

### Inference DAG

![Inference DAG](parameter_audit_report_files/inference_dag.svg)

### Weak targets

These have submodel targets but the data barely moved the prior. The target may be uninformative, or the translation sigma is too large.

| Parameter | Contraction | Targets |
|-----------|:-----------:|---------|
| `k_apCAF_death` | -440% |  |
| `k_iCAF_death` | -439% |  |
| `k_qpsc_death` | -319% |  |
| `TGFb_50` | -157% | TGFb_50 |
| `IL1_50` | -131% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023, IL1_50, caf_interconversion_biffi2019 |
| `TGFb_50_NK` | -93% | TGFb_50_NK |
| `k_CD8_death` | -64% | k_CD8_basal_exh |
| `TGFb_50_APC` | -60% | TGFb_50_APC_PDAC_deriv001 |
| `TGFb_50_IL1R1` | -43% | caf_interconversion_biffi2019 |
| `IL6_50_M2` | -36% | IL6_50_M2_fernando2014 |
| `IL6_50_iCAF` | -35% |  |
| `IL6_50_MDSC` | -35% | IL6_50_MDSC |
| `n_IL1` | -26% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023 |
| `k_apCAF_prolif` | -18% | k_apCAF_prolif |
| `E_50_Texh` | -17% | E_50_Texh_IFNg_saitakis2017, E_50_Texh_TNFa_saitakis2017 |
| `k_myCAF_death` | -8% | k_myCAF_death_kisseleva2012 |
| `rho_Th_max` | -3% | rho_Th_max_ihc_karakhanova2015 |
| `TGFb_50_col_sec` | -2% | TGFb_50_col_sec |
| `TGFb_50_Teff` | -2% | TGFb_50_Teff |
| `k_CD8_exh_death` | -1% | k_CD8_exh_death |
| `k_CAF_encounter` | -1% | k_CAF_encounter |
| `k_MMP_M2` | -1% | k_MMP_M2 |
| `ArgI_50_Treg` | -0% | ArgI_50_Treg |
| `IL10_50_NK` | 0% | IL10_50_NK |
| `IFNg_50_CXCL9` | 0% | ifng_50_cxcl9_antonelli2010 |
| `k_cell_clear` | 1% | k_cell_clear |
| `IL12_50` | 3% | IL12_50 |
| `n_T_expansion_burst` | 3% | n_T_expansion_burst_Butz1998 |
| `k_CD8_basal_exh` | 3% | k_CD8_basal_exh |
| `k_iCAF_to_myCAF` | 4% | caf_interconversion_biffi2019, k_myCAF_to_iCAF |
| `k_APC_mature_ID` | 5% | k_APC_mature_ID_dc_maturation_kinetics |
| `n_Texh` | 5% | E_50_Texh_IFNg_saitakis2017, E_50_Texh_TNFa_saitakis2017 |
| `k_CXCL12_deg` | 5% | k_CXCL12_sec_cancer, k_CXCL12_sec_iCAF_PDAC_deriv001, k_CXCL12_sec_iCAF_PDAC_deriv002 |
| `k_stroma_support` | 6% | k_stroma_support |
| `E_50_fib` | 7% | E_50_fib_YAP_chang2025 |
| `k_T_activation_per_APC` | 8% | k_T_activation_per_APC |
| `n_stiff` | 9% | stiffness_collagen_power_law_rubiano2018 |
| `IL2_50_Treg` | 10% | k_IL2_cons |

> Joint MCMC had **47 divergences** — may indicate prior-model conflict.

### Posterior predictive coverage

**241/282** observables covered by 95% CI (85%)

![PPC Histograms](parameter_audit_report_files/ppc_coverage.png)

### Contraction summary

| Parameter | Prior Sigma | Post Sigma | Median | Contraction | n_eff | r_hat |
|-----------|:----------:|:---------:|-------:|:-----------:|------:|------:|
| `k_PSC_to_apCAF` | 1.00 | 0.01 | 0.05185 | **100%** | --- | --- |
| `k_PSC_to_myCAF` | 1.00 | 0.05 | 0.1405 | **100%** | --- | --- |
| `k_myCAF_prolif` | 1.00 | 0.21 | 0.7714 | **95%** | 4243 | 1.000 |
| `k_CCL5_sec_iCAF` | 1.20 | 0.27 | 5.579e-10 | **95%** | 4865 | 1.000 |
| `N_IL2_CD8` | 0.50 | 0.16 | 5.98 | **90%** | 2657 | 1.000 |
| `APC0_cDC2_T` | 0.70 | 0.23 | 5.544e+05 | **89%** | 2735 | 1.001 |
| `k_mAPC_death` | 1.20 | 0.42 | 1 | **88%** | 4910 | 1.001 |
| `n_CD8_clones` | 0.70 | 0.25 | 14.22 | **87%** | 2771 | 1.001 |
| `TGFb_50_CAF_act` | 0.70 | 0.26 | 0.009255 | **86%** | --- | --- |
| `k_APC_death` | 0.70 | 0.26 | 0.1947 | **86%** | --- | --- |
| `k_vas_Csec` | 0.70 | 0.27 | 0.002168 | **85%** | 2535 | 1.000 |
| `k_col_deg` | 1.20 | 0.50 | 0.004151 | **83%** | 7458 | 1.000 |
| `n_pore` | 0.50 | 0.22 | 3.464 | **80%** | 4656 | 1.000 |
| `k_CAF_const` | 1.00 | 0.45 | 2.723e+05 | **80%** | 7237 | 1.000 |
| `k_stiff_CD8_exh` | 1.00 | 0.46 | 0.05293 | **79%** | 6159 | 1.000 |
| `k_Treg_death` | 1.20 | 0.55 | 0.05693 | **79%** | 7774 | 1.000 |
| `k_CXCL12_sec_iCAF` | 1.20 | 0.56 | 2.552e-10 | **78%** | 9460 | 1.000 |
| `d_crit_T` | 0.50 | 0.23 | 4.643 | **78%** | 4249 | 1.000 |
| `k_CXCL12_sec_cancer` | 1.20 | 0.57 | 8.577e-11 | **78%** | 8781 | 1.000 |
| `k_vas_myCAF_sec` | 1.00 | 0.49 | 0.006392 | **76%** | 4955 | 1.000 |
| `k_C_CD8_exh` | 1.00 | 0.49 | 0.02761 | **76%** | 1984 | 1.001 |
| `E_ref` | 0.50 | 0.25 | 0.9966 | **75%** | 7288 | 1.000 |
| `phi_col_ref` | 0.50 | 0.26 | 0.1366 | **74%** | 4780 | 1.000 |
| `CXCL12_50_Texcl` | 1.20 | 0.63 | 6.182 | **73%** | 2447 | 1.000 |
| `VEGF_norm_50` | 1.00 | 0.53 | 2.609e+04 | **72%** | 2513 | 1.000 |
| `q_nCD8_P_out` | 1.20 | 0.64 | 10.9 | **71%** | 1329 | 1.001 |
| `k_col_myCAF_sec` | 1.20 | 0.65 | 1.187e-08 | **70%** | 4821 | 1.001 |
| `k_IL2_cons` | 1.50 | 0.83 | 3.003e-11 | **70%** | 4392 | 1.000 |
| `k_IL1_sec` | 1.00 | 0.56 | 4.461e-11 | **69%** | 4472 | 1.001 |
| `q_CD8_T_in` | 1.20 | 0.68 | 0.0003947 | **68%** | 6422 | 1.000 |
| `k_nCD8_death` | 1.20 | 0.68 | 0.001043 | **68%** | 7085 | 1.000 |
| `k_nTreg_death` | 1.20 | 0.68 | 0.001155 | **67%** | 7294 | 1.000 |
| `rho_Treg_max` | 1.00 | 0.57 | 2.65e+07 | **67%** | 2665 | 1.000 |
| `k_TGFb_sec_myCAF` | 1.50 | 0.87 | 2.057e-08 | **66%** | 2576 | 1.001 |
| `k_iCAF_prolif` | 1.00 | 0.58 | 0.2384 | **66%** | 6238 | 1.000 |
| `k_IFNg_Tsec` | 0.70 | 0.42 | 4.527e-12 | **65%** | 2738 | 1.001 |
| `q_Treg_T_in` | 1.20 | 0.73 | 0.0001129 | **63%** | 4617 | 1.000 |
| `IL2_50` | 0.50 | 0.31 | 0.308 | **60%** | 2584 | 1.000 |
| `CXCL9_50_Trec` | 0.70 | 0.44 | 1.246 | **60%** | 6867 | 1.000 |
| `k_M1_phago` | 0.70 | 0.44 | 0.472 | **60%** | 7351 | 1.000 |
| `phi_col_50_Kmax` | 0.70 | 0.45 | 1.557 | **59%** | 2441 | 1.001 |
| `k_M2_pol` | 1.00 | 0.64 | 0.233 | **59%** | 7406 | 1.000 |
| `k_C1_growth` | 0.70 | 0.45 | 0.008104 | **58%** | 2687 | 1.001 |
| `d_pore_ref` | 0.50 | 0.32 | 4.047 | **58%** | 7632 | 1.000 |
| `k_IL10_sec` | 1.00 | 0.65 | 1.158e-11 | **58%** | 2469 | 1.000 |
| `k_APC_mig` | 1.20 | 0.79 | 1.311 | **57%** | 4906 | 1.000 |
| `k_IL2_sec` | 1.00 | 0.66 | 2.283e-11 | **56%** | 2643 | 1.000 |
| `k_IL12_sec` | 0.70 | 0.47 | 7.429e-11 | **55%** | 2700 | 1.000 |
| `k_TGFb_Tsec` | 0.70 | 0.47 | 1.169e-11 | **55%** | 2007 | 1.001 |
| `IFNg_50` | 1.00 | 0.69 | 1092 | **53%** | 2516 | 1.001 |
| `q_nCD8_LN_in` | 1.20 | 0.83 | 0.0689 | **52%** | 2477 | 1.001 |
| `EC50_GMCSF` | 1.10 | 0.76 | 0.00299 | **52%** | 2648 | 1.000 |
| `k_PSC_to_iCAF` | 1.00 | 0.69 | 0.01092 | **52%** | --- | --- |
| `k_NK_kill` | 0.93 | 0.65 | 5.625 | **52%** | 2470 | 1.000 |
| `CD28_CD8X_50` | 1.00 | 0.70 | 160.2 | **52%** | 6925 | 1.000 |
| `k_Th_pro_tumor` | 0.80 | 0.56 | 0.172 | **51%** | 4735 | 1.001 |
| `APC0_cDC1_T` | 0.70 | 0.49 | 5.05e+05 | **51%** | 2727 | 1.000 |
| `k_APC_mat_cDC1` | 0.70 | 0.51 | 3.254 | 47% | 2625 | 1.000 |
| `VEGF_50` | 0.70 | 0.52 | 2055 | 45% | 2464 | 1.001 |
| `k_Mac_death` | 0.70 | 0.52 | 0.007739 | 45% | 10255 | 1.000 |
| `IL10_50` | 0.70 | 0.52 | 7.218 | 44% | 2585 | 1.000 |
| `f_col_basal` | 0.50 | 0.38 | 0.5943 | 43% | 5436 | 1.000 |
| `k_Treg_pro_tumor` | 0.70 | 0.53 | 0.135 | 43% | 4617 | 1.000 |
| `k_CCL2_sec` | 0.70 | 0.53 | 1.289e-10 | 43% | 2575 | 1.000 |
| `k_Mac_rec` | 0.70 | 0.54 | 9.084e+05 | 41% | 9736 | 1.000 |
| `k_IL2_deg` | 0.77 | 0.60 | 0.0922 | 39% | 2760 | 1.001 |
| `k_C1_death` | 0.70 | 0.55 | 0.0052 | 38% | 4878 | 1.000 |
| `k_CD8_pro` | 0.50 | 0.40 | 1.13 | 37% | 5708 | 1.000 |
| `f_stroma_max` | 0.70 | 0.56 | 2.415 | 36% | 2648 | 1.000 |
| `k_IL6_sec_iCAF` | 0.70 | 0.56 | 9.362e-11 | 35% | 6760 | 1.000 |
| `k_vas_growth` | 1.00 | 0.81 | 0.1297 | 35% | 2607 | 1.000 |
| `K_M1_phago` | 1.00 | 0.82 | 1.581 | 33% | 7605 | 1.000 |
| `f_IL6_iCAF` | 0.70 | 0.58 | 1.637 | 31% | 6036 | 1.000 |
| `n_fib` | 0.70 | 0.59 | 0.4783 | 29% | 4428 | 1.001 |
| `k_IL6_deg` | 0.50 | 0.43 | 5.065 | 26% | 8557 | 1.000 |
| `k_MDSC_rec` | 0.70 | 0.61 | 9.865e+04 | 23% | 10274 | 1.000 |
| `k_MDSC_death` | 0.70 | 0.62 | 0.02469 | 21% | 8561 | 1.000 |
| `k_IL1_deg` | 0.50 | 0.45 | 2.702 | ~18%~ | 4849 | 1.001 |
| `n_CD4_clones` | 1.20 | 1.10 | 161.9 | ~17%~ | 2063 | 1.000 |
| `k_M1_pol` | 1.00 | 0.92 | 0.03368 | ~16%~ | 7090 | 1.000 |
| `k_myCAF_to_iCAF` | 0.70 | 0.66 | 0.04931 | ~11%~ | 4739 | 1.000 |
| `k_vas_decay` | 1.00 | 0.95 | 0.003947 | ~10%~ | 2163 | 1.000 |
| `k_Treg_CD8_exh` | 1.00 | 0.95 | 0.08763 | ~10%~ | 3557 | 1.000 |
| `IL2_50_Treg` | 0.50 | 0.48 | 0.3425 | ~10%~ | 4473 | 1.000 |
| `n_stiff` | 0.50 | 0.48 | 1.54 | ~9%~ | 4150 | 1.001 |
| `k_T_activation_per_APC` | 1.00 | 0.96 | 0.0001247 | ~8%~ | 4442 | 1.000 |
| `E_50_fib` | 0.70 | 0.67 | 5.715 | ~7%~ | 6457 | 1.000 |
| `k_stroma_support` | 0.70 | 0.68 | 0.996 | ~6%~ | 4873 | 1.000 |
| `k_CXCL12_deg` | 0.50 | 0.49 | 1.705 | ~5%~ | 11667 | 1.000 |
| `n_Texh` | 0.70 | 0.68 | 0.4945 | ~5%~ | 5406 | 1.000 |
| `k_APC_mature_ID` | 0.85 | 0.83 | 2.808 | ~5%~ | 2289 | 1.001 |
| `k_iCAF_to_myCAF` | 1.00 | 0.98 | 0.09895 | ~4%~ | 5200 | 1.000 |
| `k_CD8_basal_exh` | 1.00 | 0.98 | 0.05042 | ~3%~ | 4954 | 1.000 |
| `n_T_expansion_burst` | 0.70 | 0.69 | 798.8 | ~3%~ | 6375 | 1.000 |
| `IL12_50` | 0.70 | 0.69 | 14.39 | ~3%~ | 6395 | 1.000 |
| `k_cell_clear` | 1.00 | 1.00 | 0.1032 | ~1%~ | 2500 | 1.000 |
| `IFNg_50_CXCL9` | 0.70 | 0.70 | 0.0004991 | ~0%~ | 7920 | 1.000 |
| `IL10_50_NK` | 1.00 | 1.00 | 0.009895 | ~0%~ | 6335 | 1.000 |
| `ArgI_50_Treg` | 1.00 | 1.00 | 0.3556 | _-0%_ | 6301 | 1.000 |
| `k_MMP_M2` | 1.20 | 1.20 | 1.12e-08 | _-1%_ | 5962 | 1.000 |
| `k_CAF_encounter` | 1.00 | 1.00 | 1.02e+06 | _-1%_ | 5926 | 1.000 |
| `k_CD8_exh_death` | 1.00 | 1.01 | 0.1685 | _-1%_ | 4787 | 1.000 |
| `TGFb_50_Teff` | 0.70 | 0.71 | 0.04421 | _-2%_ | 5480 | 1.000 |
| `TGFb_50_col_sec` | 0.70 | 0.71 | 0.07258 | _-2%_ | 5384 | 1.000 |
| `rho_Th_max` | 0.70 | 0.71 | 8.851e+06 | _-3%_ | 2463 | 1.000 |
| `k_myCAF_death` | 1.00 | 1.04 | 0.03078 | _-8%_ | 6047 | 1.000 |
| `E_50_Texh` | 0.70 | 0.76 | 3.294 | _-17%_ | 6980 | 1.000 |
| `k_apCAF_prolif` | 1.00 | 1.09 | 0.05428 | _-18%_ | --- | --- |
| `n_IL1` | 0.70 | 0.79 | 0.3135 | _-26%_ | 1928 | 1.000 |
| `IL6_50_MDSC` | 0.70 | 0.81 | 0.01589 | _-35%_ | 7544 | 1.000 |
| `IL6_50_iCAF` | 0.70 | 0.81 | 0.01549 | _-35%_ | 7425 | 1.000 |
| `IL6_50_M2` | 0.70 | 0.82 | 0.01565 | _-36%_ | 7548 | 1.000 |
| `TGFb_50_IL1R1` | 0.70 | 0.84 | 0.06421 | _-43%_ | --- | --- |
| `TGFb_50_APC` | 0.70 | 0.89 | 0.01823 | _-60%_ | 6063 | 1.000 |
| `k_CD8_death` | 0.50 | 0.64 | 0.1717 | _-64%_ | 6445 | 1.000 |
| `TGFb_50_NK` | 0.70 | 0.97 | 0.02043 | _-93%_ | 6887 | 1.000 |
| `IL1_50` | 1.00 | 1.52 | 0.01139 | _-131%_ | --- | --- |
| `TGFb_50` | 0.70 | 1.12 | 0.03067 | _-157%_ | 5727 | 1.000 |
| `k_qpsc_death` | 0.50 | 1.02 | 0.01619 | _-319%_ | 5560 | 1.000 |
| `k_iCAF_death` | 0.50 | 1.16 | 0.02623 | _-439%_ | 6697 | 1.000 |
| `k_apCAF_death` | 0.50 | 1.16 | 0.02641 | _-440%_ | 6499 | 1.000 |

### Prior vs posterior marginals

![Prior vs posterior marginals](parameter_audit_report_files/prior_vs_posterior_marginals.png)

---

## Component diagnostics

**85 components** (81 NUTS, 4 NPE) — **47 total divergences** — **241/282** PPC observables covered

### Components with issues

**NUTS components:**

| Params | Divergences | PPC | Parameters |
|:------:|:-----------:|:---:|-----------|
| 3 | **33** | 3/3 | `E_50_Texh`, `k_stiff_CD8_exh`, `n_Texh` |
| 5 | **5** | 12/12 | `K_well`, `k_iCAF_prolif`, `k_myCAF_prolif`, `k_qPSC_prolif`, `n_logistic` |
| 13 | **3** | 6/8 | `Emax_IL6_MDSC`, `IL6_50_M2`, `IL6_50_M2__z`, `IL6_50_MDSC`, `IL6_50_MDSC__z`, `IL6_50_iCAF`, +7 more |
| 3 | **3** | 3/3 | `f_M2_eff`, `k_MMP_M2`, `k_col_deg` |
| 4 | **1** | 6/6 | `E_ref`, `d_pore_ref`, `n_stiff`, `phi_col_ref` |
| 1 | **1** | 1/1 | `n_CD4_clones` |
| 4 | **1** | 3/6 | `E_50_Texh`, `IFNg_max`, `TNFa_max`, `n_Texh` |
| 2 | 0 | 5/6 | `k_CCL5_deg_invitro`, `k_CCL5_sec_iCAF` |
| 6 | 0 | 0/2 | `H_CCL2_MDSC_eff`, `H_IL6_MDSC_eff`, `k_MDSC_death`, `k_MDSC_rec`, `r_LLC_B16`, `total_cell_density` |
| 2 | 0 | 2/3 | `d_crit_T`, `n_pore` |
| 1 | 0 | 0/1 | `k_IL12_sec` |
| 1 | 0 | 0/1 | `k_TGFb_Tsec` |
| 10 | 0 | 0/1 | `CAF_death_rates__base`, `CAF_death_rates__tau`, `k_apCAF_death`, `k_apCAF_death__z`, `k_iCAF_death`, `k_iCAF_death__z`, +4 more |
| 3 | 0 | 2/3 | `IL1_50`, `max_iCAF_induction`, `n_IL1_iCAF` |
| 6 | 0 | 2/4 | `k_Treg_death`, `k_nCD8_death`, `k_nCD8_death__z`, `k_nTreg_death`, `k_nTreg_death__z`, `naive_T_death_rates__base` |
| 12 | 0 | 7/9 | `TGFb_50`, `TGFb_50_APC`, `TGFb_50_APC__z`, `TGFb_50_NK`, `TGFb_50_NK__z`, `TGFb_50_Teff`, +6 more |
| 3 | 0 | 3/4 | `k_CAF_const`, `k_CAF_encounter`, `psc_frac_scale` |
| 1 | 0 | 0/1 | `k_cell_clear` |
| 4 | 0 | 4/6 | `CXCL8_fold_max`, `IL1_50`, `IL6_fold_max`, `n_IL1` |
| 9 | 0 | 4/5 | `CXCL12_secretion_rates__base`, `k_CXCL12_deg`, `k_CXCL12_sec_cancer`, `k_CXCL12_sec_cancer__z`, `k_CXCL12_sec_iCAF`, `k_CXCL12_sec_iCAF__z`, +3 more |
| 4 | 0 | 5/8 | `IL10_50_NK`, `NK_IFNg_max_foldchange`, `NK_cytotox_max_foldchange`, `n_IL10_NK` |
| 6 | 0 | 10/11 | `K_M1_phago`, `alpha_Hepa`, `alpha_Huh7`, `beta_pdac_phago`, `k_M1_phago`, `logit_H_Mac_C` |
| 3 | 0 | 2/3 | `E_50_fib`, `YAP_max`, `n_fib` |
| 2 | 0 | 2/3 | `k_iCAF_to_myCAF`, `k_myCAF_to_iCAF` |
| 4 | 0 | 5/8 | `IFNg_50_CXCL9`, `cxcl10_maximum`, `cxcl9_maximum`, `ifng_specific_activity` |

<details><summary><b>33 divergences</b> — `E_50_Texh`, `k_stiff_CD8_exh`, `n_Texh`</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `E_50_Texh` | 5567 | 0.9999 | 30% | 0.06 |
| `k_stiff_CD8_exh` | 6159 | 0.9999 | 54% | 0.61 |
| `n_Texh` | 4763 | 1.0005 | 11% | 0.03 |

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

<details><summary><b>3 divergences</b> — `Emax_IL6_MDSC`, `IL6_50_M2`, `IL6_50_M2__z`, `IL6_50_MDSC`, ...</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `Emax_IL6_MDSC` | 9360 | 0.9999 | 40% | 0.14 |
| `IL6_50_M2` | 7548 | 0.9999 | -331% | 0.22 |
| `IL6_50_M2__z` | --- | --- | --- | --- |
| `IL6_50_MDSC` | 7544 | 1.0002 | -110% | 0.19 |
| `IL6_50_MDSC__z` | --- | --- | --- | --- |
| `IL6_50_iCAF` | 7425 | 1.0000 | -101% | 0.18 |
| `IL6_50_iCAF__z` | --- | --- | --- | --- |
| `IL6_EC50s__base` | --- | --- | --- | --- |
| `IL6_EC50s__tau` | --- | --- | --- | --- |
| `baseline_arginase` | 8987 | 1.0002 | 38% | 0.08 |
| `k_MDSC_gen_baseline` | 8697 | 0.9998 | 59% | 0.09 |
| `max_arginase` | 10616 | 0.9999 | 89% | 0.86 |
| `n_IL6_M2` | 7385 | 0.9998 | 5% | 0.08 |

</details>

<details><summary><b>3 divergences</b> — `f_M2_eff`, `k_MMP_M2`, `k_col_deg`</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `f_M2_eff` | 6789 | 1.0005 | -2% | 0.03 |
| `k_MMP_M2` | 5962 | 1.0001 | 31% | 0.03 |
| `k_col_deg` | 7458 | 1.0004 | 99% | 0.38 |

</details>

<details><summary><b>1 divergences</b> — `E_ref`, `d_pore_ref`, `n_stiff`, `phi_col_ref`</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `E_ref` | 7288 | 1.0002 | 81% | 0.17 |
| `d_pore_ref` | 7632 | 0.9999 | 56% | 0.14 |
| `n_stiff` | 4150 | 1.0006 | 36% | 0.28 |
| `phi_col_ref` | 4780 | 0.9999 | 71% | 0.10 |

</details>

<details><summary><b>1 divergences</b> — `n_CD4_clones`</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `n_CD4_clones` | 2063 | 1.0005 | 64% | 0.09 |

</details>

<details><summary><b>1 divergences</b> — `E_50_Texh`, `IFNg_max`, `TNFa_max`, `n_Texh`</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `E_50_Texh` | 6980 | 0.9998 | 22% | 0.19 |
| `IFNg_max` | 8259 | 1.0000 | 99% | 1.00 |
| `TNFa_max` | 8946 | 0.9999 | 91% | 0.69 |
| `n_Texh` | 5406 | 1.0002 | 68% | 0.61 |

</details>

**NPE components:**

**1 params** (`k_APC_death`) — PPC 11/12

**5 params** (`TGFb_50_CAF_act`, `k_PSC_to_apCAF`, `k_PSC_to_iCAF`, `k_PSC_to_myCAF`, `k_myCAF_prolif`) — PPC 17/26

SBC failures:

| Parameter | Issue | KS p-value |
|-----------|-------|:----------:|
| `k_PSC_to_apCAF` | underconfident | 2.87e-07 |
| `k_PSC_to_iCAF` | miscalibrated | 7.93e-03 |
| `k_myCAF_prolif` | biased_high | 3.93e-17 |

**7 params** (`IL1_50`, `TGFb_50_CAF_act`, `TGFb_50_IL1R1`, `k_iCAF_prolif`, `k_iCAF_to_myCAF`, `k_myCAF_prolif`, +1 more) — PPC 11/11

SBC failures:

| Parameter | Issue | KS p-value |
|-----------|-------|:----------:|
| `k_iCAF_prolif` | miscalibrated | 2.23e-04 |
| `k_iCAF_to_myCAF` | miscalibrated | 1.03e-07 |
| `k_myCAF_prolif` | miscalibrated | 1.51e-04 |

### Healthy components (57)

57 components with 0 divergences, full PPC coverage, and passing SBC.

---

## What's left before stage 2?

**117/218** parameters have submodel targets (54%).

### Covered (117)

| Parameter | Type | Targets | Group | PRCC |
|-----------|------|:-------:|-------|-----:|
| `APC0_cDC1_T` | rate | 1 |  |  |
| `APC0_cDC2_T` | rate | 1 |  |  |
| `ArgI_50_Treg` | EC50 | 1 |  |  |
| `CD28_CD8X_50` | EC50 | 1 |  |  |
| `CXCL12_50_Texcl` | EC50 | 1 |  |  |
| `CXCL9_50_Trec` | EC50 | 1 |  |  |
| `EC50_GMCSF` | EC50 | 1 |  |  |
| `E_50_Texh` | EC50 | 2 |  |  |
| `E_50_fib` | EC50 | 1 |  |  |
| `E_ref` | biophysical | 2 |  |  |
| `IFNg_50` | EC50 | 1 |  |  |
| `IFNg_50_CXCL9` | EC50 | 1 |  |  |
| `IL10_50` | EC50 | 1 |  |  |
| `IL10_50_NK` | EC50 | 1 |  |  |
| `IL12_50` | EC50 | 1 |  |  |
| `IL1_50` | EC50 | 4 |  |  |
| `IL2_50` | EC50 | 1 |  |  |
| `IL2_50_Treg` | EC50 | 1 |  |  |
| `IL6_50_M2` | EC50 | 1 | IL6_EC50s |  |
| `IL6_50_MDSC` | EC50 | 1 | IL6_EC50s |  |
| `K_M1_phago` | rate | 1 |  |  |
| `N_IL2_CD8` | count | 1 |  |  |
| `TGFb_50` | EC50 | 1 | TGFb_EC50_immune |  |
| `TGFb_50_APC` | EC50 | 1 | TGFb_EC50_immune |  |
| `TGFb_50_CAF_act` | EC50 | 4 |  |  |
| `TGFb_50_IL1R1` | EC50 | 1 |  |  |
| `TGFb_50_NK` | EC50 | 1 | TGFb_EC50_immune |  |
| `TGFb_50_Teff` | EC50 | 1 | TGFb_EC50_immune |  |
| `TGFb_50_col_sec` | EC50 | 1 |  |  |
| `VEGF_50` | EC50 | 1 |  |  |
| `VEGF_norm_50` | EC50 | 1 |  |  |
| `d_crit_T` | biophysical | 1 |  |  |
| `d_pore_ref` | biophysical | 1 |  |  |
| `f_IL6_iCAF` | fraction | 1 |  |  |
| `f_col_basal` | fraction | 2 |  |  |
| `f_stroma_max` | fraction | 1 |  |  |
| `k_APC_death` | death | 1 |  |  |
| `k_APC_mat_cDC1` | rate | 1 |  |  |
| `k_APC_mature_ID` | rate | 1 |  |  |
| `k_APC_mig` | rate | 1 |  |  |
| `k_C1_death` | death | 1 |  |  |
| `k_C1_growth` | rate | 2 |  |  |
| `k_CAF_const` | rate | 1 |  |  |
| `k_CAF_encounter` | rate | 1 |  |  |
| `k_CCL2_sec` | secretion | 1 |  |  |
| `k_CCL5_sec_iCAF` | secretion | 1 |  |  |
| `k_CD8_basal_exh` | exhaustion | 1 |  |  |
| `k_CD8_death` | death | 1 |  |  |
| `k_CD8_exh_death` | death | 1 |  |  |
| `k_CD8_pro` | proliferation | 1 |  |  |
| `k_CXCL12_deg` | degradation | 3 |  |  |
| `k_CXCL12_sec_cancer` | secretion | 1 | CXCL12_secretion_rates |  |
| `k_CXCL12_sec_iCAF` | secretion | 2 | CXCL12_secretion_rates |  |
| `k_C_CD8_exh` | exhaustion | 1 |  |  |
| `k_IFNg_Tsec` | secretion | 1 |  |  |
| `k_IL10_sec` | secretion | 1 |  |  |
| `k_IL12_sec` | secretion | 1 |  |  |
| `k_IL1_deg` | degradation | 1 |  |  |
| `k_IL1_sec` | secretion | 1 |  |  |
| `k_IL2_cons` | rate | 1 |  |  |
| `k_IL2_deg` | degradation | 1 |  |  |
| `k_IL2_sec` | secretion | 1 |  |  |
| `k_IL6_deg` | degradation | 1 |  |  |
| `k_IL6_sec_iCAF` | secretion | 1 |  |  |
| `k_M1_phago` | killing | 1 |  |  |
| `k_M1_pol` | polarization | 2 |  |  |
| `k_M2_pol` | polarization | 2 |  |  |
| `k_MDSC_death` | death | 1 |  |  |
| `k_MDSC_rec` | trafficking | 1 |  |  |
| `k_MMP_M2` | rate | 1 |  |  |
| `k_Mac_death` | death | 2 |  |  |
| `k_Mac_rec` | trafficking | 2 |  |  |
| `k_NK_kill` | killing | 1 |  |  |
| `k_PSC_to_apCAF` | rate | 1 |  |  |
| `k_PSC_to_iCAF` | rate | 1 |  |  |
| `k_PSC_to_myCAF` | rate | 4 |  |  |
| `k_TGFb_Tsec` | secretion | 1 |  |  |
| `k_TGFb_sec_myCAF` | secretion | 1 |  |  |
| `k_T_activation_per_APC` | activation | 1 |  |  |
| `k_Th_pro_tumor` | proliferation | 1 |  |  |
| `k_Treg_CD8_exh` | exhaustion | 1 |  |  |
| `k_Treg_death` | death | 2 |  |  |
| `k_Treg_pro_tumor` | proliferation | 1 |  |  |
| `k_apCAF_prolif` | proliferation | 1 |  |  |
| `k_cell_clear` | degradation | 1 |  |  |
| `k_col_deg` | degradation | 2 |  |  |
| `k_col_myCAF_sec` | secretion | 1 |  |  |
| `k_iCAF_prolif` | proliferation | 2 |  |  |
| `k_iCAF_to_myCAF` | rate | 2 |  |  |
| `k_mAPC_death` | death | 2 |  |  |
| `k_myCAF_death` | death | 1 | CAF_death_rates |  |
| `k_myCAF_prolif` | proliferation | 5 |  |  |
| `k_myCAF_to_iCAF` | rate | 2 |  |  |
| `k_nCD8_death` | death | 1 | naive_T_death_rates |  |
| `k_nTreg_death` | death | 1 | naive_T_death_rates |  |
| `k_stiff_CD8_exh` | exhaustion | 1 |  |  |
| `k_stroma_support` | rate | 1 |  |  |
| `k_vas_Csec` | secretion | 1 |  |  |
| `k_vas_decay` | rate | 1 |  |  |
| `k_vas_growth` | rate | 1 |  |  |
| `k_vas_myCAF_sec` | secretion | 1 |  |  |
| `n_CD4_clones` | count | 1 |  |  |
| `n_CD8_clones` | count | 1 |  |  |
| `n_IL1` | count | 2 |  |  |
| `n_T_expansion_burst` | count | 1 |  |  |
| `n_Texh` | count | 2 |  |  |
| `n_fib` | count | 1 |  |  |
| `n_pore` | count | 1 |  |  |
| `n_stiff` | count | 1 |  |  |
| `phi_col_50_Kmax` | EC50 | 1 |  |  |
| `phi_col_ref` | biophysical | 2 |  |  |
| `q_CD8_T_in` | trafficking | 1 |  |  |
| `q_Treg_T_in` | trafficking | 1 |  |  |
| `q_nCD8_LN_in` | trafficking | 1 |  |  |
| `q_nCD8_P_out` | trafficking | 1 |  |  |
| `rho_Th_max` | fraction | 1 |  |  |
| `rho_Treg_max` | fraction | 1 |  |  |

---

## Appendix: Cross-model parameter comparison

Values used for the same parameter across QSPIO cancer models (TNBC, CRC, UM, NSCLC, HCC, PDAC). Parameters where our PDAC value differs substantially from other models may warrant validation.

| Parameter | Ref name | TNBC | CRC | UM | NSCLC | HCC | PDAC (ref) | PDAC (current) | Unit |
|-----------|----------|------|-----|-----|-------|-----|------------|:--------------:|------|
| `E_50_Texh` | `ECM_50_T_exh` | --- | --- | --- | --- | 1000000 | --- | **3.294** | nanomolarity |
| `N_IL2_CD4` |  | 7 - 10 | 8 | 8 | 5 - 11 | 8 | 7 - 10 | 8.5 | dimensionless |
| `N_IL2_CD8` |  | 10 - 12 | 11 | 11 | 9 - 13 | 8 | 10 - 12 | **5.98** | dimensionless |
| `PDL1_C1_baseline` | `C1_PDL1_base` | 5e4 - 2.7e5 | 180000 | 180000 | 5e4 - 2.7e5 | 5e4 - 2.7e5 | 5e4 - 2.7e5 | 1.2e+05 | molecule |
| `TGFb_baseline` | `TGFbase` | 0.016 | 0.02 | 0.016 | 0.016 | 0.016 | 0.016 | 0.016 | nanomolarity |
| `k_ArgI_sec` |  | 0.014 | 0.014 | 0.014 | 0.014 | 0.014 | 0.014 | 1.1e-10 | (mU*microliter)/cell/day |
| `k_C1_growth` |  | 0.0075 (Gompertzia | 0.005 (Logistic) | 0.002 (Logistic) | 0.013 | 0.012 | 0.0066 3 | **0.008104** | 1/day |
| `k_CAF_const` | `k_fib_const` | --- | --- | --- | --- | 2000000 | --- | **2.723e+05** | cell/milliliter |
| `k_CAF_encounter` | `k_fib_rec` | --- | --- | --- | --- | 1000000 | --- | **1.02e+06** | cell/(milliliter*day) |
| `k_CCL2_sec` |  | 1.7e-12 | 1.5e-12 | 1.7e-12 | 1.7e-12 | 1.7e-12 | 1.7e-12 | **1.289e-10** | nanomole/cell/day |
| `k_IFNg_Tsec` |  | 4e-13 | NA | NA | 4e-13 | 4e-13 | 4e-13 | **4.527e-12** | nanomole/cell/day |
| `k_IL10_sec` |  | 3e-12 | NA | 3e-12 | 3e-12 | 3e-12 | 3e-12 | **1.158e-11** | nanomole/cell/day |
| `k_IL12_Msec` |  | 5e-13 | NA | 5e-13 | 5e-13 | 5e-13 | 5e-13 | 5e-13 | nanomole/cell/day |
| `k_IL12_sec` |  | 8.5e-12 | NA | 8.5e-12 | 8.5e-12 | 8.5e-12 | 8.5e-12 | **7.429e-11** | nanomole/cell/day |
| `k_M1_pol` |  | 0.045 | NA | 0.001 | 0.02 | 0.02 | 0.05 18 | **0.03368** | 1/day |
| `k_MDSC_rec` | `k_MDSC_mig` | 11000 | 1.2 (1/day) | 11000 | 2000 | 25000 | 21000 11 | **9.865e+04** | cell/(milliliter*day) |
| `k_Mac_rec` | `k_Mac_mig` | 170000 | NA | 170000 | 200000 | 170000 | 175000 17 | **9.084e+05** | cell/(milliliter*day) |
| `k_NO_sec` |  | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | nanomole/cell/day |
| `k_TGFb_Msec` |  | 2e-11 | NA | 2e-11 | 2e-11 | 2e-11 | 2e-11 | 2e-11 | nanomole/cell/day |
| `k_TGFb_Tsec` |  | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | **1.169e-11** | nanomole/cell/day |
| `k_Th_to_Treg` | `k_Th_Treg` | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | 1/day |
| `k_col_deg` | `k_ECM_deg` | --- | --- | --- | --- | 0.035 | --- | **0.004151** | 1/day |
| `k_col_myCAF_sec` | `k_ECM_CAF_sec` | --- | --- | --- | --- | 3.45e-06 | --- | **1.187e-08** | nanomole/cell/day |
| `k_myCAF_death` | `k_CAF_death` | --- | --- | --- | --- | 0.0165 | --- | **0.03078** | 1/day |
| `k_qpsc_death` | `k_fib_death` | --- | --- | --- | --- | 0.0165 | --- | 0.0165 | 1/day |
| `k_vas_Msec` |  | 1.7e-05 | NA | 1.7e-05 | 1.7e-05 | 1.7e-05 | 1.7e-05 | 1.7e-05 | picogram/cell/day |
| `n_CD4_clones` | `n_T1_clones` | 63 | 63 | 17 | 92 | 100 | 21-208 16 | **161.9** | dimensionless |
| `n_CD8_clones` | `n_T0_clones` | 63 | 63 | 17 | 100 | 100 | 63 9 | **14.22** | dimensionless |
| `q_CD8_T_in` | `q_T0_T_in` | 5.8e-05 | 5.8e-05 | 0.000145 | 0.000145 | 0.00069 | 2.5-6.5% 14 | **0.0003947** | 1/(centimeter^3*minute) |
| `q_Treg_T_in` | `q_T1_T_in` | 5.8e-05 | 5.8e-05 | 0.000145 | 0.000145 | 0.0005973 | 0.0001305 | **0.0001129** | 1/(centimeter^3*minute) |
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
