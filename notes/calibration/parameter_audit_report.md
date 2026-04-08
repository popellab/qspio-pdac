# Parameter Coverage Audit

**[===========---------] 117/217 parameters covered (54%)**

---

## What should I extract next?

Ranked by impact (PRCC sensitivity x uncertainty). Covered params with weak contraction also appear.

| # | Parameter | Type | Sigma | PRCC | Targets | Score | Models |
|--:|-----------|------|------:|-----:|:-------:|------:|-------:|
| 1 | `k_cell_clear` | degradation | 1.01 (post) | #9 | 1 | 0.49 | --- |
| 2 | `d_crit_APC` | biophysical | 0.50 | #15 | --- | 0.46 | --- |
| 3 | `q_nTreg_P_out` | trafficking | 1.20 | #120 | --- | 0.46 | --- |
| 4 | `K_C_exh` | rate | 1.00 | #106 | --- | 0.46 | --- |
| 5 | `k_APC_mat_cDC2` | rate | 0.70 | #70 | --- | 0.45 | --- |
| 6 | `k_Treg_act` | activation | 1.00 | #109 | --- | 0.44 | --- |
| 7 | `k_CD4_death` | death | 0.50 | #25 | --- | 0.44 | --- |
| 8 | `P1_50_apCAF` | EC50 | 1.20 | #125 | --- | 0.43 | --- |
| 9 | `k_P1_up_apCAF` | rate | 1.00 | #111 | --- | 0.43 | --- |
| 10 | `k_T_activation_per_APC` | activation | 0.99 (post) | #26 | 1 | 0.43 | --- |
| 11 | `k_Cy_Treg_deplete` | rate | 1.00 | #116 | --- | 0.41 | --- |
| 12 | `k_CD8_basal_exh` | exhaustion | 1.17 (post) | #61 | 1 | 0.40 | --- |
| 13 | `N_IL2_CD4` | count | 0.50 | #38 | --- | 0.40 | 6/6 |
| 14 | `q_nCD8_LN_in` | trafficking | 0.83 (post) | #8 | 1 | 0.40 | --- |
| 15 | `k_Th_to_Treg` | rate | 0.70 | #88 | --- | 0.39 | 6/6 |
| 16 | `k_CD8_exh_death` | death | 1.04 (post) | #53 | 1 | 0.38 | --- |
| 17 | `K_apCAF_Treg` | rate | 1.20 | #134 | --- | 0.38 | --- |
| 18 | `k_iCAF_to_myCAF` | rate | 1.28 (post) | #23 | 2 | 0.38 | --- |
| 19 | `N_div_costim` | count | 0.50 | #50 | --- | 0.37 | --- |
| 20 | `k_vas_growth` | rate | 0.82 (post) | #21 | 1 | 0.37 | --- |
| | *...197 more* | | | | | | |

### Low-hanging fruit

EC50s → `direct_fit` (Hill curve from dose-response). Secretion rates → `batch_accumulation` (ELISA).

| Parameter | Type | Sigma | PRCC | Units |
|-----------|------|------:|-----:|-------|
| `P1_50_apCAF` | EC50 | 1.20 | #125 | molarity |
| `k_TGFb_sec_myCAF` | secretion | 0.73 | #18 | nanomolarity*liter/(cell*day) |
| `k_col_myCAF_sec` | secretion | 0.65 | #4 | milligram/(cell*day) |
| `CXCL12_50_Texcl` | EC50 | 0.64 | #16 | nanomolarity |
| `ArgI_50_Treg` | EC50 | 1.02 | #86 | nanomolarity |
| `k_lac_Csec` | secretion | 0.70 | #117 | micromole/cell/day |
| `DAMP_50` | EC50 | 1.00 | #141 | cell/day |
| `k_TGFb_Msec` | secretion | 0.70 | #118 | nanomole/cell/day |
| `IL6_50_iCAF` | EC50 | 0.80 | #100 | nanomolarity |
| `TGFb_50_IL1R1` | EC50 | 1.18 | #72 | nanomolarity |
| `k_ArgI_sec` | secretion | 0.70 | #123 | nanomole/cell/day |
| `TGFb_50_APC` | EC50 | 0.88 | #41 | nanomolarity |
| `k_IL2_sec` | secretion | 0.56 | #30 | nanomole/cell/hour |
| `IL1_50` | EC50 | 2.03 | #42 | nanomolarity |
| `k_IL12_Msec` | secretion | 0.70 | #130 | nanomole/cell/day |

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
| `IL1_50` | -312% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023, IL1_50, caf_interconversion_biffi2019 |
| `TGFb_50_IL1R1` | -185% | caf_interconversion_biffi2019 |
| `TGFb_50` | -153% | TGFb_50 |
| `n_IL1` | -116% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023 |
| `TGFb_50_NK` | -88% | TGFb_50_NK |
| `k_apCAF_death` | -64% |  |
| `k_qpsc_death` | -63% |  |
| `k_iCAF_to_myCAF` | -63% | caf_interconversion_biffi2019, k_myCAF_to_iCAF |
| `k_iCAF_death` | -60% |  |
| `k_CD8_death` | -60% | k_CD8_basal_exh |
| `TGFb_50_APC` | -59% | TGFb_50_APC_PDAC_deriv001 |
| `IFNg_50_CXCL9` | -47% | ifng_50_cxcl9_antonelli2010 |
| `k_CD8_basal_exh` | -37% | k_CD8_basal_exh |
| `IL6_50_M2` | -37% | IL6_50_M2_fernando2014 |
| `k_myCAF_death` | -37% | k_myCAF_death_kisseleva2012 |
| `IL6_50_iCAF` | -31% |  |
| `TGFb_50_CAF_act` | -30% | TGFb_50_CAF_act_bachem1992, caf_interconversion_biffi2019, k_psc_activation_myCAF_bachem1993, psc_activation_myCAF_biffi2019 |
| `IL6_50_MDSC` | -25% | IL6_50_MDSC |
| `E_50_Texh` | -15% | E_50_Texh_IFNg_saitakis2017, E_50_Texh_TNFa_saitakis2017 |
| `k_CD8_exh_death` | -8% | k_CD8_exh_death |
| `rho_Th_max` | -8% | rho_Th_max_ihc_karakhanova2015 |
| `k_CAF_encounter` | -6% | k_CAF_encounter |
| `ArgI_50_Treg` | -3% | ArgI_50_Treg |
| `k_cell_clear` | -3% | k_cell_clear |
| `TGFb_50_Teff` | -3% | TGFb_50_Teff |
| `k_vas_decay` | -2% | k_vas_decay |
| `IL12_50` | -2% | IL12_50 |
| `IL10_50_NK` | -1% | IL10_50_NK |
| `n_T_expansion_burst` | 1% | n_T_expansion_burst_Butz1998 |
| `k_MMP_M2` | 1% | k_MMP_M2 |
| `IL2_50_Treg` | 2% | k_IL2_cons |
| `k_T_activation_per_APC` | 2% | k_T_activation_per_APC |
| `k_IL2_cons` | 2% | k_IL2_cons |
| `k_stroma_support` | 4% | k_stroma_support |
| `k_APC_mature_ID` | 5% | k_APC_mature_ID_dc_maturation_kinetics |
| `E_50_fib` | 5% | E_50_fib_YAP_chang2025 |
| `k_PSC_to_apCAF` | 6% | k_PSC_to_apCAF |
| `k_Treg_CD8_exh` | 6% | k_Treg_CD8_exh |
| `n_Texh` | 7% | E_50_Texh_IFNg_saitakis2017, E_50_Texh_TNFa_saitakis2017 |
| `n_stiff` | 8% | stiffness_collagen_power_law_rubiano2018 |

### MCMC issues

- `CXCL8_fold_max`: n_eff=89.84378688882906, r_hat=1.0097343921661377

> Joint MCMC had **2655 divergences** — may indicate prior-model conflict.

### Posterior predictive coverage

**187/290** observables covered by 95% CI (64%)

![PPC Histograms](parameter_audit_report_files/ppc_coverage.png)

### Contraction summary

| Parameter | Prior Sigma | Post Sigma | Median | Contraction | n_eff | r_hat |
|-----------|:----------:|:---------:|-------:|:-----------:|------:|------:|
| `k_myCAF_to_iCAF` | 0.70 | 0.01 | 0.0877 | **100%** | --- | --- |
| `k_myCAF_prolif` | 1.00 | 0.02 | 0.1699 | **100%** | --- | --- |
| `k_iCAF_prolif` | 1.00 | 0.09 | 0.12 | **99%** | --- | --- |
| `k_APC_death` | 0.70 | 0.16 | 0.3305 | **95%** | 1603 | 1.000 |
| `k_PSC_to_myCAF` | 1.00 | 0.29 | 0.1199 | **92%** | --- | --- |
| `k_CXCL12_sec_cancer` | 1.20 | 0.37 | 2.247e-11 | **91%** | 5264 | 1.000 |
| `TGFb_50_col_sec` | 0.70 | 0.22 | 0.2515 | **90%** | --- | --- |
| `N_IL2_CD8` | 0.50 | 0.16 | 5.98 | **90%** | 2657 | 1.000 |
| `APC0_cDC2_T` | 0.70 | 0.24 | 5.539e+05 | **88%** | 1623 | 1.000 |
| `n_CD8_clones` | 0.70 | 0.25 | 14.22 | **87%** | 2771 | 1.001 |
| `k_CCL5_sec_iCAF` | 0.70 | 0.26 | 2.836e-10 | **87%** | 4989 | 1.001 |
| `k_CXCL12_sec_iCAF` | 1.20 | 0.46 | 1.117e-10 | **86%** | 4367 | 1.001 |
| `k_vas_Csec` | 0.70 | 0.28 | 0.002171 | **84%** | 1532 | 1.000 |
| `k_col_deg` | 1.20 | 0.50 | 0.004225 | **83%** | 6929 | 1.000 |
| `k_Treg_death` | 1.20 | 0.54 | 0.05778 | **80%** | 4621 | 1.000 |
| `n_pore` | 0.50 | 0.22 | 3.476 | **80%** | 3471 | 1.000 |
| `k_stiff_CD8_exh` | 1.00 | 0.46 | 0.0526 | **79%** | 2844 | 1.000 |
| `k_CAF_const` | 1.00 | 0.46 | 2.712e+05 | **79%** | 4599 | 1.000 |
| `d_crit_T` | 0.50 | 0.23 | 4.644 | **78%** | 2649 | 1.000 |
| `k_vas_myCAF_sec` | 1.00 | 0.49 | 0.001422 | **76%** | 4737 | 1.001 |
| `k_C_CD8_exh` | 1.00 | 0.50 | 0.02779 | **75%** | 1277 | 1.001 |
| `E_ref` | 0.50 | 0.26 | 0.9988 | **74%** | 7202 | 1.001 |
| `phi_col_ref` | 0.50 | 0.26 | 0.1377 | **73%** | 4969 | 1.000 |
| `k_mAPC_death` | 0.70 | 0.37 | 0.7898 | **72%** | 2922 | 1.000 |
| `CXCL12_50_Texcl` | 1.20 | 0.64 | 6.183 | **71%** | 1652 | 1.002 |
| `VEGF_norm_50` | 1.00 | 0.54 | 9061 | **71%** | 1461 | 1.000 |
| `k_col_myCAF_sec` | 1.20 | 0.65 | 1.187e-08 | **70%** | 4821 | 1.001 |
| `q_nCD8_P_out` | 1.20 | 0.66 | 10.78 | **70%** | 751 | 1.000 |
| `k_nTreg_death` | 1.20 | 0.67 | 0.001127 | **69%** | 3821 | 1.000 |
| `k_nCD8_death` | 1.20 | 0.67 | 0.001045 | **69%** | 3709 | 1.000 |
| `k_IL1_sec` | 1.00 | 0.56 | 4.396e-11 | **68%** | 3755 | 1.000 |
| `q_CD8_T_in` | 1.20 | 0.68 | 0.0003946 | **68%** | 6140 | 1.000 |
| `rho_Treg_max` | 1.00 | 0.59 | 2.645e+07 | **65%** | 1477 | 1.000 |
| `k_IFNg_Tsec` | 0.70 | 0.42 | 4.527e-12 | **65%** | 2738 | 1.001 |
| `q_Treg_T_in` | 1.20 | 0.73 | 0.0001131 | **63%** | 2816 | 1.000 |
| `k_PSC_to_iCAF` | 1.00 | 0.62 | 0.06968 | **62%** | 7160 | 1.000 |
| `IL2_50` | 0.50 | 0.31 | 0.308 | **60%** | 2584 | 1.000 |
| `CXCL9_50_Trec` | 0.70 | 0.44 | 1.245 | **60%** | 6879 | 1.000 |
| `k_M2_pol` | 1.00 | 0.64 | 0.2333 | **59%** | 7565 | 1.000 |
| `k_C1_growth` | 0.70 | 0.45 | 0.008104 | **58%** | 2687 | 1.001 |
| `k_M1_phago` | 0.70 | 0.45 | 0.4294 | **58%** | 3099 | 1.000 |
| `d_pore_ref` | 0.50 | 0.33 | 4.045 | **57%** | 8427 | 1.000 |
| `phi_col_50_Kmax` | 0.70 | 0.46 | 1.578 | **57%** | 1100 | 1.000 |
| `k_TGFb_Tsec` | 0.70 | 0.46 | 1.168e-11 | **56%** | 1501 | 1.000 |
| `q_nCD8_LN_in` | 1.20 | 0.83 | 0.06868 | **52%** | 1447 | 1.000 |
| `EC50_GMCSF` | 1.10 | 0.76 | 0.00299 | **52%** | 2648 | 1.000 |
| `k_IL12_sec` | 0.70 | 0.49 | 7.439e-11 | **52%** | 1504 | 1.000 |
| `k_NK_kill` | 0.93 | 0.65 | 5.625 | **52%** | 2470 | 1.000 |
| `k_C1_death` | 0.70 | 0.49 | 0.01817 | **51%** | 3339 | 1.000 |
| `CD28_CD8X_50` | 1.00 | 0.70 | 160.4 | **51%** | 3519 | 1.000 |
| `k_Th_pro_tumor` | 0.80 | 0.56 | 0.1744 | **50%** | 1995 | 1.000 |
| `APC0_cDC1_T` | 0.70 | 0.50 | 5.052e+05 | 49% | 1490 | 1.000 |
| `k_TGFb_sec_myCAF` | 1.00 | 0.73 | 1.059e-09 | 47% | 2639 | 1.001 |
| `k_apCAF_prolif` | 1.00 | 0.74 | 0.0574 | 46% | --- | --- |
| `k_Mac_death` | 0.70 | 0.52 | 0.007742 | 45% | 8865 | 1.000 |
| `IL10_50` | 0.70 | 0.52 | 7.218 | 44% | 2585 | 1.000 |
| `VEGF_50` | 0.70 | 0.52 | 2032 | 44% | 1459 | 1.001 |
| `k_APC_mat_cDC1` | 0.70 | 0.52 | 3.255 | 44% | 1509 | 1.000 |
| `f_col_basal` | 0.50 | 0.38 | 0.5943 | 43% | 5436 | 1.000 |
| `k_Mac_rec` | 0.70 | 0.53 | 9.238e+05 | 43% | 9129 | 1.000 |
| `k_Treg_pro_tumor` | 0.70 | 0.54 | 0.1342 | 41% | 2251 | 1.000 |
| `k_CCL2_sec` | 0.70 | 0.54 | 1.287e-10 | 40% | 1509 | 1.000 |
| `k_IL2_deg` | 0.77 | 0.60 | 0.0922 | 39% | 2760 | 1.001 |
| `IFNg_50` | 0.70 | 0.55 | 22.31 | 37% | 2660 | 1.000 |
| `k_IL10_sec` | 0.70 | 0.55 | 7.628e-12 | 37% | 1468 | 1.000 |
| `k_CD8_pro` | 0.50 | 0.40 | 1.137 | 37% | 5617 | 1.001 |
| `k_IL6_sec_iCAF` | 0.70 | 0.56 | 7.509e-10 | 36% | 7527 | 1.000 |
| `K_M1_phago` | 1.00 | 0.80 | 1.723 | 35% | 3096 | 1.000 |
| `k_IL2_sec` | 0.70 | 0.56 | 2.233e-07 | 35% | 1487 | 1.000 |
| `k_vas_growth` | 1.00 | 0.82 | 0.1347 | 33% | 1289 | 1.003 |
| `f_IL6_iCAF` | 0.70 | 0.57 | 1.597 | 33% | 2772 | 1.002 |
| `f_stroma_max` | 0.70 | 0.58 | 2.417 | 31% | 1506 | 1.000 |
| `k_APC_mig` | 0.70 | 0.59 | 2.176 | 29% | 2750 | 1.000 |
| `n_fib` | 0.70 | 0.59 | 0.4787 | 29% | 4318 | 1.001 |
| `k_CXCL12_deg` | 0.50 | 0.43 | 0.8284 | 26% | 4728 | 1.000 |
| `k_MDSC_rec` | 0.70 | 0.60 | 1.057e+05 | 26% | 8477 | 1.000 |
| `k_IL6_deg` | 0.50 | 0.43 | 0.8548 | 25% | 8382 | 1.000 |
| `k_MDSC_death` | 0.70 | 0.62 | 0.02325 | 22% | 7023 | 1.000 |
| `k_M1_pol` | 1.00 | 0.91 | 0.03409 | ~18%~ | 6800 | 1.001 |
| `n_CD4_clones` | 1.20 | 1.09 | 168.1 | ~17%~ | 1204 | 1.002 |
| `k_IL1_deg` | 0.50 | 0.46 | 2.679 | ~16%~ | 3755 | 1.000 |
| `n_stiff` | 0.50 | 0.48 | 1.54 | ~8%~ | 4592 | 1.001 |
| `n_Texh` | 0.70 | 0.67 | 0.4933 | ~7%~ | 5489 | 1.000 |
| `k_Treg_CD8_exh` | 1.00 | 0.97 | 0.08925 | ~6%~ | 1926 | 1.000 |
| `k_PSC_to_apCAF` | 1.00 | 0.97 | 0.01153 | ~6%~ | 6328 | 1.000 |
| `E_50_fib` | 0.70 | 0.68 | 5.736 | ~5%~ | 5833 | 1.000 |
| `k_APC_mature_ID` | 0.85 | 0.83 | 2.808 | ~5%~ | 2289 | 1.001 |
| `k_stroma_support` | 0.70 | 0.69 | 1.006 | ~4%~ | 2612 | 1.000 |
| `k_IL2_cons` | 0.70 | 0.69 | 5.956e-06 | ~2%~ | 3002 | 1.000 |
| `k_T_activation_per_APC` | 1.00 | 0.99 | 5.045e-07 | ~2%~ | 2541 | 1.000 |
| `IL2_50_Treg` | 0.50 | 0.49 | 0.3188 | ~2%~ | 2984 | 1.000 |
| `k_MMP_M2` | 1.20 | 1.20 | 1.078e-08 | ~1%~ | 6008 | 1.000 |
| `n_T_expansion_burst` | 0.70 | 0.70 | 799.3 | ~1%~ | 6111 | 1.000 |
| `IL10_50_NK` | 1.00 | 1.00 | 0.01005 | _-1%_ | 3869 | 1.000 |
| `IL12_50` | 0.70 | 0.71 | 14.76 | _-2%_ | 3517 | 1.000 |
| `k_vas_decay` | 0.70 | 0.71 | 0.0004068 | _-2%_ | 1448 | 1.000 |
| `TGFb_50_Teff` | 0.70 | 0.71 | 0.04533 | _-3%_ | 6617 | 1.000 |
| `k_cell_clear` | 1.00 | 1.01 | 0.1034 | _-3%_ | 1337 | 1.000 |
| `ArgI_50_Treg` | 1.00 | 1.02 | 0.3537 | _-3%_ | 2872 | 1.000 |
| `k_CAF_encounter` | 1.00 | 1.03 | 1.018e+06 | _-6%_ | 3237 | 1.000 |
| `rho_Th_max` | 0.31 | 0.32 | 5.532e+06 | _-8%_ | 2324 | 1.000 |
| `k_CD8_exh_death` | 1.00 | 1.04 | 0.1667 | _-8%_ | 2483 | 1.000 |
| `E_50_Texh` | 0.70 | 0.75 | 3.334 | _-15%_ | 6586 | 1.000 |
| `IL6_50_MDSC` | 0.70 | 0.78 | 0.1024 | _-25%_ | 7280 | 1.000 |
| `TGFb_50_CAF_act` | 0.70 | 0.80 | 0.007761 | _-30%_ | --- | --- |
| `IL6_50_iCAF` | 0.70 | 0.80 | 0.1057 | _-31%_ | 6856 | 1.000 |
| `k_myCAF_death` | 0.50 | 0.58 | 0.01692 | _-37%_ | 7490 | 1.000 |
| `IL6_50_M2` | 0.70 | 0.82 | 0.1078 | _-37%_ | 6023 | 1.000 |
| `k_CD8_basal_exh` | 1.00 | 1.17 | 0.0483 | _-37%_ | 4000 | --- |
| `IFNg_50_CXCL9` | 0.70 | 0.85 | 0.0002033 | _-47%_ | 5126 | 1.000 |
| `TGFb_50_APC` | 0.70 | 0.88 | 0.01836 | _-59%_ | 6791 | 1.000 |
| `k_CD8_death` | 0.50 | 0.63 | 0.1713 | _-60%_ | 6654 | 1.000 |
| `k_iCAF_death` | 0.50 | 0.63 | 0.01914 | _-60%_ | 7219 | 1.000 |
| `k_iCAF_to_myCAF` | 1.00 | 1.28 | 0.3028 | _-63%_ | --- | --- |
| `k_qpsc_death` | 0.50 | 0.64 | 0.01159 | _-63%_ | 6856 | 1.000 |
| `k_apCAF_death` | 0.50 | 0.64 | 0.01923 | _-64%_ | 6881 | 1.000 |
| `TGFb_50_NK` | 0.70 | 0.96 | 0.02044 | _-88%_ | 7164 | 1.000 |
| `n_IL1` | 0.70 | 1.03 | 0.4912 | _-116%_ | 116 | 1.007 |
| `TGFb_50` | 0.70 | 1.11 | 0.03103 | _-153%_ | 5569 | 1.000 |
| `TGFb_50_IL1R1` | 0.70 | 1.18 | 0.03915 | _-185%_ | --- | --- |
| `IL1_50` | 1.00 | 2.03 | 0.001739 | _-312%_ | --- | --- |

### Prior vs posterior marginals

![Prior vs posterior marginals](parameter_audit_report_files/prior_vs_posterior_marginals.png)

---

## Component diagnostics

**79 components** (77 NUTS, 2 NPE) — **2655 total divergences** — **187/290** PPC observables covered

### Components with issues

**NUTS components:**

| Params | Divergences | PPC | Parameters |
|:------:|:-----------:|:---:|-----------|
| 6 | **2094** | 10/11 | `H_Mac_C`, `K_M1_phago`, `alpha_Hepa`, `alpha_Huh7`, `beta_pdac_phago`, `k_M1_phago` |
| 4 | **542** | 5/6 | `CXCL8_fold_max`, `IL1_50`, `IL6_fold_max`, `n_IL1` |
| 3 | **16** | 3/3 | `E_50_Texh`, `k_stiff_CD8_exh`, `n_Texh` |
| 4 | **2** | 4/6 | `E_50_Texh`, `IFNg_max`, `TNFa_max`, `n_Texh` |
| 4 | **1** | 6/6 | `E_ref`, `d_pore_ref`, `n_stiff`, `phi_col_ref` |
| 2 | 0 | 0/1 | `apoptosis_duration`, `k_C1_death` |
| 2 | 0 | 2/6 | `k_CCL5_deg_invitro`, `k_CCL5_sec_iCAF` |
| 5 | 0 | 0/2 | `H_CCL2_MDSC_eff`, `H_IL6_MDSC_eff`, `k_MDSC_death`, `k_MDSC_rec`, `total_cell_density` |
| 2 | 0 | 2/3 | `d_crit_T`, `n_pore` |
| 1 | 0 | 0/1 | `k_IL12_sec` |
| 4 | 0 | 0/2 | `k_IL6_deg`, `k_IL6_sec_basal`, `k_IL6_sec_iCAF`, `v_media_mL` |
| 1 | 0 | 0/1 | `k_TGFb_Tsec` |
| 1 | 0 | 0/1 | `VEGF_norm_50` |
| 1 | 0 | 0/1 | `IFNg_50` |
| 1 | 0 | 6/12 | `k_APC_death` |
| 10 | 0 | 0/1 | `CAF_death_rates__base`, `CAF_death_rates__tau`, `k_apCAF_death`, `k_apCAF_death__z`, `k_iCAF_death`, `k_iCAF_death__z`, +4 more |
| 2 | 0 | 0/1 | `V_well_mL`, `k_vas_myCAF_sec` |
| 2 | 0 | 0/2 | `k_CD8_exh_basal_effective`, `k_Treg_CD8_exh` |
| 12 | 0 | 3/8 | `Emax_IL6_MDSC`, `IL6_50_M2`, `IL6_50_M2__z`, `IL6_50_MDSC`, `IL6_50_MDSC__z`, `IL6_50_iCAF`, +6 more |
| 1 | 0 | 0/4 | `k_vas_decay` |
| 3 | 0 | 0/4 | `IL2_50_Treg`, `f_cd25hi`, `k_IL2_cons` |
| 3 | 0 | 1/2 | `k_PSC_to_apCAF`, `k_PSC_to_iCAF`, `k_PSC_to_myCAF` |
| 6 | 0 | 2/4 | `k_Treg_death`, `k_nCD8_death`, `k_nCD8_death__z`, `k_nTreg_death`, `k_nTreg_death__z`, `naive_T_death_rates__base` |
| 2 | 0 | 0/1 | `N_DC_experiment`, `k_T_activation_per_APC` |
| 12 | 0 | 7/9 | `TGFb_50`, `TGFb_50_APC`, `TGFb_50_APC__z`, `TGFb_50_NK`, `TGFb_50_NK__z`, `TGFb_50_Teff`, +6 more |
| 1 | 0 | 0/1 | `k_IL2_sec` |
| 2 | 0 | 0/1 | `k_CD8_exh_death`, `tau_CD8_exh_apop` |
| 3 | 0 | 3/4 | `k_CAF_const`, `k_CAF_encounter`, `psc_frac_scale` |
| 3 | 0 | 1/3 | `f_M2_eff`, `k_MMP_M2`, `k_col_deg` |
| 1 | 0 | 0/1 | `k_TGFb_sec_myCAF` |
| 1 | 0 | 0/1 | `k_cell_clear` |
| 9 | 0 | 3/5 | `CXCL12_secretion_rates__base`, `k_CXCL12_deg`, `k_CXCL12_sec_cancer`, `k_CXCL12_sec_cancer__z`, `k_CXCL12_sec_iCAF`, `k_CXCL12_sec_iCAF__z`, +3 more |
| 4 | 0 | 5/8 | `IL10_50_NK`, `NK_IFNg_max_foldchange`, `NK_cytotox_max_foldchange`, `n_IL10_NK` |
| 3 | 0 | 2/3 | `E_50_fib`, `YAP_max`, `n_fib` |
| 4 | 0 | 0/8 | `IFNg_50_CXCL9`, `cxcl10_maximum`, `cxcl9_maximum`, `ifng_specific_activity` |
| 1 | 0 | 0/1 | `k_IL10_sec` |
| 1 | 0 | 0/1 | `rho_Th_max` |
| 2 | 0 | 2/4 | `k_APC_mig`, `k_mAPC_death` |

<details><summary><b>2094 divergences</b> — `H_Mac_C`, `K_M1_phago`, `alpha_Hepa`, `alpha_Huh7`, ...</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `H_Mac_C` | 1392 | 1.0001 | 96% | 0.60 |
| `K_M1_phago` | 3096 | 1.0003 | 79% | 0.24 |
| `alpha_Hepa` | 3766 | 1.0008 | 32% | 0.02 |
| `alpha_Huh7` | 3521 | 0.9999 | -23% | 0.66 |
| `beta_pdac_phago` | 2156 | 0.9998 | 99% | 0.60 |
| `k_M1_phago` | 3099 | 1.0000 | 43% | 0.19 |

</details>

<details><summary><b>542 divergences</b> — `CXCL8_fold_max`, `IL1_50`, `IL6_fold_max`, `n_IL1`</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `CXCL8_fold_max` | 90 | 1.0097 | 77% | 1.34 |
| `IL1_50` | 2258 | 1.0003 | 61% | 0.42 |
| `IL6_fold_max` | 337 | 1.0018 | 39% | 0.29 |
| `n_IL1` | 116 | 1.0072 | -65% | 0.18 |

</details>

<details><summary><b>16 divergences</b> — `E_50_Texh`, `k_stiff_CD8_exh`, `n_Texh`</summary>

| Parameter | n_eff | r_hat | Contraction | z_score |
|-----------|------:|------:|:-----------:|--------:|
| `E_50_Texh` | 3051 | 1.0002 | 23% | 0.05 |
| `k_stiff_CD8_exh` | 2844 | 1.0003 | 55% | 0.61 |
| `n_Texh` | 2645 | 1.0021 | 14% | 0.00 |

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

**NPE components:**

**2 params** (`k_CD8_basal_exh`, `k_CD8_death`) — PPC 0/6

SBC failures:

| Parameter | Issue | KS p-value |
|-----------|-------|:----------:|
| `k_CD8_death` | biased_low | 1.59e-38 |

**10 params** (`IL1_50`, `TGFb_50_CAF_act`, `TGFb_50_IL1R1`, `TGFb_50_col_sec`, `k_PSC_to_myCAF`, `k_apCAF_prolif`, +4 more) — PPC 49/74

SBC failures:

| Parameter | Issue | KS p-value |
|-----------|-------|:----------:|
| `TGFb_50_col_sec` | miscalibrated | 5.55e-05 |
| `k_iCAF_prolif` | underconfident | 1.15e-03 |
| `k_myCAF_prolif` | underconfident | 9.09e-09 |
| `k_myCAF_to_iCAF` | biased_low | 8.05e-11 |

### Healthy components (39)

39 components with 0 divergences, full PPC coverage.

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
| `TGFb_50_CAF_act` | EC50 | 4 | TGFb_EC50_fibroblast | #81 |
| `TGFb_50_IL1R1` | EC50 | 1 | TGFb_EC50_fibroblast | #72 |
| `TGFb_50_NK` | EC50 | 1 | TGFb_EC50_immune | #182 |
| `TGFb_50_Teff` | EC50 | 1 | TGFb_EC50_immune | #204 |
| `TGFb_50_col_sec` | EC50 | 1 | TGFb_EC50_fibroblast | #178 |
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
| `k_CXCL12_deg` | degradation | 2 |  | #65 |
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
| `k_apCAF_prolif` | proliferation | 1 | CAF_prolif_rates | #17 |
| `k_cell_clear` | degradation | 1 |  | #9 |
| `k_col_deg` | degradation | 2 |  | #73 |
| `k_col_myCAF_sec` | secretion | 1 |  | #4 |
| `k_iCAF_prolif` | proliferation | 2 | CAF_prolif_rates | #43 |
| `k_iCAF_to_myCAF` | rate | 2 |  | #23 |
| `k_mAPC_death` | death | 2 |  | #34 |
| `k_myCAF_death` | death | 1 | CAF_death_rates | #59 |
| `k_myCAF_prolif` | proliferation | 5 | CAF_prolif_rates | #5 |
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
- **sbi_multi_tier1** — 30 parameters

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
| `k_IL10_sec` |  | 3e-12 | NA | 3e-12 | 3e-12 | 3e-12 | 3e-12 | **7.628e-12** | nanomole/cell/day |
| `k_IL12_Msec` |  | 5e-13 | NA | 5e-13 | 5e-13 | 5e-13 | 5e-13 | 5e-13 | nanomole/cell/day |
| `k_IL12_sec` |  | 8.5e-12 | NA | 8.5e-12 | 8.5e-12 | 8.5e-12 | 8.5e-12 | **7.439e-11** | nanomole/cell/day |
| `k_M1_pol` |  | 0.045 | NA | 0.001 | 0.02 | 0.02 | 0.05 18 | **0.03409** | 1/day |
| `k_MDSC_rec` | `k_MDSC_mig` | 11000 | 1.2 (1/day) | 11000 | 2000 | 25000 | 21000 11 | **1.057e+05** | cell/(milliliter*day) |
| `k_Mac_rec` | `k_Mac_mig` | 170000 | NA | 170000 | 200000 | 170000 | 175000 17 | **9.238e+05** | cell/(milliliter*day) |
| `k_NO_sec` |  | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | nanomole/cell/day |
| `k_TGFb_Msec` |  | 2e-11 | NA | 2e-11 | 2e-11 | 2e-11 | 2e-11 | 2e-11 | nanomole/cell/day |
| `k_TGFb_Tsec` |  | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | **1.168e-11** | nanomole/cell/day |
| `k_Th_to_Treg` | `k_Th_Treg` | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | 1/day |
| `k_col_deg` | `k_ECM_deg` | --- | --- | --- | --- | 0.035 | --- | **0.004225** | 1/day |
| `k_col_myCAF_sec` | `k_ECM_CAF_sec` | --- | --- | --- | --- | 3.45e-06 | --- | **1.187e-08** | nanomole/cell/day |
| `k_myCAF_death` | `k_CAF_death` | --- | --- | --- | --- | 0.0165 | --- | **0.01692** | 1/day |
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
