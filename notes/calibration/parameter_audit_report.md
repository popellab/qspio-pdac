# Parameter Coverage Audit

**[=====---------------] 56/217 parameters covered (26%)**

---

## What should I extract next?

Ranked by impact (PRCC sensitivity x uncertainty). Covered params with weak contraction also appear.

| # | Parameter | Type | Sigma | PRCC | Targets | Score |
|--:|-----------|------|------:|-----:|:-------:|------:|
| 1 | `k_Treg_death` | death | 1.20 | #2 | --- | 1.19 |
| 2 | `q_nCD8_LN_in` | trafficking | 1.20 | #8 | --- | 1.16 |
| 3 | `q_nCD8_P_out` | trafficking | 1.20 | #11 | --- | 1.14 |
| 4 | `k_K_g` | rate | 1.00 | #1 | --- | 1.00 |
| 5 | `rho_Treg_max` | fraction | 1.00 | #10 | --- | 0.95 |
| 6 | `VEGF_norm_50` | EC50 | 1.00 | #12 | --- | 0.94 |
| 7 | `k_T_activation_per_APC` | activation | 1.00 | #18 | --- | 0.91 |
| 8 | `k_glc_tumor` | rate | 1.00 | #31 | --- | 0.85 |
| 9 | `q_Treg_T_in` | trafficking | 1.20 | #61 | --- | 0.83 |
| 10 | `k_cell_clear` | degradation | 1.00 | #39 | --- | 0.80 |
| 11 | `q_nTreg_P_out` | trafficking | 1.20 | #72 | --- | 0.76 |
| 12 | `k_psc_activation_apCAF` | activation | 1.00 | #49 | --- | 0.75 |
| 13 | `k_psc_const` | rate | 1.00 | #50 | --- | 0.75 |
| 14 | `k_nCD8_death` | death | 1.20 | #29 | --- | 0.72 |
| 15 | `q_nTreg_LN_in` | trafficking | 1.20 | #82 | --- | 0.70 |
| 16 | `k_psc_encounter` | rate | 1.00 | #60 | --- | 0.70 |
| 17 | `k_iCAF_to_myCAF` | rate | 1.36 (npe) | #5 | 1 | 0.66 |
| 18 | `k_Treg_pro_tumor` | proliferation | 0.70 | #15 | --- | 0.65 |
| 19 | `k_K_d` | rate | 0.70 | #16 | --- | 0.65 |
| 20 | `k_C1_death` | death | 0.70 | #23 | --- | 0.62 |
| | *...197 more* | | | | | |

### Low-hanging fruit

EC50s → `direct_fit` (Hill curve from dose-response). Secretion rates → `batch_accumulation` (ELISA).

| Parameter | Type | Sigma | PRCC | Units |
|-----------|------|------:|-----:|-------|
| `VEGF_norm_50` | EC50 | 1.00 | #12 | picogram/milliliter |
| `k_IL2_sec` | secretion | 0.70 | #28 | nanomole/cell/hour |
| `k_vas_Csec` | secretion | 0.70 | #35 | picogram/cell/day |
| `k_TGFb_Tsec` | secretion | 0.70 | #43 | nanomole/cell/day |
| `CD28_CD8X_50` | EC50 | 1.00 | #99 | molecule/micrometer^2 |
| `k_lac_Csec` | secretion | 0.70 | #62 | micromole/cell/day |
| `TGFb_50` | EC50 | 0.70 | #6 | nanomolarity |
| `IL10_50` | EC50 | 0.70 | #66 | picomolarity |
| `k_IL10_sec` | secretion | 0.70 | #67 | nanomole/cell/day |
| `DAMP_50` | EC50 | 1.00 | #106 | cell/day |
| `VEGF_50` | EC50 | 0.70 | #71 | picogram/milliliter |
| `k_CXCL12_sec_cancer` | secretion | 0.80 | #54 | nanomolarity*liter/(cell*day) |
| `EC50_P1_mature` | EC50 | 1.00 | #117 | nanomolarity |
| `IL12_50` | EC50 | 0.70 | #86 | picomolarity |
| `k_IL12_Msec` | secretion | 0.70 | #90 | nanomole/cell/day |

### Parameter group gaps

Extracting one member constrains the whole group via partial pooling.

| Group | Coverage | Still needed |
|-------|:--------:|-------------|
| CAF_death_rates | 1/4 | `k_qpsc_death`, `k_iCAF_death`, `k_apCAF_death` |
| CAF_prolif_rates | 2/3 | `k_apCAF_prolif` |
| CXCL12_secretion_rates | 1/2 | `k_CXCL12_sec_cancer` |
| IL6_EC50s | 1/3 | `IL6_50_MDSC`, `IL6_50_iCAF` |
| TGFb_EC50_fibroblast | 2/3 | `TGFb_50_col_sec` |
| TGFb_EC50_immune | 1/4 | `TGFb_50`, `TGFb_50_Teff`, `TGFb_50_NK` |
| naive_T_death_rates | 0/2 | `k_nCD8_death`, `k_nTreg_death` |

*Remaining by type: **rate** 59 | **EC50** 43 | **secretion** 24 | **death** 16 | **degradation** 15 | **trafficking** 14 | **count** 12 | **fraction** 10 | **proliferation** 8 | **activation** 6 | **biophysical** 5 | **killing** 2 | **polarization** 2 | **exhaustion** 1*

---

## Are my existing targets working?

### Weak targets

These have submodel targets but the data barely moved the prior. The target may be uninformative, or the translation sigma is too large.

| Parameter | Contraction | Targets |
|-----------|:-----------:|---------|
| `k_psc_activation_myCAF` | -inf% | TGFb_50_CAF_act_bachem1992, k_psc_activation_myCAF_bachem1993, psc_activation_myCAF_biffi2019 |
| `TGFb_50_CAF_act` | -704% | TGFb_50_CAF_act_bachem1992, caf_interconversion_biffi2019, k_psc_activation_myCAF_bachem1993, psc_activation_myCAF_biffi2019 |
| `n_IL1` | -700% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023 |
| `TGFb_50_IL1R1` | -367% | caf_interconversion_biffi2019 |
| `TGFb_50_col_sec` | -358% |  |
| `k_myCAF_to_iCAF` | -84% | caf_interconversion_biffi2019 |
| `k_iCAF_to_myCAF` | -84% | caf_interconversion_biffi2019 |
| `k_myCAF_death` | -9% | k_myCAF_death_kisseleva2012 |
| `E_50_fib` | -8% | E_50_fib_YAP_chang2025 |
| `IL6_50_M2` | -7% | IL6_50_M2_fernando2014 |
| `E_50_Texh` | -7% | E_50_Texh_IFNg_saitakis2017, E_50_Texh_TNFa_saitakis2017 |
| `k_CXCL12_deg` | 2% | k_CXCL12_sec_iCAF_PDAC_deriv001, k_CXCL12_sec_iCAF_PDAC_deriv002 |
| `k_APC_mature_ID` | 2% | k_APC_mature_ID_dc_maturation_kinetics |
| `n_stiff` | 10% | stiffness_collagen_power_law_rubiano2018 |
| `k_IL6_deg` | 21% | k_IL6_sec_iCAF_saga2018 |
| `k_M1_pol` | 23% | k_M1_pol_k_M2_pol_ratio_DeSimoni2023_PDAC_IHC, k_Mac_rec_Chen2015_CD68_PDAC_IHC |
| `k_MDSC_death` | 23% | k_MDSC_rec_Hong2015_B16_MDSC_fraction |
| `TGFb_50_APC` | 24% | TGFb_50_APC_PDAC_deriv001 |
| `k_apCAF_prolif` | 26% |  |
| `k_MDSC_rec` | 27% | k_MDSC_rec_Hong2015_B16_MDSC_fraction |
| `k_IL1_deg` | 29% | k_IL1_sec_PDAC_deriv001 |
| `f_stroma_max` | 33% | f_stroma_max_PDAC_deriv001 |

### SBC calibration (NPE components)

7/11 params well-calibrated (KS p > 0.01)

| Parameter | KS p-value | Mean Rank | Issue |
|-----------|:---------:|:---------:|-------|
| `IL1_50` | 0.0000 | 102.8 | underconfident (too wide) |
| `TGFb_50_CAF_act` | 0.1433 | 95.1 | --- |
| `TGFb_50_IL1R1` | 0.1163 | 96.5 | --- |
| `TGFb_50_col_sec` | 0.4547 | 98.4 | --- |
| `k_apCAF_prolif` | 0.8173 | 99.6 | --- |
| `k_iCAF_prolif` | 0.0000 | 97.0 | underconfident (too wide) |
| `k_iCAF_to_myCAF` | 0.0464 | 103.6 | --- |
| `k_myCAF_prolif` | 0.0000 | 89.1 | posterior biased high |
| `k_myCAF_to_iCAF` | 0.6730 | 101.8 | --- |
| `k_psc_activation_myCAF` | 0.1044 | 94.8 | --- |
| `n_IL1` | 0.0000 | 116.1 | posterior biased low |

![SBC Rank ECDF](parameter_audit_report_files/sbc_rank_ecdf.png)

### Posterior predictive coverage

**100/140** observables covered by 95% CI (71%)

![PPC Histograms](parameter_audit_report_files/ppc_coverage.png)

### Contraction summary

| Parameter | Prior Sigma | Post Sigma | Median | Contraction | n_eff | r_hat |
|-----------|:----------:|:---------:|-------:|:-----------:|------:|------:|
| `k_myCAF_prolif` | 1.00 | 0.08 | 0.6179 | **99%** | 4000 | --- |
| `k_iCAF_prolif` | 1.00 | 0.18 | 0.3203 | **97%** | 4000 | --- |
| `d_crit_T` | 0.50 | 0.10 | 3.976 | **96%** | 391 | 0.998 |
| `n_pore` | 0.50 | 0.12 | 8.225 | **94%** | 397 | 0.999 |
| `N_IL2_CD8` | 0.50 | 0.16 | 5.909 | **90%** | 196 | 1.008 |
| `n_CD8_clones` | 0.70 | 0.25 | 14.03 | **87%** | 165 | 1.000 |
| `k_CCL5_sec_iCAF` | 0.70 | 0.27 | 2.838e-10 | **85%** | 394 | 1.002 |
| `k_col_deg` | 1.20 | 0.52 | 0.003877 | **81%** | 200 | 0.999 |
| `k_vas_myCAF_sec` | 1.00 | 0.48 | 0.001445 | **77%** | 327 | 1.000 |
| `k_CXCL12_sec_iCAF` | 1.20 | 0.59 | 3.972e-10 | **75%** | 3771 | 1.003 |
| `E_ref` | 0.50 | 0.26 | 1.009 | **73%** | 3256 | 1.000 |
| `phi_col_ref` | 0.50 | 0.27 | 0.1379 | **72%** | 1908 | 1.000 |
| `CXCL12_50_Texcl` | 1.20 | 0.64 | 5.987 | **72%** | 221 | 0.999 |
| `q_CD8_T_in` | 1.20 | 0.65 | 0.0003627 | **71%** | 489 | 0.998 |
| `k_col_myCAF_sec` | 1.20 | 0.65 | 1.198e-08 | **71%** | 2743 | 1.000 |
| `k_IL1_sec` | 1.00 | 0.55 | 4.655e-11 | **70%** | 318 | 0.999 |
| `k_IFNg_Tsec` | 0.70 | 0.41 | 4.614e-12 | **65%** | 177 | 0.999 |
| `n_Texh` | 0.70 | 0.42 | 0.2404 | **64%** | 4181 | 1.000 |
| `IL2_50` | 0.50 | 0.31 | 0.294 | **60%** | 219 | 1.002 |
| `k_M2_pol` | 1.00 | 0.63 | 0.2324 | **60%** | 3933 | 1.000 |
| `CXCL9_50_Trec` | 0.70 | 0.45 | 1.108 | **59%** | 351 | 0.998 |
| `IFNg_50_CXCL9` | 0.70 | 0.45 | 5.671e-05 | **58%** | 348 | 0.999 |
| `k_C1_growth` | 0.70 | 0.46 | 0.008138 | **57%** | 1514 | 1.000 |
| `rho_Th_max` | 0.31 | 0.20 | 1.12e+07 | **57%** | 214 | 0.998 |
| `n_fib` | 0.70 | 0.46 | 0.3064 | **56%** | 412 | 0.998 |
| `d_pore_ref` | 0.50 | 0.33 | 4.046 | **56%** | 3040 | 1.000 |
| `k_CXCL12_sec_cancer` | 1.20 | 0.80 | 2.948e-10 | **56%** | 4433 | 1.001 |
| `EC50_GMCSF` | 1.10 | 0.76 | 0.002843 | **53%** | 209 | 0.999 |
| `k_NK_kill` | 0.93 | 0.64 | 5.462 | **52%** | 188 | 0.999 |
| `k_IL2_deg` | 0.77 | 0.53 | 0.08753 | **52%** | 186 | 0.998 |
| `k_TGFb_sec_myCAF` | 1.00 | 0.72 | 1.007e-09 | 48% | 165 | 1.000 |
| `APC0_cDC1_T` | 0.70 | 0.51 | 5.075e+05 | 47% | 195 | 1.005 |
| `k_Mac_death` | 0.70 | 0.52 | 0.007504 | 46% | 5019 | 1.000 |
| `f_col_basal` | 0.50 | 0.38 | 0.5948 | 42% | 3366 | 1.000 |
| `k_IL6_sec_iCAF` | 0.70 | 0.54 | 7.024e-10 | 42% | 262 | 1.000 |
| `IL1_50` | 1.00 | 0.77 | 0.5356 | 40% | 4000 | --- |
| `k_Mac_rec` | 0.70 | 0.54 | 8.938e+05 | 39% | 5332 | 1.000 |
| `f_stroma_max` | 0.70 | 0.57 | 2.398 | 33% | 236 | 0.998 |
| `k_IL1_deg` | 0.50 | 0.42 | 2.808 | 29% | 449 | 0.998 |
| `k_MDSC_rec` | 0.70 | 0.60 | 1.064e+05 | 27% | 488 | 1.000 |
| `k_apCAF_prolif` | 1.00 | 0.86 | 0.2282 | 26% | 4000 | --- |
| `TGFb_50_APC` | 0.70 | 0.61 | 0.0331 | 24% | 234 | 0.998 |
| `k_MDSC_death` | 0.70 | 0.61 | 0.02222 | 23% | 524 | 0.998 |
| `k_M1_pol` | 1.00 | 0.88 | 0.03284 | 23% | 3632 | 1.000 |
| `k_IL6_deg` | 0.50 | 0.44 | 0.8079 | 21% | 283 | 0.999 |
| `n_stiff` | 0.50 | 0.47 | 1.556 | ~10%~ | 2017 | 1.000 |
| `k_APC_mature_ID` | 0.85 | 0.84 | 2.924 | ~2%~ | 260 | 1.007 |
| `k_CXCL12_deg` | 0.50 | 0.50 | 1.495 | ~2%~ | 4092 | 1.001 |
| `E_50_Texh` | 0.70 | 0.72 | 4.549 | _-7%_ | 3303 | 1.000 |
| `IL6_50_M2` | 0.70 | 0.73 | 0.2227 | _-7%_ | 344 | 0.999 |
| `E_50_fib` | 0.70 | 0.73 | 6.797 | _-8%_ | 399 | 0.999 |
| `k_myCAF_death` | 0.50 | 0.52 | 0.01678 | _-9%_ | 198 | 0.998 |
| `k_iCAF_to_myCAF` | 1.00 | 1.36 | 0.3102 | _-84%_ | 4000 | --- |
| `k_myCAF_to_iCAF` | 0.70 | 0.95 | 0.04351 | _-84%_ | 4000 | --- |
| `TGFb_50_col_sec` | 0.70 | 1.50 | 0.09578 | _-358%_ | 4000 | --- |
| `TGFb_50_IL1R1` | 0.70 | 1.51 | 0.1438 | _-367%_ | 4000 | --- |
| `n_IL1` | 0.70 | 1.98 | 7.678e+07 | _-700%_ | 4000 | --- |
| `TGFb_50_CAF_act` | 0.70 | 1.99 | 0.1466 | _-704%_ | 4000 | --- |
| `k_psc_activation_myCAF` | 1.00 | inf | 0.4777 | _-inf%_ | 4000 | --- |

### Prior vs posterior marginals

![Prior vs posterior marginals](parameter_audit_report_files/prior_vs_posterior_marginals.png)

### Joint posterior pairs

![Joint posterior corner plot](parameter_audit_report_files/joint_posterior_corner.png)

---

## What's left before stage 2?

**56/217** parameters have submodel targets (26%).

Of **111 PRCC-significant** parameters, **24** have targets (22%).

### Covered (56)

| Parameter | Type | Targets | Group | PRCC |
|-----------|------|:-------:|-------|-----:|
| `APC0_cDC1_T` | rate | 1 |  | #34 |
| `CXCL12_50_Texcl` | EC50 | 1 |  | #26 |
| `CXCL9_50_Trec` | EC50 | 1 |  | #129 |
| `EC50_GMCSF` | EC50 | 1 |  | #189 |
| `E_50_Texh` | EC50 | 2 |  |  |
| `E_50_fib` | EC50 | 1 |  |  |
| `E_ref` | biophysical | 2 |  |  |
| `IFNg_50_CXCL9` | EC50 | 1 |  | #130 |
| `IL1_50` | EC50 | 3 |  |  |
| `IL2_50` | EC50 | 1 |  | #142 |
| `IL6_50_M2` | EC50 | 1 | IL6_EC50s | #126 |
| `N_IL2_CD8` | count | 1 |  | #21 |
| `TGFb_50_APC` | EC50 | 1 | TGFb_EC50_immune | #46 |
| `TGFb_50_CAF_act` | EC50 | 4 | TGFb_EC50_fibroblast |  |
| `TGFb_50_IL1R1` | EC50 | 1 | TGFb_EC50_fibroblast |  |
| `d_crit_T` | biophysical | 1 |  |  |
| `d_pore_ref` | biophysical | 1 |  |  |
| `f_col_basal` | fraction | 2 |  |  |
| `f_stroma_max` | fraction | 1 |  | #7 |
| `k_APC_mature_ID` | rate | 1 |  | #153 |
| `k_C1_growth` | rate | 2 |  | #4 |
| `k_CCL5_sec_iCAF` | secretion | 1 |  | #131 |
| `k_CXCL12_deg` | degradation | 2 |  |  |
| `k_CXCL12_sec_iCAF` | secretion | 2 | CXCL12_secretion_rates | #57 |
| `k_IFNg_Tsec` | secretion | 1 |  | #118 |
| `k_IL1_deg` | degradation | 1 |  |  |
| `k_IL1_sec` | secretion | 1 |  |  |
| `k_IL2_deg` | degradation | 1 |  | #165 |
| `k_IL6_deg` | degradation | 1 |  |  |
| `k_IL6_sec_iCAF` | secretion | 1 |  | #63 |
| `k_M1_pol` | polarization | 2 |  | #47 |
| `k_M2_pol` | polarization | 2 |  | #22 |
| `k_MDSC_death` | death | 1 |  | #81 |
| `k_MDSC_rec` | trafficking | 1 |  | #78 |
| `k_Mac_death` | death | 2 |  | #19 |
| `k_Mac_rec` | trafficking | 2 |  | #20 |
| `k_NK_kill` | killing | 1 |  | #112 |
| `k_TGFb_sec_myCAF` | secretion | 1 |  | #17 |
| `k_col_deg` | degradation | 1 |  |  |
| `k_col_myCAF_sec` | secretion | 1 |  |  |
| `k_iCAF_prolif` | proliferation | 2 | CAF_prolif_rates | #53 |
| `k_iCAF_to_myCAF` | rate | 1 |  | #5 |
| `k_myCAF_death` | death | 1 | CAF_death_rates | #51 |
| `k_myCAF_prolif` | proliferation | 5 | CAF_prolif_rates | #14 |
| `k_myCAF_to_iCAF` | rate | 1 |  | #13 |
| `k_psc_activation_myCAF` | activation | 3 |  | #64 |
| `k_vas_myCAF_sec` | secretion | 1 |  | #134 |
| `n_CD8_clones` | count | 1 |  | #24 |
| `n_IL1` | count | 2 |  |  |
| `n_Texh` | count | 2 |  |  |
| `n_fib` | count | 1 |  |  |
| `n_pore` | count | 1 |  |  |
| `n_stiff` | count | 1 |  |  |
| `phi_col_ref` | biophysical | 2 |  |  |
| `q_CD8_T_in` | trafficking | 1 |  | #9 |
| `rho_Th_max` | fraction | 1 |  |  |

### Stage 2 runs available

- **sbi_baseline_allparams** — 194 parameters
- **sbi_baseline_no_treatment_tier1** — 30 parameters
- **sbi_baseline_sa97** — 97 parameters
- **sbi_baseline_tier1** — 30 parameters
- **sbi_gvax_neoadjuvant_zheng2022_tier1** — 30 parameters
- **sbi_multi_tier1** — 30 parameters
