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
| 14 | `k_iCAF_to_myCAF` | rate | 1.47 (npe) | #5 | 1 | 0.72 |
| 15 | `k_nCD8_death` | death | 1.20 | #29 | --- | 0.72 |
| 16 | `q_nTreg_LN_in` | trafficking | 1.20 | #82 | --- | 0.70 |
| 17 | `k_psc_encounter` | rate | 1.00 | #60 | --- | 0.70 |
| 18 | `TGFb_50` | EC50 | 0.96 (npe) | #6 | --- | 0.66 |
| 19 | `k_Treg_pro_tumor` | proliferation | 0.70 | #15 | --- | 0.65 |
| 20 | `k_K_d` | rate | 0.70 | #16 | --- | 0.65 |
| | *...197 more* | | | | | |

### Low-hanging fruit

EC50s → `direct_fit` (Hill curve from dose-response). Secretion rates → `batch_accumulation` (ELISA).

| Parameter | Type | Sigma | PRCC | Units |
|-----------|------|------:|-----:|-------|
| `VEGF_norm_50` | EC50 | 1.00 | #12 | picogram/milliliter |
| `TGFb_50` | EC50 | 0.96 | #6 | nanomolarity |
| `k_IL2_sec` | secretion | 0.70 | #28 | nanomole/cell/hour |
| `k_vas_Csec` | secretion | 0.70 | #35 | picogram/cell/day |
| `k_TGFb_Tsec` | secretion | 0.70 | #43 | nanomole/cell/day |
| `IL6_50_iCAF` | EC50 | 1.18 | #75 | nanomolarity |
| `CD28_CD8X_50` | EC50 | 1.00 | #99 | molecule/micrometer^2 |
| `k_lac_Csec` | secretion | 0.70 | #62 | micromole/cell/day |
| `IL10_50` | EC50 | 0.70 | #66 | picomolarity |
| `k_IL10_sec` | secretion | 0.70 | #67 | nanomole/cell/day |
| `DAMP_50` | EC50 | 1.00 | #106 | cell/day |
| `VEGF_50` | EC50 | 0.70 | #71 | picogram/milliliter |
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
| `IL1_50` | -inf% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023, caf_interconversion_biffi2019 |
| `k_myCAF_death` | -28160% | k_myCAF_death_kisseleva2012 |
| `k_qpsc_death` | -9666% |  |
| `k_IL1_deg` | -2315% | k_IL1_sec_PDAC_deriv001 |
| `k_apCAF_death` | -1402% |  |
| `k_iCAF_death` | -993% |  |
| `n_Texh` | -418% | E_50_Texh_IFNg_saitakis2017, E_50_Texh_TNFa_saitakis2017 |
| `n_IL1` | -284% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023 |
| `k_IL1_sec` | -254% | k_IL1_sec_PDAC_deriv001 |
| `k_myCAF_to_iCAF` | -203% | caf_interconversion_biffi2019 |
| `TGFb_50_col_sec` | -188% |  |
| `TGFb_50_IL1R1` | -186% | caf_interconversion_biffi2019 |
| `IL6_50_iCAF` | -186% |  |
| `E_50_fib` | -161% | E_50_fib_YAP_chang2025 |
| `TGFb_50_NK` | -132% |  |
| `k_iCAF_to_myCAF` | -116% | caf_interconversion_biffi2019 |
| `TGFb_50_CAF_act` | -105% | TGFb_50_CAF_act_bachem1992, caf_interconversion_biffi2019, k_psc_activation_myCAF_bachem1993, psc_activation_myCAF_biffi2019 |
| `TGFb_50` | -90% |  |
| `IL6_50_MDSC` | -53% |  |
| `k_IL6_deg` | -44% | k_IL6_sec_iCAF_saga2018 |
| `TGFb_50_Teff` | -30% |  |
| `k_IL6_sec_iCAF` | -24% | k_IL6_sec_iCAF_saga2018 |
| `k_MDSC_rec` | -24% | k_MDSC_rec_Hong2015_B16_MDSC_fraction |
| `k_MDSC_death` | -19% | k_MDSC_rec_Hong2015_B16_MDSC_fraction |
| `k_CXCL12_deg` | -12% | k_CXCL12_sec_iCAF_PDAC_deriv001, k_CXCL12_sec_iCAF_PDAC_deriv002 |
| `n_stiff` | 6% | stiffness_collagen_power_law_rubiano2018 |
| `k_M1_pol` | 14% | k_M1_pol_k_M2_pol_ratio_DeSimoni2023_PDAC_IHC, k_Mac_rec_Chen2015_CD68_PDAC_IHC |
| `k_Mac_death` | 28% | k_M1_pol_k_M2_pol_ratio_DeSimoni2023_PDAC_IHC, k_Mac_rec_Chen2015_CD68_PDAC_IHC |
| `k_Mac_rec` | 29% | k_M1_pol_k_M2_pol_ratio_DeSimoni2023_PDAC_IHC, k_Mac_rec_Chen2015_CD68_PDAC_IHC |
| `IFNg_50_CXCL9` | 32% | ifng_50_cxcl9_antonelli2010 |

### Contraction summary

| Parameter | Prior Sigma | Post Sigma | Median | Contraction |
|-----------|:----------:|:---------:|-------:|:-----------:|
| `APC0_cDC1_T` | 0.70 | 0.00 | 4.613e+05 | **100%** |
| `CXCL12_50_Texcl` | 1.20 | 0.01 | 9.423 | **100%** |
| `CXCL9_50_Trec` | 0.70 | 0.00 | 1.618 | **100%** |
| `EC50_GMCSF` | 1.10 | 0.00 | 0.002936 | **100%** |
| `E_ref` | 0.50 | 0.00 | 1.073 | **100%** |
| `IL2_50` | 0.50 | 0.00 | 0.3066 | **100%** |
| `d_crit_T` | 0.50 | 0.00 | 3.822 | **100%** |
| `f_col_basal` | 0.50 | 0.00 | 0.6325 | **100%** |
| `f_stroma_max` | 0.70 | 0.00 | 1.488 | **100%** |
| `k_APC_mature_ID` | 0.85 | 0.00 | 2.237 | **100%** |
| `k_C1_growth` | 0.70 | 0.00 | 0.006858 | **100%** |
| `k_IFNg_Tsec` | 0.70 | 0.00 | 4.554e-12 | **100%** |
| `k_IL2_deg` | 0.77 | 0.00 | 0.09083 | **100%** |
| `k_NK_kill` | 0.93 | 0.00 | 5.542 | **100%** |
| `k_col_deg` | 1.20 | 0.00 | 0.003469 | **100%** |
| `k_col_myCAF_sec` | 1.20 | 0.01 | 1.459e-08 | **100%** |
| `n_pore` | 0.50 | 0.00 | 8.539 | **100%** |
| `N_IL2_CD8` | 0.50 | 0.01 | 5.788 | **100%** |
| `k_CCL5_sec_iCAF` | 0.70 | 0.02 | 3.097e-11 | **100%** |
| `IL6_50_M2` | 0.70 | 0.06 | 2.984 | **99%** |
| `rho_Th_max` | 0.31 | 0.03 | 2.296e+07 | **99%** |
| `k_TGFb_sec_myCAF` | 1.00 | 0.08 | 4.602e-09 | **99%** |
| `d_pore_ref` | 0.50 | 0.04 | 4.388 | **99%** |
| `TGFb_50_APC` | 0.70 | 0.07 | 0.003831 | **99%** |
| `n_CD8_clones` | 0.70 | 0.07 | 10.94 | **99%** |
| `k_myCAF_prolif` | 1.00 | 0.11 | 0.5838 | **99%** |
| `phi_col_ref` | 0.50 | 0.06 | 0.1309 | **98%** |
| `k_iCAF_prolif` | 1.00 | 0.12 | 0.2818 | **98%** |
| `k_CXCL12_sec_iCAF` | 1.20 | 0.33 | 1.746e-10 | **92%** |
| `E_50_Texh` | 0.70 | 0.20 | 10.74 | **92%** |
| `q_CD8_T_in` | 1.20 | 0.42 | 8.054e-05 | **88%** |
| `k_psc_activation_myCAF` | 1.00 | 0.41 | 0.2572 | **83%** |
| `k_vas_myCAF_sec` | 1.00 | 0.51 | 0.0008493 | **74%** |
| `k_CXCL12_sec_cancer` | 1.20 | 0.70 | 1.511e-10 | **66%** |
| `n_fib` | 0.70 | 0.48 | 0.02857 | **53%** |
| `k_apCAF_prolif` | 1.00 | 0.70 | 0.2557 | **52%** |
| `k_M2_pol` | 1.00 | 0.73 | 0.2266 | 46% |
| `IFNg_50_CXCL9` | 0.70 | 0.58 | 3.309e-05 | 32% |
| `k_Mac_rec` | 0.70 | 0.59 | 9.201e+05 | 29% |
| `k_Mac_death` | 0.70 | 0.60 | 0.007118 | 28% |
| `k_M1_pol` | 1.00 | 0.93 | 0.03464 | ~14%~ |
| `n_stiff` | 0.50 | 0.48 | 1.665 | ~6%~ |
| `k_CXCL12_deg` | 0.50 | 0.53 | 1.371 | _-12%_ |
| `k_MDSC_death` | 0.70 | 0.76 | 0.02322 | _-19%_ |
| `k_MDSC_rec` | 0.70 | 0.78 | 9.346e+04 | _-24%_ |
| `k_IL6_sec_iCAF` | 0.70 | 0.78 | 3.019e-10 | _-24%_ |
| `TGFb_50_Teff` | 0.70 | 0.80 | 0.02319 | _-30%_ |
| `k_IL6_deg` | 0.50 | 0.60 | 2.138 | _-44%_ |
| `IL6_50_MDSC` | 0.70 | 0.86 | 0.7703 | _-53%_ |
| `TGFb_50` | 0.70 | 0.96 | 0.01718 | _-90%_ |
| `TGFb_50_CAF_act` | 0.70 | 1.00 | 0.03751 | _-105%_ |
| `k_iCAF_to_myCAF` | 1.00 | 1.47 | 0.09902 | _-116%_ |
| `TGFb_50_NK` | 0.70 | 1.07 | 0.01407 | _-132%_ |
| `E_50_fib` | 0.70 | 1.13 | 0.2658 | _-161%_ |
| `IL6_50_iCAF` | 0.70 | 1.18 | 0.3561 | _-186%_ |
| `TGFb_50_IL1R1` | 0.70 | 1.18 | 0.05348 | _-186%_ |
| `TGFb_50_col_sec` | 0.70 | 1.19 | 0.0583 | _-188%_ |
| `k_myCAF_to_iCAF` | 0.70 | 1.22 | 0.05002 | _-203%_ |
| `k_IL1_sec` | 1.00 | 1.88 | 2.632e-10 | _-254%_ |
| `n_IL1` | 0.70 | 1.37 | 0.1754 | _-284%_ |
| `n_Texh` | 0.70 | 1.59 | 2.902e-22 | _-418%_ |
| `k_iCAF_death` | 0.50 | 1.65 | 0.07444 | _-993%_ |
| `k_apCAF_death` | 0.50 | 1.94 | 0.1284 | _-1402%_ |
| `k_IL1_deg` | 0.50 | 2.46 | 1.939 | _-2315%_ |
| `k_qpsc_death` | 0.50 | 4.94 | 0.2754 | _-9666%_ |
| `k_myCAF_death` | 0.50 | 8.41 | 5301 | _-28160%_ |
| `IL1_50` | 1.00 | inf | 66.69 | _-inf%_ |

### Prior vs posterior marginals

![Prior vs posterior marginals](parameter_audit_report_files/prior_vs_posterior_marginals.png)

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
