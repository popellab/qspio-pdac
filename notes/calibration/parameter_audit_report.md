# Parameter Coverage Audit

**[=====---------------] 56/217 parameters covered (26%)**

---

## What should I extract next?

Top unconstrained parameters ranked by impact (PRCC sensitivity x uncertainty):

| # | Parameter | Type | Sigma | PRCC | Score |
|--:|-----------|------|------:|-----:|------:|
| 1 | `k_Treg_death` | death | 1.20 | #2 | 1.19 |
| 2 | `q_nCD8_LN_in` | trafficking | 1.20 | #8 | 1.16 |
| 3 | `q_nCD8_P_out` | trafficking | 1.20 | #11 | 1.14 |
| 4 | `k_K_g` | rate | 1.00 | #1 | 1.00 |
| 5 | `rho_Treg_max` | fraction | 1.00 | #10 | 0.95 |
| 6 | `VEGF_norm_50` | EC50 | 1.00 | #12 | 0.94 |
| 7 | `k_T_activation_per_APC` | activation | 1.00 | #18 | 0.91 |
| 8 | `k_glc_tumor` | rate | 1.00 | #31 | 0.85 |
| 9 | `q_Treg_T_in` | trafficking | 1.20 | #61 | 0.83 |
| 10 | `k_cell_clear` | degradation | 1.00 | #39 | 0.80 |
| 11 | `q_nTreg_P_out` | trafficking | 1.20 | #72 | 0.76 |
| 12 | `k_psc_activation_apCAF` | activation | 1.00 | #49 | 0.75 |
| 13 | `k_psc_const` | rate | 1.00 | #50 | 0.75 |
| 14 | `k_nCD8_death` | death | 1.15 | #29 | 0.72 |
| 15 | `q_nTreg_LN_in` | trafficking | 1.20 | #82 | 0.70 |
| | *...146 more* | | | | |

### Low-hanging fruit

EC50s → `direct_fit` (Hill curve from dose-response). Secretion rates → `batch_accumulation` (ELISA).

| Parameter | Type | Sigma | PRCC | Units |
|-----------|------|------:|-----:|-------|
| `VEGF_norm_50` | EC50 | 1.00 | #12 | picogram/milliliter |
| `k_CXCL12_sec_cancer` | secretion | 1.20 | #54 | nanomolarity*liter/(cell*day) |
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

*Remaining by type: **rate** 54 | **EC50** 31 | **secretion** 16 | **death** 13 | **trafficking** 11 | **degradation** 10 | **fraction** 7 | **proliferation** 6 | **activation** 5 | **count** 5 | **exhaustion** 1 | **killing** 1 | **biophysical** 1*

---

## Are my existing targets working?

### Conflicting targets

These parameters get >3x different estimates from different targets. The targets may have incompatible data, missing Hill functions, or unit errors.

**`k_myCAF_prolif`** (3.7x spread)

| Target | Median | Contraction |
|--------|-------:|:-----------:|
| caf_interconversion_biffi2019 | 0.2126 | -18% |
| caf_prolif_rates_biffi2019 | 0.7773 | 96% |
| k_myCAF_prolif_bachem1992 | 0.244 | 46% |
| k_psc_activation_myCAF_bachem1993 | 0.231 | 10% |
| psc_activation_myCAF_biffi2019 | 0.213 | 59% |

### Weak targets

These have submodel targets but the data barely moved the prior. The target may be uninformative, or the translation sigma is too large.

| Parameter | Contraction | Targets |
|-----------|:-----------:|---------|
| `n_IL1` | -485% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023 |
| `k_apCAF_death` | -72% |  |
| `k_qpsc_death` | -60% |  |
| `k_iCAF_death` | -56% |  |
| `IL6_50_M2` | -48% | IL6_50_M2_fernando2014 |
| `IL6_50_iCAF` | -46% |  |
| `IL1_50` | -42% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023, caf_interconversion_biffi2019 |
| `k_myCAF_death` | -41% | k_myCAF_death_kisseleva2012 |
| `IL6_50_MDSC` | -39% |  |
| `TGFb_50_NK` | -35% |  |
| `TGFb_50` | -29% |  |
| `TGFb_50_APC` | -11% | TGFb_50_APC_PDAC_deriv001 |
| `TGFb_50_col_sec` | -2% |  |
| `k_APC_mature_ID` | -0% | k_APC_mature_ID_dc_maturation_kinetics |
| `k_iCAF_to_myCAF` | 0% | caf_interconversion_biffi2019 |
| `TGFb_50_CAF_act` | 2% | TGFb_50_CAF_act_bachem1992, caf_interconversion_biffi2019, k_psc_activation_myCAF_bachem1993, psc_activation_myCAF_biffi2019 |
| `TGFb_50_IL1R1` | 2% | caf_interconversion_biffi2019 |
| `n_stiff` | 3% | stiffness_collagen_power_law_rubiano2018 |
| `E_50_Texh` | 3% | E_50_Texh_IFNg_saitakis2017, E_50_Texh_TNFa_saitakis2017 |
| `k_nTreg_death` | 5% |  |
| `TGFb_50_Teff` | 6% |  |
| `k_myCAF_to_iCAF` | 8% | caf_interconversion_biffi2019 |
| `k_nCD8_death` | 8% |  |
| `E_50_fib` | 10% | E_50_fib_YAP_chang2025 |
| `k_IL6_deg` | 22% | k_IL6_sec_iCAF_saga2018 |
| `k_CXCL12_deg` | 23% | k_CXCL12_sec_iCAF_PDAC_deriv001, k_CXCL12_sec_iCAF_PDAC_deriv002 |
| `k_MDSC_rec` | 26% | k_MDSC_rec_Hong2015_B16_MDSC_fraction |
| `k_MDSC_death` | 27% | k_MDSC_rec_Hong2015_B16_MDSC_fraction |
| `f_stroma_max` | 27% | f_stroma_max_PDAC_deriv001 |
| `k_M1_pol` | 27% | k_M1_pol_k_M2_pol_ratio_DeSimoni2023_PDAC_IHC, k_Mac_rec_Chen2015_CD68_PDAC_IHC |
| `k_IL1_deg` | 33% | k_IL1_sec_PDAC_deriv001 |
| `k_IL6_sec_iCAF` | 36% | k_IL6_sec_iCAF_saga2018 |

> Joint MCMC had **2 divergences** — may indicate prior-model conflict.

### Contraction summary

| Parameter | Prior Sigma | Post Sigma | Median | Contraction |
|-----------|:----------:|:---------:|-------:|:-----------:|
| `k_myCAF_prolif` | 1.00 | 0.19 | 0.6454 | **96%** |
| `d_crit_T` | 0.50 | 0.10 | 3.961 | **96%** |
| `n_pore` | 0.50 | 0.11 | 8.283 | **95%** |
| `k_iCAF_prolif` | 1.00 | 0.24 | 0.3871 | **94%** |
| `N_IL2_CD8` | 0.50 | 0.16 | 5.932 | **90%** |
| `n_CD8_clones` | 0.70 | 0.25 | 14.14 | **87%** |
| `k_CCL5_sec_iCAF` | 0.70 | 0.25 | 2.91e-10 | **87%** |
| `k_apCAF_prolif` | 1.00 | 0.37 | 0.2772 | **87%** |
| `k_vas_myCAF_sec` | 1.00 | 0.48 | 0.001406 | **77%** |
| `k_CXCL12_sec_iCAF` | 1.20 | 0.60 | 2.429e-10 | **75%** |
| `CXCL12_50_Texcl` | 1.20 | 0.63 | 6.012 | **72%** |
| `phi_col_ref` | 0.50 | 0.26 | 0.137 | **72%** |
| `k_IL1_sec` | 1.00 | 0.54 | 4.138e-11 | **71%** |
| `E_ref` | 0.50 | 0.27 | 0.9993 | **70%** |
| `k_col_myCAF_sec` | 1.20 | 0.66 | 1.192e-08 | **70%** |
| `n_Texh` | 0.70 | 0.39 | 0.2432 | **68%** |
| `q_CD8_T_in` | 1.20 | 0.69 | 0.0003719 | **67%** |
| `k_IFNg_Tsec` | 0.70 | 0.40 | 4.587e-12 | **67%** |
| `k_col_deg` | 1.20 | 0.72 | 0.003696 | **64%** |
| `d_pore_ref` | 0.50 | 0.32 | 3.997 | **60%** |
| `k_M2_pol` | 1.00 | 0.65 | 0.2439 | **58%** |
| `k_CXCL12_sec_cancer` | 1.20 | 0.78 | 1.808e-10 | **58%** |
| `IL2_50` | 0.50 | 0.33 | 0.301 | **57%** |
| `k_C1_growth` | 0.70 | 0.46 | 0.008077 | **57%** |
| `CXCL9_50_Trec` | 0.70 | 0.47 | 1.132 | **55%** |
| `EC50_GMCSF` | 1.10 | 0.75 | 0.002823 | **54%** |
| `k_IL2_deg` | 0.77 | 0.53 | 0.09127 | **52%** |
| `rho_Th_max` | 0.31 | 0.21 | 1.158e+07 | **52%** |
| `n_fib` | 0.70 | 0.49 | 0.3157 | **51%** |
| `k_NK_kill` | 0.93 | 0.65 | 5.689 | **51%** |
| `IFNg_50_CXCL9` | 0.70 | 0.50 | 5.683e-05 | 49% |
| `APC0_cDC1_T` | 0.70 | 0.50 | 4.892e+05 | 48% |
| `f_col_basal` | 0.50 | 0.36 | 0.59 | 48% |
| `k_TGFb_sec_myCAF` | 1.00 | 0.73 | 1.037e-09 | 47% |
| `k_Mac_death` | 0.70 | 0.52 | 0.007844 | 44% |
| `k_Mac_rec` | 0.70 | 0.53 | 9.177e+05 | 43% |
| `k_psc_activation_myCAF` | 1.00 | 0.80 | 0.252 | 37% |
| `k_IL6_sec_iCAF` | 0.70 | 0.56 | 6.446e-10 | 36% |
| `k_IL1_deg` | 0.50 | 0.41 | 2.642 | 33% |
| `k_M1_pol` | 1.00 | 0.85 | 0.03754 | 27% |
| `f_stroma_max` | 0.70 | 0.60 | 2.486 | 27% |
| `k_MDSC_death` | 0.70 | 0.60 | 0.02184 | 27% |
| `k_MDSC_rec` | 0.70 | 0.60 | 9.93e+04 | 26% |
| `k_CXCL12_deg` | 0.50 | 0.44 | 1.728 | 23% |
| `k_IL6_deg` | 0.50 | 0.44 | 0.9086 | 22% |
| `E_50_fib` | 0.70 | 0.67 | 7.582 | ~10%~ |
| `k_nCD8_death` | 1.20 | 1.15 | 0.002077 | ~8%~ |
| `k_myCAF_to_iCAF` | 0.70 | 0.67 | 0.04705 | ~8%~ |
| `TGFb_50_Teff` | 0.70 | 0.68 | 0.05456 | ~6%~ |
| `k_nTreg_death` | 1.20 | 1.17 | 0.002111 | ~5%~ |
| `E_50_Texh` | 0.70 | 0.69 | 4.54 | ~3%~ |
| `n_stiff` | 0.50 | 0.49 | 1.607 | ~3%~ |
| `TGFb_50_IL1R1` | 0.70 | 0.69 | 0.04921 | ~2%~ |
| `TGFb_50_CAF_act` | 0.70 | 0.69 | 0.04792 | ~2%~ |
| `k_iCAF_to_myCAF` | 1.00 | 1.00 | 0.1115 | ~0%~ |
| `k_APC_mature_ID` | 0.85 | 0.85 | 2.98 | _-0%_ |
| `TGFb_50_col_sec` | 0.70 | 0.71 | 0.04882 | _-2%_ |
| `TGFb_50_APC` | 0.70 | 0.74 | 0.02901 | _-11%_ |
| `TGFb_50` | 0.70 | 0.80 | 0.04298 | _-29%_ |
| `TGFb_50_NK` | 0.70 | 0.81 | 0.04147 | _-35%_ |
| `IL6_50_MDSC` | 0.70 | 0.82 | 0.1377 | _-39%_ |
| `k_myCAF_death` | 0.50 | 0.59 | 0.01511 | _-41%_ |
| `IL1_50` | 1.00 | 1.19 | 0.01924 | _-42%_ |
| `IL6_50_iCAF` | 0.70 | 0.85 | 0.1327 | _-46%_ |
| `IL6_50_M2` | 0.70 | 0.85 | 0.1366 | _-48%_ |
| `k_iCAF_death` | 0.50 | 0.62 | 0.01726 | _-56%_ |
| `k_qpsc_death` | 0.50 | 0.63 | 0.01059 | _-60%_ |
| `k_apCAF_death` | 0.50 | 0.66 | 0.01649 | _-72%_ |
| `n_IL1` | 0.70 | 1.69 | 0.3583 | _-485%_ |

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
