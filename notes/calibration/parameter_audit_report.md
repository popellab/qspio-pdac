# Parameter Coverage Audit

**[=====---------------] 56/217 parameters covered (26%)**

---

## What should I extract next?

Ranked by impact (PRCC sensitivity x uncertainty). Covered params with weak contraction also appear.

| # | Parameter | Type | Sigma | PRCC | Targets | Score |
|--:|-----------|------|------:|-----:|:-------:|------:|
| 1 | `k_Treg_death` | death | 1.20 | #2 | --- | 1.19 |
| 2 | `q_nCD8_LN_in` | trafficking | 1.20 | #8 | --- | 1.16 |
| 3 | `q_nCD8_P_out` | trafficking | 1.20 | #10 | --- | 1.14 |
| 4 | `k_MMP_M1` | rate | 1.20 | #13 | --- | 1.13 |
| 5 | `k_cell_clear` | degradation | 1.00 | #9 | --- | 0.96 |
| 6 | `rho_Treg_max` | fraction | 1.00 | #11 | --- | 0.95 |
| 7 | `k_K_g` | rate | 1.00 | #21 | --- | 0.90 |
| 8 | `k_T_activation_per_APC` | activation | 1.00 | #26 | --- | 0.87 |
| 9 | `n_CD4_clones` | count | 1.20 | #69 | --- | 0.78 |
| 10 | `q_Treg_T_in` | trafficking | 1.20 | #74 | --- | 0.75 |
| 11 | `k_CD8_exh_death` | death | 1.00 | #53 | --- | 0.73 |
| 12 | `k_nCD8_death` | death | 1.20 | #28 | --- | 0.72 |
| 13 | `k_CD8_basal_exh` | exhaustion | 1.00 | #61 | --- | 0.69 |
| 14 | `k_Th_pro_tumor` | proliferation | 0.80 | #29 | --- | 0.68 |
| 15 | `k_psc_activation_apCAF` | activation | 1.00 | #63 | --- | 0.68 |
| 16 | `k_Treg_pro_tumor` | proliferation | 0.70 | #7 | --- | 0.68 |
| 17 | `k_CD8` | rate | 1.00 | #66 | --- | 0.66 |
| 18 | `n_T_expansion_burst` | count | 0.70 | #27 | --- | 0.61 |
| 19 | `k_psc_encounter` | rate | 1.00 | #78 | --- | 0.60 |
| 20 | `k_IL2_sec` | secretion | 0.70 | #30 | --- | 0.60 |
| | *...197 more* | | | | | |

### Low-hanging fruit

EC50s → `direct_fit` (Hill curve from dose-response). Secretion rates → `batch_accumulation` (ELISA).

| Parameter | Type | Sigma | PRCC | Units |
|-----------|------|------:|-----:|-------|
| `k_IL2_sec` | secretion | 0.70 | #30 | nanomole/cell/hour |
| `ArgI_50_Treg` | EC50 | 1.00 | #86 | nanomolarity |
| `IL10_50` | EC50 | 0.70 | #57 | picomolarity |
| `CD28_CD8X_50` | EC50 | 1.00 | #101 | molecule/micrometer^2 |
| `k_vas_Csec` | secretion | 0.70 | #62 | picogram/cell/day |
| `k_IL10_sec` | secretion | 0.70 | #64 | nanomole/cell/day |
| `k_CXCL12_sec_cancer` | secretion | 0.80 | #44 | nanomolarity*liter/(cell*day) |
| `P1_50_apCAF` | EC50 | 1.20 | #125 | molarity |
| `VEGF_norm_50` | EC50 | 1.00 | #119 | picogram/milliliter |
| `k_TGFb_Tsec` | secretion | 0.70 | #87 | nanomole/cell/day |
| `phi_col_50_Kmax` | EC50 | 0.70 | #96 | dimensionless |
| `IL10_50_NK` | EC50 | 1.00 | #129 | nanomolarity |
| `VEGF_50` | EC50 | 0.70 | #102 | picogram/milliliter |
| `k_TGFb_sec_myCAF` | secretion | 0.73 | #18 | nanomolarity*liter/(cell*day) |
| `k_col_myCAF_sec` | secretion | 0.65 | #4 | milligram/(cell*day) |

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

*Remaining by type: **rate** 59 | **EC50** 43 | **secretion** 24 | **death** 16 | **degradation** 15 | **trafficking** 14 | **count** 12 | **fraction** 10 | **proliferation** 8 | **activation** 6 | **biophysical** 5 | **polarization** 2 | **killing** 2 | **exhaustion** 1*

---

## Are my existing targets working?

### Weak targets

These have submodel targets but the data barely moved the prior. The target may be uninformative, or the translation sigma is too large.

| Parameter | Contraction | Targets |
|-----------|:-----------:|---------|
| `IL1_50` | -inf% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023, caf_interconversion_biffi2019 |
| `n_IL1` | -90853% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023 |
| `TGFb_50_CAF_act` | -120% | TGFb_50_CAF_act_bachem1992, caf_interconversion_biffi2019, k_psc_activation_myCAF_bachem1993, psc_activation_myCAF_biffi2019 |
| `TGFb_50_col_sec` | -102% |  |
| `TGFb_50_IL1R1` | -74% | caf_interconversion_biffi2019 |
| `k_iCAF_to_myCAF` | -71% | caf_interconversion_biffi2019 |
| `k_qpsc_death` | -71% |  |
| `k_iCAF_death` | -57% |  |
| `k_apCAF_death` | -54% |  |
| `k_myCAF_to_iCAF` | -49% | caf_interconversion_biffi2019 |
| `IL6_50_MDSC` | -48% |  |
| `IL6_50_M2` | -46% | IL6_50_M2_fernando2014 |
| `IL6_50_iCAF` | -40% |  |
| `k_myCAF_death` | -38% | k_myCAF_death_kisseleva2012 |
| `TGFb_50_NK` | -22% |  |
| `TGFb_50` | -19% |  |
| `E_50_Texh` | -6% | E_50_Texh_IFNg_saitakis2017, E_50_Texh_TNFa_saitakis2017 |
| `E_50_fib` | -5% | E_50_fib_YAP_chang2025 |
| `TGFb_50_APC` | -4% | TGFb_50_APC_PDAC_deriv001 |
| `TGFb_50_Teff` | 3% |  |
| `k_APC_mature_ID` | 5% | k_APC_mature_ID_dc_maturation_kinetics |
| `k_CXCL12_deg` | 5% | k_CXCL12_sec_iCAF_PDAC_deriv001, k_CXCL12_sec_iCAF_PDAC_deriv002 |
| `n_stiff` | 11% | stiffness_collagen_power_law_rubiano2018 |
| `k_IL1_deg` | 15% | k_IL1_sec_PDAC_deriv001 |
| `k_M1_pol` | 18% | k_M1_pol_k_M2_pol_ratio_DeSimoni2023_PDAC_IHC, k_Mac_rec_Chen2015_CD68_PDAC_IHC |
| `k_IL6_deg` | 26% | k_IL6_sec_iCAF_saga2018 |
| `k_MDSC_death` | 27% | k_MDSC_rec_Hong2015_B16_MDSC_fraction |
| `k_MDSC_rec` | 27% | k_MDSC_rec_Hong2015_B16_MDSC_fraction |
| `f_stroma_max` | 31% | f_stroma_max_PDAC_deriv001 |

> Joint MCMC had **1 divergences** — may indicate prior-model conflict.

### SBC calibration (NPE components)

7/11 params well-calibrated (KS p > 0.01)

| Parameter | KS p | Bias | Dispersion | Interpretation |
|-----------|:----:|:----:|:----------:|----------------|
| `IL1_50` | 0.0000 | -6.8% | 0.72 | biased high, underconfident |
| `TGFb_50_CAF_act` | 0.4218 | -0.5% | 0.97 | OK |
| `TGFb_50_IL1R1` | 0.1587 | -3.4% | 0.95 | OK |
| `TGFb_50_col_sec` | 0.3318 | -2.0% | 0.97 | OK |
| `k_apCAF_prolif` | 0.6352 | +2.0% | 0.99 | OK |
| `k_iCAF_prolif` | 0.0000 | -8.6% | 0.81 | biased high, underconfident |
| `k_iCAF_to_myCAF` | 0.5977 | -1.0% | 0.99 | OK |
| `k_myCAF_prolif` | 0.0000 | +42.8% | 0.70 | biased low, underconfident |
| `k_myCAF_to_iCAF` | 0.8790 | +0.6% | 1.02 | OK |
| `k_psc_activation_myCAF` | 0.5242 | -1.5% | 0.96 | OK |
| `n_IL1` | 0.0000 | -5.3% | 0.70 | biased high, underconfident |

> **Bias**: (mean_rank - expected) / expected. Positive = posterior biased low. **Dispersion**: std(ranks) / std(uniform). >1 = overconfident (too narrow), <1 = underconfident (too wide).

### Posterior predictive coverage

**93/140** observables covered by 95% CI (66%)

![PPC Histograms](parameter_audit_report_files/ppc_coverage.png)

### Contraction summary

| Parameter | Prior Sigma | Post Sigma | Median | Contraction | n_eff | r_hat |
|-----------|:----------:|:---------:|-------:|:-----------:|------:|------:|
| `k_iCAF_prolif` | 1.00 | 0.03 | 0.3019 | **100%** | 4000 | --- |
| `k_myCAF_prolif` | 1.00 | 0.04 | 0.6932 | **100%** | 4000 | --- |
| `d_crit_T` | 0.50 | 0.10 | 3.95 | **96%** | 3924 | 1.000 |
| `n_pore` | 0.50 | 0.11 | 8.308 | **95%** | 3783 | 1.000 |
| `N_IL2_CD8` | 0.50 | 0.16 | 5.902 | **90%** | 1165 | 1.000 |
| `n_CD8_clones` | 0.70 | 0.25 | 14.23 | **87%** | 1616 | 1.000 |
| `k_CCL5_sec_iCAF` | 0.70 | 0.26 | 2.872e-10 | **86%** | 2439 | 1.000 |
| `k_psc_activation_myCAF` | 1.00 | 0.43 | 0.4517 | **82%** | 4000 | --- |
| `k_col_deg` | 1.20 | 0.54 | 0.004023 | **80%** | 1505 | 1.000 |
| `k_vas_myCAF_sec` | 1.00 | 0.49 | 0.001423 | **76%** | 3341 | 1.000 |
| `k_CXCL12_sec_iCAF` | 1.20 | 0.60 | 3.936e-10 | **75%** | 3660 | 1.000 |
| `E_ref` | 0.50 | 0.25 | 1.002 | **75%** | 3361 | 1.001 |
| `phi_col_ref` | 0.50 | 0.26 | 0.1375 | **73%** | 2544 | 1.000 |
| `CXCL12_50_Texcl` | 1.20 | 0.64 | 6.124 | **71%** | 1652 | 1.002 |
| `k_col_myCAF_sec` | 1.20 | 0.65 | 1.198e-08 | **71%** | 2743 | 1.000 |
| `q_CD8_T_in` | 1.20 | 0.67 | 0.0003883 | **69%** | 4017 | 1.000 |
| `k_IL1_sec` | 1.00 | 0.56 | 4.349e-11 | **68%** | 3755 | 1.000 |
| `n_Texh` | 0.70 | 0.40 | 0.2443 | **68%** | 4126 | 1.000 |
| `k_IFNg_Tsec` | 0.70 | 0.43 | 4.575e-12 | **62%** | 1520 | 1.000 |
| `k_apCAF_prolif` | 1.00 | 0.63 | 0.3313 | **60%** | 4000 | --- |
| `k_M2_pol` | 1.00 | 0.63 | 0.235 | **60%** | 3391 | 1.000 |
| `IL2_50` | 0.50 | 0.32 | 0.3085 | **59%** | 1576 | 1.000 |
| `CXCL9_50_Trec` | 0.70 | 0.45 | 1.138 | **58%** | 2906 | 1.000 |
| `k_C1_growth` | 0.70 | 0.46 | 0.008138 | **57%** | 1514 | 1.000 |
| `k_CXCL12_sec_cancer` | 1.20 | 0.80 | 2.955e-10 | **56%** | 3785 | 1.000 |
| `n_fib` | 0.70 | 0.46 | 0.3127 | **56%** | 2448 | 1.002 |
| `d_pore_ref` | 0.50 | 0.34 | 4.045 | **55%** | 3910 | 1.000 |
| `IFNg_50_CXCL9` | 0.70 | 0.48 | 5.596e-05 | **54%** | 4263 | 1.000 |
| `k_NK_kill` | 0.93 | 0.66 | 5.693 | 49% | 1428 | 1.001 |
| `k_IL2_deg` | 0.77 | 0.55 | 0.09116 | 49% | 1919 | 1.000 |
| `EC50_GMCSF` | 1.10 | 0.79 | 0.002955 | 49% | 1899 | 1.000 |
| `APC0_cDC1_T` | 0.70 | 0.50 | 5.078e+05 | 49% | 1490 | 1.000 |
| `rho_Th_max` | 0.31 | 0.22 | 1.166e+07 | 49% | 1571 | 1.000 |
| `k_Mac_death` | 0.70 | 0.51 | 0.007531 | 47% | 4581 | 1.000 |
| `k_TGFb_sec_myCAF` | 1.00 | 0.73 | 1.055e-09 | 46% | 1443 | 1.000 |
| `f_col_basal` | 0.50 | 0.38 | 0.5948 | 42% | 3366 | 1.000 |
| `k_Mac_rec` | 0.70 | 0.55 | 8.96e+05 | 39% | 4733 | 1.000 |
| `k_IL6_sec_iCAF` | 0.70 | 0.55 | 7.474e-10 | 37% | 4253 | 1.000 |
| `f_stroma_max` | 0.70 | 0.58 | 2.429 | 31% | 1506 | 1.000 |
| `k_MDSC_rec` | 0.70 | 0.60 | 1.072e+05 | 27% | 4002 | 1.000 |
| `k_MDSC_death` | 0.70 | 0.60 | 0.02294 | 27% | 4379 | 1.001 |
| `k_IL6_deg` | 0.50 | 0.43 | 0.8514 | 26% | 5228 | 1.000 |
| `k_M1_pol` | 1.00 | 0.90 | 0.03375 | ~18%~ | 2961 | 1.000 |
| `k_IL1_deg` | 0.50 | 0.46 | 2.667 | ~15%~ | 3755 | 1.000 |
| `n_stiff` | 0.50 | 0.47 | 1.556 | ~11%~ | 2218 | 1.000 |
| `k_CXCL12_deg` | 0.50 | 0.49 | 1.495 | ~5%~ | 4458 | 1.001 |
| `k_APC_mature_ID` | 0.85 | 0.83 | 2.911 | ~5%~ | 1409 | 1.000 |
| `TGFb_50_Teff` | 0.70 | 0.69 | 0.0581 | ~3%~ | 2576 | 1.000 |
| `TGFb_50_APC` | 0.70 | 0.71 | 0.03294 | _-4%_ | 2796 | 1.000 |
| `E_50_fib` | 0.70 | 0.72 | 7.046 | _-5%_ | 3019 | 1.000 |
| `E_50_Texh` | 0.70 | 0.72 | 4.535 | _-6%_ | 3496 | 1.000 |
| `TGFb_50` | 0.70 | 0.76 | 0.04304 | _-19%_ | 1945 | 1.000 |
| `TGFb_50_NK` | 0.70 | 0.77 | 0.04355 | _-22%_ | 2019 | 1.000 |
| `k_myCAF_death` | 0.50 | 0.59 | 0.01464 | _-38%_ | 4107 | 1.000 |
| `IL6_50_iCAF` | 0.70 | 0.83 | 0.1161 | _-40%_ | 4096 | 1.000 |
| `IL6_50_M2` | 0.70 | 0.85 | 0.1222 | _-46%_ | 3571 | 1.000 |
| `IL6_50_MDSC` | 0.70 | 0.85 | 0.1164 | _-48%_ | 2932 | 1.000 |
| `k_myCAF_to_iCAF` | 0.70 | 0.85 | 0.04468 | _-49%_ | 4000 | --- |
| `k_apCAF_death` | 0.50 | 0.62 | 0.0174 | _-54%_ | 4474 | 1.000 |
| `k_iCAF_death` | 0.50 | 0.63 | 0.01727 | _-57%_ | 4105 | 1.000 |
| `k_qpsc_death` | 0.50 | 0.65 | 0.01068 | _-71%_ | 4449 | --- |
| `k_iCAF_to_myCAF` | 1.00 | 1.31 | 0.1053 | _-71%_ | 4000 | --- |
| `TGFb_50_IL1R1` | 0.70 | 0.92 | 0.1254 | _-74%_ | 4000 | --- |
| `TGFb_50_col_sec` | 0.70 | 1.00 | 0.09727 | _-102%_ | 4000 | --- |
| `TGFb_50_CAF_act` | 0.70 | 1.04 | 0.1544 | _-120%_ | 4000 | --- |
| `n_IL1` | 0.70 | 21.11 | 380.5 | _-90853%_ | 4000 | --- |
| `IL1_50` | 1.00 | inf | 14.03 | _-inf%_ | 4000 | --- |

### Prior vs posterior marginals

![Prior vs posterior marginals](parameter_audit_report_files/prior_vs_posterior_marginals.png)

### Joint posterior pairs

![Joint posterior corner plot](parameter_audit_report_files/joint_posterior_corner.png)

---

## What's left before stage 2?

**56/217** parameters have submodel targets (26%).

Of **113 PRCC-significant** parameters, **39** have targets (35%).

### Covered (56)

| Parameter | Type | Targets | Group | PRCC |
|-----------|------|:-------:|-------|-----:|
| `APC0_cDC1_T` | rate | 1 |  | #24 |
| `CXCL12_50_Texcl` | EC50 | 1 |  | #16 |
| `CXCL9_50_Trec` | EC50 | 1 |  | #165 |
| `EC50_GMCSF` | EC50 | 1 |  | #214 |
| `E_50_Texh` | EC50 | 2 |  | #122 |
| `E_50_fib` | EC50 | 1 |  | #153 |
| `E_ref` | biophysical | 2 |  | #170 |
| `IFNg_50_CXCL9` | EC50 | 1 |  | #208 |
| `IL1_50` | EC50 | 3 |  | #42 |
| `IL2_50` | EC50 | 1 |  | #160 |
| `IL6_50_M2` | EC50 | 1 | IL6_EC50s | #147 |
| `N_IL2_CD8` | count | 1 |  | #22 |
| `TGFb_50_APC` | EC50 | 1 | TGFb_EC50_immune | #41 |
| `TGFb_50_CAF_act` | EC50 | 4 | TGFb_EC50_fibroblast | #81 |
| `TGFb_50_IL1R1` | EC50 | 1 | TGFb_EC50_fibroblast | #72 |
| `d_crit_T` | biophysical | 1 |  | #167 |
| `d_pore_ref` | biophysical | 1 |  | #19 |
| `f_col_basal` | fraction | 2 |  | #110 |
| `f_stroma_max` | fraction | 1 |  | #1 |
| `k_APC_mature_ID` | rate | 1 |  | #205 |
| `k_C1_growth` | rate | 2 |  | #3 |
| `k_CCL5_sec_iCAF` | secretion | 1 |  | #179 |
| `k_CXCL12_deg` | degradation | 2 |  | #65 |
| `k_CXCL12_sec_iCAF` | secretion | 2 | CXCL12_secretion_rates | #60 |
| `k_IFNg_Tsec` | secretion | 1 |  | #105 |
| `k_IL1_deg` | degradation | 1 |  | #75 |
| `k_IL1_sec` | secretion | 1 |  | #39 |
| `k_IL2_deg` | degradation | 1 |  | #206 |
| `k_IL6_deg` | degradation | 1 |  | #97 |
| `k_IL6_sec_iCAF` | secretion | 1 |  | #89 |
| `k_M1_pol` | polarization | 2 |  | #46 |
| `k_M2_pol` | polarization | 2 |  | #20 |
| `k_MDSC_death` | death | 1 |  | #56 |
| `k_MDSC_rec` | trafficking | 1 |  | #55 |
| `k_Mac_death` | death | 2 |  | #14 |
| `k_Mac_rec` | trafficking | 2 |  | #12 |
| `k_NK_kill` | killing | 1 |  | #142 |
| `k_TGFb_sec_myCAF` | secretion | 1 |  | #18 |
| `k_col_deg` | degradation | 1 |  | #73 |
| `k_col_myCAF_sec` | secretion | 1 |  | #4 |
| `k_iCAF_prolif` | proliferation | 2 | CAF_prolif_rates | #43 |
| `k_iCAF_to_myCAF` | rate | 1 |  | #23 |
| `k_myCAF_death` | death | 1 | CAF_death_rates | #59 |
| `k_myCAF_prolif` | proliferation | 5 | CAF_prolif_rates | #5 |
| `k_myCAF_to_iCAF` | rate | 1 |  | #37 |
| `k_psc_activation_myCAF` | activation | 3 |  | #85 |
| `k_vas_myCAF_sec` | secretion | 1 |  | #155 |
| `n_CD8_clones` | count | 1 |  | #32 |
| `n_IL1` | count | 2 |  | #40 |
| `n_Texh` | count | 2 |  | #187 |
| `n_fib` | count | 1 |  | #177 |
| `n_pore` | count | 1 |  | #79 |
| `n_stiff` | count | 1 |  | #157 |
| `phi_col_ref` | biophysical | 2 |  | #48 |
| `q_CD8_T_in` | trafficking | 1 |  | #6 |
| `rho_Th_max` | fraction | 1 |  | #84 |

### Stage 2 runs available

- **sbi_baseline_allparams** — 194 parameters
- **sbi_baseline_no_treatment_tier1** — 30 parameters
- **sbi_baseline_sa97** — 97 parameters
- **sbi_baseline_tier1** — 30 parameters
- **sbi_gvax_neoadjuvant_zheng2022_tier1** — 30 parameters
- **sbi_multi_tier1** — 30 parameters
