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
| 14 | `k_iCAF_to_myCAF` | rate | 1.57 (npe) | #5 | 1 | 0.73 |
| 15 | `k_nCD8_death` | death | 1.20 | #29 | --- | 0.72 |
| 16 | `q_nTreg_LN_in` | trafficking | 1.20 | #82 | --- | 0.70 |
| 17 | `k_psc_encounter` | rate | 1.00 | #60 | --- | 0.70 |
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
| `TGFb_50` | EC50 | 0.76 | #6 | nanomolarity |
| `CD28_CD8X_50` | EC50 | 1.00 | #99 | molecule/micrometer^2 |
| `k_lac_Csec` | secretion | 0.70 | #62 | micromole/cell/day |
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
| `TGFb_50_IL1R1` | -258% | caf_interconversion_biffi2019 |
| `n_IL1` | -208% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023 |
| `k_iCAF_to_myCAF` | -146% | caf_interconversion_biffi2019 |
| `k_myCAF_to_iCAF` | -133% | caf_interconversion_biffi2019 |
| `k_qpsc_death` | -71% |  |
| `k_iCAF_death` | -57% |  |
| `k_apCAF_death` | -54% |  |
| `IL6_50_MDSC` | -48% |  |
| `IL6_50_M2` | -46% | IL6_50_M2_fernando2014 |
| `IL6_50_iCAF` | -40% |  |
| `k_myCAF_death` | -38% | k_myCAF_death_kisseleva2012 |
| `TGFb_50_NK` | -22% |  |
| `TGFb_50` | -19% |  |
| `TGFb_50_CAF_act` | -7% | TGFb_50_CAF_act_bachem1992, caf_interconversion_biffi2019, k_psc_activation_myCAF_bachem1993, psc_activation_myCAF_biffi2019 |
| `E_50_Texh` | -6% | E_50_Texh_IFNg_saitakis2017, E_50_Texh_TNFa_saitakis2017 |
| `E_50_fib` | -5% | E_50_fib_YAP_chang2025 |
| `TGFb_50_APC` | -4% | TGFb_50_APC_PDAC_deriv001 |
| `TGFb_50_col_sec` | 1% |  |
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
| `IL1_50` | 0.0000 | +13.8% | 0.74 | biased low, underconfident |
| `TGFb_50_CAF_act` | 0.7831 | +0.0% | 1.02 | OK |
| `TGFb_50_IL1R1` | 0.7831 | -0.4% | 1.00 | OK |
| `TGFb_50_col_sec` | 0.8494 | +0.3% | 1.03 | OK |
| `k_apCAF_prolif` | 0.6730 | +0.3% | 1.00 | OK |
| `k_iCAF_prolif` | 0.0000 | -10.1% | 0.69 | biased high, underconfident |
| `k_iCAF_to_myCAF` | 0.5242 | -2.0% | 0.99 | OK |
| `k_myCAF_prolif` | 0.0000 | -36.1% | 0.79 | biased high, underconfident |
| `k_myCAF_to_iCAF` | 0.9769 | +0.4% | 1.01 | OK |
| `k_psc_activation_myCAF` | 0.7105 | +0.0% | 1.02 | OK |
| `n_IL1` | 0.0000 | +8.9% | 0.79 | biased low, underconfident |

> **Bias**: (mean_rank - expected) / expected. Positive = posterior biased low. **Dispersion**: std(ranks) / std(uniform). >1 = overconfident (too narrow), <1 = underconfident (too wide).

### Posterior predictive coverage

**96/140** observables covered by 95% CI (69%)

![PPC Histograms](parameter_audit_report_files/ppc_coverage.png)

### Contraction summary

| Parameter | Prior Sigma | Post Sigma | Median | Contraction | n_eff | r_hat |
|-----------|:----------:|:---------:|-------:|:-----------:|------:|------:|
| `k_myCAF_prolif` | 1.00 | 0.02 | 0.4819 | **100%** | 4000 | --- |
| `k_iCAF_prolif` | 1.00 | 0.04 | 0.3278 | **100%** | 4000 | --- |
| `d_crit_T` | 0.50 | 0.10 | 3.95 | **96%** | 3924 | 1.000 |
| `n_pore` | 0.50 | 0.11 | 8.308 | **95%** | 3783 | 1.000 |
| `k_psc_activation_myCAF` | 1.00 | 0.28 | 0.2379 | **92%** | 4000 | --- |
| `N_IL2_CD8` | 0.50 | 0.16 | 5.902 | **90%** | 1165 | 1.000 |
| `n_CD8_clones` | 0.70 | 0.25 | 14.23 | **87%** | 1616 | 1.000 |
| `k_CCL5_sec_iCAF` | 0.70 | 0.26 | 2.872e-10 | **86%** | 2439 | 1.000 |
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
| `IL1_50` | 1.00 | 0.60 | 1104 | **64%** | 4000 | --- |
| `k_IFNg_Tsec` | 0.70 | 0.43 | 4.575e-12 | **62%** | 1520 | 1.000 |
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
| `k_apCAF_prolif` | 1.00 | 0.74 | 0.2308 | 45% | 4000 | --- |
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
| `TGFb_50_col_sec` | 0.70 | 0.70 | 0.05586 | ~1%~ | 4000 | --- |
| `TGFb_50_APC` | 0.70 | 0.71 | 0.03294 | _-4%_ | 2796 | 1.000 |
| `E_50_fib` | 0.70 | 0.72 | 7.046 | _-5%_ | 3019 | 1.000 |
| `E_50_Texh` | 0.70 | 0.72 | 4.535 | _-6%_ | 3496 | 1.000 |
| `TGFb_50_CAF_act` | 0.70 | 0.72 | 0.0591 | _-7%_ | 4000 | --- |
| `TGFb_50` | 0.70 | 0.76 | 0.04304 | _-19%_ | 1945 | 1.000 |
| `TGFb_50_NK` | 0.70 | 0.77 | 0.04355 | _-22%_ | 2019 | 1.000 |
| `k_myCAF_death` | 0.50 | 0.59 | 0.01464 | _-38%_ | 4107 | 1.000 |
| `IL6_50_iCAF` | 0.70 | 0.83 | 0.1161 | _-40%_ | 4096 | 1.000 |
| `IL6_50_M2` | 0.70 | 0.85 | 0.1222 | _-46%_ | 3571 | 1.000 |
| `IL6_50_MDSC` | 0.70 | 0.85 | 0.1164 | _-48%_ | 2932 | 1.000 |
| `k_apCAF_death` | 0.50 | 0.62 | 0.0174 | _-54%_ | 4474 | 1.000 |
| `k_iCAF_death` | 0.50 | 0.63 | 0.01727 | _-57%_ | 4105 | 1.000 |
| `k_qpsc_death` | 0.50 | 0.65 | 0.01068 | _-71%_ | 4449 | --- |
| `k_myCAF_to_iCAF` | 0.70 | 1.07 | 0.05662 | _-133%_ | 4000 | --- |
| `k_iCAF_to_myCAF` | 1.00 | 1.57 | 0.1346 | _-146%_ | 4000 | --- |
| `n_IL1` | 0.70 | 1.23 | 5.183e+14 | _-208%_ | 4000 | --- |
| `TGFb_50_IL1R1` | 0.70 | 1.32 | 0.06358 | _-258%_ | 4000 | --- |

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
