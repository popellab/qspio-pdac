# Parameter Coverage Audit

**[=====---------------] 59/217 parameters covered (27%)**

---

## What should I extract next?

Ranked by impact (PRCC sensitivity x uncertainty). Covered params with weak contraction also appear.

| # | Parameter | Type | Sigma | PRCC | Targets | Score | Models |
|--:|-----------|------|------:|-----:|:-------:|------:|-------:|
| 1 | `k_MMP_M1` | rate | 1.20 | #13 | --- | 1.13 | --- |
| 2 | `k_cell_clear` | degradation | 1.00 | #9 | --- | 0.96 | --- |
| 3 | `rho_Treg_max` | fraction | 1.00 | #11 | --- | 0.95 | --- |
| 4 | `k_vas_growth` | rate | 1.00 | #21 | --- | 0.90 | --- |
| 5 | `k_T_activation_per_APC` | activation | 1.00 | #26 | --- | 0.87 | --- |
| 6 | `n_CD4_clones` | count | 1.20 | #69 | --- | 0.78 | 6/6 |
| 7 | `q_Treg_T_in` | trafficking | 1.20 | #74 | --- | 0.75 | 6/6 |
| 8 | `k_CD8_exh_death` | death | 1.00 | #53 | --- | 0.73 | --- |
| 9 | `k_nCD8_death` | death | 1.20 | #28 | --- | 0.72 | --- |
| 10 | `k_CD8_basal_exh` | exhaustion | 1.00 | #61 | --- | 0.69 | --- |
| 11 | `k_Th_pro_tumor` | proliferation | 0.80 | #29 | --- | 0.68 | --- |
| 12 | `k_PSC_to_apCAF` | rate | 1.00 | #63 | --- | 0.68 | --- |
| 13 | `k_Treg_pro_tumor` | proliferation | 0.70 | #7 | --- | 0.68 | --- |
| 14 | `k_C_CD8_exh` | exhaustion | 1.00 | #66 | --- | 0.66 | --- |
| 15 | `n_T_expansion_burst` | count | 0.70 | #27 | --- | 0.61 | --- |
| 16 | `k_CAF_encounter` | rate | 1.00 | #78 | --- | 0.60 | 1/6 |
| 17 | `k_IL2_sec` | secretion | 0.70 | #30 | --- | 0.60 | --- |
| 18 | `k_stroma_support` | rate | 0.70 | #33 | --- | 0.58 | --- |
| 19 | `k_CAF_const` | rate | 1.00 | #82 | --- | 0.58 | 1/6 |
| 20 | `k_mAPC_death` | death | 0.70 | #34 | --- | 0.58 | --- |
| | *...197 more* | | | | | | |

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

*Remaining by type: **rate** 59 | **EC50** 43 | **secretion** 24 | **death** 16 | **degradation** 15 | **trafficking** 14 | **count** 12 | **fraction** 10 | **proliferation** 8 | **biophysical** 5 | **exhaustion** 4 | **activation** 3 | **polarization** 2 | **killing** 2*

---

## Are my existing targets working?

### Weak targets

These have submodel targets but the data barely moved the prior. The target may be uninformative, or the translation sigma is too large.

| Parameter | Contraction | Targets |
|-----------|:-----------:|---------|
| `n_IL1` | -1916% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023 |
| `k_qpsc_death` | -71% |  |
| `k_iCAF_death` | -57% |  |
| `k_apCAF_death` | -54% |  |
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
| `TGFb_50_CAF_act` | 12% | TGFb_50_CAF_act_bachem1992, caf_interconversion_biffi2019, k_psc_activation_myCAF_bachem1993, psc_activation_myCAF_biffi2019 |
| `k_IL1_deg` | 15% | k_IL1_sec_PDAC_deriv001 |
| `k_myCAF_to_iCAF` | 16% | caf_interconversion_biffi2019 |
| `k_M1_pol` | 18% | k_M1_pol_k_M2_pol_ratio_DeSimoni2023_PDAC_IHC, k_Mac_rec_Chen2015_CD68_PDAC_IHC |
| `TGFb_50_IL1R1` | 25% | caf_interconversion_biffi2019 |
| `k_IL6_deg` | 26% | k_IL6_sec_iCAF_saga2018 |
| `k_MDSC_death` | 27% | k_MDSC_rec_Hong2015_B16_MDSC_fraction |
| `k_MDSC_rec` | 27% | k_MDSC_rec_Hong2015_B16_MDSC_fraction |
| `f_stroma_max` | 31% | f_stroma_max_PDAC_deriv001 |
| `TGFb_50_col_sec` | 33% |  |
| `rho_Th_max` | 35% | rho_Th_max_ihc_karakhanova2015 |

> Joint MCMC had **1 divergences** — may indicate prior-model conflict.

### SBC calibration (NPE components)

7/11 params well-calibrated (KS p > 0.01)

| Parameter | KS p | Bias | Dispersion | Interpretation |
|-----------|:----:|:----:|:----------:|----------------|
| `IL1_50` | 0.0031 | +4.1% | 0.95 | marginal |
| `TGFb_50_CAF_act` | 0.0935 | -0.0% | 0.93 | OK |
| `TGFb_50_IL1R1` | 0.1163 | +2.3% | 0.93 | OK |
| `TGFb_50_col_sec` | 0.2556 | +0.8% | 0.95 | OK |
| `k_PSC_to_myCAF` | 0.2334 | -0.3% | 0.94 | OK |
| `k_apCAF_prolif` | 0.7473 | +0.0% | 0.99 | OK |
| `k_iCAF_prolif` | 0.0000 | +2.9% | 0.78 | underconfident |
| `k_iCAF_to_myCAF` | 0.0016 | +5.9% | 0.93 | biased low |
| `k_myCAF_prolif` | 0.0000 | -21.4% | 0.91 | biased high |
| `k_myCAF_to_iCAF` | 0.9056 | +1.6% | 0.99 | OK |
| `n_IL1` | 0.0280 | +3.4% | 0.95 | OK |

> **Bias**: (mean_rank - expected) / expected. Positive = posterior biased low. **Dispersion**: std(ranks) / std(uniform). >1 = overconfident (too narrow), <1 = underconfident (too wide).

### Posterior predictive coverage

**91/143** observables covered by 95% CI (64%)

![PPC Histograms](parameter_audit_report_files/ppc_coverage.png)

### Contraction summary

| Parameter | Prior Sigma | Post Sigma | Median | Contraction | n_eff | r_hat |
|-----------|:----------:|:---------:|-------:|:-----------:|------:|------:|
| `k_iCAF_prolif` | 1.00 | 0.02 | 0.2391 | **100%** | 4000 | --- |
| `k_myCAF_prolif` | 1.00 | 0.02 | 0.4788 | **100%** | 4000 | --- |
| `d_crit_T` | 0.50 | 0.10 | 3.95 | **96%** | 3924 | 1.000 |
| `n_pore` | 0.50 | 0.11 | 8.308 | **95%** | 3783 | 1.000 |
| `k_iCAF_to_myCAF` | 1.00 | 0.25 | 0.2282 | **94%** | 4000 | --- |
| `k_PSC_to_myCAF` | 1.00 | 0.31 | 0.1754 | **91%** | 4000 | --- |
| `N_IL2_CD8` | 0.50 | 0.16 | 5.902 | **90%** | 1165 | 1.000 |
| `n_CD8_clones` | 0.70 | 0.25 | 14.23 | **87%** | 1616 | 1.000 |
| `k_CCL5_sec_iCAF` | 0.70 | 0.26 | 2.872e-10 | **86%** | 2439 | 1.000 |
| `k_apCAF_prolif` | 1.00 | 0.43 | 0.253 | **81%** | 4000 | --- |
| `k_Treg_death` | 1.20 | 0.53 | 0.07065 | **81%** | 1655 | 1.000 |
| `k_col_deg` | 1.20 | 0.54 | 0.004023 | **80%** | 1505 | 1.000 |
| `IL1_50` | 1.00 | 0.45 | 18.67 | **80%** | 4000 | --- |
| `k_vas_myCAF_sec` | 1.00 | 0.49 | 0.001423 | **76%** | 3341 | 1.000 |
| `k_CXCL12_sec_iCAF` | 1.20 | 0.60 | 3.936e-10 | **75%** | 3660 | 1.000 |
| `E_ref` | 0.50 | 0.25 | 1.002 | **75%** | 3361 | 1.001 |
| `q_nCD8_P_out` | 1.20 | 0.62 | 8.473 | **73%** | 1920 | 1.000 |
| `phi_col_ref` | 0.50 | 0.26 | 0.1375 | **73%** | 2544 | 1.000 |
| `CXCL12_50_Texcl` | 1.20 | 0.64 | 6.124 | **71%** | 1652 | 1.002 |
| `k_col_myCAF_sec` | 1.20 | 0.65 | 1.198e-08 | **71%** | 2743 | 1.000 |
| `q_CD8_T_in` | 1.20 | 0.67 | 0.0003883 | **69%** | 4017 | 1.000 |
| `k_IL1_sec` | 1.00 | 0.56 | 4.349e-11 | **68%** | 3755 | 1.000 |
| `n_Texh` | 0.70 | 0.40 | 0.2443 | **68%** | 4126 | 1.000 |
| `k_IFNg_Tsec` | 0.70 | 0.43 | 4.575e-12 | **62%** | 1520 | 1.000 |
| `k_M2_pol` | 1.00 | 0.63 | 0.235 | **60%** | 3391 | 1.000 |
| `IL2_50` | 0.50 | 0.32 | 0.3085 | **59%** | 1576 | 1.000 |
| `CXCL9_50_Trec` | 0.70 | 0.45 | 1.138 | **58%** | 2906 | 1.000 |
| `k_C1_growth` | 0.70 | 0.46 | 0.008138 | **57%** | 1514 | 1.000 |
| `k_CXCL12_sec_cancer` | 1.20 | 0.80 | 2.955e-10 | **56%** | 3785 | 1.000 |
| `n_fib` | 0.70 | 0.46 | 0.3127 | **56%** | 2448 | 1.002 |
| `d_pore_ref` | 0.50 | 0.34 | 4.045 | **55%** | 3910 | 1.000 |
| `IFNg_50_CXCL9` | 0.70 | 0.48 | 5.596e-05 | **54%** | 4263 | 1.000 |
| `q_nCD8_LN_in` | 1.20 | 0.83 | 0.06888 | **52%** | 1447 | 1.000 |
| `k_NK_kill` | 0.93 | 0.66 | 5.693 | 49% | 1428 | 1.001 |
| `EC50_GMCSF` | 1.10 | 0.79 | 0.002955 | 49% | 1899 | 1.000 |
| `APC0_cDC1_T` | 0.70 | 0.50 | 5.078e+05 | 49% | 1490 | 1.000 |
| `k_Mac_death` | 0.70 | 0.51 | 0.007531 | 47% | 4581 | 1.000 |
| `k_TGFb_sec_myCAF` | 1.00 | 0.73 | 1.055e-09 | 46% | 1443 | 1.000 |
| `f_col_basal` | 0.50 | 0.38 | 0.5948 | 42% | 3366 | 1.000 |
| `k_Mac_rec` | 0.70 | 0.55 | 8.96e+05 | 39% | 4733 | 1.000 |
| `k_IL2_deg` | 0.77 | 0.61 | 0.09266 | 38% | 1467 | 1.000 |
| `k_IL6_sec_iCAF` | 0.70 | 0.55 | 7.474e-10 | 37% | 4253 | 1.000 |
| `rho_Th_max` | 0.31 | 0.25 | 9.221e+06 | 35% | 1620 | 1.000 |
| `TGFb_50_col_sec` | 0.70 | 0.57 | 0.07464 | 33% | 4000 | --- |
| `f_stroma_max` | 0.70 | 0.58 | 2.429 | 31% | 1506 | 1.000 |
| `k_MDSC_rec` | 0.70 | 0.60 | 1.072e+05 | 27% | 4002 | 1.000 |
| `k_MDSC_death` | 0.70 | 0.60 | 0.02294 | 27% | 4379 | 1.001 |
| `k_IL6_deg` | 0.50 | 0.43 | 0.8514 | 26% | 5228 | 1.000 |
| `TGFb_50_IL1R1` | 0.70 | 0.61 | 0.04395 | 25% | 4000 | --- |
| `k_M1_pol` | 1.00 | 0.90 | 0.03375 | ~18%~ | 2961 | 1.000 |
| `k_myCAF_to_iCAF` | 0.70 | 0.64 | 0.04741 | ~16%~ | 4000 | --- |
| `k_IL1_deg` | 0.50 | 0.46 | 2.667 | ~15%~ | 3755 | 1.000 |
| `TGFb_50_CAF_act` | 0.70 | 0.66 | 0.04454 | ~12%~ | 4000 | --- |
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
| `k_apCAF_death` | 0.50 | 0.62 | 0.0174 | _-54%_ | 4474 | 1.000 |
| `k_iCAF_death` | 0.50 | 0.63 | 0.01727 | _-57%_ | 4105 | 1.000 |
| `k_qpsc_death` | 0.50 | 0.65 | 0.01068 | _-71%_ | 4449 | --- |
| `n_IL1` | 0.70 | 3.14 | 31.54 | _-1916%_ | 4000 | --- |

### Prior vs posterior marginals

![Prior vs posterior marginals](parameter_audit_report_files/prior_vs_posterior_marginals.png)

---

## What's left before stage 2?

**59/217** parameters have submodel targets (27%).

Of **113 PRCC-significant** parameters, **42** have targets (37%).

### Covered (59)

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
| `k_PSC_to_myCAF` | rate | 3 |  | #85 |
| `k_TGFb_sec_myCAF` | secretion | 1 |  | #18 |
| `k_Treg_death` | death | 1 |  | #2 |
| `k_col_deg` | degradation | 1 |  | #73 |
| `k_col_myCAF_sec` | secretion | 1 |  | #4 |
| `k_iCAF_prolif` | proliferation | 2 | CAF_prolif_rates | #43 |
| `k_iCAF_to_myCAF` | rate | 1 |  | #23 |
| `k_myCAF_death` | death | 1 | CAF_death_rates | #59 |
| `k_myCAF_prolif` | proliferation | 5 | CAF_prolif_rates | #5 |
| `k_myCAF_to_iCAF` | rate | 1 |  | #37 |
| `k_vas_myCAF_sec` | secretion | 1 |  | #155 |
| `n_CD8_clones` | count | 1 |  | #32 |
| `n_IL1` | count | 2 |  | #40 |
| `n_Texh` | count | 2 |  | #187 |
| `n_fib` | count | 1 |  | #177 |
| `n_pore` | count | 1 |  | #79 |
| `n_stiff` | count | 1 |  | #157 |
| `phi_col_ref` | biophysical | 2 |  | #48 |
| `q_CD8_T_in` | trafficking | 1 |  | #6 |
| `q_nCD8_LN_in` | trafficking | 1 |  | #8 |
| `q_nCD8_P_out` | trafficking | 1 |  | #10 |
| `rho_Th_max` | fraction | 1 |  | #84 |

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
| `E_50_Texh` | `ECM_50_T_exh` | --- | --- | --- | --- | 1000000 | --- | **4.535** | nanomolarity |
| `N_IL2_CD4` |  | 7 - 10 | 8 | 8 | 5 - 11 | 8 | 7 - 10 | 8.5 | dimensionless |
| `N_IL2_CD8` |  | 10 - 12 | 11 | 11 | 9 - 13 | 8 | 10 - 12 | **5.902** | dimensionless |
| `PDL1_C1_baseline` | `C1_PDL1_base` | 5e4 - 2.7e5 | 180000 | 180000 | 5e4 - 2.7e5 | 5e4 - 2.7e5 | 5e4 - 2.7e5 | 1.2e+05 | molecule |
| `TGFb_baseline` | `TGFbase` | 0.016 | 0.02 | 0.016 | 0.016 | 0.016 | 0.016 | 0.016 | nanomolarity |
| `k_ArgI_sec` |  | 0.014 | 0.014 | 0.014 | 0.014 | 0.014 | 0.014 | 1.1e-10 | (mU*microliter)/cell/day |
| `k_C1_growth` |  | 0.0075 (Gompertzia | 0.005 (Logistic) | 0.002 (Logistic) | 0.013 | 0.012 | 0.0066 3 | **0.008138** | 1/day |
| `k_CAF_const` | `k_fib_const` | --- | --- | --- | --- | 2000000 | --- | 2e+06 | cell/milliliter |
| `k_CAF_encounter` | `k_fib_rec` | --- | --- | --- | --- | 1000000 | --- | 1e+06 | cell/(milliliter*day) |
| `k_CCL2_sec` |  | 1.7e-12 | 1.5e-12 | 1.7e-12 | 1.7e-12 | 1.7e-12 | 1.7e-12 | 2e-10 | nanomole/cell/day |
| `k_IFNg_Tsec` |  | 4e-13 | NA | NA | 4e-13 | 4e-13 | 4e-13 | **4.575e-12** | nanomole/cell/day |
| `k_IL10_sec` |  | 3e-12 | NA | 3e-12 | 3e-12 | 3e-12 | 3e-12 | 3e-12 | nanomole/cell/day |
| `k_IL12_Msec` |  | 5e-13 | NA | 5e-13 | 5e-13 | 5e-13 | 5e-13 | 5e-13 | nanomole/cell/day |
| `k_IL12_sec` |  | 8.5e-12 | NA | 8.5e-12 | 8.5e-12 | 8.5e-12 | 8.5e-12 | 8.5e-12 | nanomole/cell/day |
| `k_M1_pol` |  | 0.045 | NA | 0.001 | 0.02 | 0.02 | 0.05 18 | **0.03375** | 1/day |
| `k_MDSC_rec` | `k_MDSC_mig` | 11000 | 1.2 (1/day) | 11000 | 2000 | 25000 | 21000 11 | **1.072e+05** | cell/(milliliter*day) |
| `k_Mac_rec` | `k_Mac_mig` | 170000 | NA | 170000 | 200000 | 170000 | 175000 17 | **8.96e+05** | cell/(milliliter*day) |
| `k_NO_sec` |  | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | nanomole/cell/day |
| `k_TGFb_Msec` |  | 2e-11 | NA | 2e-11 | 2e-11 | 2e-11 | 2e-11 | 2e-11 | nanomole/cell/day |
| `k_TGFb_Tsec` |  | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | nanomole/cell/day |
| `k_Th_to_Treg` | `k_Th_Treg` | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | 1/day |
| `k_col_deg` | `k_ECM_deg` | --- | --- | --- | --- | 0.035 | --- | **0.004023** | 1/day |
| `k_col_myCAF_sec` | `k_ECM_CAF_sec` | --- | --- | --- | --- | 3.45e-06 | --- | **1.198e-08** | nanomole/cell/day |
| `k_myCAF_death` | `k_CAF_death` | --- | --- | --- | --- | 0.0165 | --- | **0.01464** | 1/day |
| `k_qpsc_death` | `k_fib_death` | --- | --- | --- | --- | 0.0165 | --- | 0.0165 | 1/day |
| `k_vas_Msec` |  | 1.7e-05 | NA | 1.7e-05 | 1.7e-05 | 1.7e-05 | 1.7e-05 | 1.7e-05 | picogram/cell/day |
| `n_CD4_clones` | `n_T1_clones` | 63 | 63 | 17 | 92 | 100 | 21-208 16 | 100 | dimensionless |
| `n_CD8_clones` | `n_T0_clones` | 63 | 63 | 17 | 100 | 100 | 63 9 | **14.23** | dimensionless |
| `q_CD8_T_in` | `q_T0_T_in` | 5.8e-05 | 5.8e-05 | 0.000145 | 0.000145 | 0.00069 | 2.5-6.5% 14 | **0.0003883** | 1/(centimeter^3*minute) |
| `q_Treg_T_in` | `q_T1_T_in` | 5.8e-05 | 5.8e-05 | 0.000145 | 0.000145 | 0.0005973 | 0.0001305 | 5.8e-05 | 1/(centimeter^3*minute) |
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
