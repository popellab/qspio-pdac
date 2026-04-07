# Parameter Coverage Audit

**[===========---------] 117/217 parameters covered (54%)**

---

## What should I extract next?

Ranked by impact (PRCC sensitivity x uncertainty). Covered params with weak contraction also appear.

| # | Parameter | Type | Sigma | PRCC | Targets | Score | Models |
|--:|-----------|------|------:|-----:|:-------:|------:|-------:|
| 1 | `k_cell_clear` | degradation | 1.02 (npe) | #9 | 1 | 0.49 | --- |
| 2 | `d_crit_APC` | biophysical | 0.50 | #15 | --- | 0.46 | --- |
| 3 | `q_nTreg_P_out` | trafficking | 1.20 | #120 | --- | 0.46 | --- |
| 4 | `K_C_exh` | rate | 1.00 | #106 | --- | 0.46 | --- |
| 5 | `k_APC_mat_cDC2` | rate | 0.70 | #70 | --- | 0.45 | --- |
| 6 | `k_CD8_basal_exh` | exhaustion | 1.30 (npe) | #61 | 1 | 0.45 | --- |
| 7 | `k_Treg_act` | activation | 1.00 | #109 | --- | 0.44 | --- |
| 8 | `k_CD4_death` | death | 0.50 | #25 | --- | 0.44 | --- |
| 9 | `P1_50_apCAF` | EC50 | 1.20 | #125 | --- | 0.43 | --- |
| 10 | `k_P1_up_apCAF` | rate | 1.00 | #111 | --- | 0.43 | --- |
| 11 | `k_T_activation_per_APC` | activation | 0.99 (npe) | #26 | 1 | 0.43 | --- |
| 12 | `q_nCD8_P_out` | trafficking | 0.86 (npe) | #10 | 1 | 0.41 | --- |
| 13 | `k_Cy_Treg_deplete` | rate | 1.00 | #116 | --- | 0.41 | --- |
| 14 | `N_IL2_CD4` | count | 0.50 | #38 | --- | 0.40 | 6/6 |
| 15 | `q_nCD8_LN_in` | trafficking | 0.83 (npe) | #8 | 1 | 0.40 | --- |
| 16 | `k_Th_to_Treg` | rate | 0.70 | #88 | --- | 0.39 | 6/6 |
| 17 | `k_CD8_exh_death` | death | 1.04 (npe) | #53 | 1 | 0.38 | --- |
| 18 | `K_apCAF_Treg` | rate | 1.20 | #134 | --- | 0.38 | --- |
| 19 | `N_div_costim` | count | 0.50 | #50 | --- | 0.37 | --- |
| 20 | `PDL1_C1_baseline` | rate | 1.00 | #124 | --- | 0.37 | 6/6 |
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
| `TGFb_50` | EC50 | inf | #90 | nanomolarity |
| `k_lac_Csec` | secretion | 0.70 | #117 | micromole/cell/day |
| `DAMP_50` | EC50 | 1.00 | #141 | cell/day |
| `k_TGFb_Msec` | secretion | 0.70 | #118 | nanomole/cell/day |
| `IL6_50_iCAF` | EC50 | 0.79 | #100 | nanomolarity |
| `k_ArgI_sec` | secretion | 0.70 | #123 | nanomole/cell/day |
| `k_IL2_sec` | secretion | 0.56 | #30 | nanomole/cell/hour |
| `k_IL12_Msec` | secretion | 0.70 | #130 | nanomole/cell/day |
| `k_IFNg_NK_sec` | secretion | 0.70 | #131 | nanomole/(cell*day) |
| `k_IL1_sec` | secretion | 0.56 | #39 | nanomole/(cell*day) |

### Parameter group gaps

Extracting one member constrains the whole group via partial pooling.

| Group | Coverage | Still needed |
|-------|:--------:|-------------|
| CAF_death_rates | 1/4 | `k_qpsc_death`, `k_iCAF_death`, `k_apCAF_death` |
| IL6_EC50s | 2/3 | `IL6_50_iCAF` |

*Remaining by type: **rate** 59 | **EC50** 43 | **secretion** 24 | **death** 16 | **degradation** 15 | **trafficking** 14 | **count** 12 | **fraction** 10 | **proliferation** 8 | **biophysical** 5 | **exhaustion** 4 | **activation** 3 | **polarization** 2 | **killing** 2*

---

## Are my existing targets working?

### Weak targets

These have submodel targets but the data barely moved the prior. The target may be uninformative, or the translation sigma is too large.

| Parameter | Contraction | Targets |
|-----------|:-----------:|---------|
| `TGFb_50` | -inf% | TGFb_50 |
| `n_Texh` | -127% | E_50_Texh_IFNg_saitakis2017, E_50_Texh_TNFa_saitakis2017 |
| `k_qpsc_death` | -72% |  |
| `k_CD8_basal_exh` | -70% | k_CD8_basal_exh |
| `k_apCAF_death` | -63% |  |
| `k_iCAF_death` | -61% |  |
| `IFNg_50_CXCL9` | -54% | ifng_50_cxcl9_antonelli2010 |
| `k_myCAF_death` | -36% | k_myCAF_death_kisseleva2012 |
| `IL6_50_M2` | -34% | IL6_50_M2_fernando2014 |
| `k_PSC_to_iCAF` | -32% | k_PSC_to_apCAF |
| `IL6_50_iCAF` | -27% |  |
| `IL6_50_MDSC` | -19% | IL6_50_MDSC |
| `E_50_Texh` | -17% | E_50_Texh_IFNg_saitakis2017, E_50_Texh_TNFa_saitakis2017 |
| `TGFb_50_NK` | -14% | TGFb_50_NK |
| `rho_Th_max` | -9% | rho_Th_max_ihc_karakhanova2015 |
| `k_CD8_exh_death` | -8% | k_CD8_exh_death |
| `k_CAF_encounter` | -6% | k_CAF_encounter |
| `TGFb_50_APC` | -3% | TGFb_50_APC_PDAC_deriv001 |
| `ArgI_50_Treg` | -3% | ArgI_50_Treg |
| `k_cell_clear` | -3% | k_cell_clear |
| `k_vas_decay` | -2% | k_vas_decay |
| `IL12_50` | -2% | IL12_50 |
| `TGFb_50_Teff` | -2% | TGFb_50_Teff |
| `k_MMP_M2` | -2% | k_MMP_M2 |
| `IL10_50_NK` | -1% | IL10_50_NK |
| `n_T_expansion_burst` | -0% | n_T_expansion_burst_Butz1998 |
| `IL2_50_Treg` | 2% | k_IL2_cons |
| `k_T_activation_per_APC` | 2% | k_T_activation_per_APC |
| `k_IL2_cons` | 2% | k_IL2_cons |
| `E_50_fib` | 2% | E_50_fib_YAP_chang2025 |
| `k_stroma_support` | 4% | k_stroma_support |
| `k_APC_mature_ID` | 4% | k_APC_mature_ID_dc_maturation_kinetics |
| `k_Treg_CD8_exh` | 6% | k_Treg_CD8_exh |
| `n_stiff` | 11% | stiffness_collagen_power_law_rubiano2018 |
| `k_IL1_deg` | 15% | k_IL1_sec_PDAC_deriv001 |
| `k_M1_pol` | 18% | k_M1_pol_k_M2_pol_ratio_DeSimoni2023_PDAC_IHC, k_Mac_rec_Chen2015_CD68_PDAC_IHC |
| `k_CD8_pro` | 22% | n_T_expansion_burst_Butz1998 |
| `k_IL6_deg` | 26% | k_IL6_sec_iCAF_saga2018 |
| `k_CXCL12_deg` | 26% | k_CXCL12_sec_iCAF_PDAC_deriv001, k_CXCL12_sec_iCAF_PDAC_deriv002 |
| `k_MDSC_death` | 27% | k_MDSC_rec_Hong2015_B16_MDSC_fraction |
| `k_MDSC_rec` | 27% | k_MDSC_rec_Hong2015_B16_MDSC_fraction |
| `k_APC_mig` | 29% | k_APC_mig |
| `f_stroma_max` | 31% | f_stroma_max_PDAC_deriv001 |
| `f_IL6_iCAF` | 33% | f_IL6_iCAF |
| `IFNg_50` | 33% | IFNg_50 |
| `K_M1_phago` | 33% | K_M1_phago |
| `n_fib` | 33% | E_50_fib_YAP_chang2025 |
| `k_IL2_sec` | 35% | k_IL2_sec |

### MCMC issues

- `d_crit_T`: n_eff=3, r_hat=3.0304
- `n_pore`: n_eff=3, r_hat=3.0036

> Joint MCMC had **5292 divergences** — may indicate prior-model conflict.

### SBC calibration (NPE components)

1/2 params well-calibrated (KS p > 0.01)

| Parameter | KS p | Bias | Dispersion | Interpretation |
|-----------|:----:|:----:|:----------:|----------------|
| `k_CD8_basal_exh` | 0.1433 | -0.3% | 0.94 | OK |
| `k_CD8_death` | 0.0000 | +12.4% | 0.28 | biased low, underconfident |

> **Bias**: (mean_rank - expected) / expected. Positive = posterior biased low. **Dispersion**: std(ranks) / std(uniform). >1 = overconfident (too narrow), <1 = underconfident (too wide).

### Posterior predictive coverage

**84/155** observables covered by 95% CI (54%)

![PPC Histograms](parameter_audit_report_files/ppc_coverage.png)

### Contraction summary

| Parameter | Prior Sigma | Post Sigma | Median | Contraction | n_eff | r_hat |
|-----------|:----------:|:---------:|-------:|:-----------:|------:|------:|
| `k_myCAF_to_iCAF` | 0.70 | 0.01 | 0.01985 | **100%** | 4000 | --- |
| `k_PSC_to_apCAF` | 1.00 | 0.03 | 0.008211 | **100%** | 4000 | --- |
| `n_pore` | 0.50 | 0.02 | 0.1982 | **100%** | 3 | 3.004 |
| `k_CD8_death` | 0.50 | 0.02 | 0.131 | **100%** | 3799 | 1.000 |
| `k_myCAF_prolif` | 1.00 | 0.04 | 0.03176 | **100%** | 4000 | --- |
| `d_crit_T` | 0.50 | 0.02 | 2.379 | **100%** | 3 | 3.030 |
| `k_PSC_to_myCAF` | 1.00 | 0.09 | 0.7422 | **99%** | 4000 | --- |
| `TGFb_50_CAF_act` | 0.70 | 0.10 | 0.2222 | **98%** | 4000 | --- |
| `n_IL1` | 0.70 | 0.11 | 3.983 | **98%** | 4000 | --- |
| `k_iCAF_prolif` | 1.00 | 0.15 | 6.555e-05 | **98%** | 4000 | --- |
| `IL1_50` | 1.00 | 0.21 | 0.01431 | **96%** | 4000 | --- |
| `k_APC_death` | 0.70 | 0.15 | 0.3309 | **95%** | 1603 | 1.000 |
| `k_CXCL12_sec_cancer` | 1.20 | 0.37 | 2.25e-11 | **91%** | 5264 | 1.000 |
| `N_IL2_CD8` | 0.50 | 0.16 | 5.954 | **90%** | 1165 | 1.000 |
| `TGFb_50_IL1R1` | 0.70 | 0.24 | 0.0359 | **88%** | 4000 | --- |
| `APC0_cDC2_T` | 0.70 | 0.24 | 5.544e+05 | **88%** | 1623 | 1.000 |
| `n_CD8_clones` | 0.70 | 0.25 | 14.23 | **87%** | 1616 | 1.000 |
| `k_CCL5_sec_iCAF` | 0.70 | 0.26 | 2.872e-10 | **86%** | 2439 | 1.000 |
| `k_CXCL12_sec_iCAF` | 1.20 | 0.46 | 1.109e-10 | **86%** | 4367 | 1.000 |
| `k_Treg_death` | 1.20 | 0.47 | 0.05624 | **85%** | 4621 | 1.000 |
| `k_vas_Csec` | 0.70 | 0.28 | 0.002176 | **84%** | 1532 | 1.000 |
| `k_col_deg` | 1.20 | 0.49 | 0.004097 | **84%** | 3610 | 1.000 |
| `k_C_CD8_exh` | 1.00 | 0.44 | 0.02703 | **81%** | 1277 | 1.001 |
| `k_apCAF_prolif` | 1.00 | 0.45 | 0.004748 | **80%** | 4000 | --- |
| `TGFb_50_col_sec` | 0.70 | 0.32 | 0.0134 | **80%** | 4000 | --- |
| `k_stiff_CD8_exh` | 1.00 | 0.46 | 0.05325 | **79%** | 2844 | 1.000 |
| `k_CAF_const` | 1.00 | 0.46 | 2.721e+05 | **79%** | 4599 | 1.000 |
| `k_iCAF_to_myCAF` | 1.00 | 0.47 | 5.782 | **78%** | 4000 | --- |
| `k_vas_myCAF_sec` | 1.00 | 0.49 | 0.001423 | **76%** | 3341 | 1.000 |
| `E_ref` | 0.50 | 0.25 | 1.002 | **75%** | 3361 | 1.001 |
| `phi_col_ref` | 0.50 | 0.26 | 0.1375 | **73%** | 2544 | 1.000 |
| `k_mAPC_death` | 0.70 | 0.37 | 0.7931 | **72%** | 2922 | 1.000 |
| `CXCL12_50_Texcl` | 1.20 | 0.64 | 6.124 | **71%** | 1652 | 1.002 |
| `VEGF_norm_50` | 1.00 | 0.54 | 9076 | **71%** | 1461 | 1.000 |
| `k_col_myCAF_sec` | 1.20 | 0.65 | 1.198e-08 | **71%** | 2743 | 1.000 |
| `k_nTreg_death` | 1.20 | 0.67 | 0.001143 | **69%** | 3821 | --- |
| `q_CD8_T_in` | 1.20 | 0.67 | 0.0003883 | **69%** | 4017 | 1.000 |
| `k_nCD8_death` | 1.20 | 0.67 | 0.00104 | **69%** | 3709 | 1.000 |
| `k_IL1_sec` | 1.00 | 0.56 | 4.349e-11 | **68%** | 3755 | 1.000 |
| `k_M1_phago` | 0.70 | 0.39 | 0.5064 | **68%** | 1286 | 1.000 |
| `phi_col_50_Kmax` | 0.70 | 0.41 | 1.534 | **65%** | 1100 | 1.000 |
| `rho_Treg_max` | 1.00 | 0.59 | 2.659e+07 | **65%** | 1477 | 1.000 |
| `q_Treg_T_in` | 1.20 | 0.73 | 0.0001135 | **63%** | 2816 | 1.000 |
| `k_IFNg_Tsec` | 0.70 | 0.43 | 4.575e-12 | **62%** | 1520 | 1.000 |
| `CXCL9_50_Trec` | 0.70 | 0.44 | 1.244 | **61%** | 4014 | 1.000 |
| `k_M2_pol` | 1.00 | 0.63 | 0.235 | **60%** | 3391 | 1.000 |
| `IL2_50` | 0.50 | 0.32 | 0.3085 | **59%** | 1576 | 1.000 |
| `k_C1_growth` | 0.70 | 0.46 | 0.008138 | **57%** | 1514 | 1.000 |
| `n_CD4_clones` | 1.20 | 0.79 | 173.7 | **57%** | 1204 | 1.002 |
| `k_TGFb_Tsec` | 0.70 | 0.46 | 1.173e-11 | **56%** | 1501 | 1.000 |
| `k_vas_growth` | 1.00 | 0.66 | 0.1393 | **56%** | 1289 | 1.003 |
| `VEGF_50` | 0.70 | 0.47 | 2017 | **56%** | 1459 | 1.001 |
| `d_pore_ref` | 0.50 | 0.34 | 4.045 | **55%** | 3910 | 1.000 |
| `q_nCD8_LN_in` | 1.20 | 0.83 | 0.06888 | **52%** | 1447 | 1.000 |
| `k_IL12_sec` | 0.70 | 0.49 | 7.452e-11 | **52%** | 1504 | 1.000 |
| `k_C1_death` | 0.70 | 0.49 | 0.01808 | **51%** | 3339 | 1.000 |
| `CD28_CD8X_50` | 1.00 | 0.70 | 161.8 | **51%** | 3519 | 1.000 |
| `k_Th_pro_tumor` | 0.80 | 0.56 | 0.1732 | **50%** | 1995 | 1.000 |
| `k_NK_kill` | 0.93 | 0.66 | 5.693 | 49% | 1428 | 1.001 |
| `EC50_GMCSF` | 1.10 | 0.79 | 0.002955 | 49% | 1899 | 1.000 |
| `APC0_cDC1_T` | 0.70 | 0.50 | 5.078e+05 | 49% | 1490 | 1.000 |
| `q_nCD8_P_out` | 1.20 | 0.86 | 11.36 | 48% | 751 | 1.000 |
| `k_Mac_death` | 0.70 | 0.51 | 0.007531 | 47% | 4581 | 1.000 |
| `k_TGFb_sec_myCAF` | 1.00 | 0.73 | 1.055e-09 | 46% | 1443 | 1.000 |
| `k_APC_mat_cDC1` | 0.70 | 0.52 | 3.262 | 44% | 1509 | 1.000 |
| `f_col_basal` | 0.50 | 0.38 | 0.5948 | 42% | 3366 | 1.000 |
| `k_Treg_pro_tumor` | 0.70 | 0.54 | 0.1314 | 41% | 2251 | 1.000 |
| `IL10_50` | 0.70 | 0.54 | 7.228 | 41% | 1511 | 1.000 |
| `k_CCL2_sec` | 0.70 | 0.54 | 1.289e-10 | 39% | 1509 | 1.000 |
| `k_Mac_rec` | 0.70 | 0.55 | 8.96e+05 | 39% | 4733 | 1.000 |
| `k_IL2_deg` | 0.77 | 0.61 | 0.09266 | 38% | 1467 | 1.000 |
| `k_IL6_sec_iCAF` | 0.70 | 0.55 | 7.474e-10 | 37% | 4253 | 1.000 |
| `k_IL10_sec` | 0.70 | 0.55 | 7.687e-12 | 37% | 1468 | 1.000 |
| `k_IL2_sec` | 0.70 | 0.56 | 2.238e-07 | 35% | 1487 | 1.000 |
| `n_fib` | 0.70 | 0.57 | 0.4703 | 33% | 2531 | 1.000 |
| `K_M1_phago` | 1.00 | 0.82 | 1.37 | 33% | 1068 | 1.002 |
| `IFNg_50` | 0.70 | 0.57 | 22.35 | 33% | 1493 | 1.000 |
| `f_IL6_iCAF` | 0.70 | 0.57 | 1.585 | 33% | 2772 | 1.002 |
| `f_stroma_max` | 0.70 | 0.58 | 2.429 | 31% | 1506 | 1.000 |
| `k_APC_mig` | 0.70 | 0.59 | 2.197 | 29% | 2750 | 1.000 |
| `k_MDSC_rec` | 0.70 | 0.60 | 1.072e+05 | 27% | 4002 | 1.000 |
| `k_MDSC_death` | 0.70 | 0.60 | 0.02294 | 27% | 4379 | 1.001 |
| `k_CXCL12_deg` | 0.50 | 0.43 | 0.825 | 26% | 4728 | 1.000 |
| `k_IL6_deg` | 0.50 | 0.43 | 0.8514 | 26% | 5228 | 1.000 |
| `k_CD8_pro` | 0.50 | 0.44 | 1.131 | 22% | 3975 | 1.000 |
| `k_M1_pol` | 1.00 | 0.90 | 0.03375 | ~18%~ | 2961 | 1.000 |
| `k_IL1_deg` | 0.50 | 0.46 | 2.667 | ~15%~ | 3755 | 1.000 |
| `n_stiff` | 0.50 | 0.47 | 1.556 | ~11%~ | 2218 | 1.000 |
| `k_Treg_CD8_exh` | 1.00 | 0.97 | 0.09257 | ~6%~ | 1926 | --- |
| `k_APC_mature_ID` | 0.85 | 0.84 | 2.844 | ~4%~ | 1567 | 1.000 |
| `k_stroma_support` | 0.70 | 0.69 | 0.9954 | ~4%~ | 2612 | 1.000 |
| `E_50_fib` | 0.70 | 0.69 | 5.785 | ~2%~ | 2657 | 1.000 |
| `k_IL2_cons` | 0.70 | 0.69 | 5.993e-06 | ~2%~ | 3002 | 1.000 |
| `k_T_activation_per_APC` | 1.00 | 0.99 | 5.065e-07 | ~2%~ | 2541 | 1.000 |
| `IL2_50_Treg` | 0.50 | 0.49 | 0.3192 | ~2%~ | 2984 | 1.000 |
| `n_T_expansion_burst` | 0.70 | 0.70 | 796.4 | _-0%_ | 2782 | 1.002 |
| `IL10_50_NK` | 1.00 | 1.00 | 0.01004 | _-1%_ | 3869 | --- |
| `k_MMP_M2` | 1.20 | 1.21 | 1.066e-08 | _-2%_ | 3283 | 1.000 |
| `TGFb_50_Teff` | 0.70 | 0.71 | 0.04682 | _-2%_ | 679 | 1.000 |
| `IL12_50` | 0.70 | 0.71 | 14.64 | _-2%_ | 3517 | 1.000 |
| `k_vas_decay` | 0.70 | 0.71 | 0.0004106 | _-2%_ | 1448 | --- |
| `k_cell_clear` | 1.00 | 1.02 | 0.1047 | _-3%_ | 1337 | --- |
| `ArgI_50_Treg` | 1.00 | 1.02 | 0.3535 | _-3%_ | 2872 | 1.000 |
| `TGFb_50_APC` | 0.70 | 0.71 | 0.02516 | _-3%_ | 1152 | 1.001 |
| `k_CAF_encounter` | 1.00 | 1.03 | 1.013e+06 | _-6%_ | 3237 | 1.000 |
| `k_CD8_exh_death` | 1.00 | 1.04 | 0.1691 | _-8%_ | 2483 | 1.000 |
| `rho_Th_max` | 0.31 | 0.32 | 5.518e+06 | _-9%_ | 2004 | 1.000 |
| `TGFb_50_NK` | 0.70 | 0.75 | 0.02806 | _-14%_ | 1026 | 1.000 |
| `E_50_Texh` | 0.70 | 0.76 | 3.248 | _-17%_ | 3051 | 1.000 |
| `IL6_50_MDSC` | 0.70 | 0.77 | 0.1005 | _-19%_ | 3503 | 1.000 |
| `IL6_50_iCAF` | 0.70 | 0.79 | 0.1049 | _-27%_ | 3004 | 1.000 |
| `k_PSC_to_iCAF` | 1.00 | 1.15 | 0.002153 | _-32%_ | 4000 | --- |
| `IL6_50_M2` | 0.70 | 0.81 | 0.11 | _-34%_ | 3437 | 1.000 |
| `k_myCAF_death` | 0.50 | 0.58 | 0.01693 | _-36%_ | 3253 | 1.000 |
| `IFNg_50_CXCL9` | 0.70 | 0.87 | 0.0002145 | _-54%_ | 2587 | 1.000 |
| `k_iCAF_death` | 0.50 | 0.63 | 0.01944 | _-61%_ | 2836 | 1.000 |
| `k_apCAF_death` | 0.50 | 0.64 | 0.01953 | _-63%_ | 2861 | 1.000 |
| `k_CD8_basal_exh` | 1.00 | 1.30 | 0.04945 | _-70%_ | 4000 | --- |
| `k_qpsc_death` | 0.50 | 0.65 | 0.01177 | _-72%_ | 3657 | 1.000 |
| `n_Texh` | 0.70 | 1.05 | 0.4775 | _-127%_ | 2645 | 1.002 |
| `TGFb_50` | 0.70 | inf | 0.03595 | _-inf%_ | 717 | 1.001 |

### Prior vs posterior marginals

![Prior vs posterior marginals](parameter_audit_report_files/prior_vs_posterior_marginals.png)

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
| `E_50_Texh` | `ECM_50_T_exh` | --- | --- | --- | --- | 1000000 | --- | **3.248** | nanomolarity |
| `N_IL2_CD4` |  | 7 - 10 | 8 | 8 | 5 - 11 | 8 | 7 - 10 | 8.5 | dimensionless |
| `N_IL2_CD8` |  | 10 - 12 | 11 | 11 | 9 - 13 | 8 | 10 - 12 | **5.954** | dimensionless |
| `PDL1_C1_baseline` | `C1_PDL1_base` | 5e4 - 2.7e5 | 180000 | 180000 | 5e4 - 2.7e5 | 5e4 - 2.7e5 | 5e4 - 2.7e5 | 1.2e+05 | molecule |
| `TGFb_baseline` | `TGFbase` | 0.016 | 0.02 | 0.016 | 0.016 | 0.016 | 0.016 | 0.016 | nanomolarity |
| `k_ArgI_sec` |  | 0.014 | 0.014 | 0.014 | 0.014 | 0.014 | 0.014 | 1.1e-10 | (mU*microliter)/cell/day |
| `k_C1_growth` |  | 0.0075 (Gompertzia | 0.005 (Logistic) | 0.002 (Logistic) | 0.013 | 0.012 | 0.0066 3 | **0.008138** | 1/day |
| `k_CAF_const` | `k_fib_const` | --- | --- | --- | --- | 2000000 | --- | **2.721e+05** | cell/milliliter |
| `k_CAF_encounter` | `k_fib_rec` | --- | --- | --- | --- | 1000000 | --- | **1.013e+06** | cell/(milliliter*day) |
| `k_CCL2_sec` |  | 1.7e-12 | 1.5e-12 | 1.7e-12 | 1.7e-12 | 1.7e-12 | 1.7e-12 | **1.289e-10** | nanomole/cell/day |
| `k_IFNg_Tsec` |  | 4e-13 | NA | NA | 4e-13 | 4e-13 | 4e-13 | **4.575e-12** | nanomole/cell/day |
| `k_IL10_sec` |  | 3e-12 | NA | 3e-12 | 3e-12 | 3e-12 | 3e-12 | **7.687e-12** | nanomole/cell/day |
| `k_IL12_Msec` |  | 5e-13 | NA | 5e-13 | 5e-13 | 5e-13 | 5e-13 | 5e-13 | nanomole/cell/day |
| `k_IL12_sec` |  | 8.5e-12 | NA | 8.5e-12 | 8.5e-12 | 8.5e-12 | 8.5e-12 | **7.452e-11** | nanomole/cell/day |
| `k_M1_pol` |  | 0.045 | NA | 0.001 | 0.02 | 0.02 | 0.05 18 | **0.03375** | 1/day |
| `k_MDSC_rec` | `k_MDSC_mig` | 11000 | 1.2 (1/day) | 11000 | 2000 | 25000 | 21000 11 | **1.072e+05** | cell/(milliliter*day) |
| `k_Mac_rec` | `k_Mac_mig` | 170000 | NA | 170000 | 200000 | 170000 | 175000 17 | **8.96e+05** | cell/(milliliter*day) |
| `k_NO_sec` |  | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | 4.8e-07 | nanomole/cell/day |
| `k_TGFb_Msec` |  | 2e-11 | NA | 2e-11 | 2e-11 | 2e-11 | 2e-11 | 2e-11 | nanomole/cell/day |
| `k_TGFb_Tsec` |  | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | 1.2e-10 | **1.173e-11** | nanomole/cell/day |
| `k_Th_to_Treg` | `k_Th_Treg` | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | 1/day |
| `k_col_deg` | `k_ECM_deg` | --- | --- | --- | --- | 0.035 | --- | **0.004097** | 1/day |
| `k_col_myCAF_sec` | `k_ECM_CAF_sec` | --- | --- | --- | --- | 3.45e-06 | --- | **1.198e-08** | nanomole/cell/day |
| `k_myCAF_death` | `k_CAF_death` | --- | --- | --- | --- | 0.0165 | --- | **0.01693** | 1/day |
| `k_qpsc_death` | `k_fib_death` | --- | --- | --- | --- | 0.0165 | --- | 0.0165 | 1/day |
| `k_vas_Msec` |  | 1.7e-05 | NA | 1.7e-05 | 1.7e-05 | 1.7e-05 | 1.7e-05 | 1.7e-05 | picogram/cell/day |
| `n_CD4_clones` | `n_T1_clones` | 63 | 63 | 17 | 92 | 100 | 21-208 16 | **173.7** | dimensionless |
| `n_CD8_clones` | `n_T0_clones` | 63 | 63 | 17 | 100 | 100 | 63 9 | **14.23** | dimensionless |
| `q_CD8_T_in` | `q_T0_T_in` | 5.8e-05 | 5.8e-05 | 0.000145 | 0.000145 | 0.00069 | 2.5-6.5% 14 | **0.0003883** | 1/(centimeter^3*minute) |
| `q_Treg_T_in` | `q_T1_T_in` | 5.8e-05 | 5.8e-05 | 0.000145 | 0.000145 | 0.0005973 | 0.0001305 | **0.0001135** | 1/(centimeter^3*minute) |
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
