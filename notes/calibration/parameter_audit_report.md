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
| 14 | `k_nCD8_death` | death | 1.23 | #29 | 0.72 |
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

**`k_M2_pol`** (3.8x spread)

| Target | Median | Contraction |
|--------|-------:|:-----------:|
| k_M1_pol_k_M2_pol_ratio_Gu2023_PDAC_IHC | 0.08202 | 60% |
| k_M1_pol_k_M2_pol_ratio_DeSimoni2023_PDAC_IHC | 0.3101 | 61% |
| k_Mac_rec_Chen2015_CD68_PDAC_IHC | 0.1074 | 6% |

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
| `n_IL1` | -inf% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023 |
| `k_qpsc_death` | -84% |  |
| `IL6_50_iCAF` | -52% |  |
| `k_apCAF_death` | -50% |  |
| `IL6_50_MDSC` | -40% |  |
| `k_iCAF_death` | -39% |  |
| `IL1_50` | -35% | IL1_50_CXCL8_ciminieri2023, IL1_50_IL6_ciminieri2023, caf_interconversion_biffi2019 |
| `k_myCAF_death` | -30% | k_myCAF_death_kisseleva2012 |
| `IL6_50_M2` | -29% | IL6_50_M2_fernando2014 |
| `TGFb_50_CAF_act` | -19% | TGFb_50_CAF_act_bachem1992, caf_interconversion_biffi2019, k_psc_activation_myCAF_bachem1993, psc_activation_myCAF_biffi2019 |
| `TGFb_50_col_sec` | -15% |  |
| `TGFb_50_IL1R1` | -5% | caf_interconversion_biffi2019 |
| `k_nTreg_death` | -5% |  |
| `k_nCD8_death` | -4% |  |
| `TGFb_50` | -4% |  |
| `k_myCAF_to_iCAF` | -4% | caf_interconversion_biffi2019 |
| `n_stiff` | -3% | stiffness_collagen_power_law_rubiano2018 |
| `k_M1_pol` | -2% | k_M1_pol_k_M2_pol_ratio_Gu2023_PDAC_IHC, k_M1_pol_k_M2_pol_ratio_DeSimoni2023_PDAC_IHC, k_Mac_rec_Chen2015_CD68_PDAC_IHC |
| `E_50_fib` | -1% | E_50_fib_YAP_chang2025 |
| `E_50_Texh` | -1% | E_50_Texh_IFNg_saitakis2017, E_50_Texh_TNFa_saitakis2017 |
| `TGFb_50_Teff` | 5% |  |
| `k_APC_mature_ID` | 7% | k_APC_mature_ID_dc_maturation_kinetics |
| `TGFb_50_NK` | 8% |  |
| `k_iCAF_to_myCAF` | 10% | caf_interconversion_biffi2019 |
| `k_MDSC_rec` | 12% | k_MDSC_rec_Hong2015_B16_MDSC_fraction |
| `TGFb_50_APC` | 12% | TGFb_50_APC_PDAC_deriv001 |
| `k_IL1_deg` | 16% | k_IL1_sec_PDAC_deriv001 |
| `k_psc_activation_myCAF` | 21% | TGFb_50_CAF_act_bachem1992, k_psc_activation_myCAF_bachem1993, psc_activation_myCAF_biffi2019 |
| `k_CXCL12_deg` | 26% | k_CXCL12_sec_iCAF_PDAC_deriv001, k_CXCL12_sec_iCAF_PDAC_deriv002 |
| `f_stroma_max` | 26% | f_stroma_max_PDAC_deriv001 |
| `k_MDSC_death` | 28% | k_MDSC_rec_Hong2015_B16_MDSC_fraction |
| `k_IL6_deg` | 30% | k_IL6_sec_iCAF_saga2018 |

### MCMC issues

- `IFNg_50_CXCL9`: n_eff=100, r_hat=1.0508
- `TGFb_50_APC`: n_eff=98, r_hat=1.0033
- `TGFb_50_CAF_act`: n_eff=41, r_hat=1.0035
- `TGFb_50_IL1R1`: n_eff=46, r_hat=1.0033
- `TGFb_50_col_sec`: n_eff=38, r_hat=1.0016
- `f_stroma_max`: n_eff=77, r_hat=1.0034
- `k_CXCL12_sec_cancer`: n_eff=92, r_hat=1.0058
- `k_CXCL12_sec_iCAF`: n_eff=85, r_hat=1.007
- `k_M1_pol`: n_eff=60, r_hat=1.0032
- `k_MDSC_death`: n_eff=77, r_hat=1.027
- `k_col_deg`: n_eff=75, r_hat=1.0189
- `k_iCAF_to_myCAF`: n_eff=97, r_hat=1.0128
- `k_psc_activation_myCAF`: n_eff=79, r_hat=0.998
- `n_IL1`: n_eff=77, r_hat=0.9986

> Joint MCMC had **72 divergences** — may indicate prior-model conflict.

### Contraction summary

| Parameter | Prior Sigma | Post Sigma | Median | Contraction |
|-----------|:----------:|:---------:|-------:|:-----------:|
| `d_crit_T` | 0.50 | 0.09 | 3.968 | **97%** |
| `k_myCAF_prolif` | 1.00 | 0.20 | 0.6616 | **96%** |
| `n_pore` | 0.50 | 0.11 | 8.331 | **96%** |
| `k_iCAF_prolif` | 1.00 | 0.24 | 0.3757 | **94%** |
| `N_IL2_CD8` | 0.50 | 0.16 | 5.893 | **90%** |
| `n_CD8_clones` | 0.70 | 0.24 | 14.53 | **88%** |
| `k_CCL5_sec_iCAF` | 0.70 | 0.27 | 2.835e-10 | **85%** |
| `k_apCAF_prolif` | 1.00 | 0.39 | 0.2757 | **85%** |
| `k_col_deg` | 1.20 | 0.55 | 0.004052 | **79%** |
| `k_vas_myCAF_sec` | 1.00 | 0.50 | 0.001385 | **75%** |
| `k_CXCL12_sec_iCAF` | 1.20 | 0.61 | 2.269e-10 | **74%** |
| `CXCL12_50_Texcl` | 1.20 | 0.61 | 6.343 | **74%** |
| `E_ref` | 0.50 | 0.26 | 1.016 | **74%** |
| `k_IL1_sec` | 1.00 | 0.52 | 4.626e-11 | **72%** |
| `n_Texh` | 0.70 | 0.37 | 0.2403 | **72%** |
| `k_col_myCAF_sec` | 1.20 | 0.66 | 1.057e-08 | **70%** |
| `phi_col_ref` | 0.50 | 0.28 | 0.1376 | **69%** |
| `q_CD8_T_in` | 1.20 | 0.69 | 0.000389 | **67%** |
| `IFNg_50_CXCL9` | 0.70 | 0.41 | 0.0005056 | **65%** |
| `CXCL9_50_Trec` | 0.70 | 0.42 | 1.133 | **64%** |
| `k_IFNg_Tsec` | 0.70 | 0.42 | 4.616e-12 | **64%** |
| `k_CXCL12_sec_cancer` | 1.20 | 0.73 | 1.764e-10 | **63%** |
| `k_M2_pol` | 1.00 | 0.61 | 0.1064 | **62%** |
| `d_pore_ref` | 0.50 | 0.31 | 4.016 | **61%** |
| `n_fib` | 0.70 | 0.46 | 0.3019 | **57%** |
| `IL2_50` | 0.50 | 0.34 | 0.2992 | **55%** |
| `EC50_GMCSF` | 1.10 | 0.74 | 0.002799 | **55%** |
| `rho_Th_max` | 0.31 | 0.21 | 1.163e+07 | **53%** |
| `k_C1_growth` | 0.70 | 0.49 | 0.007967 | **51%** |
| `k_NK_kill` | 0.93 | 0.66 | 5.608 | **50%** |
| `APC0_cDC1_T` | 0.70 | 0.50 | 5.07e+05 | 49% |
| `k_TGFb_sec_myCAF` | 1.00 | 0.72 | 1.063e-09 | 48% |
| `k_Mac_rec` | 0.70 | 0.51 | 9.825e+05 | 46% |
| `f_col_basal` | 0.50 | 0.37 | 0.6386 | 45% |
| `k_Mac_death` | 0.70 | 0.52 | 0.008601 | 45% |
| `k_IL2_deg` | 0.77 | 0.57 | 0.08504 | 44% |
| `k_IL6_sec_iCAF` | 0.70 | 0.56 | 6.682e-10 | 36% |
| `k_IL6_deg` | 0.50 | 0.42 | 0.9648 | 30% |
| `k_MDSC_death` | 0.70 | 0.59 | 0.0223 | 28% |
| `f_stroma_max` | 0.70 | 0.60 | 2.463 | 26% |
| `k_CXCL12_deg` | 0.50 | 0.43 | 1.781 | 26% |
| `k_psc_activation_myCAF` | 1.00 | 0.89 | 0.2478 | 21% |
| `k_IL1_deg` | 0.50 | 0.46 | 2.779 | ~16%~ |
| `TGFb_50_APC` | 0.70 | 0.66 | 0.03423 | ~12%~ |
| `k_MDSC_rec` | 0.70 | 0.66 | 1.074e+05 | ~12%~ |
| `k_iCAF_to_myCAF` | 1.00 | 0.95 | 0.0953 | ~10%~ |
| `TGFb_50_NK` | 0.70 | 0.67 | 0.03969 | ~8%~ |
| `k_APC_mature_ID` | 0.85 | 0.82 | 2.843 | ~7%~ |
| `TGFb_50_Teff` | 0.70 | 0.68 | 0.05427 | ~5%~ |
| `E_50_Texh` | 0.70 | 0.70 | 4.591 | _-1%_ |
| `E_50_fib` | 0.70 | 0.70 | 6.839 | _-1%_ |
| `k_M1_pol` | 1.00 | 1.01 | 0.03742 | _-2%_ |
| `n_stiff` | 0.50 | 0.51 | 1.528 | _-3%_ |
| `k_myCAF_to_iCAF` | 0.70 | 0.71 | 0.05081 | _-4%_ |
| `TGFb_50` | 0.70 | 0.71 | 0.03981 | _-4%_ |
| `k_nCD8_death` | 1.20 | 1.23 | 0.002161 | _-4%_ |
| `k_nTreg_death` | 1.20 | 1.23 | 0.002143 | _-5%_ |
| `TGFb_50_IL1R1` | 0.70 | 0.72 | 0.04804 | _-5%_ |
| `TGFb_50_col_sec` | 0.70 | 0.75 | 0.04747 | _-15%_ |
| `TGFb_50_CAF_act` | 0.70 | 0.76 | 0.04651 | _-19%_ |
| `IL6_50_M2` | 0.70 | 0.80 | 0.12 | _-29%_ |
| `k_myCAF_death` | 0.50 | 0.57 | 0.01483 | _-30%_ |
| `IL1_50` | 1.00 | 1.16 | 0.0195 | _-35%_ |
| `k_iCAF_death` | 0.50 | 0.59 | 0.01837 | _-39%_ |
| `IL6_50_MDSC` | 0.70 | 0.83 | 0.1117 | _-40%_ |
| `k_apCAF_death` | 0.50 | 0.61 | 0.01734 | _-50%_ |
| `IL6_50_iCAF` | 0.70 | 0.86 | 0.1117 | _-52%_ |
| `k_qpsc_death` | 0.50 | 0.68 | 0.01051 | _-84%_ |
| `n_IL1` | 0.70 | inf | 0.3248 | _-inf%_ |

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
| `k_M1_pol` | polarization | 3 |  | #47 |
| `k_M2_pol` | polarization | 3 |  | #22 |
| `k_MDSC_death` | death | 1 |  | #81 |
| `k_MDSC_rec` | trafficking | 1 |  | #78 |
| `k_Mac_death` | death | 3 |  | #19 |
| `k_Mac_rec` | trafficking | 3 |  | #20 |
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
