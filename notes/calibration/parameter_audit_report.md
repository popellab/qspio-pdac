# Parameter Coverage Audit Report

## Summary

- **Total parameters:** 217
- **With submodel targets:** 56 (26%)
- **In parameter groups:** 21
- **PRCC rankings available:** Yes
- **SBI posterior runs found:** 6 (sbi_baseline_allparams, sbi_baseline_no_treatment_tier1, sbi_baseline_sa97, sbi_baseline_tier1, sbi_gvax_neoadjuvant_zheng2022_tier1, sbi_multi_tier1)

## Parameters with Submodel Targets

| Parameter | Sigma | # Targets | Group | PRCC Rank |
|-----------|-------|-----------|-------|-----------|
| `APC0_cDC1_T` | 0.70 | 1 | — | 34 |
| `CXCL12_50_Texcl` | 1.20 | 1 | — | 26 |
| `CXCL9_50_Trec` | 0.70 | 1 | — | 129 |
| `EC50_GMCSF` | 1.10 | 1 | — | 189 |
| `E_50_Texh` | 0.70 | 2 | — | — |
| `E_50_fib` | 0.70 | 1 | — | — |
| `E_ref` | 0.50 | 2 | — | — |
| `IFNg_50_CXCL9` | 0.70 | 1 | — | 130 |
| `IL1_50` | 1.00 | 3 | — | — |
| `IL2_50` | 0.50 | 1 | — | 142 |
| `IL6_50_M2` | 0.70 | 1 | IL6_EC50s | 126 |
| `N_IL2_CD8` | 0.50 | 1 | — | 21 |
| `TGFb_50_APC` | 0.70 | 1 | TGFb_EC50_immune | 46 |
| `TGFb_50_CAF_act` | 0.70 | 4 | TGFb_EC50_fibroblast | — |
| `TGFb_50_IL1R1` | 0.70 | 1 | TGFb_EC50_fibroblast | — |
| `d_crit_T` | 0.50 | 1 | — | — |
| `d_pore_ref` | 0.50 | 1 | — | — |
| `f_col_basal` | 0.50 | 2 | — | — |
| `f_stroma_max` | 0.70 | 1 | — | 7 |
| `k_APC_mature_ID` | 0.85 | 1 | — | 153 |
| `k_C1_growth` | 0.70 | 2 | — | 4 |
| `k_CCL5_sec_iCAF` | 0.70 | 1 | — | 131 |
| `k_CXCL12_deg` | 0.50 | 2 | — | — |
| `k_CXCL12_sec_iCAF` | 1.20 | 2 | CXCL12_secretion_rates | 57 |
| `k_IFNg_Tsec` | 0.70 | 1 | — | 118 |
| `k_IL1_deg` | 0.50 | 1 | — | — |
| `k_IL1_sec` | 1.00 | 1 | — | — |
| `k_IL2_deg` | 0.77 | 1 | — | 165 |
| `k_IL6_deg` | 0.50 | 1 | — | — |
| `k_IL6_sec_iCAF` | 0.70 | 1 | — | 63 |
| `k_M1_pol` | 1.00 | 3 | — | 47 |
| `k_M2_pol` | 1.00 | 3 | — | 22 |
| `k_MDSC_death` | 0.70 | 1 | — | 81 |
| `k_MDSC_rec` | 0.70 | 1 | — | 78 |
| `k_Mac_death` | 0.70 | 3 | — | 19 |
| `k_Mac_rec` | 0.70 | 3 | — | 20 |
| `k_NK_kill` | 0.93 | 1 | — | 112 |
| `k_TGFb_sec_myCAF` | 1.00 | 1 | — | 17 |
| `k_col_deg` | 1.20 | 1 | — | — |
| `k_col_myCAF_sec` | 1.20 | 1 | — | — |
| `k_iCAF_prolif` | 1.00 | 2 | CAF_prolif_rates | 53 |
| `k_iCAF_to_myCAF` | 1.00 | 1 | — | 5 |
| `k_myCAF_death` | 0.50 | 1 | CAF_death_rates | 51 |
| `k_myCAF_prolif` | 1.00 | 5 | CAF_prolif_rates | 14 |
| `k_myCAF_to_iCAF` | 0.70 | 1 | — | 13 |
| `k_psc_activation_myCAF` | 1.00 | 3 | — | 64 |
| `k_vas_myCAF_sec` | 1.00 | 1 | — | 134 |
| `n_CD8_clones` | 0.70 | 1 | — | 24 |
| `n_IL1` | 0.70 | 2 | — | — |
| `n_Texh` | 0.70 | 2 | — | — |
| `n_fib` | 0.70 | 1 | — | — |
| `n_pore` | 0.50 | 1 | — | — |
| `n_stiff` | 0.50 | 1 | — | — |
| `phi_col_ref` | 0.50 | 2 | — | — |
| `q_CD8_T_in` | 1.20 | 1 | — | 9 |
| `rho_Th_max` | 0.31 | 1 | — | — |

## Priority Extraction List (Unconstrained Parameters)

Ranked by: sigma x PRCC sensitivity x (no existing targets) x (no group fallback)

### Top 30 Priority Parameters

| # | Parameter | Type | Sigma | PRCC Rank | Sig? | Group | Score |
|---|-----------|------|-------|-----------|------|-------|-------|
| 1 | `k_Treg_death` | death_rate | 1.20 | 2 | Y | — | 1.194 |
| 2 | `q_nCD8_LN_in` | trafficking_rate | 1.20 | 8 | Y | — | 1.157 |
| 3 | `q_nCD8_P_out` | trafficking_rate | 1.20 | 11 | Y | — | 1.138 |
| 4 | `k_K_g` | other | 1.00 | 1 | Y | — | 1.000 |
| 5 | `rho_Treg_max` | dimensionless | 1.00 | 10 | Y | — | 0.954 |
| 6 | `VEGF_norm_50` | EC50 | 1.00 | 12 | Y | — | 0.943 |
| 7 | `k_T_activation_per_APC` | other | 1.00 | 18 | Y | — | 0.912 |
| 8 | `k_glc_tumor` | other | 1.00 | 31 | Y | — | 0.845 |
| 9 | `q_Treg_T_in` | trafficking_rate | 1.20 | 61 | Y | — | 0.829 |
| 10 | `k_cell_clear` | degradation_rate | 1.00 | 39 | Y | — | 0.804 |
| 11 | `q_nTreg_P_out` | trafficking_rate | 1.20 | 72 | Y | — | 0.761 |
| 12 | `k_psc_activation_apCAF` | other | 1.00 | 49 | Y | — | 0.753 |
| 13 | `k_psc_const` | other | 1.00 | 50 | Y | — | 0.747 |
| 14 | `k_nCD8_death` | death_rate | 1.20 | 29 | Y | naive_T_death_rates | 0.719 |
| 15 | `q_nTreg_LN_in` | trafficking_rate | 1.20 | 82 | Y | — | 0.699 |
| 16 | `k_psc_encounter` | other | 1.00 | 60 | Y | — | 0.696 |
| 17 | `k_Treg_pro_tumor` | proliferation_rate | 0.70 | 15 | Y | — | 0.649 |
| 18 | `k_K_d` | other | 0.70 | 16 | Y | — | 0.646 |
| 19 | `k_C1_death` | death_rate | 0.70 | 23 | Y | — | 0.621 |
| 20 | `k_apCAF_Treg` | other | 1.00 | 76 | Y | — | 0.613 |
| 21 | `k_CXCL12_sec_cancer` | secretion_rate | 1.20 | 54 | Y | CXCL12_secretion_rates | 0.611 |
| 22 | `k_CD8_exh_death` | death_rate | 1.00 | 77 | Y | — | 0.608 |
| 23 | `n_T_expansion_burst` | dimensionless | 0.70 | 27 | Y | — | 0.606 |
| 24 | `K_apCAF_Treg` | other | 1.20 | 97 | Y | — | 0.606 |
| 25 | `k_IL2_sec` | secretion_rate | 0.70 | 28 | Y | — | 0.603 |
| 26 | `k_CD8_basal_exh` | other | 1.00 | 79 | Y | — | 0.598 |
| 27 | `f_IL6_iCAF` | dimensionless | 0.70 | 30 | Y | — | 0.595 |
| 28 | `k_Treg_act` | other | 1.00 | 80 | Y | — | 0.593 |
| 29 | `k_IL2_cons` | other | 0.70 | 32 | Y | — | 0.588 |
| 30 | `k_mAPC_death` | death_rate | 0.70 | 33 | Y | — | 0.585 |

### Unconstrained by Type

- **other:** 63
- **EC50:** 31
- **secretion_rate:** 16
- **death_rate:** 13
- **trafficking_rate:** 11
- **dimensionless:** 11
- **degradation_rate:** 10
- **proliferation_rate:** 6

### Unconstrained EC50 Parameters (direct_fit candidates)

| Parameter | Sigma | PRCC Rank | Units |
|-----------|-------|-----------|-------|
| `VEGF_norm_50` | 1.00 | 12 | picogram/milliliter |
| `CD28_CD8X_50` | 1.00 | 99 | molecule/micrometer^2 |
| `TGFb_50` | 0.70 | 6 | nanomolarity |
| `IL10_50` | 0.70 | 66 | picomolarity |
| `DAMP_50` | 1.00 | 106 | cell/day |
| `VEGF_50` | 0.70 | 71 | picogram/milliliter |
| `EC50_P1_mature` | 1.00 | 117 | nanomolarity |
| `IL12_50` | 0.70 | 86 | picomolarity |
| `glc_50_C` | 0.50 | 48 | micromolarity |
| `IL6_50_iCAF` | 0.70 | 75 | nanomolarity |
| `lac_50_Teff` | 0.70 | 111 | micromolarity |
| `CCL2_50` | 0.70 | 113 | nanomolarity |
| `glc_50_Teff` | 0.70 | 114 | micromolarity |
| `pO2_50` | 0.50 | 84 | millimeter_mercury |
| `IFNg_50` | 0.70 | 124 | picomolarity |
| `XCL1_50_cDC1` | 1.00 | 151 | nanomolarity |
| `IL10_50_NK` | 1.00 | 152 | nanomolarity |
| `P1_50_apCAF` | 1.20 | 160 | molarity |
| `phi_col_50_Kmax` | 0.70 | — | dimensionless |
| `IL6_50_MDSC` | 0.70 | 119 | nanomolarity |
| `TGFb_50_col_sec` | 0.70 | — | nanomolarity |
| `NO_50_Teff` | 0.70 | 156 | nanomolarity |
| `TGFb_50_NK` | 0.70 | 147 | nanomolarity |
| `CCL5_50_Treg` | 0.70 | 162 | nanomolarity |
| `TGFb_50_Teff` | 0.70 | 154 | nanomolarity |
| `lac_50_M2` | 0.70 | 169 | micromolarity |
| `IL12_50_NK` | 0.70 | 179 | nanomolarity |
| `IL2_50_Treg` | 0.50 | 186 | nanomolarity |
| `Cy_50_Treg` | 0.70 | 190 | milligram |
| `ArgI_50_Teff` | 0.70 | 193 | nanomolarity |
| `ArgI_50_Treg` | 1.00 | 194 | nanomolarity |

### Unconstrained Secretion Rates (batch_accumulation candidates)

| Parameter | Sigma | PRCC Rank | Units |
|-----------|-------|-----------|-------|
| `k_CXCL12_sec_cancer` | 1.20 | 54 | nanomolarity*liter/(cell*day) |
| `k_IL2_sec` | 0.70 | 28 | nanomole/cell/hour |
| `k_vas_Csec` | 0.70 | 35 | picogram/cell/day |
| `k_TGFb_Tsec` | 0.70 | 43 | nanomole/cell/day |
| `k_lac_Csec` | 0.70 | 62 | micromole/cell/day |
| `k_IL10_sec` | 0.70 | 67 | nanomole/cell/day |
| `k_IL12_Msec` | 0.70 | 90 | nanomole/cell/day |
| `k_TGFb_Msec` | 0.70 | 100 | nanomole/cell/day |
| `k_CCL2_sec` | 0.70 | 107 | nanomole/cell/day |
| `k_CXCL9_sec` | 0.70 | 148 | nanomole/cell/day |
| `k_IFNg_NK_sec` | 0.70 | 150 | nanomole/(cell*day) |
| `k_IL12_sec` | 0.70 | 157 | nanomole/cell/day |
| `k_vas_Msec` | 0.70 | 168 | picogram/cell/day |
| `k_NO_sec` | 0.70 | 182 | nanomole/cell/day |
| `k_CCL5_sec` | 0.70 | 183 | nanomole/cell/day |
| `k_ArgI_sec` | 0.70 | 188 | nanomole/cell/day |

## Parameter Group Coverage

### CAF_death_rates (1/4 covered)

  - `k_qpsc_death` (sigma=0.5)
  - `k_iCAF_death` (sigma=0.5)
  + `k_myCAF_death` (sigma=0.5)
  - `k_apCAF_death` (sigma=0.5)

### CAF_prolif_rates (2/3 covered)

  + `k_myCAF_prolif` (sigma=1.0)
  + `k_iCAF_prolif` (sigma=1.0)
  - `k_apCAF_prolif` (sigma=1.0)

### CXCL12_secretion_rates (1/2 covered)

  + `k_CXCL12_sec_iCAF` (sigma=1.2)
  - `k_CXCL12_sec_cancer` (sigma=1.2)

### IL6_EC50s (1/3 covered)

  - `IL6_50_MDSC` (sigma=0.7)
  + `IL6_50_M2` (sigma=0.7)
  - `IL6_50_iCAF` (sigma=0.7)

### TGFb_EC50_fibroblast (2/3 covered)

  + `TGFb_50_CAF_act` (sigma=0.7)
  - `TGFb_50_col_sec` (sigma=0.7)
  + `TGFb_50_IL1R1` (sigma=0.7)

### TGFb_EC50_immune (1/4 covered)

  - `TGFb_50` (sigma=0.7)
  + `TGFb_50_APC` (sigma=0.7)
  - `TGFb_50_Teff` (sigma=0.7)
  - `TGFb_50_NK` (sigma=0.7)

### naive_T_death_rates (0/2 covered)

  - `k_nCD8_death` (sigma=1.2)
  - `k_nTreg_death` (sigma=1.2)

## Stage 1: Submodel Posterior Summary

*Generated by `maple.core.calibration.posterior_parameterizer` — 22 targets, 23 parameters, 20000 samples, 2026-03-18*

| Parameter | Prior Sigma | Post Sigma | Post Median | CV | Contraction | # Targets |
|-----------|-------------|------------|-------------|-----|-------------|-----------|
| `APC0_cDC1_T` | 0.7 | 0.502 | 4.999e+05 | 0.53 | 28% | 1 |
| `EC50_GMCSF` | 1.103171567129297 | 0.775 | 0.002928 | 0.91 | 30% | 1 |
| `E_ref` | 0.5 | 0.254 | 1.001 | 0.26 | 49% | 2 |
| `TGFb_50_APC` | 0.7 | 0.604 | 0.03289 | 0.66 | 14% | 1 |
| `d_crit_T` | 0.5 | — | 3.959 | 0.10 | — | 1 |
| `d_pore_ref` | 0.5 | 0.327 | 4.042 | 0.34 | 35% | 1 |
| `f_col_basal` | 0.5 | 0.377 | 0.6005 | 0.39 | 25% | 2 |
| `f_stroma_max` | 0.7 | 0.575 | 2.391 | 0.63 | 18% | 1 |
| `k_APC_mature_ID` | 0.8530919080227423 | 0.833 | 2.811 | 1.00 | 2% | 1 |
| `k_C1_growth` | 0.7 | 0.456 | 0.008033 | 0.48 | 35% | 2 |
| `k_IL2_deg` | 0.7689642851757794 | 0.543 | 0.09115 | 0.59 | 29% | 1 |
| `k_NK_kill` | 0.932194711460408 | 0.659 | 5.559 | 0.74 | 29% | 1 |
| `k_TGFb_sec_myCAF` | 1.0 | 0.724 | 0 | 0.83 | 28% | 1 |
| `k_col_deg` | 1.2 | 0.540 | 0.003985 | 0.58 | 55% | 1 |
| `k_col_myCAF_sec` | 1.2 | 0.643 | 0 | 0.72 | 46% | 1 |
| `k_myCAF_death` | 0.5 | 0.499 | 0.01758 | 0.53 | 0% | 1 |
| `k_myCAF_prolif` | 1.0 | 0.612 | 0.2366 | 0.67 | 39% | 2 |
| `k_psc_activation_myCAF` | 1.0 | — | 0.06185 | 1.12 | — | 1 |
| `n_CD8_clones` | 0.7 | 0.253 | 14.14 | 0.26 | 64% | 1 |
| `n_pore` | 0.5 | — | 8.289 | 0.11 | — | 1 |
| `n_stiff` | 0.5 | 0.473 | 1.537 | 0.50 | 5% | 1 |
| `phi_col_ref` | 0.5 | — | 0.1374 | 0.27 | — | 2 |
| `rho_Th_max` | 0.3071244714321516 | 0.216 | 1.156e+07 | 0.22 | 30% | 1 |

### Weak contraction (post_sigma > 80% of prior_sigma)

These parameters have submodel targets but the data barely moved the prior.

- `k_APC_mature_ID` (98% of prior) — targets: k_APC_mature_ID_dc_maturation_kinetics
- `TGFb_50_APC` (86% of prior) — targets: TGFb_50_APC_PDAC_deriv001
- `f_stroma_max` (82% of prior) — targets: f_stroma_max_PDAC_deriv001
- `k_myCAF_death` (100% of prior) — targets: k_myCAF_death_kisseleva2012
- `n_stiff` (95% of prior) — targets: stiffness_collagen_power_law_rubiano2018

## Stage 1b: Single vs Joint Inference Comparison

*49 targets, 69 parameters, 72 divergences, 2026-03-26*

### Inter-target Tension (single-target estimates disagree >3x)

- **`k_M2_pol`** (3.8x spread):
  - k_M1_pol_k_M2_pol_ratio_Gu2023_PDAC_IHC: median=0.08202, contraction=60%
  - k_M1_pol_k_M2_pol_ratio_DeSimoni2023_PDAC_IHC: median=0.3101, contraction=61%
  - k_Mac_rec_Chen2015_CD68_PDAC_IHC: median=0.1074, contraction=6%
- **`k_myCAF_prolif`** (3.7x spread):
  - caf_interconversion_biffi2019: median=0.2126, contraction=-18%
  - caf_prolif_rates_biffi2019: median=0.7773, contraction=96%
  - k_myCAF_prolif_bachem1992: median=0.244, contraction=46%
  - k_psc_activation_myCAF_bachem1993: median=0.231, contraction=10%
  - psc_activation_myCAF_biffi2019: median=0.213, contraction=59%

### Flagged Parameters

- `E_50_Texh`: [weak_contraction] contraction=-1%, z_score=0.20
- `E_50_fib`: [weak_contraction] contraction=-1%, z_score=0.45
- `IFNg_50_CXCL9`: [high_z_score] contraction=65%, z_score=6.56
- `IL1_50`: [weak_contraction] contraction=-35%, z_score=0.67
- `IL6_50_M2`: [weak_contraction] contraction=-29%, z_score=0.73
- `IL6_50_MDSC`: [weak_contraction] contraction=-40%, z_score=0.89
- `IL6_50_iCAF`: [weak_contraction] contraction=-52%, z_score=0.16
- `TGFb_50`: [weak_contraction] contraction=-4%, z_score=0.81
- `TGFb_50_APC`: [weak_contraction] contraction=12%, z_score=1.02
- `TGFb_50_CAF_act`: [weak_contraction] contraction=-19%, z_score=0.58
- `TGFb_50_IL1R1`: [weak_contraction] contraction=-5%, z_score=0.54
- `TGFb_50_NK`: [weak_contraction] contraction=8%, z_score=1.32
- `TGFb_50_Teff`: [weak_contraction] contraction=5%, z_score=1.35
- `TGFb_50_col_sec`: [weak_contraction] contraction=-15%, z_score=0.55
- `f_stroma_max`: [weak_contraction] contraction=26%, z_score=0.28
- `k_APC_mature_ID`: [weak_contraction] contraction=7%, z_score=0.05
- `k_CCL5_sec_iCAF`: [high_z_score] contraction=85%, z_score=8.07
- `k_CXCL12_deg`: [weak_contraction] contraction=26%, z_score=0.23
- `k_IL1_deg`: [weak_contraction] contraction=16%, z_score=1.83
- `k_IL1_sec`: [high_z_score] contraction=72%, z_score=3.83
- `k_IL6_deg`: [weak_contraction, high_z_score] contraction=30%, z_score=4.68
- `k_IL6_sec_iCAF`: [high_z_score] contraction=36%, z_score=4.02
- `k_M1_pol`: [weak_contraction] contraction=-2%, z_score=0.18
- `k_MDSC_death`: [weak_contraction] contraction=28%, z_score=1.63
- `k_MDSC_rec`: [weak_contraction] contraction=12%, z_score=1.60
- `k_TGFb_sec_myCAF`: [high_z_score] contraction=48%, z_score=3.97
- `k_apCAF_death`: [weak_contraction] contraction=-50%, z_score=0.10
- `k_iCAF_death`: [weak_contraction] contraction=-39%, z_score=0.21
- `k_iCAF_to_myCAF`: [weak_contraction] contraction=10%, z_score=0.05
- `k_myCAF_death`: [weak_contraction] contraction=-30%, z_score=0.21
- `k_myCAF_to_iCAF`: [weak_contraction] contraction=-4%, z_score=0.02
- `k_nCD8_death`: [weak_contraction] contraction=-4%, z_score=0.06
- `k_nTreg_death`: [weak_contraction] contraction=-5%, z_score=0.06
- `k_psc_activation_myCAF`: [weak_contraction] contraction=21%, z_score=0.48
- `k_qpsc_death`: [weak_contraction] contraction=-84%, z_score=0.90
- `k_vas_myCAF_sec`: [high_z_score] contraction=75%, z_score=5.09
- `n_CD8_clones`: [high_z_score] contraction=88%, z_score=3.02
- `n_IL1`: [weak_contraction] contraction=-inf%, z_score=1.61
- `n_Texh`: [high_z_score] contraction=72%, z_score=2.04
- `n_stiff`: [weak_contraction] contraction=-3%, z_score=0.33
- `rho_Th_max`: [high_z_score] contraction=53%, z_score=2.75

### MCMC Diagnostic Warnings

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

## SBI Posterior Analysis

### sbi_baseline_allparams

| Parameter | Prior Median | Prior Sigma | Post Median | Post CI95 | Contracted? |
|-----------|-------------|-------------|-------------|-----------|-------------|
| `APC0_cDC1_LN` | 2.4e+05 | 0.70 | 2.158e+05 | [4.784e+04, 9.688e+05] | No |
| `APC0_cDC1_T` | 5.4e+05 | 0.70 | 6.635e+05 | [2.077e+05, 2.161e+06] | Yes |
| `APC0_cDC2_LN` | 9.6e+05 | 0.70 | 1.014e+06 | [2.554e+05, 3.71e+06] | No |
| `APC0_cDC2_T` | 2.16e+06 | 0.70 | 2.038e+06 | [4.279e+05, 8.869e+06] | No |
| `ArgI_50_Teff` | 0.42 | 0.70 | 0.4177 | [0.07655, 2.149] | No |
| `ArgI_50_Treg` | 0.36 | 1.00 | 0.2904 | [0.05088, 1.72] | Yes |
| `C1_PDL1_base` | 1.2e+05 | 1.00 | 1.326e+05 | [1.8e+04, 9.452e+05] | No |
| `CCL2_50` | 0.23 | 0.70 | 0.2108 | [0.05266, 0.8943] | No |
| `CCL5_50_Treg` | 0.15 | 0.70 | 0.1372 | [0.03442, 0.5533] | No |
| `CD28_CD8X_50` | 200 | 1.00 | 228.5 | [30.55, 1674] | No |
| `CXCL12_50_Texcl` | 2 | 1.20 | 1.847 | [0.2797, 12.95] | Yes |
| `CXCL9_50_Trec` | 1 | 0.70 | 0.91 | [0.2008, 3.683] | No |
| `Cy_50_Treg` | 50 | 0.70 | 48.99 | [13.29, 173.2] | No |
| `DAMP_50` | 1e+04 | 1.00 | 1e+04 | [1540, 7.028e+04] | No |
| `EC50_GMCSF` | 0.00294 | 1.10 | 0.5741 | [0.0972, 3.393] | Yes |
| `EC50_P1_mature` | 10 | 1.00 | 11.14 | [1.973, 64.02] | Yes |
| `IFNg_50` | 2.9 | 0.70 | 3.367 | [0.828, 13.68] | No |
| `IFNg_50_CXCL9` | 0.05 | 0.70 | 0.04506 | [0.01076, 0.2143] | No |
| `IL10_50` | 8 | 0.70 | 7.409 | [1.788, 28.53] | No |
| `IL10_50_NK` | 0.01 | 1.00 | 0.008516 | [0.0009509, 0.062] | No |
| `IL12_50` | 15 | 0.70 | 16.38 | [4.906, 56.2] | Yes |
| `IL12_50_NK` | 0.05 | 0.70 | 0.05435 | [0.01556, 0.1767] | Yes |
| `IL2_50` | 0.32 | 0.50 | 0.3498 | [0.1188, 1.018] | No |
| `IL2_50_Treg` | 0.32 | 0.50 | 0.3345 | [0.1238, 0.9871] | No |
| `IL6_50_M2` | 0.2 | 0.70 | 0.1996 | [0.05595, 0.7593] | No |
| `IL6_50_MDSC` | 0.06 | 0.70 | 0.06058 | [0.01759, 0.18] | Yes |
| `IL6_50_iCAF` | 0.1 | 0.70 | 0.1099 | [0.027, 0.4136] | No |
| `K0` | 1.03e+04 | 0.70 | 1.087e+04 | [2753, 4.436e+04] | No |
| `K_C_exh` | 1e+06 | 1.00 | 9.304e+05 | [9.774e+04, 8.879e+06] | No |
| `K_Mac_C` | 2 | 1.00 | 1.885 | [0.2415, 15.79] | No |
| `K_NK_C` | 2 | 1.00 | 2.193 | [0.2667, 18.88] | No |
| `K_apCAF_Treg` | 1e+07 | 1.20 | 8.772e+05 | [6.108e+04, 1.231e+07] | No |
| `K_mig` | 1e+05 | 1.00 | 1.01e+05 | [8615, 1.141e+06] | No |
| `Kc_rec` | 2.02e+07 | 1.00 | 1.48e+07 | [2.002e+06, 1.177e+08] | No |
| `N0` | 2 | 0.50 | 2.132 | [0.7013, 6.166] | No |
| `NK_P_steady` | 2e+08 | 0.80 | 2.054e+08 | [4.607e+07, 9.166e+08] | No |
| `NO_50_Teff` | 1.5 | 0.70 | 1.662 | [0.4329, 6.655] | No |
| `N_IL2_CD4` | 8.5 | 0.50 | 11.08 | [5.069, 23.95] | Yes |
| `N_IL2_CD8` | 11 | 0.50 | 9.099 | [3.614, 23.63] | No |
| `N_costim` | 3 | 0.50 | 2.812 | [1.138, 7.188] | No |
| `P1_50_apCAF` | 1e-09 | 1.20 | 8.515e-13 | [6.656e-14, 1.139e-11] | No |
| `Q_nCD8_thym` | 3e+06 | 1.00 | 2.868e+06 | [4.393e+05, 2.375e+07] | No |
| `Q_nTreg_thym` | 1e+06 | 1.00 | 1.037e+06 | [1.552e+05, 7.39e+06] | No |
| `R50_Treg` | 0.31 | 1.00 | 0.3173 | [0.03313, 3.203] | No |
| `TGFb_50` | 0.07 | 0.70 | 0.06093 | [0.01859, 0.1904] | Yes |
| `TGFb_50_APC` | 0.07 | 0.70 | 0.07216 | [0.01879, 0.291] | No |
| `TGFb_50_NK` | 0.1 | 0.70 | 0.1099 | [0.02516, 0.4383] | No |
| `TGFb_50_Teff` | 0.14 | 0.70 | 0.1413 | [0.02707, 0.6191] | No |
| `TGFbase` | 0.016 | 0.70 | 0.01642 | [0.004525, 0.06396] | No |
| `VEGF_50` | 2410 | 0.70 | 2092 | [622.5, 6968] | Yes |
| `VEGF_norm_50` | 500 | 1.00 | 479.8 | [72.52, 3238] | No |
| `XCL1_50_cDC1` | 0.1 | 1.00 | 0.09316 | [0.01608, 0.5804] | Yes |
| `f_HIF_glycolysis` | 2 | 0.50 | 2.094 | [0.7966, 5.747] | No |
| `f_IL6_iCAF` | 3 | 0.70 | 3.005 | [0.7511, 12.02] | No |
| `f_stroma_max` | 3 | 0.70 | 3.395 | [1.006, 11.87] | Yes |
| `glc_50_C` | 250 | 0.50 | 239.3 | [84.17, 660.2] | No |
| `glc_50_Teff` | 500 | 0.70 | 437.7 | [115.6, 1672] | No |
| `k_APC_death` | 0.15 | 0.70 | 0.149 | [0.04243, 0.5172] | Yes |
| `k_APC_mat_cDC1` | 2 | 0.70 | 1.638 | [0.4637, 5.967] | No |
| `k_APC_mat_cDC2` | 1.5 | 0.70 | 1.433 | [0.3738, 5.775] | No |
| `k_APC_mature_ID` | 2.728 | 0.85 | 0.6707 | [0.1048, 4.548] | No |
| `k_APC_mig` | 4 | 0.70 | 5.211 | [1.251, 21.96] | No |
| `k_APC_mig_ID_LN` | 0.7 | 1.00 | 0.749 | [0.1561, 3.544] | Yes |
| `k_APC_recruit0` | 100 | 1.00 | 83.54 | [10.56, 660.4] | No |
| `k_APC_recruit_ID` | 1e+05 | 1.00 | 8.465e+04 | [1.358e+04, 5.195e+05] | Yes |
| `k_ArgI_sec` | 1.1e-10 | 0.70 | 1.068e-10 | [2.818e-11, 4.245e-10] | No |
| `k_C1_death` | 0.003 | 0.70 | 0.002422 | [0.0006112, 0.009463] | No |
| `k_C1_growth` | 0.01 | 0.70 | 0.008648 | [0.002412, 0.02866] | Yes |
| `k_CCL2_deg` | 0.06 | 0.50 | 0.0568 | [0.02285, 0.1465] | No |
| `k_CCL2_sec` | 2e-10 | 0.70 | 1.799e-10 | [3.941e-11, 6.929e-10] | No |
| `k_CCL5_deg` | 1.5 | 0.70 | 1.67 | [0.3965, 7.128] | No |
| `k_CCL5_sec` | 2e-12 | 0.70 | 2.232e-12 | [6.311e-13, 8.096e-12] | No |
| `k_CCL5_sec_iCAF` | 1e-12 | 0.70 | 8.804e-13 | [2.374e-13, 3.124e-12] | No |
| `k_CCR5_Treg_rec` | 0.0001 | 1.20 | 9.469e-05 | [1.079e-05, 0.0008164] | Yes |
| `k_CD4_death` | 0.1 | 0.50 | 0.1195 | [0.04611, 0.2902] | No |
| `k_CD4_pro` | 1 | 0.50 | 1.031 | [0.4022, 2.56] | No |
| `k_CD8` | 0.1 | 1.00 | 0.09123 | [0.02034, 0.4683] | Yes |
| `k_CD8_basal_exh` | 0.05 | 1.00 | 0.05178 | [0.009194, 0.3058] | Yes |
| `k_CD8_death` | 0.1 | 0.50 | 0.1062 | [0.04255, 0.2642] | No |
| `k_CD8_exh_death` | 0.15 | 1.00 | 0.2303 | [0.03128, 1.483] | No |
| `k_CD8_pro` | 1 | 0.50 | 0.9222 | [0.3382, 2.599] | No |
| `k_CXCL12_sec_cancer` | 5e-11 | 1.20 | 4.691e-11 | [4.855e-12, 4.365e-10] | No |
| `k_CXCL12_sec_iCAF` | 1e-10 | 1.20 | 1.031e-10 | [9.271e-12, 1.205e-09] | No |
| `k_CXCL9_deg` | 4 | 0.60 | 3.474 | [1.079, 10.74] | No |
| `k_CXCL9_sec` | 5e-12 | 0.70 | 4.986e-12 | [1.222e-12, 2.02e-11] | No |
| `k_CXCR3_NK_rec` | 1e+04 | 1.00 | 1.172e+04 | [1624, 1.076e+05] | No |
| `k_CXCR3_rec` | 3e-05 | 0.70 | 2.894e-05 | [9.744e-06, 8.977e-05] | Yes |
| `k_Cy_Treg_deplete` | 0.5 | 1.00 | 0.5871 | [0.09421, 3.837] | No |
| `k_Cy_clear` | 0.5 | 0.70 | 0.4922 | [0.1165, 1.9] | No |
| `k_GMCSF_deg` | 5 | 0.50 | 4.667 | [1.897, 11.88] | No |
| `k_GMCSF_prod` | 1e-08 | 1.00 | 1.04e-08 | [1.326e-09, 7.669e-08] | No |
| `k_GVAX_clearance` | 0.1 | 1.00 | 0.09941 | [0.01172, 0.8318] | No |
| `k_IFNg_NK_sec` | 2e-12 | 0.70 | 2e-12 | [5.829e-13, 7.252e-12] | No |
| `k_IFNg_Tsec` | 4e-12 | 0.70 | 4.396e-12 | [1.16e-12, 1.675e-11] | No |
| `k_IFNg_deg` | 7.68 | 0.50 | 7.94 | [3.052, 20.89] | No |
| `k_IL10_sec` | 3e-12 | 0.70 | 3.265e-12 | [7.948e-13, 1.251e-11] | No |
| `k_IL12_Msec` | 5e-13 | 0.70 | 4.382e-13 | [1.202e-13, 1.496e-12] | No |
| `k_IL12_sec` | 8.5e-12 | 0.70 | 8.446e-12 | [2.296e-12, 3.074e-11] | No |
| `k_IL2_cons` | 6e-06 | 0.70 | 5.61e-06 | [1.566e-06, 2.494e-05] | No |
| `k_IL2_deg` | 0.0908 | 0.77 | 0.1998 | [0.07883, 0.5292] | Yes |
| `k_IL2_sec` | 3e-05 | 0.70 | 3.479e-05 | [9.781e-06, 0.0001337] | No |
| `k_IL6_sec_iCAF` | 4e-11 | 0.70 | 3.548e-11 | [8.205e-12, 1.73e-10] | No |
| `k_K_d` | 0.0004 | 0.70 | 0.0003258 | [8.48e-05, 0.001246] | No |
| `k_K_g` | 0.15 | 1.00 | 0.1869 | [0.04057, 0.883] | Yes |
| `k_M1_phago` | 0.33 | 0.70 | 0.2814 | [0.08102, 0.8821] | Yes |
| `k_M1_pol` | 0.045 | 1.00 | 0.03421 | [0.005087, 0.251] | No |
| `k_M2_pol` | 0.1 | 1.00 | 0.1054 | [0.02493, 0.4209] | Yes |
| `k_MDSC_death` | 0.07 | 0.70 | 0.05846 | [0.01615, 0.2294] | No |
| `k_MDSC_rec` | 3.5e+04 | 0.70 | 3.711e+04 | [9984, 1.48e+05] | No |
| `k_Mac_death` | 0.02 | 0.70 | 0.01834 | [0.005016, 0.06643] | No |
| `k_Mac_rec` | 4.5e+05 | 0.70 | 4.068e+05 | [1.128e+05, 1.697e+06] | No |
| `k_NK_death` | 0.05 | 0.70 | 0.04712 | [0.01342, 0.1619] | Yes |
| `k_NK_kill` | 5.531 | 0.93 | 0.1308 | [0.03129, 0.4829] | Yes |
| `k_NK_rec` | 1e+04 | 1.00 | 9129 | [1442, 6.34e+04] | No |
| `k_NO_sec` | 4.8e-07 | 0.70 | 4.461e-07 | [1.276e-07, 1.548e-06] | Yes |
| `k_O2_demand` | 0.29 | 0.70 | 0.4094 | [0.1154, 1.459] | No |
| `k_P1_deg_ID` | 10 | 1.00 | 10.92 | [1.937, 59.92] | Yes |
| `k_P1_up_apCAF` | 1.44 | 1.00 | 1.529 | [0.2255, 11.36] | No |
| `k_PDL1_HIF` | 2.5e+04 | 0.70 | 2.607e+04 | [7040, 9.7e+04] | No |
| `k_TGFb_Msec` | 2e-11 | 0.70 | 2.06e-11 | [5.387e-12, 7.923e-11] | No |
| `k_TGFb_Tsec` | 1.2e-10 | 0.70 | 1.254e-10 | [3.832e-11, 4.428e-10] | Yes |
| `k_TGFb_sec_myCAF` | 2e-11 | 1.00 | 2.99e-11 | [3.664e-12, 2.617e-10] | No |
| `k_T_activation_per_APC` | 5e-07 | 1.00 | 5.265e-07 | [8.996e-08, 2.887e-06] | Yes |
| `k_Th_Treg` | 0.022 | 0.70 | 0.02042 | [0.004434, 0.0946] | No |
| `k_Th_act` | 10 | 0.70 | 11.98 | [3.199, 45.43] | No |
| `k_Treg` | 0.1 | 1.00 | 0.07318 | [0.01025, 0.4885] | No |
| `k_Treg_act` | 5 | 1.00 | 4.408 | [0.6583, 34.11] | No |
| `k_Treg_death` | 0.1 | 1.20 | 0.2709 | [0.03224, 2.392] | Yes |
| `k_Treg_pro` | 0.05 | 1.20 | 0.04796 | [0.004819, 0.449] | No |
| `k_Treg_pro_tumor` | 0.2 | 0.70 | 0.2415 | [0.05933, 1.001] | No |
| `k_VEGF_HIF` | 0.00033 | 0.70 | 0.0002905 | [7.404e-05, 0.001255] | No |
| `k_XCL1_NK` | 5e-12 | 1.00 | 4.899e-12 | [6.525e-13, 3.905e-11] | No |
| `k_XCL1_deg` | 2 | 0.70 | 1.856 | [0.4764, 7.545] | No |
| `k_apCAF_Treg` | 0.03 | 1.00 | 0.4442 | [0.08684, 2.495] | Yes |
| `k_apCAF_death` | 0.0165 | 0.50 | 0.02436 | [0.00812, 0.06904] | No |
| `k_cell_clear` | 0.1 | 1.00 | 0.03462 | [0.008669, 0.1429] | Yes |
| `k_glc_immune` | 0.02 | 0.70 | 0.01892 | [0.005667, 0.06974] | Yes |
| `k_glc_tumor` | 0.15 | 1.00 | 0.1013 | [0.0187, 0.5807] | Yes |
| `k_iCAF_death` | 0.0165 | 0.50 | 0.01545 | [0.00557, 0.0429] | No |
| `k_iCAF_prolif` | 0.1 | 1.00 | 0.08696 | [0.01375, 0.5747] | No |
| `k_iCAF_to_myCAF` | 0.1 | 1.00 | 0.1132 | [0.01893, 0.6014] | Yes |
| `k_lac_Csec` | 5e-07 | 0.70 | 5.826e-07 | [1.539e-07, 1.985e-06] | No |
| `k_lac_clear` | 12.5 | 0.70 | 13.27 | [4.35, 45.34] | Yes |
| `k_mAPC_death` | 0.3 | 0.70 | 0.2997 | [0.07182, 1.211] | No |
| `k_myCAF_death` | 0.0165 | 0.50 | 0.01844 | [0.007239, 0.04949] | No |
| `k_myCAF_prolif` | 0.15 | 1.00 | 0.1985 | [0.03153, 1.25] | Yes |
| `k_myCAF_to_iCAF` | 0.05 | 0.70 | 0.05179 | [0.01401, 0.1915] | No |
| `k_nCD8_death` | 0.002 | 1.20 | 0.002046 | [0.0001761, 0.02681] | No |
| `k_nTreg_death` | 0.002 | 1.20 | 0.001331 | [0.0001628, 0.0109] | Yes |
| `k_psc_activation_apCAF` | 0.01 | 1.00 | 0.02241 | [0.003882, 0.1235] | Yes |
| `k_psc_activation_iCAF` | 0.2 | 1.00 | 0.1786 | [0.02233, 1.34] | No |
| `k_psc_activation_myCAF` | 0.4 | 1.00 | 0.3336 | [0.04768, 2.202] | No |
| `k_psc_const` | 2e+06 | 1.00 | 3.811e+06 | [5.834e+05, 2.327e+07] | Yes |
| `k_psc_encounter` | 1e+06 | 1.00 | 1.536e+06 | [1.285e+05, 1.651e+07] | No |
| `k_qpsc_death` | 0.0165 | 0.50 | 0.0173 | [0.006089, 0.04783] | No |
| `k_stroma_support` | 1 | 0.70 | 1.028 | [0.3282, 3.366] | Yes |
| `k_vas_Csec` | 0.004 | 0.70 | 0.003437 | [0.0008959, 0.01379] | No |
| `k_vas_Msec` | 1.7e-05 | 0.70 | 1.664e-05 | [4.457e-06, 6.309e-05] | No |
| `k_vas_deg` | 16.6 | 0.50 | 15.99 | [5.455, 47.32] | No |
| `k_vas_myCAF_sec` | 8.5e-06 | 1.00 | 9.588e-06 | [1.216e-06, 8.242e-05] | No |
| `lac_50_M2` | 1.6e+04 | 0.70 | 1.434e+04 | [3119, 5.95e+04] | No |
| `lac_50_Teff` | 2.1e+04 | 0.70 | 2.043e+04 | [4959, 8.871e+04] | No |
| `n_CD8_clones` | 120 | 0.70 | 127.2 | [32.75, 470.9] | No |
| `n_T_expansion_burst` | 800 | 0.70 | 580.6 | [138.6, 2504] | No |
| `pO2_50` | 7 | 0.50 | 7.551 | [2.965, 18.88] | No |
| `p_T_kill_per_contact` | 0.45 | 0.70 | 0.4495 | [0.1128, 1.937] | No |
| `q_CD8_T_in` | 5.8e-05 | 1.20 | 6.921e-05 | [6.05e-06, 0.0007792] | No |
| `q_NK_P_in` | 0.1 | 1.00 | 0.1028 | [0.01928, 0.5616] | Yes |
| `q_Treg_T_in` | 5.8e-05 | 1.20 | 9.107e-05 | [8.549e-06, 0.0009291] | No |
| `q_nCD8_LN_in` | 0.076 | 1.20 | 0.04879 | [0.004587, 0.4299] | No |
| `q_nCD8_P_out` | 5.1 | 1.20 | 4.153 | [0.4816, 37.89] | Yes |
| `q_nTreg_LN_in` | 0.1 | 1.20 | 0.136 | [0.013, 1.406] | No |
| `q_nTreg_P_out` | 5.1 | 1.20 | 6.348 | [0.813, 56.65] | Yes |
| `r_PDL1_HIF` | 3 | 0.50 | 3.063 | [1.251, 7.983] | No |
| `r_PDL1_IFNg` | 6 | 0.70 | 7.239 | [1.727, 25.49] | No |
| `rho_Treg_max` | 1e+07 | 1.00 | 1.668e+07 | [2.663e+06, 1.008e+08] | Yes |
| `v_T_motility` | 10 | 0.50 | 9.467 | [3.85, 22.34] | No |
| `v_T_search_volume` | 1e-05 | 1.00 | 1.055e-05 | [1.417e-06, 7.856e-05] | No |
| `y_Ag_per_cell` | 1.7e-08 | 1.00 | 1.524e-08 | [2.388e-09, 9.158e-08] | Yes |

### sbi_baseline_no_treatment_tier1

| Parameter | Prior Median | Prior Sigma | Post Median | Post CI95 | Contracted? |
|-----------|-------------|-------------|-------------|-----------|-------------|
| `CXCL12_50_Texcl` | 2 | 1.20 | 1.658 | [0.1717, 18.39] | No |
| `N_IL2_CD8` | 11 | 0.50 | 10.2 | [4.071, 28.62] | No |
| `TGFb_50` | 0.07 | 0.70 | 0.07295 | [0.0167, 0.2684] | No |
| `VEGF_norm_50` | 500 | 1.00 | 462.8 | [74.81, 3729] | No |
| `f_IL6_iCAF` | 3 | 0.70 | 3.193 | [0.8068, 11.44] | No |
| `f_stroma_max` | 3 | 0.70 | 3.544 | [0.9084, 11.77] | No |
| `k_C1_death` | 0.003 | 0.70 | 0.002547 | [0.0007414, 0.01001] | No |
| `k_C1_growth` | 0.01 | 0.70 | 0.008136 | [0.002874, 0.02651] | Yes |
| `k_IL2_sec` | 3e-05 | 0.70 | 2.81e-05 | [8.013e-06, 0.0001073] | No |
| `k_K_d` | 0.0004 | 0.70 | 0.0003903 | [9.646e-05, 0.001499] | No |
| `k_K_g` | 0.15 | 1.00 | 0.1363 | [0.02142, 1.013] | No |
| `k_M2_pol` | 0.1 | 1.00 | 0.2014 | [0.05025, 0.6746] | Yes |
| `k_Mac_death` | 0.02 | 0.70 | 0.01645 | [0.004711, 0.05977] | No |
| `k_Mac_rec` | 4.5e+05 | 0.70 | 6.167e+05 | [1.782e+05, 1.569e+06] | Yes |
| `k_TGFb_sec_myCAF` | 2e-11 | 1.00 | 1.843e-11 | [2.659e-12, 1.168e-10] | No |
| `k_T_activation_per_APC` | 5e-07 | 1.00 | 4.037e-07 | [6.108e-08, 2.748e-06] | No |
| `k_Treg_death` | 0.1 | 1.20 | 0.1433 | [0.01015, 0.5558] | Yes |
| `k_Treg_pro_tumor` | 0.2 | 0.70 | 0.1687 | [0.05699, 0.687] | Yes |
| `k_iCAF_to_myCAF` | 0.1 | 1.00 | 0.08537 | [0.0135, 0.5594] | No |
| `k_myCAF_prolif` | 0.15 | 1.00 | 0.1467 | [0.02115, 0.9401] | No |
| `k_myCAF_to_iCAF` | 0.05 | 0.70 | 0.05698 | [0.01297, 0.1757] | No |
| `k_nCD8_death` | 0.002 | 1.20 | 0.002356 | [0.0002079, 0.02555] | No |
| `n_CD8_clones` | 120 | 0.70 | 106.7 | [29.9, 484] | No |
| `n_T_expansion_burst` | 800 | 0.70 | 748.5 | [191.5, 2871] | No |
| `q_CD8_T_in` | 5.8e-05 | 1.20 | 3.84e-05 | [4.287e-06, 0.0005353] | No |
| `q_nCD8_LN_in` | 0.076 | 1.20 | 0.05068 | [0.006316, 0.6808] | No |
| `q_nCD8_P_out` | 5.1 | 1.20 | 3.659 | [0.4397, 35.8] | Yes |
| `rho_Treg_max` | 1e+07 | 1.00 | 9.77e+06 | [1.289e+06, 6.281e+07] | No |

### sbi_baseline_sa97

| Parameter | Prior Median | Prior Sigma | Post Median | Post CI95 | Contracted? |
|-----------|-------------|-------------|-------------|-----------|-------------|
| `CCL2_50` | 0.23 | 0.70 | 0.2041 | [0.03187, 1.236] | No |
| `CD28_CD8X_50` | 200 | 1.00 | 186.1 | [16.99, 2044] | No |
| `CXCL12_50_Texcl` | 2 | 1.20 | 4.759 | [0.4638, 75.11] | No |
| `IL10_50` | 8 | 0.70 | 5.89 | [1.108, 27.4] | No |
| `IL12_50` | 15 | 0.70 | 0.1303 | [0.03257, 0.5669] | No |
| `K_Mac_C` | 2 | 1.00 | 1.761 | [0.2042, 14.63] | No |
| `N0` | 2 | 0.50 | 1.776 | [0.7339, 4.448] | No |
| `N_IL2_CD4` | 8.5 | 0.50 | 9.442 | [4.16, 21.15] | Yes |
| `N_IL2_CD8` | 11 | 0.50 | 9.672 | [3.848, 23.14] | No |
| `N_costim` | 3 | 0.50 | 3.106 | [1.236, 8.128] | No |
| `TGFb_50` | 0.07 | 0.70 | 0.08665 | [0.01653, 0.4235] | No |
| `TGFb_50_APC` | 0.07 | 0.70 | 0.0358 | [0.009798, 0.1347] | No |
| `TGFbase` | 0.016 | 0.70 | 0.01818 | [0.003475, 0.08568] | No |
| `VEGF_50` | 2410 | 0.70 | 2224 | [480.5, 1.216e+04] | No |
| `VEGF_norm_50` | 500 | 1.00 | 7569 | [1734, 3.353e+04] | Yes |
| `f_HIF_glycolysis` | 2 | 0.50 | 1.98 | [0.8307, 5.064] | No |
| `glc_50_C` | 250 | 0.50 | 267.1 | [92.82, 750.2] | No |
| `k_APC_death` | 0.15 | 0.70 | 0.2493 | [0.05773, 1.069] | No |
| `k_APC_mat_cDC1` | 2 | 0.70 | 0.2398 | [0.04938, 1.174] | No |
| `k_APC_mat_cDC2` | 1.5 | 0.70 | 12.23 | [3.211, 57.04] | No |
| `k_APC_mig` | 4 | 0.70 | 7.933 | [1.727, 33.58] | No |
| `k_C1_death` | 0.003 | 0.70 | 0.002698 | [0.0007231, 0.01054] | No |
| `k_C1_growth` | 0.01 | 0.70 | 0.01179 | [0.003395, 0.04249] | No |
| `k_CCL2_deg` | 0.06 | 0.50 | 0.05284 | [0.02322, 0.1241] | Yes |
| `k_CCL2_sec` | 2e-10 | 0.70 | 2.13e-10 | [4.358e-11, 1.017e-09] | No |
| `k_CD4_death` | 0.1 | 0.50 | 0.1397 | [0.05661, 0.3553] | No |
| `k_CD8` | 0.1 | 1.00 | 0.08644 | [0.01482, 0.5328] | Yes |
| `k_CD8_basal_exh` | 0.05 | 1.00 | 0.05765 | [0.007679, 0.3937] | No |
| `k_CD8_death` | 0.1 | 0.50 | 0.1191 | [0.04074, 0.3617] | No |
| `k_CD8_exh_death` | 0.15 | 1.00 | 0.1167 | [0.02273, 0.5105] | Yes |
| `k_CD8_pro` | 1 | 0.50 | 0.8865 | [0.3122, 2.538] | No |
| `k_IL10_sec` | 3e-12 | 0.70 | 3.838e-12 | [7.585e-13, 1.894e-11] | No |
| `k_IL2_cons` | 6e-06 | 0.70 | 5.182e-06 | [1.565e-06, 1.653e-05] | Yes |
| `k_IL2_sec` | 3e-05 | 0.70 | 3.475e-05 | [8.998e-06, 0.0001162] | No |
| `k_K_d` | 0.0004 | 0.70 | 0.0004064 | [0.0001281, 0.001459] | Yes |
| `k_K_g` | 0.15 | 1.00 | 0.1701 | [0.0327, 0.907] | Yes |
| `k_M1_phago` | 0.33 | 0.70 | 0.297 | [0.07328, 1.189] | No |
| `k_M1_pol` | 0.045 | 1.00 | 0.03607 | [0.006256, 0.1915] | Yes |
| `k_M2_pol` | 0.1 | 1.00 | 0.1528 | [0.05483, 0.4001] | Yes |
| `k_MDSC_death` | 0.07 | 0.70 | 0.03142 | [0.01311, 0.07666] | Yes |
| `k_MDSC_rec` | 3.5e+04 | 0.70 | 8.654e+04 | [3.678e+04, 2.272e+05] | Yes |
| `k_Mac_death` | 0.02 | 0.70 | 0.01748 | [0.005109, 0.06192] | Yes |
| `k_Mac_rec` | 4.5e+05 | 0.70 | 4.612e+05 | [1.619e+05, 1.309e+06] | Yes |
| `k_NK_death` | 0.05 | 0.70 | 0.03308 | [0.008, 0.1205] | No |
| `k_NK_kill` | 5.531 | 0.93 | 0.137 | [0.03205, 0.6397] | Yes |
| `k_NK_rec` | 1e+04 | 1.00 | 1.916e+04 | [3389, 1.284e+05] | Yes |
| `k_O2_demand` | 0.29 | 0.70 | 0.551 | [0.2373, 1.255] | Yes |
| `k_TGFb_Msec` | 2e-11 | 0.70 | 2.199e-11 | [5.266e-12, 8.895e-11] | No |
| `k_TGFb_sec_myCAF` | 2e-11 | 1.00 | 2.626e-11 | [2.427e-12, 2.81e-10] | No |
| `k_T_activation_per_APC` | 5e-07 | 1.00 | 4.969e-07 | [6.778e-08, 3.183e-06] | No |
| `k_Th_act` | 10 | 0.70 | 10.83 | [2.458, 53.96] | No |
| `k_Treg` | 0.1 | 1.00 | 0.1229 | [0.01576, 0.8952] | No |
| `k_Treg_act` | 5 | 1.00 | 3.308 | [0.3655, 25.17] | No |
| `k_Treg_death` | 0.1 | 1.20 | 0.07925 | [0.009147, 0.7195] | Yes |
| `k_apCAF_Treg` | 0.03 | 1.00 | 0.1729 | [0.03412, 0.8517] | Yes |
| `k_apCAF_death` | 0.0165 | 0.50 | 0.02679 | [0.009241, 0.08145] | No |
| `k_cell_clear` | 0.1 | 1.00 | 0.02639 | [0.006621, 0.09238] | Yes |
| `k_glc_immune` | 0.02 | 0.70 | 0.00708 | [0.002374, 0.02323] | Yes |
| `k_glc_tumor` | 0.15 | 1.00 | 0.05754 | [0.01627, 0.2208] | Yes |
| `k_iCAF_death` | 0.0165 | 0.50 | 0.01685 | [0.005154, 0.052] | No |
| `k_iCAF_prolif` | 0.1 | 1.00 | 0.07945 | [0.01155, 0.6255] | No |
| `k_iCAF_to_myCAF` | 0.1 | 1.00 | 0.03714 | [0.006829, 0.2561] | Yes |
| `k_lac_Csec` | 5e-07 | 0.70 | 2.557e-07 | [8.334e-08, 7.526e-07] | Yes |
| `k_lac_clear` | 12.5 | 0.70 | 5.234 | [1.533, 22.89] | No |
| `k_mAPC_death` | 0.3 | 0.70 | 0.513 | [0.09592, 2.888] | No |
| `k_myCAF_death` | 0.0165 | 0.50 | 0.01678 | [0.00515, 0.05688] | No |
| `k_myCAF_prolif` | 0.15 | 1.00 | 0.1095 | [0.01806, 0.7758] | No |
| `k_myCAF_to_iCAF` | 0.05 | 0.70 | 0.09104 | [0.01031, 0.6731] | No |
| `k_nCD8_death` | 0.002 | 1.20 | 0.001798 | [0.0001695, 0.02408] | No |
| `k_nTreg_death` | 0.002 | 1.20 | 0.00164 | [0.0002316, 0.01407] | Yes |
| `k_psc_activation_apCAF` | 0.01 | 1.00 | 0.01884 | [0.007098, 0.04887] | Yes |
| `k_psc_activation_iCAF` | 0.2 | 1.00 | 0.3413 | [0.05242, 2.183] | No |
| `k_psc_activation_myCAF` | 0.4 | 1.00 | 0.3608 | [0.03945, 3.157] | No |
| `k_psc_const` | 2e+06 | 1.00 | 7.35e+06 | [9.878e+05, 5.472e+07] | No |
| `k_psc_encounter` | 1e+06 | 1.00 | 1.977e+06 | [3.98e+05, 1.023e+07] | Yes |
| `k_stroma_support` | 1 | 0.70 | 0.9791 | [0.254, 4.073] | No |
| `k_vas_Csec` | 0.004 | 0.70 | 0.003968 | [0.001864, 0.008764] | Yes |
| `k_vas_deg` | 16.6 | 0.50 | 18.84 | [7.812, 43.58] | Yes |
| `n_CD8_clones` | 120 | 0.70 | 116.3 | [27.41, 445.3] | No |
| `n_T_expansion_burst` | 800 | 0.70 | 690.6 | [115.2, 3630] | No |
| `pO2_50` | 7 | 0.50 | 5.54 | [4.091, 7.55] | Yes |
| `q_CD8_T_in` | 5.8e-05 | 1.20 | 3.044e-05 | [1.961e-06, 0.0003788] | No |
| `q_Treg_T_in` | 5.8e-05 | 1.20 | 9.559e-05 | [5.415e-06, 0.001562] | No |
| `q_nCD8_LN_in` | 0.076 | 1.20 | 0.05856 | [0.004936, 0.4948] | No |
| `q_nCD8_P_out` | 5.1 | 1.20 | 5.096 | [0.5551, 37.5] | Yes |
| `q_nTreg_LN_in` | 0.1 | 1.20 | 0.09768 | [0.008102, 0.9547] | No |
| `q_nTreg_P_out` | 5.1 | 1.20 | 7.056 | [0.6015, 74.95] | No |

### sbi_baseline_tier1

| Parameter | Prior Median | Prior Sigma | Post Median | Post CI95 | Contracted? |
|-----------|-------------|-------------|-------------|-----------|-------------|
| `CXCL12_50_Texcl` | 2 | 1.20 | 1.834 | [0.177, 19.75] | No |
| `N_IL2_CD8` | 11 | 0.50 | 10.36 | [4.178, 27.39] | No |
| `TGFb_50` | 0.07 | 0.70 | 0.0694 | [0.02016, 0.2954] | No |
| `VEGF_norm_50` | 500 | 1.00 | 492.3 | [67.51, 3641] | No |
| `f_IL6_iCAF` | 3 | 0.70 | 2.923 | [0.7927, 10.74] | No |
| `f_stroma_max` | 3 | 0.70 | 2.947 | [0.9075, 9.951] | Yes |
| `k_C1_death` | 0.003 | 0.70 | 0.002687 | [0.0008527, 0.009943] | Yes |
| `k_C1_growth` | 0.01 | 0.70 | 0.009201 | [0.002737, 0.03207] | Yes |
| `k_IL2_sec` | 3e-05 | 0.70 | 2.953e-05 | [7.647e-06, 0.0001069] | No |
| `k_K_d` | 0.0004 | 0.70 | 0.0003546 | [8.868e-05, 0.001432] | No |
| `k_K_g` | 0.15 | 1.00 | 0.1459 | [0.02085, 0.9605] | No |
| `k_M2_pol` | 0.1 | 1.00 | 0.1122 | [0.03739, 0.438] | Yes |
| `k_Mac_death` | 0.02 | 0.70 | 0.01983 | [0.005138, 0.07314] | No |
| `k_Mac_rec` | 4.5e+05 | 0.70 | 4.373e+05 | [1.284e+05, 1.315e+06] | Yes |
| `k_TGFb_sec_myCAF` | 2e-11 | 1.00 | 2.237e-11 | [2.567e-12, 1.276e-10] | No |
| `k_T_activation_per_APC` | 5e-07 | 1.00 | 4.495e-07 | [5.917e-08, 2.627e-06] | No |
| `k_Treg_death` | 0.1 | 1.20 | 0.2567 | [0.01373, 1.28] | No |
| `k_Treg_pro_tumor` | 0.2 | 0.70 | 0.2386 | [0.06715, 0.9493] | No |
| `k_iCAF_to_myCAF` | 0.1 | 1.00 | 0.1122 | [0.01687, 0.7263] | No |
| `k_myCAF_prolif` | 0.15 | 1.00 | 0.1322 | [0.02555, 0.7456] | Yes |
| `k_myCAF_to_iCAF` | 0.05 | 0.70 | 0.05325 | [0.0142, 0.1933] | No |
| `k_nCD8_death` | 0.002 | 1.20 | 0.002172 | [0.0001973, 0.02249] | No |
| `n_CD8_clones` | 120 | 0.70 | 109.7 | [30.69, 519.7] | No |
| `n_T_expansion_burst` | 800 | 0.70 | 842.3 | [210.6, 3054] | No |
| `q_CD8_T_in` | 5.8e-05 | 1.20 | 4.901e-05 | [4.991e-06, 0.0006124] | No |
| `q_nCD8_LN_in` | 0.076 | 1.20 | 0.0611 | [0.006396, 0.7] | No |
| `q_nCD8_P_out` | 5.1 | 1.20 | 3.625 | [0.4364, 39.81] | No |
| `rho_Treg_max` | 1e+07 | 1.00 | 1.281e+07 | [2.599e+06, 1.19e+08] | No |

### sbi_gvax_neoadjuvant_zheng2022_tier1

| Parameter | Prior Median | Prior Sigma | Post Median | Post CI95 | Contracted? |
|-----------|-------------|-------------|-------------|-----------|-------------|
| `CXCL12_50_Texcl` | 2 | 1.20 | 2.14 | [0.1593, 24.41] | No |
| `N_IL2_CD8` | 11 | 0.50 | 11.6 | [4.089, 30.44] | No |
| `TGFb_50` | 0.07 | 0.70 | 0.07077 | [0.01648, 0.287] | No |
| `VEGF_norm_50` | 500 | 1.00 | 516.3 | [66.57, 4042] | No |
| `f_IL6_iCAF` | 3 | 0.70 | 3.077 | [0.7338, 12.37] | No |
| `f_stroma_max` | 3 | 0.70 | 3.128 | [0.804, 11.78] | No |
| `k_C1_death` | 0.003 | 0.70 | 0.002726 | [0.0007046, 0.01146] | No |
| `k_C1_growth` | 0.01 | 0.70 | 0.01198 | [0.003183, 0.04185] | No |
| `k_IL2_sec` | 3e-05 | 0.70 | 2.914e-05 | [7.075e-06, 0.0001125] | No |
| `k_K_d` | 0.0004 | 0.70 | 0.0003596 | [8.571e-05, 0.001575] | No |
| `k_K_g` | 0.15 | 1.00 | 0.1476 | [0.02762, 0.9977] | Yes |
| `k_M2_pol` | 0.1 | 1.00 | 0.1016 | [0.01357, 0.7232] | No |
| `k_Mac_death` | 0.02 | 0.70 | 0.01911 | [0.004802, 0.08542] | No |
| `k_Mac_rec` | 4.5e+05 | 0.70 | 4.156e+05 | [1.065e+05, 1.66e+06] | No |
| `k_TGFb_sec_myCAF` | 2e-11 | 1.00 | 1.935e-11 | [2.572e-12, 1.27e-10] | No |
| `k_T_activation_per_APC` | 5e-07 | 1.00 | 5.3e-07 | [7.1e-08, 3.673e-06] | No |
| `k_Treg_death` | 0.1 | 1.20 | 0.09672 | [0.007242, 1.056] | No |
| `k_Treg_pro_tumor` | 0.2 | 0.70 | 0.2746 | [0.07431, 1.158] | No |
| `k_iCAF_to_myCAF` | 0.1 | 1.00 | 0.101 | [0.01218, 0.7639] | No |
| `k_myCAF_prolif` | 0.15 | 1.00 | 0.1508 | [0.01823, 1.121] | No |
| `k_myCAF_to_iCAF` | 0.05 | 0.70 | 0.05115 | [0.01152, 0.1984] | No |
| `k_nCD8_death` | 0.002 | 1.20 | 0.002019 | [0.0001668, 0.02077] | No |
| `n_CD8_clones` | 120 | 0.70 | 119 | [29.14, 588.7] | No |
| `n_T_expansion_burst` | 800 | 0.70 | 778.2 | [204.1, 2740] | No |
| `q_CD8_T_in` | 5.8e-05 | 1.20 | 5.786e-05 | [5.06e-06, 0.000754] | No |
| `q_nCD8_LN_in` | 0.076 | 1.20 | 0.08922 | [0.008233, 0.9427] | No |
| `q_nCD8_P_out` | 5.1 | 1.20 | 5.139 | [0.6103, 48.77] | Yes |
| `rho_Treg_max` | 1e+07 | 1.00 | 2.115e+07 | [2.901e+06, 1.464e+08] | No |

### sbi_multi_tier1

| Parameter | Prior Median | Prior Sigma | Post Median | Post CI95 | Contracted? |
|-----------|-------------|-------------|-------------|-----------|-------------|
| `CXCL12_50_Texcl` | 2 | 1.20 | 1.817 | [0.1955, 22.32] | No |
| `N_IL2_CD8` | 11 | 0.50 | 11.04 | [3.928, 30.52] | No |
| `TGFb_50` | 0.07 | 0.70 | 0.06984 | [0.01623, 0.2746] | No |
| `VEGF_norm_50` | 500 | 1.00 | 516.1 | [74.83, 3500] | No |
| `f_IL6_iCAF` | 3 | 0.70 | 3 | [0.759, 12.24] | No |
| `f_stroma_max` | 3 | 0.70 | 3.396 | [0.8667, 12.02] | No |
| `k_C1_death` | 0.003 | 0.70 | 0.002634 | [0.0007104, 0.01017] | No |
| `k_C1_growth` | 0.01 | 0.70 | 0.01104 | [0.003116, 0.03959] | No |
| `k_IL2_sec` | 3e-05 | 0.70 | 3.011e-05 | [8.136e-06, 0.0001218] | No |
| `k_K_d` | 0.0004 | 0.70 | 0.0003555 | [8.891e-05, 0.001562] | No |
| `k_K_g` | 0.15 | 1.00 | 0.1811 | [0.02605, 1.24] | No |
| `k_M2_pol` | 0.1 | 1.00 | 0.1369 | [0.02474, 0.6255] | Yes |
| `k_Mac_death` | 0.02 | 0.70 | 0.02106 | [0.005509, 0.07688] | No |
| `k_Mac_rec` | 4.5e+05 | 0.70 | 4.508e+05 | [1.041e+05, 1.471e+06] | No |
| `k_TGFb_sec_myCAF` | 2e-11 | 1.00 | 1.892e-11 | [2.581e-12, 1.306e-10] | No |
| `k_T_activation_per_APC` | 5e-07 | 1.00 | 4.161e-07 | [6.635e-08, 2.943e-06] | No |
| `k_Treg_death` | 0.1 | 1.20 | 0.1091 | [0.009817, 0.7749] | Yes |
| `k_Treg_pro_tumor` | 0.2 | 0.70 | 0.1889 | [0.05411, 0.8117] | No |
| `k_iCAF_to_myCAF` | 0.1 | 1.00 | 0.106 | [0.01432, 0.68] | No |
| `k_myCAF_prolif` | 0.15 | 1.00 | 0.1504 | [0.02138, 1.026] | No |
| `k_myCAF_to_iCAF` | 0.05 | 0.70 | 0.04762 | [0.01236, 0.1755] | No |
| `k_nCD8_death` | 0.002 | 1.20 | 0.002137 | [0.0001796, 0.02125] | No |
| `n_CD8_clones` | 120 | 0.70 | 112.5 | [28.97, 533.7] | No |
| `n_T_expansion_burst` | 800 | 0.70 | 792.6 | [198.4, 3220] | No |
| `q_CD8_T_in` | 5.8e-05 | 1.20 | 5.123e-05 | [5.208e-06, 0.0006531] | No |
| `q_nCD8_LN_in` | 0.076 | 1.20 | 0.06279 | [0.007544, 0.631] | Yes |
| `q_nCD8_P_out` | 5.1 | 1.20 | 4.419 | [0.4624, 41.27] | No |
| `rho_Treg_max` | 1e+07 | 1.00 | 1.014e+07 | [1.372e+06, 6.42e+07] | No |
