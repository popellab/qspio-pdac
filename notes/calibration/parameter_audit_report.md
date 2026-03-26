# Parameter Coverage Audit

**Coverage: [=====---------------] 56/217 (26%)**

Data available: Stage 0 (targets + PRCC) | Stage 1 (submodel posteriors) | Stage 1b (single vs joint) | Stage 2 (6 SBI runs)

### Action Items

**Next parameters to extract** (highest priority score):

1. `k_Treg_death` — death, sigma=1.20 (prior), PRCC #2
2. `q_nCD8_LN_in` — trafficking, sigma=1.20 (prior), PRCC #8
3. `q_nCD8_P_out` — trafficking, sigma=1.20 (prior), PRCC #11
4. `k_K_g` — rate, sigma=1.00 (prior), PRCC #1
5. `rho_Treg_max` — fraction, sigma=1.00 (prior), PRCC #10

**Inter-target tension** (2 params with >3x disagreement):

- `k_M2_pol` — review targets for conflicting data
- `k_myCAF_prolif` — review targets for conflicting data

**Prior-data conflict** (10 params with z-score > 2):

- `k_CCL5_sec_iCAF` (z=8.1) — consider updating prior
- `IFNg_50_CXCL9` (z=6.6) — consider updating prior
- `k_vas_myCAF_sec` (z=5.1) — consider updating prior
- `k_IL6_deg` (z=4.7) — consider updating prior
- `k_IL6_sec_iCAF` (z=4.0) — consider updating prior
- `k_TGFb_sec_myCAF` (z=4.0) — consider updating prior
- `k_IL1_sec` (z=3.8) — consider updating prior
- `n_CD8_clones` (z=3.0) — consider updating prior
- `rho_Th_max` (z=2.7) — consider updating prior
- `n_Texh` (z=2.0) — consider updating prior

---

## Stage 0: Parameter Coverage

### Covered Parameters (56)

| Parameter | Type | Sigma | Targets | Group | PRCC |
|-----------|------|-------|---------|-------|------|
| `APC0_cDC1_T` | rate | 0.70 | 1 |  | #34 |
| `CXCL12_50_Texcl` | EC50 | 1.20 | 1 |  | #26 |
| `CXCL9_50_Trec` | EC50 | 0.70 | 1 |  | #129 |
| `EC50_GMCSF` | EC50 | 1.10 | 1 |  | #189 |
| `E_50_Texh` | EC50 | 0.70 | 2 |  |  |
| `E_50_fib` | EC50 | 0.70 | 1 |  |  |
| `E_ref` | biophysical | 0.50 | 2 |  |  |
| `IFNg_50_CXCL9` | EC50 | 0.70 | 1 |  | #130 |
| `IL1_50` | EC50 | 1.00 | 3 |  |  |
| `IL2_50` | EC50 | 0.50 | 1 |  | #142 |
| `IL6_50_M2` | EC50 | 0.70 | 1 | IL6_EC50s | #126 |
| `N_IL2_CD8` | count | 0.50 | 1 |  | #21 |
| `TGFb_50_APC` | EC50 | 0.70 | 1 | TGFb_EC50_immune | #46 |
| `TGFb_50_CAF_act` | EC50 | 0.70 | 4 | TGFb_EC50_fibroblast |  |
| `TGFb_50_IL1R1` | EC50 | 0.70 | 1 | TGFb_EC50_fibroblast |  |
| `d_crit_T` | biophysical | 0.50 | 1 |  |  |
| `d_pore_ref` | biophysical | 0.50 | 1 |  |  |
| `f_col_basal` | fraction | 0.50 | 2 |  |  |
| `f_stroma_max` | fraction | 0.70 | 1 |  | #7 |
| `k_APC_mature_ID` | rate | 0.85 | 1 |  | #153 |
| `k_C1_growth` | rate | 0.70 | 2 |  | #4 |
| `k_CCL5_sec_iCAF` | secretion | 0.70 | 1 |  | #131 |
| `k_CXCL12_deg` | degradation | 0.50 | 2 |  |  |
| `k_CXCL12_sec_iCAF` | secretion | 1.20 | 2 | CXCL12_secretion_rates | #57 |
| `k_IFNg_Tsec` | secretion | 0.70 | 1 |  | #118 |
| `k_IL1_deg` | degradation | 0.50 | 1 |  |  |
| `k_IL1_sec` | secretion | 1.00 | 1 |  |  |
| `k_IL2_deg` | degradation | 0.77 | 1 |  | #165 |
| `k_IL6_deg` | degradation | 0.50 | 1 |  |  |
| `k_IL6_sec_iCAF` | secretion | 0.70 | 1 |  | #63 |
| `k_M1_pol` | polarization | 1.00 | 3 |  | #47 |
| `k_M2_pol` | polarization | 1.00 | 3 |  | #22 |
| `k_MDSC_death` | death | 0.70 | 1 |  | #81 |
| `k_MDSC_rec` | trafficking | 0.70 | 1 |  | #78 |
| `k_Mac_death` | death | 0.70 | 3 |  | #19 |
| `k_Mac_rec` | trafficking | 0.70 | 3 |  | #20 |
| `k_NK_kill` | killing | 0.93 | 1 |  | #112 |
| `k_TGFb_sec_myCAF` | secretion | 1.00 | 1 |  | #17 |
| `k_col_deg` | degradation | 1.20 | 1 |  |  |
| `k_col_myCAF_sec` | secretion | 1.20 | 1 |  |  |
| `k_iCAF_prolif` | proliferation | 1.00 | 2 | CAF_prolif_rates | #53 |
| `k_iCAF_to_myCAF` | rate | 1.00 | 1 |  | #5 |
| `k_myCAF_death` | death | 0.50 | 1 | CAF_death_rates | #51 |
| `k_myCAF_prolif` | proliferation | 1.00 | 5 | CAF_prolif_rates | #14 |
| `k_myCAF_to_iCAF` | rate | 0.70 | 1 |  | #13 |
| `k_psc_activation_myCAF` | activation | 1.00 | 3 |  | #64 |
| `k_vas_myCAF_sec` | secretion | 1.00 | 1 |  | #134 |
| `n_CD8_clones` | count | 0.70 | 1 |  | #24 |
| `n_IL1` | count | 0.70 | 2 |  |  |
| `n_Texh` | count | 0.70 | 2 |  |  |
| `n_fib` | count | 0.70 | 1 |  |  |
| `n_pore` | count | 0.50 | 1 |  |  |
| `n_stiff` | count | 0.50 | 1 |  |  |
| `phi_col_ref` | biophysical | 0.50 | 2 |  |  |
| `q_CD8_T_in` | trafficking | 1.20 | 1 |  | #9 |
| `rho_Th_max` | fraction | 0.31 | 1 |  |  |

### Unconstrained Priority List (161 parameters)

> Score = sigma x PRCC sensitivity x coverage penalty x group discount

| # | Parameter | Type | Sigma | PRCC | Group | Score |
|--:|-----------|------|------:|-----:|-------|------:|
| 1 | `k_Treg_death` | death | 1.20 | #2 |  | 1.19 |
| 2 | `q_nCD8_LN_in` | trafficking | 1.20 | #8 |  | 1.16 |
| 3 | `q_nCD8_P_out` | trafficking | 1.20 | #11 |  | 1.14 |
| 4 | `k_K_g` | rate | 1.00 | #1 |  | 1.00 |
| 5 | `rho_Treg_max` | fraction | 1.00 | #10 |  | 0.95 |
| 6 | `VEGF_norm_50` | EC50 | 1.00 | #12 |  | 0.94 |
| 7 | `k_T_activation_per_APC` | activation | 1.00 | #18 |  | 0.91 |
| 8 | `k_glc_tumor` | rate | 1.00 | #31 |  | 0.85 |
| 9 | `q_Treg_T_in` | trafficking | 1.20 | #61 |  | 0.83 |
| 10 | `k_cell_clear` | degradation | 1.00 | #39 |  | 0.80 |
| 11 | `q_nTreg_P_out` | trafficking | 1.20 | #72 |  | 0.76 |
| 12 | `k_psc_activation_apCAF` | activation | 1.00 | #49 |  | 0.75 |
| 13 | `k_psc_const` | rate | 1.00 | #50 |  | 0.75 |
| 14 | `k_nCD8_death` | death | 1.20 | #29 | naive_T_death_rates | 0.72 |
| 15 | `q_nTreg_LN_in` | trafficking | 1.20 | #82 |  | 0.70 |
| 16 | `k_psc_encounter` | rate | 1.00 | #60 |  | 0.70 |
| 17 | `k_Treg_pro_tumor` | proliferation | 0.70 | #15 |  | 0.65 |
| 18 | `k_K_d` | rate | 0.70 | #16 |  | 0.65 |
| 19 | `k_C1_death` | death | 0.70 | #23 |  | 0.62 |
| 20 | `k_apCAF_Treg` | rate | 1.00 | #76 |  | 0.61 |
| 21 | `k_CXCL12_sec_cancer` | secretion | 1.20 | #54 | CXCL12_secretion_rates | 0.61 |
| 22 | `k_CD8_exh_death` | death | 1.00 | #77 |  | 0.61 |
| 23 | `n_T_expansion_burst` | count | 0.70 | #27 |  | 0.61 |
| 24 | `K_apCAF_Treg` | rate | 1.20 | #97 |  | 0.61 |
| 25 | `k_IL2_sec` | secretion | 0.70 | #28 |  | 0.60 |
| 26 | `k_CD8_basal_exh` | exhaustion | 1.00 | #79 |  | 0.60 |
| 27 | `f_IL6_iCAF` | fraction | 0.70 | #30 |  | 0.60 |
| 28 | `k_Treg_act` | activation | 1.00 | #80 |  | 0.59 |
| 29 | `k_IL2_cons` | rate | 0.70 | #32 |  | 0.59 |
| 30 | `k_mAPC_death` | death | 0.70 | #33 |  | 0.58 |
| | *...131 more* | | | | | |

Unconstrained by type: **rate** 54 | **EC50** 31 | **secretion** 16 | **death** 13 | **trafficking** 11 | **degradation** 10 | **fraction** 7 | **proliferation** 6 | **activation** 5 | **count** 5 | **exhaustion** 1 | **killing** 1 | **biophysical** 1

### Easy Extraction Candidates

EC50s use `direct_fit` (Hill curve). Secretion rates use `batch_accumulation` (ELISA data).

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
| `glc_50_C` | EC50 | 0.50 | #48 | micromolarity |
| `k_TGFb_Msec` | secretion | 0.70 | #100 | nanomole/cell/day |
| `k_CCL2_sec` | secretion | 0.70 | #107 | nanomole/cell/day |
| `IL6_50_iCAF` | EC50 | 0.70 | #75 | nanomolarity |
| `lac_50_Teff` | EC50 | 0.70 | #111 | micromolarity |

### Parameter Group Coverage

| Group | Coverage | Covered | Uncovered |
|-------|----------|---------|-----------|
| CAF_death_rates | 1/4 | `k_myCAF_death` | `k_qpsc_death`, `k_iCAF_death`, `k_apCAF_death` |
| CAF_prolif_rates | 2/3 | `k_myCAF_prolif`, `k_iCAF_prolif` | `k_apCAF_prolif` |
| CXCL12_secretion_rates | 1/2 | `k_CXCL12_sec_iCAF` | `k_CXCL12_sec_cancer` |
| IL6_EC50s | 1/3 | `IL6_50_M2` | `IL6_50_MDSC`, `IL6_50_iCAF` |
| TGFb_EC50_fibroblast | 2/3 | `TGFb_50_CAF_act`, `TGFb_50_IL1R1` | `TGFb_50_col_sec` |
| TGFb_EC50_immune | 1/4 | `TGFb_50_APC` | `TGFb_50`, `TGFb_50_Teff`, `TGFb_50_NK` |
| naive_T_death_rates | 0/2 | --- | `k_nCD8_death`, `k_nTreg_death` |

---

## Stage 1: Submodel Posteriors

*22 targets, 23 parameters, 2026-03-18*

| Parameter | Prior Sigma | Post Sigma | Median | CV | Contraction |
|-----------|:----------:|:---------:|-------:|---:|:-----------:|
| `n_CD8_clones` | 0.70 | 0.25 | 14.14 | 0.26 | **64%** |
| `k_col_deg` | 1.20 | 0.54 | 0.003985 | 0.58 | **55%** |
| `E_ref` | 0.50 | 0.25 | 1.001 | 0.26 | 49% |
| `k_col_myCAF_sec` | 1.20 | 0.64 | 0 | 0.72 | 46% |
| `k_myCAF_prolif` | 1.00 | 0.61 | 0.2366 | 0.67 | 39% |
| `k_C1_growth` | 0.70 | 0.46 | 0.008033 | 0.48 | 35% |
| `d_pore_ref` | 0.50 | 0.33 | 4.042 | 0.34 | 35% |
| `rho_Th_max` | 0.31 | 0.22 | 1.156e+07 | 0.22 | 30% |
| `EC50_GMCSF` | 1.10 | 0.78 | 0.002928 | 0.91 | 30% |
| `k_IL2_deg` | 0.77 | 0.54 | 0.09115 | 0.59 | 29% |
| `k_NK_kill` | 0.93 | 0.66 | 5.559 | 0.74 | 29% |
| `APC0_cDC1_T` | 0.70 | 0.50 | 4.999e+05 | 0.53 | 28% |
| `k_TGFb_sec_myCAF` | 1.00 | 0.72 | 0 | 0.83 | 28% |
| `f_col_basal` | 0.50 | 0.38 | 0.6005 | 0.39 | 25% |
| `f_stroma_max` | 0.70 | 0.57 | 2.391 | 0.63 | ~18%~ |
| `TGFb_50_APC` | 0.70 | 0.60 | 0.03289 | 0.66 | ~14%~ |
| `n_stiff` | 0.50 | 0.47 | 1.537 | 0.50 | ~5%~ |
| `k_APC_mature_ID` | 0.85 | 0.83 | 2.811 | 1.00 | ~2%~ |
| `k_myCAF_death` | 0.50 | 0.50 | 0.01758 | 0.53 | ~0%~ |
| `d_crit_T` | 0.50 | --- | 3.959 | 0.10 | --- |
| `k_psc_activation_myCAF` | 1.00 | --- | 0.06185 | 1.12 | --- |
| `n_pore` | 0.50 | --- | 8.289 | 0.11 | --- |
| `phi_col_ref` | 0.50 | --- | 0.1374 | 0.27 | --- |

> **5 parameters with weak contraction (<20%):** `f_stroma_max`, `TGFb_50_APC`, `n_stiff`, `k_APC_mature_ID`, `k_myCAF_death`

---

## Stage 1b: Inference Comparison

*49 targets, 69 parameters, 2026-03-26 (72 divergences)*

### Inter-target Tension

These parameters get different estimates from different targets (>3x spread).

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

### Prior-Data Conflict (z-score > 2)

The data strongly disagrees with the CSV prior. Consider updating the prior.

| Parameter | z-score | Contraction | Joint Median |
|-----------|:------:|:-----------:|------------:|
| `k_CCL5_sec_iCAF` | 8.1 | 85% | 2.835e-10 |
| `IFNg_50_CXCL9` | 6.6 | 65% | 0.0005056 |
| `k_vas_myCAF_sec` | 5.1 | 75% | 0.001385 |
| `k_IL6_deg` | 4.7 | 30% | 0.9648 |
| `k_IL6_sec_iCAF` | 4.0 | 36% | 6.682e-10 |
| `k_TGFb_sec_myCAF` | 4.0 | 48% | 1.063e-09 |
| `k_IL1_sec` | 3.8 | 72% | 4.626e-11 |
| `n_CD8_clones` | 3.0 | 88% | 14.53 |
| `rho_Th_max` | 2.7 | 53% | 1.163e+07 |
| `n_Texh` | 2.0 | 72% | 0.2403 |

### Weak Contraction (data barely moved the prior)

> `E_50_Texh`, `E_50_fib`, `IL1_50`, `IL6_50_M2`, `IL6_50_MDSC`, `IL6_50_iCAF`, `TGFb_50`, `TGFb_50_APC`, `TGFb_50_CAF_act`, `TGFb_50_IL1R1`, `TGFb_50_NK`, `TGFb_50_Teff`, `TGFb_50_col_sec`, `f_stroma_max`, `k_APC_mature_ID`, `k_CXCL12_deg`, `k_IL1_deg`, `k_M1_pol`, `k_MDSC_death`, `k_MDSC_rec`, `k_apCAF_death`, `k_iCAF_death`, `k_iCAF_to_myCAF`, `k_myCAF_death`, `k_myCAF_to_iCAF`, `k_nCD8_death`, `k_nTreg_death`, `k_psc_activation_myCAF`, `k_qpsc_death`, `n_IL1`, `n_stiff`

### MCMC Warnings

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

---

## Stage 2: SBI Posteriors

### sbi_baseline_allparams

| Parameter | Prior | Post Median | CI95 | Contracted? |
|-----------|------:|----------:|------|:-----------:|
| `APC0_cDC1_LN` | 2.4e+05 | 2.158e+05 | [4.78e+04, 9.69e+05] | No |
| `APC0_cDC1_T` | 5.4e+05 | 6.635e+05 | [2.08e+05, 2.16e+06] | Yes |
| `APC0_cDC2_LN` | 9.6e+05 | 1.014e+06 | [2.55e+05, 3.71e+06] | No |
| `APC0_cDC2_T` | 2.16e+06 | 2.038e+06 | [4.28e+05, 8.87e+06] | No |
| `ArgI_50_Teff` | 0.42 | 0.4177 | [0.0766, 2.15] | No |
| `ArgI_50_Treg` | 0.36 | 0.2904 | [0.0509, 1.72] | Yes |
| `C1_PDL1_base` | 1.2e+05 | 1.326e+05 | [1.8e+04, 9.45e+05] | No |
| `CCL2_50` | 0.23 | 0.2108 | [0.0527, 0.894] | No |
| `CCL5_50_Treg` | 0.15 | 0.1372 | [0.0344, 0.553] | No |
| `CD28_CD8X_50` | 200 | 228.5 | [30.5, 1.67e+03] | No |
| `CXCL12_50_Texcl` | 2 | 1.847 | [0.28, 12.9] | Yes |
| `CXCL9_50_Trec` | 1 | 0.91 | [0.201, 3.68] | No |
| `Cy_50_Treg` | 50 | 48.99 | [13.3, 173] | No |
| `DAMP_50` | 1e+04 | 1e+04 | [1.54e+03, 7.03e+04] | No |
| `EC50_GMCSF` | 0.00294 | 0.5741 | [0.0972, 3.39] | Yes |
| `EC50_P1_mature` | 10 | 11.14 | [1.97, 64] | Yes |
| `IFNg_50` | 2.9 | 3.367 | [0.828, 13.7] | No |
| `IFNg_50_CXCL9` | 0.05 | 0.04506 | [0.0108, 0.214] | No |
| `IL10_50` | 8 | 7.409 | [1.79, 28.5] | No |
| `IL10_50_NK` | 0.01 | 0.008516 | [0.000951, 0.062] | No |
| `IL12_50` | 15 | 16.38 | [4.91, 56.2] | Yes |
| `IL12_50_NK` | 0.05 | 0.05435 | [0.0156, 0.177] | Yes |
| `IL2_50` | 0.32 | 0.3498 | [0.119, 1.02] | No |
| `IL2_50_Treg` | 0.32 | 0.3345 | [0.124, 0.987] | No |
| `IL6_50_M2` | 0.2 | 0.1996 | [0.0559, 0.759] | No |
| `IL6_50_MDSC` | 0.06 | 0.06058 | [0.0176, 0.18] | Yes |
| `IL6_50_iCAF` | 0.1 | 0.1099 | [0.027, 0.414] | No |
| `K0` | 1.03e+04 | 1.087e+04 | [2.75e+03, 4.44e+04] | No |
| `K_C_exh` | 1e+06 | 9.304e+05 | [9.77e+04, 8.88e+06] | No |
| `K_Mac_C` | 2 | 1.885 | [0.242, 15.8] | No |
| `K_NK_C` | 2 | 2.193 | [0.267, 18.9] | No |
| `K_apCAF_Treg` | 1e+07 | 8.772e+05 | [6.11e+04, 1.23e+07] | No |
| `K_mig` | 1e+05 | 1.01e+05 | [8.62e+03, 1.14e+06] | No |
| `Kc_rec` | 2.02e+07 | 1.48e+07 | [2e+06, 1.18e+08] | No |
| `N0` | 2 | 2.132 | [0.701, 6.17] | No |
| `NK_P_steady` | 2e+08 | 2.054e+08 | [4.61e+07, 9.17e+08] | No |
| `NO_50_Teff` | 1.5 | 1.662 | [0.433, 6.66] | No |
| `N_IL2_CD4` | 8.5 | 11.08 | [5.07, 23.9] | Yes |
| `N_IL2_CD8` | 11 | 9.099 | [3.61, 23.6] | No |
| `N_costim` | 3 | 2.812 | [1.14, 7.19] | No |
| `P1_50_apCAF` | 1e-09 | 8.515e-13 | [6.66e-14, 1.14e-11] | No |
| `Q_nCD8_thym` | 3e+06 | 2.868e+06 | [4.39e+05, 2.38e+07] | No |
| `Q_nTreg_thym` | 1e+06 | 1.037e+06 | [1.55e+05, 7.39e+06] | No |
| `R50_Treg` | 0.31 | 0.3173 | [0.0331, 3.2] | No |
| `TGFb_50` | 0.07 | 0.06093 | [0.0186, 0.19] | Yes |
| `TGFb_50_APC` | 0.07 | 0.07216 | [0.0188, 0.291] | No |
| `TGFb_50_NK` | 0.1 | 0.1099 | [0.0252, 0.438] | No |
| `TGFb_50_Teff` | 0.14 | 0.1413 | [0.0271, 0.619] | No |
| `TGFbase` | 0.016 | 0.01642 | [0.00453, 0.064] | No |
| `VEGF_50` | 2410 | 2092 | [622, 6.97e+03] | Yes |
| `VEGF_norm_50` | 500 | 479.8 | [72.5, 3.24e+03] | No |
| `XCL1_50_cDC1` | 0.1 | 0.09316 | [0.0161, 0.58] | Yes |
| `f_HIF_glycolysis` | 2 | 2.094 | [0.797, 5.75] | No |
| `f_IL6_iCAF` | 3 | 3.005 | [0.751, 12] | No |
| `f_stroma_max` | 3 | 3.395 | [1.01, 11.9] | Yes |
| `glc_50_C` | 250 | 239.3 | [84.2, 660] | No |
| `glc_50_Teff` | 500 | 437.7 | [116, 1.67e+03] | No |
| `k_APC_death` | 0.15 | 0.149 | [0.0424, 0.517] | Yes |
| `k_APC_mat_cDC1` | 2 | 1.638 | [0.464, 5.97] | No |
| `k_APC_mat_cDC2` | 1.5 | 1.433 | [0.374, 5.77] | No |
| `k_APC_mature_ID` | 2.728 | 0.6707 | [0.105, 4.55] | No |
| `k_APC_mig` | 4 | 5.211 | [1.25, 22] | No |
| `k_APC_mig_ID_LN` | 0.7 | 0.749 | [0.156, 3.54] | Yes |
| `k_APC_recruit0` | 100 | 83.54 | [10.6, 660] | No |
| `k_APC_recruit_ID` | 1e+05 | 8.465e+04 | [1.36e+04, 5.2e+05] | Yes |
| `k_ArgI_sec` | 1.1e-10 | 1.068e-10 | [2.82e-11, 4.24e-10] | No |
| `k_C1_death` | 0.003 | 0.002422 | [0.000611, 0.00946] | No |
| `k_C1_growth` | 0.01 | 0.008648 | [0.00241, 0.0287] | Yes |
| `k_CCL2_deg` | 0.06 | 0.0568 | [0.0229, 0.147] | No |
| `k_CCL2_sec` | 2e-10 | 1.799e-10 | [3.94e-11, 6.93e-10] | No |
| `k_CCL5_deg` | 1.5 | 1.67 | [0.396, 7.13] | No |
| `k_CCL5_sec` | 2e-12 | 2.232e-12 | [6.31e-13, 8.1e-12] | No |
| `k_CCL5_sec_iCAF` | 1e-12 | 8.804e-13 | [2.37e-13, 3.12e-12] | No |
| `k_CCR5_Treg_rec` | 0.0001 | 9.469e-05 | [1.08e-05, 0.000816] | Yes |
| `k_CD4_death` | 0.1 | 0.1195 | [0.0461, 0.29] | No |
| `k_CD4_pro` | 1 | 1.031 | [0.402, 2.56] | No |
| `k_CD8` | 0.1 | 0.09123 | [0.0203, 0.468] | Yes |
| `k_CD8_basal_exh` | 0.05 | 0.05178 | [0.00919, 0.306] | Yes |
| `k_CD8_death` | 0.1 | 0.1062 | [0.0425, 0.264] | No |
| `k_CD8_exh_death` | 0.15 | 0.2303 | [0.0313, 1.48] | No |
| `k_CD8_pro` | 1 | 0.9222 | [0.338, 2.6] | No |
| `k_CXCL12_sec_cancer` | 5e-11 | 4.691e-11 | [4.85e-12, 4.36e-10] | No |
| `k_CXCL12_sec_iCAF` | 1e-10 | 1.031e-10 | [9.27e-12, 1.21e-09] | No |
| `k_CXCL9_deg` | 4 | 3.474 | [1.08, 10.7] | No |
| `k_CXCL9_sec` | 5e-12 | 4.986e-12 | [1.22e-12, 2.02e-11] | No |
| `k_CXCR3_NK_rec` | 1e+04 | 1.172e+04 | [1.62e+03, 1.08e+05] | No |
| `k_CXCR3_rec` | 3e-05 | 2.894e-05 | [9.74e-06, 8.98e-05] | Yes |
| `k_Cy_Treg_deplete` | 0.5 | 0.5871 | [0.0942, 3.84] | No |
| `k_Cy_clear` | 0.5 | 0.4922 | [0.117, 1.9] | No |
| `k_GMCSF_deg` | 5 | 4.667 | [1.9, 11.9] | No |
| `k_GMCSF_prod` | 1e-08 | 1.04e-08 | [1.33e-09, 7.67e-08] | No |
| `k_GVAX_clearance` | 0.1 | 0.09941 | [0.0117, 0.832] | No |
| `k_IFNg_NK_sec` | 2e-12 | 2e-12 | [5.83e-13, 7.25e-12] | No |
| `k_IFNg_Tsec` | 4e-12 | 4.396e-12 | [1.16e-12, 1.68e-11] | No |
| `k_IFNg_deg` | 7.68 | 7.94 | [3.05, 20.9] | No |
| `k_IL10_sec` | 3e-12 | 3.265e-12 | [7.95e-13, 1.25e-11] | No |
| `k_IL12_Msec` | 5e-13 | 4.382e-13 | [1.2e-13, 1.5e-12] | No |
| `k_IL12_sec` | 8.5e-12 | 8.446e-12 | [2.3e-12, 3.07e-11] | No |
| `k_IL2_cons` | 6e-06 | 5.61e-06 | [1.57e-06, 2.49e-05] | No |
| `k_IL2_deg` | 0.0908 | 0.1998 | [0.0788, 0.529] | Yes |
| `k_IL2_sec` | 3e-05 | 3.479e-05 | [9.78e-06, 0.000134] | No |
| `k_IL6_sec_iCAF` | 4e-11 | 3.548e-11 | [8.2e-12, 1.73e-10] | No |
| `k_K_d` | 0.0004 | 0.0003258 | [8.48e-05, 0.00125] | No |
| `k_K_g` | 0.15 | 0.1869 | [0.0406, 0.883] | Yes |
| `k_M1_phago` | 0.33 | 0.2814 | [0.081, 0.882] | Yes |
| `k_M1_pol` | 0.045 | 0.03421 | [0.00509, 0.251] | No |
| `k_M2_pol` | 0.1 | 0.1054 | [0.0249, 0.421] | Yes |
| `k_MDSC_death` | 0.07 | 0.05846 | [0.0161, 0.229] | No |
| `k_MDSC_rec` | 3.5e+04 | 3.711e+04 | [9.98e+03, 1.48e+05] | No |
| `k_Mac_death` | 0.02 | 0.01834 | [0.00502, 0.0664] | No |
| `k_Mac_rec` | 4.5e+05 | 4.068e+05 | [1.13e+05, 1.7e+06] | No |
| `k_NK_death` | 0.05 | 0.04712 | [0.0134, 0.162] | Yes |
| `k_NK_kill` | 5.531 | 0.1308 | [0.0313, 0.483] | Yes |
| `k_NK_rec` | 1e+04 | 9129 | [1.44e+03, 6.34e+04] | No |
| `k_NO_sec` | 4.8e-07 | 4.461e-07 | [1.28e-07, 1.55e-06] | Yes |
| `k_O2_demand` | 0.29 | 0.4094 | [0.115, 1.46] | No |
| `k_P1_deg_ID` | 10 | 10.92 | [1.94, 59.9] | Yes |
| `k_P1_up_apCAF` | 1.44 | 1.529 | [0.225, 11.4] | No |
| `k_PDL1_HIF` | 2.5e+04 | 2.607e+04 | [7.04e+03, 9.7e+04] | No |
| `k_TGFb_Msec` | 2e-11 | 2.06e-11 | [5.39e-12, 7.92e-11] | No |
| `k_TGFb_Tsec` | 1.2e-10 | 1.254e-10 | [3.83e-11, 4.43e-10] | Yes |
| `k_TGFb_sec_myCAF` | 2e-11 | 2.99e-11 | [3.66e-12, 2.62e-10] | No |
| `k_T_activation_per_APC` | 5e-07 | 5.265e-07 | [9e-08, 2.89e-06] | Yes |
| `k_Th_Treg` | 0.022 | 0.02042 | [0.00443, 0.0946] | No |
| `k_Th_act` | 10 | 11.98 | [3.2, 45.4] | No |
| `k_Treg` | 0.1 | 0.07318 | [0.0102, 0.488] | No |
| `k_Treg_act` | 5 | 4.408 | [0.658, 34.1] | No |
| `k_Treg_death` | 0.1 | 0.2709 | [0.0322, 2.39] | Yes |
| `k_Treg_pro` | 0.05 | 0.04796 | [0.00482, 0.449] | No |
| `k_Treg_pro_tumor` | 0.2 | 0.2415 | [0.0593, 1] | No |
| `k_VEGF_HIF` | 0.00033 | 0.0002905 | [7.4e-05, 0.00125] | No |
| `k_XCL1_NK` | 5e-12 | 4.899e-12 | [6.53e-13, 3.91e-11] | No |
| `k_XCL1_deg` | 2 | 1.856 | [0.476, 7.55] | No |
| `k_apCAF_Treg` | 0.03 | 0.4442 | [0.0868, 2.49] | Yes |
| `k_apCAF_death` | 0.0165 | 0.02436 | [0.00812, 0.069] | No |
| `k_cell_clear` | 0.1 | 0.03462 | [0.00867, 0.143] | Yes |
| `k_glc_immune` | 0.02 | 0.01892 | [0.00567, 0.0697] | Yes |
| `k_glc_tumor` | 0.15 | 0.1013 | [0.0187, 0.581] | Yes |
| `k_iCAF_death` | 0.0165 | 0.01545 | [0.00557, 0.0429] | No |
| `k_iCAF_prolif` | 0.1 | 0.08696 | [0.0138, 0.575] | No |
| `k_iCAF_to_myCAF` | 0.1 | 0.1132 | [0.0189, 0.601] | Yes |
| `k_lac_Csec` | 5e-07 | 5.826e-07 | [1.54e-07, 1.98e-06] | No |
| `k_lac_clear` | 12.5 | 13.27 | [4.35, 45.3] | Yes |
| `k_mAPC_death` | 0.3 | 0.2997 | [0.0718, 1.21] | No |
| `k_myCAF_death` | 0.0165 | 0.01844 | [0.00724, 0.0495] | No |
| `k_myCAF_prolif` | 0.15 | 0.1985 | [0.0315, 1.25] | Yes |
| `k_myCAF_to_iCAF` | 0.05 | 0.05179 | [0.014, 0.192] | No |
| `k_nCD8_death` | 0.002 | 0.002046 | [0.000176, 0.0268] | No |
| `k_nTreg_death` | 0.002 | 0.001331 | [0.000163, 0.0109] | Yes |
| `k_psc_activation_apCAF` | 0.01 | 0.02241 | [0.00388, 0.124] | Yes |
| `k_psc_activation_iCAF` | 0.2 | 0.1786 | [0.0223, 1.34] | No |
| `k_psc_activation_myCAF` | 0.4 | 0.3336 | [0.0477, 2.2] | No |
| `k_psc_const` | 2e+06 | 3.811e+06 | [5.83e+05, 2.33e+07] | Yes |
| `k_psc_encounter` | 1e+06 | 1.536e+06 | [1.29e+05, 1.65e+07] | No |
| `k_qpsc_death` | 0.0165 | 0.0173 | [0.00609, 0.0478] | No |
| `k_stroma_support` | 1 | 1.028 | [0.328, 3.37] | Yes |
| `k_vas_Csec` | 0.004 | 0.003437 | [0.000896, 0.0138] | No |
| `k_vas_Msec` | 1.7e-05 | 1.664e-05 | [4.46e-06, 6.31e-05] | No |
| `k_vas_deg` | 16.6 | 15.99 | [5.45, 47.3] | No |
| `k_vas_myCAF_sec` | 8.5e-06 | 9.588e-06 | [1.22e-06, 8.24e-05] | No |
| `lac_50_M2` | 1.6e+04 | 1.434e+04 | [3.12e+03, 5.95e+04] | No |
| `lac_50_Teff` | 2.1e+04 | 2.043e+04 | [4.96e+03, 8.87e+04] | No |
| `n_CD8_clones` | 120 | 127.2 | [32.7, 471] | No |
| `n_T_expansion_burst` | 800 | 580.6 | [139, 2.5e+03] | No |
| `pO2_50` | 7 | 7.551 | [2.97, 18.9] | No |
| `p_T_kill_per_contact` | 0.45 | 0.4495 | [0.113, 1.94] | No |
| `q_CD8_T_in` | 5.8e-05 | 6.921e-05 | [6.05e-06, 0.000779] | No |
| `q_NK_P_in` | 0.1 | 0.1028 | [0.0193, 0.562] | Yes |
| `q_Treg_T_in` | 5.8e-05 | 9.107e-05 | [8.55e-06, 0.000929] | No |
| `q_nCD8_LN_in` | 0.076 | 0.04879 | [0.00459, 0.43] | No |
| `q_nCD8_P_out` | 5.1 | 4.153 | [0.482, 37.9] | Yes |
| `q_nTreg_LN_in` | 0.1 | 0.136 | [0.013, 1.41] | No |
| `q_nTreg_P_out` | 5.1 | 6.348 | [0.813, 56.7] | Yes |
| `r_PDL1_HIF` | 3 | 3.063 | [1.25, 7.98] | No |
| `r_PDL1_IFNg` | 6 | 7.239 | [1.73, 25.5] | No |
| `rho_Treg_max` | 1e+07 | 1.668e+07 | [2.66e+06, 1.01e+08] | Yes |
| `v_T_motility` | 10 | 9.467 | [3.85, 22.3] | No |
| `v_T_search_volume` | 1e-05 | 1.055e-05 | [1.42e-06, 7.86e-05] | No |
| `y_Ag_per_cell` | 1.7e-08 | 1.524e-08 | [2.39e-09, 9.16e-08] | Yes |

### sbi_baseline_no_treatment_tier1

| Parameter | Prior | Post Median | CI95 | Contracted? |
|-----------|------:|----------:|------|:-----------:|
| `CXCL12_50_Texcl` | 2 | 1.658 | [0.172, 18.4] | No |
| `N_IL2_CD8` | 11 | 10.2 | [4.07, 28.6] | No |
| `TGFb_50` | 0.07 | 0.07295 | [0.0167, 0.268] | No |
| `VEGF_norm_50` | 500 | 462.8 | [74.8, 3.73e+03] | No |
| `f_IL6_iCAF` | 3 | 3.193 | [0.807, 11.4] | No |
| `f_stroma_max` | 3 | 3.544 | [0.908, 11.8] | No |
| `k_C1_death` | 0.003 | 0.002547 | [0.000741, 0.01] | No |
| `k_C1_growth` | 0.01 | 0.008136 | [0.00287, 0.0265] | Yes |
| `k_IL2_sec` | 3e-05 | 2.81e-05 | [8.01e-06, 0.000107] | No |
| `k_K_d` | 0.0004 | 0.0003903 | [9.65e-05, 0.0015] | No |
| `k_K_g` | 0.15 | 0.1363 | [0.0214, 1.01] | No |
| `k_M2_pol` | 0.1 | 0.2014 | [0.0503, 0.675] | Yes |
| `k_Mac_death` | 0.02 | 0.01645 | [0.00471, 0.0598] | No |
| `k_Mac_rec` | 4.5e+05 | 6.167e+05 | [1.78e+05, 1.57e+06] | Yes |
| `k_TGFb_sec_myCAF` | 2e-11 | 1.843e-11 | [2.66e-12, 1.17e-10] | No |
| `k_T_activation_per_APC` | 5e-07 | 4.037e-07 | [6.11e-08, 2.75e-06] | No |
| `k_Treg_death` | 0.1 | 0.1433 | [0.0101, 0.556] | Yes |
| `k_Treg_pro_tumor` | 0.2 | 0.1687 | [0.057, 0.687] | Yes |
| `k_iCAF_to_myCAF` | 0.1 | 0.08537 | [0.0135, 0.559] | No |
| `k_myCAF_prolif` | 0.15 | 0.1467 | [0.0212, 0.94] | No |
| `k_myCAF_to_iCAF` | 0.05 | 0.05698 | [0.013, 0.176] | No |
| `k_nCD8_death` | 0.002 | 0.002356 | [0.000208, 0.0256] | No |
| `n_CD8_clones` | 120 | 106.7 | [29.9, 484] | No |
| `n_T_expansion_burst` | 800 | 748.5 | [192, 2.87e+03] | No |
| `q_CD8_T_in` | 5.8e-05 | 3.84e-05 | [4.29e-06, 0.000535] | No |
| `q_nCD8_LN_in` | 0.076 | 0.05068 | [0.00632, 0.681] | No |
| `q_nCD8_P_out` | 5.1 | 3.659 | [0.44, 35.8] | Yes |
| `rho_Treg_max` | 1e+07 | 9.77e+06 | [1.29e+06, 6.28e+07] | No |

### sbi_baseline_sa97

| Parameter | Prior | Post Median | CI95 | Contracted? |
|-----------|------:|----------:|------|:-----------:|
| `CCL2_50` | 0.23 | 0.2041 | [0.0319, 1.24] | No |
| `CD28_CD8X_50` | 200 | 186.1 | [17, 2.04e+03] | No |
| `CXCL12_50_Texcl` | 2 | 4.759 | [0.464, 75.1] | No |
| `IL10_50` | 8 | 5.89 | [1.11, 27.4] | No |
| `IL12_50` | 15 | 0.1303 | [0.0326, 0.567] | No |
| `K_Mac_C` | 2 | 1.761 | [0.204, 14.6] | No |
| `N0` | 2 | 1.776 | [0.734, 4.45] | No |
| `N_IL2_CD4` | 8.5 | 9.442 | [4.16, 21.1] | Yes |
| `N_IL2_CD8` | 11 | 9.672 | [3.85, 23.1] | No |
| `N_costim` | 3 | 3.106 | [1.24, 8.13] | No |
| `TGFb_50` | 0.07 | 0.08665 | [0.0165, 0.424] | No |
| `TGFb_50_APC` | 0.07 | 0.0358 | [0.0098, 0.135] | No |
| `TGFbase` | 0.016 | 0.01818 | [0.00348, 0.0857] | No |
| `VEGF_50` | 2410 | 2224 | [481, 1.22e+04] | No |
| `VEGF_norm_50` | 500 | 7569 | [1.73e+03, 3.35e+04] | Yes |
| `f_HIF_glycolysis` | 2 | 1.98 | [0.831, 5.06] | No |
| `glc_50_C` | 250 | 267.1 | [92.8, 750] | No |
| `k_APC_death` | 0.15 | 0.2493 | [0.0577, 1.07] | No |
| `k_APC_mat_cDC1` | 2 | 0.2398 | [0.0494, 1.17] | No |
| `k_APC_mat_cDC2` | 1.5 | 12.23 | [3.21, 57] | No |
| `k_APC_mig` | 4 | 7.933 | [1.73, 33.6] | No |
| `k_C1_death` | 0.003 | 0.002698 | [0.000723, 0.0105] | No |
| `k_C1_growth` | 0.01 | 0.01179 | [0.00339, 0.0425] | No |
| `k_CCL2_deg` | 0.06 | 0.05284 | [0.0232, 0.124] | Yes |
| `k_CCL2_sec` | 2e-10 | 2.13e-10 | [4.36e-11, 1.02e-09] | No |
| `k_CD4_death` | 0.1 | 0.1397 | [0.0566, 0.355] | No |
| `k_CD8` | 0.1 | 0.08644 | [0.0148, 0.533] | Yes |
| `k_CD8_basal_exh` | 0.05 | 0.05765 | [0.00768, 0.394] | No |
| `k_CD8_death` | 0.1 | 0.1191 | [0.0407, 0.362] | No |
| `k_CD8_exh_death` | 0.15 | 0.1167 | [0.0227, 0.511] | Yes |
| `k_CD8_pro` | 1 | 0.8865 | [0.312, 2.54] | No |
| `k_IL10_sec` | 3e-12 | 3.838e-12 | [7.59e-13, 1.89e-11] | No |
| `k_IL2_cons` | 6e-06 | 5.182e-06 | [1.56e-06, 1.65e-05] | Yes |
| `k_IL2_sec` | 3e-05 | 3.475e-05 | [9e-06, 0.000116] | No |
| `k_K_d` | 0.0004 | 0.0004064 | [0.000128, 0.00146] | Yes |
| `k_K_g` | 0.15 | 0.1701 | [0.0327, 0.907] | Yes |
| `k_M1_phago` | 0.33 | 0.297 | [0.0733, 1.19] | No |
| `k_M1_pol` | 0.045 | 0.03607 | [0.00626, 0.192] | Yes |
| `k_M2_pol` | 0.1 | 0.1528 | [0.0548, 0.4] | Yes |
| `k_MDSC_death` | 0.07 | 0.03142 | [0.0131, 0.0767] | Yes |
| `k_MDSC_rec` | 3.5e+04 | 8.654e+04 | [3.68e+04, 2.27e+05] | Yes |
| `k_Mac_death` | 0.02 | 0.01748 | [0.00511, 0.0619] | Yes |
| `k_Mac_rec` | 4.5e+05 | 4.612e+05 | [1.62e+05, 1.31e+06] | Yes |
| `k_NK_death` | 0.05 | 0.03308 | [0.008, 0.12] | No |
| `k_NK_kill` | 5.531 | 0.137 | [0.032, 0.64] | Yes |
| `k_NK_rec` | 1e+04 | 1.916e+04 | [3.39e+03, 1.28e+05] | Yes |
| `k_O2_demand` | 0.29 | 0.551 | [0.237, 1.26] | Yes |
| `k_TGFb_Msec` | 2e-11 | 2.199e-11 | [5.27e-12, 8.9e-11] | No |
| `k_TGFb_sec_myCAF` | 2e-11 | 2.626e-11 | [2.43e-12, 2.81e-10] | No |
| `k_T_activation_per_APC` | 5e-07 | 4.969e-07 | [6.78e-08, 3.18e-06] | No |
| `k_Th_act` | 10 | 10.83 | [2.46, 54] | No |
| `k_Treg` | 0.1 | 0.1229 | [0.0158, 0.895] | No |
| `k_Treg_act` | 5 | 3.308 | [0.366, 25.2] | No |
| `k_Treg_death` | 0.1 | 0.07925 | [0.00915, 0.72] | Yes |
| `k_apCAF_Treg` | 0.03 | 0.1729 | [0.0341, 0.852] | Yes |
| `k_apCAF_death` | 0.0165 | 0.02679 | [0.00924, 0.0815] | No |
| `k_cell_clear` | 0.1 | 0.02639 | [0.00662, 0.0924] | Yes |
| `k_glc_immune` | 0.02 | 0.00708 | [0.00237, 0.0232] | Yes |
| `k_glc_tumor` | 0.15 | 0.05754 | [0.0163, 0.221] | Yes |
| `k_iCAF_death` | 0.0165 | 0.01685 | [0.00515, 0.052] | No |
| `k_iCAF_prolif` | 0.1 | 0.07945 | [0.0116, 0.626] | No |
| `k_iCAF_to_myCAF` | 0.1 | 0.03714 | [0.00683, 0.256] | Yes |
| `k_lac_Csec` | 5e-07 | 2.557e-07 | [8.33e-08, 7.53e-07] | Yes |
| `k_lac_clear` | 12.5 | 5.234 | [1.53, 22.9] | No |
| `k_mAPC_death` | 0.3 | 0.513 | [0.0959, 2.89] | No |
| `k_myCAF_death` | 0.0165 | 0.01678 | [0.00515, 0.0569] | No |
| `k_myCAF_prolif` | 0.15 | 0.1095 | [0.0181, 0.776] | No |
| `k_myCAF_to_iCAF` | 0.05 | 0.09104 | [0.0103, 0.673] | No |
| `k_nCD8_death` | 0.002 | 0.001798 | [0.00017, 0.0241] | No |
| `k_nTreg_death` | 0.002 | 0.00164 | [0.000232, 0.0141] | Yes |
| `k_psc_activation_apCAF` | 0.01 | 0.01884 | [0.0071, 0.0489] | Yes |
| `k_psc_activation_iCAF` | 0.2 | 0.3413 | [0.0524, 2.18] | No |
| `k_psc_activation_myCAF` | 0.4 | 0.3608 | [0.0394, 3.16] | No |
| `k_psc_const` | 2e+06 | 7.35e+06 | [9.88e+05, 5.47e+07] | No |
| `k_psc_encounter` | 1e+06 | 1.977e+06 | [3.98e+05, 1.02e+07] | Yes |
| `k_stroma_support` | 1 | 0.9791 | [0.254, 4.07] | No |
| `k_vas_Csec` | 0.004 | 0.003968 | [0.00186, 0.00876] | Yes |
| `k_vas_deg` | 16.6 | 18.84 | [7.81, 43.6] | Yes |
| `n_CD8_clones` | 120 | 116.3 | [27.4, 445] | No |
| `n_T_expansion_burst` | 800 | 690.6 | [115, 3.63e+03] | No |
| `pO2_50` | 7 | 5.54 | [4.09, 7.55] | Yes |
| `q_CD8_T_in` | 5.8e-05 | 3.044e-05 | [1.96e-06, 0.000379] | No |
| `q_Treg_T_in` | 5.8e-05 | 9.559e-05 | [5.42e-06, 0.00156] | No |
| `q_nCD8_LN_in` | 0.076 | 0.05856 | [0.00494, 0.495] | No |
| `q_nCD8_P_out` | 5.1 | 5.096 | [0.555, 37.5] | Yes |
| `q_nTreg_LN_in` | 0.1 | 0.09768 | [0.0081, 0.955] | No |
| `q_nTreg_P_out` | 5.1 | 7.056 | [0.602, 75] | No |

### sbi_baseline_tier1

| Parameter | Prior | Post Median | CI95 | Contracted? |
|-----------|------:|----------:|------|:-----------:|
| `CXCL12_50_Texcl` | 2 | 1.834 | [0.177, 19.8] | No |
| `N_IL2_CD8` | 11 | 10.36 | [4.18, 27.4] | No |
| `TGFb_50` | 0.07 | 0.0694 | [0.0202, 0.295] | No |
| `VEGF_norm_50` | 500 | 492.3 | [67.5, 3.64e+03] | No |
| `f_IL6_iCAF` | 3 | 2.923 | [0.793, 10.7] | No |
| `f_stroma_max` | 3 | 2.947 | [0.907, 9.95] | Yes |
| `k_C1_death` | 0.003 | 0.002687 | [0.000853, 0.00994] | Yes |
| `k_C1_growth` | 0.01 | 0.009201 | [0.00274, 0.0321] | Yes |
| `k_IL2_sec` | 3e-05 | 2.953e-05 | [7.65e-06, 0.000107] | No |
| `k_K_d` | 0.0004 | 0.0003546 | [8.87e-05, 0.00143] | No |
| `k_K_g` | 0.15 | 0.1459 | [0.0209, 0.96] | No |
| `k_M2_pol` | 0.1 | 0.1122 | [0.0374, 0.438] | Yes |
| `k_Mac_death` | 0.02 | 0.01983 | [0.00514, 0.0731] | No |
| `k_Mac_rec` | 4.5e+05 | 4.373e+05 | [1.28e+05, 1.32e+06] | Yes |
| `k_TGFb_sec_myCAF` | 2e-11 | 2.237e-11 | [2.57e-12, 1.28e-10] | No |
| `k_T_activation_per_APC` | 5e-07 | 4.495e-07 | [5.92e-08, 2.63e-06] | No |
| `k_Treg_death` | 0.1 | 0.2567 | [0.0137, 1.28] | No |
| `k_Treg_pro_tumor` | 0.2 | 0.2386 | [0.0671, 0.949] | No |
| `k_iCAF_to_myCAF` | 0.1 | 0.1122 | [0.0169, 0.726] | No |
| `k_myCAF_prolif` | 0.15 | 0.1322 | [0.0255, 0.746] | Yes |
| `k_myCAF_to_iCAF` | 0.05 | 0.05325 | [0.0142, 0.193] | No |
| `k_nCD8_death` | 0.002 | 0.002172 | [0.000197, 0.0225] | No |
| `n_CD8_clones` | 120 | 109.7 | [30.7, 520] | No |
| `n_T_expansion_burst` | 800 | 842.3 | [211, 3.05e+03] | No |
| `q_CD8_T_in` | 5.8e-05 | 4.901e-05 | [4.99e-06, 0.000612] | No |
| `q_nCD8_LN_in` | 0.076 | 0.0611 | [0.0064, 0.7] | No |
| `q_nCD8_P_out` | 5.1 | 3.625 | [0.436, 39.8] | No |
| `rho_Treg_max` | 1e+07 | 1.281e+07 | [2.6e+06, 1.19e+08] | No |

### sbi_gvax_neoadjuvant_zheng2022_tier1

| Parameter | Prior | Post Median | CI95 | Contracted? |
|-----------|------:|----------:|------|:-----------:|
| `CXCL12_50_Texcl` | 2 | 2.14 | [0.159, 24.4] | No |
| `N_IL2_CD8` | 11 | 11.6 | [4.09, 30.4] | No |
| `TGFb_50` | 0.07 | 0.07077 | [0.0165, 0.287] | No |
| `VEGF_norm_50` | 500 | 516.3 | [66.6, 4.04e+03] | No |
| `f_IL6_iCAF` | 3 | 3.077 | [0.734, 12.4] | No |
| `f_stroma_max` | 3 | 3.128 | [0.804, 11.8] | No |
| `k_C1_death` | 0.003 | 0.002726 | [0.000705, 0.0115] | No |
| `k_C1_growth` | 0.01 | 0.01198 | [0.00318, 0.0419] | No |
| `k_IL2_sec` | 3e-05 | 2.914e-05 | [7.08e-06, 0.000112] | No |
| `k_K_d` | 0.0004 | 0.0003596 | [8.57e-05, 0.00157] | No |
| `k_K_g` | 0.15 | 0.1476 | [0.0276, 0.998] | Yes |
| `k_M2_pol` | 0.1 | 0.1016 | [0.0136, 0.723] | No |
| `k_Mac_death` | 0.02 | 0.01911 | [0.0048, 0.0854] | No |
| `k_Mac_rec` | 4.5e+05 | 4.156e+05 | [1.06e+05, 1.66e+06] | No |
| `k_TGFb_sec_myCAF` | 2e-11 | 1.935e-11 | [2.57e-12, 1.27e-10] | No |
| `k_T_activation_per_APC` | 5e-07 | 5.3e-07 | [7.1e-08, 3.67e-06] | No |
| `k_Treg_death` | 0.1 | 0.09672 | [0.00724, 1.06] | No |
| `k_Treg_pro_tumor` | 0.2 | 0.2746 | [0.0743, 1.16] | No |
| `k_iCAF_to_myCAF` | 0.1 | 0.101 | [0.0122, 0.764] | No |
| `k_myCAF_prolif` | 0.15 | 0.1508 | [0.0182, 1.12] | No |
| `k_myCAF_to_iCAF` | 0.05 | 0.05115 | [0.0115, 0.198] | No |
| `k_nCD8_death` | 0.002 | 0.002019 | [0.000167, 0.0208] | No |
| `n_CD8_clones` | 120 | 119 | [29.1, 589] | No |
| `n_T_expansion_burst` | 800 | 778.2 | [204, 2.74e+03] | No |
| `q_CD8_T_in` | 5.8e-05 | 5.786e-05 | [5.06e-06, 0.000754] | No |
| `q_nCD8_LN_in` | 0.076 | 0.08922 | [0.00823, 0.943] | No |
| `q_nCD8_P_out` | 5.1 | 5.139 | [0.61, 48.8] | Yes |
| `rho_Treg_max` | 1e+07 | 2.115e+07 | [2.9e+06, 1.46e+08] | No |

### sbi_multi_tier1

| Parameter | Prior | Post Median | CI95 | Contracted? |
|-----------|------:|----------:|------|:-----------:|
| `CXCL12_50_Texcl` | 2 | 1.817 | [0.195, 22.3] | No |
| `N_IL2_CD8` | 11 | 11.04 | [3.93, 30.5] | No |
| `TGFb_50` | 0.07 | 0.06984 | [0.0162, 0.275] | No |
| `VEGF_norm_50` | 500 | 516.1 | [74.8, 3.5e+03] | No |
| `f_IL6_iCAF` | 3 | 3 | [0.759, 12.2] | No |
| `f_stroma_max` | 3 | 3.396 | [0.867, 12] | No |
| `k_C1_death` | 0.003 | 0.002634 | [0.00071, 0.0102] | No |
| `k_C1_growth` | 0.01 | 0.01104 | [0.00312, 0.0396] | No |
| `k_IL2_sec` | 3e-05 | 3.011e-05 | [8.14e-06, 0.000122] | No |
| `k_K_d` | 0.0004 | 0.0003555 | [8.89e-05, 0.00156] | No |
| `k_K_g` | 0.15 | 0.1811 | [0.026, 1.24] | No |
| `k_M2_pol` | 0.1 | 0.1369 | [0.0247, 0.626] | Yes |
| `k_Mac_death` | 0.02 | 0.02106 | [0.00551, 0.0769] | No |
| `k_Mac_rec` | 4.5e+05 | 4.508e+05 | [1.04e+05, 1.47e+06] | No |
| `k_TGFb_sec_myCAF` | 2e-11 | 1.892e-11 | [2.58e-12, 1.31e-10] | No |
| `k_T_activation_per_APC` | 5e-07 | 4.161e-07 | [6.63e-08, 2.94e-06] | No |
| `k_Treg_death` | 0.1 | 0.1091 | [0.00982, 0.775] | Yes |
| `k_Treg_pro_tumor` | 0.2 | 0.1889 | [0.0541, 0.812] | No |
| `k_iCAF_to_myCAF` | 0.1 | 0.106 | [0.0143, 0.68] | No |
| `k_myCAF_prolif` | 0.15 | 0.1504 | [0.0214, 1.03] | No |
| `k_myCAF_to_iCAF` | 0.05 | 0.04762 | [0.0124, 0.176] | No |
| `k_nCD8_death` | 0.002 | 0.002137 | [0.00018, 0.0213] | No |
| `n_CD8_clones` | 120 | 112.5 | [29, 534] | No |
| `n_T_expansion_burst` | 800 | 792.6 | [198, 3.22e+03] | No |
| `q_CD8_T_in` | 5.8e-05 | 5.123e-05 | [5.21e-06, 0.000653] | No |
| `q_nCD8_LN_in` | 0.076 | 0.06279 | [0.00754, 0.631] | Yes |
| `q_nCD8_P_out` | 5.1 | 4.419 | [0.462, 41.3] | No |
| `rho_Treg_max` | 1e+07 | 1.014e+07 | [1.37e+06, 6.42e+07] | No |
