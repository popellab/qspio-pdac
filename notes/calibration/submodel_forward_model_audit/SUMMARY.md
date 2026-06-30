# Submodel forward-model audit — production-nonlinearity omissions

**Date:** 2026-06-17
**Question:** Do submodel-target forward models describe a simpler mechanism than the
one the parameter actually enters in the production QSP model? When production applies
a state-dependent nonlinearity (logistic throttle, Hill saturation, competitive
denominator, power-law coupling, niche cap) that the forward model omits, the inferred
parameter is biased — and often in the harmful direction.

**Scope:** 150 submodel targets, audited read-only across 6 module-partitioned agents
(A1 CD8/exhaustion, A2 CD4/Treg/Th/trafficking, B macrophage/NK/cytokine, C1 CAF/PSC,
C2 ECM/angiogenesis, D APC/antigen/growth). Per-group detail in the sibling files.

**Verdict:** the pattern is real and pervasive but NOT universal — ~5 HIGH + ~12 MED
flags; the large majority (first-order rates, clean n=1 Hills, direct biochemical EC50s)
are faithful. Two HIGH flags coincide with already-known open problems, corroborating
them independently.

## Master ranked flags

| # | param(s) | omitted production term | bias dir | severity | conf | group |
|---|---|---|---|---|---|---|
| 1 | **k_C1_growth** (deriv001+002) | Gompertzian log-throttle `log(C_max/(C+cell))` (~2.5–3× amplifier sub-cap) + separate `k_C1_death`; forward model is bare-exponential `VDT=ln2/k` | too HIGH (grows too fast) | HIGH | HIGH | D |
| 2 | **k_CD8_T_pro** (confirmed) | logistic throttle `(1−CD8/cap)`; Ki67 measured near-capacity | too LOW (~5×) | HIGH | HIGH | template |
| 3 | **k_vas_decay** | Hahnfeldt surface-inhibition power-law `(C_total·…)^(2/3)` (~10²–10³× at 3 cm) | too HIGH (vasc collapses too fast) | HIGH | MED-HIGH | C2 |
| 4 | **k_Treg_pro_tumor** | logistic throttle `(1−Treg/cap)` ≈ 0 (Treg rides AT cap) | too LOW | HIGH | MED-HIGH | A2 |
| 5 | **k_M2_pol** | `phi_M2_skew` ÷3 averaging (single-axis IL-10 assay drive ≈⅓–⅔, not 1) | too LOW (~1.5–3×) | HIGH | MED | B |
| 6 | k_Th_pro_tumor | logistic throttle `(1−Th/cap)` ≈ 0.59 | too LOW (~1.7×) | MED | MED-HIGH | A2 |
| 7 | k_reinvig | stale topology: old lumped-exhausted-pool competition denom vs new explicit Tpex reflux | indeterminate (likely LOW) | MED-HIGH | HIGH | A1 |
| 8 | f_stroma_max | additive `K_stiff_niche·H_stiff_fib` niche term on CAF cap | too HIGH | MED-HIGH | MED | C1 |
| 9 | k_Mac_rec | `H_vasc` vascular-access gate (in-vivo fit double-discounts) | too LOW | MED | MED | B |
| 10 | k_MDSC_rec | `H_vasc` vascular-access gate (same) | too LOW | MED | MED | B |
| 11 | rho_Th_max | `alpha_Th_cap` CD8-inflammation cap multiplier + influx overshoot | slightly HIGH | MED | MED | A2 |
| 12 | k_stroma_support (Xu2010, Hwang2008) | `(1−phi/(phi+phi_col_50_Kmax))` collagen ECM barrier on C_max | too LOW | MED | MED | C1 |
| 13 | k_myCAF_to_iCAF | `(1+f_IL6_iCAF·H_IL6_iCAF)` IL-6 autocrine multiplier forced =1 | too HIGH | MED | MED | C1 |
| 14 | k_myCAF_death | stiffness-gated eradication-clearance folded into constitutive death | too HIGH | MED | MED | C1 |
| 15 | k_col_deg | additive `k_MMP_M2·Mac_M2` pathway; in-vivo FSR over-attributed to constitutive | too HIGH (collagen too low) | MED | MED | C2 |
| 16 | f_col_basal | single sub-saturating 1 ng/mL TGFb dose treated as saturating | too HIGH | MED | MED | C2 |
| 17 | k_APC_recruit_ID | depot-niche recruitment saturation `K/(K+APC+mAPC)` linearized | too LOW | MED | MED | D |
| 18 | k_IL2_cons | MM saturation `+IL2` in `IL2_50_Treg` denom linearized | too LOW (if assay IL2≳Km) | MED | MED | B |
| 19 | k_CD8_basal_exh | `(1−H_PD1_C1)` PD-1 gate (+antigen Hill) treated as 1 | too LOW | MED | MED | A1 |
| 20 | k_Treg_CD8_exh | Treg-competition denom `Treg/(CD8+Treg)` assumed saturating | too LOW | MED | MED | A1 |
| — | IL2_50, Emax_ArgI_Treg, Emax_Cy_Treg, phi_col_50_Kmax, k_PSC_to_apCAF, k_CAF_encounter, k_TLA_form, q_Treg_T_in, k_Th_to_Treg, CD28_CD8X_50, k_vas_growth, k_APC_mat_cDC1, k_APC_mature_ID | various assumed-saturated-gate / weak-ID | mixed | LOW–MED | LOW | several |

## Cross-cutting themes

**Theme 1 — the in-tumor proliferation-throttle class (#2, #4, #6).** Every "Ki67 → rate"
submodel (`k_CD8_T_pro`, `k_Treg_pro_tumor`, `k_Th_pro_tumor`) maps a steady-state
labelling index to the *un-throttled* intrinsic rate via `f_Ki67 = 1−exp(−k·tau)`,
omitting the production logistic `(1−X/cap)`. The correction `k·(1−occ)·tau` with
`occ = D_source/cap` must be evaluated at the **data operating point** (the density where
Ki67 was measured), NOT the model's (possibly over-abundant) state — the agents' Treg/Th
"rides at cap" reasoning used the model state and over-rated severity.

- **`k_CD8_T_pro` — FIXED (commit 26c868a).** Blessin CD8 density 288 cell/mm² → occ 0.81
  → bias ~5.3×. Real, large, worth it. Validated: cd8_pct reachability 3.2%→13.6%.
- **`k_Treg_pro_tumor` / `k_Th_pro_tumor` — NOT worth fixing.** At observed in-vivo
  densities (Treg ~14, CD4 ~17 cell/mm²) vs caps (~9e6, ~8.7e6 cell/mL), occ is only
  0.14–0.18 → bias ~1.2×, within noise. Copying the template would add fat-tail/CVODE
  risk for ~no gain. The defect exists but is negligible at the data point. Downgraded to LOW.

**Theme 2 — tumor growth & vasculature (#1, #3).** `k_C1_growth` forward model is bare
exponential while production is Gompertzian → ~3× too HIGH; this IS the documented
"model grows too fast" (53 d vs clinical 132–152 d) signature and ties directly to the
parked carrying-capacity redesign. `k_vas_decay` omits the Hahnfeldt `(C)^(2/3)` surface
term → vasculature collapses too fast at macroscopic size.

**Theme 3 — vascular-access & ECM-barrier gates (#9, #10, #12, #15).** Recruitment and
support rates fit to in-vivo densities while production multiplies by `H_vasc` or an ECM
barrier the assay didn't have → systematic double-discount.

## What is CLEAN (the denominator)
Most EC50/Hill-constant targets reconstruct production's Hill faithfully (PD1_50 is
exemplary — full dual-ligand complex sum). Plain first-order secretion/degradation
(`k_*_sec`, `k_*_deg`), division-destiny/clone counts, trafficking n=1 Hills, and CAF
prolif assays (which fit a `K_well` saturation nuisance) all match production or omit
factors genuinely ≈1 in their assay regime. The defect is concentrated in **rate/scale
params that enter production through a saturation/cap the in-vitro assay structurally
lacks** — exactly the high-yield class predicted.
