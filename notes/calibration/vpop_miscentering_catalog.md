# VPop ESS diagnosis and the mis-centering recalibration catalog

*2026-07-17. Branch `feature/cd8-crowd` (V3 crowding-death build), baseline+treatment
pools at θ-hash `0289c3b1694e`, 30k-sim cloud / 18,784 plausible patients.*

## The finding

The top-down VPop (`workflows/run_vpop.py`) converges with a small misspecification
(τ² = 0.038) but a very low effective sample size — **ESS ≈ 39 of 18,784 (0.2%)**. That
number is not method overhead and not a broken solver. It is the honest signature of the
model being **mis-centered on the *level* (median) of about a dozen observables at once,
each independently.** The reweighter can match any one marginal, but it cannot match all
of them from a single reweighting, because raising one displaced observable (e.g. CD8)
drags a correlated one the wrong way.

The fix is therefore **per-observable prior re-centering** — moving the parameters that
drive the mis-centered observables so the cloud sits on the data — *not* target surgery,
*not* a cohort random effect, and *not* (mostly) a structural coupling change.

## How we know (the diagnostic chain)

Each step ruled out a candidate explanation:

- **It is real displacement, not method overhead.** A *known-perfect* model (synthetic
  "observed" data drawn from the cloud itself at the real per-target sample sizes) scores
  **~100% ESS** with the shrinkage on. The remembered "0.4% floor" is the *unshrunk* case
  (we reproduced it exactly: 0.39%); it does not apply to our shrunk fit. So 0.2% is a
  genuine gap between model and data. (`vpop_known_perfect.py`)

- **No single or small set of targets is the culprit.** Leave-one-out recovers at most
  1.15× ESS (best single drop). A greedy backward elimination (drop the worst-fitting
  target each round) climbs from 39 to ~55 over the first four drops, then **plateaus** —
  removing 21 of 47 targets never gets past ESS ≈ 61. No elbow, no poison subset.

- **The cloud is not support-deficient.** Fit any single marginal *alone* and it is
  reproduced essentially exactly — `cd8_density` reweights to median 59.2 vs observed
  61.3 (tv-distance 0.003), at single-target ESS 13.7%. Every tested target fits alone at
  9–97% ESS. The cloud contains the patients; the joint is the problem.

- **The joint conflict is about levels, not shapes.** Give every target its own free level
  (rescale each observed marginal to the cloud's own median, keep only its shape) and
  ESS jumps **39 → 1,657 (42.7×)**, τ² → 0.003. So the model gets every observable's
  distribution *shape* right; it is the absolute *levels* that cannot be jointly satisfied.

- **The levels are per-observable model mis-centering, not cross-cohort bias.** A shared
  per-study offset (the 47 targets span 20 studies; 6 contribute >1 target, Li2022 has 17)
  recovers only 39 → 59 (1.5×) — about 1% of the free-center gain. Even within one study's
  targets the offsets point in different directions, so a cohort random effect cannot
  absorb them. (`vpop_cohort_offset.py`)

The SBI agrees: dropping `cd8_fc` *or* the mechanistic targets only lowers the SBI
`cd8_density` posterior-predictive (22.2 → 11.9 and → 10.3), so no droppable target is
holding CD8 back — the SBI is already pulling it as high as the cold cloud + joint allow.

## The catalog

28 across-patient observables are mis-centered by more than 2× (|log(model/obs)| > log 2).
The top driver is the parameter with the largest |Spearman| against that observable in the
cloud. "center" = whether that driver is submodel-anchored (needs an anchor review to move)
or a free CSV placeholder (movable via its prior center). Grouped by driver family.

### Family 1 — IL-2 / division-destiny axis (anchored; ~10 observables; biggest lever)

The IL-2 partition is starving CD8 and over-feeding CD4/Treg/myeloid.

| observable | scen | n | model/obs | dir | top driver | ρ |
|---|---|---|---|---|---|---|
| cd8_density_baseline_pooled | baseline | 702 | 0.02 | LOW | k_IL2_cons | −0.32 |
| cd8_pct_nonLA_gvax_d21 | gvax | 9 | 0.03 | LOW | k_IL2_cons | −0.27 |
| cd8_pct_nonLA_gvax_nivo_d21 | gvax | 10 | 0.04 | LOW | N_IL2_CD8 | +0.25 |
| cd8exh_pct_nonLA_gvax_nivo_d21 | gvax | 10 | 0.07 | LOW | k_IL2_cons | −0.25 |
| cd4_pct_nonLA_gvax_nivo_d21 | gvax | 10 | 2.48 | HIGH | N_IL2_CD4 | +0.56 |
| cd4_pct_nonLA_gvax_d21 | gvax | 9 | 2.09 | HIGH | N_IL2_CD4 | +0.53 |
| treg_pct_nonLA_gvax_d21 | gvax | 9 | 4.84 | HIGH | N_IL2_CD4 | +0.36 |
| m1tam_pct_nonLA_gvax_nivo_d21 | gvax | 10 | 2.57 | HIGH | N_IL2_CD4 | −0.38 |
| m2tam_pct_nonLA_gvax_nivo_d21 | gvax | 10 | 2.49 | HIGH | N_IL2_CD4 | −0.43 |

### Family 2 — `rho_*_max` density placeholders (free; the easy wins)

Free CSV placeholders — lower/adjust directly, exactly as `rho_CD8_max` was.

| observable | scen | n | model/obs | dir | top driver | ρ |
|---|---|---|---|---|---|---|
| treg_density_baseline | baseline | 113 | 3.05 | HIGH | rho_Treg_max | +0.40 |
| m1tam_pct_nonLA_gvax_d21 | gvax | 9 | 2.89 | HIGH | rho_Mac_max | +0.42 |
| th_exhausted_fraction | baseline | 11 | 0.34 | LOW | rho_Thexh_max | +0.46 |

### Family 3 — `k_CD8_T_pro` (anchored; the Ki67-convention story)

| observable | scen | n | model/obs | dir | top driver | ρ |
|---|---|---|---|---|---|---|
| cd8_treg_ratio_golesworthy2022 | baseline | 166 | 0.01 | LOW | k_CD8_T_pro | +0.24 |
| cd8exh_pct_nonLA_gvax_d21 | gvax | 9 | 0.11 | LOW | k_CD8_T_pro | +0.29 |
| cd8_fc_nonLA_gvax_d21 | gvax | 6 | 0.36 | LOW | k_CD8_T_pro | −0.25 |

`k_CD8_T_pro` is anchored to Blessin Ki67 via the submodel convention that converts the
reported *mean* (12%) to the lognormal *median* (7.9%), centering it at ~0.08 rather than
~0.13. This is the universal submodel convention (67 targets), so changing only this one
would break consistency — the open decision is whether the mean→median convention is right
for high-CV targets, applied consistently. See the mean/median discussion below.

### Family 4 — recruitment & secretion (mixed)

| observable | scen | n | model/obs | dir | top driver | ρ | center |
|---|---|---|---|---|---|---|---|
| nk_fraction_baseline | baseline | 21 | 14.18 | HIGH | k_NK_rec | +0.62 | free |
| cdc1_density_baseline | baseline | 40 | 0.43 | LOW | cDC1_recruit_target_T | +0.61 | free |
| PDAC_VT_IL6_tumor_tissue_diagnosis | baseline | 12 | 5.31 | HIGH | k_IL6_sec_C | +0.68 | anchored |
| pdac_tumor_ccl2_mcp1_concentration | baseline | 12 | 2.60 | HIGH | k_CCL2_sec | +0.54 | anchored |
| collagen1_protein_level | baseline | 8 | 3.10 | HIGH | k_col_myCAF_sec | +0.50 | anchored |
| cd4_helper_density | baseline | 113 | 3.17 | HIGH | k_Th_pro_tumor | +0.40 | anchored |
| pdac_peripheral_blood_total_cd8 | baseline | 54 | 2.17 | HIGH | q_nCD8_P_out | +0.60 | anchored |
| cd8gzmb_fc_nonLA_gvax_nivo_d21 | gvax | 10 | 4.84 | HIGH | N_div_costim | +0.32 | anchored |
| m1_m2_ratio_gvax_nivo_d21 | gvax | 10 | 4.20 | HIGH | k_M1_pol | +0.60 | anchored |
| m2tam_pct_nonLA_gvax_d21 | gvax | 9 | 2.30 | HIGH | k_M1_pol | −0.38 | anchored |
| treg_pct_nonLA_gvax_nivo_d21 | gvax | 10 | 2.30 | HIGH | k_Th_to_Treg | +0.34 | anchored |
| cd8cd137_pct_inTLA_urelumab_d21 | gvax | 8 | 0.24 | LOW | initial_tumour_diameter | −0.54 | free (support-deficient: urelumab mechanism) |
| cd8cd137_pct_inTLA_gvax_d21 | gvax | 7 | 0.26 | LOW | f_act_base | +0.63 | free |

Overall: **7 of 28 mis-centered observables have a free (immediately movable) top driver;
21 are submodel-anchored**, but those 21 funnel through only a few anchor families (the
IL-2 axis, `k_CD8_T_pro`, and the cytokine-secretion anchors), so it is not 21 separate
reviews.

## Prioritized recalibration plan

1. **Easy wins (free placeholders):** re-center `rho_Treg_max`, `rho_Mac_max`,
   `rho_Thexh_max`, and `k_NK_rec` — all free CSV placeholders driving observables that run
   2–14× high. Low risk, same move as the `rho_CD8_max` re-center. Re-sim + re-fit the VPop
   to measure the ESS move.
2. **Highest leverage (anchored, but one family):** review the IL-2 / division-destiny
   anchors (`N_IL2_CD4`, `N_IL2_CD8`, `k_IL2_cons`). One family drives ~10 observables, and
   the failure mode — CD8 starved, CD4/Treg/myeloid fat — is coherent and biologically
   interpretable (the IL-2 division destiny partitions too little to CD8).
3. **Parked decision:** the `k_CD8_T_pro` / Ki67 mean-vs-median convention. The reported
   Blessin statistic is a mean (12%); the universal submodel convention shifts it to the
   lognormal median (7.9%), which centers `k_CD8_T_pro` low. For high-CV targets this shift
   is large and consequential. Decide the convention deliberately and apply it consistently
   across the affected high-CV targets — do **not** hack this one target alone.

## Reproduce

Scratch scripts (session `ae60179c`):
`vpop_known_perfect.py`, `vpop_loo_ess.py`, `vpop_greedy.py`, `vpop_single_target.py`,
`vpop_freecenter.py`, `vpop_cohort_offset.py`, `miscentering_catalog.py`. The catalog table
is regenerated by `miscentering_catalog.py` against the current pools.
