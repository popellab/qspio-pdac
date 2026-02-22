---
marp: true
theme: default
paginate: true
size: 16:9
style: |
  section {
    font-size: 24px;
  }
  h1 {
    font-size: 38px;
    color: #1a5276;
  }
  h2 {
    font-size: 32px;
    color: #2c3e50;
  }
  section.title {
    text-align: center;
    display: flex;
    flex-direction: column;
    justify-content: center;
  }
  section.title h1 {
    font-size: 48px;
  }
  section.title h2 {
    font-size: 28px;
    color: #666;
    font-weight: normal;
  }
  section.two-col {
    display: grid;
    grid-template-columns: 1fr 1fr;
    grid-template-rows: auto 1fr;
    gap: 0 30px;
  }
  section.two-col h1 {
    grid-column: 1 / -1;
  }
  table {
    font-size: 18px;
  }
  img {
    display: block;
    margin: 0 auto;
  }
  .small {
    font-size: 18px;
  }
  .footnote {
    font-size: 14px;
    color: #888;
    position: absolute;
    bottom: 30px;
  }
  blockquote {
    border-left: 4px solid #2980b9;
    padding-left: 16px;
    font-style: italic;
    color: #555;
  }
  .highlight {
    color: #c0392b;
    font-weight: bold;
  }
  .good {
    color: #27ae60;
    font-weight: bold;
  }
  .warn {
    color: #e67e22;
    font-weight: bold;
  }
---

<!-- _class: title -->

# NPE Diagnostics
## PDAC QSP Baseline Calibration Assessment

Joel Eliason
Lab Meeting -- February 25, 2026

---

# Context: What Did We Do?

**Setup:** 97 SA-significant parameters, 30 calibration targets at diagnosis, 2567 training sims (from 5000 raw, 49% NaN rate). Neural Posterior Estimation (NPE) via `sbi`.

**Diagnostics battery** (10 tests, all implemented in `qsp_sbi`):

| Cheap (no retraining) | Moderate (retraining) |
|---|---|
| Parameter recovery (R²) | Learning curve (sample size scaling) |
| SBC calibration (KS test) | Seed stability (5 seeds) |
| Prior predictive p-values | |
| LOO misspecification decomposition | |
| Approximate posterior predictive check | |
| Posterior correlations | |
| Boundary piling | |
| MMD misspecification test | |

---

# Quick Primer: What is NPE?

**Neural Posterior Estimation** learns the mapping from observations → parameter distributions.

1. **Sample** parameters θ from the prior: θ ~ p(θ)
2. **Simulate** the QSP model: x = f(θ) (MATLAB SimBiology)
3. **Train** a neural density estimator on (θ, x) pairs
4. **Condition** on real observed data x_obs → get posterior p(θ | x_obs)

Unlike optimization (`sbiofit`): we get the **full joint posterior** over all 97 parameters simultaneously, not just a point estimate.

Unlike MCMC: **amortized** -- train once, condition on any observation instantly.

> **Key question:** How do we know the posterior is correct? That's what the diagnostics answer.

---

# Summary Dashboard

| Metric | Value | Assessment |
|--------|-------|------------|
| Median R² | **0.083** | Poor -- most params not individually recoverable |
| R² > 0.5 | 8 / 97 | Only ~8% well-recovered |
| MMD p-value | **0.017** | Misspecified (p < 0.05) |
| Prior predictive p < 0.05 | **7 / 30** | Model can't reproduce 7 observables |
| Boundary piling (>20%) | 10 / 97 | Prior misspecification for ~10% |
| PPC obs in 90% CI | 21 / 30 | 9 observables fail posterior predictive |
| Strong correlations (\|r\| > 0.5) | 7 pairs | Structural non-identifiabilities |
| Learning curve final R² | **0.085** | Saturated -- more data won't help |
| Seed stability (R² std) | **0.012** | Stable across seeds |

> **Bottom line:** NPE is stable and reproducible, but only 8/97 parameters are identifiable from 30 observables. Learning curve has saturated.

---

<!-- _class: two-col -->

# Parameter Recovery (R²)

![h:420](../figures/sbi_baseline_sa97/recovery.png)

**What it measures:** For held-out test simulations with known true θ, sample from the posterior and compare the posterior median to the truth. R² = 1 means perfect recovery; R² ≤ 0 means the network learns nothing beyond the prior.

**Well-recovered (R² > 0.5):**

| Parameter | R² |
|---|---|
| pO2_50 | **0.967** |
| k_psc_activation_apCAF | 0.835 |
| k_cell_clear | 0.742 |
| k_M2_pol | 0.726 |
| APC0_T | 0.618 |
| k_Mac_rec | 0.571 |
| k_Treg_death | 0.550 |
| k_ECM_myCAF_sec | 0.534 |

---

<!-- _class: two-col -->

# Prior Predictive p-values

![h:420](../figures/sbi_baseline_sa97/prior_predictive_pvalues.png)

**What it measures:** For each observable, what fraction of prior simulations produce a value as extreme as or more extreme than the real observation? A two-sided p-value. Small p → the model prior can't generate what we actually observe.

**7 observables the model can't reproduce:**

| Observable | p | Issue |
|---|---|---|
| cdc1_fraction_of_dc | **0.000** | Above all sims |
| psc_activation_ratio | **0.011** | Over-activates PSCs |
| stromal_fraction | **0.014** | Stroma too aggressive |
| tam_to_cdc1_ratio | **0.016** | Too many TAMs/cDC1 |
| cancer_cell_density | 0.020 | Cellularity mismatch |
| collagen1_protein | 0.030 | ECM overproduction |
| apcaf_fraction_of_caf | 0.035 | Too few apCAFs |

Two clusters: **stroma overproduction** and **DC subtype imbalance**.

---

<!-- _class: two-col -->

# LOO Misspecification Decomposition

![h:420](../figures/sbi_baseline_sa97/loo_predictive.png)

**What it measures:** Computes the Mahalanobis distance D² of the observation from the training distribution, then removes each observable one at a time. The "influence" = D²_full − D²_without_j tells us how much each observable contributes to the joint discrepancy.

Unlike prior predictive p-values (marginal), this captures **multivariate structure** -- observables that are individually OK but jointly problematic.

**Top drivers** (D²_full = 143.5):

| Observable | ΔD² | % total |
|---|---|---|
| cdc1_fraction_of_dc | **36.5** | 25.4% |
| tumor_glucose_ratio | **25.4** | 17.7% |
| tumor_pO2_baseline | **19.5** | 13.6% |

glucose and pO2 have marginal p > 0.1 but their **joint** relationship with DC observables drives misspecification.

---

# Boundary Piling

**What it measures:** For each parameter, what fraction of posterior mass lies in the outer 5% of the prior range? If >20%, the posterior is "pushing against the wall" -- the data wants values outside what the prior allows.

10 parameters flagged:

| Parameter | Dir. | Piling | Meaning |
|---|---|---|---|
| f_cDC1 | ↑ | **93.7%** | More cDC1 fraction |
| k_APC_mat_cDC2 | ↑ | **87.8%** | Faster cDC2 maturation |
| k_APC_mat_cDC1 | ↓ | **84.8%** | Slower cDC1 maturation |
| k_O2_demand | ↑ | **73.3%** | Deeper hypoxia |
| k_glc_immune | ↓ | 35.0% | Less immune glucose use |
| k_psc_const | ↑ | 30.6% | Higher PSC activation |
| k_cell_clear | ↓ | 26.5% | Slower clearance |
| k_APC_mig | ↑ | 24.1% | Faster APC migration |
| k_MDSC_rec | ↑ | 22.4% | More MDSC recruitment |
| k_mAPC_death | ↑ | 20.1% | Faster mAPC death |

**DC biology is the strongest signal** (5 of top 10). **Action:** widen f_cDC1 prior (σ=0.3 → 0.6).

---

# Posterior vs Prior (Top 13 Parameters)

![h:520](../figures/sbi_baseline_sa97/posterior_vs_prior.png)

---

<!-- _class: two-col -->

# Posterior Correlations

![h:400](../figures/sbi_baseline_sa97/posterior_correlations.png)

**What it measures:** Pearson correlation between posterior samples across all parameter pairs. Strong correlations (|r| > 0.5) reveal **structural non-identifiabilities** -- parameter combinations the data can't distinguish.

**7 strong pairs:**

| Param 1 | Param 2 | r |
|---|---|---|
| k_CD4_death | k_cell_clear | **+0.91** |
| k_vas_Csec | k_vas_deg | **+0.86** |
| k_M2_pol | k_M1_pol | +0.69 |
| k_Treg_death | k_apCAF_Treg | +0.67 |
| k_MDSC_rec | k_MDSC_death | +0.64 |
| k_psc_act_apCAF | k_apCAF_death | +0.56 |
| k_Mac_rec | k_Mac_death | +0.53 |

All **production/degradation pairs** with positive correlation. Data constrains *steady-state levels* (ratios) but not *turnover rates*.

---

<!-- _class: two-col -->

# Learning Curve (Sample Size Scaling)

![h:350](../figures/sbi_baseline_sa97/learning_curve.png)

**What it measures:** Retrain the NPE at 10%, 20%, …, 100% of the training data. If R² keeps rising, we need more simulations. If it plateaus, the bottleneck is elsewhere.

**Saturates at ~1500 sims:**

| N | Med R² | R² > 0.5 |
|---|---|---|
| 256 | 0.004 | 1 |
| 513 | 0.054 | 3 |
| 1026 | 0.063 | 7 |
| 1540 | 0.091 | 8 |
| 2053 | 0.084 | 9 |
| 2567 | 0.085 | 9 |

**More simulations won't help.** The bottleneck is information content of 30 snapshot observables about 97 parameters -- not sample size.

---

<!-- _class: two-col -->

# Seed Stability (5 Seeds)

![h:350](../figures/sbi_baseline_sa97/seed_stability.png)

**What it measures:** Retrain the NPE with 5 different random seeds, using the same data. If results vary a lot, the posterior is unstable and we'd need ensembling or more data.

Median R² std across seeds: **0.012**

| Parameter | R² (mean ± std) |
|---|---|
| pO2_50 | 0.923 ± 0.045 |
| k_psc_activation_apCAF | 0.826 ± 0.003 |
| k_cell_clear | 0.737 ± 0.008 |
| k_M2_pol | 0.719 ± 0.003 |
| APC0_T | 0.595 ± 0.013 |

Well-recovered parameters are very stable (std < 0.025). **Seed instability is not a concern.** Ensembling unnecessary.

---

<!-- _class: two-col -->

# Approximate Posterior Predictive Check

![h:400](../figures/sbi_baseline_sa97/posterior_predictive_check.png)

**What it measures:** For each posterior sample θ_i, find its k nearest neighbors in the training set and use their simulation outputs as a proxy for "what would the model predict given this posterior?" Compare predicted distributions to real observations. No new simulations needed.

**21/30 in 90% CI, 9 failures:**

| Observable | Obs | 90% CI |
|---|---|---|
| cdc1_fraction_of_dc | 0.81 | [0.10, 0.43] |
| psc_activation_ratio | 0.57 | [0.91, 1.00] |
| tam_to_cdc1_ratio | 4.0 | [27, 1159] |
| collagen1_protein | 9.8 | [65, 310] |
| stromal_fraction | 0.67 | [0.94, 1.00] |

Same observables that fail prior predictive also fail PPC. Posterior **can't rescue** structural mismatch.

---

# What the Diagnostics Tell Us

| Problems | Strengths |
|---|---|
| **Stroma module too aggressive**: stromal_fraction, collagen, PSC activation all fail | **Posteriors are stable**: seed std = 0.012 |
| **cDC1 fraction structurally wrong**: observed 0.81 exceeds all 5000 sims | **8 well-identified params** with clear biological signatures |
| **Most parameters unidentifiable**: only 8/97 from 30 snapshot observables | **Coherent biological picture** from boundary piling |
| **7 non-identifiable pairs**: production/degradation degeneracies | **21/30 observables pass PPC** |
| **Learning curve saturated**: more sims won't help | **Diagnostic infrastructure** in place for iteration |

---

# Next Steps

### Immediate
1. **Reparameterize 7 correlated pairs** as (steady-state, turnover) → ~90 effective params
2. **Widen priors** for f_cDC1 (σ=0.3 → 0.6), k_O2_demand, k_APC_mat_cDC1/cDC2
3. **Fix ~20 negative-R² parameters** at prior medians → ~77 params

### Medium-term
4. **Investigate cdc1_fraction_of_dc**: model structural change to APC subtype balance
5. **Address stromal_fraction mismatch** (z = −6.4): fibroblast module structural issue
6. **Add perturbation observables**: time-course or treatment-response data to break degeneracies

### Not needed
- ~~More simulations~~ (learning curve saturated at 1500)
- ~~Ensemble methods~~ (seed stability is excellent)

---

# Backup: Posterior Pairs (Top 6)

![h:520](../figures/sbi_baseline_sa97/posterior_pairs_top6.png)

---

# Backup: SBC Calibration ECDF

**What it measures:** For each held-out test case, compute the percentile rank of the true θ in the posterior. If the posterior is well-calibrated, these ranks should be Uniform(0,1). KS test detects deviations. Gray band = expected noise.

![h:380](../figures/sbi_baseline_sa97/calibration_ecdf.png)

<div class="small">8/97 parameters fail KS test at p < 0.05. Top reject: CCL2_50 (KS=0.123, p=0.0003).</div>

---

# Backup: Z-Score vs Contraction

**What it measures:** Z-score = (posterior mean − true) / posterior std. Should be ~N(0,1). Contraction = 1 − (posterior variance / prior variance). High contraction → the data is informative. Near zero → posterior ≈ prior (network learned nothing).

![h:400](../figures/sbi_baseline_sa97/z_score_contraction.png)
