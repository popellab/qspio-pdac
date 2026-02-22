# NPE Diagnostics and Calibration Assessment

**Date:** 2026-02-22
**Context:** NPE trained on 2567 sims (97 params, 30 observables), baseline_no_treatment scenario
**Key result:** MMD p = 0.008; median R² = 0.075; 13 params with boundary piling; 1 observable out of range

---

## 0. Summary Dashboard

| Metric | Value | Assessment |
|--------|-------|------------|
| Training samples | 2567 (from 5000 raw, 49% NaN rate) | Below O(d²)=9409 rule of thumb |
| Parameters | 97 (of 177 total, SA-significant) | |
| Observables | 30 calibration targets | |
| MMD p-value | 0.008 | Misspecified |
| Recovery R² median | 0.075 | Poor — most params not individually recoverable |
| Recovery R² > 0.5 | 8 / 97 | Only ~8% well-recovered |
| KS calibration rejects (p<0.05) | 11 / 97 | ~11% miscalibrated |
| Boundary piling (>20%) | 13 / 97 | Prior misspecification for ~13% |
| Observables out of range | 1 / 30 (cdc1_fraction_of_dc) | |

---

## 1. Parameter Recovery (R²)

Recovery R² measures how well the NPE can recover true parameter values from simulated data. Only 8 of 97 parameters have R² > 0.5.

### Well-recovered parameters (R² > 0.5)

| Parameter | R² | Contraction | Role |
|-----------|-----|------------|------|
| pO2_50 | 0.963 | 0.948 | O2 half-saturation — controls hypoxia threshold |
| k_psc_activation_apCAF | 0.837 | 0.771 | apCAF activation rate |
| k_cell_clear | 0.734 | 0.674 | Dead cell clearance rate |
| k_M2_pol | 0.722 | 0.649 | M1→M2 polarization rate |
| APC0_T | 0.599 | 0.515 | Baseline APC density in tumor |
| k_Mac_rec | 0.568 | 0.457 | Macrophage recruitment |
| k_ECM_myCAF_sec | 0.547 | 0.369 | ECM secretion by myCAFs |
| k_Treg_death | 0.521 | 0.303 | Treg death rate |

These are parameters that strongly influence observable outputs and have identifiable effects. pO2_50 is by far the best-recovered, consistent with hypoxia being a dominant axis in the model.

### Poorly-recovered parameters (R² < 0)

| Parameter | R² | Contraction |
|-----------|-----|------------|
| k_stroma_support | -0.052 | -0.264 |
| CCL2_50 | -0.038 | -0.201 |
| TGFbase | -0.035 | -0.265 |
| IL12_50 | -0.034 | -0.301 |
| glc_50_C | -0.025 | -0.353 |
| k_CD8_pro | -0.024 | -0.227 |
| k_iCAF_death | -0.024 | -0.329 |
| k_Treg | -0.019 | -0.300 |
| k_NK_kill | -0.015 | -0.315 |
| k_myCAF_death | -0.015 | -0.308 |
| k_CCL2_deg | -0.015 | -0.223 |
| CD28_CD8X_50 | -0.015 | -0.334 |
| k_C1_death | -0.014 | -0.119 |
| k_CCL2_sec | -0.013 | -0.290 |
| k_IL10_sec | -0.012 | -0.218 |

Negative R² means the posterior median is worse than simply predicting the prior mean. Negative contraction means the posterior is *wider* than the prior — the NPE is adding noise rather than learning. This likely reflects:
1. **Insufficient training data** (2567 << 9409) — network hasn't seen enough examples
2. **Weak sensitivity** — these parameters may not meaningfully affect the 30 observables (some may have passed SA screening by chance)
3. **Degeneracies** — multiple parameter combinations produce similar outputs

### Interpretation

The median R² of 0.075 is low but expected given the sample-to-dimension ratio (2567/97 ≈ 26, far below the ~97 needed per the O(d²) rule). The 8 well-recovered parameters are the ones with strong, unique signatures in the observables. The ~20 negative-R² parameters are effectively unidentifiable from these data — the NPE provides no information beyond the prior for them.

---

## 2. Calibration (SBC/ECDF)

SBC calibration checks whether posterior credible intervals have correct coverage. If well-calibrated, the rank of the true value in the posterior should be Uniform(0,1).

### Parameters failing KS test (p < 0.05)

| Parameter | KS statistic | KS p-value |
|-----------|-------------|-----------|
| pO2_50 | 0.126 | 0.0002 |
| CCL2_50 | 0.121 | 0.0005 |
| k_IL2_sec | 0.109 | 0.002 |
| k_apCAF_Treg | 0.103 | 0.004 |
| CXCL12_50_Texcl | 0.099 | 0.007 |
| k_MDSC_rec | 0.093 | 0.014 |
| n_Treg_clones | 0.092 | 0.015 |
| k_Treg_death | 0.091 | 0.017 |
| k_psc_const | 0.082 | 0.041 |
| k_MDSC_death | 0.081 | 0.045 |
| k_APC_mat_cDC2 | 0.080 | 0.050 |

11 of 97 parameters show significant miscalibration. Notably, **pO2_50** has both the highest R² (0.963) and the worst calibration (KS=0.126) — the NPE recovers it accurately but with slightly miscalibrated credible intervals. This is a classic sign of overconfident posteriors for well-identified parameters, likely exacerbated by limited training data.

The KS band width at n_test=285 is 1.36/√285 ≈ 0.081, so parameters with KS < 0.08 are within the expected noise band.

---

## 3. Coverage Check

1 of 30 observables falls outside the training simulation range:

| Observable | Observed | Training range | z-score |
|-----------|----------|---------------|---------|
| cdc1_fraction_of_dc | 0.810 | [0.012, 0.760] | +5.58 |

Several observables are technically in-range but deep in the tails:

| Observable | z-score | Note |
|-----------|---------|------|
| psc_activation_ratio | -6.39 | Model nearly always produces high activation |
| stromal_fraction | -6.38 | Model produces much higher stroma than observed 0.668 |
| cancer_cell_density_baseline | +4.24 | Dynamic cellularity formula; obs=996, mean=72 |
| cdc1_fraction_of_dc | +5.58 | Out of range |
| cd8_exhausted_fraction | +1.92 | Moderate tail |
| treg_fraction_cd4 | -1.56 | Model produces more Treg/CD4 than observed |

The extreme z-scores for **stromal_fraction** (-6.38) and **psc_activation_ratio** (-6.39) are the most likely drivers of the MMD misspecification. The model overwhelmingly produces stroma-dominated tumors (mean stromal fraction 0.984 vs observed 0.668), suggesting the fibroblast/ECM module is too aggressive or the cancer growth module too weak at baseline.

---

## 4. Boundary Piling

Parameters where >20% of posterior mass concentrates in the outer 5% of prior range. 13 parameters flagged:

| # | Parameter | Direction | Piling % | Prior [lower, median, upper] | Biological meaning |
|---|-----------|-----------|----------|-------------------------------|---------------------|
| 1 | `k_O2_demand` | upper | 97.3% | [0.030, **0.12**, 0.487] | Deeper tumor hypoxia |
| 2 | `k_APC_mat_cDC1` | lower | 92.1% | [0.493, **2.0**, 8.110] 1/day | Slower cDC1 maturation |
| 3 | `f_cDC1` | upper | 80.0% | [0.110, **0.2**, 0.364] | More cDC1 relative to cDC2 |
| 4 | `k_APC_mat_cDC2` | upper | 78.0% | [0.370, **1.5**, 6.083] 1/day | Faster cDC2 maturation |
| 5 | `k_psc_const` | upper | 46.2% | [2.7e5, **2e6**, 1.5e7] | Higher constitutive PSC activation |
| 6 | `k_cell_clear` | lower | 40.5% | [0.014, **0.1**, 0.739] 1/day | Slower clearance (inert at diagnosis) |
| 7 | `k_MDSC_death` | lower | 39.4% | [0.017, **0.07**, 0.284] 1/day | Longer MDSC survival |
| 8 | `k_lac_Csec` | lower | 36.1% | [1.2e-7, **5e-7**, 2.0e-6] | Less lactate production |
| 9 | `k_MDSC_rec` | upper | 35.6% | [8631, **35000**, 141932] | More MDSC recruitment |
| 10 | `k_glc_immune` | lower | 31.9% | [0.005, **0.02**, 0.081] | Less immune glucose consumption |
| 11 | `TGFb_50_APC` | lower | 27.8% | [0.017, **0.07**, 0.284] nM | DCs more sensitive to TGFb |
| 12 | `k_glc_tumor` | lower | 22.3% | [0.020, **0.15**, 1.108] | Less tumor glucose consumption |
| 13 | `k_ECM_myCAF_sec` | lower | 21.8% | [2.6e-7, **1.0e-6**, 4.2e-6] | Less ECM secretion by myCAFs |

### Biological interpretation

The posterior paints a coherent picture of the PDAC TME:

**Hypoxia is the dominant axis** (#1): k_O2_demand piles at 97.3% — the strongest signal of all. The model wants deeper hypoxia than the prior allows, consistent with PDAC being one of the most hypoxic solid tumors.

**Myeloid immunosuppression dominates** (#7, #9): More MDSCs via both higher recruitment and longer survival. Two independent parameters pushing in the same direction.

**DC biology is rebalanced** (#2, #3, #4, #11): More cDC1 fraction but slower cDC1 maturation, faster cDC2 maturation, stronger TGFb suppression. Net effect: more immature cDC1 in tumor (present but functionally impaired), while cDC2 maturation drives Treg priming. Consistent with the "immune desert" phenotype.

**Metabolic axes are modulated** (#1, #8, #10, #12): Deeper hypoxia but less lactate, less immune glucose depletion, and less tumor glucose consumption. The model wants HIF-driven effects (M2 polarization, VEGF) but finds the direct metabolic impairment channels too strong at prior medians.

**Stroma is tuned down** (#5, #13): Higher PSC activation but less ECM secretion — the model wants more activated fibroblasts but less matrix deposition. This may relate to the stromal_fraction mismatch (model produces 0.984 vs observed 0.668); the posterior is pushing ECM down to try to reduce stroma dominance, but can't push far enough within prior bounds.

### Action items

- **Widen `k_O2_demand` prior** — 97.3% piling is extreme; the data strongly wants values above the current upper bound
- **Widen `f_cDC1` prior** — sigma = 0.3 is the tightest of all 97 params; increase to 0.5-0.7
- **Investigate stromal_fraction mismatch** — z = -6.38 suggests the fibroblast/ECM module fundamentally overproduces stroma. This may require model structural changes, not just prior widening
- **Consider fixing `k_cell_clear`** — the clearance switch is inactive at diagnosis; this parameter adds noise without information
- **Consider reparameterizing MDSC pair** as steady-state density + turnover rate

---

## 5. Misspecification (MMD)

MMD misspecification test p-value: **0.008** (significant at 0.05).

The observed data is unlikely under the model's prior predictive distribution. The most likely drivers (from coverage z-scores):

1. **stromal_fraction** (z = -6.38): Model produces mean 0.984 vs observed 0.668
2. **psc_activation_ratio** (z = -6.39): Model produces mean 0.972 vs observed 0.575
3. **cancer_cell_density_baseline** (z = +4.24): Observed 996 vs model mean 72
4. **cdc1_fraction_of_dc** (z = +5.58): Out of range entirely

### Localization approaches (not yet run)

**Per-observable prior predictive p-values** — cheapest, identifies which observables the model can't reproduce:
```python
for i, name in enumerate(observable_names):
    obs_val = obs_values[i]
    train_vals = x_train_raw[:, i]
    p_lower = (train_vals <= obs_val).mean()
    p_upper = (train_vals >= obs_val).mean()
    p_val = 2 * min(p_lower, p_upper)
    if p_val < 0.05:
        print(f"  {name}: prior predictive p={p_val:.4f}")
```

**Leave-one-out MMD** — drop each observable, re-run MMD. If dropping observable j makes p > 0.05, that observable drives the signal.

**Posterior predictive checks** — re-simulate from posterior samples on HPC for proper validation.

---

## 6. Comparison with Classical SimBiology Calibration

### What we're doing (SBI/NPE)

| Aspect | SBI approach |
|--------|-------------|
| **Method** | Amortized neural posterior estimation — train once, condition on any observation instantly |
| **Likelihood** | Implicit (likelihood-free) — no need to specify p(x\|θ), learned from simulations |
| **Output** | Full joint posterior p(θ\|x) over 97 parameters simultaneously |
| **Cost** | Upfront: ~5000-10,000 forward simulations + minutes of NN training. Per-observation: milliseconds |
| **Calibration targets** | 30 observables matched simultaneously |
| **Uncertainty** | Full posterior distributions with correlations between parameters |

### Classical SimBiology approaches

#### a. `sbiofit` (optimization-based)

| Aspect | sbiofit |
|--------|--------|
| **Method** | Nonlinear least-squares or MLE optimization (e.g., `nlinfit`, `fminsearch`, `lsqnonlin`) |
| **Likelihood** | Explicit — assumes Gaussian residuals (or user-specified error model) |
| **Output** | Point estimate θ* + asymptotic covariance matrix (Hessian-based CIs) |
| **Cost** | Requires many forward simulations per fit (~100-1000 iterations × N_params evaluations) |
| **Scaling** | Poorly with dimension — 97 params would require massive compute per patient |
| **Uncertainty** | Local approximation only — Gaussian around the mode, misses multimodality and nonlinear correlations |

**Key limitation:** `sbiofit` finds a single mode. For a 97-parameter model with multiple plausible parameter regimes (e.g., immune-hot vs immune-cold tumors), it will find one and miss the others. The Hessian-based CIs assume the posterior is approximately Gaussian near the mode, which is rarely true for biological models.

#### b. `sbiopso` / particle swarm optimization

| Aspect | PSO |
|--------|-----|
| **Method** | Global optimization via particle swarm |
| **Output** | Point estimate (global optimum) |
| **Uncertainty** | None — purely an optimizer |

Better than `sbiofit` at avoiding local optima, but still produces a single point estimate with no uncertainty quantification.

#### c. Population approaches (NLME / Monolix-style)

| Aspect | NLME |
|--------|------|
| **Method** | Nonlinear mixed-effects modeling — population mean + inter-individual variability |
| **Likelihood** | Explicit parametric (typically lognormal random effects) |
| **Output** | Population parameters (fixed effects) + variance components (random effects) |
| **Scaling** | Requires individual-level longitudinal data (not just summary statistics) |

Not directly applicable here because our calibration targets are population-level summary statistics (medians, fractions), not individual patient time-courses.

### Why SBI is the right choice here

1. **Likelihood-free:** Our observables involve complex derived quantities (cell densities from IHC cross-sections, dynamic cellularity, stromal fractions). Writing an explicit likelihood for these is intractable — SBI sidesteps this entirely.

2. **Simultaneous calibration:** We match 30 observables at once. `sbiofit` would need a carefully weighted composite objective function; SBI learns the joint relationship naturally.

3. **Full posterior:** We get the complete joint distribution over 97 parameters, revealing correlations (e.g., k_PDGF_sec and k_myCAF_prolif are likely anticorrelated — both increase stroma but through different mechanisms). `sbiofit` gives at best a Gaussian approximation around one mode.

4. **Amortization:** Once trained, we can instantly condition on different observed datasets (e.g., different patient subgroups, different studies) without re-fitting. Classical methods require a full optimization run for each new dataset.

5. **Population-level targets:** Our targets are summary statistics from cohorts (n=40-444), not individual patient data. SBI handles this naturally; classical approaches would need a hierarchical/population model layer on top.

### What classical methods do better

1. **Interpretability of the objective:** `sbiofit` minimizes a clear, inspectable objective (weighted sum of squared residuals). SBI's loss function (negative log-probability of the normalizing flow) is less directly interpretable.

2. **Small parameter sets:** For ≤10 parameters, `sbiofit` with multistart is often sufficient and more straightforward to set up. SBI's overhead (simulation budget, NN architecture choices) isn't justified for low-D problems.

3. **Individual patient fitting:** If you have longitudinal data per patient and want patient-specific parameters, `sbiofit` (or NLME) is more natural than SBI, which is designed for amortized inference across a population.

4. **Convergence guarantees:** Optimization has well-understood convergence criteria. SBI's convergence is assessed empirically (SBC, MMD, recovery plots) — there's no theorem guaranteeing the posterior is correct.

---

## 7. Next Steps

1. **Investigate stromal_fraction mismatch** — z = -6.38 is the most extreme signal; the fibroblast/ECM module may need structural changes
2. **Widen priors** for top boundary-piling parameters (k_O2_demand, f_cDC1, k_APC_mat_cDC1/cDC2)
3. **Run LOO-MMD** to identify which observables drive the misspecification
4. **Generate more simulations** on HPC (target 10K valid) with rejection sampling constraint
5. **Retrain NPE** on larger dataset — expect R² median to improve substantially
6. **Consider reducing parameter set** — the ~20 negative-R² parameters may be unidentifiable noise; fixing them at prior medians would reduce dimensionality
7. **Posterior predictive simulation** — re-simulate from posterior samples to validate calibration quality

---

## Appendix: Diagnostic Files

All numerical results saved to `figures/sbi_baseline_sa97/diagnostics/`:

| File | Contents |
|------|----------|
| `summary.json` | Scalar metrics and training metadata |
| `recovery_r2.csv` | R² per parameter (97 rows) |
| `z_score_contraction.csv` | Z-score mean/std/median and contraction per parameter |
| `calibration_ks.csv` | KS statistic and p-value per parameter |
| `coverage.csv` | Observed vs training range per observable |
| `boundary_piling.csv` | Piling fraction, side, bounds per parameter |