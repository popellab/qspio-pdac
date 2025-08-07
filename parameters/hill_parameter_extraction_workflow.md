# Hill Parameter Extraction Prompt (EC50, IC50; h fixed to 1)

## Goal

Extract Hill parameters from dose–response data using per-replicate nonlinear least squares in R, with the Hill coefficient fixed to 1 for stability in sparse datasets.

---

## Inputs

- **PARAMETER_TO_EXTRACT**: Specify EC50 or IC50 and whether it's activating or inhibitory.
- **MODEL_CONTEXT**: Describe how the Hill term appears in the model (e.g., H(x) = x / (EC50 + x) or y = EC50 / (EC50 + x)).
- **PRIMARY_STUDY**: Provide citation and exact figure/table used.
- **STUDY_FILES**: Attach digitized dose-response values or tables.

---

## Critical Requirements

- ✅ **Fit each biological replicate independently**
  - Sample size = number of replicate fits (not data points)
- ❌ **Do not normalize to observed min/max**
  - Use raw response values as fractions in [0,1]
- ⚠️ **If normalization is unavoidable**, use ratio models that preserve EC50/IC50 (see below)
- 🔒 **Fix Hill coefficient = 1**
  - Only fit variable Hill coefficients if ≥5–6 concentrations spanning both flanks
- 📈 **Report**:
  - Mean and SE on log₁₀ scale
  - 95% CI by back-transform
  - Parameter in original or converted units
  - Optional: mg/mL ↔ nM (with MW)

---

## Choosing the Model Form

- **Activating response** (e.g., T cell killing increases with dose):
  ```
  y = x / (EC50 + x)
  ```
- **Inhibitory response** (e.g., T cell killing decreases with ECM):
  ```
  y = IC50 / (IC50 + x)
  ```

---

## R Code Workflow

### A. Input Data

```r
# Input concentrations and replicate responses
concentrations <- c(...)           # e.g., c(1, 4)
responses_mat  <- rbind(
  c(...),  # replicate 1
  c(...),  # replicate 2
  c(...)   # replicate 3
)

# Optional: molecular weight (g/mol) for unit conversion
MW_gmol <- NA  # e.g., 300000 for collagen; set NA if not converting
```

---

### B. Fit Each Replicate (Hill coefficient h = 1)

#### (i) Activating model: y = x / (EC50 + x)

```r
x <- concentrations
stopifnot(ncol(responses_mat) == length(x))

ec_vec <- apply(responses_mat, 1, function(y) {
  fit <- nls(y ~ x / (EC50 + x),
             start = list(EC50 = median(x)),
             algorithm = "port",
             lower = 0.001, upper = 1e3)
  coef(fit)[["EC50"]]
})
```

#### (ii) Inhibitory model: y = IC50 / (IC50 + x)

```r
x <- concentrations
stopifnot(ncol(responses_mat) == length(x))

ic_vec <- apply(responses_mat, 1, function(y) {
  fit <- nls(y ~ IC50 / (IC50 + x),
             start = list(IC50 = median(x)),
             algorithm = "port",
             lower = 0.001, upper = 1e3)
  coef(fit)[["IC50"]]
})
```

---

### C. Summary Statistics (Mean and SE on log10 scale)

```r
param_vec <- ec_vec  # or ic_vec
n <- length(param_vec)

param_mean <- mean(param_vec)
se_log10   <- sd(log10(param_vec)) / sqrt(n)
fold95     <- 10^(1.96 * se_log10)
ci95       <- c(param_mean / fold95, param_mean * fold95)

list(
  mean_param = param_mean,
  se_log10   = se_log10,
  ci95       = ci95,
  fold_change_95CI = fold95
)
```

---

### D. Optional: Unit Conversion (e.g., mg/mL → nM)

```r
if (!is.na(MW_gmol)) {
  param_vec_nM <- (param_vec / MW_gmol) * 1e9
  mean_param_nM <- mean(param_vec_nM)
}
```

---

## Ratio Model (Optional - Only if Normalizing Across Runs)

Inhibitory form:

```
R(x) = y(x)/y(x₀) = (IC50 + x₀)/(IC50 + x)
```

```r
x0 <- 1
i0 <- which(x == x0)

ic_vec <- apply(responses_mat, 1, function(y) {
  R <- y / y[i0]
  fit <- nls(R ~ (IC50 + x0) / (IC50 + x),
             start = list(IC50 = median(x)),
             algorithm = "port",
             lower = 0.001, upper = 1e3)
  coef(fit)[["IC50"]]
})
```

---

## Reporting Template

### Parameter Extraction Summary

- **Parameter**: EC50 (activating) or IC50 (inhibitory)
- **Hill Coefficient**: Fixed at 1
- **Sample Size**: N = [number of replicates]
- **Mean (linear)**: [value] [units]
- **SE (log10)**: [value]
- **95% CI (linear)**: [lower, upper]
- **Fold-change (95% CI)**: ×[fold]
- **Unit Conversion**: [optional, mg/mL → nM using MW = ___]
- **Exclusions or Notes**: [any dropped fits, justifications]
