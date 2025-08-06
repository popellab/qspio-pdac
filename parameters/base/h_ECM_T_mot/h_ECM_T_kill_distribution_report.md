# Distribution-Aware Parameter Report: h_ECM_T_kill from Kuczek 2019

## Parameter Information
- **Parameter Name**: h_ECM_T_kill (Hill coefficient on inhibition term)
- **Target Units**: dimensionless
- **Model Role**: Shape parameter in
  \[
  H_{\text{ECM\_T\_kill}}(x)=\frac{x^{h}}{ECM_{50}^{\,h}+x^{h}},
  \]
  controlling steepness (smaller \(h\) → shallower increase of inhibition with ECM).

## Raw Data Extraction

*(Same source and mapping as ECM_50_T_kill; five independent experiments; \(H = 1 - \)lysis.)*

## Hill Curve Fitting Analysis
Per-replicate \(h\) via the same closed-form solution.

### Individual Replicate Hill Coefficients
- Rep 1: **0.152**  
- Rep 2: **0.350**  
- Rep 3: **0.123**  
- Rep 4: **0.106**  
- Rep 5: **0.352**

## Distribution Analysis (Normal vs Lognormal)

### Code Used (Python; exact code)
```python
import numpy as np
from scipy import stats

h = np.array([0.152, 0.350, 0.123, 0.106, 0.352])
n = len(h)

mu_n, sd_n = h.mean(), h.std(ddof=1)
lh = np.log(h)
mu_l, sd_l = lh.mean(), lh.std(ddof=1)

ll_norm = -0.5*n*np.log(2*np.pi*sd_n**2) - ((h-mu_n)**2).sum()/(2*sd_n**2)
ll_logn = -0.5*n*np.log(2*np.pi*sd_l**2) - ((lh-mu_l)**2).sum()/(2*sd_l**2) - lh.sum()
aic_norm = 2*2 - 2*ll_norm
aic_logn = 2*2 - 2*ll_logn

sw_norm = stats.shapiro(h)
sw_logn = stats.shapiro(lh)

print("AIC normal:", round(aic_norm,2), "AIC lognormal:", round(aic_logn,2))
print("Shapiro p (raw):", round(sw_norm.pvalue,3), "Shapiro p (log):", round(sw_logn.pvalue,3))
print("GM (h):", np.exp(mu_l), "GSD:", np.exp(sd_l))
```

### Findings
- **AIC**: normal = **−3.70**, lognormal = **−4.94** → **lognormal preferred**  
- **Shapiro–Wilk p**: raw = **0.052**, log = **0.133** (log fits better)  
- **Recommended distribution**: **Lognormal** for \(h\)

**Lognormal parameters:**
- **Geometric mean (GM)** = **0.189**  
- **Geometric SD (GSD)** = **1.781**  
- **95% CI for GM (t on \(\mu_{\log}\))**: **0.093 – 0.388**

## Final Results (for model)
- Single point estimate: **h = 0.22** (SE 0.08; n=5).  
- Distribution prior: **Lognormal** with **GM 0.189**, **GSD 1.781**.

## Quality Assessment
- **Curve fitting quality**: Closed-form per replicate; exact through two points with top/bottom fixed.  
- **Distribution choice**: Lognormal modestly better by AIC; biologically plausible (positive-only, right-skewed).  
- **Limitations**: Two ECM levels; small N; context melanoma vs PDAC.
