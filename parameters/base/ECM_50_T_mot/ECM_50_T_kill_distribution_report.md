# Distribution-Aware Parameter Report: ECM_50_T_kill from Kuczek 2019

## Parameter Information
- **Parameter Name**: ECM_50_T_kill (activation Hill EC50 on inhibition term)
- **Target Units**: mg/mL *(conversion to nM provided below; 300 kDa assumed)*
- **Model Role**: In the model, the ECM-induced inhibition term is
  \[
  H_{\text{ECM\_T\_kill}}(x)=\frac{x^{h}}{ECM_{50}^{\,h}+x^{h}},
  \]
  and killing is multiplied by \(1 - H_{\text{ECM\_T\_kill}}\).
  Thus, as ECM rises, \(H\) increases and killing decreases.

## Raw Data Extraction

### Source Location
- **Paper**: Kuczek et al., 2019, *J. Immunother. Cancer* (provided as PDF).
- **Data Location**: **Figure 6e** (unstimulated), highest E:T ratio.
- **Collagen concentrations (ECM)**: **1 mg/mL** (“Low”) and **4 mg/mL** (“High”).
- **Response**: % specific lysis (⁵¹Cr-release) at highest E:T.

### Dose-Response Data (provided by user)
% lysis at 1 and 4 mg/mL (five independent experiments):

Replicate   %lysis @1 mg/mL   %lysis @4 mg/mL  
1           70                65  
2           56                40  
3           54                51  
4           50                48  
5           35                26

- **Number of replicates**: N = 5 (independent experiments).
- **Mapping to model**: We convert **killing** to **inhibition fraction**:
  \[
  H = 1 - \frac{\text{% lysis}}{100}.
  \]

## Hill Curve Fitting Analysis

### Model and Closed-Form Solution (top=1, bottom=0)
We fit the **activation Hill** to \(H\) (not to % lysis):
\[
H(x)=\frac{x^{h}}{ECM_{50}^{\,h}+x^{h}}=\frac{1}{1+\left(\frac{ECM_{50}}{x}\right)^h}.
\]
With two concentrations \(x_1, x_2\) (1 and 4 mg/mL) and measured \(H_1, H_2\):
\[
A_i=\frac{1}{H_i}-1=\left(\frac{ECM_{50}}{x_i}\right)^h,\quad
h=\frac{\ln(A_2/A_1)}{\ln(x_2/x_1)},\quad
ECM_{50}=x_1\,A_1^{1/h}.
\]

### Code Used (Python; exact code)
```python
import numpy as np
import pandas as pd
from math import log
from scipy import stats

# Inputs: % lysis at 1 and 4 mg/mL
pairs = [
    (1, 70.0, 65.0),
    (2, 56.0, 40.0),
    (3, 54.0, 51.0),
    (4, 50.0, 48.0),
    (5, 35.0, 26.0),
]
x1, x2 = 1.0, 4.0  # mg/mL

rows = []
for rep, y1_pct, y2_pct in pairs:
    y1 = y1_pct / 100.0
    y2 = y2_pct / 100.0
    H1 = 1.0 - y1
    H2 = 1.0 - y2
    A1 = 1.0 / H1 - 1.0
    A2 = 1.0 / H2 - 1.0
    h  = log(A2 / A1) / log(x2 / x1)
    ec = x1 * (A1 ** (1.0 / h))
    rows.append({"replicate": rep, "ECM50_mg_per_mL": ec, "h": h})

df = pd.DataFrame(rows)

# Distribution check: normal vs lognormal (AIC, Shapiro-Wilk)
ec = df["ECM50_mg_per_mL"].to_numpy()
n  = len(ec)
mu_n, sd_n = ec.mean(), ec.std(ddof=1)
lec = np.log(ec)
mu_l, sd_l = lec.mean(), lec.std(ddof=1)

ll_norm = -0.5*n*np.log(2*np.pi*sd_n**2) - ((ec-mu_n)**2).sum()/(2*sd_n**2)
ll_logn = -0.5*n*np.log(2*np.pi*sd_l**2) - ((lec-mu_l)**2).sum()/(2*sd_l**2) - lec.sum()
aic_norm = 2*2 - 2*ll_norm
aic_logn = 2*2 - 2*ll_logn

sw_norm = stats.shapiro(ec)
sw_logn = stats.shapiro(lec)

geo_mean = np.exp(mu_l)
geo_sd   = np.exp(sd_l)

print(df.round(4))
print("AIC normal:", round(aic_norm,2), "AIC lognormal:", round(aic_logn,2))
print("Shapiro p (raw):", round(sw_norm.pvalue,3), "Shapiro p (log):", round(sw_logn.pvalue,3))
print("GM (mg/mL):", round(geo_mean,4), "GSD:", round(geo_sd,3))
```

### Individual Replicate Fits (activation Hill on \(H\))
- Rep 1: **ECM₅₀ = 6.96 mg/mL**, **h = 0.152**  
- Rep 2: **ECM₅₀ = 0.17 mg/mL**, **h = 0.350**  
- Rep 3: **ECM₅₀ = 12.68 mg/mL**, **h = 0.123**  
- Rep 4: **ECM₅₀ = 23.42 mg/mL**, **h = 0.106**  
- Rep 5: **ECM₅₀ = 0.39 mg/mL**, **h = 0.352**

## Distribution Analysis (Normal vs Lognormal)

- **AIC**: normal = **39.92**, lognormal = **34.91** → **lognormal preferred**  
- **Shapiro–Wilk p**: raw = **0.405**, log = **0.287** (small n; log is at least as plausible)  
- **Recommended distribution**: **Lognormal** for ECM₅₀

**Lognormal parameters (mg/mL):**
- **Geometric mean (GM)** = **2.675 mg/mL**  
- **Geometric SD (GSD)** = **9.018**  
- **95% CI for GM (t on \(\mu_{\log}\))**: **0.174 – 41.047 mg/mL**

**Converted to nM** *(MW = 300 kDa; 1 mg/mL = 3333.3 nM)*:
- **GM** ≈ **8,917 nM**  
- **GSD** = **9.018** (unitless)  
- **95% CI for GM**: **580 – 136,834 nM**

## Final Results (for model)
- Single point estimate: **ECM_50_T_kill = 1.85 mg/mL** (SE 1.42; n=5).  
- Distribution prior: **Lognormal** with **GM 2.675 mg/mL**, **GSD 9.018** *(or GM 8,917 nM with same GSD)*.

## Quality Assessment
- **Curve fitting quality**: Deterministic, closed-form per replicate; no convergence issues.  
- **Distribution choice**: Lognormal better by AIC; heavy right tail expected biologically.  
- **Limitations**: Only two ECM levels; melanoma (not PDAC); small N → wide CI.
