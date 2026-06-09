---
marp: true
theme: default
paginate: true
size: 16:9
math: mathjax
style: |
  section {
    font-size: 24px;
  }
  h1 {
    font-size: 38px;
    color: #1a5276;
  }
  h2 {
    font-size: 30px;
    color: #2c3e50;
  }
  section.title {
    text-align: center;
    display: flex;
    flex-direction: column;
    justify-content: center;
  }
  section.title h1 {
    font-size: 46px;
  }
  section.title h2 {
    font-size: 26px;
    color: #666;
    font-weight: normal;
  }
  table {
    font-size: 19px;
  }
  img {
    display: block;
    margin: 0 auto;
  }
  .small {
    font-size: 18px;
  }
  .green { color: #1e8449; font-weight: bold; }
  .cap {
    font-size: 18px;
    color: #555;
    display: block;
    width: 100%;
  }
  .footnote {
    font-size: 14px;
    color: #888;
    position: absolute;
    bottom: 24px;
  }
---

<!-- _class: title -->

# PDAC Immunotherapy QSP Model

## Calibration status and recent structural changes

Lab meeting · 2026-06-09

---

# Status

- The model of the PDAC tumor and immune system under GVAX + nivolumab **reproduces the
  measurements** we collected from the literature: tumor and immune cell densities,
  cell-type ratios, cytokine levels, and their changes with treatment.
- The measurements it previously missed are **now matched**, after a set of mechanism
  corrections (this cycle).
- Remaining work is **validation and write-up**, not further fitting.

---

# How the model is calibrated: two kinds of evidence

The model has a **few hundred unknown parameters** (secretion rates, killing rates,
sensitivities, thresholds). They are constrained by **two different kinds of evidence**:

- **Submodel targets**: the in-vitro / ex-vivo bench experiments (an EC50, a killing rate)
  that each constrain **a small subset of parameters** through a small isolated submodel. Each sets a
  **data-informed range** for its parameter, before any patient data is seen.
- **Calibration targets**: the **whole-model observables** (densities, ratios, cytokines,
  treatment changes) the **assembled model** must reproduce. These **can't be tied to one
  parameter**, only to the model as a system.

The two enter the calculation differently: the **submodel targets** set the **starting
ranges**; the **calibration targets** **update** them.

---

# From submodel targets to the prior

Each submodel target is a **self-contained experiment**: a small forward model with its own
likelihood. Targets that **share parameters** are inferred **jointly**; the parameter–target
graph splits into **small independent components** (1–10 parameters), each fit by **exact MCMC**.

- **Within** a component, parameters are estimated **together**, so real **correlations** are kept.
- Components that **share no data** are **independent by construction**.

We recombine the per-component posteriors into a **single joint prior**: a **best-fit marginal**
per parameter (lognormal, gamma, …) plus a **Gaussian copula** for the **within-component
correlations**. Parameters with **no submodel target** keep a **default literature range**.

So the in-vitro evidence, **values and correlations**, is **baked into the prior** *before* any
patient data is seen. The full-model step then only does the **remaining** work: reconcile the
**assembled system** with the whole-model observables.

---

# Fitting the whole model: neural posterior estimation

The model is a **stochastic simulator with no tractable likelihood**: we can't write down
$p(\text{data} \mid \text{parameters})$, so MCMC and gradient fitting are off the table. We use
**neural posterior estimation**:

1. **Simulate.** Draw **~30,000** parameter sets from the **submodel-target prior**; run the
   **full model** on each to get its predicted observables.
2. **Add measurement noise** to every simulated observable, from a **per-target empirical
   noise model** (next slide). This teaches the network that data are **noisy measurements**,
   so **wider-uncertainty targets constrain the posterior less**.
3. **Train a normalizing flow** (a **masked autoregressive flow, MAF**) as a conditional
   density estimator $q(\text{parameters} \mid \text{observables})$: maximize the
   log-probability of each true parameter set given its noised observables, over all 30,000 pairs.
4. **Evaluate the trained flow once at the real measured values** → the posterior.

---

# Measurement error, explicitly

Each calibration target ships a **bootstrap**: the **sampling distribution of its observed
statistic**, built by the target's own code from the paper's reported mean / SD / n. That
bootstrap **is** the measurement noise: it carries the real **skew, tails, and physical bounds**,
with no Gaussian assumption.

**Default (empirical).** For each simulated draw we **convolve** the predicted value $x$ with a
residual resampled from that bootstrap $\{b_j\}$ (median $\tilde b$):

- positive quantities (densities, concentrations): **multiplicative**, $x_{\text{noisy}} = x \cdot b_j / \tilde b$;
- otherwise: **additive**, $x_{\text{noisy}} = x + (b_j - \tilde b)$.

**Fallback (parametric).** No bootstrap → classify the **95% CI** by asymmetry: **lognormal**
$x\,e^{\mathcal N(0,\sigma)}$ if skewed, **Gaussian** $x + \mathcal N(0,\sigma)$ if symmetric,
with a $1/\sqrt{n}$ standard-error rescale.

The **same** noise model is applied when we score consistency, so a prediction counts as
consistent only relative to that measurement's **real error bar** (the green panels later).

---

# What comes out: the posterior

- The output is a **probability distribution over the parameters**, **not a single best fit**:
  the **submodel-target ranges** **updated** by how well the whole model reproduces the
  **calibration targets**.
- The calibration targets are **only informative enough to pin down a handful** of parameters;
  the rest **stay anchored by the submodel targets** (more on this later).
- We **keep that whole distribution** and push **every draw** through the model, so each
  prediction carries a **calibrated error bar**, not a single curve.

---

# What the model is fit to

| | Target type | Examples | Count |
|---|---|---|---|
| **Calibration** | Tumor & immune composition | CD8 / Treg / macrophage / CAF densities, ratios | **~50** |
| **targets** | Cytokines | IL-10, IL-6, TGF-β, collagen | (full-model) |
| (whole model) | Treatment change | CD8 expansion, MDSC change after GVAX+nivo | targets |
| **Submodel targets** | In-vitro reaction rates | individual parameters from bench experiments | **126** |

Every target is **extracted with maple** and **traceable to a specific paper** (DOI/PMID) with
its own error bar. The **submodel targets** constrain many parameters **directly**, independent
of the **calibration-target** (whole-model) data.

---

# Before and after: baseline tumor microenvironment

![h:415](../figures/sbi_fsyn_30k_maf/ppc_grid_baseline.png)

<span class="cap">One panel per measurement (**28 baseline targets**). **Gray** = model range **before** calibration, **green** = **after** (measurement error folded in), **orange** = the measured distribution, black line = its value. Panels are **ordered by how much calibration improved the fit** (largest first). All <span class="green">28 / 28</span> consistent.</span>

---

# Before and after: treatment response (GVAX, GVAX+nivo)

![h:415](../figures/sbi_fsyn_30k_maf/ppc_grid_treatment.png)

<span class="cap">**26 treatment-arm targets** at day 21; same coloring and ordering. The largest gains are the immune-activation readouts (CD8 expansion, exhaustion, IFN-γ). All <span class="green">26 / 26</span> consistent.</span>

---

# Before and after: clinical progression

![h:330](../figures/sbi_fsyn_30k_maf/ppc_grid_clinical.png)

<span class="cap">**7 clinical-progression targets**; same coloring and ordering. All <span class="green">7 / 7</span> consistent.</span>

---

# Under a stricter check, 7 sit slightly outside

The grids include each measurement's error bar, and all 61 are consistent. A **stricter
check** ignores the error bar and asks whether the model's range lands on the value itself:
**54 of 61** do. The 7 that don't:

| Measurement | What it is | Why it's outside |
|---|---|---|
| tumor shrinkage (both arms) | an **expectation we set**, not a measurement | no tumor-size data in this set to fit |
| MDSC ↑, exhaustion ↑, CAF persistence | **soft directional** expectations | wide error bars, no hard data |
| IL-10 level | a **real measurement** | model overlaps it; off the central value |

**Six of the seven** are directional placeholders we wrote ourselves, not patient
measurements, scored loosely by design. The one **real measurement (IL-10)** sits within the
model's range; its central value depends on an uncertain unit conversion. The **measured
targets are essentially all matched**.

---

# Parameter identifiability

- A few hundred parameters and a few dozen patient measurements means the patient data
  alone **cannot set every parameter uniquely**. This is true of any model at this scale.
- **126 submodel targets** set their parameters directly from in-vitro data.
- For the rest, rather than assert a single value, we keep the **full set of plausible
  parameter values** and report the resulting **spread** in every prediction.
- The output is therefore a **prediction with an error bar**, not a single curve.
- This is a **data limit, not a network limit**: larger flows (neural spline, 192-wide)
  **overfit**, and a **small MAF** generalized best. The bottleneck is **parameter degeneracy**
  (only ~8 of ~235 parameters move the same observables), not network capacity.

---

# How we actually got here

![w:960](narrative_timeline.png)

<span class="cap">Calibration was not one pass. We **built a large model, scoped it down, anchored** the parameters to bench data, then spent months separating **real structural defects** from bugs, bad data, and misleading diagnostics. The next three slides cover acts III–VI.</span>

---

# Where the misfits came from

When the calibrated model missed a target, the cause was usually **not the biology**. More
often it was one of these:

- Anchoring parameters to bench data turned up inherited values **50–280× off**, and a few
  cited to the **wrong paper**.
- Several apparent "missing biology" gaps were **our own errors**:
  - the vaccine looked inert partly because the simulated protocol **left out the trial's
    low-dose cyclophosphamide**, given on day 6;
  - a stubborn stroma-vs-density tension was a **9.5× error in our density formula**; the data
    agreed once it was fixed;
  - **collagen** filled the tumor to a fixed point that physically **excluded dendritic
    cells**, an emergent effect rather than a tuning error.

---

# The diagnostics were often wrong

Several of the tools we used to locate model errors gave **confident but wrong** answers:

- **"top-driver" attribution** blamed an innocent parameter we chased for **weeks**;
- **conflict scores** between two measurements turned out to be artifacts of **cell-count
  magnitude**, not biological tension;
- a single-point **trace** landed in a pathological corner and declared a **whole pathway
  dead**, which we later retracted.

Much of the later work was building **checks on the diagnostics themselves**. The rule we
settled on: confirm any "the model is wrong here" verdict with a **forward simulation**, ask
whether the **data can reach the target** at all, and only then decide whether to change the
model, change the data, or accept the gap.

---

# Inside the misspecification audit

After each fit, an audit scores every target (**unreachable / conflicting / fine**) from a
**sensitivity matrix** that captures how each measurement responds to each parameter:

![w:1000](../figures/sbi_fsyn_30k_maf/jacobian_heatmap.png)

<span class="cap">Rows = measurements, columns = parameters, color = sensitivity (production fit). A **few columns** drive **most rows**, so the audit's pairwise "conflict" score is dominated by that **shared signal**: removing the one dominant shared direction (65% of the variance) cut the **12 flagged conflicts to 3**; the other 9 were shared-mode aliasing, not biology.</span>

---

# Falsifying a flagged conflict

The conflict score compares **forward sensitivities** (how each target responds to the
parameters). What a target actually **needs** is the opposite map, the parameter move that
corrects it, which comes from the **Jacobian inverse**. So the forward cosine is only a
**screen**; the real test is to overlay the actual posterior draws.

![w:840](conflict_overlay.png)

<span class="cap">Both pairs were flagged as conflicting (cosine ≈ −1 / −0.5). In the real posterior cloud the targets are **not in tension**: they move **together** (r = +1.0 / +0.2) and stay jointly inside their intervals. The audit's own verdict agrees: resolve as **target overlap**, leave the model unchanged.</span>

---

# The triage that worked

A flagged conflict is a **hypothesis, not a verdict**. Before changing anything, each one goes
through a fixed chain (from the debugging runbook):

1. **Reachability first.** Is the joint corner actually narrow (far fewer draws land there than
   independence predicts), or just a flagged correlation? Only the narrow case can be structural.
2. **Falsify the score.** Overlay actual posterior draws on the two-target plane. If they are
   **uncorrelated** despite a strong conflict score, the score was a phantom.
3. **Counterfactual sweep.** Move the proposed driver and a **control** parameter: the driver
   should shift both targets, the control neither.
4. **One knob or distributed?** Would widening a single prior open the corner, or is the
   compensation spread across many parameters (which points to a **structural** fix)?

Only after this do we **widen a prior, drop or replace a target, or change the model**.

---

# Late lessons

- The growth rate had been **inflated about 6×** to compensate for a carrying-capacity equation
  that **could not reach a clinical tumor size**. That inflation was why treatment could never
  shrink anything, and a **structural defect** like this cannot be tuned away.
- The patient data constrains only **about 8 of 235 parameters**, and a **smaller network fit
  better** than a larger one. The rest of the parameters are held by the **in-vitro anchors**.
- The last remaining miss (**IL-10**) was **left as is**: the model overlaps it, it passes the
  consistency check, and its central value rests on an uncertain unit conversion.

---

# Structural changes: growth, T cells, checkpoints

**Growth and carrying capacity**
- **C_cap0 carrying-capacity floor** + growth-rate de-inflation: the ~6× inflated growth that
  blocked any treatment response is gone; the tumor reaches clinical size at a real doubling time.

**T-cell priming and expansion**
- **IL-2 niche correction**: the division signal now uses the **local pocket** concentration,
  not the dilute lymph-node average (detail next slide).
- **CD4 Th given its own MHC-II antigen axis**; removed a redundant antigen gate and an
  expansion double-count on CD8.

**Checkpoint and exhaustion**
- **anti-PD-1 reinvigoration of exhausted CD8**: nivolumab's mechanism of action, now represented.
- **TGF-β killing-gate floor** (partial antagonist, not a full shut-off); fixed a double-counted
  exhausted-CD8 decay.

---

# Structural changes: trafficking, stroma, cytokines, drug

**Trafficking and the GVAX cascade**
- **Vascular-access gating (H_vasc)** on T-cell entry into the hypovascular tumor.
- **GVAX DC maturation** licensed by **DAMP / HMGB1** rather than GM-CSF; mature-APC migration
  split into cross-priming (cDC1) and MHC-II (cDC2) routes.

**Myeloid suppression**
- **M2 TAM arginase**: a direct suppression route on CD8.

**Cytokine sources and EC50s**
- **IL-10 and IL-6 source diversification**: each now has several producing cell types, not one.
- **Context-specific TGF-β and IL-10 EC50s** (activation vs polarization vs chemoresistance).

**Stroma and drug**
- **Subtype-specific CAF carrying capacities** and a simplex parameterization of CAF fractions.
- **Cyclophosphamide effect compartment** to sustain Treg depletion to the day-21 readout.

---

# IL-2 and T-cell expansion

The data show CD8 T cells expanding **~6-fold** after GVAX+nivo; the model managed only
**~1.4-fold**.

T-cell division is driven by **IL-2**, which acts in **local pockets ~0.1 mm across** where
its concentration is high. The model was using the **whole-lymph-node average**
concentration, which is **thousands of times lower**, so the division signal was
**effectively off**.

The correction uses the **local** pocket concentration for the division step only (the
average is still correct for IL-2 consumption). The pocket-to-average ratio is set by
**measured pocket sizes** (Oyler-Yaniv 2017), not a free parameter. CD8 expansion now
reaches the **measured range** without disturbing the other targets.

---

# Limitations

- The **exact tumor response to treatment is not pinned down**: this dataset has no
  neoadjuvant tumor-size time course, so that target is set by an expectation rather than
  data. The model's modest response is consistent with treatment-resistant PDAC but is
  not constrained by a measurement.
- **No held-out validation yet.** Everything so far is fitting to the available data.
- Most parameters are set by **priors and in-vitro data**, not the patient data.

---

# Next steps: validate and write up

The calibration is a **complete unit**: a corrected, SBI-calibrated neoadjuvant GVAX±nivo PDAC
model. Before any platform build:

- **hold back a subset** of targets, calibrate on the rest, predict the held-out ones;
- predict the **independent Lutz 2014** readouts the model never fit (TLA prevalence
  **33/39 vs 0/54**, CD8 / Treg densities);
- cross-check composition against **public PDAC single-cell data** (Peng 2019, Steele 2020);
- **patient-outcome predictions** with calibrated error bars, then **write-up**.

---

# Then: virtual populations and a frozen reference

- **Virtual populations** via **hierarchical SBI**: infer the population mean and the
  between-patient spread, then sample virtual patients. The `hierarchical_sbi_workflow.py`
  starting point needs real work for the current parameter set and observables.
- **Model freeze**: once the scope is final, lock the structure and priors and run a large
  campaign (**100k+ simulations**) to train and promote one **canonical reference posterior**.
- **All downstream work runs on that frozen reference**: clinical predictive uncertainty,
  virtual-patient cohorts, scenario predictions, sensitivity.

---

# Later: the full platform trial, in stages

The expensive infrastructure already exists (mechanistic model, SBI, long-horizon engine,
codegen), so building out the **Heumann 2023** platform trial is **additive and stageable**:

- **Stage 1.** Add **urelumab (CD137 agonist)** / Arm C at the day-21 endpoint; validate against
  Heumann's primary endpoint (intratumoral CD8+CD137+: **3.72 / 0.18 / 27.9%**). Small.
- **Stage 2.** **Surgical resection** + the **adjuvant** vaccine cycles, run to long horizon,
  predicting **per-arm DFS / OS** (medians 13.9 / 15.0 / 33.5; 23.6 / 27.0 / 35.6 mo).
- **Stage 3.** **SOC chemo** (gemcitabine, FOLFIRINOX) ± chemoradiation. Heaviest; last.

**Throughout**: **tertiary lymphoid aggregates (TLAs)** as the GVAX priming niche, the mechanism
Lutz 2014 validates.

---

<!-- _class: title -->

# Summary

The model **reproduces the measured PDAC and immunotherapy data**. The previous gaps are
**fixed or understood**, and the recent changes were mechanism corrections.

Remaining work is **validation and write-up**.

---

<!-- _class: title -->

# Backup

## Complete mathematical description

---

# Two-stage Bayesian calibration

The central object is the **posterior** $p(\theta \mid \text{data})$ over all QSP parameters
$\theta$. We build it in two stages so that each data type is used where it is informative.

$$
\underbrace{\text{literature / in-vitro data}}_{\text{Stage 1: submodel targets}}
\;\Longrightarrow\;
\pi(\theta)
\;\Longrightarrow\;
\underbrace{\text{full-model + clinical data}}_{\text{Stage 2: NPE}}
\;\Longrightarrow\;
p(\theta \mid x_{\text{obs}})
$$

- **Stage 1:** self-contained submodels, differentiable, exact **NUTS MCMC** → a joint prior
  $\pi(\theta)$ (marginals + copula).
- **Stage 2:** the full simulator $f(\theta)$ and aggregate observables, **neural posterior
  estimation** → the posterior we use for predictions.

<span class="cap">Notation: $\theta$ = parameters; $D_t$ = data for submodel target $t$; $g_t$ = target $t$'s forward model; $f$ = full QSP simulator; $x$ = vector of full-model observables.</span>

---

# Stage 1: submodel-target likelihood

Each target $t$ has a **self-contained forward model** $g_t(\theta_t)$ (algebraic or a small ODE)
mapping a parameter subset $\theta_t$ to the measured observable. The reported statistic is
bootstrapped and a marginal data density $\hat p_t$ is fit by **AIC**.

In log space the likelihood is a relevance-inflated Gaussian:

$$
\log y_t^{\text{obs}} \;\sim\; \mathcal N\!\Big(\log g_t(\theta_t),\;\; s_t^2 + \sigma_{\text{trans},t}^2\Big)
$$

where $s_t$ is the bootstrap data sigma and $\sigma_{\text{trans},t}$ **downweights** less
translatable sources, computed from an **8-axis relevance rubric** and applied *inside* the
likelihood (not post hoc):

$$
\sigma_{\text{trans},t} \;=\; \max\Big(\sqrt{\sum_{a=1}^{8} \sigma_a^2},\; 0.15\Big)
$$

<span class="cap">8 axes: indication match, species, measurement directness, source quality, TME compatibility, perturbation type, temporal resolution, experimental system.</span>

---

# Stage 1: components, copula, pooling

**Component decomposition.** The parameter–target graph is sparse; it splits into connected
components $C_1,\dots,C_K$ (1–10 params each), each sampled **exactly** by NUTS:

$$
p\big(\theta_{C_k} \mid \{D_t\}_{t \in C_k}\big) \;\propto\; p_0(\theta_{C_k}) \prod_{t \in C_k} \mathcal L_t(\theta_{C_k})
$$

**Recombination into the joint prior:** best-AIC marginals $F_i$ joined by a per-component
Gaussian copula $\mathcal C_k$; untouched parameters fall through to CSV priors:

$$
\pi(\theta) \;=\; \Big[\,\prod_{k} \mathcal C_k\big(\{F_i\}_{i \in C_k}\big)\Big] \;\times\; \prod_{j \,\notin\, \cup C_k} p_{\text{CSV}}(\theta_j)
$$

Cross-component correlations are **zero by construction** (block-diagonal copula).

**Hierarchical pooling** within a biological group $G$ (e.g. all killing rates):
$\;k_{\text{base}} \sim \text{LogNormal}(\mu,\sigma),\;\; k_i = k_{\text{base}}\,e^{\delta_i},\;\; \delta_i \sim \mathcal N(0,\tau).$

---

# Stage 2: neural posterior estimation

The Stage-1 joint prior $\pi(\theta)$ (copula, in log space) is the **prior** for amortized NPE.

1. Draw $\theta^{(n)} \sim \pi$, simulate $x^{(n)} = f(\theta^{(n)})$ (full QSP test statistics);
   drop solver-failure NaNs. A **restriction classifier** $r(\theta)\approx P(\text{valid}\mid\theta)$
   rejects blow-up draws before they hit the simulator.
2. Apply a fixed **Gaussian-copula transform** $T$ mapping each observable to standard normal,
   and inject the **measurement noise** model on $x$.
3. Train a conditional density estimator (a **masked autoregressive flow**) $q_\phi$ by maximizing

$$
\max_{\phi}\; \mathbb E_{\theta \sim \pi,\; x \sim p(x\mid\theta)} \big[\, \log q_\phi\big(\theta \mid T(x)\big) \,\big]
$$

4. The posterior is one forward pass at the observed data: $\;p(\theta \mid x_{\text{obs}}) \approx q_\phi\big(\theta \mid T(x_{\text{obs}})\big).$

<span class="cap">Amortized, single-round NPE: trained once over the prior, evaluated at $x_{\text{obs}}$. A small MAF generalized best (degeneracy-limited, not capacity-limited).</span>

---

# The estimator: masked autoregressive flow

$q_\phi$ is a **normalizing flow**: a complex density written as an **invertible map** from a
simple base (standard normal $z$). **Autoregressive** = each coordinate is transformed using only
the **preceding** ones; **masking** (MADE) enforces this in a single network pass.

Conditioned on the observation $x$, each parameter coordinate maps to a latent:

$$
z_i = \big(\theta_i - \mu_i(\theta_{<i},\, x)\big)\, e^{-\alpha_i(\theta_{<i},\, x)}
$$

with shift $\mu_i$ and log-scale $\alpha_i$ produced by the network. The Jacobian is **triangular**,
so the log-density is **exact and cheap**:

$$
\log q_\phi(\theta \mid x) = \log \mathcal N(z;\, 0, I) \;-\; \sum_i \alpha_i(\theta_{<i},\, x)
$$

- **Stack** a few such transforms (with coordinate permutations between) for expressivity.
- Training maximizes $\sum_n \log q_\phi(\theta^{(n)} \mid x^{(n)})$: **exact likelihood, no sampling**
  in the training direction. Density eval ($\theta\to z$) is one pass; drawing samples ($z\to\theta$) is sequential.

<span class="cap">Production: a **small MAF** (≈3 transforms, 64 hidden units); larger flows overfit (degeneracy-limited).</span>

---

# Stage 2: measurement-noise model

For observable $i$ with simulated column $x$ and observed bootstrap $\{b_j\}$ (median $\tilde b$):

$$
x_{\text{noisy}} =
\begin{cases}
x \cdot b_j / \tilde b, & b_j, x > 0 \quad\text{(multiplicative; positivity-respecting)}\\[4pt]
x + (b_j - \tilde b), & \text{otherwise (additive)}
\end{cases}
\qquad j \sim \text{Unif}\{1,\dots,M\}
$$

The bootstrap is the observed statistic's **own sampling distribution** (from the target's
`distribution_code`), so its skew, tails, and bounds are reproduced with no parametric family.

**Parametric fallback** (no bootstrap), chosen by CI95 asymmetry:

$$
x_{\text{noisy}} = x\,e^{\,\mathcal N(0,\sigma)} \;\;(\text{lognormal})
\qquad\text{or}\qquad
x_{\text{noisy}} = x + \mathcal N(0,\sigma) \;\;(\text{Gaussian}),
\qquad \sigma \leftarrow \sigma/\sqrt{n}
$$

<span class="cap">Diagnostics (contraction $1-\sigma_{\text{post}}/\sigma_{\text{prior}}$, SBC rank ECDF, posterior-predictive p-values) and the consistency check use this **same** noise model.</span>
