# Hierarchical Simulation-Based Inference for Virtual Patient Generation

*Methods writeup — statistical model, reparameterization, and inference.*

## 1. Overview and notation

We seek a **population** of virtual PDAC patients: a distribution over the
mechanistic model's parameter vector that, when simulated, reproduces not only the
central tendency of a clinical cohort but also its **inter-patient dispersion**.
This is a hierarchical inference problem — we infer the parameters of a population
distribution (hyperparameters) rather than a single patient's parameters — from
**cohort-level summary statistics** (medians and interquartile ranges), which is
the form clinical/experimental data typically takes.

Let $M=\sum_s \#\{\text{observables in }s\}$ be the total number of cohort targets
($M\approx 60$); $P\approx262$ is the number of parameters.

| Symbol | Space | Meaning |
|---|---|---|
| $\theta$ | $\mathbb{R}^P$ | QSP model parameter vector |
| $\phi=\log\theta$ | $\mathbb{R}^P$ | log-parameters; inference operates here |
| $s$ | $\mathbb{Z}$ | treatment scenario (baseline, GVAX, GVAX+nivo, …) |
| $g_{s,i}$ | $\mathbb{R}^P\!\to\!\mathbb{R}$ | forward map to observable $i$ under scenario $s$ |
| $x_{s,i}=g_{s,i}(\theta)$ | $\mathbb{R}$ | simulated observable value for one patient |
| $y_{s,i}=\operatorname{asinh}(x_{s,i}/c_{s,i})$ | $\mathbb{R}$ | asinh-standardized observable |
| $\mu$ | $\mathbb{R}^P$ | population center |
| $\Sigma$ | $\mathbb{R}^{P\times P}$ | population covariance (log-space) |
| $V=[v_1,\dots,v_P]$ | $\mathbb{R}^{P\times P}$ | reparameterization basis; columns $v_k\in\mathbb{R}^P$ |
| $\sigma_{u,k}$ | $\mathbb{R}$ ($\sigma_u\in\mathbb{R}^P$) | population spread along direction $v_k$ |
| $z$ | $\mathbb{R}^P$ | standard-normal latent, one per patient |
| $K$ | $\mathbb{Z}$ | number of inferred spread directions |
| $J_{s,i}$ | $\mathbb{R}^{1\times P}$ | observable Jacobian at the center |
| $N_{s,i}$ | $\mathbb{Z}$ | real published sample size for target $(s,i)$ |
| $T(\psi),\ T^\star$ | $\mathbb{R}^{2M}$ | simulated / observed cohort summary vector |
| $\psi$ | $\mathbb{R}^{P+K}$ | inference target $(\mu,\ \log\sigma_{u,1:K})$ |

## 2. The Bayesian hierarchy: likelihood, prior, and posterior

The model is a **hierarchical Bayesian** model. Every component below belongs to
one of the two standard Bayesian pieces — the **likelihood** (the assumed
data-generating process) or the **prior** (belief about the unknowns before data).
Simulation-based inference (§8) is the *computational method* used to obtain the
posterior, not a different inferential paradigm. Because two of the model's
components are Gaussian and sit at *different* levels, we make the assignment
explicit up front.

**Three levels.**

| Level | Component | Distribution | Bayesian role |
|---|---|---|---|
| 1 | Observation model | $T^\star = \operatorname{summarize}\{g(\theta^{(j)})\} + \text{noise}$ | likelihood |
| 2 | Population (random effects) | $\log\theta \sim \mathcal{N}(\mu,\Sigma)$ | likelihood |
| 3 | Hyperprior | $\mu \sim \mathcal{N}(m,\tau_\mu)$, $\ \sigma_u \sim \text{LogNormal}$ | prior |

The unknown we infer is the **hyperparameter**
$\psi = (\mu,\ \{\sigma_{u,k}\}_{k\le K})$. Levels 1–2 together define the
likelihood of the cohort summaries given $\psi$; level 3 is the prior on $\psi$.

**The population Normal is likelihood, not prior.** Level 2,
$\log\theta\sim\mathcal{N}(\mu,\Sigma)$, is the *random-effects distribution* — the
assumed distribution of patients within a population characterized by $\psi$. It
enters the likelihood, exactly analogous to the Gaussian noise assumption in
ordinary regression. It is a *structural modeling choice*, and its restrictiveness
(unimodal, elliptical, two-moment; §3.1) is a property of the likelihood, not of
the prior. The only Gaussians that are *priors* are the level-3 distributions over
$(\mu,\sigma_u)$.

**The posterior.** Marginalizing the patient-level parameters,

$$
p(\psi \mid T^\star) \;\propto\; p(T^\star \mid \psi)\, p(\psi),
\qquad
p(T^\star\mid\psi) = \int p(T^\star\mid\theta)\,p(\theta\mid\psi)\,d\theta,
\tag{$\ast$}
$$

with $p(\theta\mid\psi)$ the level-2 population Normal and $p(\psi)$ the level-3
hyperprior. This is an ordinary Bayesian posterior. The reparameterization (§6)
merely changes the coordinates of $\Sigma$ *inside* level 2; the identifiability
analysis (§5) characterizes which coordinates of $\psi$ the likelihood
$p(T^\star\mid\psi)$ can actually update.

**Implicit likelihood.** $p(T^\star\mid\psi)$ is intractable — the integral in
$(\ast)$ runs over patient parameters through the QSP simulator (or its emulator)
and a nonlinear summary, with no closed form. We therefore never evaluate it.
Neural posterior estimation (§8.2) instead *learns* $q_\eta(\psi\mid T)\approx
p(\psi\mid T)$ from forward-simulated pairs $(\psi\sim\text{prior},\
T\sim\text{likelihood})$, targeting the same posterior $(\ast)$. This is
**likelihood-free / simulation-based Bayesian inference**: the forward model *is*
the likelihood, sampled rather than evaluated.

A consequence worth stating for §3.1 and §5: if level 2 were given extra shape
parameters (skewness, mixture weights) that the median/IQR summaries cannot inform,
their posterior would simply return the level-3 prior — the data would not update
them. The modeling choices below (Gaussian population, low-rank $\Sigma$) are the
ones whose parameters the summaries can constrain, not an abandonment of the
Bayesian treatment.

## 3. Hierarchical population model (level 2)

Each patient is a draw of log-parameters from a multivariate Gaussian population:

$$
\phi \;\sim\; \mathcal{N}\!\left(\mu,\ \Sigma\right),
\qquad
\theta = \exp(\phi).
$$

The lognormal form keeps parameters positive and matches the multiplicative scale
on which rate constants and concentrations vary. The population is fully specified
by the center $\mu$ and covariance $\Sigma$.

Estimating a dense $\Sigma$ ($\sim P^2/2$ free entries) from cohort summaries is
hopeless. The naive reduction is a **diagonal** covariance,
$\Sigma = \mathrm{diag}(\omega_1^2,\dots,\omega_P^2)$, giving one spread $\omega_k$
per parameter. As shown in §5 this per-parameter spread is structurally
non-identifiable from median/IQR summaries. We therefore adopt a **low-rank
reparameterization** (§6): $\Sigma$ is diagonal in a fixed orthonormal basis $V$,

$$
\Sigma \;=\; V\,\mathrm{diag}\!\left(\sigma_{u,1}^2,\dots,\sigma_{u,P}^2\right)V^{\top},
$$

and a patient is generated as

$$
\boxed{\;\phi \;=\; \mu \;+\; V\,(\sigma_u \odot z),\qquad z\sim\mathcal{N}(0,I_P)\;}
\tag{1}
$$

i.e. $\phi = \mu + \sum_k \sigma_{u,k}\, z_k\, v_k$: each basis direction contributes
an independent Gaussian increment of magnitude $\sigma_{u,k}$. Only the top $K$
directions' spreads are inferred; the remaining $P-K$ ("sloppy") directions are
**marginalized** — held at their prior spread and redrawn per cohort (§6.4).

**Hyperparameters.** The inference target is

$$
\psi \;=\; \bigl(\underbrace{\mu_1,\dots,\mu_P}_{P\ \text{centers}},\ \underbrace{\log\sigma_{u,1},\dots,\log\sigma_{u,K}}_{K\ \text{spreads}}\bigr),
$$

so we infer $P$ per-parameter centers plus $K$ combination-direction spreads.

### 3.1 The distributional assumption

The lognormal population is a structural, likelihood-level choice (§2), and it is
deliberately parsimonious. Cohort median and IQR summaries (§4) are essentially a
**location and a scale** — a first and second moment — and carry almost no
information about skewness, multimodality, or tail weight. The Gaussian is the
**maximum-entropy** population consistent with those two moments: a richer family
(skew-normal, finite mixture, heavy-tailed) would add shape parameters the
summaries cannot inform, whose posteriors would merely return their priors (§2).
The assumption is restrictive, but *matched to the information content of the data*.

The one failure mode it cannot self-diagnose is genuine **patient subtypes** —
bimodality in parameter space. A single Gaussian cannot represent two modes, and
for virtual-patient *generation* it will populate the valley between them with
synthetic patients corresponding to no real patient. Two mitigations apply in
practice: the restriction classifier (§7.3) truncates the population to the viable
region, so the *generated* cloud is a truncated lognormal — potentially
non-Gaussian, even effectively bimodal; and the reparameterized covariance (§6) is
itself a stronger constraint on $\Sigma$ than Gaussianity. Relaxing the Gaussian
*honestly* would require richer summaries (the empirical sample distribution, or
additional order statistics) rather than a heavier-tailed family — with median/IQR
alone the extra shape is non-identifiable.

## 4. Observation model: cohort summaries at published sample size (level 1)

We observe, for each scenario $s$ and observable $i$, an empirical **median** and
**interquartile range (IQR)** measured on $N_{s,i}$ patients. The forward
simulation of the summary for a candidate $\psi$ mirrors this sampling:

1. Draw a patient pool $\{\theta^{(j)}\}_{j=1}^{n}$ from (1) with cohort
   hyperparameters $\psi$.
2. Reject non-viable patients via a restriction classifier $A(\theta)\in\{0,1\}$
   (§7.3); resample rejects.
3. Evaluate each scenario's observables, $x^{(j)}_{s,i} = g_{s,i}(\theta^{(j)})$.
4. For each target, subsample $N_{s,i}$ patients from the pool and compute the
   summary
   $$
   T_{s,i}(\psi) \;=\; \bigl(\operatorname{median}_j x^{(j)}_{s,i},\ \operatorname{IQR}_j x^{(j)}_{s,i}\bigr).
   $$

Step 4 is the **per-target-n** device: each target is summarized at its *own*
real sample size rather than a single global cohort size. This injects honest
finite-sample noise into the simulated IQR — a target measured on $N=6$ patients
carries a noisy, weakly-constraining IQR, while one measured on $N=700$ carries a
tight one — so the likelihood automatically down-weights small-sample targets when
constraining population spread. The full summary vector
$T(\psi) = \bigl(T_{s,i}(\psi)\bigr)_{s,i}$ concatenates all scenarios' targets.
Together with §3 this is the level-1–2 likelihood of $(\ast)$: a stochastic map
$\psi \mapsto T$, evaluated only by sampling.

The observed data $T^\star = (T^\star_{s,i})$ is the corresponding vector of
published medians and IQRs.

**Why this observation model is the crux.** The choice to observe a *cohort
summary* rather than per-patient readouts is what forces both the inference method
and the identifiability limits. Had we observed each patient's biomarkers $x_j^\star$
individually, this would be an ordinary hierarchical model: treat each patient's
$\theta_j$ as a latent variable and evaluate its likelihood
$p(x_j^\star\mid\theta_j)=\text{noise}(x_j^\star-g(\theta_j))$ with a single forward
solve per patient — expensive, but tractable via HMC with the $\theta_j$ augmented
as latents. Marginalizing the population is not itself the obstacle (one samples
the latents rather than integrating them). Two things break that tractability, both
consequences of summarizing:

1. A median/IQR is an **order statistic over the whole cohort**, coupling all
   patients nonlinearly, so the likelihood no longer factors into per-patient terms
   — the latent-augmentation route is unavailable. Evaluating $p(T^\star\mid\psi)$
   would require the distribution of that summary of $n$ latent patients pushed
   through the nonlinear simulator, which has no closed form. Hence the likelihood
   is implicit and we use SBI (§2, §8.2).
2. Collapsing the cohort to two moments **discards the per-patient information** that
   would reveal spread directly, leaving population dispersion visible only through
   aggregate median/IQR — the root of the identifiability collapse in §5 and the
   reason spread survives in only a few combination directions (§6, §9).

The cohort-summary observation model is therefore upstream of *both* the need for
SBI and the sloppiness of the spread; per-patient data would largely dissolve both.

## 5. Identifiability of population spread

Linearize the (asinh-standardized) observable $y_{s,i}=\operatorname{asinh}(x_{s,i}/c_{s,i})$
about the population center, with Jacobian row $J_{s,i}=\nabla_\phi y_{s,i}\big|_\mu$.
The cohort median of $y_{s,i}$ tracks $y_{s,i}(\mu)$ — so **medians identify the
center $\mu$**. The cohort variance, to leading order, is

$$
\operatorname{Var}[y_{s,i}] \;\approx\; J_{s,i}\,\Sigma\,J_{s,i}^{\top},
\qquad
\operatorname{IQR}_{s,i} \approx 1.349\sqrt{\operatorname{Var}[y_{s,i}]}.
\tag{2}
$$

Under the diagonal-in-parameter model $\Sigma=\mathrm{diag}(\omega^2)$,

$$
\operatorname{Var}[y_{s,i}] \;\approx\; \sum_{k} J_{s,i,k}^2\,\omega_k^2.
\tag{3}
$$

Equation (3) is the crux. Each observed IQR constrains only a **weighted sum of
the per-parameter variances**, with weights $J_{s,i,k}^2$. Stacking over the
$\sim\!60$ observables gives a linear system in the $P\!\approx\!262$ unknowns
$\omega_k^2$ whose design matrix $A_{(s,i),k}=J_{s,i,k}^2$ is severely
rank-deficient: sensitivities are highly correlated across parameters, so large
subspaces of $\{\omega_k^2\}$ leave every IQR unchanged. Empirically only $\sim\!3$
of $262$ per-parameter spreads recover. In the language of $(\ast)$: the likelihood
$p(T^\star\mid\psi)$ is nearly flat along most of the $\omega$-block of $\psi$, so
those coordinates' posteriors just return the prior. **The identifiable population
spread lives in a small number of linear combinations of parameters, not in
individual parameters.**

### 5.1 Center vs spread: why medians identify but IQRs do not

The center and the spread are read out through *different* design matrices. The
cohort median of $y_{s,i}$ is $\approx y_{s,i}(\mu)$, so
$\partial(\text{median}_{s,i})/\partial\mu_k = J_{s,i,k}$ — the **center design
matrix is $J$ itself**. The variance is $\sum_k J_{s,i,k}^2\,\omega_k^2$, so
$\partial\mathrm{Var}_{s,i}/\partial\omega_k^2 = J_{s,i,k}^2$ — the **spread design
matrix is the Hadamard square $A=J\odot J$**. Both are $M\times P$ and rank-capped
at $M$, but $A$ is strictly the more degenerate of the two, for two structural
reasons: squaring erases the *sign* diversity that makes rows of $J$ linearly
independent (sign-opposed observables collapse to the same row in $A$), and the
entries $J_{s,i,k}^2$ concentrate on the few stiff, high-$|J|$ columns, driving the
rows near-parallel. The spread is also a second-order ($O(\omega^2)$, sub-root)
signal versus the center's first-order one.

Measured on the current fitted Jacobian (same whitening for both, so only $J$ vs
$J\odot J$ differs):

| design | $\#\,\sigma>1\%$ | stable rank $\lVert X\rVert_F^2/\lVert X\rVert_2^2$ | participation ratio |
|---|---|---|---|
| center $J$ | 44 | 4.49 | 9.11 |
| spread $A=J\odot J$ | 33 | 1.81 | 3.05 |

The whitened singular spectra tell the story directly — the center decays gently
($1.00, 0.86, 0.68, 0.61,\dots$) while the spread falls off a cliff after the first
mode ($1.00, 0.41, 0.36, 0.31,\dots$). The spread design's stable rank $\approx 1.8$
quantitatively **predicts** the $\sim\!2$ recoverable spread directions found
empirically (§9); the center design's stable rank $\approx 4.5$ with $44$ modes
above the noise floor is why most parameter *centers* are pinned. Reparameterization
(§6) is the response to the spread row of this table, not the center row.

## 6. Reparameterization into identifiable spread directions

### 6.1 Construction

We precompute a fixed orthonormal basis $V$ ordered so that its leading columns are
the directions along which cohort summaries constrain spread, then infer spread
only in that leading subspace (§3, eq. 1). Under the rotated model, eq. (2)
becomes

$$
\operatorname{Var}[y_{s,i}] \;=\; \sum_{k}\sigma_{u,k}^2\,\bigl(J_{s,i}\cdot v_k\bigr)^2,
\tag{4}
$$

a weighted sum of **direction** variances $\sigma_{u,k}^2$ with weights
$(J_{s,i}\cdot v_k)^2$. The top-$K$ directions carry the signal and are inferred;
the tail is marginalized. This does not change the Bayesian model of §2 — it is a
coordinate choice for $\Sigma$ that makes the identifiable coordinates of the
$\psi$-posterior explicit and low-dimensional.

### 6.2 Choice of basis — two candidate Grams

The basis is obtained by eigendecomposing a noise-weighted sensitivity Gram. Two
constructions are available; they answer *different* questions and this distinction
is load-bearing.

**(a) Hadamard (squared-Jacobian) Gram.** For the *un-rotated* per-parameter model
(eq. 3), the design for the variances $\{\omega_k^2\}$ has rows $J_{s,i}\odot
J_{s,i}$ (elementwise square). The identifiable combinations of per-parameter
variances are the eigenvectors of

$$
H \;=\; \sum_{s,i} \frac{1}{\varsigma_{s,i}^2}\,\bigl(J_{s,i}\odot J_{s,i}\bigr)\bigl(J_{s,i}\odot J_{s,i}\bigr)^{\top}.
$$

This is the correct object for **ranking per-parameter variances**, but its leading
eigenvectors are near axis-aligned (they answer "which single parameters' spreads
are visible"), which is a mismatch for the rotated, correlated draw of eq. (1).

**(b) Plain sensitivity Gram.** Once spread is rotated (eq. 4), the relevant
weights are $(J_{s,i}\cdot v_k)^2$, whose natural basis is the eigenbasis of the
noise-weighted first-order sensitivity Gram

$$
G \;=\; \sum_{s,i} \frac{1}{\varsigma_{s,i}^2}\,J_{s,i}^{\top}J_{s,i}
\;=\; \tilde J^{\top}\tilde J,\qquad \tilde J_{s,i}=J_{s,i}/\varsigma_{s,i}.
$$

Its eigenvectors are the **principal sensitivity directions** — genuine
combination directions — and are the appropriate basis for the correlated-spread
model the generator actually uses. Both are implemented
(`compute_eigenbasis.py --gram {hadamard,plain}`); the plain Gram recovers more and
richer spread directions under marginalization (§9).

### 6.3 Noise weighting

The per-target weight $\varsigma_{s,i}$ combines the finite-sample sampling noise of
the IQR with a per-observable model-discrepancy floor. Under a Gaussian
within-cohort spread, $\operatorname{SE}(\mathrm{IQR}) \approx
1.573\,\sigma/\sqrt{N}$, so

$$
\varsigma_{s,i}^2 \;=\; \underbrace{\bigl(1.573\,\omega_0\,\lVert J_{s,i}\rVert/\sqrt{N_{s,i}}\bigr)^2}_{\text{finite-}N\text{ IQR noise}} \;+\; \underbrace{r_{s,i}^2}_{\text{model floor}},
$$

with reference spread $\omega_0=0.4$ and $r_{s,i}$ the residual std of the Jacobian
fit. The $1/\sqrt{N_{s,i}}$ factor makes the eigenbasis, like the inference,
respect each target's true sample size.

### 6.4 Marginalization of the sloppy complement

The tail directions $k>K$ are not fixed at zero — that would falsely assert the
population has no spread along them. Instead each cohort redraws them from the
prior spread, $\sigma_{u,k}\sim\text{LogNormal}(\log\bar\sigma_{u,k},\tau_\omega)$
for $k>K$, where $\bar\sigma_{u,k}$ is the spread of direction $k$ under the level-3
composite prior. This is the honest population model: the sloppy directions
contribute their full prior-width dispersion to every observable as background.
It is also the dominant limiter on how many directions recover (§9) — a wide prior
along sloppy directions injects background variance that can wash out weakly
constrained signal directions.

### 6.5 Choosing $K$, and the reach of the data

$K$ has no clean cutoff to read off. The Gram spectrum is a smooth ramp with no
spectral gap (§9), and — critically — $K$ **cannot** be chosen by a variance
criterion, because the population spread is *not ordered by identifiability*. The
per-direction population spread $\bar\sigma_{u,k}$ is nearly flat across directions,
and its largest values sit deep in the *sloppy tail* (the biggest single-direction
population variance is at direction $\sim\!167$ of $262$), not in the leading
identifiable directions. As a consequence the top-$K$ identifiable directions hold
only a small fraction of the population's total dispersion (prior-predictive pool,
plain Gram):

| $K$ | % of trace variance | % of off-diagonal (correlation) energy |
|---|---|---|
| 7 | 0.6 | 1.2 |
| 15 | 2.5 | 17 |
| 30 | 7.0 | 50 |
| 50 | 12 | 75 |

Roughly $149$ directions are needed to reach half the total population variance, and
the population is only weakly correlated to begin with (mean $|\rho|\approx0.01$,
max $\approx0.3$). The principled choice of $K$ is therefore by **recoverability**,
not variance: set $K$ to the number of directions the data can actually move off its
prior — the marginalization-aware recovery screen (§9), $K\approx7$. Directions
beyond that return the prior by construction.

The honest reading: the reparameterization does *not* claim to capture most of the
population's spread — it isolates the small, identifiable slice the cohort summaries
can update, and carries the rest at prior width. That the bulk of patient-to-patient
variation lives in prior-determined directions is a property of median/IQR data
(§5.1), not of $K$ or of the network.

### 6.6 Extension: a unified basis for the center

The same identifiability structure applies to the center $\mu$. Its design matrix
$J$ (§5.1) has an identifiable subspace ($\sim\!44$ directions) and a
prior-determined complement; yet $\mu$ is currently inferred per-parameter (all $P$),
so the $\sim\!218$ non-identifiable center-combinations merely return their prior.
The plain sensitivity Gram $G=J^\top J$ (§6.2b) is the natural basis for the center
as well — its leading directions *are* the identifiable center-combinations — so a
single $V$ can reparameterize both levels:

$$
\theta = \exp\!\bigl(\mu_0 + V\,a + V(\sigma_u\odot z)\bigr) = \exp\!\bigl(\mu_0 + V(a + \sigma_u\odot z)\bigr),
$$

inferring $K_\mu$ center offsets $a$ and $K_\omega$ spreads $\sigma_u$, freezing both
complements at prior. The expected benefit is **dimensionality reduction**
($P+K_\omega \to K_\mu+K_\omega$ hyperparameters), not better center recovery — the
centers are already well pinned (§5.1). Because an NPE-capacity sweep found
performance flat across network size (degeneracy-limited, not capacity-limited), the
practical gain is a cleaner identifiable/prior split and a smaller inference problem
rather than a recovery improvement.

## 7. Practical forward model

### 7.1 Surrogate emulator

The per-target-n scheme (§4) requires large patient pools per cohort (up to
$n\!\sim\!10^3$) across thousands of training cohorts — prohibitive at the cost of
the C++ QSP simulator. We replace the simulator with a **surrogate emulator**:
per scenario, per observable, a gradient-boosted regression tree
$\hat g_{s,i}:\log\theta \mapsto \operatorname{asinh}(x_{s,i}/c_{s,i})$ trained on
the existing prior-predictive simulation pool. Held-out $R^2$ is $\approx 0.9$ on
spread-carrying observables. A cohort of $10^3$ patients becomes a batched matrix
prediction rather than $10^3$ simulations.

The surrogate's approximation error is quantified, not hidden: per observable we
report $\text{resid}/\text{within}$ (fit residual relative to within-cohort spread)
and propagate it as an **IQR-inflation budget**, an additive-in-quadrature
contribution to the observation noise. The emulator is deterministic, so this error
is reported as a modeling budget rather than injected as sampling noise.

### 7.2 Operating point and Jacobian

The Jacobian $J_{s,i}$ (§5) is estimated by a weighted linear least-squares fit of
$\operatorname{asinh}(x/c)$ on $\log\theta$ over the prior-predictive pool, with a
Gaussian kernel centered at the **operating point** — the mean of the stage-2
posterior samples in log-space, shared across scenarios (the same patient is
simulated under every scenario). Kernel bandwidth escalates until the effective
sample size exceeds a floor; in the current pools the operating point sits near the
pool center, so the localized fit is close to the global fit.

### 7.3 Restriction classifier

A pre-trained classifier $A(\theta)$ screens out non-viable parameter draws (e.g.
tumors that fail to reach diagnosis size). Rejected patients are resampled within
each cohort from the same $(\mu,\sigma_u)$ via eq. (1), so the generative
distribution is the restriction-truncated lognormal.

## 8. Inference and virtual-patient generation

### 8.1 Priors (level 3) and where the submodel priors enter

Centers: $\mu_j \sim \mathcal{N}(m_j, \tau_\mu)$, with $m_j$ the composite-prior log
mean. Spreads: $\sigma_{u,k}\sim\text{LogNormal}(\log\bar\sigma_{u,k},\tau_\omega)$
for the inferred $k\le K$, with $\bar\sigma_{u,k}$ the prior spread along $v_k$
computed by projecting prior draws onto $V$. These are the $p(\psi)$ of $(\ast)$.

**The composite prior.** The object every level-3 prior is built from is the
`prior_log_full` passed into `run_hierarchical_inference` — a
`GaussianCopulaPrior` over the $P$ log-parameters whose per-parameter marginals are
**submodel posteriors** for the submodel-anchored parameters (from
`submodel_priors.yaml`, produced by `scripts/regen_submodel_priors.py` fitting the
`calibration_targets/submodel_targets/*.yaml` forward models to in-vitro/ex-vivo
data) and base `pdac_priors.csv` lognormals otherwise, tied together by a copula
correlation. The submodel constraints are therefore not a side input — they define
the prior, and enter the hierarchical model at **three** points:

1. **Center hyperprior** (`_hyperprior_center_from_prior`, runner l.572): draws from
   `prior_log_full` and takes each parameter's log-marginal *mean* as $m_j$ — so the
   population center is anchored on the submodel-shadowed marginal, not the raw CSV.
2. **Spread hyperprior and frozen tail** (`_sigma_u_prior_from_prior`, l.547):
   projects prior draws onto $V$ and takes the per-direction *std* as
   $\bar\sigma_{u,k}$ — which both centers the inferred $\sigma_{u,k\le K}$ hyperprior
   *and* sets the fixed spread of the marginalized sloppy tail $k>K$ (§6.4).
3. **The eigenbasis $V$ itself** is computed (offline, §6) from a pool simulated from
   this same composite prior, so even the reparameterization directions inherit it.

**Why this matters.** Because the identifiable slice is tiny (§6.5), the sloppy tail
— set entirely by entry (2) from the submodel/CSV prior — dominates the generated
population's dispersion. The submodel priors thus largely *determine* the virtual
patients' spread along the directions the data cannot correct. Critically, those
priors encode **parameter (epistemic) uncertainty** from in-vitro experiments, and
are being reused here as **population (biological) variability**; the two coincide
only if measurement uncertainty happens to match inter-patient spread. On the
identifiable directions the cohort data overrides this (§9 shows the data pulls the
spread $1.4$–$3\times$ *above* the submodel prior), but on the sloppy tail the
submodel prior stands unchallenged.

### 8.2 Neural posterior estimation

The likelihood $p(T^\star\mid\psi)$ is implicit (§2), so we use amortized neural
posterior estimation (NPE). Training pairs $\{(\psi^{(m)}, T^{(m)})\}$ are generated
by sampling $\psi^{(m)}$ from the hyperprior and $T^{(m)}=T(\psi^{(m)})$ from the
emulated per-target-n forward model (§4, §7.1). A conditional normalizing flow
$q_\eta(\psi\mid T)$ is trained by maximum likelihood, then evaluated at the
observed summary to give the hyper-posterior

$$
p(\psi \mid T^\star) \;\approx\; q_\eta(\psi \mid T^\star),
$$

the amortized approximation to $(\ast)$.

### 8.3 Virtual patients

Draw $\psi^{(r)}=(\mu^{(r)},\sigma_u^{(r)})\sim q_\eta(\cdot\mid T^\star)$; for each,
draw patients via eq. (1) with the sloppy tail marginalized (§6.4). The result is a
**correlated** virtual population: $\Sigma^{(r)}=V\,\mathrm{diag}(\sigma_u^{(r)2})V^\top$
carries genuine off-diagonal structure, unlike independent per-parameter jitter.
Posterior uncertainty in $\psi$ (a distribution over populations) is thus
propagated into the virtual cohort, rather than collapsing to a single point
estimate — the Bayesian payoff of $(\ast)$.

## 9. Identified spread and limitations

The data identify the population **center** for the majority of parameters
(constrained by medians) but the population **spread** only along a small number of
combination directions. Under the honest sloppy-marginalization model, a recovery
screen finds $\sim\!5$–$7$ directions with $R^2>0.3$ (plain Gram $>$ Hadamard Gram),
concentrated on interpretable axes — a Treg/CCL2 suppression axis, an iCAF/IL-2
axis, an MDSC recruit/death balance, an IL-10/Treg axis, and CAF-conversion /
tumor-volume axes. Two structural limits remain:

- **Basis dependence.** The Hadamard Gram (the historical default) is the correct
  object for per-parameter variance ranking but not for the rotated correlated
  draw; the plain sensitivity Gram is better matched and recovers more directions.
- **Prior-width marginalization.** Because sloppy directions are marginalized over
  the level-3 prior, an over-wide prior along those directions inflates the
  background and suppresses identifiability. The number of recoverable directions
  is a property of the data *and* of that prior width, not of the network.

Recovery counts quoted from the GBM screen are proxy-optimistic relative to the
full NPE run at a matched threshold; the amortized NPE is the arbiter of the final
identified count.

### 9.1 Empirical findings from the $K{=}7$ vs $K{=}40$ runs

Two plain-Gram emulate runs (identical except $K$) give the estimated $\mu$ and
$\Sigma = V\,\mathrm{diag}(\sigma_u^2)V^\top$:

- **The data corrects the spread *upward*, $1.4$–$3\times$ above the submodel/CSV
  prior**, on the top identifiable directions (dir 0: $0.18\!\to\!0.57$; dir 1:
  $0.32\!\to\!0.89$; dir 2: $0.38\!\to\!1.01$). The observed cohort IQRs demand
  *more* inter-patient dispersion than the priors encode — direct evidence the
  submodel priors (built as measurement/epistemic uncertainty) understate biological
  variability. The correction is loosely pinned: contraction is negative on most
  directions (posterior $\sigma_u$ wider than prior), i.e. "more spread, weakly
  identified."
- **Truncation is protective, not merely tidy.** $|\Sigma_{K=7}-\Sigma_{K=40}|_F /
  |\Sigma_{K=40}|_F = 0.66$: inferring the weakly-identified directions
  ($8\le k\le40$) does *not* return the prior — the NPE **inflates** them
  ($\sigma_u$ on dir 9: prior $0.54$, frozen $0.81$, inferred $1.75$), roughly
  doubling the max correlation ($0.22\to0.45$). Freezing the sloppy tail at prior is
  therefore a guard against the NPE over-assigning spread to directions the data
  cannot constrain, favoring a small $K$.
- **$\mu$ and $K$ are coupled.** Per-parameter centers shift between the two runs
  (mean $|\Delta\mu|=0.16$, max $1.17$ log units) through the shared cohort training,
  so center and truncation level are not cleanly separable.

The upward correction is the important scientific signal: it says the binding
question is not $K$ or the Gram, but whether the **submodel priors are appropriate
as population-variability priors** — see the epistemic-vs-biological caveat in §8.1.

**This is now confirmed, not hypothesized.** An audit of the submodel targets'
`derive_observation` code finds that 236 of 429 error-model observables (78 targets)
return an **SEM-scale** summary — the final line divides the dispersion by
$\sqrt{n}$, e.g.

```python
sd = sem * np.sqrt(sample_size)          # recover population SD
cv = sd / mean
sigma_ln = np.sqrt(np.log(1 + cv**2))    # population lognormal spread (computed…)
return rng.normal(mu, sigma_ln / np.sqrt(sample_size), n_bootstrap)   # …÷√n → SEM
```

So each such target constrains the population *mean* to $\pm$SEM, and its parameter
posterior — reused as the hierarchical prior — is narrow by a factor of $\sqrt{n}$
relative to the population SD. This is correct for pinning the parameter *center*
but wrong for setting population *spread*, and it quantitatively explains the
systematic $1.4$–$3\times$ upward pull. Notably the population-scale spread
`sigma_ln` is *computed and then discarded*; a fix would export it as the
population-spread prior while retaining the SEM posterior for the center. By
contrast the calibration targets were already audited for this ($46$ of $55$ carry
`population_spread: across_patient`); the submodel targets were not.

## 10. Open design: a submodel schema explicit about variability

*Status: design discussion, not yet built.* §8.1/§9.1 established that the submodel
priors — which dominate the un-identifiable bulk of the population spread — are
SEM-based and therefore too narrow to serve as population-variability priors.
Patching `derive_observation` to stop dividing by $\sqrt{n}$ would be a band-aid on
a schema that conflates quantities it should keep separate. This section records the
redesign direction and the open decisions.

### 10.1 The core problem: one distribution carrying $\ge 4$ things

A submodel target returns a single bootstrap distribution from `derive_observation`,
and that one object silently stands in for several distinct quantities:

1. **Center epistemic uncertainty** — how well the experiment pins the *mean*
   (SEM-scale, shrinks with data). *This is what is currently returned.*
2. **Biological variability across experimental units** — donor/animal-to-animal SD
   in the assay (SD-scale, physical). *Computed as `sigma_ln`, then discarded.*
3. **Translation uncertainty** — the in-vitro→in-vivo PDAC gap (species, missing TME,
   proxy cell types). *Currently the `translation_sigma`/$\tau^2$ term.*
4. **Target-population variability** — how much *PDAC patients* differ. *Never
   measured by any in-vitro experiment.*

The hierarchical model needs exactly two, cleanly separated: the **center**
(source 1 → $\mu$) and the **population spread** (a principled combination of 2–4 →
$\omega$). The current schema supplies source 1 for both — the defect.

### 10.2 Schema principle

Every measured quantity should declare center and spread as separate,
provenance-tagged fields:

- **`center`**: value + `center_uncertainty` (SEM/CI on the mean) → feeds $\mu$.
- **`population_spread`**: magnitude + **`spread_source`** + **`spread_basis`** (what
  it was derived from) → feeds $\omega$.

with `spread_source ∈ {technical, biological_experimental, translation, assumed/
mechanistic}` — where `technical` (assay noise) explicitly does *not* feed
population spread. This gives the *spread* the same first-class provenance the
targets already give the *center* (`source_relevance`), and brings the submodel
schema up to the standard the calibration targets already meet
(`population_spread: across_patient`).

### 10.3 Two traps that force care

- **Biological $n$ vs technical $n$.** The `sd = sem·√n` round-trip is valid only if
  $n$ counts *biological* units (donors/patients). SEM over *technical replicates*
  yields a meaningless "SD." The schema must distinguish `n_biological` from
  `n_technical`; many in-vitro papers report the latter, so the √n recovery cannot
  be trusted blindly.
- **Donor-SD is likely a lower bound on patient-SD.** Even a legitimate biological SD
  is spread across (often healthy) donors in a controlled assay — almost certainly
  tighter than PDAC patient-to-patient variation, which adds disease and TME
  heterogeneity. So translation uncertainty (source 3) may need to *widen* $\omega$,
  not merely sit in the center's error budget.

### 10.4 Design decisions (resolved 2026-07-06)

**The organizing spine — a variance decomposition.** Each submodel target informs
whichever components of the patient-level variance it has evidence for:

$$
\mathrm{Var}(\log\theta_j)_{\text{patients}} = \underbrace{\mathrm{Var}_{\text{group}}}_{\text{shared base rate}} + \underbrace{\mathrm{Var}_{\text{member}}}_{\text{assay biological SD}} + \underbrace{\mathrm{Var}_{\text{translation}}}_{\text{proxy-mismatch amplification}},
$$
$$
\mu_j\ \text{uncertainty} = \text{SEM}_{\text{epistemic}} + \text{translation}_{\text{center-bias}}.
$$

1. **Translation: split, quality-graded.** $\tau^2$ divides into a **center-bias**
   part (systematic in-vivo offset → stays on $\mu$) and a **spread-amplification**
   part (patients experience the parameter in more varied contexts → adds to
   $\omega$). The split is graded per `source_relevance` dimension: `species_source`
   mismatch → mostly center-bias; `tme_compatibility: low` → mostly spread;
   `indication_match: proxy` → both; `measurement_directness: indirect` → center. The
   *magnitude* of each grade (log-units of $\omega$ per grade level) is a documented
   prior knob — the one free parameter of the scheme.
2. **SEM-only / no valid biological SD → $\mu$-only.** A submodel contributes to
   $\omega$ *only* with valid biological-spread information; otherwise it constrains
   $\mu$ alone and $\omega$ falls to a deliberately wide, class-based **mechanistic
   default** (tagged `assumed`), never the SEM-narrow value or a fabricated SD.
   Biological-vs-technical-$n$ ambiguity is resolved *conservatively* (treat as
   insufficient when unsure).
3. **Group-level spread: yes.** Decompose $\omega$ into a shared `Var_group` + an
   independent `Var_member`, mirroring the existing center base-rate sharing. A
   member with spread data informs the group spread, which propagates to members
   without their own data. (Most involved to build → sequence last. Bonus: shared
   base-rate directions are parameter *combinations*, so they align with the
   identifiable eigen-directions of §6.)
4. **Store quantile anchors, not scalars.** Adopt the §11 `observed_distribution`
   representation as the canonical data layer; derive SEM/SD/IQR on demand. Preserves
   shape, future-proofs, and is orthogonal to (1)–(3) — the anchors *feed* the
   biological SD that (1) inflates and (3) shares.

**Scaling and aggregation.** The translation terms add as *variances in log-space* —
$\omega^2_{\text{target}} = \omega^2_{\text{bio}} + \tau^2_{\text{spread}}$ and
$\mathrm{Var}(\mu) = \text{SEM}^2 + \tau^2_{\text{center}}$ — so a given $\tau$
produces the same *multiplicative* widening ($e^{\tau}$-scale) on every parameter
regardless of absolute magnitude: a fractional, scale-invariant inflation, never a
fixed absolute amount. $\tau$ is per-parameter (per submodel-anchored parameter);
since spread is inferred per-direction (§6), each parameter's $\tau_{\text{spread}}$
projects onto the eigen-directions that load on it. When **multiple** submodel
targets constrain one parameter, the **center** combines by inverse-variance
(precision) weighting; the **spread** aggregation is an open detail — the
biological-SD part pools across sources, but $\tau_{\text{spread}}$ should likely
weight toward the *least*-transferable source (population spread is a floor we do not
want to understate), not average down toward false confidence.

**New provenance field** (from these decisions): add **`heterogeneity_transfer`**
(`low`/`moderate`/`high` + justification) to `source_relevance` — the *spread* analog
of the center-transfer fields, which decision (1) grades against. The
biological-vs-technical distinction (`n_biological`, `n_technical`,
`experimental_unit_type ∈ {biological, technical, clonal}`) goes in the
error_model/observation spec, not `source_relevance` (it is a property of the
measurement, not the source's relevance).

**Sequencing:** (Q4) quantile-anchor data layer first → (Q1+Q2) center/spread split
+ translation grading + SEM-only fallback → (Q3) group-level spread last.

**Caveat (applies to all four).** These are priors for the *un-identifiable* bulk
(§6.5) — the cohort data cannot validate them. The goal is therefore honest, wide,
well-provenance'd priors (conservative defaults, explicit tags, documented
magnitudes), erring wide, not precision.

Touch points for the eventual implementation: the submodel-target YAML schema,
`scripts/regen_submodel_priors.py` (inference + `submodel_priors.yaml` export), and
the hierarchical runner's prior construction (`_hyperprior_center_from_prior`,
`_sigma_u_prior_from_prior` — which must then draw $\mu$ and $\omega$ from *different*
channels).

### 10.5 How much to trust the translation rubric

$\tau$ already *dominates* the submodel error budget ($\tau\approx0.42$–$0.94$ vs the
SEM), and under §10.4 it also sets the population spread on the un-identifiable bulk.
That domination is *often honest*: for proxy data (rat enzyme, healthy donors,
TME-free assays) the transferability gap genuinely is the largest uncertainty, and
treating the SEM as the total would be the same overconfidence we are fixing on the
spread side. But it means the priors — and now the patient variability — lean heavily
on a *qualitative rubric* (the `source_relevance` grades) that no data directly
measures, and the stakes just rose because $\tau$ now sets spread the cohort data
cannot correct. Three consequences and guards:

1. **A $\tau$-dominated target has degraded to a mechanistic/judgment prior, not a
   data anchor.** When $\tau \gg \text{SEM}$ the experiment barely moves the answer;
   our transferability judgment does. Such targets should be named and treated as
   weakly-informative mechanistic priors (wide, clearly tagged), not presented as
   precise data-anchored constraints.
2. **The identifiable directions are a partial validation set for the rubric.** On
   the $\sim\!2$–$7$ directions the cohort data *can* correct (§9.1), compare the
   data's spread correction (currently $1.4$–$3\times$ above the SEM prior) against
   what the rubric's $\tau_{\text{spread}}$ predicted. Agreement corroborates the
   rubric that governs the un-correctable bulk; systematic disagreement flags it as
   miscalibrated — the best available check on an otherwise unvalidatable quantity.
3. **Anchor $\tau$ magnitudes empirically where possible, and sensitivity-test.**
   Calibrate the grade→magnitude map against the few parameters with both in-vitro
   and in-vivo/human measurements; and quantify how far the priors / population
   spread move under perturbation of the $\tau$ grades. Large movement means
   over-reliance on the rubric and argues for wider, coarser, more clearly
   judgment-tagged priors.

Bottom line: $\tau$ *should* often dominate for proxy data — that is the honest
accounting — but the corollary is that these are judgment-driven priors, not
measurements. Keep the rubric coarse, wide, and auditable (every $\tau$ traceable to
explicit grades + a documented magnitude map), validate it on the identifiable slice,
and never let a $\tau$-dominated prior masquerade as a tight data constraint.

## 11. Open design: a general spread representation (quantile anchors)

*Status: design discussion, not yet built. Applies to BOTH calibration and submodel
targets.* Today a target's spread is a scalar (SD / SEM / CV / IQR / CI95), and the
observation model conditions on `[median, IQR]` — two numbers. But some sources
report more (quartiles, deciles, full samples), and collapsing them to a scalar
discards shape information that would let the population depart from Gaussian where
the data supports it (§3.1). We want one representation that captures the scalar
case *and* generalizes gracefully to richer data.

### 11.1 The unifying object: quantile anchors

SD, SEM, CV, IQR, CI95, quartiles, deciles, and full samples are all *partial
specifications of one distribution*. The general representation is a set of
**quantile anchors** $\{(p_i, x_i)\}$ — probability levels paired with values:

- median $=$ the $p{=}0.5$ anchor; IQR $=$ the $p{=}0.25, 0.75$ anchors; quartiles /
  deciles $=$ more anchors; full samples $=$ a dense empirical quantile function.
- A **scalar** scale (SD/CV/CI95) with no shape information is expanded to two
  symmetric anchors under a **declared** `shape_assumption` (e.g. lognormal),
  recorded so the imposed shape is explicit rather than silent.
- The observation model conditions on whatever anchors a target has: $[q_{0.5}]$
  (center only), $[q_{0.25}, q_{0.5}, q_{0.75}]$ (today's `median, IQR`), up to a
  decile grid. Richer targets contribute more summary dimensions → constrain skew
  and tails → let the population be non-Gaussian where warranted (§3.1); sparse
  targets contribute a center and a scale.
- Per-anchor sampling noise is the order-statistic SE at that quantile and $n$,
  meshing with per-target-$n$ (§4): a target is summarized only to the quantile
  resolution its $n$ supports.

Canonical field (both schemas), degrading to `[median, IQR]` when only three anchors
exist and scaling to the full ECDF when samples are available:

```
observed_distribution:
  quantiles: [{p: 0.25, value: ...}, {p: 0.5, value: ...}, {p: 0.75, value: ...}]
  n_biological: 42
  shape_assumption: lognormal      # only when anchors are derived from a scalar scale
  spread_source: across_patient    # §10.2 provenance tag
```

This unifies the cal targets' existing `samples` / `IQR` / `CI95` paths and the
submodel SEM/SD story under a single object, and is the honest home for the 12 cal
targets that already cite quartiles/percentiles.

### 11.2 Alternatives considered

- **Fit a parametric family** (skew-normal, mixture) and store its parameters —
  imposes a shape and discards "how much we actually know"; with only a scalar you
  cannot fit shape anyway.
- **Moment / L-moment vectors** — robust and estimable from quantiles, but less
  interpretable and the moment→NPE-summary mapping is murkier than conditioning on
  quantiles directly.

Quantile anchors win on generality, graceful degradation, and direct
interpretability, and they compose cleanly with the per-target-$n$ noise model.

---

*Implementation:* `workflows/hierarchical_runner.py` (population model, per-target-n
summaries, emulate path), `scripts/compute_eigenbasis.py` (basis, `--gram`),
`scripts/select_marg_aware_directions.py` (marginalization-aware direction
ranking), `workflows/emulator.py` (surrogate). See
`notes/calibration/reparameterized_hierarchical_spec.md` for the design log.
