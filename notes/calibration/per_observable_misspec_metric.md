# Per-observable misspecification: can a whole-distribution two-sample test tell us if the model captures shape/scale?

**Context.** After SBC confirmed the NPE posterior is honestly calibrated (the PPC
over-dispersion is real parameter degeneracy, not an inference artifact), the
question is how to test, per observable, whether the model reproduces the
*observed distribution* — not just its median. The natural idea: a calibrated
two-sample test between the posterior-predictive draws and the observed
distribution, so we check location **and** shape/scale at once.

This note works the math through. The short version: the two-sample test as
stated tests the wrong null for most of our targets, and for the same reason the
"observed distribution" usually has no shape to test. There is a correct version,
but it is coupled to whether a target carries genuine distributional data and to
a hierarchical (virtual-patient) predictive.

---

## 1. The two-sample test being proposed

Per observable, in log space (observables span decades): predictive draws
$R=\{r_1,\dots,r_n\}$ from $P_\text{rep}$, observed bootstrap
$O=\{o_1,\dots,o_m\}$ from $P_\text{obs}$.

**Energy distance:**
$$
D_E^2(R,O) = \frac{2}{nm}\sum_{i,j}\lvert r_i-o_j\rvert
\;-\; \frac{1}{n^2}\sum_{i,i'}\lvert r_i-r_{i'}\rvert
\;-\; \frac{1}{m^2}\sum_{j,j'}\lvert o_j-o_{j'}\rvert .
$$

**MMD** with kernel $k$ (the kernelized analogue):
$$
\mathrm{MMD}^2(R,O) = \frac{1}{n^2}\sum_{i,i'}k(r_i,r_{i'})
+ \frac{1}{m^2}\sum_{j,j'}k(o_j,o_{j'})
- \frac{2}{nm}\sum_{i,j}k(r_i,o_j).
$$

**Permutation null** (calibration): pool $R\cup O$, repartition at random into
sizes $n$ and $m$ a total of $B$ times, recompute the statistic on each
partition, and set
$$
p = \frac{1}{B}\sum_{b=1}^{B}\mathbf{1}\!\left[\,\mathrm{stat}_b \ge \mathrm{stat}_\text{obs}\,\right].
$$

This is a calibrated per-observable p-value for the hypothesis
$$
H_0:\quad P_\text{rep} = P_\text{obs}.
$$
It is sensitive to location *and* shape/scale — which is exactly the appeal.

---

## 2. Why $H_0:\,P_\text{rep}=P_\text{obs}$ is the wrong null

Decompose the two distributions.

**Predictive.** Each draw is the forward model at a posterior parameter draw,
plus observation noise:
$$
r = g(\theta) + \varepsilon, \qquad \theta \sim \pi(\theta \mid x_\text{obs}),\quad \varepsilon \perp \theta .
$$
By the law of total variance,
$$
\mathbb{E}[r] = \mu_\text{rep},
\qquad
\mathrm{Var}(r) = \underbrace{\mathrm{Var}_\theta\!\big(g(\theta)\big)}_{s^2_\text{param}}
\;+\; \underbrace{s^2_\text{meas}}_{\text{noise}} .
$$

**Observed.** The bootstrap is the sampling distribution of the reported
*summary* statistic:
$$
\mathbb{E}[o] = \mu_\text{obs}, \qquad \mathrm{Var}(o) = s^2_\text{meas}.
$$

So $H_0:\,P_\text{rep}=P_\text{obs}$ requires **both**
$$
\mu_\text{rep} = \mu_\text{obs} \quad\text{(location — the part we want)},
\qquad\textbf{and}\qquad
s^2_\text{param} = 0 \quad\text{(zero parameter uncertainty)} .
$$

For two Gaussians the energy distance is monotone in both the mean gap and the
scale gap; with
$$
\sigma_r^2 = s^2_\text{meas}+s^2_\text{param} \;>\; \sigma_o^2 = s^2_\text{meas},
$$
we get $D_E>0$ **even when $\mu_\text{rep}=\mu_\text{obs}$ exactly**. The test's
power to reject comes from two sources:

1. $\lvert \mu_\text{rep}-\mu_\text{obs}\rvert > 0$ — a genuine location misfit (**what we want to detect**);
2. $s^2_\text{param} > 0$ — the posterior did not fully contract (**honest degeneracy, which we explicitly do not want to flag**).

SBC established that $s^2_\text{param}>0$ almost everywhere (median posterior
contraction $\approx 8\%$) **and that this width is honest**. So the test's power
would be dominated by source (2). It is the Wasserstein metric's exact failure
mode — penalizing honest width — now wearing a calibrated p-value, which makes it
look more principled while flagging the same degeneracy-driven reds.

---

## 3. The deeper problem: the observed "distribution" has no shape

Even setting the width issue aside, for most targets there is no shape to test.
`maple.capture_bootstrap_samples` does **not** return an empirical population
histogram. For a target reported as median + CI95 it **reconstructs a parametric
sampling distribution of the summary** (typically lognormal) from those two
numbers. Two consequences:

- Its *shape* is an **assumption** (whatever family maps median + CI95), not data.
  Testing against it tests the lognormal assumption, not biology.
- Its *width* $s_\text{meas}$ is the summary's sampling uncertainty, which
  `add_observation_noise` then **matches into the predictive's noise term by
  construction**. So the scale is not independent on the two sides.

Therefore, for a summary + CI target, the only model-testable axis is
**location**: is the predictive centered where the data is? There is no
independent shape/scale to capture.

---

## 4. The correct calibrated object: the posterior-predictive / self-reference null

The fix is to use the predictive as the **reference** rather than as a competitor
to be matched. Test
$$
H_0:\quad x_\text{obs} \sim P_\text{rep},
$$
i.e. "is the observed value a typical draw from the predictive?" Critically, this
null does **not** require $s^2_\text{param}=0$ — a wide-but-centered predictive
gives a *high* p-value. It isolates location and joint misfit and does not punish
honest width.

Operationally (and already implemented as `sbi_self_reference_null`): generate
replicate datasets under the predictive, compute a discrepancy $T$, and ask
whether $T(x_\text{obs})$ is extreme relative to the model's own replicates. The
per-observable influence-vs-null comparison is the calibrated per-observable
misspecification signal we want, and it is already pointing hard at
`cd8cd137` and `treg` (influence $\approx 1870$ vs null 99th percentile
$\approx 10$).

| object | null | penalizes honest width? | tests shape? | have it? |
|---|---|---|---|---|
| Wasserstein (PPC grid) | none (distance only) | yes | yes (but conflated) | yes |
| two-sample MMD/energy vs obs bootstrap | $P_\text{rep}=P_\text{obs}$ | **yes (wrong null)** | yes (but conflated) | no |
| PPC tail p-value (`posterior_predictive.csv`) | $x_\text{obs}\sim P_\text{rep}$ | no | no (point) | yes |
| self-reference influence null | $x_\text{obs}\sim P_\text{rep}$ | no | location + joint | yes |

---

## 5. When the two-sample test *is* the right tool

The whole-distribution two-sample test is correct — and shape/scale genuinely
*are* testable — when **both** of these hold:

1. **The observed side is a real population distribution** (a full histogram, or
   enough reported moments to define a shape), not a median+CI reconstruction.
2. **The predictive side is population-level too** — a hierarchical /
   virtual-patient predictive with a between-subject variance layer $\omega$, so
   its width is *population spread* and not parameter uncertainty:
   $$
   r = g(\theta_k) + \varepsilon, \qquad \theta_k \sim \mathcal{N}(\mu_\theta,\ \omega^2),
   $$
   and the comparison is between two genuine population distributions, where
   matching $\sigma_r \leftrightarrow \sigma_o$ is exactly the right thing to ask.

Under those two conditions $H_0:\,P_\text{rep}=P_\text{obs}$ is the *correct*
null, the energy/MMD test is valid, and it tests precisely whether the model
captures the observed shape and scale.

---

## 6. Decision / next step

The fork is empirical: **how many targets carry genuine distributional data
versus just median + CI?**

- If a meaningful subset reports real distributions, the two-sample test has teeth
  *for those* — run it paired with a hierarchical (virtual-patient) predictive.
- If targets are almost all summaries, the two-sample test mostly re-derives the
  location signal that the self-reference null already provides, calibrated, today
  — and the productive direction is to lean on the self-reference influence
  (location + joint misfit) plus the existing joint-reachability layer.

**Action:** audit the calibration targets for distributional content (more than
median + CI95). That result tells us directly whether the shape/scale test is
measurable or moot.

---

## 7. Can we subtract out / control for $s^2_\text{param}$?

Yes — and the *right* way is to put $s^2_\text{param}$ in the **denominator**
(use it as the yardstick), not to subtract it from the variance. Four candidate
moves:

### 7a. Standardize by the predictive spread — this is the correct "control"

Measure the location gap in units of the predictive's own (honest) uncertainty:
$$
z = \frac{\mu_\text{obs} - \mu_\text{rep}}{\sigma_\text{rep}},
\qquad \sigma_\text{rep}^2 = s^2_\text{param} + s^2_\text{meas},
$$
or its exact analogue, the **PIT** value $u = F_\text{rep}(x_\text{obs})$ (which
should be Uniform$(0,1)$ under a well-specified model). A larger $s^2_\text{param}$
inflates $\sigma_\text{rep}$, *shrinks* $\lvert z\rvert$, and makes the observable
**harder** to flag. That is precisely "controlling for honest width": a
wide-but-centered predictive is not penalized.

This is not a new test — it **is** the posterior-predictive p-value / the
self-reference null (Section 4). So the instinct "control for $s^2_\text{param}$"
lands exactly on the metric we already have. Using the full predictive (param
uncertainty included) as the *reference* for $x_\text{obs}$ is the act of
controlling for it.

### 7b. Literal subtraction is trivial (no information)

The forward-model spread is directly measurable: simulate $g(\theta)$ at posterior
draws *without* noise, and $\widehat{s^2_\text{param}} = \mathrm{Var}_\theta(g(\theta))$.
Then
$$
\mathrm{Var}(r) - s^2_\text{param} = s^2_\text{meas} \;\equiv\; s^2_\text{obs},
$$
because the noise term was **matched** to the observed bootstrap by construction
(`add_observation_noise`). So subtracting $s^2_\text{param}$ returns the observed
width by definition — zero information about whether the model captures scale. This
is the variance-form restatement of Section 3: for a summary + CI target there is
no independent scale to test.

### 7c. Condition on a point estimate — collapses to a location test

Evaluate the predictive at a single $\hat\theta$ (posterior median/MAP) instead of
marginalizing:
$$
r = g(\hat\theta) + \varepsilon, \qquad \mathrm{Var}(r) = s^2_\text{meas}.
$$
This removes $s^2_\text{param}$ cleanly. But now the model side has width
$s_\text{meas} \approx s_\text{obs}$ (matched), so a two-sample test against $O$
has its scales equal by construction and reduces to a **location** test: is
$g(\hat\theta)$ at $\mu_\text{obs}$? Same conclusion as 7a/7b — for summary
targets, location is the only model-testable axis — plus it discards the posterior
uncertainty, so it is strictly weaker than 7a.

### 7d. Deconvolution — the only place subtraction buys real shape information

Subtraction *does* recover shape, but only in the hierarchical + population-target
regime (Section 5). There the predictive of a genuine population distribution is
the model's population law smeared by the parameter-uncertainty kernel:
$$
P_\text{rep} = P^{\text{model}}_\text{pop} \,*\, K_\text{param},
$$
where $K_\text{param}$ (the distribution of $g(\theta)$ over the posterior) is
**known** from the samples. Deconvolving by $K_\text{param}$ recovers
$P^{\text{model}}_\text{pop}$, which can then be two-sample-tested against the real
observed population distribution $P^{\text{obs}}_\text{pop}$ — a true shape/scale
test. Caveats: deconvolution is ill-posed (amplifies noise), and it requires (i) a
target with a genuine observed population distribution and (ii) a virtual-patient
$\omega$ layer so that $P^{\text{model}}_\text{pop}$ exists at all.

### Summary

| move | removes $s^2_\text{param}$? | what it tests | verdict for summary targets |
|---|---|---|---|
| 7a standardize / PIT (= self-ref null) | controls (denominator) | location, width-discounted | **correct, already have it** |
| 7b subtract variances | yes | nothing ($s^2_\text{meas}\equiv s^2_\text{obs}$) | trivial |
| 7c condition on $\hat\theta$ | yes | location only | weaker than 7a |
| 7d deconvolve by $K_\text{param}$ | yes | population shape/scale | needs hierarchical + population target; ill-posed |

So: you can control for $s^2_\text{param}$, and doing it correctly (7a) is the
self-reference null. Genuinely *subtracting* it to expose shape (7d) only pays off
once a target carries a real distribution and the predictive is hierarchical —
which loops back to the Section 6 audit.

---

## 8. The resolution: a *location-only* two-sample test (Mann–Whitney)

Sections 2–7 argued against the two-sample test, but only against **equality**
tests (energy / MMD / KS), which test $H_0:\ P_\text{rep}=P_\text{obs}$ and so have
power against scale and therefore penalize the predictive's honest
$s^2_\text{param}$. The right tool is a two-sample test that uses both whole
distributions but is sensitive **only to location**: the **Mann–Whitney U /
Wilcoxon rank-sum** test, equivalently the common-language effect size
$P(r>o)$.

This is exactly the object asked for — the observed side is the median **plus its
sampling uncertainty** (the bootstrap), not the bare median and not a population
spread — and it is correct at the point-posterior stage because we have not
inferred a scale.

### Why it does not penalize honest width

For $r\sim N(\mu_r,\sigma_r^2)$ (predictive) and $o\sim N(\mu_o,\sigma_o^2)$
(observed median + sampling uncertainty), the difference is
$r-o\sim N(\mu_r-\mu_o,\ \sigma_r^2+\sigma_o^2)$, so
$$
P(r>o) = \Phi\!\left(\frac{\mu_r-\mu_o}{\sqrt{\sigma_r^2+\sigma_o^2}}\right),
\qquad
z_\text{loc} \equiv \Phi^{-1}\!\big(P(r>o)\big) = \frac{\mu_r-\mu_o}{\sqrt{\sigma_r^2+\sigma_o^2}} .
$$

- **At matched location** $z_\text{loc}=0$ for *any* $\sigma_r,\sigma_o$ — the
  predictive's parameter-uncertainty width does not move it. Honest degeneracy
  width is not penalized.
- **Both uncertainties enter only the denominator** — the observed sampling
  uncertainty $\sigma_o$ and the predictive width $\sigma_r$ together set the
  sensitivity. A loosely-measured observable (large $\sigma_o$) and a
  degenerate-wide prediction (large $\sigma_r$) are both forgiven.

$z_\text{loc}$ is the location gap in combined-σ units — a drop-in replacement for
the Wasserstein-σ color, with the same green/red threshold at $|z_\text{loc}|>2$.

### Report the effect size, not the p-value

The raw Mann–Whitney p-value is confounded by the (arbitrary) number of predictive
draws and bootstrap resamples — at $n=m=2000$ a trivial $0.05\sigma$ offset reads
as "significant." The **effect size** $P(r>o)$ (and its probit $z_\text{loc}$) is
the draw-count-invariant, uncertainty-weighted quantity, so it is what we report
and threshold on.

### Implementation details

- Computed on the **raw** predictive draws, not the noise-convolved $y_\text{rep}$,
  so the measurement noise already carried by the observed bootstrap is not
  double-counted on the predictive side.
- Computed in **log space** (observables span decades; lognormal → symmetric, so
  Mann–Whitney is a clean location test there — for asymmetric distributions a
  scale gap can shift $P(r>o)$ off $0.5$ even at matched medians).

### How this differs from L-C2ST

L-C2ST (Linhart 2023) is an **inference-calibration** test in **θ-space**: does
$q(\theta\mid x_\text{obs})$ match the true posterior *of the model*? It uses only
model-simulated $(\theta,x)$ pairs and is therefore **blind to misspecification**
(it passes on a faithfully-inverted wrong model) — it is the local cousin of SBC,
Axis 1. The Mann–Whitney location test is a **misspecification** test in
**observable-space** against the **real data**, Axis 2. They are complementary.
Note too that L-C2ST is a *full-distributional* classifier test (catches location
and shape) — appropriate in θ-space against a calibrated reference, but if pointed
at observable-space-vs-data it would re-introduce the width penalty of Section 2.
Mann–Whitney avoids that precisely by restricting to location.

### Empirical result (figures/sbi_multi, 10k amortized run)

Switching the PPC-grid color from Wasserstein-σ to $z_\text{loc}$: **0 of 62
targets exceed $2\sigma$** (median $|z_\text{loc}|=0.47\sigma$, max $1.70\sigma$ at
`cd8cd137_inTLA_gvax_nivo`). The ~16 Wasserstein reds were all honest degeneracy
width, not location misfit — there is no detectable location-level
misspecification at the point-posterior stage.

**Caveat — power, not proof.** "All green" means *no detectable* location misfit,
not *verified correct*. For degenerate observables $\sigma_r$ is large, so the
combined denominator is large and the test is lenient (low power) — a wide
predictive cannot easily conflict with anything. The verdict is most meaningful
for the **identified** observables, where $\sigma_r$ is small (e.g. the
`rho_Treg_max`-driven Treg fraction); those being green is the informative part.
Genuine shape/scale checking, and higher power on the degenerate observables,
requires the hierarchical (virtual-patient) predictive of Sections 5–7.
