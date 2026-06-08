# Observation noise, y_rep, and virtual patients

A working note capturing a discussion about what our SBI calibration actually
fits, what the observation-noise convolution buys us, and why none of it adds up
to a virtual-patient population without a hierarchical model. Written down because
the distinctions are easy to lose and they keep resurfacing when people read the
PPC grids as if y_rep were a patient cohort.

## What calibration actually fits

The forward model is single-patient: one parameter vector theta produces one
trajectory, which produces one value of each observable. The SBI posterior
p(theta | x_obs) is therefore epistemic. Its spread reflects our uncertainty
about that single best-fitting parameter vector, not a population of people.
Each posterior draw is a candidate "this is the model," not "this is one patient
out of many."

The calibration targets themselves are population-level summary statistics: a
median or mean plus a CI built from a cohort. So we are matching the central
tendency of the data, and the raw PPC spread you see in the grids is parameter
uncertainty about that one calibrated model. It is not biological between-patient
variability, even though it visually occupies the same axis.

## What the noise convolution does

We add observation noise to the training data so the NPE learns that x_obs is a
noisy measurement and widens the posterior accordingly for noisy observables.
That part is standard and correct: training on noiseless simulations but
conditioning on a noisy observation is a misspecification, and injecting matched
noise fixes it.

The noise-convolved predictive, y_rep, equals the raw PPC convolved with that
observation noise. Whether y_rep "looks like the patient distribution" depends
entirely on what the noise encodes, and that is not uniform across our targets.
For nk_fraction_baseline the dispersion we convolve is a lognormal fit by method
of moments to the population mean and population SD, and the YAML explicitly calls
that SD genuine biological/population variability. So for that target the
convolution really does fold in patient-to-patient spread. Other targets carry
SEM-like or test-statistic dispersion, and add_observation_noise can rescale SD to
SEM by sqrt(n); for those the convolution adds uncertainty about the mean, which
is not a patient distribution at all. It is a mixed bag, target by target.

The recent empirical-bootstrap change improved the marginal fidelity of this
noise: instead of forcing a two-moment lognormal/Gaussian refit of the CI
endpoints, it captures each observable's real skew, tails, and bounds. That fixed
the per-observable marginal. It did nothing for the joint structure across
observables, because the noise is still added independently per observable.

## Why y_rep is not a virtual-patient population

Even when the noise genuinely is population SD, y_rep is not a virtual-patient
cohort, for two reasons.

First, the spread is bolted onto the output, decoupled from mechanism. Every
y_rep "patient" shares the same theta; the variation is noise on the observable,
with no mechanistic generator behind it. You cannot put such a patient through a
treatment, because there is no theta to re-simulate.

Second, independent per-observable noise destroys the joint structure that defines
a patient. Real inter-patient variation is correlated across observables because
one theta drives all of them through the ODEs: a patient with high TGFb
mechanistically gets high collagen and low CD8 together. Independent noise will
happily produce an NK-high, CD8-high "patient" that no mechanistic theta could
generate. The marginals can match the data observable by observable while the
joint is biologically incoherent.

The honest framing: y_rep is the posterior predictive distribution of a single new
noisy measurement. It is a model-checking device that asks "does the data look
like a draw from my fitted model?" Reading it as a virtual cohort is a category
error unless you both trust every noise term as full biological spread and do not
care about the joints. In QSP-IO you almost always care about the joints.

## How virtual patients are actually generated

Three families, roughly in order of rigor.

The Allen 2016 / Rieger 2018 plausible-patient approach: sample theta broadly,
simulate, keep the "plausible patients" whose outputs fall in physiological/data
ranges, then resample to match the empirical prevalence of the outputs. It is
semi-principled. The selection step is recognizable importance resampling: each
plausible patient gets an inclusion probability proportional to
p_target(y)/p_proposal(y), and pushed to its limit (match the full joint, proposal
= prior) it converges to approximate Bayesian posterior-predictive sampling. Where
it stops being principled: standard implementations match marginals rather than
joints, the plausibility bounds are user-chosen likelihood-free cutoffs (two
analysts pick different bounds and get different populations), and the KDE
reweighting degrades in high dimensions, which is exactly where QSP lives. It is a
defensible, widely used heuristic with a sound importance-sampling skeleton, but
it is not a likelihood-based generative model.

Hierarchical / population-Bayesian inference is the principled version, and the
repo already has hierarchical_sbi_workflow.py for it. You posit
theta_i ~ p(theta | phi), y_i ~ p(y | theta_i), p(phi), and infer the population
hyperparameters phi, including the population covariance Omega. The inter-individual
theta covariance is fit to the between-patient spread in the data, so sampling
theta_i and simulating gives mechanistically coherent virtual patients whose joint
observable distribution matches the cohort. The cost is that Omega is data-hungry
and weakly identified from summary statistics, and you need a likelihood or SBI.

Amortized / simulation-based hierarchical inference (multilevel SBI, flow priors
over theta-populations, hierarchical BayesFlow) is the same conceptual target,
amortized and scalable, and it inherits SBI's likelihood-free advantage. This is
where the field is heading and the natural extension of the current stack.

## Is the observation noise added correctly?

The mechanism is correct: inject matched noise into the training data so the NPE
learns the likelihood width. The marginal shape is now good after the
empirical-bootstrap change. The independence assumption across observables is the
remaining approximation, and it is the load-bearing one.

Independent noise is a reasonable default for cross-paper, cross-assay targets:
NK fraction from one flow study, collagen from a different lab, genuinely different
cohorts whose errors are plausibly independent. It is wrong for observables
measured on the same patients: the two m2tam_pct from the same GVAX arm, the
cd8_fc and cd8gzmb_fc from the same arm, the co-measured mIHC ratios. Those share
cohort, slides, and assay, so their errors are correlated. Treating them as
independent over-counts the information; the NPE thinks it has k independent
constraints when it effectively has one or two, and that manufactures conflict.
The persistent-outlier cluster is disproportionately these within-study pairs,
which is consistent with independence being part of what breaks them. The
empirical-noise upgrade improved their marginals but could not have helped the
joint, which matches the observation that they stayed outside.

The principled fix is a block-correlated noise covariance: independent across
papers, correlated within a co-measured cluster. We cannot estimate the
within-cluster correlation because we have no multivariate per-patient data (the
Li/Heumann paired targets are pre/post paired, not multivariate per-patient). So
any same-study covariance would be asserted, not fit. Two honest options:

- Assert a block covariance with a plausible rho (say 0.3 to 0.5) for
  same-study/same-assay clusters and run it as a sensitivity check. If the
  within-cluster conflict softens, it was partly an independence artifact; if not,
  it is structural.
- Or simply inflate the noise on co-measured targets to reflect fewer effective
  independent observations (partial pooling). This sidesteps needing rho and
  directly fixes the over-counting.

Start with the second as a one-knob diagnostic on the m2tam and cd8-fc clusters
before building anything, since it is the cheapest way to test whether
independence is what is breaking them.

## SD vs SEM vs a discrepancy floor

The instinct to switch everything to SEM is half right and ends up overconfident.
If the estimand is the cohort mean, the sampling uncertainty of that mean is
SEM = SD/sqrt(n), not SD, and full SD over-inflates by sqrt(n) (about 4.6x at
n=21). On that axis SD is wrong. But SEM is only one of three uncertainty sources,
and usually the smallest:

1. Sampling error of the statistic (SEM). Small.
2. Assay/measurement error (sometimes folded into the reported SD, sometimes not).
3. Model discrepancy and between-study heterogeneity: the gap between a single-theta
   QSP prediction and this particular cohort's mean, because the model is imperfect,
   the observable-to-species mapping is imperfect, and the cohort is not exactly the
   model's population. This is almost always the dominant term and SEM ignores it.

Switching to bare SEM asserts a precision the model does not have. The NPE then
tries to nail every target to plus/minus SEM, finds no theta that satisfies all of
them jointly at that tightness, and the posterior becomes a bad compromise or the
within-study conflicts blow up. You fail coverage more, not less. Full SD is wrong
about provenance (it pretends sampling error is huge) but is a crude proxy for total
discrepancy, which is why it works defensively.

The principled object is a random-effects noise, x_obs ~ Normal(model_pred,
SEM^2 + tau^2), where tau^2 is a model-discrepancy / between-study floor. SEM is the
lower bound on the right noise, full SD is roughly the upper bound, and the truth
sits in between, dominated by tau^2. The cleanest upgrade keeps SEM-scale sampling
noise but adds an explicit discrepancy floor, even a hand-set one such as "no
observable is trusted tighter than plus/minus 20 percent relative." Bare SEM is the
one option to actively avoid.

## Constructing the noise correctly: sqrt(n), bootstrap-the-mean, and the floor

The sqrt(n) SEM rescale is only half allowed. The variance relation
SE = SD/sqrt(n) is exact and distribution-free, because Var(mean of n iid) =
Var(individual)/n is just linearity of variance. But the rescale as usually
implemented does not relate two scalars; it shrinks the scale of a whole noise
distribution by sqrt(n). That is only the correct sampling distribution of the
mean if the distribution is Gaussian, the one family closed under convolution
where "rescale by sqrt(n)" and "convolve n copies then divide by n" coincide. For
a skewed distribution they diverge: the true sampling distribution of the mean has
skewness shrinking like skew/sqrt(n) and excess kurtosis like 1/n, marching toward
Gaussian by CLT, whereas a sqrt(n) scale-shrink preserves the skew that should have
decayed. So rescaling is right on the second moment and wrong on the shape, and it
is wrong precisely for the skewed targets that motivated empirical noise in the
first place. It is an internal inconsistency: adopt the bootstrap to capture skew,
then apply an operation valid only if there is no skew.

The shape-correct way to get the mean's noise from population samples is not a
scale transform but a resample: draw n values with replacement from the population
bootstrap, average them, repeat. This bootstrap-the-mean construction encodes both
the sqrt(n) narrowing and the CLT shape-correction in one operation, with the
higher moments shrinking at the right rates. A corollary worth stating: if x_obs
is a mean of n patients, its noise is already near-Gaussian by CLT regardless of
how skewed individuals are, because the skew is a property of individuals, not of
the mean. So the skewed empirical bootstrap is the right noise shape only when
x_obs is an individual measurement; for a cohort mean the defensible noise is the
narrower, more-Gaussian sampling distribution of the mean, which bootstrap-the-mean
and a plain Gaussian(0, SEM) both approximate.

Implementing bootstrap-the-mean is cheap because the inputs already exist. The per-
target n is empirical_data.sample_size in the YAML and is already plumbed to the
add_observation_noise call (target_df_scen['sample_size']). The population sample B
is what capture_bootstrap_samples returns. The transform is about three lines:
boot_mean = B[rng.integers(0, M, size=(K, n))].mean(axis=1). Place it in the
empirical branch of add_observation_noise, keyed on the already-passed
sample_sizes[i]: if n is given, resample-and-average boot to n before convolving;
if not, use boot as-is. That is a clean API (give me n and I return the mean's
noise; omit it and I return the individual's noise) and it lets the misleading
parametric /sqrt_n path be deleted, since the resample handles the narrowing
correctly for both paths without ever touching the distribution's shape by hand.

The catch is not that bootstrap-the-mean is scary because it surfaces more
outliers. The outlier count is an output, never a constraint; choosing the noise
width to manage how many targets fail is prior-tuning one level up, the same sin as
shifting a QSP median to match data. The actual catch is that bootstrap-the-mean is
only the sampling component of the correct noise model, which is SEM (+) tau^2.
Drop tau^2 and you have a narrow-wrong model, just as the unrescaled population
spread is a wide-wrong one; neither is correct, and swapping one for the other
relocates the error rather than removing it. The conflicts bare bootstrap-the-mean
surfaces are therefore not false -- they are the fingerprint of the discrepancy
term left out. So the correctness-respecting move is to build the actual correct
model (SEM plus an explicit, transparently asserted tau^2 where it cannot be
inferred), run it, and believe whatever outlier count falls out. The real obstacle
is tau^2 identifiability with one residual per target, not diagnostic comfort.

The one legitimate role for "how many it surfaces" is the sensitivity of the
outlier set to the noise assumption, not its absolute size. If the same targets
fail across every defensible noise model, they are structural and trustworthy. If
the set swings as the noise varies within its defensible range, the noise model is
load-bearing and neither count can be trusted -- the signal to pin the noise model
before reading any diagnostic. Running the wide band is defensible only if a given
run is explicitly severity-triage rather than inference, and even then correctness
costs nothing, because the most-outside targets stay most-outside under any
monotone noise model; the wide band's only effect is to suppress the count, which
is not a real benefit.

On the discrepancy floor itself: a hand-set floor ("plus/minus 20 percent, no
tighter") is ad-hoc, a regularizer with a free knob, a hidden prior frozen to a
point mass. The fix for "it is a tunable knob" is not to drop it but to stop tuning
it and infer it. The principled object is a discrepancy variance component, the
tau^2 of random-effects meta-analysis or the delta(x) of the Kennedy-O'Hagan
model-discrepancy framework (y_obs = eta(theta) + delta + epsilon), with its own
hyperparameters informed by the residual structure: if no theta can hit all the
means within their SEMs at once, the leftover tells you how big delta must be. It
collapses to a hand-set floor in our case only because of identifiability: one
cohort mean per observable gives one residual per target, and you cannot separate
"model wrong" from "measurement noisy" without replication (multiple independent
cohorts per observable, the textbook random-effects case) or a shared/smooth prior
on delta across related observables (a GP that lets neighboring targets pool
information). The floor is the no-replication corner of the right move, defensible
only as a transparent prior, never as a result.

The meta-point: there is no assumption-free noise model. sqrt(n) hides a
Gaussian-shape assumption, the empirical bootstrap hides an "x_obs is an individual"
assumption, the floor hides a frozen-prior assumption, bare SEM hides a "no model
discrepancy" assumption. The question is never which is clean but which assumption
is most defensible for the estimand and whether it is inferred or asserted.

## Current code reality (2026-06-07)

For the record, since the discussion above is partly aspirational. In
add_observation_noise (qsp-inference) the empirical path, where most targets land,
injects the bootstrap as-is: x_noisy = col * (boot[idx]/med_b), no sqrt(n). It
deliberately skips the rescale. So we are injecting individual-level population
spread directly as observation noise (too wide, wrong estimand for matching a
mean), not the flawed skewed-then-rescaled combination, which is not in the code.
The sqrt(n) rescale only touches the parametric fallback (the minority of targets
with no bootstrap), where it acts on a symmetric lognormal/Gaussian sigma, so the
shape critique does not apply there. One cosmetic bug: sbi_runner passes
sample_sizes, which flips the log banner to "(SEM-scaled)" even though the
empirical majority is not SEM-scaled; the banner is misleading.

So the concrete state is: wide individual-spread noise on most targets. This is a
wide-wrong model, not a correct one; "inside the band" is correspondingly weak
evidence and "outside" is strong (the persistent outliers failed even this generous
band). The minimal honesty fix is to relabel it (an individual-level tolerance
band, not SEM) and fix the banner. The correctness fix is to construct the actual
noise model -- bootstrap-the-mean for the sampling component plus an explicit tau^2
for discrepancy -- and read its outlier count as a result rather than tuning the
width to control it. The earlier draft of this note framed the upgrade as
deferrable "because it surfaces conflicts on a still-misspecified model"; that was
backwards. Surfacing the conflicts is the diagnostic working. The genuine reason to
sequence it after the worst structural fixes is only practical triage -- a target
failing by an order of magnitude is unaffected by noise-width bookkeeping, so the
worst misfits are worth fixing first -- and even that ordering survives under the
correct noise model, so it is a scheduling argument, not a reason to run a known-
wrong band.

## Why SD-convolution still is not population inference

Convolving the population SD onto a single-theta prediction does exactly one thing:
it widens each observable's marginal to resemble the population spread of that
observable. Population inference is a different object on four counts, and the SD
trick delivers none of them.

It asserts the spread rather than learning it. Convolving the observed SD takes the
population spread from the data and stamps it back onto the output; you learn
nothing new, you copied the marginal SD onto y_rep. Hierarchical inference treats
p(theta | phi) as unknown and infers phi, the mean and covariance of the mechanistic
parameters across patients. The output is a population in parameter space ("TGFb
secretion spans 10x across patients and co-varies with collagen rate").
SD-convolution never touches parameter space.

It keeps theta shared rather than varying. Under convolution every patient has the
same theta and the variation lives in output noise with no generator. A hierarchical
patient has its own theta_i and the observable spread emerges mechanistically. You
can follow a hierarchical patient through a treatment; you cannot follow a
noise-convolved one.

It gets the joints wrong. The mechanism makes one theta_i drive all observables, so
correlations come out right by construction. SD-convolution with independent noise
gives wrong joints, and even a hand-specified noise covariance only buys a
linear/Gaussian joint while the real one is nonlinear.

It does not attribute. Inference tells you which parameters carry the variance and
how they correlate; convolution tells you nothing about why patients differ.

The one-line contrast: SD-convolution answers "does a noisy measurement of my single
fitted model look like the data?", a model check dressed up as a population.
Hierarchical inference answers "what distribution of biological parameters generates
a cohort whose data looks like this?", the actual population. The SEM-versus-SD
choice does not change this verdict, it only changes the disguise: SEM noise leaves
y_rep visibly tight and obviously not a population, SD noise makes y_rep look like a
population but a Potemkin one. Only inferring phi gives a real population, which is
what hierarchical_sbi_workflow.py is for, and why noise tuning is the wrong tool if
virtual patients are the goal.

## Practical takeaways

- Keep the empirical-bootstrap observation noise; it fixed the marginal shapes.
- Do not switch to bare SEM. If anything, move toward SEM plus an explicit
  model-discrepancy floor rather than relying on full SD as a proxy.
- Treat the within-study independence assumption as the next thing to test. The
  cheapest experiment is to inflate the noise on co-measured target clusters
  (m2tam, cd8-fc) to reflect fewer effective observations, and see whether the
  persistent within-cluster conflict softens.
- Stop reading the PPC grids' y_rep as virtual patients. It is a posterior
  predictive model check. For virtual patients, use the hierarchical workflow,
  where the population covariance is fit by the mechanism instead of bolted onto
  the output.
