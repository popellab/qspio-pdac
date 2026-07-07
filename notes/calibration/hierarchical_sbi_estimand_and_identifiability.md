# Hierarchical SBI: run results, identifiability, and the estimand question

Working notes from the first end-to-end hierarchical-SBI runs (2026-07-01). Records
what we ran, the diagnostics, and the open design question that the results force.
Companion to `observation_noise_and_virtual_patients.md` (noise model) and
`population_sample_schema_design.md` (across-patient sample schema).

## What the hierarchical mode does

`sbi_runner --hierarchical` infers population hyperparameters phi = (mu, omega) per
QSP parameter, rather than one theta per patient. Each training example is one
cohort: draw phi from a hyperprior, draw `n_cohort` patients theta ~ LogNormal(mu,
omega), simulate all of them through the fused simulator across the five scenarios,
and reduce each observable to a [median, IQR] pair across the cohort. Concatenating
those pairs over all observables and scenarios gives the summary vector. The NPE
learns q(phi | summary). At inference we build the observed summary from the
calibration targets (median from the reported center, IQR from each target's
across-patient population samples), condition on it, and draw virtual patients from
the resulting posterior over phi.

The observed IQR half only carries information when the target's spread is genuine
inter-patient variability (`population_spread: across_patient`), which is why the
across-patient sample migration mattered. Center-only targets fall back to a
CI95-derived width.

## Runs

All three used the merged codegen mxstep cap (CV_ONE_STEP step ceiling) and the
restriction classifier on cohort theta. Scenarios: baseline_no_treatment,
clinical_progression, gvax_neoadjuvant, gvax_nivo_neoadjuvant,
gvax_nivo_urelumab_neoadjuvant. 262 QSP parameters, 124-dimensional summary vector
(62 observables x [median, IQR]).

- Shakeout, tau=0.5, 200 cohorts x 10: restriction filter 1971/2000 viable (98.6%),
  sim 311s, 140/200 valid cohorts, pipeline complete.
- Confirmation, tau=0.7, 200 cohorts x 10: restriction filter 1869/2000 viable
  (93.5%), sim 318s, 151/200 valid cohorts. The stricter threshold rejects more
  slow-growth / pathological theta upstream, so cohort validity actually rose (151
  vs 140) with no straggler blow-up. tau=0.7 confirmed as a good operating point.
- Full run, tau=0.7, 2500 cohorts x 10: `figures/sbi_hierarchical`. Restriction
  filter 23185/25000 viable (92.7%), sim 804s on 1250 HPC array tasks, 1912/2500
  valid cohorts, NPE converged in 46 epochs (best val loss 378.7), 500 VPs saved.

## The identifiability finding

Per-hyperparameter recovery R^2 (posterior mean vs ground truth over 191 held-out
test cohorts) is essentially zero: median -0.013, best is mu_Ve_T at 0.39, exactly
one parameter above 0.2, zero above 0.5, and only 134 of 524 hyperparameters even
positive. The mu's recover slightly better than the omega's (spread is harder to
pin than center), and the handful that move at all are the usual movers
(k_C1_growth, k_Mac_death, k_M2_pol, growth and volume parameters).

The important point is that this is flat across scale. The 200-cohort shakeout and
the 2500-cohort full run give the same ~0 R^2. Ten times the training data moved
nothing, so this is not an under-powering problem. It is under-determination: we
are asking the NPE to recover 524 hyperparameters (262 mu + 262 omega) from a
124-dimensional summary. Even before the nonlinear degeneracy of the simulator that
map is four times rank-deficient. It is the same parameter-degeneracy wall the flat
multi-scenario SBI hit (correlated effects on shared observables), reproduced at the
population level.

The failure splits sharply between center and spread, and this is the crux. Counting
params above an R^2 threshold:

  mu (center):  >0.3: 1   >0.1: 9   >0.05: 16   >0.02: 36   (of 262)
  omega (spread): >0.3: 0   >0.1: 0   >0.05: 1   >0.02: 8   (of 262)

So population centers are weakly identifiable for a couple dozen parameters (Ve_T at
0.39, then N_IL2_CD4, k_Mac_death, k_C1_growth, k_M2_pol, cDC1/cDC2_recruit, which
are exactly the PRCC movers, so it is real signal on the right params), but the
population spread omega is not identifiable for a single parameter (best is
rho_Treg_max at 0.093, nothing clears 0.1). omega is the entire reason to run
hierarchical SBI rather than flat SBI, so this is the finding that matters: with the
current 10-patient-cohort summary the VP spread is prior-driven (tau_omega around the
CSV sigma), not data-calibrated. We recover roughly where the population sits and
nothing about how wide it is.

omega is identified only through the IQR channel, and the 10-patient IQR is the
noisy, sample-size-mismatched estimate discussed below, on top of 262 omega's mapping
through only 62 IQR values (more degenerate than the mu side, which at least sees 62
medians). This makes the emulator (design 2 below, arbitrary-n cohorts) the option
that actually targets the broken channel rather than a nice-to-have, and it means any
viable design must infer far fewer omega's (a handful, not 262).

The median_contraction_mu = 0.89 initially looked like an overconfidence flag, but
checking the code defuses it. Contraction is measured against the NPE training
prior, which `_build_hyperprior` deliberately widens to 3x the sampling hyperprior
(mu SD tau_mu*3 = 1.5 vs the hyperprior's 0.5). A posterior that simply falls back
to the hyperprior width therefore reads as contraction = 1 - 0.5^2/1.5^2 = 0.889,
which is essentially the 0.891 reported. So the posterior variance is ~0.25 ~ 0.5^2:
the NPE is returning approximately the hyperprior, not a confident tight blob. That
is the correct Bayesian behavior under non-identification (hand back the prior where
the data is uninformative), not overconfidence.

So the two diagnostics agree on the safe reading. R^2 ~ 0 is genuine (true mu varies
SD=0.5 across test cohorts, so there is signal, and the posterior mean explains
almost none of it), and the near-hyperprior posterior means the VPs are honest:
data-informed in the handful of identified directions (Ve_T, growth and macrophage
params) and hyperprior draws (the original prior population) everywhere else. It is a
joint-consistent posterior-predictive sample, not a per-parameter-calibrated
population, and it does not misrepresent confidence it does not have. The machinery
is working correctly; the ceiling is purely the information content of a 124-dim
summary against 524 hyperparameters.

## Experiment: restricting the inferred hyperparameter set (tier-1)

Ran the same full pool through the NPE but inferring (mu, omega) only for the
PRCC tier-1 params (26 of the 262 survive into the QSP block), holding the rest
at the hyperprior. The cohort sims are unchanged, so this reuses the cached pool
byte-for-byte (1912 valid cohorts, identical) and only retrains the flow. It
isolates the *output-side* rank relief: the flow now models 52 phi instead of
524, but all 262 params still vary in the cohorts, so the held-out params keep
injecting variance into the summary. `figures/sbi_hierarchical_tier1`.

The center axis improves a lot, and specifically for the right params. mu
recovery R^2 for the movers (full-262 -> tier1-26):

  k_M2_pol      0.102 -> 0.548     d_pore_ref    0.101 -> 0.199
  k_Mac_death   0.126 -> 0.375     rho_Treg_max  0.049 -> 0.183
  N_IL2_CD8     0.100 -> 0.305     f_stroma_max  0.048 -> 0.173
  k_C1_growth   0.121 -> 0.275     d_crit_APC    0.113 -> 0.218

Five params now clear R^2=0.2 (full run had one), nine clear 0.1. Contraction
agrees: k_M2_pol's mu posterior SD drops from ~0.47 (essentially the hyperprior)
to ~0.31, i.e. genuinely below the hyperprior width now, and the other top
movers with it. So the full-262 run was spending flow capacity across a mostly
degenerate 524-dim target and pulling the identifiable centers back toward the
prior; restriction lets them sharpen 2-5x. This is a bankable result: the
production hierarchical run should infer a PRCC-restricted set, not all 262. It
also confirms mu's ceiling was partly dimensionality, not pure degeneracy.

The spread axis does not recover. omega median R^2 stays -0.014, and only one
param crosses 0.1 (rho_Treg_max, 0.093 -> 0.239, which more than doubled, so a
little omega signal exists and restriction concentrates it). Everything else
stays under 0.06 even with 26 omega's now mapping through 62 IQRs (output side
over-determined). So restriction alone (case a: infer fewer, still vary all)
does not resuscitate spread.

That leaves the open question for omega: is it dead because the held-out params'
omega still pollutes the observed IQRs (confounding, fixable by fixing the
nuisances at a point value so only the inferred params vary), or because a
10-patient IQR just does not carry recoverable omega for most params
(information starvation, fixable only by clean large-n IQRs, i.e. the emulator)?
Case (a) cannot separate these. The decisive next test is case (b): hold the
non-inferred params at their median in the cohort draws (zero their omega) and
re-simulate, then infer the 26. If omega lights up it was confounding; if it
stays dark the 10-patient channel is starved and only the emulator (arbitrary-n
cohorts through a surrogate) can help. Note (b) requires a fresh ~800s sim
because fixing the nuisances changes theta, and even (b) may need n_cohort > 10
to give omega a precise enough IQR to invert.

## Is it the flow? (flow-independent ceiling test)

Before spending a re-sim on the omega question, checked whether omega's failure
is the NPE flow being undersized (the hierarchical path uses a modest MAF:
hidden_features 64, num_transforms 3) rather than missing information. Dumped the
raw cohort summaries + full φ (`cohort_arrays.npz`) and fit a gradient-boosting
regressor (HistGradientBoosting, tree-based so scale/copula-invariant) from the
124-dim summary to each parameter's μ and log ω, held-out R². GBM has effectively
unlimited flexibility for this tabular map and, unlike the NPE, no
prior-fallback, so its held-out R² is a generous ceiling on what any flow could
extract.

GBM tracks the NPE almost exactly, which both validates the harness and settles
the question:

  param            GBM_mu  NPE_mu   GBM_omega  NPE_omega
  k_M2_pol         +0.585  +0.548   -0.017     -0.014
  N_IL2_CD8        +0.300  +0.305   -0.125     -0.037
  k_C1_growth      +0.316  +0.275   -0.086     +0.011
  d_pore_ref       +0.208  +0.199   -0.115     -0.019
  rho_Treg_max     +0.209  +0.183   +0.394     +0.239

On μ the two agree tightly (and for d_crit_APC the NPE beat GBM, 0.218 vs 0.092,
so the flow is not under-extracting anywhere). On ω the GBM ceiling is also ~0:
median -0.095 over 262 params, negative for nearly every mover, only rho_Treg_max
above 0.3 — and the NPE already recovers that one. So a larger flow or longer
training cannot resurrect ω; a flow can only approach the GBM ceiling, and that
ceiling is ~0. Flow capacity and NN training are ruled out. This is consistent
with the flat-SBI capacity sweep (R^2 flat across 15x network size) and with the
tier-1 result (a *smaller* effective flow improved μ).

Confirmed this directly with a capacity/transform sweep at full 262-dim (pool
reused, no re-sim). A 24.5M-parameter NSF flow (256 hidden x 8 transforms, spline
transforms, ~70x the default MAF's 354k) recovered the movers *worse* than the
tiny default MAF: k_M2_pol mu R^2 0.102 (MAF-262) -> -0.009 (big-NSF-262) ->
0.548 (MAF-26, tier-1); every mover collapsed to ~0. The big flow overfit — val
loss 454 (worse than the MAF's 379), early-stopped at 21 epochs as validation
diverged, because 24.5M params on 1721 cohorts is wildly overparameterized. So
capacity and richer transform layers do not just fail to help, they hurt, while
reducing the output dimension (tier-1) is what recovers the signal. The binding
constraint is the number of cohorts available to pin down the output-dimensional
density; the only levers are fewer output dims (restriction) or more cohorts (the
emulator), never a bigger/fancier network.

The ω ceiling also shows *where* spread is recoverable. Top GBM ω: rho_Treg_max
0.39, cDC1_recruit_target_T 0.14, k_MDSC_rec 0.12, rho_Mac_max 0.08,
cDC2_recruit_target_T 0.06 — all abundance / carrying-capacity / recruitment
params, i.e. params whose variability maps one-to-one onto the spread of a
cell-density observable we measure. For rates, EC50s, and deep-mechanism params
the 10-patient IQR carries essentially no ω information. So ω is not globally
dead; it is recoverable exactly where a parameter's spread shows up directly in
an observable's spread, and the binding constraint everywhere else is the noise
of a 10-patient IQR, not the flow. That points the fix at patients-per-cohort
(the emulator's arbitrary-n cohorts), not at flow size — and it means we did not
need the case-(b) re-sim to rule out the flow.

## Sample-size structure of the observed data

Pulled the explicit `sample_size` field from every calibration target. Two regimes:

- Treatment targets (day-21 GVAX / nivo / urelumab observables): n = 6-10. The
  fixed cohort size of 10 is a near match here.
- Baseline TME targets: n ranges from 8 (collagen) through the Sivagnanam cluster
  (n=113), CAF fractions (n=215), cd8_treg_ratio (n=166), treg_fraction_cd4
  (n=198), up to cd8_density_pooled (n=702) and apcaf (n=962).

So the fixed-10 cohort matches the treatment arm but is far off the baseline arm.
The direction of the mismatch matters: the high-n baseline across-patient targets
carry a razor-sharp observed IQR, but the NPE trained on 10-patient IQRs (which have
~25% sampling CV) reads that sharpness as populations-could-scatter-this-much and
returns a wider omega than the data justify. So the mismatch makes us under-confident
on omega for exactly the parameters where we have the most data, not overconfident.
The two giant ones (apcaf n=962, treg_fraction_baseline n=85) are center-only, so
their n does not touch the IQR channel.

Capping the emulated cohort size (e.g. at 40) does not fix this: quantile sampling
SE scales as 1/sqrt(n), so a 40-pool carries ~4x the IQR noise of a real n=700
sample. You cannot manufacture information the pool does not contain, so bootstrap-up
from a small pool does not recover it either. Honest ways to match n cheaply:

1. Analytic n-noise injection. Estimate the population median/IQR/density from a
   shared per-cohort pool, then add the closed-form quantile sampling noise
   (proportional to 1/sqrt(n)) per target instead of simulating it; subsample
   exactly for n <= pool (preserves the skewed small-n sampling distribution of the
   treatment targets). Reuses the existing add_observation_noise channel. The pool
   still has to estimate the population IQR to better precision than the target's
   real noise, so the very-high-n targets keep a floor.
2. Emulator. Train a surrogate theta -> observable on the existing pool and draw
   arbitrary-n populations through it for free. The only design with no n-ceiling;
   cost is surrogate error (must be good in the tails) plus engineering.
3. Effective-n cap as a modeling choice, not a compute hack. cd8_density_pooled
   (n=702) pools across studies, so its sharp spread is partly inter-study
   heterogeneity, which violates the single-LogNormal assumption. Capping effective
   n there is defensible on modeling grounds, but only for the genuinely pooled
   targets.

## Emulator feasibility (measured on the cached pool)

Before committing to the emulator, measured how accurate one can be from the
sims we already have. The hierarchical_training pool parquets store the full
per-patient (θ, observable) pairs (262 `param:*` + `ts:*` columns, ~12k viable
of 25k baseline rows), so a forward emulator θ→observable is fittable offline
with no new sims. Fit a per-observable gradient-boosting model, held-out R², and
— the metric that actually matters for the ω channel — the emulator residual SD
relative to the within-cohort (ω-driven) spread. If residual ≳ within-cohort
spread, the IQR-through-emulator measures emulator error, not ω.

First pass (log transform for positive observables, raw otherwise): median R^2
0.71, but only 2/26 observables had resid/within < 0.5 and 9/26 had resid/within
> 1 — worst of all the density observables (cdc1 R^2 0.22, cdc2 R^2 ~0 in raw
space, tam 1.97, mdsc 1.39), which are exactly the ones whose ω carries signal.
That looked like a wall. It was mostly a transform artifact: those densities are
zero-inflated and heavy-tailed, so raw-space regression is hopeless. Refitting
with an asinh transform:

  cdc1  R^2 0.22 -> 0.80   resid/within 11.7 -> 0.70
  cdc2  R^2 ~0   -> 0.79   resid/within huge -> 0.80
  tam   R^2 0.56 -> 0.90   resid/within 1.97 -> 0.47
  mdsc  R^2 0.60 -> 0.89   resid/within 1.39 -> 0.52
  icaf  R^2 0.38 -> 0.87   resid/within 1.80 -> 0.46
  mycaf R^2 0.70 -> 0.86   resid/within 1.85 -> 0.58

So with per-observable transforms and just a plain GBM on the existing sims, the
emulator reaches R^2 ~0.8-0.9 on the observables that matter and the residual
sits at ~0.5-0.8 of the within-cohort ω-spread across the board — usable, but
not pristine. The emulator still injects half-to-most of the ω-spread as noise,
so its per-observable residual should be carried as a known noise floor in the
observation-noise model (the NPE must know the emulated IQR is blurred), not
assumed zero. A tuned NN / more sims would shrink resid/within further if needed.

Two implementation commitments follow. (1) Emulate in the right per-observable
space (log / asinh), quality-gate each observable by resid/within, and fold the
residual into the noise model. (2) Cohort n is the *true per-target* sample size,
never a global "total n": draw a large patient pool per cohort through the
emulator, then compute each target's median+IQR from a subsample of size equal
to that target's real `sample_size` (heterogeneous n across observables). Total-n
training would make the training IQR near-noiseless, mismatched against a noisy
real IQR at inference, and the NPE would fabricate ω-confidence the data never
supported. The emulator's value is making per-target n-matching cheap, not
letting training n exceed the real observation n.

This also finishes the ω question the n=10 recovery test left open. That test was
n=10 on both sides, so it measured "ω recoverable from a 10-patient IQR" (dead
for most params). It never measured ω recovery at the real baseline n of 200-960,
because we never trained there. The emulator's honest payoff is running cohorts
at the true per-target n and seeing how many baseline density params' ω come
alive at n=700 that were invisible at n=10.

## The estimand question

The current setup commits to one population, theta ~ LogNormal(mu, omega), from
which every observed summary (baseline TME and GVAX day-21) is an exchangeable draw.
That treats the Sivagnanam resection cohort (n=113) and the Zheng GVAX trial cohort
(n=6-10) as the same distribution and uses both spreads to identify the same omega.
The two are different studies with different inclusion criteria, so the exchangeability
is questionable.

Three coherent estimands:

- A. One exchangeable population (current). Use all spreads. omega ends up dominated
  by the dense baseline data. Correct only if the cohorts really are exchangeable.
  Bonus: agreement between baseline-implied and treatment-implied omega is a model
  falsification check.
- B. The treatment cohort is the estimand. Baseline targets become center-only
  (anchor mu and keep the untreated TME mechanistically right), and the treatment
  cohort's spread defines omega, i.e. the population we will actually predict for.
  Cost: omega then rests on n~10 cohorts, and parameters only observed at baseline
  (CAF subtype fractions, cDC1/cDC2 densities) get no spread constraint at all and
  fall back to prior.
- C. Population-of-populations. Each cohort gets its own (mu_c, omega_c) from a
  shared hyper-distribution. Honest when the cohorts are related but distinct. More
  machinery.

Cross-scenario parameter coverage is lopsided and forces part of the choice.
Baseline-only parameters can only get their spread from baseline; treatment-only
parameters only from treatment. So center-only-ing the baseline is not a soft dial,
it hard-drops an entire block of parameters' population spread.

The identifiability result collapses the estimand question and a dimensionality
question into one. No estimand escapes 524-through-124. Whatever population we
target, we can only honestly claim to infer (mu, omega) for the identifiable subset
(the ~30-70 PRCC-significant parameters that actually move observables) and must let
the degenerate remainder ride the prior explicitly. So the decision to make before
any sample-size machinery: which parameters do we claim to calibrate the population
of, and against whose cohort's spread.

## Open decisions and next steps

1. Resolve the estimand: which cohort the VPs represent (drives the summary vector,
   which parameters get (mu, omega), and which spread defines omega). Downstream use
   decides this: predicting trial/treatment outcomes leans B or C; broad
   population/mechanism uncertainty (OBED framing) leans A or C.
2. Restrict the inferred hyperparameters to the PRCC-identifiable subset and hold the
   rest at prior, mirroring the flat-SBI tiering. Required regardless of estimand.
3. Verify the contraction metric definition before trusting the current VP spread.
4. Sample-size handling (design 1/2/3 above) only after 1 and 2, since it is
   second-order relative to identifiability.

Artifacts: `figures/sbi_hierarchical` (full run), `figures/sbi_hierarchical_shakeout`
(tau=0.5), `figures/sbi_hierarchical_shakeout_tau07` (tau=0.7 confirmation).
