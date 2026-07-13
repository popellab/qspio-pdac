# The joint TME corner is empty: what prevalence weighting found

2026-07-13. First run of the top-down VPop (`workflows/run_vpop.py`) against the
current 30k pool (θ-hash `aea87f17`, model `multi_scenario_v5_qual_migration`).

## The finding

The VPop cannot be built. Weighting the cloud to reproduce the observed patient
distributions drives the effective sample size to **12 patients out of 20,838**.

This is not a solver artifact and not a tuning knob:

- **Control passes.** Feed the cloud its OWN marginals as the target and the weights
  come out near-uniform: ESS 82.8%, median TV distance 0.0000. When the target is
  reachable the machinery does the right thing.
- **More simulation will not help.** ESS is flat in cloud size (~10-12 at N=2,500 and
  at N=20,838; the ESS *fraction* falls as 1/N). A region with real probability mass
  would give ESS growing linearly with N. It doesn't — the weighting is concentrating
  on a fixed handful of tail draws, not finding a subpopulation.
- **It is not one bad target.** Leave-one-out is flat: dropping any single observable
  moves ESS from 18 to at best 20 (1.1x). The tension is distributed.
- **It is the JOINT, not the marginals.** ESS by number of baseline observables jointly
  matched: 1 obs 85%, 2 obs 76%, 3 obs 70%, 5 obs 13%, 8 obs 4.5%, 12 obs 0.8%,
  24 obs 0.06%. Any single observed marginal is cheap to hit. Past ~5 the model can
  only satisfy them together by leaning on freak draws.

So: every observed marginal is individually reachable; they are not jointly reachable.
The region of parameter space where the model reproduces the whole observed TME at once
is, for practical purposes, empty.

## Why this was invisible until now

**Every calibration metric we have is marginal.** Posterior-predictive coverage asks,
per observable, "does the posterior cloud cover the datum" — 55/63 inside the 90% CI on
the June-30 run. Wasserstein distance is per-target. Neither ever asks whether one
patient can satisfy all of them at the same time. Prevalence weighting is the first
diagnostic in this repo that scores the joint, and the joint fails.

This is the same tension already recorded from other angles -- the d21 composition
conflict, and the finding that "the vigorous T-cell mode satisfying CD8 density is
jointly incompatible with m2tam / tumor_fold / Treg." Those were read as bimodality or
as target conflicts. They are the same object seen through a marginal lens.

## What it does NOT mean

- Not a prior-width problem. A wider prior gives a more generous *proposal*; it cannot
  manufacture a joint region that the model's structure forbids.
- Not the deferred joint-output extraction (design doc 13.3/13.4). That work would give
  us the *data's* correlation structure. We don't need it yet: matching the observed
  **marginals** jointly is already impossible. It stays correctly deferred.
- Not an argument against the top-down VPop. The method worked exactly as designed --
  including refusing to fake a fit, and reporting support deficiency on
  `cd8cd137_pct_inTLA_urelumab_d21` (the cloud does not reach that datum at all).

## Next

The question to answer is *which* observables are mutually incompatible, and through
which shared mechanism. The ESS-vs-k curve above used an arbitrary observable order; a
greedy or exhaustive search over subsets would name the incompatible set. That is the
natural follow-up, and it is cheap (the cloud is already simulated -- each fit is a
sub-second L-BFGS on stored observables, no simulator in the loop).

Until then, a defensible virtual population is not achievable on this model as it
stands, and reporting one would mean either a cohort of ~12 duplicated patients or a
ridge-softened fit whose max TV distance is 0.5 (i.e. not a fit).
