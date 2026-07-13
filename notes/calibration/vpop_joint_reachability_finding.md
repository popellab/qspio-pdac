# What prevalence weighting found: a reachable core, and a named blocker set

2026-07-13. Top-down VPop (`workflows/run_vpop.py`) against the 30k pool (θ-hash
`aea87f17`, `multi_scenario_v5_qual_migration`), 46 across-patient targets.

> **This note supersedes a first draft that claimed "the joint corner is empty."**
> That was wrong -- it generalised from an arbitrarily-ordered observable subset. The
> corrected result is narrower and more useful. Two dead ends are recorded at the bottom
> so nobody re-walks them.

## The result

**A usable virtual population exists over 23 of the 46 observables** -- ESS 1,246 of
20,838 (6.0%), max TV distance 0.002, median 0.000. That is a near-perfect fit with a
healthy cohort behind it.

**The other 23 cannot be joined to that core.** Forcing any one of them in drops ESS
below 1,000, and the set is not arbitrary:

- **CD8 / exhaustion axis:** `cd8_density_baseline_pooled`, `cd8_pct` (gvax and
  gvax+nivo), `cd8exh_pct` (both arms), `cd8_treg_ratio`, `total_til_density`,
  `th_exhausted_fraction`, `cd8cd137` (both), `cd8gzmb_fc`
- **Macrophage polarization axis:** `m2tam_pct` (both arms), `m1tam_pct`, `m1_m2_ratio`
  (baseline and gvax+nivo)
- **Stroma / other:** `collagen1_protein_level`, `cdc1_density_baseline`,
  `nk_fraction_baseline`, IL6, CCL2, VEGF

This is the same CD8 + macrophage-composition cluster the calibration work has been
circling from other angles (the d21 composition tension; "the vigorous T-cell mode
satisfying CD8 density is jointly incompatible with m2tam / tumor_fold / Treg"). The
VPop names it as a *set* rather than a series of individual misses.

## The conflict is HIGHER-ORDER, which is why nothing else caught it

- **Individually, the blockers are mostly fine.** `m1_m2_ratio_gvax_nivo` is inside the
  observed IQR for **90.3%** of the cloud, `m1tam_pct` 69%, `cd8gzmb_fc` 70%, IL6 62%.
  Individually trivial; jointly impossible.
- **Pairwise conflict is essentially absent.** Scoring every pair against the
  independent-tilt expectation `ESS(i,j) / (ESS_i·ESS_j/N)` gives a median ratio of
  **1.00**, with only 0.4% of pairs below 0.5.
- **Leave-one-out is flat** (drop any single observable from the full 46: ESS 18 -> 20).

So the incompatibility only materialises when many observables are demanded at once. No
single-target metric (Wasserstein), no marginal coverage check (PPC: 55/63 inside the
90% CI), and no pairwise diagnostic can see it. **Every calibration metric in this repo
is marginal.** Prevalence weighting is the first one that scores the joint.

## Two dead ends (do not repeat)

1. **"Empty intersection" is meaningless.** Counting cloud members inside the observed
   IQR of *all* 46 observables gives zero -- but so would a perfect model with a perfect
   population, since a real patient sits in any observable's IQR only ~50% of the time
   and 0.5^46 ~ 1e-14. Combinatorics, not misspecification. Scrapped.

2. **Raw ESS collapse is NOT by itself evidence of misspecification.** Matching many
   marginals by importance weighting costs ESS multiplicatively even for a good model.
   The discriminator is how ESS scales with cloud size N:

   | k obs | N=2500 | N=5000 | N=10000 | N=20838 | reading |
   |---|---|---|---|---|---|
   | 5  | 13.0% | 12.1% | 12.9% | 12.5% | fraction constant -> ESS grows with N -> plain IS cost |
   | 12 | 1.24% | 1.20% | 0.89% | 0.76% | transitional |
   | 24 | ESS 12 | ESS 11 | ESS 10 | ESS 12 | ESS *absolutely* flat -> thin fixed set -> genuine |

   Only the flat-in-N regime is real unreachability. (And the k=24 row above used an
   arbitrary observable order that happened to include blockers -- greedily ordered, 23
   observables sit at ESS 1,246. Order matters by ~100x; always report which set.)

Controls that passed: feeding the cloud its own marginals gives ESS 82.8%, TV 0.0000, so
the machinery is sound. `cd8cd137_pct_inTLA_urelumab_d21` is support-deficient (only
0.63% of the cloud reaches it at all). The restriction classifier accepts 100% of the
pool -- the θ were already drawn through it at sim time, so the plausibility filter is a
no-op on a pool-derived cloud.

## What to do

1. **A VPop on the 23-observable core is shippable now**, provided the 23 excluded
   targets are named in the paper rather than quietly dropped.
2. **The blocker set is a prioritised structural to-do**, and a sharp one. The best trace
   target is `m1_m2_ratio_gvax_nivo`: 90% individually reachable, yet incompatible with
   the core -- so the defect is in how the model *couples* macrophage polarization to the
   rest of the TME, not in its M1/M2 level. (Consistent with the standing finding that
   the macrophage arm is an abundance problem, not a polarization one.)
3. **Not the fix:** wider priors (a more generous proposal cannot manufacture a joint
   region the model's structure forbids), more simulation (ESS is flat in N on the
   blocker-containing sets), or the deferred joint-output extraction (that supplies the
   *data's* correlation structure; the observed *marginals* are already jointly
   unreachable).
