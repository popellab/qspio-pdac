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

---

# Addendum (2026-07-13, later): a solver bug, the corrected ranking, and the nivo result

## A bug in the weighting, now fixed

The first blocker ranking was contaminated. `build_quantile_constraints` digitized the
observed sample naively, so values tied AT a bin edge all fell on one side. Bootstrap
samples off a coarse published summary often have an atom at their own median, which
skewed that target from 0.500 to 0.444.

That is not a harmless wobble. Two observables the model treats as the SAME variable --
a readout in two arms the model cannot tell apart -- then received **contradictory**
targets at the same threshold (44.4% below vs 50% below). The dual has no solution, the
optimiser exploited floating-point differences between the two columns, weights blew up
to 54x uniform, and ESS collapsed *while TV distance still looked perfect*. It reads
exactly like a joint conflict and is not one.

Fixed with a mid-rank ECDF (split tied mass across its edge). On the m1tam gvax /
gvax+nivo pair -- previously the strongest apparent conflict of all 1,035 pairs -- ESS
goes **5,675 (27%) -> 20,612 (98.9%)**, max weight 54x -> 1.1x.

**Retracted:** "m1tam is the sharpest coupling defect." It is not a blocker at all; it
joins the core. **Survives:** the 23-observable reachable core (ESS now 1,291) and the
23-observable blocker set on the CD8 / macrophage / stroma axes.

## Corrected offender ranking

`conflict = ESS(core+i) / (ESS_core * ESS_i / N)`. Below 1 = fights the core beyond its
own individual difficulty.

**Worst overall -- both individually hard AND conflicting:**
- `m2tam_pct_nonLA_gvax_nivo_d21` -- conflict 0.53, solo 12.7%, joint ESS 88
- `m2tam_pct_nonLA_gvax_d21` -- conflict 0.64, solo 18.9%, joint ESS 155

**Pure coupling defects -- individually easy, cannot coexist with the core:**
- `total_til_density` -- conflict 0.60, solo **85.1%**
- `PDAC_VT_IL6_tumor_tissue_diagnosis` -- conflict 0.66, solo **89.0%**

**Individually unreachable -- plain misses, NOT coupling (conflict >= 1; the core even
helps them). Chasing these as coupling bugs is wasted effort:**
- `cd8cd137_pct_inTLA_urelumab_d21` -- solo 0.1%, IQR reach 0.6% (support-deficient)
- `th_exhausted_fraction` -- solo 7.8%
- `cd8cd137_pct_inTLA_gvax_d21` -- solo 13.6%
- `m1_m2_ratio` (baseline) -- solo 14.6%

So the coupling story is the **macrophage / infiltrate / IL-6 block**: M2 TAM fraction at
d21, total TIL density, and tissue IL-6 are what the model cannot reconcile with the rest
of the TME. Consistent with the standing "macrophage arm is abundance, not polarization"
finding.

## The result that does NOT depend on the solver at all

Comparing simulated and observed **treatment effect sizes** directly (median per-patient
nivo/gvax ratio at d21):

| readout | MODEL nivo/gvax | OBSERVED nivo/gvax |
|---|---|---|
| treg_pct | **1.0003** | **2.64** |
| cd8exh_pct | 0.918 | **1.92** |
| cd4_pct | **1.0004** | **1.43** |
| m2tam_pct | **1.0001** | **0.75** |
| cd8_pct | 1.017 | 1.018 |
| m1tam_pct | 1.000 | 1.000 |

**Nivolumab is essentially inert in the model's d21 TME composition.** The data say adding
nivo multiplies Tregs by 2.6x, exhausted CD8 by 1.9x, and CD4 by 1.4x, and cuts M2 TAMs to
0.75x. The model returns 1.000 for every one of them. Across the cloud the gvax and
gvax+nivo columns are correlated at r = 0.995-0.9999 for CD4%, CD8%, CD8_fc, CD8exh%,
m1tam, m2tam and treg% -- the model literally cannot tell the two arms apart.

This is a direct simulator-vs-data comparison with no weighting involved, so it is
independent of everything above, and it is probably the most important thing here. It also
explains a lot: if the anti-PD-1 arm produces no differential TME response, then the
gvax+nivo targets are near-duplicates of the gvax targets wherever the data differ, and no
amount of calibration can satisfy both.

**This is now the top structural question**, ahead of the macrophage coupling: why does
nivo move nothing? (`k_reinvig` too weak / the exhausted-CD8 reflux not feeding the
composition readouts / PD-1 occupancy not reaching the polarization arm.)
