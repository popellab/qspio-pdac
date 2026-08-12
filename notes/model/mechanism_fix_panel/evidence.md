# The evidence

Every number below is measured. Where a check has a known limitation it is stated
rather than dropped.

## 0. How to read a corpus row

The model does not predict one patient. It predicts a **distribution over
patients**: parameters are drawn per patient from a population distribution, each
draw is solved, and the readouts form a cloud. A corpus row is a **quantile, mean
or sd of that cloud**, matched to the summary statistic the source printed about
its own cohort. So "the model's spread is 34x the reported spread" is a statement
about the population the model generates, not about noise, and it is the central
finding below. Nothing else about the population machinery matters for your
purpose.

The owner's own read, offered as a prior and not as a constraint: this is
expected to be **structural**. It has survived every fitting method tried over
months -- point estimates, neural posterior estimation, and now a full
hierarchical population fit -- and a defect that survives that is usually in the
equations rather than in the numbers fed to them. A single-parameter screen
agrees: see section 7.

## 1. The scale of the miss

The corpus is 138 rows: summary statistics (quantiles, means, sds, standard
errors) that published studies printed about cohorts of PDAC patients. The fit
predicts each row and compares under a block covariance carrying the source's
sampling error and the surrogate's error.

Whitened residual `z = L^-1 (y - tau)`, so `sum z^2` would be about 138 if the
model were right.

| where | sum z^2 over 138 rows |
|---|---|
| real corpus, mode {0,1,2} | 737.2 |
| real corpus, mode {4,6,7} | 755.3 |
| real corpus, mode {3} | 777.4 |
| **model's own data, at the true parameters** | **123.0** |
| model's own data, at the fitted parameters | 159.8 |

The last two rows are a calibrated null: data generated from this model at a known
parameter draw, refit, residual computed the same way. So the 5-6x excess is the
model failing to reproduce real data, not an artefact of the residual definition.

## 2. The posterior is multimodal, and 12 rows cause it

Eight independent chains fall into three tight clusters. Distances are Euclidean
in the 16 identified centre coordinates, each on a unit prior scale.

|  | {0,1,2,5} | {3} | {4,6,7} |
|---|---|---|---|
| within-cluster | 0.13-1.37 | - | 0.26-0.45 |
| to {0,1,2,5} | - | ~7.7 | ~9.7 |
| to {3} | 7.7 | - | ~6.1 |

R-hat on the centres is 2.42 median, 6.06 max. Dropping any single chain leaves
2.28-2.82, so this is not one bad chain.

Removing rows and refitting identifies what splits it:

| corpus | rows | R-hat median / max | max chain distance |
|---|---|---|---|
| full | 138 | 2.42 / 6.06 | 9.87 |
| drop `treg_fraction_baseline` | 137 | 2.87 / 6.52 | 10.04 |
| **drop the 12 CD8/GZMB fold-change rows** | 126 | **1.12 / 1.56** | 2.79 |
| drop both | 125 | 1.20 / 1.59 | 1.85 |

The 12 fold-change rows are what the posterior cannot reconcile. Dropping the
single worst-fitting row in the whole corpus changes nothing. (The 126-row fit is
still not converged, so the fold changes are the dominant cause and not the only
one. Four chains only; an eight-chain repeat is running.)

## 3. What the miss actually is, in the sources' own units

`tau` is the model's expectation of the number the paper printed. Ratio is
`tau / observed`. Three columns because the three modes disagree.

Fold change in CD8 and GZMB+ CD8, non-lesional to day 21, GVAX +/- nivolumab
(Li 2022 quantiles):

| row | observed | tau {0,1,2} | tau {4,6,7} | tau {3} |
|---|---|---|---|---|
| `cd8gzmb_fc_gvax` (upper q) | 4.63 | 377 (81x) | 48.6 (10x) | 91.9 (20x) |
| `cd8gzmb_fc_gvax` (mid q) | 3.29 | 35.4 (11x) | 4.78 (1.5x) | - |
| `cd8gzmb_fc_gvax` (lower q) | 2.71 | 11.1 (4x) | 0.891 (0.33x) | 2.77 (1.0x) |
| `cd8_fc_gvax` (upper q) | 22.3 | 229 (10x) | 70.2 (3x) | - |
| `cd8_fc_gvax` (lower q) | 2.88 | 7.66 (2.7x) | 1.42 (0.49x) | - |
| `cd8_fc_gvax_nivo` (upper q) | 8.51 | 250 (29x) | 0.885 (0.10x) | - |
| `cd8_fc_gvax_nivo` (lower q) | 3.16 | 10.0 (3.2x) | 0.00045 (0.0001x) | - |
| `cd8gzmb_fc_gvax_nivo` (lower q) | 1.07 | 15.2 (14x) | 0.00088 (0.0008x) | 5.53 (5x) |

Two things to note. The error has no single sign: one mode over-predicts CD8
expansion by up to 81x, another collapses the nivolumab arm to essentially zero.
And the model's *spread* across the population is far wider than the reported
spread: Li 2022's three quantiles span 2.71 to 4.63, a factor of 1.7, while the
model's span 11.1 to 377, a factor of 34.

CD8 and Treg at baseline:

| row | observed | tau {0,1,2} | tau {4,6,7} | tau {3} |
|---|---|---|---|---|
| `treg_fraction_baseline` | 0.0515 | 0.190 (3.7x) | 0.178 (3.5x) | 0.185 (3.6x) |
| `cd8gzmb_pct_baseline_li2022` (mid) | 0.00447 | 9.09e-05 (0.02x) | 0.00245 (0.55x) | 0.000523 (0.12x) |
| `cd8_pct_baseline_li2022` (lower) | 0.00894 | 9.69e-06 (0.001x) | 0.00118 (0.13x) | - |
| `cd8_density_baseline_jansen2021_dog1neg` (mean) | 228 | 231 (1.0x) | 165 (0.72x) | - |
| `cd8_density_baseline_liu2015` (sd) | 26.3 | 46.3 (1.8x) | 31.7 (1.2x) | - |
| `cd8_density_baseline_golesworthy2022` (sd) | 50.9 | 160 (3.1x) | 63.8 (1.3x) | - |

`treg_fraction_baseline` is over-predicted 3.5-3.7x in **every** mode. It is the
largest mode-independent miss in the corpus. The CD8 baseline *fraction* is wrong
by 50-900x in one mode and 2x in another, while the CD8 baseline *density* is
roughly right. Fraction and density disagreeing is worth attention.

Other rows missed in all three modes:

| row | observed | tau {0,1,2} | tau {4,6,7} | tau {3} |
|---|---|---|---|---|
| `m1_m2_ratio_gvax_nivo_d21` | 1.58 | 0.801 (0.51x) | 0.611 (0.39x) | 0.366 (0.23x) |
| `cd8cd137_pct_inTLA_gvax_d21` | 0.00529 | 0.000518 (0.10x) | - | - |
| `tumor_doubling_time` | 132 | - | - | 1.29e6 (9779x) |

## 4. The discrepancy model is being used as a mechanism patch

The fit carries a per-assay measurement model: a location offset `a` and a width
factor `b`, each with a `N(0, 0.29)` prior, indexed by a design over assay type
and quantity kind. Posterior means, in prior standard deviations:

| column | `a` {0,1,2} | `b` {0,1,2} | `b` {3} |
|---|---|---|---|
| `kind:foldchange` | +0.18 | **+2.19** | **+4.87** |
| `assay:ihc` | +2.06 | **-5.05** | **-4.47** |
| `assay:digital_histopathology` | **+3.78** | +0.33 | -0.98 |
| `assay:flow_cytometry` | **-2.73** | -0.04 | -0.57 |
| `kind:fraction` | -1.06 | +1.34 | +1.71 |

Several columns sit 2-5 prior sd from zero. The fold-change rows need almost no
*location* correction and an enormous *width* correction. This is the measurement
model absorbing what the mechanism got wrong.

## 5. What has been ruled out

**The inference is sound.** Data generated from the model's own prior, then
refit: R-hat 1.00 on every site, 0 divergences, 16 of 16 centre coordinates
identified, median |z| 0.59, and 88% of true values inside nominal 90% intervals.
The machinery recovers truth when the model generated the data.

**The surrogate is not the cause.** The fit uses a neural emulator of the ODE
solve. Its systematic offset was measured against the real simulator on 3441
held-out patients and subtracted from the prediction:

| | sum z^2 before | after |
|---|---|---|
| all 138 rows, mode {0,1,2} | 737.2 | 742.8 |
| the 12 fold-change rows | 272.5 | 248.3 |
| the 15 CD8 baseline rows | 88.6 | 114.4 |

Correcting for the emulator makes the total slightly worse. At the readout level
its largest systematic offset is 0.45 of its own spread, and no fold-change
readout is in the top 15. Limitation: measured at the prior centre, because that
is where the pool was drawn; nothing here bounds the emulator error at the fitted
parameters.

**A per-species scale factor cannot help the fold changes.** The model has an
optional multiplicative factor per species. It enters upstream of the readout
composition and the readout is handed both timepoints, so it cancels exactly in
any fold change. It is also currently disabled: no species declares one.

## 7. No single re-centring can fix this

`A = d tau / d mu_raw` is the corpus Jacobian, and under the prior one unit of a
column is one prior standard deviation. So the best a re-centring of parameter
`j` could possibly do is closed-form, and all 271 can be ranked. Against
`sum z^2 = 737.2`:

| parameter | step needed (prior sd) | misfit removed | left |
|---|---|---|---|
| `k_C_CD8_exh` | -20.0 | 57.7 | 679.4 |
| `k_TLA_release` | -15.6 | 55.5 | 681.7 |
| `n_stiff` | -14.4 | 55.2 | 681.9 |
| `E_50_Texh` | +5.7 | 47.2 | 690.0 |
| `k_CD8_basal_exh` | -0.9 | 42.4 | 694.8 |

The best single parameter removes 8% of the misfit and needs a 20-sigma step.
This is a linearisation at the prior centre, so those numbers are an optimistic
bound, and a single parameter is a rank-one move against a misfit that is not
rank-one. Read it as: the corpus is not missed along any one parameter's
direction.

An earlier independent check agrees. In June, the maximum absolute partial
correlation between the CD8 fold-change target and any of 260 parameters was
**0.042** -- nothing has leverage on it.

## 8. A known bifurcation in the in-tumor CD8 balance

From the project's own June investigation, offered because it is measured, not
because it is the answer. Treat it as a hypothesis to falsify.

In-tumor effector renewal is `k_CD8_T_pro * CD8 * (1 - occupancy)`, competing
with four exhaustion drains that are each proportional to CD8. Every term
vanishes at `CD8 = 0`, so **zero is a fixed point of the effector/Tpex cascade**,
and its stability flips when renewal falls below the summed drains. A reduced
model put the bistable window at `k_CD8_T_pro` in **[0.09, 0.18]**, with
monostable fill above 0.18.

Three facts sit next to that:

- The **live** value of `k_CD8_T_pro` is **0.1196** with cv 0.5765, from the
  stage-1 posterior that shadows the CSV. That is inside the window, and at one
  population sd the patients span roughly [0.067, 0.213] -- across both
  thresholds. (`parameters_PDAC.m` says 0.05. It is not the operating point.)
- A guard against the collapse branch, a constitutive CD8 homing flux
  `k_CD8_seed`, was added in June and **removed 2026-07-13**, on the argument
  that a supply-chain fix had eliminated the collapse branch. The CD4 analogue
  `k_Th_seed` was deliberately kept, its bistability being "still unfixed".
- A separate note from 2026-07-17, installing a density-dependent crowding death,
  states: "the in-tumor CD8 balance sits at a bifurcation (below it CD8
  collapses, above it the coupled tumour/immune loop diverges to NaN; ~30% of
  prior draws blow up and the ~62 cells/mm^2 target lives on that edge)."

A population drawn across a fold in the map produces a bimodal cloud rather than
a wide one, which would show up exactly as section 3 does. Whether the current
model still has that fold is being checked directly and is not yet known.

## 6. What is not known

- Whether the emulator is biased at the fitted parameters rather than at the
  prior centre. That needs new simulator runs.
- Whether the residual non-convergence after dropping the fold changes is a
  second mode or four-chain noise.
- Whether the 46 targets sitting at mean `z^2` 2.7, against a null of 0.93, are
  individually fine or collectively slightly off.
