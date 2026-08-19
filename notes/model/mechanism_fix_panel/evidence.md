# The evidence

Every number below is measured. Where a check has a known limitation it is stated
rather than dropped. Several earlier diagnoses were tested and failed; they are
kept in section 6 so you do not spend your effort re-proposing them.

## 0. How to read a corpus row

The model does not predict one patient. It predicts a **distribution over
patients**: parameters are drawn per patient from a population distribution, each
draw is solved, and the readouts form a cloud. A corpus row is a **quantile, mean
or sd of that cloud**, matched to the summary statistic the source printed about
its own cohort.

This matters more than anything else in this brief. A row whose ratio is wrong
can be wrong because the model's *centre* is wrong, or because the model's
*spread* is wrong, and those have completely different fixes. Where a source
printed three quantiles, all three are given below, because the progression
across them separates the two.

`tau` is the model's expectation of the number the paper printed. **Ratio is
`tau / observed`**, so 1.00 is perfect, 0.02 is fifty times too low.

## 1. The scale of the miss

The corpus is 132 rows of published summary statistics about cohorts of PDAC
patients. Whitened residual `z = L^-1 (y - tau)` under a block covariance
carrying the source's sampling error and the surrogate's error, so `sum z^2`
would be about 132 if the model were right.

Measured on the previous 138-row corpus (see section 2 for what changed):

| where | sum z^2 |
|---|---|
| real corpus | 737.2 |
| **model's own data, at the true parameters** | **123.0** |
| model's own data, at the fitted parameters | 159.8 |

The last two rows are a calibrated null: data generated from this model at a
known parameter draw, refit, residual computed the same way. The 5-6x excess is
the model failing to reproduce real data, not an artefact of the residual
definition.

## 2. What was removed from the corpus, and why you should not chase it

The corpus previously carried four CD8 and GZMB+CD8 **fold-change** targets, 12
rows, each `post/pre` per patient off a linear-axis scatter. They were the worst
rows in the corpus and they made the posterior multimodal. They have been
retired, and **the multimodality went with them**: eight chains that sat in three
clusters up to 9.9 apart with R-hat 2.42 now sit 2-3 apart at R-hat ~1.14.

They were a data pathology, not a mechanism failure. Dividing by a
near-detection-limit baseline turns an additive reading error into a `1/pre`
relative error; at the target's own stated reading error the propagated error
accounts for 44% of the observed log-variance and 174% at the top of its stated
range. Division also biases upward by Jensen, and with n=6 the upper quartile was
one of the two lowest-baseline patients.

Both endpoints are already in the corpus as absolute levels, and the
within-patient pairing is carried by a declared cohort overlap, so nothing was
lost.

**Do not propose mechanisms for CD8 fold-change over-prediction.** That signal
was measurement, and it is gone.

## 3. The central finding: the population is over-dispersed, centres are right

Measured at the fitted point, `n_cloud=250`. All rows baseline unless named.

**Every density row's centre is right.** These are the cleanest rows in the
corpus, from four independent studies:

| row (mean or median) | observed | tau | ratio |
|---|---|---|---|
| `cd8_density_baseline_jansen2021_dog1neg` | 228 | 231 | **1.02** |
| `cd8_density_baseline_jansen2021_dog1pos` | 220 | 239 | 1.09 |
| `cd8_density_baseline_liu2015` | 67.7 | 64.5 | 0.95 |
| `cd8_density_baseline_golesworthy2022` | 40.5 | 64.3 | 1.59 |
| `cd4_helper_density` (median) | 88 | 90.6 | **1.03** |
| `treg_density_baseline` (median) | 14 | 16.7 | 1.19 |
| `treg_fraction_cd4` (mean) | 0.346 | 0.297 | 0.86 |
| `th_exhausted_fraction` (mean) | 0.75 | 0.638 | 0.85 |

**Every spread row is 1.8-3.2x too wide**, in every lineage:

| row (sd) | observed | tau | ratio |
|---|---|---|---|
| `cd8_density_baseline_liu2015` | 26.3 | 46.3 | 1.76 |
| `cd8_density_baseline_jansen2021_dog1neg` | 15 | 32.8 | 2.19 |
| `cd8_density_baseline_jansen2021_dog1pos` | 33 | 68.3 | 2.07 |
| `cd8_density_baseline_golesworthy2022` | 50.9 | 160 | 3.15 |
| `cd8_treg_ratio` | 23.8 | 61.4 | 2.58 |

**And the quantile rows show it directly.** Where a source printed q25/q50/q75,
the ratio climbs monotonically: the model's median is right and its cloud is far
too wide on both sides.

| row | q25 | q50 | q75 |
|---|---|---|---|
| `cd4_pct_nonLA_gvax_d21` | 0.38 | **0.98** | 2.95 |
| `cd4_pct_nonLA_gvax_nivo_d21` | 0.24 | 0.57 | 1.95 |
| `treg_pct_nonLA_gvax_d21` | 0.26 | 0.57 | **1.01** |
| `treg_pct_nonLA_gvax_nivo_d21` | 0.18 | 0.32 | 0.85 |
| `treg_density_baseline` | 1.01 | 1.19 | 2.27 |
| `cd4_helper_density` | 0.89 | 1.03 | 1.87 |

A correct median with a 3-8x too-wide spread is the dominant pattern in this
corpus. **This is the thing to explain.** What in the model makes the
patient-to-patient spread of a tumour lymphocyte density two to three times wider
than every study reports?

## 4. CD8 as a fraction of nucleated cells is separately, and much more, wrong

The one lineage that is not merely over-dispersed is CD8 measured against
`nucleated_total_T`. Here even q75 is far low:

| row | q25 | q50 | q75 |
|---|---|---|---|
| `cd8_pct_baseline_li2022` | 0.001 | **0.02** | 0.29 |
| `cd8_pct_nonLA_gvax_d21` | 0.01 | 0.03 | 0.16 |
| `cd8_pct_nonLA_gvax_nivo_d21` | 0.01 | 0.07 | 0.48 |
| `cd8gzmb_pct_baseline_li2022` (median) | - | 0.02 | - |

This sits against `cd8_density_baseline_*` being **right** (1.02, 1.09, 0.95),
and both use the same numerator, `CD8_total_T`. At baseline the arithmetic
isolates the denominator:

- Rows whose denominator is `nucleated_total_T`: `cd8_pct_baseline_li2022` and
  `cd8gzmb_pct_baseline_li2022`, both **~50x low**.
- Rows at the same timepoint without it: every density row, plus
  `treg_fraction_cd4` (`Treg/CD4_total_T`), all **right**.

So at baseline the model's `nucleated_total_T` appears to be roughly **50x too
large**. An independent estimate from the areal side put the total nucleated
density about **57x** above the histology literature. Two different routes, same
order of magnitude.

**The open inconsistency, which is yours to resolve if you can.** At day 21 the
same denominator does *not* look 50x wrong: `cd4_pct` and `treg_pct` at d21 have
medians of 0.98 and 0.57, which a 50x denominator error would make impossible,
while `cd8_pct` at d21 is still 0.03. Either the denominator error is
scenario-dependent, or the day-21 and baseline cohorts differ in a way the model
is composing wrongly (baseline li2022 is an EUS-FNB biopsy, n=16; d21 is a
surgical resection), or CD8 specifically has a second defect on top. Naming which
of these it is, from the code, is the single most valuable thing you can return.

`nucleated_total_T` is defined in `core/modules/aggregate_observables_module.m`
and sums cancer, all T cells, macrophages, MDSC, four DC pools and four
fibroblast pools. Check its membership and its units against what an mIHC "% of
all nucleated cells" measurement actually counts.

## 5. treg_fraction_baseline, the largest single-row miss, is a consequence

`treg_fraction_baseline` = `V_T.Treg / Tcell_total_T` is over-predicted **3.69x**
at z = -7.6, the largest mode-independent miss in the corpus. It is not a Treg
defect. Put the model's own density rows into its formula:

    16.7 / (231 + 90.6 + 16.7) = 0.049      observed 0.0515

The model's densities already reproduce this row's observed value. It misses only
because tau is a **population quantile, not a ratio of medians**: with a left tail
of virtual patients carrying almost no CD8, the ratio `Treg/(CD8+CD4)` develops a
heavy right tail and its median lifts to 0.19.

Treg density (1.19), Treg/CD4 (0.86) and Treg as a percent of nucleated cells
(1.01 at q75) are all fine. **Do not propose Treg mechanism fixes for this row.**
It is section 3's over-dispersion viewed through a ratio that amplifies a left
tail, and it will move when that moves.

## 6. What has been ruled out, by measurement

Each of these was a live hypothesis that was tested and failed. Re-proposing one
without new evidence is not useful.

**The inference machinery.** Data generated from the model's own prior, then
refit: R-hat 1.00 on every site, 0 divergences, 16 of 16 centre coordinates
identified, median |z| 0.59, 88% of true values inside nominal 90% intervals.

**The surrogate.** The fit uses a neural emulator of the ODE solve. Its
systematic offset was measured against the real simulator on 3441 held-out
patients and subtracted: total `sum z^2` moved from 737.2 to 742.8, i.e. under
2% and in the wrong direction. Limitation: measured at the prior centre, so
nothing here bounds emulator error at the fitted parameters.

**A CD8 bifurcation.** A reduced model had suggested a bistable window in
`k_CD8_T_pro` at [0.09, 0.18], with the live value 0.1196 sitting inside it. This
was tested directly by sweeping `k_CD8_T_pro` from 0.026 to 0.226 through that
window: the response is **smooth**, log density 1.63 to 5.59, no fold. No readout
cloud showed a gap wider than 1 sd with mass on both sides. There is no
bifurcation at the operating point.

**A missing stromal/myeloid term in the tumour volume `V_T`.** `simbio_init.m`
builds `V_T` from cancer and T cells only, which looks like an omission. It is
not: `fibroblast_module_enhanced.m` **replaces** that rule with a version
carrying macrophages, all four CAF pools and collagen. Modules rewrite each
other's rules by positional index, so the assembled model is the ground truth and
the module source is not. The genuine omission (MDSC, 4 DC pools, CD8_vic) is
3.75% of the nucleated count.

**Any single re-centring.** `A = d tau / d mu_raw` is the corpus Jacobian and one
unit of a column is one prior sd, so the best a re-centring of parameter `j` could
do is closed-form and all 271 were ranked. The best single parameter removes 8% of
the misfit and needs a 20-sigma step. An independent June check agrees: the
maximum absolute partial correlation between the CD8 target and any of 260
parameters was 0.042.

**A per-species scale factor.** It enters upstream of readout composition and
cancels exactly in any ratio across timepoints. Also currently disabled.

## 7. The discrepancy model is being used as a mechanism patch

The fit carries a per-assay measurement model: a location offset `a` and a width
factor `b`, each `N(0, 0.29)`, indexed by a design over assay type and quantity
kind. Posterior means in prior standard deviations:

| column | `a` | `b` |
|---|---|---|
| `assay:ihc` | +2.06 | **-5.05** |
| `assay:digital_histopathology` | **+3.78** | +0.33 |
| `assay:flow_cytometry` | **-2.73** | -0.04 |
| `kind:fraction` | -1.06 | +1.34 |

Several columns sit 2-5 prior sd from zero, and the width factors are where it is
most extreme. The measurement model is absorbing what the mechanism got wrong,
and the direction it is being pushed corroborates section 3.

## 8. What is not known

- Whether the emulator is biased at the fitted parameters rather than at the
  prior centre. That needs new simulator runs.
- Whether the day-21 and baseline `nucleated_total_T` behaviour can be reconciled
  (section 4).
- Whether the residual non-convergence after retiring the fold changes is a
  second mode or a mixing problem. Current evidence says mixing: n_eff was 15-21
  of 12,000 draws with R-hat 1.14.
</content>
