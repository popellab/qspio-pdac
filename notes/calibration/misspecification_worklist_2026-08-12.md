# Misspecification worklist, 2026-08-12

What the population fit says is wrong with the model, ordered by how much of the
corpus each item moves. Every number here is measured. Items that were proposed
and then failed a direct test are kept at the bottom so they are not re-tried.

Corpus is **132 rows over 52 targets**. The numbers quoted per item below were
measured on the previous 138-row corpus at `chains8_08e/map_off`, whose three
modes are `{0,1,2,5}`, `{3}`, `{4,6,7}`; they are quoted separately because an
average over chains 9.6 apart describes no point in particular. The modes were
the fold-change ratios and are gone with them (item 3). A re-measurement on the
current corpus is running as `levels8b` / `lvdispb`.

## Where this stands, end of 2026-08-12

Eight items became one. Four closed in a single day, three of them because they
turned out to be views of the fourth.

| item | state |
|---|---|
| 1. `nucleated_total_T` 50x too large | **REFUTED.** Pool median CD8/nucleated 0.0186 vs 0.0171 observed. The isolation was statistic type, not denominator |
| 2. `treg_fraction_baseline` 3.7x over | **CLOSED.** A ratio over a left-tailed cloud. Every Treg quantity is right |
| 3. fold-change rows | **CLOSED.** Retired as a ratio pathology; took the multimodality with them |
| 4. `V` 2 to 4x too tight | **EVIDENCE RETIRED**, and the direction is probably inverted. Needs re-measurement |
| **5. the cloud is over-dispersed** | **OPEN. The single live mechanism defect.** 1, 2 and 4 all fold into it |
| 6. eq:disc absorbing mechanism error | symptom of 5, not an item. Partly dissolved with 3 |
| 7. three consistent-sign rows | open, lower priority, genuinely separate |
| 8. June carryover | open, and item 8's `cd4_pct` bullet needs rewriting now 1 is refuted |

**The one thing to explain:** why the model's patient-to-patient spread is two to
three times wider than every study reports, while its centres are right to
0.85-1.19.

**The methodological lesson, since it cost most of the day.** Three of the four
closures came from reading a ratio as a location error without first asking which
STATISTIC the row reports. A mean rides the right tail of a wide cloud and looks
correct; a q25 collapses. Check the statistic before proposing a mechanism.

---

## 1. `nucleated_total_T` is too large, and in one mode physically impossible

**Status: REFUTED (2026-08-12, later the same day).** The denominator is not too
large. Measured per patient from the pool's stored species by
`workflows/campaign/pool_composition.py`, at baseline over the 6201 patients that
solve:

| CD8 / nucleated, baseline | q25 | q50 | q75 |
|---|---|---|---|
| pool, per patient | 0.00187 | **0.01860** | 0.08806 |
| observed, Li 2022 | 0.00894 | **0.01710** | 0.02890 |

The median sits on the observed value. The same `nucleated_total_T` expression,
fed the model's own species, reproduces what the source printed.

**Why the isolation below looked clean and was not.** It confounded denominator
with STATISTIC TYPE. Every row in the "right" column reports a **mean or se**;
every row in the "50x low" column reports a **quantile**. A mean is held up by
the right tail of an over-dispersed cloud and stays correct; a q25 is destroyed
by the left tail. One cloud, two statistics, no denominator error. Check which
statistic a row reports before reading a ratio as a location error.

The composition also kills two panel proposals that followed from the same bad
framing: the TLA pools `CD8_total_T` excludes are a median 0.94% of all CD8 with
no patient above 50%, and `V_T.C_x` is 2.24% of the denominator. Both real, both
about 25x too small to be the effect.

Folded into item 5, which is the whole of it.

**Caveat on how far the pool can be read.** `pool_meta.json` has
`pool_tau_s 0.5`, `mu_scale 0.25` and 32 components: the pool is deliberately
over-dispersed for training coverage. So its SPREAD is by construction and is not
evidence about the fitted population's spread. Its CENTRE is usable, since
component 0 sits at `mu_0`. The over-dispersion evidence in item 5 comes from
`misfit.py` at the fitted point and does not depend on any of this.

Separately: **62% of pool patients do not solve.** The species columns are 37.8%
finite. June's note recorded ~30% blowing up; it is now much worse, and the
survivors are a censored population.

---

### The refuted claim, kept for the reasoning

**Status:** open, root cause still unknown, but CORROBORATED by a second and
independent route on 2026-08-12 (`tregmis3`, `n_cloud=250`, chains {0,1,2}).

At baseline the corpus splits cleanly on whether a row's denominator is
`nucleated_total_T`:

| baseline row | denominator | ratio tau/observed |
|---|---|---|
| `cd8_pct_baseline_li2022` | `nucleated_total_T` | **0.02** |
| `cd8gzmb_pct_baseline_li2022` | `nucleated_total_T` | **0.02** |
| `cd8_density_baseline_jansen2021_dog1neg` | areal | 1.02 |
| `cd8_density_baseline_liu2015` | areal | 0.95 |
| `cd4_helper_density` | areal | 1.03 |
| `treg_density_baseline` | areal | 1.19 |
| `treg_fraction_cd4` | `CD4_total_T` | 0.86 |

Every row carrying that denominator is ~50x low; every row without it is right.
That is the same defect the 57x areal estimate above found, reached without any
areal projection or any histology comparison.

**Open inconsistency, and the sharpest question in this file.** At day 21 the same
denominator does not look 50x wrong: `cd4_pct_nonLA_gvax_d21` has a median ratio
of 0.98 and `treg_pct_nonLA_gvax_d21` 0.57, which a 50x denominator error makes
impossible, while `cd8_pct` at d21 is still 0.03. Either the error is
scenario-dependent, or the baseline and d21 cohorts differ in a way the model
composes wrongly (baseline li2022 is EUS-FNB biopsy n=16, d21 is surgical
resection), or CD8 carries a second defect on top of the denominator. Handed to
the panel as the highest-value question.

The density and percentage readouts share the numerator `CD8_total_T`, so their
ratio is CD8-free and tests the denominator alone. Implied nucleated areal
density:

| | cells/mm^2 |
|---|---|
| data (Jansen density, Li 2022 pct) | 13,333 |
| model, mode {0,1,2} | 754,902 |
| model, mode {4,6,7} | 24,738 |
| what a section can physically hold | 10,000 to 20,000 |

The density readout is right on its own (tau 231 against 228 observed), so
`CD8/V_T x projection` is sound and the error sits in `nucleated_total_T`, about
57x too large in mode {0,1,2}.

Consequence: every "fraction of nucleated cells" row is depressed by the same
factor. That is `cd8_pct`, `cd8gzmb_pct`, `cd8exh_pct`, `cd4_pct`, `treg_pct`,
`m1tam_pct`, `m2tam_pct`, `cd8cd137_pct`. It explains CD8 density being right
while CD8 fraction is 900x low: same cells, broken denominator.

**RETRACTED root cause (2026-08-12).** The claim below, that `V_T` omits the
stromal and myeloid volume, is WRONG. `simbio_init.m:147` is only the INITIAL
rule. `fibroblast_module_enhanced.m:829` REPLACES it with the authoritative
version, which already carries macrophages via `M_total*vol_Mcell`, all four CAF
pools with their own volumes, and a collagen term. `macrophage_module.m:304`
appends to the same rule earlier. The model is assembled across twenty modules
that mutate one another's rules by POSITIONAL index, so reading `simbio_init`
alone does not tell you what any rule finally says. Read the generated SBML, or
`cpp/qsp/ode/ODE_system.cpp`, which are the assembled model.

What the final rule genuinely omits, against `nucleated_total_T`, is `MDSC`, the
four dendritic pools, and `CD8_vic`. Measured over 6201 pool patients that is
3.75% of the nucleated count at the median, worth x1.10 on `V_T` (x1.44 at p95).
Real, worth a one-line fix for consistency, and far too small to matter here.

`NK` is in neither sum and has a `vol_NK` on the model. `NK_module.m:152`
documents that its volume was deliberately left out of `V_T`: it produced a
positive feedback loop, since `V_T` scales NK recruitment and recruited NK would
add to `V_T`, which diverged before evolve-to-diagnosis. That hazard applies to
any cell whose recruitment reads `V_T`, and is worth knowing before adding terms.

**So item 1's cause is unknown.** The 57x itself also needs redoing before it is
quoted again: it compares `cd8_pct` q50 against `cd8_density` mean, two different
statistics of a skewed distribution, from two different studies with different
assays and ROI definitions. Measure the model's areal nucleated density directly
from the cloud at the fitted phi, like for like, before chasing it.

---

**Superseded text, kept so the reasoning is not re-tried.** `simbio_init.m:147`
builds the tumour volume from cancer cells and T cells only:

```
V_T = V_Tmin + ((C_x+C_total)*vol_cell + (CD8_exh+CD8_pex+Th_exh+T_total)*vol_Tcell)/Ve_T
```

while `aggregate_observables_module.m:52` counts macrophages, MDSC, all four
dendritic populations and all four CAF populations in `nucleated_total_T`. Those
cells are in the denominator and contribute no volume, so they accumulate without
the tumour growing to hold them and cells per mm^2 rises without bound. In a
disease that is mostly desmoplastic stroma this is not a small term.

Corroborating: `Ve_T`, the only other quantity in that rule, is the second
strongest sensitivity in seven of eight chains. It is the single knob available
to trade volume against cell count, and it is being leaned on because the rule is
missing terms.

**Fix:** add the myeloid and CAF populations to the `V_T` rule with their own cell
volumes. `vol_myCAFcell` and `vol_apCAFcell` are already in the parameter table
carrying `packing_limit` roles, so this looks like an omission rather than a
design choice.

Separately the physical bound is not enforced anywhere and the corpus does not
pin it, which is why one mode can sit 40x past it. A total-nucleated-density
target, or a restriction, would remove that mode on its own.

**Verify by:** recomputing the table above after the fix. Mode {0,1,2} must land
inside the physical bound. Expect every `_pct_` row to move up together, which is
a strong test: they should not need individual tuning.

---

## 2. `treg_fraction_baseline` over-predicted 3.5 to 3.7x in every mode

**Status: CLOSED (2026-08-12). Not a Treg defect and not a mechanism defect of
its own.** Measured by `tregmis3` (29785372) at `n_cloud=250`, chains {0,1,2}.
Everything below the rule was the hypothesis; it did not survive.

Every Treg quantity in the corpus is fine. Treg density 1.19 of observed, Treg as
a percent of nucleated cells 0.26/0.57/1.01 across quartiles, `treg_fraction_cd4`
0.86. CD4 helper density is 1.03, essentially exact. So the three-way split below
resolves to none of the three.

Put the model's own density rows into this row's own formula,
`V_T.Treg / Tcell_total_T`:

    16.7 / (231 + 90.6 + 16.7) = 0.049       observed 0.0515

The model already reproduces this row's observed value. It misses only because
tau is the **expected population quantile, not a ratio of medians**: the cloud
carries a left tail of virtual patients with almost no CD8, `Treg/(CD8+CD4)`
develops a heavy right tail in those patients, and the median of the ratio lifts
to 0.19.

So this row is a view of the over-dispersion in item 5, through a ratio that
amplifies a left tail. It will move when that moves, and re-centring `rho_Treg_max`
would break three rows that are currently right in order to patch one.

**Order correction.** "Fix Treg first and re-measure CD8" was the wrong order.
Treg is downstream of the CD8 spread, not upstream of it.

---

### The hypothesis this replaced, kept for the reasoning

**Status:** open, being measured (`tregmis2`). The next item to work.

Its denominator is `Tcell_total_T`, i.e. Foxp3+/CD3+, a fraction of T CELLS and
not of nucleated cells. So it shares nothing with the `_pct_` rows in item 1 and
is a separate defect, which is why it misses in the opposite direction.

`Treg/(CD8 + CD4)` too high by 3.6x has three possible causes: too much Treg, too
little CD8, or too little CD4. CD8 density is about right (tau 231 against 228),
which leaves Treg or CD4.

**Treg and CD8 are coupled, so this is not a clean three-way split.** The
Treg-driven exhaustion term is `k_Treg_CD8_exh * Treg/(CD8+Treg)`, which
SATURATES: as CD8 falls the per-cell rate approaches `k_Treg_CD8_exh` whatever
Treg does. June's note is explicit that this makes it the dominant collapse driver
and that v23's lower Treg could not rescue an already-collapsed CD8. Two
consequences. A Treg excess may be UPSTREAM of the CD8 misfits rather than beside
them, which would fold items 2 and 5 together. And the fraction is partly
self-reinforcing, since the CD8 deficit Treg excess produces also inflates
`Treg/(CD8+CD4)`. Fix Treg first and RE-MEASURE CD8, rather than both at once.

`rho_Treg_max` is among the top sensitivities in the k=16 basis (0.706), and
June's v23 "rho_Treg_max re-center" is recorded as having worked once. Suggestive,
not evidence; wait for numbers.

Observed 0.0515, tau 0.190 / 0.178 / 0.185 across the three modes. n=85,
z = -7.61 / -7.21 / -7.43, mean z^2 57.9. The largest mode-independent miss in the
corpus, and the single worst row.

It moves in the OPPOSITE direction to the fraction rows in item 1, which is worth
understanding before either is touched. Check its denominator first.

**Not a convergence driver.** Dropping this row alone leaves R-hat at 2.87 against
2.42 for the full corpus, so it changes nothing about the multimodality.

---

## 3. The fold-change rows are a ratio pathology, not biology

**Status: CLOSED (2026-08-12).** The four targets are in
`calibration_targets/excluded/` and its README carries the diagnosis. Details of
the closure are at the end of this file.

Twelve rows over four targets, and the only rows whose removal converges the fit:
dropping them takes `mu_c` R-hat from 2.42 to 1.12 and maximum chain separation
from 9.87 to 2.79.

**Why they are ill-conditioned.** `fc = post / pre`, read off a linear-axis
scatter where the reading error is additive and stated as 0.1 to 0.5 percentage
points. For the six GVAX patients the baselines are 3.32, 2.24, 0.82, 3.16, 0.56
and one below detection. Propagating the read error through the ratio:

| digitization error | share of the observed log-variance | without patient 06 |
|---|---|---|
| 0.10% | 7% | 0% |
| 0.25% | 44% | 3% |
| 0.50% | 174% | 12% |

At the top of the stated range the entire observed spread is consistent with
digitization noise. Patient 06 alone carries nearly all of it.

Two further problems. Division is asymmetric: low noise on `pre` inflates the
ratio without bound while high noise only compresses it, so by Jensen the fold
change is biased UPWARD and the bias grows as `pre` goes to zero. And with n=6 the
upper quartile is essentially one patient, here one of the two with the smallest
baselines, so q75 = 22.3 is set by the least determined observation in the
direction the bias pushes.

The GZMB targets are worse: their baselines are 0.14 to 0.88 percent, so at
delta = 0.25% the denominator error runs 0.28 to 1.79. Patient 03's baseline is
smaller than the reading error. That is why `cd8gzmb_fc_gvax` is the worst row in
the corpus at 81x over.

**Fix: replace the ratios with paired levels.** The within-patient pairing does
not need the ratio. `cohorts.yaml` already declares `li2022_baseline` and
`li2022_arm_a` to be the same 6 patients (and `arm_b` the same 10), and
`bootstrap_V` draws the same simulated patient for both cohorts, so `V` already
carries the within-patient covariance between a pre row and a post row.

- `cd8_fc_nonLA_gvax_d21`, `cd8_fc_nonLA_gvax_nivo_d21`: **free to drop.** Pre
  (`cd8_pct_baseline_li2022`) and post (`cd8_pct_nonLA_gvax_d21`,
  `..._nivo_d21`) both already exist.
- `cd8gzmb_fc_nonLA_gvax_d21`, `cd8gzmb_fc_nonLA_gvax_nivo_d21`: the pre exists
  (`cd8gzmb_pct_baseline_li2022`), the post does not. Two new targets needed,
  from the per-patient endpoints already in the fold-change targets' provenance:

| new target | n | q25 | q50 | q75 |
|---|---|---|---|---|
| `cd8gzmb_pct_nonLA_gvax_d21` | 6 | 0.00802 | 0.01265 | 0.02072 |
| `cd8gzmb_pct_nonLA_gvax_nivo_d21` | 10 | 0.00432 | 0.00865 | 0.02495 |

**Verify by:** `nocd8fc` (drop only the two redundant CD8-total fold changes,
eight chains). If R-hat falls, the ratio was the problem and no information was
lost doing it.

---

## 4. `V` is 2 to 4x too tight on quantile rows

**Status: EVIDENCE RETIRED (2026-08-12), and the sign is probably backwards on the
corpus that remains.** Two problems with what is below.

Its three measured rows are `cd8_fc_gvax` q25, q50 and q75, all fold-change rows,
all retired with item 3. The "data's log sd" column they were compared against is
the ratio pathology itself: an n=6 bootstrap of a statistic whose spread was
mostly reading error divided by a near-zero baseline. So `V` was not too tight
against reality, it was too tight against a corrupted spread.

And the direction contradicts item 5. This item argues `V` is too tight because
the plug-in cloud is NARROWER than reality. Item 5 measures the plug-in cloud as
two to three times WIDER than reality. Both cannot hold, and item 5's evidence is
the one that is not built on the retired rows. If the cloud is too wide then
`bootstrap_V` returns error bars that are too LOOSE, which would mean the corpus
is being under-weighted rather than over-weighted.

The mechanism paragraph below is still correct and still worth keeping: the
sampling variance is calibrated to the model's assumed spread at the plug-in, so
it inherits whatever that spread gets wrong. That is exactly why it must be
re-measured once item 5 moves, and not before.

**To re-measure:** the same comparison on the 132-row corpus, against rows whose
reported spread is trustworthy.

---

### The retired measurement, kept for the mechanism argument

**Status:** open. Affects the whole corpus, not one target.

`V`'s own band against an honest n=6 bootstrap of the same patients:

| row | V's log sd | data's log sd | too tight by |
|---|---|---|---|
| `cd8_fc_gvax` q25 | 0.22 | 0.87 | 4.0x |
| `cd8_fc_gvax` q50 | 0.22 | 0.85 | 3.8x |
| `cd8_fc_gvax` q75 | 0.39 | 0.72 | 1.8x |

With an honest n=6 error bar, the q25 and q50 rows would not miss at all: the
model's tau sits inside the 90% interval of the data's own bootstrap for both.

**Mechanism.** `bootstrap_V` resamples the MODEL's cloud at the cohort size, so
the n=6 discount is calibrated to the model's assumed spread at the plug-in
rather than to the patients in hand. Where the plug-in is narrower than reality
every quantile row gets an error bar that is too tight. 104 of the 138 rows are
quantiles.

**Note.** Bootstrapping the observed patients instead is NOT the fix. Under the
model the reported statistic is the statistic of n patients drawn from the
model's population, so its sampling variance is the model's own; using the data
would let the same numbers set both the target and its error bar. The defect is
the plug-in, not the use of the model.

---

## 5. The cloud spans seven orders of magnitude in CD8 density

**Status: open, and PROMOTED to the headline defect (2026-08-12).** Items 1 and 2
both reduce to it, and it is now measured across every lineage rather than
asserted from the CD8 tail alone.

At the fitted phi the population runs from 1.9e-4 cells/mm^2 at p5 to 347 at p95.
Real immune-cold PDAC is low but nonzero, a few to tens per mm^2. The low end is
unphysical whatever the mechanism.

**The centres are right and only the spread is wrong.** From `tregmis3`,
`n_cloud=250`, chains {0,1,2}:

Centres, from four independent studies, ratio tau/observed: `cd8_density` 1.02 /
1.09 / 0.95 / 1.59, `cd4_helper_density` 1.03, `treg_density` 1.19,
`treg_fraction_cd4` 0.86, `th_exhausted_fraction` 0.85.

Spreads, every `sd` row in the group: 1.76, 2.19, 2.07, 3.15, 2.58. **All high,
none low.**

And the quantile rows show it directly, as a monotone climb in the ratio:

| row | q25 | q50 | q75 |
|---|---|---|---|
| `cd4_pct_nonLA_gvax_d21` | 0.38 | 0.98 | 2.95 |
| `cd4_pct_nonLA_gvax_nivo_d21` | 0.24 | 0.57 | 1.95 |
| `treg_pct_nonLA_gvax_d21` | 0.26 | 0.57 | 1.01 |
| `treg_density_baseline` | 1.01 | 1.19 | 2.27 |
| `cd4_helper_density` | 0.89 | 1.03 | 1.87 |

A correct median with a 3-8x too-wide spread, in every lineage that has quantile
rows. This is the dominant pattern in the corpus and the thing to explain.

Note what it rules out about the fix: this is not something a re-centring can
touch, and CLAUDE.md's standing warning applies directly, that widening a prior
over-disperses the population and masks mis-centring. The candidate causes are
`omega` being too wide, the `omega` role table's 0.70 default on 172 of 271
parameters, or a mechanism whose gain amplifies parameter spread into readout
spread.

---

## 6. eq:disc is absorbing mechanism error as assay effect

**Status: a symptom of item 5, not an item.** Partly dissolved with item 3: the
`kind:foldchange` column no longer exists, so the coefficient that sat 2 to 5
prior sd out has nothing left to strain against. What remains is `assay:ihc` at
`b = -5.05`, a WIDTH correction pulling hard downward, which is the measurement
model trying to narrow an over-dispersed cloud. That is item 5 seen through
eq:disc, and it should relax on its own when item 5 moves. Do not fix it here.

Posterior means in prior standard deviations, `N(0, 0.29)` prior:

| column | a {0,1,2} | b {0,1,2} | b {3} |
|---|---|---|---|
| `assay:ihc` | +2.06 | -5.05 | -4.47 |
| `assay:digital_histopathology` | +3.78 | +0.33 | -0.98 |
| `assay:flow_cytometry` | -2.73 | -0.04 | -0.57 |
| `kind:foldchange` | +0.18 | +2.19 | +4.87 |

Several columns 2 to 5 prior sd out. The fold-change rows need almost no location
correction and an enormous width correction, which is item 3 seen through the
measurement model.

---

## 7. Consistent-sign misses in every mode

**Status:** open, lower priority.

| row | observed | tau {0,1,2} | tau {4,6,7} | tau {3} |
|---|---|---|---|---|
| `m1_m2_ratio_gvax_nivo_d21` | 1.58 | 0.801 | 0.611 | 0.366 |
| `cd8cd137_pct_inTLA_gvax_d21` | 0.00529 | 0.000518 | | |
| `tumor_doubling_time` | 132 | | | 1.29e6 |

`tumor_doubling_time` is mode {3} only and is 9779x over.

---

## 8. Carried over from June, still unresolved

From `d21_composition_tension_diagnosis.md` and
`cd8_fc_vaccine_expansion_deficit.md`:

- the CD8 to CD4 coupling wall (v17 Th-niche decoupling failed and was reverted)
- the Th exhaustion knife-edge, driven by over-predicted bioactive TGFb
- the `cd4_pct` denominator-coupling trap. Item 1 is refuted, so this is NOT a
  denominator problem. `cd4_pct_nonLA_gvax_d21` now reads 0.38 / 0.98 / 2.95
  across its quartiles, a correct median inside a cloud far too wide, which makes
  it another view of item 5
- the nivo-arm functional balloon, parked 2026-07-19, driver never localised

---

## Ruled out, with the test that ruled it out

Do not re-propose these without new evidence.

- **The emulator.** Correcting tau by the measured emulator-minus-simulator
  offset changes `sum z^2` by under 2%, and makes it worse on the CD8 baseline
  rows. No fold-change readout is in the top 15 by systematic offset. Limitation:
  measured at the plug-in, not at the fitted point.
- **The inference machinery.** On data generated from the model's own prior the
  fit recovers phi* with 88% coverage of nominal 90% intervals, R-hat 1.00, zero
  divergences, 16 of 16 centre coordinates identified.
- **A CD8 renewal-vs-exhaustion bifurcation.** Sweeping `k_CD8_T_pro` from 0.026
  to 0.226, straight through the June bistable window [0.09, 0.18], moves log CD8
  density smoothly from 1.63 to 5.59. No fold. No readout's cloud shows a gap
  over 1 sd with mass on both sides.
- **A per-species scale factor `beta`.** `beta_species` is empty, so it is off,
  and it cancels exactly in any fold change.
- **Any single re-centring.** The best of the 271 parameters removes 8% of the
  misfit and needs a 20 prior-sd step. An independent June check found the
  maximum absolute partial correlation between the CD8 fold change and any of 260
  parameters was 0.042.

---

## Item 3 is CLOSED (2026-08-12)

The four fold-change targets are in `calibration_targets/excluded/`, and its
README carries the full diagnosis. The corpus is now **132 rows over 52 targets**
(138 - 12 fold-change + 6 new level rows). `cd8gzmb_pct_nonLA_{gvax,gvax_nivo}_d21`
were written for this; the other replacements already existed. Both validate,
both load, both carry the right `n` for their cohort.

What retiring them bought, measured before the change: chain separation fell from
9.9 to 2-3 and `mu_c` R-hat from 2.42 to ~1.14. What is LEFT is a mixing problem,
not multimodality: `n_eff` 15 to 21 out of 12,000 draws. Different fix, sampler
side, does not touch the corpus or the mechanism.

`Z_a` is now (52, 8), down from (54, 9). The `kind:foldchange` column no longer
exists, so the eq:disc coefficient that sat 2 to 5 prior sd out has nothing to
strain against. Part of item 6 went with it.

## Operational state, 2026-08-12

**The basis was rebuilt.** `basis_w_k16_132.npz` replaces `basis_w_k16.npz` for
the 132-row corpus. The old one is NOT interchangeable and stays valid only for
reading the old fits (`chains8_08e`, `nofc8`, `nocd8fc`, `drop_08e/*`). Six of the
current rows did not exist when the old basis was built, so its Jacobian cannot be
subset to fit; it has to be rebuilt whenever the corpus changes. `misfit.py`,
`recentre_screen.py` and `cloud_shape.py` all still DEFAULT to the old one, so
pass `--mu-basis` explicitly or they fail with "blocks total 132 rows against the
Jacobian's 138".

**Every convergence number in this document was measured with `--init median`,**
so all eight chains started from the same point. `vpop_fit` prints the caveat
itself: chains barely dispersed, R-hat is the weaker half, read divergences and
`n_eff` first. `--init sample` draws each chain from the prior and is the stronger
test; `--init uniform` is catastrophic for this model and is not an option.

**An old fit cannot be read against the new corpus at all.** Not a flag to pass,
a different latent space. Retiring the fold changes deleted the `kind:foldchange`
column from `Z`, so `a` went 9 to 8 and `b_free` 8 to 7, and `residuals._phi_hat`
feeds the stored 8-vector into the 7-slot: `Incompatible types for broadcasting:
input type=float64[8] and requested type=float64[7]`. To read `chains8_08e` or any
other pre-2026-08-12 fit, check an old commit out into its own worktree and run
there. `344ef72^1` is the last 138-row commit; `344ef72` itself is the merge that
ADDED the replacement levels, so it has both families and gives 144 rows.

    git worktree add /scratch4/apopel1/jeliaso2/wt_oldcorpus 344ef72^1

`probe.ROOT` is just the repo the script sits in and `VPOP` is absolute scratch,
so a worktree needs no setup and hits the same problem cache.

**The iteration loop for misspecification is not the MCMC.** Measured today: MAP
60s, Laplace metric 30s, problem a cache hit, and `misfit.py --do rows` returned
the entire table in 2.5 minutes. Everything in items 1, 2 and 5 came from that.
The 5 to 6 hour chains answer one question only, whether the population posterior
mixes. Cheaper still is tau at the prior centre, which needs no fit and answers
"can the model reach this row at all". The genuinely expensive step is a
MECHANISM change, which invalidates the emulator and forces campaign stages 1 to
4, so batch those.

| job | id | what it answers |
|---|---|---|
| `levels8b` | 29784889 | the 132-row corpus, 8 chains, median init, 2000+4000 draws |
| `lvdispb` | 29784890 | the same, dispersed init. Together these separate "converged" from "converged because they all started in one place" |
| `lvquick` | 29785397 | 4 chains at 600+600 on the new corpus, ~1.2h, as an early read on chain separation only. Same geometry as `levels8b` since the metric is Laplace at MAP with adaptation off |
| `tregmis3` | 29785372 | closed item 2, corroborated item 1, promoted item 5. Ran on the OLD corpus in the worktree above |
| `nocd8fc` seed 1 | 29778515_1 | the last straggler on the OLD corpus |

`tregmis` (29784773) and `tregmis2` (29784910) both failed and are superseded by
`tregmis3`: the first on the stale basis, the second on the latent-space mismatch
above.

**The panel is running** (`scripts/mechanism_fix_panel.py`, 10 lenses, output
under `notes/model/mechanism_fix_panel/20260812_153413/`). Its brief was rewritten
to carry the over-dispersion finding and to drop the multimodality, the
bifurcation and the `V_T` claim, all of which are dead. It is asked to mark each
structural proposal by whether it invalidates the emulator.
