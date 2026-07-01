# Component correlation (ρ) in the hierarchical observation model — options

Working note, 2026-07-01. **Decision made (2026-07-01) — see below.** Written to lay
out the choices for how we combine multi-component calibration targets when
reconstructing their observed population spread for hierarchical SBI.

## Decision (2026-07-01): measure-where-cheap (5) + hyperprior-everywhere-else (6)

We pulled the three source supplements (Liudahl CD-20-0841, Ogawa CCR-20-2298,
Dias Costa CCR-22-1125) to check whether the per-patient joint data needed for
option 5 actually exists. Result: **no source publishes a per-patient joint
composition table** — every quantitative table is a marginal median(IQR) or
mean±SD summary. The one exception is Ogawa, which *reports the cross-component
correlation directly in the main text*: FAP-dominant vs ACTA2-dominant fibroblast
occupancy, Spearman **r = −0.25** (P < 0.001), inverse. So:

- **CAF targets (`mycaf`, `icaf`)** — use the measured ρ = **−0.25** (bivariate
  Gaussian copula, valid for negative ρ). This corrected the earlier `mycaf`
  worked example, which had been migrated at a hard ρ = +1 (wrong sign: the two
  reciprocal CAF programs are mildly *anti*-correlated, so the fraction is slightly
  *wider* than independent, not tighter).
- **The six other multi-component targets** (`apc_maturation`, `treg_fraction_cd4`,
  `cd4_helper`, `tam`, `total_til`, `collagen1`) — **Beta(2,2) hyperprior on ρ ∈
  [0,1], marginalized** (per-sample ρ, one-factor Gaussian copula). Positive band
  because these are co-infiltrating subtypes (or, for `collagen1`, paired
  tumor/normal in the same specimen — Xu 2017 confirmed pairing, and the paper's own
  note says independent sampling over-inflates the ratio). Beta(2,2) has vanishing
  density at ρ=1, so the degenerate sum corner (median collapse + tail explosion)
  gets ~no weight by construction.
- **`m1_m2`** — kept at **ρ = 0 (independent)**. Its within-patient sign is
  genuinely ambiguous (co-abundance vs polarization trade-off) and no joint data
  settles it, so independent is the neutral default pending a determination.

All eight multi-component targets now declare the `samples` output and pass full
maple schema validation. The original options analysis is retained below.

## The problem

Hierarchical SBI needs an observed *population spread* per target — the
patient-to-patient variability the ω hyperparameters get conditioned on. For most
baseline targets the spread comes straight off the population sample the target's
`distribution_code` builds (the new declared `samples` output). But eight of them
are not measured directly; they are reconstructed by combining several per-subtype
literature summaries:

- **Ratios / fractions:** `apc_maturation_ratio` (mature / total DC),
  `icaf` and `mycaf` (CAF subtype fractions), `m1_m2` (M1/M2), `collagen`
  (tumor/normal fold), `treg_fraction_cd4_001` (Treg / total functional CD4).
- **Sums:** `cd4_helper` (Th1+Th2+Th17), `tam` (CD163⁺ + CD163⁻),
  `total_til` (six T-cell subtypes).

Each subtype is drawn as a lognormal from its reported median+IQR (or mean+SD),
then the pieces are combined. To combine them we have to say how correlated the
subtypes are *within a patient* — that is ρ. The papers report only the marginal
spread of each subtype, not the joint distribution, so ρ is not given to us.

Crucially, **ρ lives entirely on the observation side.** It shapes the observed
conditioning value `x_obs`; it never enters the simulator (which produces the
combined observable directly for each virtual patient). So ρ is a prior /
observation-model assumption, not a physical model parameter.

## The simple math (why ρ matters, and why ratios and sums differ)

Write each subtype as `X_i = exp(μ_i + σ_i·Z_i)`, with `Z_i` a standard normal and
ρ the correlation between the `Z_i`. ρ=0 is independent; ρ=1 means one shared `Z`
drives every subtype identically (a rank-1, degenerate joint).

**Ratio** `R = X_a/X_b`: `log R = (μ_a−μ_b) + (σ_a·Z_a − σ_b·Z_b)`.
Independent, the log-spread is `√(σ_a²+σ_b²)` (noises add in quadrature — wide).
At ρ=1 it collapses to `|σ_a−σ_b|` (the difference — if the σ's are similar the
ratio is nearly constant). So ρ=1 *tightens* ratios, and the tightening is bounded.

**Sum** `S = X_a + X_b + …`: two things break at ρ=1.
- Median collapses. At ρ=1, `S` is monotone in the single `Z`, so its median is
  `S(Z=0) = Σ exp(μ_i) = Σ median_i`. For `cd4_helper` the subtype medians are
  3+7+1 = 11, exactly the ρ=1 median; independent sampling gave 17 (fluctuations
  average up toward the sum of means). ρ=1 yanks the center down.
- Spread explodes. Independent components diversify (one low, another high, partial
  cancellation). At ρ=1 there is no cancellation — all subtypes spike together, the
  SDs add linearly instead of in quadrature, and the right-skewed tails compound.

So **ρ=1 is an extreme in both directions**: the *minimum* possible spread for a
ratio, the *maximum* for a sum. It only "looks nice" for ratios because tight seems
plausible. The truth for co-regulated subtypes is some intermediate ρ, and ρ=1
makes the covariance matrix singular (the mathematical signature of the pathology).

## What the numbers look like (ρ=0 vs ρ=1)

Monte-Carlo, current independent derivation reproduced at ρ=0 (matches stored ci95),
vs ρ=1:

```
                  ρ=0 (stored)              ρ=1
apc_maturation    [0.0004, 0.339]           [0.0056, 0.036]
icaf              [0.094,  0.604]           [0.222,  0.354]
mycaf             [0.396,  0.906]           [0.647,  0.778]
m1_m2             [0.071,  3.72 ]           [0.418,  0.646]
collagen          [6.07,   16.0 ]           [8.25,   11.7 ]
treg_frac_cd4     [0.028,  0.948] med 0.44  [0.398,  0.696] med 0.56
--- sums ---
cd4_helper        [2.4, 194]  med 17        [0.56, 235] med 11   CV 4.47
tam               [28, 636]   med 120       [13, 788]   med 100  CV 1.52
total_til         [73, 1106]  med 256       [21, 1662]  med 177  CV 1.89
```

The ratio rows tighten sensibly. The sum rows shift their center and inflate the
tail; `cd4_helper` at CV 4.47 is clearly implausible for a real cohort.

## Background facts that constrain the choice

- ρ is **not identifiable** from the hierarchical data: it is confounded with ω.
  Changing ρ moves `x_obs`, and the NPE then infers whatever (μ, ω) reproduces that
  point. "Small ω + low ρ" and "bigger ω + high ρ" land on the same observed
  vector, so the data cannot separate them. Any attempt to infer ρ jointly would
  just recover its prior.
- The joint per-patient data that *would* pin ρ exists in some sources but was not
  extracted. `total_til`, `cd4_helper`, and `treg_fraction_cd4_001` all come from
  the same Liudahl/Sivagnanam multiplex-IHC dataset (every subtype measured per
  patient); `mycaf`/`icaf` come from Ogawa (ACTA2 and FAP per patient). For those,
  ρ is in principle measurable from the source.
- The maple foundation already supports ρ as an input: `component_correlation` is
  an assumption consumed by `derive_distribution`, so any of these options can be
  driven from the target code without further schema work.
- Reported co-abundance correlations for tumor-infiltrating immune subtypes
  generally sit in a moderate-positive band (roughly 0.3–0.7), higher for
  macrophage subtypes, murkier / possibly lower for the reciprocal CAF programs.

## The options

### 1. Type-aware extremes: ρ=1 for ratios, ρ=0 for sums

Apply ρ=1 to the six ratio/fraction targets (removes the spurious
numerator/denominator divergence) and leave the three sums independent (the
standard, well-behaved default; the YAMLs' "independent inflates the sum" note is
backwards).

- Pro: avoids both artifacts; each family gets its sane end of the spectrum;
  cheap; no new inference machinery.
- Con: philosophically inconsistent (opposite extremes by target shape); ρ=1 for
  ratios is still an extreme (minimum-spread), so ratio spreads may be
  under-stated; no uncertainty about ρ is represented.

### 2. One moderate ρ (~0.5) applied uniformly (one-factor model)

Treat every multi-component target with the same shared-latent-plus-idiosyncratic
model, `Z_i = √ρ·F + √(1−ρ)·ε_i`, at a single moderate ρ.

- Pro: the textbook co-regulation model; consistent across ratios and sums; never
  degenerate; avoids both the ratio over-inflation and the sum blow-up.
- Con: 0.5 is a round number we can't measure; ρ genuinely matters (it swung
  cd4_helper CV from ~2 to 4.5), so a point value under-states our uncertainty;
  a skeptical reviewer can poke the specific number.

### 3. Independent everywhere (ρ=0)

Keep all combinations independent; just declare the `samples` output, no value
changes anywhere.

- Pro: simplest; standard default; nothing to defend beyond independence.
- Con: leaves the ratio over-inflation unfixed — e.g. the myCAF fraction 95% CI
  [0.40, 0.91] around a median of 0.72 is implausibly wide, which is the artifact
  that started this whole thread.

### 4. Per-family literature-informed ρ

Set ρ per subtype family from the literature: macrophages high (~0.6), T-cell
subtypes moderate (~0.5), CAF split lower/wider (~0.3).

- Pro: more faithful than one global number; acknowledges macrophages co-vary more
  tightly than the reciprocal CAF programs.
- Con: more bookkeeping; still assumptions, just several of them; the per-family
  numbers are themselves soft.

### 5. Estimate ρ from the source per-patient data

Go back to Liudahl/Sivagnanam and Ogawa, recover the per-patient joint values, and
compute the empirical within-patient correlation directly. Fall back to an assumed
value only for targets whose source lacks joint data.

- Pro: removes the assumption for the biggest, most-affected targets; gold standard;
  turns "we assumed ρ" into "we measured ρ."
- Con: real extraction work; depends on the supplements actually reporting
  per-patient (not just summary) data, which is not guaranteed; some targets will
  still need a fallback.

### 6. Hyperprior on ρ + marginalize

Treat ρ as the unidentified observation-model nuisance it is. Put a hyperprior on
it (e.g. per-target Beta(2,2), or per-family, or data-centered from option 5),
draw ρ when building the observed conditioning vector, and integrate it out —
evaluate the ρ-free-trained NPE at each `x_obs(ρ)` and mix the posteriors.

- Pro: the honest Bayesian treatment of an unidentified nuisance; sidesteps picking
  a number; propagates ρ-uncertainty into appropriately wider (μ, ω) posteriors
  instead of pretending we know it. Beta(2,2) has vanishing density at the
  endpoints, so the degenerate ρ→1 corner that blows up sums gets almost no weight —
  the sum pathology is handled by the prior shape, no special-casing. No retraining
  (ρ only touches `x_obs`). Composes with option 5: center the Beta on a measured ρ
  where we have one.
- Con: because ρ is confounded with ω, marginalizing mostly *widens* the ω
  posterior for these ~8 targets rather than sharpening anything — the
  virtual-patient diversity along those axes stays prior-influenced. That is the
  truthful cost of not knowing ρ, but it does mean those dimensions carry less
  information. Slightly more conditioning-time machinery (draw, rebuild, mix).

## How the options relate

Options 1–4 all pick a point value (or a small set of point values) for ρ and
commit to it. They differ only in how the value is chosen and whether it varies by
target type or family. Option 5 replaces the guess with data where the data exists.
Option 6 is orthogonal: it says don't commit to a point value at all, carry the
uncertainty. Options 5 and 6 combine naturally — a data-informed hyperprior.

The core tension: point-value options are simpler and give tighter posteriors, but
they under-state our genuine ignorance about ρ, which is not small (ρ moves both the
center and the spread of these observables). The marginalization option is the most
honest but buys that honesty with wider posteriors on the affected axes and a bit
more plumbing.

## Current state (post-decision, 2026-07-01)

- The 11 clean single-component targets and the 2 no-spread targets (`apcaf`,
  `treg_fraction_baseline` → `population_spread: none`) are migrated and validated.
- All 8 multi-component targets are migrated per the decision above: `mycaf`/`icaf`
  at measured ρ=−0.25; `apc_maturation`/`treg_fraction_cd4`/`cd4_helper`/`tam`/
  `total_til`/`collagen1` on the Beta(2,2) ρ hyperprior; `m1_m2` independent (ρ=0).
  All declare `samples` and pass full maple schema validation.
- Remaining (not part of the ρ question): the 3 cytokine targets (IL10, CCL2, IL6 —
  conversion-off-spread rebuild) and `cd8_pooled` (per-cohort population rebuild).
- Open follow-up: settle the `m1_m2` within-patient sign if a joint macrophage
  source turns up; that's the only ρ left at a neutral default rather than a
  measured/marginalized value.
