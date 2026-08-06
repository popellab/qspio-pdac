# Anchoring the two over-dispersion pins — and a derived-prior mechanism

*2026-07-23. Follows `vpop_overlay_resim_centering_clusters_2026-07-22.md`, which
identified `k_CD8_T_vac_pro` and `rho_Thexh_max` as the two wide unanchored
placeholders (σ1.5 each) driving the T-cell over-dispersion, and pinned them in
the σ-overlay. This note replaces those self-inflicted pins with data anchors —
and builds the general mechanism the first one needed.*

## The headline: both "owed anchors" were built on numbers that don't exist

The plan carried two pending extractions. Both failed adjudication when the
papers were actually read (agent over the Zotero fulltext):

- **`k_CD8_T_vac_pro` → "Lutz 2014 Ki-67-in-TLA fraction"** — Lutz has **no
  quantified Ki-67⁺ CD8 in TLAs**. Ki-67 is a *qualitative* IHC panel (Fig 1D),
  not resolved to CD8, no percentage. The claim in CLAUDE.md and the prior note
  was an overclaim; the number was never in the paper.
- **`rho_Thexh_max` → "Mi PD-1⁺CD4 density"** — "Mi" is **not a real citation**;
  it existed only in the cluster note. The closest real in-library paper is
  Pearce 2023, but it's CyTOF/flow — PD-1⁺ = 64% of CD4 TIL, but **no absolute
  density**, and `rho_Thexh_max` is a cell/mL ceiling.

So neither was a "pull the number" job. Each needed a decision, taken with the
user: `k_CD8_T_vac_pro` → **derived prior** (no data exists), `rho_Thexh_max` →
**mechanistic anchor from two in-library targets** (data exists).

## Why the split — the defensibility rule

Submodel targets and derived priors are not competitors; they occupy different
regimes:

- **Real data constrains the param → submodel/mechanistic target wins** (gold
  standard, auditable). Use it whenever the data exists.
- **No direct data, but the param is a genuine structural child of an *anchored*
  parent → derived prior wins.** A submodel target there would be *invented
  data*; a wide guessed prior both over-disperses the cloud and throws away the
  parent-child correlation.

They compose: targets anchor load-bearing roots to data; derived priors propagate
that anchoring to structural children with no data of their own.

Discipline (the "knobs, not data" guard): a derived prior is only defensible when
(a) the relationship is mechanistically real, (b) the parent is data-anchored, and
(c) the coefficient is bounded by mechanism — never free-tuned to hit a target.

## `k_CD8_T_vac_pro` — derived from the constitutive rate (no data exists)

Path-C vaccine-differential in-situ CD8 proliferation fires on the **same**
intratumoral machinery as the constitutive `k_CD8_T_pro`, so it is mechanistically
bounded by that capacity. `k_CD8_T_pro` is Blessin-anchored (Ki-67⁺CD8⁺ = 12% in
PDAC, submodel target → composed median 0.079/day). No direct anchor for the
*increment* exists (Lutz is qualitative), so:

    k_CD8_T_vac_pro = f · k_CD8_T_pro,   f ~ LogNormal(0.6, σ 0.5)

Declared in `parameters/derived_priors.yaml`. The old 0.5/day placeholder was
**~6× the constitutive rate** — backwards, and the source of cluster A's 20–29×
cd8gzmb_fc over-expansion. Verified on the real cloud prior (overlay + derived):

| | median | logSD | corr(k_CD8_T_pro) |
|---|---|---|---|
| old (independent placeholder) | 0.49 | 1.5 | 0 |
| overlay pin (no derived) | 0.05 | 0.001 | 0 |
| **derived child** | **0.047** | 1.13 | **+0.90** |

Median down ~10× (fixes the backwards fraction), now 0.90-correlated with its
anchored parent and riding the parent's *real* population spread (CV~115%,
`observed_distribution`) instead of a guessed σ. This is exactly the "clean
long-term form" the vary-policy header already anticipated
(`vac = f_vac · k_CD8_T_pro`).

## `rho_Thexh_max` — mechanistic anchor from Shibuya × Liudahl (data exists)

`th_exhausted_fraction` (Shibuya 2014, PD-1⁺CD4 ≈ 0.78) maps directly to
`Th_exh/(Th+Th_exh)`; `rho_Thexh_max` is the *cap* on Th_exh
(`1 − Th_exh/(rho·V_T)`), so the right anchor is the physical exhausted-Th
density = fraction × Th density, with headroom so the ceiling doesn't bind
physiological patients:

- Th density (`cd4_helper_density`, Liudahl/Sivagnanam n=113): median 14, **CI95
  [1.07, 211.54] cell/mm²** — very wide across-patient.
- Exhausted-Th at the high-Th tail: 0.78 × 211 = 165 cell/mm².
- Abercrombie geometry (t+d = 4+7 = 11 µm): 165 / 0.011 mm × 1000 = **1.5e7
  cell/mL** (p95 occupancy).
- Ceiling = ~2× headroom → **3e7 cell/mL**, σ 0.5.

Direction: **up** from the placeholder 1e7 (and the stale `.m` 5e6). The current
1e7 slightly binds the high-Th tail — exactly the +0.47 `rho_Thexh_max`↔
th_exhausted trace correlation and the low th_exhausted median (0.42 vs 0.78).

Note this makes `rho_Thexh_max` (3e7) > `rho_Th_max` (5e6). That is **correct**:
the exhausted fraction is 0.78, so the exhausted reservoir is inherently larger
than the functional pool. The old "reservoir must not exceed parent" ordering
heuristic (`new_param_magnitude_review.md`) is contradicted by the data and
retired.

**Status:** landed as a data-derived mechanistic prior (CSV median 3e7 / σ0.5,
`parameters_PDAC.m` synced, derivation in the Notes). Upgrading it to a formal
provenance-tracked submodel-target YAML is a queued follow-up — it needs the
forward-model design call (occupancy → ceiling headroom factor), which is worth
making deliberately rather than AFK. The value is unchanged either way.

## The derived-prior mechanism (reusable)

`k_CD8_T_vac_pro` is the first of a recurring class — fraction-of-parent
placeholders, and the trafficking family (`q_*_T_in`, currently split between the
MATLAB `.Factors` product mechanism and free CSV rows). So the derivation is a
first-class feature, not a one-off:

- **qsp-inference #61** (merged): `apply_derived_priors` / `load_derived_specs`.
  A derived param `value_d = coeff · ∏ parentᵢ^powerᵢ`, `coeff ~ LogNormal`. In
  log-space it's a linear-Gaussian child, injected into the composite copula prior
  as one more dimension (closed-form marginal + correlation from the parents), so
  the result stays a plain `GaussianCopulaPrior` — `sample`/`log_prob`/`subset`
  unchanged. 12 tests (closed form vs sampled ground truth).
- **qsp-hpc-tools #112** (merged): `derived_yaml` threaded through the theta pool
  (folded into the pool hash, `_derived` suffix) + CppSimulator config hash + MSR
  alignment — mirrors the `vary_policy` plumbing, so it reaches the cloud θ.
- **pdac** (this branch, uncommitted): `parameters/derived_priors.yaml`;
  `--derived-yaml` on `sbi_runner`; `RunConfig.derived_yaml`; `build_prior` applies
  it after the overlay; CppSimulator gets it. Applied **last** (after the
  σ-overlay), so a derived child tracks its post-overlay parents and is itself
  neither pinned nor population-widened.

`.Factors` (MATLAB) resolves a product of *fixed* parents once at model-build and
drops the param from SBI; the derived prior recomputes from the *cloud* parents
per-draw, keeping the correlation and width-inheritance. The trafficking family is
a natural next migration onto this.

## Next resim

Pass **both** `--vary-policy parameters/vpop_vary_policy.yaml` and
`--derived-yaml parameters/derived_priors.yaml`. The derived policy folds into the
pool hash (`_derived` suffix), so it keys a fresh pool — expected, the
parameterization changed. Watch cluster A (cd8gzmb_fc / cd8_fc) collapse toward
target and th_exhausted rise toward 0.78 as the cap stops binding.
