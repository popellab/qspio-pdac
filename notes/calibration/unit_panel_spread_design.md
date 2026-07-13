# Unit-Centered Population-Spread — Design

**Status:** Draft / to-build. Trims and supersedes the ω-inference half of the
Option-A population export (qsp-inference #48). Land this before mass-migrating
the remaining submodel targets, so we author ~150 files against a stable schema.

**Related:** `notes/calibration/hierarchical_sbi_methods.md` (center/population
split), `observation_noise_and_virtual_patients.md`. Builds on maple #52/#53
(`observed_distribution`, moments form, `heterogeneity_transfer`) and
qsp-inference #48 (population pass, `population` copula block).

---

## 1. Problem

Submodel priors were SEM-scale — they pin the population **mean**, not its
**spread** — so reusing them as ω (between-patient parameter diversity) makes
virtual-patient cohorts far too narrow. The fix already built splits each
measurement's **center** (median -> μ, SEM-scale, flat SBI) from its
**population spread** (SD/IQR -> ω, hierarchical).

The v1 ω mechanism (#48) widens each observable's likelihood by its population
SD and re-fits. A 5-target stress test showed that mechanism is subtly wrong.

## 2. What the 5-pilot test showed (the gaps)

Migrated 5 diverse submodel targets. The moments form and the
biological-vs-technical gate worked well. But the per-observable widened-
likelihood ω-inference has two real bugs, both from asking the wrong question
("what θ fits each widened point?"):

1. **Pseudo-replication.** A dose-response's donor variation is one shared
   effect — donor j has one EC50, so their whole curve shifts together. Treating
   the K dose points as independent widened likelihoods on that shared θ shrinks
   the posterior by ~sqrt(K). `ArgI` (1 param, 5 points) is the worst case.

2. **SEM-leakage.** In the population pass, only tagged observables widen;
   untagged ones keep their SEM-tight center likelihood and still pin θ. Tag all
   -> pseudo-replication; tag a subset -> the untagged-but-sensitive ones leak
   SEM precision and suppress ω. There is no principled subset.

Root: ω lives in parameter space, the anchor lives in observable space, and the
question "what θ fits this point" is the wrong one.

## 3. Core insight: the biological unit is the random-effect level

The atom of variation is the biological **unit** — the donor, patient, animal,
tumor. ω is a property of the unit-level parameter distribution. Model the unit
as the random-effect level and everything falls into place.

## 4. The statistical model

Two levels.

**Level 1 - the factory.** The population stamps out units, each with a slightly
different parameter:

    log θ_u  ~  Normal(log μ, ω)

μ is the factory center; **ω is how much the factory wobbles** — the
between-unit spread we want.

**Level 2 - the readout.** Each unit's θ_u is pushed through the submodel
forward model to produce what we measure:

    observable_k  =  g_k(θ_u)

We never see individual units — we see **summaries across the batch**: per
observable, an across-unit mean m_k and SD s_k from n units.

So the whole job is: mean -> μ (already done, center pass); **SD -> ω** (new).

**The one relationship that runs everything.** How does the factory wobble ω
show up in an observable's SD? Through the local slope of the forward model:

    s_k  ≈  |g_k'(μ)| · σ_θ
           (magnification)  (parameter spread)

Every observable is a **magnifying glass on the same parameter spread**, at its
own magnification (the local slope). Steep part of the curve -> big
magnification -> big s_k. Flat part -> small s_k. Divide the magnification back
out and every glass recovers the *same* spread:

    σ_θ  =  s_k / |g_k'(μ)|

That is the **intuition**. The three cases are "how many glasses, aimed how":

- **One observable** (most direct submodels): one glass. `σ_θ = s / |g'(μ)|`.
- **Shared-unit group** (dose-response): K glasses on the *same* wobble. Read
  σ_θ off each and agree on one value. More glasses = a *sharper* read of one
  σ_θ, never a sqrt(K)-shrinkage of θ. **This is the sound case** — one
  population, viewed K times.
- **Independent units** (`k_Mac_death`: Panc02 vs KPC mice): two *different*
  populations, each with its own σ_θ. **This is the fraught case** — see 4.2.

### 4.1 The slope picture is the intuition; the fit is simulation-based

`s_k ≈ |g_k'(μ)|·σ_θ` is a *first-order* (straight-line) approximation of `g`
around μ. It is exact only when `g` is roughly linear over the range the units
span — and we are squarely in the regime where it is *weakest*:

- our submodels are **Hill / saturating / bounded** (EC50 curves, fractions,
  plateaus) — maximal curvature exactly where dose-response points sit;
- we *want* **large ω** (priors are too narrow), so θ_u ranges over a *curved*
  stretch of `g`, not a linear one;
- for nonlinear `g` the observed *mean* is not `g(μ)` either — a Jensen gap,
  `mean_k ≈ g(μ) + 0.5·g''(μ)·σθ²`, biases even the **center** when ω is large,
  which then corrupts the slope we would linearize with.

So the production estimate is **simulation-based moment matching**, not delta.
The submodels are cheap, so:

    draw θ_u ~ (μ, ω),  push each through the REAL g,
    compute induced mean and SD,  match to observed (m_k, s_k) for all members

This captures curvature, the Jensen center-bias, bounds, and skew for free, and
jointly fits (μ, ω) per group. Delta is only a warm start / sanity check.

### 4.2 What's sound, what needs care

**Sound (single + shared-unit).** One population, one or K views of it — given
4.1's simulation fit *and* two honesty checks:

- **Agreement check.** "K glasses agree on one σ_θ" assumes each unit's
  variation is one scalar shift of the whole curve. If units vary in *shape*
  (E50 *and* Emax *and* slope, oddly correlated), the per-observable σ_θ
  estimates **disagree** — and a naive average hides that misfit. Emit a
  diagnostic: do the views agree? If they scatter, the shared-scalar model is
  wrong for that target and we should see it.
- **ω is an upper bound.** `s_k` is spread across units measured (usually) once
  each, so it is biological variation *plus* single-measurement noise, all
  attributed to σ_θ. Without replicate structure to separate them (rarely
  reported), ω *over-estimates* the true biological spread. For VP generation
  that is the safer direction, but flag it, don't hide it.

**Fraught (independent units / cross-proxy).** "Combine the estimates" hides a
real problem: **different proxy populations have different *intrinsic*
diversity.** Inbred mice under controlled conditions are far more uniform than
outbred human patients, so an inbred-mouse σ_θ is a *biased-low* estimate of the
patient spread — and naive precision-weighting by n makes a **high-n narrow
proxy dominate and wrongly shrink ω**, the opposite of what we want. So do
**not** blend across proxy populations:

- prefer the most target-relevant panel over a merge;
- treat a narrow/inbred proxy's σ_θ as a **lower bound**, not a point estimate;
- push the proxy->target *diversity* gap onto `heterogeneity_transfer` (which
  today is a flat additive floor; a "this proxy under-represents diversity" case
  wants directional spread inflation).

Within a *single* panel (same units, dose-response) none of this bites — it is
genuinely one population viewed K times. The trouble is only *across* panels of
different biological origin.

**Concrete tell (`E_50_Texh`).** The three donor CVs were 0.85, 0.86, 0.59
(low -> mid -> plateau). The plateau shows *less* relative spread — not because
donors are more alike at high stiffness, but because the curve is *flat* there
(low magnification). Divide the slope back out and all three agree on the same
donor spread in E50. The model *explains* why the plateau looks tighter instead
of being confused by it.

**Multi-parameter** (E50 *and* n_Texh): θ is 2-D and each observable's SD is a
*projection* of the 2-D spread onto that observable's gradient direction,
`s_k ≈ |grad g_k(μ) · σ_θ|`. Different dose regions point in different
directions (low dose -> E50, shoulder -> Hill slope), so the glasses are now at
different *angles*; enough angles recover the full covariance, and where you
lack angles you recover only the identifiable directions (which the copula
export already handles).

### 4.3 The identifiability ceiling: within-group joint spread yes, cross-group no

> **Contested — see §13.3.** The theorem below is correct but mis-scoped: it rules out
> recovering the parameter copula from marginal *parameter* data, not from joint
> *output* constraints. The "IPD is not on the table → permanent modeling choice"
> conclusion does not follow.

Within one `unit_group` (same donors, several angles) you can recover the joint
covariance of that group's parameters — genuine paired data, real angles. *Across*
groups you cannot, and this is a **theorem, not a tuning problem.** Different
submodel targets use different biological units (`ArgI` donors, `k_Mac_death`
mouse lines, fibrosis specimens); no single unit ever carries all parameters at
once. Marginal summaries (mean±SD per observable) do not identify the joint
dependence between parameters measured in *separate* experiments — Sklar's theorem
(a joint = marginals + a copula the marginals don't pin down; the compatible
joints are only bounded, by Fréchet–Hoeffding, not fixed) and the
ecological-fallacy / aggregate-vs-IPD meta-analysis literature (Riley 2010) both
say so. The reference aggregate-meta-analysis engine (`metafor rma.mv`) makes the
user *supply* the within-study covariance for exactly this reason.

Consequences to state plainly:

- The exported population copula is **block-diagonal across components** —
  `report.py` already builds it this way (`_marginals_and_copula`), because
  independent submodel inferences are independent given the prior. For the
  population block that means the off-block-diagonal is **structurally zero, not
  estimated**. VP cohorts therefore cannot contain a coherent "aggressive
  phenotype" axis — a patient simultaneously high-growth, high-immunosuppression,
  high-fibrosis — unless we deliberately put one there.
- Any cross-parameter population correlation we do report comes from *mechanistic
  structure the full model imposes*, or from a source that *explicitly reports* a
  correlation — never from the marginal data. Flag it as assumption-driven.
- The only things that lift the ceiling: (a) individual-level data (organoid-line
  panels, paired biopsies) for the parameter pairs whose joint we actually need,
  or (b) sources that report a covariance/correlation directly.

**Decision (2026-07-08): IPD is not on the table.** So the off-block-diagonal is
now a *permanent modeling choice*, not something we'll recover. Baseline: **keep
it independent** (block-diagonal, as the pipeline already does) — zero
assumptions. Stated caveat: independent ω draws produce no "everything-bad-at-once"
virtual patient, so the **tail** of any clinical endpoint driven by a correlated
pair (e.g. growth × immunosuppression) is *under-dispersed* — mildly
anti-conservative for risk, not a safe-because-wider default. **This does not offset
the §4.2 marginal over-dispersion** (ω-as-upper-bound): the two biases act on
*different axes* — §4.2 inflates each parameter's marginal width, §4.3 deflates the
correlated joint corner — so a cohort can be simultaneously too wide per-parameter
*and* too thin in the everything-bad-at-once corner. "Upper bound" is therefore not
globally conservative; don't read the marginal over-dispersion as covering the tail. Escape hatch, only
if predictive-uncertainty attribution later shows an endpoint's spread hinges on
one specific pair: either borrow that pair's correlation *sign/structure* from the
flat-SBI center joint posterior (epistemic correlation as a stand-in — an
assumption), or hand-specify a small latent axis (an "immune-hot/cold" /
"fibrotic-burden" factor loading onto the linked params). Both are authored
assumptions → apply per-pair on demand, never globally/speculatively.

## 5. Schema change (minimal): one field

Add one optional field, `unit_group`, to the existing `observed_distribution`.
Nothing else moves; nothing gets slimmed; no new objects.

```yaml
error_model:
  - name: IFNg_at_0p5_kPa
    observed_distribution:
      unit_group: saitakis_donors          # <- the only new thing
      moments: {center: 370.5, center_type: mean, scale: 316.4, scale_type: sd, shape: lognormal}
      spread_source: biological_experimental
      n_biological: 13
      experimental_unit_type: biological
```

- **Optional by default = each observable is its own group.** The ~150 direct
  targets and both landed pilots (all with ≤1 population-spread observable) need
  **zero** change.
- **Conditionally required: once a target has ≥2 population-spread observables
  (`across_patient` / `biological_experimental`), every one MUST be tagged.** The
  own-group default is safe for a lone observable but a silent trap for a
  multi-entry panel: an untagged dose-response on the same donors falls into K
  independent groups, re-creating the ~√K over-confidence this redesign exists to
  kill. So the validator rejects an untagged population-spread entry whenever ≥2
  exist — forcing a conscious "same units" (same string) vs "separate populations"
  (different strings) decision. Single-population-entry targets and
  `center_only`/`technical` entries (which never feed ω) stay optional. A blanket
  requirement was rejected: it punishes the singleton majority and invites
  copy-paste group-name collisions that silently *merge* unrelated populations.
- Observables sharing a `unit_group` are moment-matched jointly. A dose-response
  tags its shared points; that is the entire authoring burden.
- A string (not a bool) so a target can hold two groups if it has two unit sets.
- Validator (two checks): (a) presence — the conditional requirement above; (b)
  consistency — `n_biological` / `spread_source` / `experimental_unit_type` must
  agree within a group (they describe the shared batch).

We do **not** change: the moments form, `spread_source`, `n_biological`,
`experimental_unit_type`, or `heterogeneity_transfer` (stays on source_relevance).

**No IPD / nested schema needed.** We considered a full NLME-style data model
(NONMEM event records, or deep tidy-long patient -> occasion -> replicate
nesting). It's overkill here: our smallest datum is a *summary cell* (mean±SD
across n donors), **not an individual**, so patient/replicate tracking buys
nothing. The structure worth capturing is shallow — which cells share a panel
(`unit_group`), the dose/time/marker each cell sits at, and `n` — a handful of
explicit fields on `observed_distribution`, not a nesting hierarchy. Reach for the
deep NONMEM/tidy-long model only if individual-level data appears (which would
also be what lifts the §4.3 ceiling).

### 5.1 Authoring gate: does this observable feed ω? (three questions)

A structural audit across the ~130 unmigrated targets showed "biological vs
technical unit" is necessary but **not** sufficient. Whether an observable
contributes a population spread is a **three-part** question; it feeds ω only if
all three pass:

1. **Is the spread over biological units?** (donors / patients / animals /
   tumors — not experiments / wells / replicates.) The existing gate.
2. **Does this parameter carry meaningful biological variation — or is its
   observed spread measurement-dominated and/or owned by a companion parameter?**
   Almost nothing has *zero* patient heterogeneity, so this is not "constant vs
   not." Two sharper failure modes:
   - **Measurement-dominated.** For a genuinely low-CV biophysical quantity
     (collagen *material* density `rho_collagen` ~1.3 g/mL; cell-packing limits
     `rho_*_max`; packing ceiling `phi_col_max`), the true biological CV is
     small, so the observed across-specimen SD is mostly assay noise. Attributing
     it to ω over-states the diversity — the §4.2 upper bound turned acute (it
     bites hardest where the true spread is smallest). Give it a *tight* ω, not
     the raw observed SD.
   - **Heterogeneity owned by a companion (this is really G5 / under-determination).**
     `rho_collagen`'s target is `c_mass = phi_col_ref × rho_collagen` from ONE
     observable — under-determined. The fibrosis heterogeneity lives in `phi_col`
     (the volume fraction, which ranges widely across patients); `rho_collagen`
     (material density) is nearly fixed. The observed `c_mass` spread must load
     onto the varying factor — pin the near-constant factor with a tight ω so the
     identifiable product-ω routes to `phi_col_ref`, not split arbitrarily.

   NB: `E_ref` (reference tissue stiffness) does **not** belong here — tissue
   mechanical properties vary substantially across patients, so it is a genuine ω
   source. (Corrected from an earlier draft that wrongly listed it as a constant.)
   The operational move for the two failure modes is a *tight ω prior on the
   near-constant factor*, not `center_only`.
3. **Is this arm sampling the population, or perturbing the mechanism?**
   Knockout / blockade / perturbation arms exist to *identify* the parameter's
   center — e.g. `k_Treg_CD8_exh`'s DKO arm drives exhaustion to ~0 — not to
   sample its population variation. They carry a biological-n SD but must **not**
   get a population `observed_distribution`.

Q1 is the existing check; Q2 (driver-vs-constant) and Q3 (sample-vs-perturbation)
are new and catch roughly a third of otherwise-plausible migrations.

### 5.2 Multi-entry targets: which entries share units

A target with several `error_model` entries is not automatically one panel.
Decide per entry:

- **shared units** (same donors across doses; one cohort over a time course)
  -> one `unit_group`, moment-matched jointly;
- **different populations** (`k_Treg` WT vs DKO genotypes; `k_Mac_death` Panc02
  vs KPC lines) -> **separate** groups; do not blend (4.2);
- **different readouts of one thing** (`k_M2_pol`: IL10 / CD163 / TGFb across
  timepoints, 15 observables) -> heterogeneous glasses that may not agree on one
  σ_θ; expect the agreement diagnostic (§6) to flag it, and reconsider whether a
  single scalar σ_θ is even the right model for that target.

## 6. Consumer change: per-group simulation moment-match (replaces #48's 2nd MCMC)

For each `unit_group`, fit (μ, ω) by **simulation moment matching** (4.1): draw
θ_u ~ (μ, ω), push through the real member forward models, and match the induced
(mean, SD) to the observed (m_k, s_k) for all members jointly. Scalar σ_θ for a
one-parameter submodel; a covariance Σ_θ (identifiable directions only) for
multi-parameter. A delta-method estimate is a cheap warm start.

This **removes** the per-component second MCMC that merged in #48 — a net
*simplification*, not more machinery. It fixes both bugs by construction: only
population-declared observables in a group feed ω (no SEM-leakage), and the
shared σ_θ is estimated jointly (no pseudo-replication).

**This is Simulated Method of Moments — but hand-roll it; don't take the
dependency.** Conceptually "guess (μ, ω), simulate a crowd of units, match induced
mean/SD to observed" is textbook SMM (simulated-GMM / a special case of indirect
inference; McFadden 1989, Duffie–Singleton 1993). The *theory and diagnostics* are
worth borrowing, but the *implementation* is small and bespoke enough that pulling
in `estimagic`/`statsmodels` GMM costs more glue (a `simulate_moments` callback, a
weight matrix, a jacobian hook) than it saves — for a problem that is 1-D for the
overwhelming majority of targets. Two paths:

- **Singletons (the ~150 direct majority): closed form.** One observable, one
  parameter → two moments (mean, SD), two unknowns (μ, σ_θ), exactly identified.
  It's a 2-D root-find on the simulated-moment residual `[mean_sim(μ,ω) − m,
  SD_sim(μ,ω) − s]`, warm-started from the delta estimate `σ_θ = s/|g'(μ)|`. No J-test
  (df = 0), no weight matrix, no package.
- **Groups (the multi-member minority): `scipy.optimize.least_squares`** on the
  stacked, weighted moment residuals across members. This is where over-identification,
  the J-test, and correlated-moment weighting actually apply — all a few lines on top
  of the residual (below), not an external estimator.

Delta stays a warm start / sanity check only. This settles the old "how many draws /
which optimizer" question: fix a draw count large enough that Monte-Carlo moment
noise is below the data SD's own sampling error (§6.1 finite-n), use `least_squares`
(Levenberg–Marquardt), done.

**Refit (μ, ω) jointly — do not freeze μ from the center pass.** Once ω is large
the observed *mean* is not `g(μ)` (the Jensen gap, §4.1), so freezing μ at the
SEM-center value biases ω. The population pass therefore re-estimates μ *for its own
internal consistency*. Reconciliation with the center pass:

- The **exported flat-SBI center** stays the center-pass μ (SEM-tight, may use a
  larger observable set including untagged/perturbation arms). The population-pass μ
  is an internal nuisance whose job is to keep ω unbiased, not to redefine the center.
- If the two μ's disagree materially, that *is* the diagnostic: a large Jensen gap
  means `g` is strongly curved over the ω range — i.e. ω is big enough that the
  linearized center is meaningfully off. Emit the gap; a large one is a flag that the
  target sits deep in the nonlinear regime, not a silent discrepancy.

**Implementation note — two μ's, name them apart and guard each export site.** The
one real footgun here is that two distinct centers now flow through the pipeline;
keep them lexically separable and comment the boundary so nobody feeds the wrong one
downstream:

- `mu_center` — the SEM-scale center-pass estimate. **This is the only μ that leaves
  the submodel layer.** It sets the flat-SBI prior center (the composed
  `submodel_priors.yaml` marginal) and is what `hierarchical_runner` reads as the
  hyperprior center. Export site comment: *"center-pass μ (SEM); authoritative center
  — do NOT overwrite with the population-pass μ."*
- `mu_pop` — the population-pass joint-fit center. **Internal to the ω moment-match
  only**; its sole job is to keep `omega` unbiased against the Jensen gap. It must
  **not** be written into the `population` block, the priors CSV, or anywhere the
  runner reads a center. Its one external emission is the diagnostic `jensen_gap =
  log(mu_pop) − log(mu_center)` (per group), logged alongside the J-test — never a
  parameter value.
- The `population` block therefore carries **`omega` (+ identified covariance
  directions) only, no center** — same as today. A quick invariant to assert in the
  exporter: the population block has no center field, and `mu_pop` never appears in
  any written artifact except the `jensen_gap` diagnostic.

**Forward-model evaluators.** The match runs `g(θ)`, so it needs an executable
forward model. `algebraic` (120 targets) and `custom_ode` (7) carry runnable
`code`; the 27 typed shortcuts — `direct_fit` (16), `batch_accumulation` (5),
`first_order_decay` (3), `power_law` (2), `saturation` (1) — do **not**. The
consumer needs a per-type evaluator for each (they are simple closed forms:
`exp(-k t)`, Richards logistic, power law, Hill), or those types must emit
`code`. Until then, typed-shortcut targets can't be sim-matched.

Add these correctness/honesty items:

- **Agreement diagnostic = the overidentifying-restrictions (Hansen J) statistic —
  computed directly, only for groups.** The principled test isn't ad-hoc scatter of
  per-observable σ_θ — it's the weighted residual sum at the optimum: how badly does
  the single best (μ, ω) still miss *all* members at once. It's just the objective
  `least_squares` already minimizes, read against χ² with df = (#moments − #params)
  — a couple lines, no package. **Singletons are exactly identified (df = 0), so they
  have no J-test** — the diagnostic exists only for the overidentified groups. Big J
  -> no single σ_θ reproduces the group -> the shared-scalar / one-population
  assumption is wrong; surface it (4.2). Caveat: moments pooled across heterogeneous
  papers will often reject — read J as "which moments conflict," not "there's a bug."
  (Resolves the §11 agreement-threshold question.)
- **Correlated / time-course moments -> inverse-covariance weighting (hand-rolled).**
  Members of a group are usually not independent — a time-course measures the *same*
  donors at t1, t2, t3, and a donor high at t1 is high at t2. Counting them as
  independent over-states the evidence and re-inflates confidence in ω
  (pseudo-replication, this time in the *uncertainty*). The fix is to weight the
  stacked moment residuals by the inverse of their covariance — down-weighting
  redundant repeats. We build that weight matrix ourselves from the simulated
  cohort's own moment covariance (the sim gives us the joint distribution of the
  induced moments for free), refit once with it, and stop — a lightweight two-pass
  loop, not the full iterated-GMM / Newey–West apparatus. For the common
  independent-members case the weight is diagonal and this collapses to plain
  least_squares.
- **No naive cross-proxy blend.** Do not precision-weight-average σ_θ across
  *independent* panels of different biological origin (4.2). Prefer the
  most-relevant panel; treat a narrow/inbred proxy as a lower bound.
- **Honor `shape`, and add `logit_normal` for bounded fractions.** The v1 resolver
  ignored declared `shape` and always returned lognormal from positive quantiles.
  `shape` sets how ω maps to the VP parameter draws — honor it in VP generation.
  Extend the set beyond {normal, lognormal} with **`logit_normal`** for `[0,1]`-bounded
  parameters (`phi_col_max`, polarization fractions): lognormal ω on these pushes VP
  draws past 1, which is a physical-bounds *correctness* bug, not a nicety. `shape:
  logit_normal` maps ω through a logit so draws stay in-bounds. (Genuinely *bimodal*
  populations still can't be expressed by any single-mode shape — see §11; that one is
  a data limit, not a resolver gap.)
- **`heterogeneity_transfer` inflation** stays orthogonal: applied on top of the
  fitted ω ({high:0, moderate:0.3, low:0.6} in quadrature). Note the "proxy
  under-represents diversity" case (4.2) wants *directional* spread inflation,
  which the current flat floor only crudely approximates.
- **ω is an upper bound** when biological and measurement variance can't be
  separated (4.2) — record it as such.

The output is unchanged in format: per-parameter ω marginals + whatever
covariance the angles identified -> the same `population` block the hierarchical
runner already consumes.

### 6.1 ω-prior sourcing: stop reusing the flat-SBI priors

Today an *un-migrated* parameter's ω-center defaults to its `pdac_priors.csv` σ
(`csv_sigma` in `hierarchical_runner._hyperprior_center_from_prior`). That is
wrong in principle and, per a spot-check, wrong in practice:

- **It's the SEM-vs-SD error one level up.** A flat-SBI prior σ encodes our
  *epistemic uncertainty about the typical value* — it shrinks as we calibrate.
  ω encodes *between-patient variability* — it does not shrink with data. They
  are different quantities; reusing one as the other is exactly the conflation
  this project exists to fix.
- **Spot-check (fibrosis/capacity params).** `rho_CD8_max` σ=1.5 (~180% CV as ω —
  really scale-degeneracy slack, not diversity); `rho_collagen` σ=0.7 *wider*
  than its varying companion `phi_col_ref` σ=0.5 (the G5 mis-assignment, already
  present). Un-migrated, these inject large spurious ω onto near-constants.

So ω priors need their **own** source, layered (strongest last):

1. **Global default** — a generic between-patient spread (σ_log ≈ 0.3–0.4,
   ~30–40% CV, the empirical ballpark for biological between-subject
   variability), applied to any parameter with nothing more specific. This
   *replaces* the `csv_sigma` fallback — decoupled from the flat-SBI prior.
2. **Per-class default** — tighter for biophysical constants / capacity limits
   (Q2: σ_log ≈ 0.1), wider for known heterogeneity drivers. Ties to the
   driver-vs-constant gate; a coarse `parameter_role` hint could drive it.
3. **Explicit per-parameter ω** — an optional prior-ω column (in the priors CSV
   or a sibling `omega_priors.csv`) for params we have a belief about, authored
   once, blank = fall to level 1/2.
4. **Data-derived ω** — the submodel population block (§4–6, the migration work),
   strongest where present.

Levels 1–3 give every parameter a *defensible* prior ω instead of inheriting a
flat-SBI width; level 4 replaces it with data as targets are migrated. The point
is that ω has a real prior for *all* 262 params, migrated or not — not just an
accidental reuse of the calibration prior.

**Finite-n: don't let a 6-donor SD hard-replace the prior (MBMA shrinkage).**
Level 4 as written ("data replaces prior where present") is too blunt when n is
small. A sample SD from n=6 is itself ~30% uncertain (its sampling spread ≈
s/√(2n)), so it should *pull* ω, not *pin* it. The established discipline is
**model-based meta-analysis (MBMA)**: weight each source by its n (a mean's
precision improves like σ²/n) and let the per-class prior temper small panels —
so ω = prior when n is tiny, -> data as n grows. Implement level 4 as a
shrinkage / precision-weighted combine (a chi-squared likelihood on the sample
variance × the level-1/2 prior), **not** a hard override. The same MBMA
N-weighting governs how *multiple* sources for one parameter combine. `metafor
rma.mv` is the open-source reference for this style of aggregate pooling.

## 7. How the gaps dissolve

| gap | resolution |
|---|---|
| pseudo-replication (sqrt K) | we estimate σ_θ, not re-measure θ; K glasses -> precision |
| SEM-leakage / subset choice | untagged observables aren't glasses; they never enter ω |
| "which point identifies the param" (ArgI plateau) | tag all shared points; the moment-match uses the true slope, so no wrong-region pick |

## 8. The 5 pilots under this

| target | under `unit_group` |
|---|---|
| `phi_col_ref`, `f_stroma_max` | singletons — **no change** |
| `k_Mac_death` | 2 mouse lines, don't share units -> default (own group) is already correct, **no tag** |
| `E_50_Texh`, `ArgI` | add `unit_group: donors` to the shared entries; moment-match handles the rest |

## 9. Sequencing

1. **maple:** add optional `unit_group` to `observed_distribution` + the
   within-group consistency validator. Update prompts (both routes) to mention
   it for multi-observable, shared-unit targets.
2. **qsp-inference:** hand-rolled per-group simulation moment-match for (μ, ω),
   replacing #48's per-observable widened-likelihood second MCMC — singleton
   closed-form + group `scipy least_squares`, no new deps. Honor `shape` and add
   `logit_normal` for `[0,1]`-bounded params in VP generation. Keep the `population`
   block format + `heterogeneity_transfer`.
3. **Re-express the 7 migrated pilots** (5 need no change; `E_50_Texh` + `ArgI`
   get one tag) and verify the moment-match ω.
4. **Fan out the rest** — direct singletons stay trivial; shared-unit targets
   get one tag; no subset judgment anywhere.

## 10. Explicitly deferred (was over-built, cut on purpose)

> **The cal observed-copula / `joint_samples` cut is contested — see §13.4.** It was cut
> for needing paired per-patient *parameter* data; the constraint it actually needs is
> joint *output* data, which the sources already print.

An earlier draft made this a first-class `Panel`/`PanelMember` object hierarchy
with a cross-file `panels.yaml` registry and cal-side observed-copula
(`joint_samples`) matching. Cut, because it was a cathedral for a mostly-
singleton problem:

- **First-class Panel objects / members list** -> replaced by one string tag;
  grouping is emergent.
- **Cross-file registry** -> only existed to serve the cal copula, also cut.
- **Cal observed-copula / `joint_samples`** -> narrow payoff, needs paired
  per-patient data we usually lack; the cal cohort engine is already correct on
  marginals. Revisit only if a concrete mIHC-paired dataset makes it worth it.
- **Moving `n_biological`/`spread_source`/`heterogeneity_transfer` onto a panel**
  -> pure cosmetic de-dup; leave them where they already work.

## 11. Open questions / known limitations

- **Estimator is hand-rolled Simulated Method of Moments** (4.1, §6, §12) —
  resolved. No `estimagic`/`statsmodels` dependency: singletons are a closed-form 2-D
  root-find (exactly identified), groups a `scipy.optimize.least_squares` on the
  stacked weighted moment residuals. Borrow the *theory* (SMM) and *diagnostics*
  (overidentifying-restrictions χ²) but not the package — the implementation is a few
  lines and the problem is 1-D for the majority of targets. Delta is a warm start
  only. Settles "how many draws / which optimizer": enough draws that MC moment noise
  is below the data SD's sampling error, Levenberg–Marquardt.
- **Population pass re-fits μ (not frozen from center pass)** (§6) — resolved.
  Freezing μ biases ω via the Jensen gap, so (μ, ω) are fit jointly per group; the
  exported flat-SBI center stays the center-pass μ, and a large μ-disagreement is
  surfaced as a "deep in the nonlinear regime" diagnostic rather than silently
  reconciled.
- **Typed-forward evaluators** (§6) — 27 targets (`direct_fit`,
  `batch_accumulation`, `first_order_decay`, `power_law`, `saturation`) lack
  executable `g`; need per-type evaluators or code emission before they can be
  sim-matched. Blocks ~17% of targets.
- **Q2 (measurement-dominated / companion-owned) and Q3 (sample-vs-perturbation)
  gate** (5.1) — currently human authoring judgment. Q2 folds into
  under-determination (G5): the operational fix is a tight ω prior on the
  near-constant factor so spread routes to its varying companion. Consider a
  lightweight lint so the mis-assignment classes are caught mechanically, not
  just by reviewer diligence.
- **ω-prior defaults** (6.1) — implement the layered ω source (global default ->
  per-class -> explicit column -> data) to replace the `csv_sigma` fallback.
  Decide the global default value (σ_log ≈ 0.3–0.4?), and whether per-class runs
  off a `parameter_role` hint or an explicit `omega_priors.csv`. Until this
  lands, every un-migrated parameter rides its flat-SBI prior width as ω — audit
  the widest ones (`rho_CD8_max`=1.5, and any capacity/limit params) before a
  hierarchical run, or they over-disperse the virtual-patient population.
- **Measurement vs biological variance** — without replicate structure we can't
  separate them, so ω is an upper bound (4.2). Accept, flag, and use replicate
  info when a source happens to report it.
- **Cross-proxy combination** (4.2) — different populations have different
  intrinsic diversity; naive n-weighted averaging biases ω low. Interim rule:
  don't blend, prefer the most-relevant panel / treat narrow proxies as lower
  bounds. A principled "diversity-transfer" model is future work; may want
  `heterogeneity_transfer` to inflate spread directionally, not just add a floor.
- **Agreement diagnostic** (4.2, §6) — resolved: the overidentifying-restrictions
  χ² (df = #moments − #params) read directly off the least_squares objective at the
  optimum — groups only (singletons are exactly identified), not an ad-hoc scatter
  threshold.
- **Correlated moments** (§6) — resolved: inverse moment-covariance weighting built
  from the simulated cohort's own moment covariance; one refit, hand-rolled (not the
  full iterated-GMM/HAC apparatus, which the pooled-heterogeneous case doesn't earn).
- **Cross-parameter joint ω is unidentifiable from marginals** (§4.3) — a theorem,
  not a to-do. The population copula's off-block-diagonal is imposed (mechanistic
  structure) or from explicitly-reported correlations, never from marginal data.
  Only IPD or reported covariances lift it — an acquisition decision, flagged.
- **Population shape gaps** (split — one half resolved, one half a data limit). The
  framing "two moments under-determine the tail" is imprecise: given a chosen 2-param
  family on θ, two moments pin it *exactly*, and the observable tail is whatever the
  real `g` pushes through (which the sim-match captures). The residual freedom is the
  *family choice*, and it splits:
  - (a) **`[0,1]`-bounded fractions — RESOLVED, do it now.** lognormal ω pushes VP
    draws past 1, a physical-bounds correctness bug. Add `shape: logit_normal` (§6).
  - (b) **Genuinely bimodal populations (responder/non-responder, KRAS/MSI) — a data
    limit, not a resolver gap.** Mean±SD across a batch *cannot* reveal that the batch
    is two subpopulations; no estimator recovers an unmeasured mode. One (μ, ω) invents
    a fat unimodal middle no patient occupies. Escape hatch: an author-declared mixture
    *only when a source explicitly reports subgroups* — same shape as the §4.3
    cross-correlation escape hatch (per-case authored assumption, never speculative).
- **Multi-marker disagreement has no fallback** (§5.2, `k_M2_pol`) — the J-test
  will flag it, but the doc doesn't say what ω to use *then*: fall to the level-2
  prior, take a per-marker envelope, or drop the target? Decide the fallback.
- **Nested / repeated-measures designs** — the shallow column set (§5) handles
  summary cells; paired pre/post biopsies or patient×timepoint×replicate IPD would
  need the deferred nesting model (and would lift §4.3). Not needed until IPD.
- **Partial-ω groups** (P params, fewer identifiable directions than P): export
  the identifiable directions only — confirm the copula export degrades
  gracefully (it already handles partial).

## 12. Reusable machinery (map to established methods)

A 2024–26 NLME / meta-analysis tooling review found most of this maps to named
methods. We **borrow the theory + diagnostics** but **hand-roll the implementation** —
the estimation core is small and bespoke enough (1-D for most targets) that external
estimators cost more glue than they save.

| our piece | established method / tool | status |
|---|---|---|
| the (μ, ω) estimator (§6) | Simulated Method of Moments (simulated-GMM / indirect inference) | **borrow theory, hand-roll** — singleton closed form + group `scipy least_squares`; no estimagic/statsmodels dep |
| agreement diagnostic (§4.2, §6) | overidentifying-restrictions test (χ², df = #moments − #params) | **hand-compute** — it's the objective at the optimum; groups only (df = 0 for singletons) |
| correlated / time-course moments (§6) | inverse moment-covariance weighting (GMM-optimal idea) | **hand-roll** — build the weight from the simulated cohort's own moment covariance; one refit, not full iterated GMM/HAC |
| pooling across sources + finite-n (§6.1) | model-based meta-analysis (MBMA); N-weighting (precision ∝ n); `metafor rma.mv` reference | **reuse the discipline** (not the R package) |
| cross-parameter joint ω (§4.3) | unidentifiable from marginals (Sklar / Fréchet; ecological-fallacy lit) | **impose / acquire IPD** — theorem, not tooling |
| data model (§5) | a few explicit columns on `observed_distribution`; NONMEM / tidy-long nesting only if IPD appears | **build small** |

**What stays ours (i.e. everything in the estimation core).** No engine takes both
an *external black-box* `g` **and** *summary-stat* data, which is exactly our case —
so even the near-misses don't fit and there's nothing to adopt wholesale. `saemix`
(structural model is a plain R function — no DSL — and exposes full Ω, but IPD-only
and SAEM hammers an expensive simulator) and PyMC `pm.Simulator` + SMC-ABC (native
gradient-free + summary-stat, but ABC — simulation-hungry, won't beat neural SBI).
So the SMM/moment-match core is ours, hand-rolled, at the cheap submodel tier, and
the estimation for the full model stays in our SBI/emulator layer. The
irreducibly-bespoke parts: coupling to the submodel forward model `g`, the
proxy->target `heterogeneity_transfer`, and the copula export into SBI.

**Not a fit: PEtab.** There is **no** standardized population / random-effects
PEtab — only an open proposal (Issue #566, since Aug 2023). pyPESTO "hierarchical
optimization" is inner *nuisance-parameter* solving (scaling/offset/noise), **not**
population random effects — the single biggest source of "does PEtab do population
models?" confusion. Don't route population modeling through PEtab; we'd be
*defining* the NLME extension, not consuming one.

**Two-layer architecture (the load-bearing conclusion).** Full QSP model = SBI
(intractable/expensive likelihood, no gradients — Stan/NONMEM/Monolix can't touch
it without a full DSL rewrite + stiff-ODE autodiff). Submodel tier = SMM/MBMA
(cheap, summary-stat, black-box-friendly). This isn't "Stan *instead of* SBI" —
it's the right tool per layer, and the aggregate-data ceiling (§4.3) binds
regardless of which tool.

---

## 13. Counter-proposal: VPop spread should be set top-down, not propagated bottom-up

*Added 2026-07-12. This section argues against §4.3's fatalism and §10's cut of the
cal observed-copula. It does not argue against §§3–6 — the estimator is sound. It
argues that the estimator is being asked to do a job it structurally cannot do.*

**STATUS (2026-07-13).** The top-down reframe (§13.6) is ADOPTED — VPop spread will be
set by standard plausible-patient + prevalence-weighting, not by the bottom-up omega
pipeline. The **joint-output capture of §13.3/§13.4 is DEFERRED**: the `cohort_id` +
`joint_evidence` schema was drafted but is NOT being built, and the current
cal-target extraction batch proceeds on the existing schema (marginal
`observed_distribution` + quantile anchors, which is unaffected). Consequence to hold
onto: without the pairing, the VPop keeps a block-diagonal parameter joint, so the
"everything-bad-at-once" corner stays under-populated and clinical-endpoint tails read
optimistically. Revisit if endpoint-uncertainty attribution shows a specific
correlated pair driving a result. The bimodality capture (§13.5) is likewise deferred
with it.

### 13.1 The mismatch

Everything above is a **bottom-up parameter-spread propagation** scheme: estimate
omega per parameter from donor panels, export it, push it through the model, and
whatever cohort falls out is the virtual population. A VPop is a **top-down
constraint-satisfaction** problem: the thing we actually know is the observed
distribution of *outputs* across real patients, and the job is to produce a cohort
that reproduces it.

Bottom-up is the harder direction, and we are doing it under three known biases that
the doc honestly flags and then, implicitly, accepts:

- omega is an **upper bound** (§4.2) — biological + measurement variance, unseparable;
- the joint is **block-diagonal** (§4.3) — no correlated "everything-bad-at-once" patient;
- the shape is **unimodal** (§11) — no responder / non-responder structure.

### 13.2 Why "flag it, don't hide it" is not enough here

Flagging a prior bias is fine when the data will later correct it. **Here it will not.**
The K=7-vs-K=40 reparameterized runs established that population spread is inferred
along only ~7–15 identifiable eigen-directions out of 262 parameters, and that
**~99% of generated VP dispersion rides the prior** (see
`project_submodel_priors_are_sem`, `hierarchical_sbi_methods.md` §10).

So the omega this pipeline exports is not a prior that data will update — it *is* the
virtual population. Every bias above propagates into the VPop essentially
unattenuated. That inverts the cost/benefit of the whole enterprise: we are paying
the full price of a careful bottom-up estimator (§9 step 2, plus per-type evaluators
for the 27 no-code targets = ~17% of targets, 101 of 429 observables) to produce a
quantity that arrives at the VPop uncorrected.

### 13.3 §4.3's theorem is correct but MIS-SCOPED

§4.3 is right that marginal *parameter* summaries do not identify the *parameter*
copula. Sklar / Fréchet–Hoeffding / Riley 2010 all say so, and the block-diagonal
export follows.

But that theorem is about **aggregating marginal parameter estimates**. It says
nothing about identifying the parameter copula from **joint output constraints**, and
that is a different and much more favourable problem:

> Draw a cloud of theta from an *independent* (block-diagonal) population prior. Push
> it through the shared mechanistic model. Now **condition** the cloud on reproducing
> observed patient-level output behaviour (accept/reject, or reweight). The surviving
> cloud is **not** a product measure, even though the proposal was.

Conditioning on a curved constraint manifold induces dependence. This is not an
assumption we are smuggling in — it is a *consequence* of conditioning, and the
dependence it induces is exactly the mechanistically-coherent kind: if the model says
a patient can only show the observed tumour burden *and* the observed CD8 density when
growth and immunosuppression covary, then the accepted cloud will covary. **The
"aggressive phenotype" axis is recoverable with zero parameter-level IPD.**

Honest limits on that claim:

- Matching only *marginal* output quantiles gives **partial** identification — it
  constrains the pushforward of the copula through g, not the copula itself. Different
  parameter copulas can produce the same output marginals.
- To pin a *specific* pair you want **joint output** data: a per-patient scatter, a
  reported marker–marker correlation, a cross-tab. This is **vastly more available
  than parameter IPD** — mIHC and flow papers routinely print per-patient scatter
  plots and correlation coefficients (CD8 vs Treg, stroma vs CD8, etc.).
- So the §4.3 escape hatch is wrongly priced. It is stated as "only IPD lifts the
  ceiling → IPD is not on the table → permanent modeling choice." The real statement is
  **"only joint data lifts the ceiling, and joint *output* data is cheap and already in
  the papers we have read."**

### 13.4 Therefore §10's cut of the cal observed-copula was the wrong call

§10 cut `joint_samples` / the cal observed-copula as "narrow payoff, needs paired
per-patient data we usually lack." Two errors:

1. **The payoff is not narrow** — it is the *only* mechanism that can restore the
   correlated-joint corner, which §4.3 itself identifies as the axis that drives
   clinical-endpoint tails (the thing a PDAC VPop exists to predict).
2. **We do not lack the data** — we lack *parameter*-level paired data. Output-level
   joint structure (scatter, correlation, cross-tab) is common. The cut conflated the
   two.

It should be reinstated, but **reframed**: not "capture paired per-patient parameter
data" (we can't) but "capture whatever joint *output* structure the source already
prints, and use it as a constraint on the VPop."

### 13.5 Bimodality: the same mis-scoping

§11(b) concludes bimodal populations are "a data limit, not a resolver gap" because
mean±SD across a batch cannot reveal two subpopulations. True — **on the submodel
side**. It is false on the calibration side, and that is where the VPop is actually
constrained:

- 18 of 49 live cal targets already carry quartile / percentile / IQR structure, and
  the schema now supports explicit `quantiles` anchors. A bimodal output distribution
  **is** visible in quantiles.
- A **reweighted** VPop is nonparametric in the population shape — weights over a
  cloud impose no family at all. Bimodality is expressible for free. A parametric
  (mu, omega) lognormal *structurally cannot* express it, no matter how well estimated.

This is the second thing the top-down route gets for free that the bottom-up route
cannot get at any price.

### 13.6 The proposal: demote, don't delete

**Invert the emphasis.** The unit-panel estimator's right job is supplying an honest,
defensible **prior** — a cloud wide enough and centred well enough to *contain* the
real patients. It should not be the thing that *determines* VPop spread.

- **VPop spread is set top-down**: generate a large plausible-patient cloud from the
  population prior, filter for plausibility, then fit weights so the simulated output
  marginals (and whatever joint structure we have) match the observed ones. This is
  standard, citable VPop methodology (plausible-patient generation + prevalence
  weighting; Allen/Rieger/Musante 2016), not novel machinery — which also removes the
  burden of justifying bespoke hierarchical inference in a paper.
- **§6.1 (omega-prior sourcing) survives and stays a hard blocker.** Reweighting cannot
  fix a cloud that does not *contain* the right patients. Support is everything in a
  top-down scheme, so the layered omega source matters *more* under this proposal, not
  less. The `csv_sigma` fallback (`rho_CD8_max` = 1.5) must still die.
- **§9 step 2 (the SMM consumer) and the 27 typed-forward evaluators can be
  deferred or dropped.** They exist to sharpen a prior that the reweighting step will
  overwrite along every constrained direction. Reassess after the top-down loop runs:
  keep the estimator only for parameters that reweighting demonstrably cannot touch.

### 13.7 What this route gives up (state it plainly)

- **Unconstrained parameters still ride the prior.** A parameter affecting no
  calibrated observable gets no correction from reweighting either. The bottom-up work
  is the right prior *for exactly those*. The two approaches are complementary; this
  section argues about *emphasis*, not about deleting §§3–6.
- **Non-uniqueness.** Many weightings reproduce the same marginals. This is the known
  VPop non-identifiability; the plausible-patient + optimisation framing manages it but
  does not remove it. It must be reported, not buried.
- **Plausibility filter is load-bearing and is itself a model.** The
  `RestrictionClassifier` decides who is allowed into the cloud; its errors become VPop
  errors.
- **Output-level fit does not prove parameter-level truth.** A reweighted cohort that
  matches every observed marginal can still hold biologically wrong parameter values
  (this is just the identifiability problem, relocated). Mechanistic sanity checks on
  the accepted cloud remain necessary.
