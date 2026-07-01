# Making the population-sample machinery explicit — maple design spec

Draft for review, 2026-07-01. Goal: stop hiding the ω (across-patient population)
model inside free-form `distribution_code`. Right now, to know whether a calibration
target even *produces* a population sample — and what its correlation model, nuisances,
or hyperpriors are — you have to read and mentally execute ~40 lines of Monte Carlo.
The two things we care most about (does this yield ω, and how) are the least visible.

This spec proposes three moves. **1 + 2 are the recommendation; 3 is a fast-follow.**
None of it tries to make maple *generate* the sampler from pure schema — that's a big
brittle build that fights the escape-hatch purpose of `distribution_code`. Instead:
enforce the contract, move the machinery into one audited library, and (optionally)
mirror the knobs as declarative metadata.

All of this is a **maple-side change** (branch there). The shakeout is re-migrating the
12 pdac-build targets already hand-written in this style onto the new helpers and
confirming byte-identical median/ci95/samples.

---

## Move 1 — Enforce + name the contract (cheap, do first)

Today `population_spread: "empirical"` + no `samples` key silently falls back to a
parametric lognormal. The requirement is unenforced, so "I forgot the samples key"
looks identical to "this target has no population spread."

**Schema change** (`CalibrationTargetEstimates.population_spread`):

```python
population_spread: Literal["across_patient", "center_only"] = "across_patient"
```

- `across_patient` — the reported width is genuine patient-to-patient variability (the
  ω signal). `derive_distribution` **must** return a `samples` key. Validator errors if
  it doesn't.
- `center_only` — the width is center / measurement uncertainty (SEM, a meta-analytic
  pooled-mean CI, or an assumed CV). Excluded from ω conditioning. `samples` must be
  absent (or is ignored).

(Names open for bikeshedding — alternatives: `empirical_sample`/`none`, keeping the
current `empirical`/`none` strings. I lean `across_patient`/`center_only` because they
name what the *width means*, which is exactly the distinction the audit turned on.)

**Validator change** (`validate_distribution_code_execution`): after executing
`derive_distribution`, if `population_spread == "across_patient"` and `"samples"` not in
the result → raise `CalibrationTargetValidationError`. The existing samples validation
(units, ndim, ≥100 finite, non-degenerate, median-tie) already runs when samples is
present; this just makes it mandatory for the across-patient case.

Effect: the contract becomes hard and greppable. `grep "across_patient"` lists every ω
contributor; each is guaranteed to actually produce a sample.

---

## Move 2 — Lift the machinery into `maple.calibration.population` (the real win)

Every population sample we've written is one of three recurring primitives. Put each in
one audited, tested place; the per-target code shrinks to a *declaration* of components
+ a correlation choice, which is the explicit statement of intent.

### Where each primitive applies — the assumption ladder

The full target set is not one shape; the primitive a target calls **announces its data
quality and how much assumption is baked in**:

| data you have | primitive | assumption |
|---|---|---|
| per-patient values (treatment targets: `val_01..`, `fc_01..`) | `empirical_population` | none — measured |
| one summary (median+IQR / mean+SD) | `Marginal.sample` | distribution shape only |
| several marginals, no joint | `copula_combine(correlation=...)` | the ρ assumption (because the joint is missing) |
| several cohort summaries of one quantity | `cohort_mixture` | exchangeable-cohort |
| summary + unit conversion | `Marginal.sample` + frozen `midpoint` | nuisance held fixed |

The hidden ρ/hyperprior machinery is needed in exactly ONE row — multi-component without
the joint — and it is the weakest-data row. As we collect per-patient data, targets
migrate UP the table toward `empirical_population` and the assumptions disappear from the
call site (this is option 5 in the ρ doc: measure it and the assumption evaporates).

### Marginal spec (covers all single-component targets)

A `Marginal` abstraction, not lognormal-only, so bounded fractions (`cd8_exhausted` uses
a Beta fit) and densities share one interface. Each family exposes an inverse-CDF, which
is what lets the Gaussian copula (below) couple *any* mix of families:

```python
class Marginal:                                     # base: exposes ppf(u) (inverse-CDF)
class LogNormal(Marginal):
    @classmethod
    def from_median_iqr(cls, median, q1, q3): ...   # sigma = ln(q3/q1)/(2*z_q)
    @classmethod
    def from_mean_sd(cls, mean, sd): ...            # moment-matched
    @classmethod
    def from_median_ci95(cls, median, lo, hi): ...  # sigma = ln(hi/lo)/(2*1.96)
class Beta(Marginal):
    @classmethod
    def from_mean_sd(cls, mean, sd): ...            # bounded [0,1] fractions
    # all carry Pint units; .sample(rng, n) or .ppf(u) -> quantity

# Single-component target body collapses to:
#   samples = LogNormal.from_median_iqr(med, q1, q3).sample(rng, n)
#   return summarize(samples)
```

### Primitive 0 — empirical population (per-patient data; the no-assumption case)

```python
def empirical_population(values, *, rng=None, n=None):
    """
    values : per-patient measurements (list of Pint quantities or a Pint array)
    returns: the raw values as the population sample (optionally resampled to n).
    """
```

This is where treatment-scenario targets belong: their inputs already ARE the per-patient
points (`val_01..val_10`), so the population sample is the data itself — no distributional
or correlation assumption. (The center CI can still be a `bootstrap_median(values)` helper,
kept separate from the population sample.) Every future per-patient dataset lands here.

### Correlation spec

```python
class Rho:
    @classmethod
    def independent(cls): ...              # rho = 0
    @classmethod
    def fixed(cls, value): ...             # a measured/assumed point value, e.g. -0.25
    @classmethod
    def beta(cls, a, b): ...               # Beta(a,b) hyperprior on [0,1], marginalized
```

### Primitive 1 — copula combine (ratios, fractions, sums)

```python
def copula_combine(components, combine, correlation, *, rng, n=100000):
    """
    components : list[LogNormal]
    combine    : 'sum'      -> sum(components)
                 'fraction' -> components[0] / sum(components)   # mycaf, icaf, apc_mat, treg_frac
                 'ratio'    -> components[0] / components[1]      # m1_m2, collagen
    correlation: Rho
    returns    : Pint sample array (the population draw)
    """
```

Internals (the stuff currently copy-pasted into every YAML, written once here):
- `Rho.fixed` with exactly 2 components → **bivariate** copula `z_b = ρ·z_a + √(1−ρ²)·ε`
  (valid for ρ ∈ [−1, 1]).
- `Rho.fixed(ρ≥0)` or `Rho.beta` with any number of components → **one-factor** copula
  `z_i = √ρ·F + √(1−ρ)·ε_i`.
- `Rho.beta` draws a fresh per-sample ρ and marginalizes (per-sample one-factor).
- **Guardrail**: negative ρ with >2 components raises (one-factor is only PSD for ρ≥0;
  a general negative correlation among >2 lognormals needs a full correlation matrix we
  don't have data for). This makes the "you can't do that" explicit instead of silently
  producing a broken covariance.

### Primitive 2 — cohort mixture (meta-analytic population, cd8_pooled)

```python
def cohort_mixture(cohorts, weights, *, rng, n=300000):
    """
    cohorts : list[LogNormal]  (each a within-cohort patient distribution)
    weights : 'equal' | 'n' | sequence
    returns : Pint sample array (mixture = pooled across-patient population)
    """
```

`equal` mixes cohorts as exchangeable population samples (the choice cd8_pooled uses;
IV-weighting suppresses wide cohorts, n-weighting lets the biggest cohort's center
dominate). The center anchor stays whatever the target computes separately.

### Primitive 3 — nuisance handling (conversion-off, cytokines)

The conversion targets don't need a copula; they need "sample one biological marginal,
then apply a conversion factor with the nuisance held fixed." Two small helpers make the
intent legible:

```python
def midpoint(low, high): ...        # deterministic center of a nuisance range
def summarize(samples): ...         # -> {'median_obs', 'ci95_lower', 'ci95_upper', 'samples'}
```

So the biological spread is the lognormal sample; the shared conversion nuisance is a
frozen `midpoint(...)` — visibly not a source of patient-to-patient spread.

### Before / after (mycaf)

Before — 25 lines of MC with the copula inlined. After:

```python
def derive_distribution(inputs, ureg):
    from maple.calibration import population as pop
    import numpy as np
    rng = np.random.default_rng(42)
    comps = [
        pop.LogNormal.from_median_iqr(inputs['acta2_fib_proportion_median'],
                                      inputs['acta2_fib_proportion_q1'],
                                      inputs['acta2_fib_proportion_q3']),
        pop.LogNormal.from_median_iqr(inputs['fap_fib_proportion_median'],
                                      inputs['fap_fib_proportion_q1'],
                                      inputs['fap_fib_proportion_q3']),
    ]
    samples = pop.copula_combine(comps, combine='fraction',
                                 correlation=pop.Rho.fixed(-0.25), rng=rng)
    return pop.summarize(samples)
```

The correlation model, the combine op, and the components are now the whole body —
readable at a glance, and the copula/negative-ρ handling is tested once in maple.

**Coupling caveat to verify:** this makes `distribution_code` import maple. The current
codes already `import numpy` inside the exec, so imports work in principle — need to
confirm maple's real `derive_distribution` executor (not just the test harness) permits
`from maple...`. If sandboxing forbids it, fallback is to inject `pop` into the exec
scope the same way `ureg` is injected.

---

## Move 3 — Declarative `population_model` metadata (fast-follow, optional)

Mirror the helper-call choices as structured, machine-readable fields alongside
`distribution_code`. Descriptive at first (validated *against* what the code produces,
not used to generate it), so it's greppable/auditable without executing anything:

```yaml
population_model:
  combination: fraction            # sum | fraction | ratio | cohort_mixture | conversion
  components: [acta2_fib_proportion, fap_fib_proportion]
  correlation:
    type: fixed                    # independent | fixed | beta_hyperprior | cohort_equal
    value: -0.25
    source: "Ogawa 2021 Spearman FAP vs ACTA2, r=-0.25"
  nuisance_inputs: []              # inputs held fixed, excluded from spread
```

Optional consistency validator: re-derive `combination`/`correlation` from the sample
and warn on mismatch. A future declarative engine *could* consume this to generate the
sampler, but we explicitly don't build that now. Value today: you can answer "what's the
ω model for every target" from `grep`, not by reading code.

---

## Where it breaks / future-proofing

Two kinds of "future target the four primitives don't cover", with very different
consequences:

**Kind 1 — new distribution families / combine ops (additive, not breakage).** The
`Marginal`-with-inverse-CDF design is open here, so these extend the library rather than
break it:
- response rates / ORR (k of n) -> Binomial/Beta-Binomial marginal
- categorical / ordinal (IHC 0/1+/2+/3+, Moffitt subtype) -> Dirichlet/multinomial
- survival / time-to-event (median OS + KM CI, censoring) -> survival marginal
- other continuous shapes (gamma, truncated) -> another Marginal subclass
- non-standard combine (weighted index, geometric mean, log-ratio) -> `combine` accepts
  a callable; the correlation handling is still reused

**Kind 2 — breaks the scalar-marginal-per-observable assumption itself (framework limit,
not a missing primitive).** `samples`-per-target models ONE scalar observable's marginal
population, independent of other observables and timepoints. These violate that and can
only be fixed at the conditioning layer (the hierarchical stage reads `[median, IQR]` per
scalar observable; ω is per-parameter-independent):
- cross-observable joint (population correlation *between* observables)
- temporal trajectory (within-patient correlation across timepoints; sample is curves)
- compositional / sum-to-1 (components on a simplex; pairwise ratios don't close)
- hierarchical/translation mixture (mouse+human with a bias term, beyond exchangeable
  cohorts)

**Two cheap forward-compatibility hooks to build in now:**
1. Allow `samples` to be 2-D `(n_patients x k)` so a target *can* declare a joint /
   compositional / trajectory sample even though today's stage only reads margins. When
   we condition on a covariance instead of IQRs, the data is already there.
2. Never remove the free-form `distribution_code` escape hatch. Anything unforeseen writes
   code and still gets the enforced `across_patient` contract + `summarize()`. Helpers
   cover the ladder; the hatch covers the unknown.

## Migration / shakeout

1. Land Moves 1 + 2 in maple on a branch (schema enum + validator + `population`
   module + unit tests for the three primitives, including the negative-ρ guardrail and
   the beta-marginalization).
2. Re-migrate the 12 pdac-build targets already in this style onto the helpers:
   - copula: mycaf, icaf (fixed −0.25); apc_maturation, treg_frac_cd4, cd4_helper, tam,
     total_til, collagen1 (beta 2,2); m1_m2 (independent).
   - cohort_mixture: cd8_pooled.
   - nuisance/conversion: IL10, CCL2, IL6.
   Confirm byte-identical median/ci95/samples vs the current hand-written versions —
   that regression *is* the test that the helpers are correct.
3. Flip all of them to `population_spread: across_patient` (and the 2 SEM targets to
   `center_only`).
4. Move 3 metadata added in the same pass if we want it now, else deferred.

---

## Open questions for you

1. **Enum names** — `across_patient`/`center_only`, or `empirical_sample`/`none`, or
   keep the current `empirical`/`none` strings and just add enforcement?
2. **maple import in distribution_code** — acceptable coupling, or inject `pop` into the
   exec scope like `ureg`?
3. **Move 3 now or later** — build the declarative `population_model` block in the same
   pass, or ship 1 + 2 first and add metadata once the helper API has settled?
