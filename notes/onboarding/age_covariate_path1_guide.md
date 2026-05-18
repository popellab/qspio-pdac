# Age Covariate (Path 1) — Onboarding Guide

This is a practical walkthrough for adding **age** as a Path 1 covariate to the
PDAC QSP model: covariate → QSP parameter → simulation → observables. Path 2
(age → outcomes directly, as a confound at SBI time) is deferred to a later
guide; this one stops at calibration of Path 1.

You're working from a **fork** of `pdac-build`. Branch off `main`, do all your
work in feature branches inside the fork, and open PRs back to your fork's
`main` first. We'll merge upstream once Path 1 is working end-to-end.

> **Companion reading.** Read these two before/while you work — this guide
> assumes you've at least skimmed them:
>
> - `notes/inference/covariate_integration.md` — the *theory* of paths 1/2,
>   what β/γ/θ_pop mean, the form `θ_i = θ_pop × f(covariates; β)`.
> - `notes/workflows/iterative_model_debugging.md` — the canonical loop:
>   worktree setup, C++ rebuild, single-θ qsp_sim trace, submodel-priors
>   regen, SBI runner. **Read this in full before your first end-to-end run.**
> - `notes/workflows/model_debugging_wisdom.md` — the "why" companion to the
>   runbook (degenerate attractors, prior layering, dormant feedback loops).
>
> `CLAUDE.md` is the project's living reference card; skim it once and come
> back when you hit something unfamiliar.

---

## 1. The 1-page repo map (only what you'll touch)

| Path | What it is | When you touch it |
|---|---|---|
| `parameters/parameters_PDAC.m` | Master parameter dict (~2.5k lines). Each entry has `.Value`, `.Units`, `.Notes`, `.derivedFrom`. | Add new parameters (age, β coefficients, age-scaled multipliers). |
| `core/modules/*_module.m` | SimBiology assembly modules (`Teff_module.m`, `APC_module.m`, etc.). Each calls `addparameter`, `addspecies`, `addreaction`, `addrule`. | Either add a new `covariate_module.m` *or* edit existing modules to apply age scaling. |
| `scripts/immune_oncology_model_PDAC.m` | Top-level model assembly script — calls each module in order. | Add your new module call here if you create one. |
| `parameters/pdac_priors.csv` | Master prior list for SBI. One row per parameter that gets sampled. | Add rows for β coefficients (and possibly `age` itself). |
| `cpp/qsp/`, `cpp/sim/build/` | Generated C++ simulator (`qsp_sim`). Auto-regenerated from SimBiology via `make refresh-cpp`. | You don't edit C++; you rebuild it. |
| `scenarios/*.yaml` | Treatment scenarios. Each has a parameter variant for ICs and dosing. | Add `age` to a variant if a scenario should bind a specific patient age. |
| `calibration_targets/submodel_targets/*.yaml` | Per-parameter biological constraints (in vitro / ex vivo data). | Add a target for any β coefficient with a literature anchor. |
| `workflows/sbi_runner.py` (in `qsp-inference`) | Drives SBI training. | Run once you have a working forward model. |

Ignore everything else for now.

---

## 2. SimBiology in 5 minutes (for newcomers)

A SimBiology `model` object is a graph of:

- **Compartments** — physical volumes. In this model: `V_C` (central blood),
  `V_P` (peripheral), `V_T` (tumor), `V_LN` (lymph node).
  Index 1 = `V_C`, index 3 = `V_T`. **Always verify** by name when you script.
- **Species** — state variables, attached to a compartment. E.g.,
  `V_T.CD8` is the CD8 T cell count in the tumor.
- **Parameters** — scalars (rate constants, EC50s, dimensionless coefficients).
  Either `ConstantValue=true` (fixed) or `ConstantValue=false` (computed by a rule).
- **Reactions** — `species → species` with a `ReactionRate` expression.
  E.g., `V_T.CD8 -> V_T.CD8_exh` with rate `k_CD8_basal_exh*CD8*...`.
- **Rules** — auxiliary algebraic relationships:
  - `repeatedAssignment` — recomputed every step (use this for Hill functions,
    derived parameters that depend on time-varying species).
  - `initialAssignment` — computed once at t=0.
  - `rateRule` — defines `dX/dt` directly (rare in this codebase).

**The pattern you'll use most:** add a new parameter that depends on age via a
`repeatedAssignment` rule, then multiply it into existing reaction rates.

Key SimBiology calls (all you really need):

```matlab
addparameter(model, 'name', value, 'ValueUnits', units, 'ConstantValue', false)
addrule(model, 'name = expression', 'repeatedAssignment')
addreaction(model, 'A -> B', 'ReactionRate', 'k * A')
```

---

## 3. The Path 1 implementation pattern (worked example)

We'll add age scaling for **CD8 T cell proliferation** (`k_CD8_T_pro`) — the
canonical immune-senescence example from `covariate_integration.md`. The same
pattern applies to every age-modulated parameter on your list; do this one
end-to-end first, then replicate.

### 3.1 The form

From `covariate_integration.md`:

```
k_CD8_T_pro_i = k_CD8_T_pro_pop × (age_i / age_ref)^β_age_CD8_pro
```

- `age_i` — patient age (input, dimensionless years).
- `age_ref` — reference age (60). Fixed.
- `k_CD8_T_pro_pop` — the population-level rate already in the model (this is
  what SBI infers as "θ_pop").
- `β_age_CD8_pro` — the age coefficient. **This is a new parameter.** Negative
  for senescent declines (lower proliferation in older patients).

The cleanest way to land this in SimBiology is *not* to modify
`k_CD8_T_pro` itself, but to introduce a **dimensionless multiplier** that
gets composed into the existing rate expressions — exactly like the existing
`H_IL10` / `H_pore_T` Hill modifiers:

```
f_age_CD8_pro = (age / age_ref)^β_age_CD8_pro    [dimensionless, repeatedAssignment]
```

Then any reaction rate that uses `k_CD8_T_pro` gets `* f_age_CD8_pro` appended.
This keeps `k_CD8_T_pro` as the population-level rate (so SBI continues to
infer it cleanly) and isolates the age effect into one auditable place.

### 3.2 Step 1 — declare the parameters

Edit `parameters/parameters_PDAC.m`. Add a new section near the top (right
after the compartment volumes is fine — keep covariate inputs grouped):

```matlab
%% Patient Covariates (Path 1)
% Inputs that vary per patient. Default values are population reference.
params.age.Value = 60;
params.age.Units = 'dimensionless';
params.age.Notes = 'Patient age in years (reference 60)';
params.age.derivedFrom = {};

params.age_ref.Value = 60;
params.age_ref.Units = 'dimensionless';
params.age_ref.Notes = 'Reference age for covariate scaling';
params.age_ref.derivedFrom = {};
```

Then add the β coefficients in a separate block. Each gets a literature note
in `derivedFrom` if you have one (and a submodel target later — see §5):

```matlab
%% Path 1 covariate coefficients (beta)
params.beta_age_CD8_pro.Value = -0.3;     % weaker proliferation in older patients
params.beta_age_CD8_pro.Units = 'dimensionless';
params.beta_age_CD8_pro.Notes = 'Age scaling exponent for CD8 T cell proliferation';
params.beta_age_CD8_pro.derivedFrom = {'Goronzy 2013 PMID: 23604152', ...};
```

**Naming convention.** Use `beta_<covariate>_<paramID>` so it's grep-able. If
a covariate scales multiple parameters, give each its own β.

### 3.3 Step 2 — wire them into SimBiology

You have two options:

**Option A (recommended for ≥3 covariate-parameter pairs): a new
`covariate_module.m`.** Mirrors the existing module pattern, keeps all age
plumbing in one file. Place it in `core/modules/covariate_module.m`:

```matlab
function model = covariate_module(model, params)
% Patient-covariate Path 1 module.
% Declares covariate inputs (age, ...) and the dimensionless multipliers
% (f_age_<paramID>) that scale population QSP parameters per patient.

% --- Inputs (per-patient) ---
age = addparameter(model, 'age', params.age.Value, ...
    'ValueUnits','dimensionless', 'ConstantValue', true);
age.UserData.Source = params.age.Notes;
age.UserData.derivedFrom = params.age.derivedFrom;

age_ref = addparameter(model, 'age_ref', params.age_ref.Value, ...
    'ValueUnits','dimensionless', 'ConstantValue', true);
age_ref.UserData.Source = params.age_ref.Notes;

% --- Beta coefficients (inferred or fixed) ---
beta_age_CD8_pro = addparameter(model, 'beta_age_CD8_pro', ...
    params.beta_age_CD8_pro.Value, 'ValueUnits','dimensionless');
beta_age_CD8_pro.UserData.Source = params.beta_age_CD8_pro.Notes;
beta_age_CD8_pro.UserData.derivedFrom = params.beta_age_CD8_pro.derivedFrom;

% --- Multipliers (rule-driven, dimensionless, default 1) ---
f_age_CD8_pro = addparameter(model, 'f_age_CD8_pro', 1, ...
    'ValueUnits','dimensionless', 'ConstantValue', false, ...
    'Notes', 'Age multiplier on CD8 T cell proliferation');
addrule(model, 'f_age_CD8_pro = (age/age_ref)^beta_age_CD8_pro', ...
    'repeatedAssignment');

end
```

Register it in `scripts/immune_oncology_model_PDAC.m` **before** any module
that uses an `f_age_*` multiplier:

```matlab
model = covariate_module(model, params_out);   % must precede modules that consume f_age_*
model = Teff_module(model, params_out, {'C1'});
```

Forward-references between modules (declaring `f_age_*` later than its first
use) are technically allowed by SimBiology's late binding, but ordering it
first avoids confusion.

**Option B: edit each consuming module.** Skip if you go with Option A.
Useful only if you want to keep the covariate plumbing local to each module.

### 3.4 Step 3 — apply the multiplier to existing rate expressions

This is the invasive bit. Find the reaction(s) that use `k_CD8_T_pro` and
multiply their rate expression by `f_age_CD8_pro`.

```bash
grep -n 'k_CD8_T_pro' core/modules/*.m
```

You'll get something like a reaction in `Teff_module.m`:

```matlab
addreaction(model, 'null -> V_T.CD8', ...
    'ReactionRate', 'k_CD8_T_pro * CD8 * H_APC_CD8 * ...');
```

Two patterns are used in this codebase, both fine:

1. **Edit the reaction string in-place** (most readable for new code):
   ```matlab
   'ReactionRate', 'k_CD8_T_pro * f_age_CD8_pro * CD8 * H_APC_CD8 * ...'
   ```
2. **Assembly-time append** (used by `macrophage_module.m` to tack `*H_IL10`
   onto a reaction owned by another module — see lines 240-260 of
   `macrophage_module.m` for the `strrep`/`strfind` pattern). Use this only
   if you go with Option B and need to modify a reaction created upstream.

For your first parameter pair, just edit the rate string in-place. It's
clearer, and `git diff` will show the change cleanly.

### 3.5 Step 4 — set `ConstantValue=false` on the population rate? Don't.

A common confusion: "should `k_CD8_T_pro` itself become rule-driven?"
**No.** Keep `k_CD8_T_pro` as the population-level constant (SBI infers it).
The age effect is a separate multiplicative factor. This decoupling is what
lets the NPE keep θ_pop and β as orthogonal targets.

### 3.6 Replicating across age-scaled parameters

For each parameter on your list:

1. Add a `beta_age_<paramID>` entry in `parameters_PDAC.m`.
2. Add an `f_age_<paramID>` parameter + rule in `covariate_module.m`.
3. Find the reaction(s) using that parameter and append `* f_age_<paramID>`.
4. Add a row for `beta_age_<paramID>` in `pdac_priors.csv` (see §5).

**Suggested ordering for your worklist:** start with the most well-supported
biology and most clinically impactful.

| Priority | Target QSP parameter | Why first |
|---|---|---|
| 1 | `k_CD8_T_pro` | Strong literature on T cell proliferation decline with age. |
| 2 | `k_CD8_basal_exh` | Senescence increases baseline exhaustion. |
| 3 | `k_APC_mat_cDC1`, `k_APC_mat_cDC2` | DC functional decline with age (moderate evidence). |
| 4 | Others on your list | Replicate the pattern. |

Don't try to land all of them in one PR. **Land #1 end-to-end** (model edit →
parity → SBI smoke test) before you start #2.

---

## 4. The build / parity / trace loop

This loop is mandatory after **any** edit to `parameters_PDAC.m` or a module.
Full details are in `notes/workflows/iterative_model_debugging.md` — do not
skip reading it. Quick reference:

```bash
# 1. Regenerate the C++ simulator from SimBiology
make refresh-cpp

# 2. Verify SimBiology and C++ agree (essential after model edits)
make parity

# 3. Trace a single θ to sanity-check the new dynamics
#    Edit a parameter XML by hand (set age=45 vs age=80) and run:
cpp/sim/build/qsp_sim --param <your-edited-xml> --output <trace-dir>
```

Things to look for in the trace:

- **Defaults still match.** With `age=60`, every f_age_* should be ≈1, and
  the simulation should be byte-identical to pre-change (within solver
  tolerance). If not, you broke something — investigate before going further.
- **Sign of the effect.** Older age → lower CD8 density at diagnosis (for
  `β_age_CD8_pro = -0.3`). If higher, your sign is flipped.
- **No NaNs / blowups.** Especially at extreme ages (35, 85). Power
  functions can amplify tiny deviations.

> See `feedback_qsp_sim_binary_direct.md` in agent memory and the runbook for
> the canonical "edit XML by hand, run qsp_sim directly" pattern. Avoid the
> Python wrappers for trace work — they obscure what's actually being
> simulated.

---

## 5. Calibrating Path 1 (β coefficients)

You have three options for each β, in increasing order of effort:

### 5.1 Fix from literature

Set `params.beta_age_CD8_pro.Value` to the literature-derived value and
**do not** add a row in `pdac_priors.csv`. SBI treats it as a constant.
Good starting point — you can upgrade later. List the citation in
`derivedFrom`.

### 5.2 Inferred prior from `pdac_priors.csv`

Add a row for `beta_age_CD8_pro`:

```csv
parameter,distribution,mu,sigma,...
beta_age_CD8_pro,lognormal,...
```

…but β can be negative, so use a **normal** prior centered on the literature
value (lognormal forces positivity). Look at how the existing `derivedFrom`
parameters are entered in `pdac_priors.csv` for the exact column convention.

> **Don't add `lower_bound` / `upper_bound`** — those columns aren't honored
> by the SBI workflows; constrain support via σ. (See
> `feedback_no_prior_bounds.md` in agent memory.)

### 5.3 Submodel-target anchored

The most rigorous: extract a literature data point that constrains
`beta_age_CD8_pro` (e.g., a published age-stratified CD8 proliferation
measurement) into `calibration_targets/submodel_targets/`. The submodel
inference machinery then conditions the prior on that data, and the result
flows into SBI via `submodel_priors.yaml`.

Workflow (high level — see `CLAUDE.md` "Calibration Targets" section for
full detail):

1. Add a row to `notes/targets.csv` describing what you want to extract.
2. Run `python scripts/staged_extraction.py` (driven by **maple**) — this
   does literature search → PDF fetch → digitization → forward-model
   extraction → derivation review → validation. It's the same pipeline used
   for every QSP submodel target in the repo.
3. Validated targets land in `calibration_targets/submodel_targets/`.
4. Re-run `python scripts/regen_submodel_priors.py` to refresh
   `notes/calibration/submodel_priors.yaml` so SBI picks up the new anchor.

For age covariates specifically, you'll likely use **direct mode** (no
submodel ODE — the literature reports a coefficient or fold-change directly,
which becomes a CalibrationTarget on β). The submodel mode is overkill when
the data already targets the coefficient.

---

## 6. Running SBI on the augmented model

Once your model edit + parity + trace are clean and you have priors on β:

```bash
# from pdac-build root
python -m workflows.sbi_runner --with-submodel-sync --scenarios baseline_no_treatment
```

For your **first** SBI run, stick with `baseline_no_treatment` — it's the
fastest scenario and isolates whether age is shifting baseline TME
observables (CD8 density, exhaustion fraction) in the expected direction.
Don't try a multi-scenario joint run until single-scenario is clean.

What to inspect afterward:

- **Posterior on β** (e.g., `beta_age_CD8_pro`): Should be roughly normal,
  centered near the prior mean if data is uninformative, or shifted if
  observables are pulling it. Look at the marginal in
  `figures/.../posterior_marginals.pdf`.
- **Posterior on `k_CD8_T_pro` (θ_pop):** Should *not* shift dramatically
  vs the no-covariate baseline. If it does, the age effect is being
  partially absorbed into θ_pop — which means either (a) the prior on β is
  too tight, or (b) the calibration target distribution doesn't span enough
  age variation to identify β.
- **PPC coverage** for the same observables that were covered before — you
  shouldn't break things you already had working.

> **Heads-up on HPC.** Don't run editable installs on the cluster
> (`feedback_no_editable_on_hpc.md` in agent memory). For HPC, merge your
> branch first, then kick off via `qsp-hpc-tools` from the merged commit.
> Keep your fork's branches local until they're working.

---

## 7. Path 2 — what's coming next (one paragraph)

After Path 1 is calibrated, we add age as a **conditioning input** to the
NPE alongside `x_obs` (no change to the simulator). The NPE then learns
both `p(θ_pop, β | x_obs, age)` and a Path 2 outcome regressor γ that
captures non-mechanistic age effects (frailty, comorbidity-driven mortality)
that the QSP model can't represent. Concretely this means: extending the
SBI training data tuples with `age`, retraining the density estimator, and
adding a forward outcome model for OS/PFS conditioned on `(x, age; γ)`.
Full design in `notes/inference/covariate_integration.md` §"Component B"
and the "Putting It Together" section. We'll write a Path 2 guide when
you're ready.

---

## 8. Working norms (a few)

- **Branch per feature.** One PR per (covariate, parameter) pair while
  you're learning the pattern. Once the pattern is muscle memory, batch
  related ones (e.g., "age × all CD8 params").
- **No co-author lines, no test plans in PR bodies** (project convention,
  see global `CLAUDE.md`).
- **Always run `make parity` before committing** model/parameter edits.
  CI will catch SimBiology↔C++ divergence eventually, but it's much
  cheaper to catch locally.
- **Don't edit `pdac_priors.csv` σ for parameters that have submodel
  targets** — the submodel posterior wins, the CSV edit is a no-op
  (`feedback_csv_sigma_shadowed_by_submodel.md`).
- **Ask early.** This codebase has a lot of subtle assembly-time
  conventions (forward references, rule ordering, alias rules for backward
  compat). When something looks weird, it usually is — open a question in
  the PR before guessing.

---

## 9. Recommended first week

1. **Day 1-2:** Read `covariate_integration.md`, the runbook, and
   `model_debugging_wisdom.md`. Skim `CLAUDE.md`. Get `make parity` running
   green on a fresh fork checkout (no edits yet).
2. **Day 3:** Add `age`, `age_ref`, and `beta_age_CD8_pro` parameters and
   the `covariate_module.m`. Don't apply the multiplier to any reaction
   yet. Verify `make parity` still passes. Commit.
3. **Day 4:** Append `* f_age_CD8_pro` to the relevant reaction in
   `Teff_module.m`. Run a hand-edited XML trace at age=45 / 60 / 80.
   Confirm the sign of the effect on CD8 density. Commit.
4. **Day 5:** Add a normal prior row for `beta_age_CD8_pro` in
   `pdac_priors.csv`. Run a single-scenario SBI on
   `baseline_no_treatment`. Inspect posterior marginals.
5. **Week 2+:** Replicate for the next parameter on your list. Once two are
   working end-to-end, batch the rest.

If you get stuck for >30 minutes on any of (a) `make parity` failing,
(b) qsp_sim crashing on a hand-edited XML, (c) SBI producing NaN — stop
and ask. These are infrastructure issues, not biology issues, and there's
a known fix for nearly all of them in the runbook or agent memory.
