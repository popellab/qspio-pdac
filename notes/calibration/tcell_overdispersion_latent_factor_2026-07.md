# T-cell over-dispersion: why it survives, and the latent-factor prior fix

> **UPDATE 2026-07-22 (later same day) — THE LATENT-FACTOR PLAN IS FALSIFIED.
> Do not build it.** Two cheap checks on the frozen cloud overturned the
> correlation story below:
>
> 1. **Copula null.** Imposing the k_pro↔k_death correlation as an importance
>    weight on the real cloud (not the isolated single-pool toy) moved the T-cell
>    *observable* width almost nothing: at corr 0.6 (ESS 26%, trustworthy)
>    `cd8_pct` IQRr 8.09→7.70, `treg_pct` 6.56→5.77, and several PIT losses got
>    *worse*. The toy over-promised because it flattened `x*(r,d)` at fixed influx;
>    the real observable is a **fraction** whose width is dominated by other
>    variance. (`scratchpad/corr_reweight_check.py`.)
> 2. **Variance decomposition** (`scratchpad/frac_var_decomp.py`, Pratt shares of a
>    log-log linear model): the fraction width is **not** denominator-driven
>    (`DEN:cancer` <2%, `DEN:myeloid` <10%) and **not** kinetic anti-correlation —
>    `k_CD8_death` is corr −0.065, `k_CD8_T_pro` +0.15, so they aren't even the
>    drivers, which is *why* the copula does nothing. It is a handful of **wide
>    UNANCHORED placeholder priors**:
>    - `cd8_pct` (82% of explained variance is NUM:cd8) → **`k_CD8_T_vac_pro`**,
>      corr **+0.71**, σ=1.5, **0 submodel targets**. This is the Path C in-situ
>      proliferation term added at b1f14e7 with an explicit placeholder prior.
>    - `th_exhausted_fraction` (55% NUM:cd4) → **`rho_Thexh_max`**, corr **+0.48**,
>      σ=1.5, **0 submodel targets**.
>    - `cd4_pct`/`treg_pct`/`total_til` → the IL-2 division-destiny axis
>      (`N_IL2_CD4`, `n_CD4_clones`), which **are** anchored (3 targets each) → real
>      biological spread, not a placeholder.
>
> **Confirmation the lever is real** (`scratchpad/tighten_placeholder_check.py`):
> reweighting to σ=1.5→0.5 on `k_CD8_T_vac_pro`+`rho_Thexh_max` (ESS 21%) cuts
> `cd8_pct` IQRr **25.9→8.8** (~3×, target 2.9) — removing ~2/3 of the excess. The
> residual is the anchored IL-2 axis (do NOT hand-tighten; [[feedback_no_prior_tuning]]).
>
> **New plan:** drop the qsp-inference latent-factor build entirely. Anchor the two
> placeholders to data (`k_CD8_T_vac_pro` → Lutz Ki-67-in-TLA fraction, the anchor
> already named in CLAUDE.md; `rho_Thexh_max` → a Th_exh density bound) — replacing
> a placeholder with data, not prior-tuning. Then decide whether the `cd4_pct`
> residual is genuine spread or an over-broad IL-2 division-destiny *formulation*
> (traced next). Everything below the line is the now-SUPERSEDED correlation plan,
> kept for the reasoning trail.

---

2026-07-22. This note supersedes the current-code parts of
`cd4_pct_bistability_formulation.md` (2026-06-20), which is stale in an important
way. It records (1) how the VPop feasibility diagnostic isolated the T-cell
fraction over-dispersion, (2) why the June "autocatalytic bifurcation" story no
longer describes the model, (3) why every *mechanism* lever to fix it fights
load-bearing biology, and (4) the principled fix — a declared latent-factor
correlation between proliferation and death — plus the exact prior-composition
plug-in point.

Prototype scripts (session scratchpad, not committed): `indiv_vs_joint.py`,
`purple_adjudicate.py`, `bistab_toy_current.py`, `bistab_corr_lever.py`.

## Where this came from: the individual-vs-joint feasibility partition

Fitting the VPop by reweighting the frozen cloud through the target CDFs (the PIT
machinery in `workflows/vpop_pit_fit.py`), the loop lands at aggregate PIT ~0.044
and stops improving. To decide whether that residual is the loop's fault or the
model's, each of the 49 marginals was solved *alone* (271 params free, one
observable in the loss) versus *jointly* (all 49), reweight-only, no HPC.

The headline: averaged over the 49, per-observable rms goes anchor 0.258 → joint
0.186 → individual 0.077. Individual fits are ~2.4× better than joint, and **0 of
49 reach a clean fit under the joint reweight**. That gap is the copula/shared-
weight tension, quantified: the cloud can hit most marginals one at a time; it
cannot hit them jointly with one weight vector. Bucketing (ESS floor 500 applied
regardless of rms — a target matchable only at ESS 10–50 is tail-limited, not a
shape problem):

- **TENSION (18)** — fit ~perfectly alone at high ESS, joint can't. Patients
  already in the cloud; resim/flow frees them. Not support-limited.
- **TAIL (16)** — reachable alone only by collapsing ESS to 10–250; the target
  sits in the cloud's extreme tail. Resim *toward* the region pulls them in.
- **SHAPE (15)** — high ESS, still unfit alone → the cloud can't make the shape.
  This is the genuine model-side bucket, and it is overwhelmingly **T-cell
  fraction observables** (`cd8_pct`, `cd4_pct`, `treg_pct`/`treg_fraction`,
  `cd8exh_pct`, `cd8_treg_ratio`, `total_til`) plus `collagen1` (ECM, separate).

A broad-vs-tight adjudication of the SHAPE bucket (model IQR vs target IQR, GMM
bimodality, published n, location offset) found the over-dispersion is **not
diffuse width — it is bimodality**: 12 of the 33 tension+shape model marginals are
genuinely bimodal (GMM-2 beats GMM-1 with separated modes), concentrated in the
T-cell/stromal fractions. An isolated single-pool toy (below) shows this is a
formulation property, not tumor-outcome biology.

## Why the June bifurcation story is stale

The June note diagnosed the T-pools as an **imperfect transcritical bifurcation**:
logistic self-renewal `k_pro·x·(1−x/cap)` with the in-tumor death removed, so the
attractor swings orders of magnitude as ρ = r − d sweeps through zero. That is no
longer the code. All three pools were reformulated **2026-07-13** to a saturating
(Michaelis–Menten) renewal with linear death restored (`Teff_module.m:290`,
`Th_module.m:247`, `Treg_module.m:235`):

```
renewal = k_pro * X / (1 + X/(rho_max*V_T + cell))      + linear death k_*_death
```

This genuinely **removed the bifurcation**. With a bounded (saturating) renewal
against an unbounded linear death and positive influx, `f(X)=I + rX/(1+X/K) − dX`
crosses zero exactly once — a single stable fixed point for every draw, monotone
in `k_pro`. The within-patient bistability and the quadratic-sink inversion bug
(4× k_pro → 0.78× X) are both dead.

**But it did not remove the over-dispersion**, and the toy on the *current* rate
law shows why. Sampling real anchored `r = k_pro` and `d = k_death` draws from the
cloud:

- ρ = r − d is now mildly **positive**, not straddling zero: median +0.047/+0.072/
  +0.060 for CD8/Th/Treg, P(ρ<0) = 4%/22%/16% (death-only `d`; the true drain
  stack pushes ρ down, so this is a conservative floor).
- At realistic influx (seed comparable to renewal, i ≈ 0.05), the single pool is
  **over-broad but unimodal**: IQR ratio 2.2/3.1/2.2, q95/q05 5–15. It is only
  sharply bimodal at tiny i = 0.01.

So the sharp bimodality measured in the *full model* is **not** a clean
single-pool ρ effect — it is over-broad single pools amplified into bimodality by
the fraction/ratio structure (fraction = pool/total) and pool coupling. The
correction to the June note, and to my own earlier claim this session: the current
defect is **over-dispersion (width)**, with the fixed point still swinging
smoothly from ~I/(d−r) to ~rK/d as ρ crosses zero — a steep-but-monotone transfer
function, not a catastrophe.

## Every mechanism lever fights load-bearing biology

The fixed-point level `X*(ρ)` can be flattened two ways in the mechanism, and both
override biology we deliberately model:

- **Demote renewal** (lower `k_pro` below death, so `X* ≈ I/d`): fights the Ki67
  anchor on `k_pro` *and* the cd8_fc finding that tumor CD8 is
  proliferation-dominated (`V_T.CD8 ~22× V_C.CD8`).
- **Restore influx** (open the trafficking door so `I` dominates): the CD8 door
  (`Teff_module.m:399`) is
  `q_CD8_T_in·V_T·V_C.CD8·(C²/(C²+K_C2_recruit))·(1−H_CXCL12_Texcl)·H_vasc`.
  Trafficking is gated to ~0 by CXCL12-mediated exclusion and vascular-access
  collapse — those two gates *are* the PDAC immune-exclusion phenotype. Opening
  them enough to matter (toy needed i ~ 0.3–1) overrides the defining biology of a
  cold, T-cell-excluded tumor.

The toy confirms both levers work numerically (demote r→0.5d: IQR → 1.8/1.8/1.5;
deep-fill i=1: → 1.9/2.0/1.6), but neither is a free move.

## The clean lever: correlate proliferation and death

The over-dispersion is `Var(ρ) = Var(r) + Var(d) − 2·Cov(r,d)`, and right now the
priors on `k_pro` and `k_death` are **independent** (Cov = 0). Biologically that is
wrong: activated, Ki67-high effectors proliferate *and* die faster (expansion/
contraction, AICD). Encoding that correlation shrinks `Var(ρ)` and tightens the
marginal with **medians provably unchanged, no gate opened, no proliferation
demoted**. The toy (Gaussian-copula correlation on log r, log d, marginals
preserved exactly):

| pool | corr 0 (now) | corr 0.6 | corr 0.9 |
|---|---|---|---|
| CD8 | IQR 2.23 | 1.78 | 1.50 |
| Th | 3.06 | 2.08 | 1.52 |
| Treg | 2.19 | 1.66 | 1.29 |

At a defensible moderate correlation (~0.6) the spread drops into the target-
matching range (partial, IQR ~1.7–2.1); 0.9 closes it fully but is aggressive.
This is a **virtual-population plausibility correction** — it removes the
implausible high-proliferation/low-death combinations the independent priors
happily sample — not fit-tuning.

## Root cause in prior-composition terms

The over-dispersion is an artifact of **anchoring `k_pro` and `k_death` by
separate, single-parameter submodel targets** (Ki67 for `k_pro`, its own death
anchor for `k_death`). The composed prior's correlation `R` is built
**block-diagonally per inference component** in `_write_submodel_priors`
(qsp-inference `audit/report.py:2017`): params from different inference components
are *forced to zero off-diagonal correlation*. Separately-anchored ⇒ separate
components ⇒ zeroed off-diagonal ⇒ `Var(ρ) = Var(pro) + Var(death)`, inflated. The
correlation isn't missing because we forgot to assume it — it is missing because
nothing jointly constrains the pair.

## Two principled homes

1. **Best (data-derived): a joint kinetic submodel target.** A dynamic
   2-parameter submodel — effector expansion/contraction, `dN/dt =
   k_pro·N/(1+N/K) − k_death·N (+ influx)` under an antigen pulse — fit to a
   proliferation-then-contraction timecourse. The joint likelihood pins the *net*
   rate ρ (a ridge along nearly-constant ρ = a positive pro/death correlation with
   low Var(ρ)), and it composes into `R` at runtime exactly like the existing ~45
   submodel-coupled pairs. This is where this class of correlation is *supposed*
   to come from. Deferred — an extraction question (is there an expansion/
   contraction timecourse per pool, or one representative CD8 curve?).

2. **Interim (assumed): a declared latent-factor structural prior.** A per-patient
   "activation intensity" latent loading positively on each pool's proliferation
   and death. Guardrails that keep it honest: set the loading from *biology* (a
   citation for the coupling magnitude), **not** by tuning it until the marginal
   matches; accept the partial tightening a defensible correlation buys; and mark
   it `status: interim` so it stays a stand-in for the data-derived target above,
   not a permanent assumed number.

## Plug-in point for the latent factor

`R` comes entirely from `submodel_priors.yaml`'s `copula.correlation`, which
`load_composite_prior_log` (qsp-inference `priors/copula_prior.py:281`) reads
verbatim. So the factor composes in at regen time and nothing downstream changes:

1. **Schema** (`submodel/parameter_groups.py`): add a `LatentFactor` model +
   `latent_factors: list[LatentFactor]` on `ParameterGroupsConfig`. Validators:
   loaded params exist, `|λ|≤1`, induced `|ρ|<1`, warn if a loaded pair already
   shares one inference component (redundant).
2. **Writer** (`_write_submodel_priors`, already receives the full config): after
   the block-diagonal correlation matrix is assembled and before the PSD
   projection/write, overlay each factor's rank-1 off-diagonal `ρ_ij = λ_i·λ_j`
   onto the loaded pairs. This is a **deliberate, declared exception** to the
   block-diagonal forced-zero — the factor asserts a real (assumed) cross-component
   dependency the RNG-artifact argument does not apply to.
3. **Promotion wrinkle:** of the six params, `k_CD4_death` is CSV-only — not in the
   copula block (0 hits in `submodel_priors.yaml`; the other five are present). A
   loaded-but-absent param must be promoted into the copula block (its CSV
   log-normal marginal + a row/col) before it can carry the correlation. The
   writer should handle this generically.
4. **Downstream unchanged** — `copula_prior.py` already eigen-clips to PSD, so a
   mild overlay is safe. Regenerate via `scripts/regen_submodel_priors.py`; the
   declaration lives in `submodel_config.yaml` (source), never in the artifact.

Repos touched: qsp-inference (schema + writer — has CI, needs a test) + this repo
(the declaration) + a regen.

## Draft declaration

Target pairwise ρ ≈ 0.6 → equal loadings λ = √0.6 ≈ 0.775. Appended to
`submodel_config.yaml`:

```yaml
latent_factors:
  - factor_id: CD8_activation_turnover
    status: interim   # placeholder for a data-derived joint expansion–contraction target
    description: >-
      Per-patient CD8 activation intensity couples proliferation and death:
      Ki67-high effectors also die faster (expansion/contraction, AICD).
      Magnitude set from biology, NOT tuned to the marginal. Cite: <ref TO ADD>.
    loadings: {k_CD8_T_pro: 0.775, k_CD8_death: 0.775}
  - factor_id: Th_activation_turnover
    status: interim
    description: >-
      Same coupling for the Th pool. NOTE: k_CD4_death is CSV-only and must be
      promoted into the copula block to carry this.
    loadings: {k_Th_pro_tumor: 0.775, k_CD4_death: 0.775}
  - factor_id: Treg_activation_turnover
    status: interim
    description: >-
      Same for the Treg pool.
    loadings: {k_Treg_pro_tumor: 0.775, k_Treg_death: 0.775}
```

For a 2-param factor this is mathematically a declared pairwise correlation; the
factor wrapper buys the name, rationale, config home, and future extensibility (a
shared cross-pool activation axis). ρ = 0.6 is a placeholder pending a citation.

## Scope boundary and open items

- This tightens the over-**broad** T-pool marginals. The bimodal-from-coupling
  remainder (fractions/ratios/tumor-outcome) may not fully resolve — it is not
  "fixes all 12." Some of that remainder could be legitimate responder/
  non-responder structure; a tumor-outcome split check would separate bug from
  biology, and was deferred.
- Several SHAPE/TENSION targets are small-n single-study IHC where the *target* is
  tight (model narrower than, or comparable to, an n=8–16 published spread) — those
  are target-side (widen/accept), not model over-dispersion.
- No code written yet. Next: either implement the qsp-inference schema + writer
  (+ k_CD4_death promotion + test), or scope the joint-kinetic extraction (home 1).
```
