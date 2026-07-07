# Reparameterized hierarchical inference — build spec

## What this changes and why

The current hierarchical runner (`workflows/hierarchical_runner.py`) infers a
population center and spread for each of the 262 parameters *independently*:
`log θⱼ ~ Normal(μⱼ, ωⱼ)`. We spent a long diagnostic arc establishing that the
per-parameter spreads `ωⱼ` are not individually identifiable from cohort
`[median, IQR]` summaries — only ~3 recover. The information about spread lives
in a handful of *combination directions* (MDSC recruit/death balance, macrophage
abundance/turnover, vascular tone, IL-2/Mac coupling, CAF/stroma, DC access), not
in any single parameter.

The fix is a change of coordinates. Rotate the log-parameter spread into the
eigenbasis of the simulator's Fisher information, infer the spread only along the
~15 directions the data can actually see, and let the sloppy complement keep its
prior spread. This is the QR / likelihood-informed-subspace trick, plus a
truncation. It does not add information — recovery stays ~0.5–0.6 per direction —
but it makes the inference well-posed, produces an honest *correlated* virtual
population, and stops the NSF from hallucinating structure in directions the data
can't constrain.

Key established facts this rests on (all in the scratch diagnostics + memory):

- The eigenbasis is a genuine multi-parameter structure: ~11 strong / ~18
  marginal identifiable directions, PR 1.5–7.5, mechanistically coherent.
- The rotation is exact and lossless (orthonormal V); it introduces zero
  uncertainty. The ~0.5 ceiling is the intrinsic data information, not the
  rotation.
- The identifiable subspace is stable to ~0.9 at the real data operating point
  (x_obs-localized vs global alignment 0.85–0.92 for K=10–20); only the top-5
  reshuffle within near-degenerate clusters, so treat the top ~15 as a
  *subspace*, not as individually meaningful axes.
- The data caps at `[median, IQR]` anyway — richer summaries buy ~+0.1 R² and no
  new directions, and no target published more than median+IQR. So median+IQR
  stays the summary; the lever is the reparameterization, not the summary.

## The population model

Keep the center per-parameter, reparameterize only the spread:

```
log θ  ~  Normal(m, Σ),   Σ = V diag(σ²_u) Vᵀ
```

- `m` — per-parameter center (262-vector), handled as today.
- `V` — the x_obs-localized simulator eigenbasis (262 × 262 orthonormal),
  precomputed offline.
- `σ_u` — per-direction spread (262-vector). Top-K (≈15) are inferred; the rest
  are **marginalized** over their prior `σ_u_prior,k = std over prior draws of
  (V[:,k] · log θ_prior)` — redrawn per-cohort from `LogNormal(log σ_u_prior,k,
  τ_ω)`, *not* pinned at a point and *not* added to φ.

Draw for one patient: `log θ = m + V (σ_u ⊙ z)`, `z ~ N(0, I)`. The sloppy
directions still carry full patient-level spread (their prior magnitude enters
every cohort and every virtual patient), so virtual patients keep full 262-dim
spread — data-anchored along the top-K axes, prior-wide elsewhere, and
*correlated* (Σ is non-diagonal in parameter space by construction). Because the
sloppy magnitudes are redrawn per-cohort rather than fixed, the NPE *integrates
out* (marginalizes) sloppy-spread uncertainty rather than conditioning on a
point estimate — the honest treatment, and the top-K posterior comes out
appropriately (slightly) wider for it.

We impose diagonality only in u-space (no cross-direction covariance). That is
imposed exactly where it's safe: the top-K stay inside the flow so it can still
learn residual dependence among them; the strict-diagonal assumption bites only
on the sloppy complement, which sits at ~prior regardless. Off-diagonal u-terms
are a possible Phase 2, not needed now.

## Precompute artifact: `eigenbasis.npz`

A new offline script — `scripts/compute_eigenbasis.py` — produces the basis so
the runner never has to touch the 30k pool. It is the reparameterization's
analog of the PRCC ranking CSV. Logic is exactly the scratch
`sim_jacobian.py` + `localize_at_obs.py`:

1. Load the test-stats pool (real simulator output; the Jacobian is emulator-free
   — it's a weighted linear fit of `asinh(obs)` on `log θ` over pool rows).
2. Operating point = mean of `figures/sbi_stage2_current/posterior_samples.csv`
   in log-space; fit the Jacobian with a Gaussian kernel weighting toward it
   (ESS ≈ 20k at bw_mult 0.25 — plenty).
3. Build the cohort ω-Fisher analytically via the delta method
   (`M_ik = J_ik² / ‖J_i‖`, whitened by the finite-N IQR sampling noise
   `0.157·ω₀·‖J_i‖` plus a model floor), eigendecompose `MᵀΣ⁻¹M`.
4. Save `{ V (262×262), eigenvalues, param_names (order), operating_point,
   sigma_u_prior (from prior draws), provenance }`.

Store `param_names` in the artifact; the runner reindexes `V`'s rows to its own
param order by name and asserts full overlap. Recompute the artifact whenever the
pool, the stage-2 promotion, or the param set changes.

## Runner changes (`hierarchical_runner.py`), function by function

Gate everything on a new `cfg.reparameterize` flag; when false the existing
per-parameter path runs unchanged. New/changed pieces:

- **`_load_eigenbasis(path, param_names) → (V, sigma_u_prior, dir_labels)`** —
  new. Loads the npz, reindexes rows to `param_names`, keeps top-K columns
  (`cfg.n_eigen_directions`, default 15) as the inferred set and the rest as
  frozen. `dir_labels` name the directions (`dir00…`) for diagnostics.

- **`_draw_logtheta(mu, sigma_u_full, V, z)`** — new shared helper implementing
  `log θ = mu + V (σ_u ⊙ z)`. Used by both the initial cohort draw and the
  restriction resampler so they stay consistent (the current code draws
  per-parameter in two places; both must move to the covariance draw).

- **`_build_hyperprior` → reparam variant** — μ block unchanged (per-param
  `Normal(csv_mu, τ_μ)`). ω block replaced by K direction spreads
  `LogNormal(log σ_u_prior,k, τ_ω)`. NPE prior mirrors in `(μ, log σ_u)` space.
  φ dimension becomes `n_infer_mu + K` instead of `2·n_infer`.

- **cohort draw (step 2)** — draw `z ~ N(0,I)` shape `(C, K_patients, P)`; build
  `sigma_u_all` per cohort = inferred top-K from the hyperprior, sloppy rest
  redrawn per-cohort from `LogNormal(log σ_u_prior, τ_ω)` (marginalized, not in
  φ); call `_draw_logtheta`. `phi_np` becomes `[mu_all[:, infer_idx], log σ_u_topK]`.

- **`_restriction_resample`** — redraw rejected patients via `_draw_logtheta`
  from their cohort's `(m, σ_u)` instead of the per-parameter `exp(normal(μ,ω))`.

- **posterior → VP (steps 7–8)** — `post_phi` yields `(μ, log σ_u_topK)`.
  Reassemble full `σ_u` (inferred top-K + sloppy drawn from prior per draw), then
  generate VPs with `_draw_logtheta`. VPs come out correlated; the θ-per-parameter
  CSV format is unchanged.

- **recovery / SBC (steps 6, 6b)** — ω-block labels become `logsigma_dir00…`
  (direction spreads) instead of per-parameter. Expect top-K recovery ~0.5–0.6
  and flat SBC ranks. Also save the realized VP parameter covariance so the
  correlation structure (e.g. MDSC recruit↔death) is inspectable.

- **saves** — `posterior_hyperparameters.csv` carries per-param μ + per-direction
  σ_u; add `virtual_patient_covariance.csv` (or the (V, σ_u) needed to
  reconstruct Σ) for reproducibility.

## Config knobs to add (sbi_runner / cfg)

- `--reparameterize` (bool, default off) — toggle the whole path.
- `--eigenbasis-path` (path to `eigenbasis.npz`).
- `--n-eigen-directions` (int, default 15) — the top-K inferred spread axes.

`--npe-model` already defaults to `nsf` (runner line ~465), which is the
recommended estimator here: rotate away the correlations, then let the splines
fit the now-roughly-independent, non-Gaussian per-axis marginals. Keep it
regularized (bins/transforms modest) to avoid spline overfitting on limited
cohorts.

## On fusing with the stage-2 posterior (why μ stays on the raw prior)

An earlier draft proposed centering the μ hyperprior on the flat stage-2
posterior mean. **Dropped — it double-dips the median information.** Stage-2 was
fit by conditioning on the observed target medians; centering μ there and then
conditioning the hierarchical NPE on those same medians uses that data twice
(empirical-Bayes-style), understating μ uncertainty on the identified
combinations. It's also nearly a no-op for the unidentified μ, since stage-2
couldn't move those either (they ride ≈ the raw prior). So μ keeps the raw
composite-prior center.

The principled way to actually use stage-2 — deferred as a follow-up, not in this
build — is a **fully sequential fusion**: take μ from the stage-2 posterior as a
genuine prior and condition the hierarchical step *only on the IQR* (the new
information), not the medians again. That uses each datum once —
`p(θ | x_median, x_iqr)` with the median entering via the stage-2 prior and the
spread via the hierarchical likelihood — and dissolves the "262 under-determined
μ" problem: stage-2 owns the center, the hierarchical step owns the spread. It's
a real refactor (drop the median half of the conditioning vector; stop inferring
μ hierarchically), so decide on it after the spread side is validated against the
real simulator.

## Validation / acceptance

Run the reparameterized path and check:

1. **SBC calibrated** on the direction spreads — flat rank ECDFs (KS p>0.05 for
   most `logsigma_dirNN`). This is the arbiter: flat = honest, ∪ = the flow
   over-concentrated.
2. **Recovery** of the top-K direction spreads ≈ 0.5–0.6, matching the offline
   `eigen_recovery` diagnostic. A big gap means a wiring bug.
3. **Sloppy directions ride the prior** — their posterior σ_u ≈ σ_u_prior (no
   spurious contraction).
4. **VP correlation structure** shows the expected mechanistic pairings (MDSC
   recruit↔death, Mac abundance↔turnover co-vary; random pairs ~0).

## Scope

In scope now: spread reparameterization (Σ = V diag(σ²_u) Vᵀ, top-K inferred,
sloppy marginalized over prior), the precompute artifact, NSF estimator, the four
validation checks. μ keeps the raw composite-prior center.

Deferred: fully-sequential fusion with stage-2 (μ from stage-2 prior, condition
hierarchical on IQR only — the non-double-dipping way to inject the calibration);
reparameterizing the *center* μ into the eigenbasis; inferring off-diagonal
u-covariance; richer-than-IQR summaries (shown not worth it on the data side);
acquiring spread for the 22 center-only targets (data work, separate track).
