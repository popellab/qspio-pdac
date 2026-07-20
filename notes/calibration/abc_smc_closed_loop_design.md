# Closed-loop (ABC-SMC) calibration for the PDAC VPop

**STATUS (2026-07-17).** Design proposal, not yet built. It formalizes and automates
the manual "tweak priors / tweak mechanisms / re-run" loop we have been running by hand,
and it is the natural iterated form of the one-shot prevalence-weighting VPop adopted in
`unit_panel_spread_design.md` §13. Nothing here changes the VPop *objective* (§13.6); it
changes how many times we go around, and it adds a principled front door (§0) for the case
where the prior itself is wrong.

Related: `unit_panel_spread_design.md` (§13 top-down reframe, §13.7 identifiability),
`project_cd8_driver_is_supply_plus_killing` (the coupling that motivated this),
`feedback_no_prior_tuning` (only widen or fix forward models — the core discipline here),
`project_submodel_priors_are_sem`, `feedback_reachability_not_prior_coverage`.

---

## Why this exists

Our one-shot pipeline is: draw θ from the composed prior, simulate the cloud on HPC,
filter for plausibility, fit prevalence weights to match the observed across-patient
marginals. When the weighting can't reach the data, we stop, stare at the marginals,
nudge a prior or a mechanism by hand, and re-run. That hand-loop is a low-throughput,
undisciplined adaptive-importance-sampling scheme with no stable target — which is
exactly why it never *settles* (every manual nudge moves the target, so there is
nothing to converge to). This document makes the loop explicit, gives it a fixed target
so it can converge, and separates the three things the hand-loop was doing at once:
adapting *where we sample* (fine, automate it), *widening* a prior that was too sure of
itself (fine, semi-automate it), and *re-centering / re-extracting* a prior that is
wrong (dangerous, gate it).

---

## 0. The one distinction everything hangs on: target vs. proposal

- **Fixed forever:** the composed prior π(θ) (`load_composite_prior_log`), the
  restriction classifier, the observed marginals x_obs (per target, via
  `build_bootstrap_samples`), and the VPop objective (max-entropy weights matching the
  marginals). **The target does not move.**
- **Adapts each round:** the proposal q_t(θ) — the distribution we actually draw from —
  and the per-marginal matching tolerance ε_t.
- **The correction that keeps it honest:** every draw carries a base weight
  `b_i = π(θ_i) / q_t(θ_i)`. The prior sits in the numerator (fixed); the proposal in the
  denominator (adapts). This is what lets the proposal wander toward the data while the
  *estimated population stays anchored to the honest prior*. Our current run is exactly
  round 0: q_0 = π, so b_i ≡ 1.

If you ever let q_t leak into the *target* — i.e., use round t's data-informed result as
round t+1's prior — you are re-using the data as both prior and likelihood. The posterior
tightens every round from nothing but re-injected data, the UQ becomes a fiction, and the
loop has no fixed point. Don't. The only sanctioned ways to change the *prior* are in §1,
and they are deliberate, out-of-loop, and evidence-gated.

---

## 1. Step zero: prior criticism and repair

Sometimes the fit fails not because the proposal hasn't found the mass, but because the
prior is wrong — too tight (excludes the true region), mis-centered, or built on a
submodel target that used the wrong data or the wrong forward model. The loop must
**detect** these and route them to the right repair, without silently "fixing" the prior
by fitting it to the data.

### 1.1 Two failure modes that look identical and demand opposite responses

A marginal we can't match at round 0 is one of:

- **Proposal hasn't arrived** — the prior *can* reach the data at some plausible θ, we
  just haven't sampled there. → the loop's job (§3). Prior stays fixed.
- **Prior is wrong** — the prior assigns ~no mass to the region the data needs. → §1
  repair. Prior changes.

These are separated by **reachability, not coverage** (`feedback_reachability_not_prior_coverage`):
don't ask "is the observed marginal inside the prior cloud" (coverage), ask "can the model
*reach* the observed value at *any* plausible θ" (reachability). A targeted reachability
probe — push the handful of mechanistically-relevant parameters to their physiological
limits and see whether the observable can get to x_obs at all — distinguishes them:

- reachable but the prior doesn't sample there → **prior too tight or mis-centered** (§1.3);
- not reachable at any plausible θ → **structural** (mechanism revision, §4), not a prior
  problem at all.

### 1.2 Detection diagnostics (automatic, every run)

1. **Round-0 prior-predictive coverage.** For each marginal, where does x_obs sit in the
   prior-pushforward cloud? Deep in the tail or off the edge → prior-coverage failure on
   that axis. (This is `support_deficient` evaluated against π at round 0, before any
   adaptation.)
2. **Per-direction prior–data conflict.** As the loop runs, watch where the weighted
   proposal wants to sit relative to π on each *active* direction. Systematic drag to the
   edge of π (posterior mean > ~2 σ_prior from the prior mean, or most posterior mass in
   π's tail) = the data wants a value the prior calls implausible. Flag it with: the
   parameter, the severity, and whether it is **too tight** (symmetric tail-starvation —
   right center, wrong spread) or **mis-centered** (one-sided drag — wrong center).
3. **Submodel-target localization.** The composed prior is π = CSV marginals × submodel
   posteriors (copula). When a conflicted parameter is submodel-anchored
   (`source_targets` non-empty in `submodel_priors.yaml`), trace it to the target YAML.
   A confidently mis-centered submodel marginal is the fingerprint of a bad extraction —
   wrong data (e.g. a memory-CD8 rate standing in for an effector rate — the Akondy trap),
   wrong forward model, or just a noisy estimate. **The loop can localize to the culprit
   target; it cannot tell those three apart — a human reads the YAML.**

### 1.3 The repair asymmetry: widen freely, re-center never (in-loop)

This is the rule that lets §1 coexist with the fixed-target discipline of §0.

- **Widening is safe and may be semi-automatic.** Inflating a prior's σ only ever *removes*
  false confidence; it cannot inject information or manufacture a fit, so it does not
  double-dip. When a parameter is flagged **too tight** and the value is **reachable**, the
  loop may inflate its σ — but only far enough to restore reachable coverage, and it should
  log every widening with the reason. Prefer a *structural* justification for the width over
  a data-driven one (see §1.4).
- **Re-centering is not safe and is never in-loop.** Moving a prior's center toward the
  calibration data is the double-dip. When a parameter is flagged **mis-centered**, the loop
  **flags and localizes** it but does not move it. The center only moves out-of-loop, and
  only on evidence *independent of the calibration data*: a re-read literature anchor, a
  corrected forward model, a different (correct-phenotype) data source. This is the
  operational meaning of `feedback_no_prior_tuning` ("only widen, or fix forward models")
  and `feedback_submodel_targets_are_data` (a submodel target is data to re-examine, not a
  knob to turn).

Mnemonic: **widening admits uncertainty; re-centering asserts it.** The loop is allowed to
admit, never to assert.

### 1.4 The structural widening we already know we owe (do this before round 0)

Our submodel-target posteriors give a defensible *center* but a standard-error-of-the-mean
*width* (`project_submodel_priors_are_sem`). SEM is the wrong width for a *population* prior
— it is the uncertainty in the mean of a sample, not the spread across patients. So a
legitimate, non-double-dipping, do-it-up-front widening is to inflate every SEM-derived σ
to a population-spread scale on the *structural* argument that SEM ≠ population SD. This is a
§1.3 widening with a structural (not data) justification, and it is probably the single
highest-value step-zero action for us: it is very likely why round 0 looks support-deficient
on axes the model can actually reach.

### 1.5 Output: a repair queue that feeds the extraction pipeline

Each run emits a triage, not just a VPop:

- **widen-these** — params auto-widened (with reasons and amounts) this run;
- **re-extract-these** — submodel-anchored params in mis-centering conflict, queued to
  `notes/targets.csv` / the staged-extraction pipeline with the conflict evidence attached
  (which observable, which direction, how severe);
- **structural-these** — marginals unreachable at any plausible θ → mechanism revision (§4).

The loop thus closes not only on the parameters but on our own prior-building process:
persistent conflict on a submodel anchor is a standing signal that its extraction needs a
second look.

---

## 2. The per-round loop

For round t = 0, 1, 2, …:

1. **Draw & simulate.** Sample N ≈ 10k θ from q_t; run the HPC fan-out (5 scenarios, shared
   θ draw). Round 0 reuses the existing pool.
2. **Filter.** Restriction classifier at 0.5 → the plausible cloud.
3. **Base-weight.** b_i = π(θ_i) / q_t(θ_i). Round 0: b_i ≡ 1.
4. **Fit the VPop.** `fit_prevalence_weights` with b_i as the *reference measure*
   (max-entropy relative to the base weights, not uniform-over-the-cloud) and each marginal
   matched to within tolerance ε_t → prevalence weights w_i.
5. **Diagnose.** ESS, per-marginal TV, `support_deficient` set, `marginal_centering` — all
   already computed by `run_vpop`. Plus the §1.2 prior-conflict monitor.
6. **Adapt** → q_{t+1} (§3), and apply any §1.3 widenings.
7. **Stop?** (§4) else t ← t+1.

---

## 3. The adaptation rule — two signals, not one

Re-centering on the high-weight draws alone is not enough; it fixes ESS but not a marginal
the cloud never reached. Two distinct signals per round:

- **Signal A — re-centering (cures low ESS).** Fit a Gaussian (or 2–3-component mixture) in
  log-θ **on the active subspace only** (the ~10–15 identifiable directions: the PRCC set ∪
  the coherent-corner params — currently `k_CD8_T_pro, k_Treg_CD8_exh, q_nCD8_LN_in,
  k_IL2_sec, k_Th_pro_tumor, …`), weighted by w_i. This moves proposal mass to where the
  good patients are.
- **Signal B — support-extension (cures support-deficiency).** For each still-deficient
  marginal, push the proposal mean along the θ-direction that drives that observable toward
  its observed value — which is exactly the `marginal_centering` / coherent-corner shift
  table (CD8 density deficient ⇒ shift `k_CD8_T_pro↑, k_Treg_CD8_exh↓, k_Th_pro_tumor↓`) —
  and inflate variance along that direction so the next cloud actually samples out there.

Then **defensive-mix and freeze:** q_{t+1} = (1−α)·[adapted on active dims] + α·π, with
α ≈ 0.15, frozen dims held exactly at π. The α-mixture guarantees we never lose prior
support or collapse to a point. **Adapt only the active subspace** — adapting all 268
dimensions re-inflates the curse of dimensionality that the low effective dimension is what
saves us from.

**Tolerance schedule.** Never force-match a support-deficient marginal — that is what wrecks
ESS. Keep ε loose on deficient marginals (let Signal B try to reach them); tighten ε only on
now-well-supported marginals, ratcheting toward each marginal's **data-noise floor** (its
bootstrap CI width). Stop tightening at the floor — below it you are fitting noise.

---

## 4. Stopping — and the structural verdict falls out of the geometry

Stop when every non-structural marginal is matched within its data-noise floor, ESS has
stabilized above a floor, and the `support_deficient` set has emptied or converged to a
stable residual. Two terminal cases, both informative:

- **Converged, no residual support-deficiency** → we re-centered our way to a valid VPop;
  it was a prior-location problem, mechanism was fine.
- **Stalled: a proposal mean pinned against a physiological cap** (e.g. `k_CD8_T_pro` at the
  Ki67 ceiling) while its marginal still misses → structural wall. The posterior piles
  against the boundary (a censored posterior), and *that pile-up is the verdict*: mechanism
  revision is required and the loop names which lever capped out. This is the signal we were
  hand-hunting for across all those manual rounds, now read straight off the particle
  geometry rather than inferred.

---

## 5. UQ: the bootstrap outer loop, and the three layers not to conflate

Three sources of uncertainty, with different behavior — do not report one as another:

1. **Monte Carlo / sampling error** — how well the finite cloud approximates the target.
   This is ESS; it **shrinks with more sims**. Least interesting. Measure it by repeating the
   final round with fresh *simulation* seeds.
2. **Deconvolution / identifiability uncertainty** — how many *different* VPops match the
   observed marginals (the §13.7 non-identifiability; deconvolution is ill-posed). This is
   the load-bearing UQ and it **does not shrink with more sims** — only with more real
   patients, tighter data, or joint (correlation) constraints. Get it by **bootstrapping the
   observed patient data** (`build_bootstrap_samples`) and re-solving the weights (step 4) on
   the **final cloud** for each bootstrap b = 1…B (~200). No re-simulation per bootstrap —
   the expensive cloud is amortized; only the weighting re-runs. (Caveat: check each
   bootstrap for support-deficiency; the few that go deficient need a re-sim.) Report VPop
   summaries as **median ± envelope across b**. This envelope is the honest answer to "which
   populations are consistent with the data," and it is the number most QSP VPop papers omit.
3. **Structural / model uncertainty** — whether the mechanism is even right. Not a
   probability; it is the §4 stall verdict and the §1.5 structural queue.

The failure mode to avoid: a tight ESS with a big sim budget tells you the cloud approximates
*a* VPop well and says nothing about how many *other* VPops fit equally well. Low Monte Carlo
error is not a pinned-down population.

---

## 6. Engineering: what we reuse, and the one real lift

- **Reuse as-is:** composed prior, restriction classifier, `fit_prevalence_weights`, the
  `run_vpop` diagnostics, `build_bootstrap_samples`, the HPC fan-out.
- **The one real lift:** a "**simulate *these specific* θ**" entry point on the fan-out.
  Today `sbi_runner` draws θ from the prior internally; the loop must inject an
  externally-drawn θ matrix (q_t's draws). The pool / `theta_pool` layer already simulates a
  given θ block, so this is mostly rewiring where θ comes from — but it is the gate to
  everything else and should be scoped first. Note it also changes pool identity (θ no longer
  prior-hashed) — reuse the θ-hash pinning we already needed for the CD137 run.
- **New code, small:** (a) `fit_prevalence_weights` accepting a base-weight reference
  measure; (b) the proposal builder (weighted Gaussian-mixture on the active subspace +
  defensive mix + the Signal-B shift); (c) the round controller + tolerance schedule; (d) the
  §1 prior-conflict monitor + widen-and-log + repair queue; (e) the bootstrap wrapper.

---

## 7. The correctness lynchpins

1. **Prior fixed, only the proposal moves** — carried by the π/q_t base weight. The one
   discipline the manual loop violated; the reason "the posterior" is well-defined despite
   round-to-round motion.
2. **Widen freely, re-center never (in-loop)** — §1.3. Widening admits uncertainty and
   cannot double-dip; re-centering asserts it and does. Re-centering / re-extraction is
   out-of-loop and evidence-gated.
3. **Adapt only the active subspace** — freeze the ~250 unidentifiable dims at π.
4. **Never force-match a support-deficient marginal** — leave it slack; if Signal B can't
   reach it, that is the structural verdict, not a fit to grind harder on.
5. **UQ = bootstrap the data, not the seeds** — the number that matters doesn't shrink with
   compute.

---

## 8. What this gives up (state it plainly)

- **Output-fit ≠ parameter truth** (§13.7, restated). A converged loop that matches every
  marginal can still sit on biologically wrong θ; the corner it lands in needs a mechanistic
  sanity check, not just a good ESS.
- **The loop cannot root-cause a bad submodel target** — it localizes the conflict to a
  specific extraction; whether that extraction failed on data, phenotype, or forward model is
  a human read of the YAML (§1.2).
- **Re-simulation cost.** Each round is an HPC fan-out. The tolerance schedule and active-
  subspace restriction keep the round count small, but this is not free the way one-shot
  reweighting is. The bootstrap UQ, by contrast, is nearly free (re-weighting only).
- **Deconvolution ill-posedness is not removed, only quantified.** The bootstrap envelope
  reports how under-determined the VPop is; it does not make it determined. Tightening it
  needs joint (correlation) output constraints — the deferred §13.3/§13.4 work — not more
  rounds.
