# Getting the hand-tuning out of the calibration loop — a redesign

*2026-07-23. Prompted by the right question: if we trust the mechanism and the
priors, calibration should fit the VPop (or the median patient) automatically —
so why are we hand-pinning σ's, hand-relocating proposals, and cranking cap
values? This note separates what genuinely can't be automated (it's science, not
tuning) from what we've been doing by hand that shouldn't be, and sketches the
re-architecture against the current stack. Two Explore passes mapped the code;
file:line refs below are from those.*

## The one-sentence diagnosis

**A single `GaussianCopulaPrior` object is playing three roles it should not be
playing at once**, and every "hand-tuning" pain we have is a consequence of that
conflation. The three roles:

1. **The proposal** — the distribution the training θ are drawn from
   (`theta_pool.py:170-195`, `load_composite_prior_log` / `load_overlay_prior_log`).
   Its job is *computational*: cover where the posterior might live, keep ESS up.
2. **The prior in the NPE loss** — handed to `NPE(prior=...)`
   (`sbi_runner.py:1543`). Its job is to define *which posterior* the flow learns.
3. **The population distribution** — for a VPop, the prior's per-parameter spread
   *is the population spread we report*.

Today these are the *same object*. So when we widen it for coverage (role 1) we
over-disperse the VPop (role 3); when we narrow it to fix the VPop we starve
coverage; and the σ-overlay (`vary_policy`) narrows *both proposal and prior in
lockstep* (`copula_prior.py:477-540`), which is why pinning the tail for role 3
also reshapes role 1. There is no seam to pull them apart at.

Separate the three and almost all the hand-work either disappears or turns back
into what it always was — building the prior from external data, which is science.

## Why "just go wide" backfires (we already ran the experiment)

The σ1.5 placeholders *were* a wide proposal. The result (see
`vpop_overlay_resim_centering_clusters_2026-07-22.md`): inter-patient IQR ratios
25.9× vs a target 2.9×, a VPop that "covered" every target only because a wide
cloud covers everything for free — masking the mis-centering underneath. And in
194-D the plausible region is a thin sliver, so a globally-wide proposal puts
almost no samples where the data lives (the ESS-0.4%-even-for-a-perfect-model
wall). Going wide *as one object* is exactly the failure mode. The instinct is
right only for **role 1**, and only if role 1 is a *separate* object from role 3.

## The wall that stays no matter what: identifiability

~8 of ~235 params are identifiable on this map (`run_config.py:94` estimator
note). For an **unidentified** parameter the posterior ≈ the prior and the
population spread ≈ the prior spread — the data has nothing to say. So for the
~150 degenerate params **the prior IS the answer**, and it must come from
*outside* the calibration data (literature anchors, mechanism). No sampler
invents it; TSNPE, hierarchical Bayes, adaptive IS all hand back the prior on a
degenerate direction. This is why the anchoring work (submodel targets, derived
priors) is *not tuning* — it is the external-information half of the model, and
it is irreducible. The redesign's job is to stop us doing the *other* things by
hand, and to make the anchoring the only manual surface.

## The redesign: three objects, not one

### π — the anchored prior / population base (the science layer)
Built from submodel targets + derived priors + declared assumptions. Widths come
from each anchor's uncertainty (`observed_distribution`), never a guess. This is
the `submodel_priors.yaml` + `derived_priors.yaml` + CSV stack we already have.
**Not touched inside the loop.** This is the surface where hand-work is legitimate.

### π̃ — the proposal (computational, adaptive)
Starts wide *on the identified directions only* (widening a degenerate direction
buys nothing but ESS cost), then is **refined automatically by TSNPE truncation**
toward the reachable / high-posterior region across rounds. Replaces both the
hand-pinned `vary_policy` proposal and the hand-relocated `recenter_smc`
moment-match. **π̃ is the only auxiliary distribution** — there is deliberately *no*
separate "biological envelope" object. The hard admissible domain (positivity via
the log transform, fractions in [0,1] via logit, first-principles ceilings) already
lives in the parameter transforms and is physics, not a knob; the *reachability*
question the labeler needs ("could any physical θ produce `x_obs`?") is answered by
the sampler pointed at `x_obs`, not by a hand-drawn box (see the labeler, step 3).

### (μ, ω) — the population, inferred not set
For a VPop the width should be **inferred where there's signal** and fall back to
π's anchored σ where there isn't. `hierarchical_runner.py` already does this
(amortized (μ, log ω) NPE, ω genuinely inferred, `_build_hyperprior_reparam`
:360, per-target-n emulator path). Promote it from gated side-path to the VPop
generator.

### Why the three reinforce each other (this is the crux)
Decoupling π̃ from π *alone* is ESS-costly: reweighting a wide π̃ to a narrow π by
`w = π/π̃` blows up on degenerate directions (it's just importance sampling from
wide to narrow). **TSNPE truncation is what makes the decoupling cheap**: after a
few rounds π̃ has been truncated down to ≈ the posterior support, so `w = π/π̃`
is evaluated over a *concentrated* region and the ESS is fine. And the weight
itself is already a one-liner — `GaussianCopulaPrior.log_prob` is fully
implemented (`copula_prior.py:181-215`), so the weight is
`w = exp(π.log_prob(θ_log) − π̃.log_prob(θ_log))` in log-θ space — no new math.

**Correction (2026-07-23, on building it):** an earlier draft of this note claimed the
TSNPE truncation normalizer had to be added back. It does not. A truncated proposal has
density `π̃_base(θ)·1[θ∈S] / Z` with `Z = P_{π̃_base}(S)`, and `Z` does not depend on θ —
so under *self-normalized* importance weights it cancels exactly, and evaluating
`log_prob` on the untruncated base object is correct, provided every reweighted sample
was drawn from the truncated proposal and therefore lies in `S`. The normalizer would
matter only for an absolute density comparison across rounds or a marginal-likelihood
estimate, neither of which we compute. The real correctness risk turned out to be
elsewhere: **parameter misalignment** between two independently-built priors, which
yields finite, plausible-looking, uniformly wrong weights — so the implementation
checks names and ordering rather than assuming them. Landed as
`qsp_inference.inference.importance` (qsp-inference #64). Two further consequences: (1) the reweight
ESS is cheap only when the data and the anchor π *agree* — under prior-data conflict
the posterior sits in π's tail and `w` collapses, but that low ESS is a *downstream
compute symptom of an already-detected conflict* (caught in observable space, step 2
of the labeler), **never a diagnostic we read**; (2) reporting "under π" is what we
want in the *consistent* case — in the *conflict* case the collapsing ESS is telling
us to fix the anchor or the mechanism, not to reweight harder. Hierarchical (μ, ω)
then sits on top to turn the median-patient posterior into a population with an
*inferred* width.

## Two targets, handled differently

The question named both — "for a vpop or against the median patient" — and they
are genuinely different problems:

- **Median patient**: condition on x_obs (the target medians), TSNPE-refine π̃
  toward the posterior, report under π via the importance weight. This is the
  *clean* automated case and the cheapest to ship — the substrate is already in
  the flat runner (`sbi_runner.py:1778` is literally the TSNPE recipe:
  `append_simulations(theta_keep, x_keep, proposal=prior_normal,
  force_first_round_loss=True)`).
- **VPop**: the target is a *distribution*, not a point, so TSNPE-on-one-x_obs
  doesn't directly apply. The clean automation is the **hierarchical (μ, ω)**
  path (`hierarchical_runner`), with TSNPE-style truncation used only to keep the
  *cohort simulation* covering the reachable set. The reweighting loops
  (`run_vpop`, `vpop_pit_fit`, `recenter_smc/pmc`) are the fixed-cloud
  alternative whose ESS ceiling is the known wall — keep `recenter_pmc`'s
  full-covariance proposal (`fit_proposal` :95-114) as a fallback if the
  hierarchical NPE underperforms, but it should stop being the primary loop.

## Localizing misses and gating the trace — principled tests only

A miss label is only worth acting on if it comes from a test with a **null
distribution calibrated from model simulations** — a statistic you can locate
`x_obs` against. Everything without that null is **deliberately excluded here**:
reweighting ESS, coherent-corner shifts, and eyeballing whether the cloud's
support covers a target have no consistent definition, conflate unreachability
with proposal mismatch and dimensionality, and have repeatedly misled (the
known-perfect model scoring ESS 0.4%; ESS transient across the resim E-step).
Cheap triage that lies is worse than no triage. The stack below is the whole
labeler — there is no heuristic pre-screen.

**What this stack is, and is not.** It is a **localizer + a gate, not a
prescriber.** No summary statistic — principled or not — can tell you *what
mechanism to add* or *what anchor value is correct*; that always comes from a trace
plus biology. The failure mode we are escaping is not merely "the old tools lacked a
null" — it is that they *prescribed* (`crank rho_Thexh_max to 3e7`) when they could
at best *localize*, and the prescription was fabricated (it was CD4 over-supply in a
fraction denominator, not the cap). So the honest job of this stack is: (a) decide a
miss is real, not noise — that needs a null; (b) localize it — which observable,
which parameter family, marginal vs joint; (c) hand a short ranked list to the
**trace**, where the actual fix is read off the dynamics. The value delivered is
localization and *stopped wrong actions* — not auto-fixes. Worked through the
`rho_Thexh_max` disaster: step 2 flags `th_exhausted` as a *real* miss (0.42 vs
0.78, not noise); the joint D²/summary check (step 4) sees it **coupled to
`cd4_helper` and `treg`** → `structural (joint)`, the CD4 cluster, *not* a marginal
cap problem; parameter-space shift does *not* cleanly finger the cap. Verdict handed
to you: *"joint miss, CD4-supply cluster, go trace the CD4 rates."* The trace then
shows `Th_exh/(Th+Th_exh)` with Th 5× high — a denominator problem. The stack never
named the fix; it **stopped you cranking the cap.** Any version that claims to
prescribe from a scalar is the trap again.

**Dropping the heuristic triage costs nothing here — because of amortization.**
The reason people keep cheap heuristics is that the principled check (LOO) is
expensive to refit in classical Bayes. Our NPE is trained once on the cloud, so
evaluating a predictive tail probability or a summary-space discrepancy at each
observable is a forward pass, not a refit — the principled checks run on all ~50
observables at heuristic cost.

The stack, in order (each step's verdict is only trustworthy if the prior step
passed):

1. **SBC — the gate, not a detector.** Draw θ\* from π, simulate, infer, check
   posterior-rank uniformity (Talts et al. 2018). It never sees `x_obs`, so it
   validates the *method*, not the model — but if it fails, no downstream miss
   label is trustworthy (a "miss" could be NPE over-concentration, the stage-2
   `contraction_pre` artifact we already know). Substrate: SBC ranks already in
   `hierarchical_runner.py:934`.

2. **Prior-data conflict under π — does the anchored model predict `x_obs`?**
   Box (1980) / Evans-Moshonov (2006). Push the anchored prior through the
   simulator to get the prior-predictive marginal of observable *j*,

   ```
   m_j^π(x_j) = ∫ p(x_j | θ) · π(θ) dθ
   ```

   (the pushforward of π through the mechanism, plus the observation-noise model).
   `x_obs_j` **conflicts with π** when it lands in the low-density tail of
   `m_j^π` — a Box tail probability
   `p_B = P_{x∼m_j^π}(x_j at least as extreme as x_obs_j)` below threshold. Null =
   the prior predictive itself; the cloud is the training sims we already have. In
   words: *the model, with parameters distributed as the anchored prior, rarely or
   never produces the observed value.* No conflict → **consistent** (not a miss).
   Conflict → a real miss, and step 3 says whether the prior or the mechanism owns
   it.

3. **Is `x_obs` reachable at all — prior or mechanism?** A conflict under π means the
   *anchor* doesn't predict `x_obs`; it does not yet say whether *some* physical θ
   could. Answer that with the **sampler, not a hand-drawn envelope**: point one
   TSNPE round at `x_obs` (draw θ from the NPE posterior at `x_obs`, simulate forward,
   keep the admissible ones), and ask whether any land near `x_obs`.
   - the refined proposal finds admissible θ that reach `x_obs` → **prior-limited**: a
     plausible θ *does* produce it, the anchor just doesn't put mass there → fix by
     re-anchoring (the parameter-space read below says which anchors), and the fitted
     θ is the concrete point the trace judges for defensibility.
   - the inverse model's own best guesses, simulated forward, *still* miss →
     **structural (marginal)**: the mechanism cannot produce `x_obs` → the
     observable's mechanism is wrong.

   The only bound in play is the **hard admissible domain** (positivity, [0,1]
   fractions, first-principles ceilings), which already lives in the parameter
   transforms and is physics, not a knob. There is deliberately **no soft "biological
   envelope" object**: an envelope's walls would *set* the prior-vs-mechanism verdict,
   smuggling back the exact tunable knob we are removing. Reachability is the sampler's
   job, and the final call is a **trace at one concrete fitted θ** — a judgment on a
   single number you can check against literature, not a box drawn in advance. OOD
   caveat: if `x_obs` sits outside the current cloud's predictive support a bare
   "can't fit" is untrustworthy (the NPE is extrapolating), so a `structural` verdict
   *requires that the TSNPE round actually tried* — resimulated toward `x_obs` — and
   still missed. That is why reachability is a sampler probe, not a one-shot lookup.

4. **Joint summary-space discrepancy — the joint check (already mostly built).** No
   single θ may reconcile the target *set* even when every marginal (steps 2–3) is
   consistent-or-reachable; that joint misspecification needs its own detector with a
   null. **We already have one and it is live:** `sbi_self_reference_null`
   (`qsp-inference .../inference/diagnostics.py:578`, wired at `sbi_runner.py:~2637`)
   computes the Mahalanobis D² of `x_obs` against the predictive distribution with a
   **self-reference null** (each predictive sample is a pseudo-observation;
   p = fraction of D²ᵢ ≥ D²_obs), no chi-square assumption, and — the property we
   need — over-parameterization-robust (D²_obs and the null shift together). It also
   emits **per-observable LOO influence with null bands** (`sbi_loo_predictive_check`,
   :781, is the no-null ranked version already wired into the runners), which is the
   joint attribution the coherent-corner heuristic gestured at *but with a null*. So
   step 4 is a **promotion, not a from-scratch build**.

   Two upgrades over the raw-D² version, in priority order:
   - **OOD robustness → learned-summary MMD.** Raw Mahalanobis approximates the
     predictive as Gaussian via its covariance, which degrades exactly at an OOD
     `x_obs` — the same hazard as reading misspec off an OOD posterior. The
     BayesFlow-family detector (Schmitt et al. ~2023; robust-NPE Ward et al. ~2022;
     Frazier et al.) trains an MMD in the *learned summary space* with a
     simulated-dataset null — the OOD-robust successor, built on the NPE embedding
     once the D² version is confirmed live in the new pipeline.
   - **True leave-one-observable-out PIT.** What we have is LOO *influence* on the
     joint D² ("how much does obs j inflate the joint distance"); a proper **LOO-PIT**
     asks the sharper question — *drop obs j, re-predict its own posterior-predictive,
     locate obs_j's rank* — a per-observable calibration check (uniform PIT under
     correct specification; Gelfand 1996 / Vehtari 2017). This needs a
     **masking-capable conditioning** (predict with obs j held out) the fixed-dim
     embedding does not support yet, so it is the planned refinement: a
     masked/amortized-over-subsets embedding or a set-based encoder that accepts a
     variable observable set. Until it lands, the self-reference-null D² + its
     per-observable influence is the joint detector, and LOO-PIT is the per-observable
     sharpening layered on top.

5. **Trace to confirm.** Every flagged observable gets a single-θ trace before
   "structural" is believed — on a QSP model a small p-value can be a unit/codegen
   bug as easily as mechanism. This is the existing rule (trust only reachability,
   validate every audit verdict with a trace), now applied to a *principled*
   statistic instead of a heuristic one.

### Observable-space vs parameter-space conflict

Steps 2–3 measure conflict in **observable** space — *does the model-under-π
produce `x_obs`* — because that has a null needing no fitted posterior (the prior
predictive). There is a **parameter-space** sibling that answers a different
question — *does fitting `x_obs` pull θ off its anchors* — and it is the
*attribution* step, not the label:

- **Measure:** from the SBC-gated posterior `p(θ|x_obs)`, the per-parameter shift
  of the posterior off its π anchor in prior-σ units,
  `z_j = (E[θ_j | x_obs] − μ_j^π) / σ_j^π` — this is the `shift` column the
  stage-2 audit already writes to `local_calibration.csv`.
- **Null:** the **null-shuffle floor** (permuted x, zero likelihood signal,
  `RunConfig.null_shuffle`) — shifts below the floor are architecture artifact,
  not conflict. That calibrated null is what makes it principled rather than
  eyeballed.
- **Meaning:** it is only interpretable in the **prior-limited** bucket, where a
  good θ exists to move toward. There it names *which* anchors the data wants
  revised — e.g. a `th_exhausted` prior-limited flag → the posterior pulls the
  CD4-supply rates down → those are the anchors to revisit. In the **structural**
  buckets there is no good θ, so the posterior piles onto the closest-reaching θ
  (or, at an OOD `x_obs`, is unreliable) and the shift is *not* interpretable —
  which is itself a tell that you are structural, not prior-limited.

So: observable-space conflict **labels** (prior vs mechanism); parameter-space
conflict **attributes** (which anchors), and only inside the prior-limited bucket.

### At which level each test runs — hierarchical is the load-bearing one

The deliverable is a VPop, so the **hierarchical (μ, ω) instantiation is the
primary one.** The flat / median-patient instantiation is the intermediate that
diagnoses *center* and whose verdicts carry up — but it is structurally blind to
*spread*, and spread is half of what a VPop has to get right. Every test above has
both forms:

| test | flat (θ; `x_obs` = medians) | hierarchical (φ = (μ, ω); `x_obs` = (median, IQR)) |
|---|---|---|
| SBC gate | rank of θ\* in `p(θ|x)` | rank of φ\* in `p(φ | cohort summary)` |
| prior-data conflict | target median in the tail of the θ-prior-predictive? (**center**) | observed (median, IQR) in the tail of the cohort-summary prior-predictive? (**center *and* spread**) |
| sampler-reachability | center reachable — TSNPE-at-`x_obs` finds admissible θ? | (median, IQR) reachable — finds admissible (μ, ω)? |
| summary-space discrepancy | on the observable vector | on the cohort-summary vector |
| parameter-space attribution | θ-shift off π (`local_calibration.csv`) | (μ, ω)-shift off the hyperprior — center-anchor vs **spread-anchor** |

The buckets gain a **spread axis only at the hierarchical level.** An
over-dispersed marginal (observed IQR unreachable / conflicting) resolves to
**prior-limited on ω** — a physical ω reproduces the observed IQR, so widen /
re-anchor the *spread* anchor — or **structural spread** — no physical ω reaches
the observed IQR, so the model's per-patient spread is structurally capped, a
mechanism problem. This is the principled successor to the σ-overlay hand-tuning:
instead of hand-setting each parameter's population σ, ω is *inferred*, and the
labeler tells you when a residual spread miss is anchor vs mechanism. Flat SBI has
no such axis — its "spread" is the prior width, an input, not a tested quantity.

So for the VPop goal, **`consistent` means the observed median *and* IQR are both
reachable-and-predicted** — center *and* spread. The flat stages (1–2) getting the
center right are a genuine prerequisite (a VPop centered wrong is wrong regardless
of spread), but the labeler only becomes *complete for our purpose* at the
hierarchical level — which is why Stage 3 is the target the earlier stages serve,
not an optional add-on. The staged plan below is ordered by build-cost (cheapest
first), not by importance: the hierarchical (μ, ω) model is the point.

### The buckets, renamed to the fix

The old `SHAPE / TENSION / COVERAGE` names are fossils of the heuristic
`indiv-vs-joint` cloud diagnostic we retired — they name the *symptom* (target
mass off the cloud, marginal-unfittable, joint-forbidden). The principled tests
partition instead by **which component is misspecified**, which is what you act
on. Four terminal states:

| state | test result | fix |
|---|---|---|
| **consistent** | no conflict under π (step 2) | none — it's a fit |
| **prior-limited** | conflict under π, sampler finds admissible θ that reach `x_obs` | re-anchor the parameters the parameter-space shift flags |
| **structural (marginal)** | conflict under π, TSNPE-at-`x_obs` still misses within the admissible domain | that observable's mechanism |
| **structural (joint)** | marginals consistent/reachable, joint discrepancy fires (step 4) | the shared-parameter coupling |

Crosswalk for translating the earlier notes: prior-limited ≈ COVERAGE,
structural-marginal ≈ SHAPE, structural-joint = TENSION.

One honest wrinkle (detailed in step 4): proper **LOO-PIT** — drop obs *j*, re-predict
its own posterior-predictive, check rank uniformity — needs a masking-capable
conditioning the fixed-dim embedding doesn't support yet. It is a **planned addition**
(masked / set-based embedding); until it lands, the self-reference-null D² +
per-observable influence (step 4, already live) is the joint/structural detector.

## Concrete mapping to the current stack

| Move | What changes | Substrate that already exists |
|---|---|---|
| **Decouple π̃ from π** | `theta_pool.py:170-195` gains a `proposal_yaml` branch (draw θ from π̃, distinct from the reporting π); `RunConfig` gains a proposal field next to `vary_policy` (`run_config.py:196`); new `importance_reweight(post_log, π, π̃)` helper applied right after `sbi_runner.py:2076-2081` | `GaussianCopulaPrior.log_prob` (`copula_prior.py:181-215`) gives `w` directly; `compose_overlay_prior` (`copula_prior.py:477-540`) is the template for building a *distinct* π̃ instead of overwriting π |
| **TSNPE proposal refinement** | HPR-truncation wrapper: each round, keep θ where the current posterior density exceeds a quantile, resimulate, retrain with `force_first_round_loss` | `sbi_runner.py:1778` already has the recipe; `restriction_estimator.py:176-214` `RestrictedPrior` rejection is the truncation substrate; `sequential_runner.py` step 2 (~:287) already rejects low-p(valid) θ — TSNPE adds a *second* gate (posterior-density quantile) beside the NaN-viability one; `sequential_sbi_workflow.py:396-408` Wasserstein convergence is the stop test |
| **Hierarchical ω as the VPop path** | Promote `hierarchical_runner` from `cfg.hierarchical`-gated side-path to the default VPop generator; ω inferred where identified, = π-σ where not | `hierarchical_runner.py` (`_build_hyperprior_reparam` :360, `omega_prior.build_omega_center` :576, per-target-n emulator :429) already infers (μ, ω) |
| **Retire the hand-tuning** | `vary_policy` hand-pins and `recenter_smc.moment_match` (:64-85) hand-relocation are *replaced* by TSNPE truncation + inferred ω | `recenter_smc` is the thing being retired; `recenter_pmc.fit_proposal` (:95-114, full-cov) kept as fallback |
| **Principled misfit labeler** (see section above) | SBC gate → per-observable prior-data conflict → sampler-reachability (TSNPE-at-`x_obs`) → joint D² / summary-space discrepancy → trace. No heuristic triage (ESS / coherent-corner / support-eyeballing dropped) | SBC ranks (`hierarchical_runner.py:934`); prior-predictive cloud = the training sims; **joint detector already live** — `sbi_self_reference_null` + `sbi_loo_predictive_check` (`diagnostics.py:578`/`:781`, wired `sbi_runner.py:~2637`); MMD-on-embedding + LOO-PIT are the upgrades |

## Hierarchical internals under the redesign — eigenbasis + emulator

Stage 3 promotes `hierarchical_runner`, which already carries two machines the
redesign **keeps but re-frames.** Both matter enough that skipping them here would
cost time at build.

**The eigenbasis reparam is the principled ω selector, not just an efficiency
trick.** `_build_hyperprior_reparam` (`hierarchical_runner.py:360`, directions from
`compute_eigenbasis.py`) infers population spread as `log σ_u` along the **top-K
eigen-directions**, not as a per-raw-parameter ω. This is the identifiability wall
applied to the *spread*: you cannot infer ~194 independent ω's when only a handful
of directions carry data signal, so ω is inferred in the low-dimensional
identifiable subspace and every other direction shrinks to its anchored π-σ. Under
the decoupled design the eigen-directions must come from **π's covariance** (the
anchored population base) — the wide proposal π̃ is a computational device and must
not set the population geometry. So the eigenbasis is *where the redesign decides
which ω's are inferred vs anchor-inherited*; it's load-bearing, not optional.

**The emulator stays as the per-target-n efficiency layer, with two constraints.**
`emulator.py` / `compute_emulator.py` fit per-observable GBM surrogates
(`log θ → asinh(obs)`) so each target's `[median, IQR]` can be drawn from a
subsample of its *real* published n (6…962) — the honest way to let a low-n target
loosely constrain ω and a high-n one constrain it tightly. Simulating that many
cohorts on the C++ sim is what the surrogate makes affordable, so it's retained.
But:

1. **Its approximation error must flow into the labeler's *nulls*.** The emulator
   already writes a per-observable MC-error budget
   (`figures/emulator_error_budget.csv`). The prior-predictive tail (steps 2–3) and
   summary-space discrepancy (step 4) nulls must be **inflated by that budget** —
   otherwise deterministic surrogate error gets scored as misspecification and
   produces a false `structural` label. This is the one place the surrogate can
   quietly corrupt the principled diagnostics, so wiring the budget into the nulls
   is not optional.
2. **It is pool-bound, and an adaptive proposal moves the pool.** The GBMs are fit
   on the current θ pool (θ-hash-matched to the newest-of-largest baseline pool).
   TSNPE truncation/relocation shifts the sampling region, so the surrogate must
   either be **refit each round** or kept on a deliberately-wide baseline pool that
   contains the truncated region. A surrogate evaluated outside its training domain
   is precisely the OOD hazard step 4 warns about — so the emulator's validity
   domain has to *track* π̃, not lag it. Fallback if per-round refit is too costly:
   emulator on the wide baseline for cohort summaries, real C++ sim for the SBC gate
   and the final reachability confirmations.

Net: eigenbasis = the identifiable-ω selector (keep; feed it π's covariance);
emulator = the per-target-n cost layer (keep; budget its error into the nulls, keep
its domain current with the proposal).

## Staged plan — cheapest, highest-value first

1. **Decouple π̃ from π + wire the importance weight.** Small: `log_prob` exists,
   the overlay machinery is the template, the weight is a one-liner. Lets us draw
   a wide/identified-dim proposal and *report under the anchored π* — so we stop
   hand-pinning the proposal. Validate with SBC on synthetic truth (does the
   reweighted posterior recover a known θ?). This alone removes the
   widen-vs-overdisperse tension.
2. **TSNPE truncation loop (median-patient path).** Automates proposal sizing and
   makes step-1's decoupling ESS-cheap. Substrate at `sbi_runner.py:1778` +
   `RestrictedPrior`. This is the principled replacement for `recenter_smc`'s
   moment-match relocation.
3. **Promote hierarchical (μ, ω) to the main VPop path.** Infer ω instead of
   hand-setting it via `vary_policy`. Requires the validation the reparam-
   hierarchical work still owes (built, landed #242, *not* validated vs real NPE)
   — do that validation as part of promotion.

   **Also fixes a real understatement of uncertainty that flat SBI cannot
   express.** `vary_policy` pins a non-varying parameter by driving σ→0, which
   asserts we *know its value exactly*. What we mean is "this doesn't vary across
   patients" — the common value is still uncertain, often completely so, since
   most parameters are unidentified. Those are different objects in the
   hierarchical model (`ω_j = 0` with `μ_j` uncertain), and flat SBI has no way to
   say the first without also saying the second, so the σ-overlay collapses them.
   Every pinned parameter in a flat run is therefore reported with false
   confidence. Stage 3 is where this becomes expressible; it is not patchable at
   stages 1–2, and tempering deliberately does not paper over it (`√T·0 = 0`, so a
   pinned parameter stays pinned in the proposal — which parameters vary is a
   claim about the population, not about a sampling device).
4. **OBED (long game).** The only real *dissolver* of the residual degeneracy:
   instead of anchoring degenerate params by hand forever, compute which
   measurement would identify them. The exit from perpetual anchoring, not a
   near-term loop change.

## Honest caveats (don't oversell this)

- **It does not dissolve identifiability.** For unidentified params the prior is
  still the answer; the proposal should widen *selectively* (identified dims),
  which TSNPE does automatically. "Go wide" is right only for role-1 π̃, only on
  the identified subset.
- **TSNPE gives the median-patient posterior, not the VPop.** The VPop needs the
  hierarchical layer; don't conflate them.
- **None of this fixes the structural buckets.** A `structural (marginal)` label
  (no plausible θ reaches the target) or `structural (joint)` (no single θ
  reconciles the set) is a *mechanism* problem. The automation's job is to *label*
  it cleanly — via the principled tests only (SBC → prior-data conflict →
  sampler-reachability → joint D² / summary-space discrepancy → trace; the
  "Localizing misses and gating the trace" section) — and to keep it distinct from `prior-limited`
  (which re-anchoring fixes) so we stop wasting prior-tuning effort papering over
  mechanism (the `rho_Thexh_max` = 3e7 crank was exactly that waste). Fixing the
  structural buckets is modeling work, and it stays manual.
- **Validation gap is real.** The hierarchical path is unvalidated vs real NPE, and
  the importance-reweight route has two failure modes: weight variance if the
  truncation isn't tight enough, and a **normalizer bug** if `w` is evaluated against
  the untruncated π̃-density instead of the restricted one (see "why the three
  reinforce"). SBC-on-synthetic-truth has to gate the **full shipped path** — train on
  π̃_prop, reweight to π, rank θ\* drawn from π — not just "train and infer"; otherwise
  SBC blesses a pipeline we don't run, and we've automated a way to be confidently
  wrong.

## What stays manual, and why that's fine

After all of this, the only hand-surface left is **π** — anchoring priors to
external data (submodel targets, derived priors) and fixing mechanism when the
labeler says a miss is structural. Both are science, not tuning: the first is
supplying information the calibration data doesn't contain, the second is
correcting the model. The redesign's whole point is to make *that* the only place
a human touches, and to let the sampler do the rest — which is what "if we trust
the mechanism and the priors, it should just fit" actually cashes out to.
