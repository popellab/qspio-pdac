# What our diagnostics actually measure — and what they don't

*2026-07-14. Written after fixing a VPop false alarm and putting the VPop and the SBI
misspecification audit head-to-head. Companion to
`notes/diagnostics/misspecification_detection_framework.md` (which sets out the D²/LOO
design) and `notes/calibration/vpop_joint_reachability_finding.md` (the VPop run-up).*

The short version: the VPop machinery is sound, the SBI misspecification audit is much
weaker than its filenames suggest, and **neither of them asks the question the model
exists to answer.** The one diagnostic that did ask it is wired into neither pipeline.

---

## UPDATE (end of 2026-07-14) — what changed after the sections below were written

This note was written mid-investigation. Three conclusions moved afterward; read this first.

1. **We KEPT only the dead-simple diagnostics and stripped the rest.** `run_vpop.py` no
   longer runs `greedy_core`, `conflict_ranking`, `ess_scaling`, or `misspecification_ratio`
   (§2 and §5 below still speak well of the first two — that recommendation is **withdrawn**).
   Reason: an ESS collapse is **near-binary** once shrinkage is on — a perfect model gives
   τ²=0 → ESS=N, any displacement gives τ²>0 → ESS≈40, with nothing in between. An ablation
   showed ESS is identical (~39) whether you fit all 47 observables or only the 25 baseline
   ones, and leave-one-out moves it at most 39→45. So ESS carries almost no information about
   *how* displaced the model is, and everything built on it inherits that. `misspecification_ratio`
   is also arithmetically broken under shrinkage (null D²→0, divide-by-zero). What survives in
   `run_vpop --diagnose`: the **marginal-centering table** (the one that actually works), the
   **duplicate-observable guard**, the **self-target control** (100% = solver sound), and **τ²**.
   The other two dead-simple tools are `workflows/contrast_score.py` (the treatment-effect table)
   and a single-θ trace via the `qsp_sim` binary.

2. **The marginal table found the real bug the ESS diagnostics missed.** The model's baseline
   CD8 is ~40× too LOW and CD4/Treg ~3× too HIGH — a **centering** failure, on our best-powered
   targets (n=702, n=166). Cause: the `4d26a33` PD-1 costim wiring cut baseline priming ~140×
   (`(1−H_PD1_APC)≈0.007` in the untreated tumor). See `[[project_costim_wiring_regressed_cd8]]`.
   The fix is the bounded-α form `(1 − α·H_PD1_APC)`, α<1.

3. **§3's framing — "the model can't tell the arms apart, and that's its biggest failure" —
   is half-retracted.** The gvax→nivo arm contrasts it leans on are **statistically NOT
   significant** (Mann-Whitney p=0.09–1.00 on the raw per-patient values, n=9 vs 10). So the
   data cannot test arm discrimination on those readouts, and a model that misses them is not
   provably wrong there. The estimand critique in §3 still stands as *method design* — score
   the contrast, not the level — but the only **powered** contrast in the whole dataset is
   urelumab CD137 (139×, p=0.0002), which the model does miss (~57×). See
   `[[project_zheng_arm_contrasts_are_noise]]`.

The rest of the note is the original investigation record and is left intact.

---

## 1. The VPop was never broken. The driver was misconfigured.

I reported that the VPop weighting was unsound and that its output should be ignored.
That was wrong, and it is worth recording exactly how the false alarm was manufactured,
because it is a trap we have now fallen into twice.

`workflows/run_vpop.py` built its keyword arguments as `dict(n_bins, ridge)` and never
passed **`n_obs`** — each target's real published sample size. Without it,
`fit_prevalence_weights` takes a branch that matches the observed bin proportions
*exactly*. That treats a proportion measured in twelve patients as exact truth and burns
the cloud reproducing its sampling noise. The library's own docstring says, in bold,
"**Supply this.**" The sample sizes were sitting right there — `scenario_observable_map`
already returns a `sample_size` column, and the observable-selection loop walked past it.

The self-target control ran unshrunk too, which is why it read 32.3% and tripped its own
"the weighting is unsound, ignore everything below" banner. That banner is what I relayed.

The way to settle a question like this is not to reason about the solver but to run it on
cases whose answer is known in advance. That is what `scripts/vpop_solver_control.py`
does — run it before believing any future ESS collapse:

| test | ESS | reading |
|---|---|---|
| perfect model, exact self-target | **100.00%** | the solver is sound |
| **known-perfect model, real sample sizes, no shrinkage** | **0.41%** | ← the "collapse" is the estimator |
| perfect model, real sample sizes, with shrinkage | **100.0%** | shrinkage works |
| real data, no shrinkage | 0.17% | what I panicked about |
| real data, with shrinkage | 0.21%, τ² = 0.038 | genuinely displaced |
| **model displaced +2 SD everywhere, with shrinkage** | **0.08%**, τ² = 0.121 | shrinkage is not a whitewash |

A model I know to be perfect scores 0.41% under the configuration we were running. We
scored 0.17%. That is a factor of 2.5, not a catastrophe — **an unshrunk ESS carries almost
no information about the model.**

The rule that follows: never quote a bare ESS. Quote τ², or the misspecification ratio
(measured D² over the perfect-model null D², where D² = N/ESS − 1). Bare ESS is not
comparable across observable sets, because the achievable ESS moves with the constraint
count and with the observed sample sizes. Once shrinkage is on, a sound solver returns
100% on the self-target control, so that control's threshold should be ~0.9, not 0.4.

With the driver fixed, the honest numbers are: **misspecification ratio 2.79**, τ² = 0.038,
a joint core of **21 of 47** observables at ESS 1252, and **26 blockers**. (Not the 12/47
and 35 blockers I reported from the broken run.) Absolute ESS stays flat as the cloud grows
eightfold — 44, 36, 47, 39 — which by the tool's own rule means more simulations will not
help. The gap is genuine unreachability, not importance-sampling cost.

---

## 2. The VPop and the SBI audit disagree, and the VPop is right

Of the 26 VPop blockers, the misspecification audit flagged **two**. The other 23 are
`OK_INSIDE_CI` — the audit says they are fine.

The reason sits in one column. The median `solo_tv` across all 26 blockers is **0.003**:
every blocker fits essentially *perfectly* on its own. They are blockers only **jointly**.
Each is reachable by roughly a quarter of the cloud (median solo ESS 0.26), and those
quarters do not overlap. A per-observable check cannot see this even in principle.

The audit's "joint" diagnostics turn out to be thinner than their filenames suggest:

- `intersection_fraction = 0.0` is meaningless. It is zero for any model (0.5⁶³ ≈ 1e-19).
  We already knew this and it is still being emitted.
- The `depth` statistic reports p = 0.166 — nothing detectable. But it is computed from
  **344 draws in 63 dimensions**, where data depth has essentially no power, and it is being
  asked to detect a displacement inside a prior predictive we know is wildly over-dispersed
  (treg reaching 43×, cd4 58×). This is exactly the "wide priors mask misspecification"
  objection that the framework note itself raises — and then lands on.
- `joint_reachability` covers **9 pairs, 10 targets** out of 63. It is a pairwise spot-check.

So in practice the misspecification audit is sixty-three marginal, point-in-interval checks
wearing a joint hat. It gave the model a clean bill of health while the model could not
jointly reproduce 26 of 47 observed distributions.

**Where the audit does do joint work, though, it agrees with the VPop — and that is
reassuring.** On the two targets present in both, the ranking is identical:
`cd8cd137_pct_inTLA_urelumab_d21` is the worst in both (VPop conflict 58, ten times the next;
worst SBI pair at joint reachability 0.11), and `th_exhausted_fraction` is second in both.
Two methods with completely different machinery, same top two. That cross-validates both and
says the urelumab/TLA arm is a real structural problem rather than an artifact of either tool.

A bonus nobody was looking for: the audit's fourth- and fifth-worst pairs are
**`cd8_fc × tumor_fold`** in both arms — joint reachability 0.39 against 0.6–0.7 solo. That is
independent corroboration that the tumor-fold regression is entangled with the CD8
fold-change, from a diagnostic that knows nothing about the VPop.

---

## 3. Neither tool asks the question the model is for

Here is the tell. `paired_effect_sizes` — the diagnostic that produced our single biggest
finding, that **nivolumab is inert in the model** — is called by **neither pipeline**. It is
exported by the library and invoked by nothing. The finding came from a one-off comparison of
model Δ(nivo − gvax) against observed Δ, with no weighting and no NPE anywhere near it.

That matters because a model which cannot distinguish the arms fits both arms' marginals
perfectly well: it puts them both at the same value and eats the residual. The audit scores
that as a modest miss on two observables. The VPop has no term in its objective that would
notice at all. It is in fact a total failure of the thing the model exists to do.

Strip away the machinery and both tools reduce to the same question — *can the model
reproduce data it was calibrated on?* The audit asks it per-observable and marginally; the
VPop asks it jointly and distributionally, which is strictly better and why it caught 26
problems the audit missed. But it is the same **retrodictive fit** question.

Four things neither one asks:

**Does the model get the treatment effect right?** That is the estimand. Not "what is
treg_pct at day 21" but "what does adding nivolumab *do* to treg_pct." We have **21 of 47
observables with a contrast available** (10 readouts measured across two or more arms). We
score the model almost entirely on absolute levels and barely at all on contrasts. That is
backwards, and it is how a model with zero intervention response passed.

**Can it reproduce a joint measured within one cohort?** The n = 113 cohort
(DOI 10.1158/2159-8290.CD-20-0841) supplies seven observables measured in *the same 113
patients*; each Zheng arm supplies six in the same nine, and they are compositional — fractions
of a shared denominator. That is the only data we have that constrains the model's *correlation*
structure. The audit does not look at it. The VPop shreds it into independent marginals and
then discovers that the joint is not identified.

**Can it predict anything held out?** Neither tool leaves anything out. Refit without Heumann
and predict the urelumab arm — that is the only honest test of predictive validity, and nothing
in either pipeline does it. This is not the "don't drop targets to make things fit" rule, which
is about laundering a conflict away; leave-one-cohort-out as a *predictive check* is the
opposite thing.

**Are the kinetics right?** Essentially every observable is a snapshot, at diagnosis or at day
21. A QSP model's entire claim is about trajectories. You can hit two snapshots with completely
wrong dynamics and both tools will applaud.

---

## 4. The deepest problem: the VPop is downstream of the mechanism

The VPop's premise (Allen, Rieger & Musante 2016) is that you sample a generous cloud, reweight
it to match observed marginals, and out comes a population. But the tilt is
`w ∝ exp(λ·a)` where the features `a` are bin indicators of *individual* marginals — so the
weight is a product of univariate factors, `w ∝ Πⱼ fⱼ(xⱼ)`. That reshapes every marginal and
leaves the dependence structure essentially as the model produced it. **The VPop is the prior's
copula with cosmetically corrected marginals.**

Two consequences, both serious.

When we push that VPop forward to get clinical predictive uncertainty — the entire point of the
OBED pipeline downstream — the uncertainty we propagate is dominated by a correlation structure
that was never confronted with data. The headline number the whole apparatus exists to produce
is essentially prior-determined.

And if the model cannot tell the arms apart, then **no reweighting of any cloud produces a VPop
that predicts treatment.** Not a better solver, not more simulations, not more bins. The VPop
cannot be better than the mechanism it reweights. We have been trying to fix a VPop problem that
was never a VPop problem.

One further caveat on the statistics we have been told to quote: τ² and the misspecification
ratio currently conflate "our mechanism is wrong" with "Hiraoka's 2006 Japanese surgical series
is not Zheng's 2022 Hopkins neoadjuvant trial." The 47 marginals span roughly twelve disjoint
cohorts, with different assays, institutions and eras, and there is no study-level random effect
anywhere in the model. τ² = 0.038 is therefore not cleanly a model-quality number. Relatedly,
`treg_fraction_cd4` (n = 113) and `treg_fraction_cd4_hiraoka2006` (n = 198) are two independent
cohorts measuring the same quantity and correlate at ρ = 1.0000 in the model — they should be
meta-analysed into one target, not entered as two constraints that fight each other and blow up
the dual.

---

## 5. What the scoreboard should be

In priority order:

1. **Paired contrast score.** Model Δ against observed Δ for all 21 contrast-able observables,
   with the observed Δ's uncertainty. This is the estimand. We already have the tool; it is
   simply not wired to anything. Promote it to primary.
2. **Within-cohort joint reachability.** Pairwise (2-D quantile-bin) constraints inside the
   n = 113 cohort and inside each Zheng arm. The only lever we have on correlation structure.
3. **Held-out cohort prediction.** Drop Heumann, predict the urelumab arm.
4. **Qualitative bounds.** We have twenty literature-backed structural falsifiers in
   `tests/qualitative_bounds.yaml` and they are in neither loop. They are closer to "if this
   fails, no calibration saves you" than anything the audit computes.

Demote: marginal coverage (necessary, not sufficient); `depth` (no power); `intersection_fraction`
(meaningless by construction); bare ESS (uninterpretable without a null).

Smaller fixes to the VPop weighting itself, worth doing but not decisive: per-observable τ²ⱼ
instead of one global scalar (a single badly-misspecified target currently inflates τ² for
everybody, and a well-fitting observable has no way to say so); inverse-variance constraint
softening, i.e. a per-constraint penalty `0.5·Σᵢ(vᵢ + τ²)·λᵢ²` so that a six-patient bin
proportion is genuinely soft and a 702-patient one genuinely hard — right now the sample size
moves the *target* but never the *enforcement*, which uses a scalar isotropic ridge; and scaling
`n_bins` with n, because five quantile bins on six patients is over-resolved no matter how good
the shrinkage is.

---

## 6. What to do next

Stop instrumenting and go fix the mechanism, with the paired contrast as the scoreboard.
`tumor_fold` is the live regression — the model now grows the tumour 21–25% under treatment in
both arms where the data shrink it 8–16% — both tools independently flag it, and it is a
correctness bug introduced by the saturating-renewal change in `9614f32`. That is where to go.
