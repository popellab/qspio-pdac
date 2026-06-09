# Scoping: the "how we actually fixed the model" narrative

**Purpose.** The lab deck currently reads "we built a model, ran SBI, it matched the
data." That undersells ~10 months and ~1400 commits of building, tearing down, and
detective work — and it makes the result look lucky rather than earned. This doc lays out
the real arc from the git history so we can pick which pieces to put in the talk. It is a
planning scaffold, not the final narrative.

Numbers below are quoted from commit messages (not all independently re-derived) and
coverage figures come from different runs/metrics, so they're indicative, not all
directly comparable. Hashes are included so we can pull the receipts.

---

## The arc in one paragraph

We first built a maximalist mechanistic model of the PDAC tumor–immune–stroma system —
one module after another (CAF subtypes, NK cells, hypoxia, metabolism, chemokine
trafficking). Then we **scoped the model down** — the advisor judged four of those
mechanisms too much for this model, so we **deleted four whole modules** and ~50
parameters, a call the SBI diagnostics backed up (the data couldn't have constrained those
parameters anyway). We spent the next stretch anchoring every
remaining parameter to extracted literature data, then discovered that most of our
"calibration failures" weren't bad biology at all — they were unit errors, conflicting
data, formula bugs, and inert mechanisms. The hardest lesson came last: our diagnostic
tools kept confidently blaming the wrong thing, so half the late work was building tools
to fact-check the tools. The discipline that emerged — *trace it, ask if the data can
even reach it, then decide between fixing the model, fixing the data, or accepting the
miss* — is what actually got us to a calibrated model.

---

## The six acts (the spine)

### Act I — Build big (2025 → mid-Feb 2026)
A frenzy of module-building, roughly one major mechanism per few hours: CAF subtype split
(iCAF/myCAF/apCAF), hypoxia–HIF–VEGF, NK innate killing, metabolic (Warburg) competition,
cDC1/cDC2 split with an NK→XCL1→cDC1 feedback loop, CXCL9/10 chemotaxis. First hints of
trouble: a module that *deleted* another module's work at assembly time (`9579f11`), and
the first module already getting pulled back out as "weak TME biology" (`4fbd748`).

### Act II — Scoping down, then pruning the data (late Feb – early Mar 2026)
The **"great strip"** (`94aaf6d`): remove the hypoxia, metabolism, NK, and chemotaxis modules
— **43 files, 3,482 deletions, ~50 parameters**. The driver was a **scope decision** — the
advisor judged those four mechanisms too much for this model — and the SBI diagnostics
**corroborated** it: those parameters all sat in the no-learning cluster, the learning curve
**saturated at ~1500 simulations**, and parameters came in correlated non-identifiable pairs
(`4ecede5`, `632a2ec`). So it was a deliberate narrowing to **calibratable biology** (T cells,
macrophages, DCs, CAFs/ECM, checkpoints, GVAX), not a verdict the data forced on us — the code
is preserved on `feature/extended-tme`. Then a second realization: most of the remaining
"misfit" was **double-dipping and conflicting calibration targets**, not bad biology. Excluding
redundant/inconsistent targets dropped the misfit metric **D² 4100 → 449 → 22.4** and the model
passed its first principled misspecification test (`74da5f1`, `25377b7`).

### Act III — Anchor everything (mid–late Mar 2026)
A systematic campaign to give every parameter a literature-extracted "submodel target."
Coverage of parameters-with-data climbs from ~16% to ~26%+, and it keeps exposing inherited
values that were **50×–284× off** or cited to the **wrong paper**. Recurring fights: a schema
that kept changing under the targets, a JAX tracer that crashed on stray `numpy`, MCMC
divergences, and — the scary one — a **test fixture silently overwriting the priors file with
posteriors on every run** (`bcb52ab`), which is why "the priors file is read-only" is now law.
Two clean kills: **PDGF** was extracted, then the whole species deleted as an uncalibratable
artifact (`660dfd2`); a macrophage data cohort was added, then retired one day later as the
*cause* of a parameter tension (`6292b58`).

### Act IV — The structural-fix grind (Apr 2026, the busiest month: 363 commits)
The defining shift: flat NPE contractions and "calibration tension" almost always meant a
**structural defect**, not a prior to nudge. The marquee cases:
- **The GVAX cascade was inert** — all 12 vaccine-response parameters did nothing
  (`696bef0`). Fixes: add the cDC1 antigen-handoff in the lymph node, scale immune caps to
  the niche, and — remarkably — **add back the low-dose cyclophosphamide the trial protocol
  included but our scenario had left out**. CD8 response went from 1.1× to 17×.
- **The density "conflict" was our bug** — a supposed stroma-vs-cell-density tension was a
  **9.5× error in how we computed density from the model** (a cancer-cell term wrongly in the
  denominator). Fixing the formula made the conflict structurally disappear (`f2ca309`).
- **The collagen attractor** — collagen filled the tumor to a fixed point (φ≈0.58) that
  physically throttled dendritic-cell entry, explaining a 6× DC shortfall (`95f66e8`).
- A long V_T "volume packing" struggle: tried, mixed-result-tested, **reverted, re-done** as a
  different formulation (`7afce16`→`0c7f799`→`9d22f73`).

### Act V — The detective era: every tool lies (May – early Jun 2026)
Nearly every confident "the model is wrong here" verdict turned out to be a tooling artifact:
"top-driver" attribution aliased onto an innocent parameter (`k_PSC_to_apCAF`, the ghost
chased for weeks), correlation-conflict scores were size-artifacts, the composite prior
injected **phantom |r|≈0.999 correlations** (`691544c`), and a single-point "trace" landed in
a pathological corner and declared a whole pathway dead (later retracted, `3afc365`). Half the
commits are **tools built to falsify the model's own diagnostics**. The durable discipline:
**trace → is it reachable under any prior draw? → fix model vs fix data vs accept.**

### Act VI — The payoff (Jun 2026)
- **C_cap0** — the deepest insight: the tumor growth rate had been silently **inflated ~6×**
  to compensate for a carrying-capacity equation that mathematically couldn't grow a
  clinical-size tumor, and *that inflation* was why the treatment arm could never shrink
  anything (`c939ff5`). You can't tune your way out of a structural defect.
- **Estimator choice** — the inverse problem is **information-limited to ~8 of 235
  parameters**; the big neural network overfit, a *small* one won. Confirms the bottleneck is
  parameter degeneracy, not network power (`14a35f2`).
- **The IL-2 synaptic fix** — T-cell expansion was stuck because IL-2 was averaged over the
  whole lymph node when it actually acts in ~0.1 mm pockets; first spotted **2026-05-18**,
  cashed in three weeks later (`16b1239`). Closed the cd8_fc miss: **52 → 54/61**.
- **Knowing when to stop** — the last real-data miss (IL-10) was *accepted*, not fixed:
  reachable, passes the proper check, and its central value rests on a soft unit conversion.

---

## Recurring themes (each is a candidate "lesson" slide)

1. **Unit-magnitude errors are the silent killer.** A parade of them: IL-2 degradation
   **1440×**, IL-10/IFN-γ/lactate **1000×**, init volume **400×**, CCL2 **125×**, density
   **9.5×**. Caught by audit, never by the simulation crashing — which is why we kept adding
   regression tests and finally an order-of-magnitude smoke test.
2. **"Structural vs. data vs. prior" is the core decision, and it took months to learn to
   make it.** The rule that emerged: if the data literally can't reach the target under any
   prior draw (<5%), it's structural; if it's reachable in the tail, let inference pull it;
   if the target itself is inconsistent, exclude it.
3. **Every diagnostic tool lied at least once.** Top-driver, correlation conflicts, copula
   couplings, single-point traces, coverage-as-calibration. The methodology *is* the habit of
   never trusting a verdict without a forward simulation.
4. **Inflated parameters as load-bearing compensation.** The growth-rate/carrying-capacity
   story: a "wrong" number was secretly propping up a broken equation.
5. **Spatial-averaging errors.** IFN-γ and IL-2 both broke the same way — a local,
   concentrated-niche signal fed the whole-compartment average. The IL-2 version became the
   marquee fix.
6. **Honesty as engineering.** Fabricated paper citations found and scrubbed **at least five
   times**; an explicit refusal to back-derive parameter values "from whatever makes the data
   fit"; verdicts retracted when re-examined.
7. **The enemy was often the data, not the biology.** Double-dipping, redundant targets,
   inconsistent unit conversions, wrong-indication sources (mouse-melanoma trafficking for
   human PDAC). A lot of progress came from *removing* targets.
8. **Knowing when to stop.** Exclude-the-bad-target, accept-the-soft-rail,
   accept-the-reachable-miss — refusing to edit the model was as important as editing it.

---

## Best individual stories, ranked for a biologist audience

These are the ones with the most narrative punch and the least inference jargon. Picking
3–5 of these would transform the deck.

1. **The great strip.** "We built a beautiful, detailed model — then scoped it down, cutting
   four mechanisms that were more than this model needed. SBI confirmed the data couldn't have
   pinned them down anyway." Parsimony as a deliberate modeling choice, validated by the
   inference. *(Act II)*
2. **The missing drug.** The vaccine response was inert in the model partly because we'd left
   the low-dose cyclophosphamide out of the simulated protocol — a drug the actual trial
   gave on day 6. *(Act IV, GVAX cascade)*
3. **The conflict was us.** A stubborn "biological tension" between two measurements turned
   out to be a 9.5× bug in our own density formula. The data agreed all along. *(Act IV)*
4. **IL-2 in pockets.** T cells wouldn't expand because we fed the division machinery the
   dilute lymph-node-average IL-2 instead of the high local concentration where it actually
   acts. *(Act VI — already the deck's marquee fix; this is its origin story)*
5. **The hidden compensation.** The tumor grew too fast in the model because the growth rate
   was secretly propping up a carrying-capacity equation that couldn't reach a real tumor
   size — and that was why treatment couldn't shrink it. *(Act VI, C_cap0)*
6. **Every tool lied.** A parade of confident wrong answers from our own diagnostics, and the
   habit we built to defend against them. *(Act V — great "how we knew what to trust" slide)*
7. **The collagen trap.** Collagen self-organized into a wall that kept dendritic cells out —
   an emergent structural trap, not a tuning error. *(Act IV)*
8. **Knowing when to stop.** Sometimes the right answer is "the data is unreliable here" or
   "this is close enough" — and saying so is part of the rigor. *(Act II + Act VI)*

---

## How this could fit the deck (options to react to)

- **A. Light touch — one "journey" slide + reframed limitations.** Insert a single slide
  between "how it's calibrated" and the results: a timeline (build → strip → anchor → fix →
  detective → done) with three one-line war stories. Cheapest; keeps the deck calibration-
  focused but kills the "first try" impression.
- **B. A dedicated 4–6 slide "how we got here" section.** After the results, a short arc:
  the strip, 2–3 marquee detective stories (missing drug / the conflict was us / IL-2 in
  pockets / hidden compensation), and a "what this taught us" lessons slide. This is probably
  the sweet spot for a lab talk.
- **C. Reframe the whole talk around the journey.** Lead with the struggle, make the
  calibration result the payoff at the end. Highest impact, most rewriting; best if the
  audience cares more about *how you do modeling* than the PDAC result itself.

My recommendation: **B**, drawing stories #1, #2 (or #3), #4, #5 from the ranked list, plus
the "every tool lied" methodology slide and a single lessons slide built from the recurring
themes. It makes the result credible and is genuinely the more interesting talk.

---

## Open questions for you

1. Which option (A / B / C), and roughly how many slides do you want to spend on the story?
2. Which of the 8 ranked stories do you most want in? Any you want to keep out (e.g., the
   fabricated-citation thread is a great honesty story but is specifically about
   AI-generated content — include or avoid for this audience)?
3. Tone: do you want the dead-ends and reverts shown as dead-ends (the honest, more
   interesting version), or smoothed into "we investigated X and concluded Y"?
4. Should the story section go *before* the results (build tension) or *after* (results
   first, then "and here's what it took")?
