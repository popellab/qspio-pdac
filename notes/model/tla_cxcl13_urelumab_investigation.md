# TLA / CXCL13 / urelumab investigation log

Working notes on getting the tertiary lymphoid aggregate (TLA) mechanism to
actually function so we can test the urelumab (anti-CD137) arm against Heumann
2023. The target is the within-TLA CD8+CD137+ fraction by arm: GVAX 1.5% /
GVAX+nivo 0.6% / +urelumab **82.7%**. The urelumab jump is the whole point.

Branch: `feature/tla-compartment`. Updated as we go.

## 1. The codegen bug — TLA was frozen at zero (fixed)

The TLA niche fraction is written in SimBiology as a `ConstantValue=false`
parameter with a rate rule — the idiom for an abstract dimensionless state that
isn't a physical species. The C++ code generator (`qsp-codegen`) never handled
rate rules on parameters; it only translated assignment rules. So the rate rule
was silently dropped and TLA sat frozen at its initial value of 0 in every
simulation.

Everything downstream followed from that. The reaction that seeds CD8 into the
niche is proportional to TLA, so with TLA ≡ 0 the within-TLA CD8 pools never
filled, and the within-TLA observables (which divide by those pools) returned
0/0 = NaN for every draw. That collapsed the joint NaN filter to zero surviving
draws in multi-scenario SBI, which then crashed on an empty training array.

Fixed in `qsp-codegen` (`feature/rate-rule-support`): a rate-ruled parameter is
promoted to a state and given a synthetic production reaction whose rate law is
the rate-rule expression, so the existing machinery evolves it like any other
state. Confirmed by trace — TLA now integrates. We also added zero-denominator
guards to the four within-TLA observables so a draw where the niche legitimately
doesn't form returns 0 instead of NaN.

## 2. CXCL13 is far too dilute to form the niche

With TLA finally evolving, the niche still barely formed (reached only ~0.018).
The reason: CXCL13 sits about 200× below the threshold needed to switch on niche
formation. The Hill `H_CXCL13` never gets above ~0.005.

## 3. The CXCL13 source is mis-specified

The dominant CXCL13 source in the model is `V_ID.mAPC` — mature dendritic cells
sitting at the **intradermal GVAX vaccine site, in the skin**, with their output
diluted across the entire tumor. That's not physical; those cells aren't in the
tumor. It reads like a shortcut for "GVAX matures DCs, which make CXCL13," but it
grabbed the wrong (depot) pool.

We went through the alternatives:
- **Tumor dendritic cells** (`mcDC2`): right compartment, but scarce — ~30k of
  them versus ~250M CAFs. Hanging niche formation on a rare, jumpy cell is
  fragile, and DCs aren't the real organizers anyway.
- **Inflammatory CAFs (iCAF)**: abundant, but they make CXCL12 — the *cousin*
  chemokine — not CXCL13. The literature is clear that CXCL13 comes from a
  distinct lymphoid-organizer fibroblast (FDC-like), not the iCAF.
- **The real organizers** (follicular DCs / CXCL13+ FRC-like fibroblasts / Tfh
  cells / B cells): none are in the model.
- **CD8 feed-forward via TGF-β**: a real published mechanism, and we already
  have the pieces — but the within-niche CD8 are far too few to make meaningful
  CXCL13, and it only kicks in once the niche exists, so it can't bootstrap.

Bottom line: the model doesn't contain the cell that actually makes CXCL13.

## 4. Diffusion length and the niche-local volume

CXCL13's tissue diffusion length is short — `L = sqrt(D/k_deg)` works out to
~0.1–0.5 mm for a 10 kDa GAG-binding chemokine, two-plus orders below the tumor
radius (~16 mm). So it can't be assumed well-mixed across the whole tumor; it
concentrates over roughly the niche scale. We rewrote the niche-resident CD8
feed-forward term to be diluted in the local niche volume (`TLA·V_T`, with a
small diffusion-length-pocket floor) rather than the whole tumor — physically
the honest way to write it. In practice it's inert right now (that feed-forward
source is negligible), but we kept it because it's correct.

## 5. Decision — treat CXCL13 formation threshold as phenomenological

Since the real organizer cell isn't in the model and the scope at this stage is
just the urelumab CD8-activation question (not TLS-as-biomarker, which would
need a B-cell loop), we decided to keep all the mechanism we do have and treat
just **one** number phenomenologically: the formation threshold `CXCL13_50_TLA`.
We scale-center it down to the model's actual CXCL13 operating level (~2×10⁻⁴),
and we'll be upfront in the writeup that this one threshold is calibrated, not
measured, standing in for an organizer cell we deliberately didn't build. A
B-cell / organizer loop is the right move if the project later needs the TLS
biomarker story — that loop is also how you'd solve the bootstrap honestly,
because its positive feedback makes formation switch-like.

## 6. The urelumab bottleneck (current focus)

Lowering the threshold does form the niche — TLA goes 0.018 → 0.83 and the
within-niche CD8 pool fills from ~12 to ~167 cells. But the urelumab arm still
caps at only **~27% CD137+**, nowhere near the 83% target, and it barely moves
as we change the threshold. So niche size isn't the blocker.

The blocker is one level down. The urelumab "switch," `H_CD137_T`, is only ~0.11
at the day-21 resection readout. Why: the urelumab washes out of the tumor before
we measure. Tumor urelumab peaks around 1 nM right after the day-7 dose — about
its half-max (`CD137_50` ≈ 0.53 nM), so ~60% engaged at peak — but by day 21
(two weeks later) it's decayed to ~0.065 nM, roughly an eighth of half-max, so
the switch is barely on. The activated CD8 pool follows the drug down. (Even at
full engagement, a rough estimate caps the fraction around 65–75% because of how
fast activated cells deactivate / egress / die — so the turnover balance may
matter too.)

Two candidate issues to chase:
- **PK**: the tumor urelumab decays with a ~3–4 day half-life, fast for an IgG4
  (real ~2 weeks). Either clearance is too fast or tumor penetration too low
  (peak is ~1/12 of blood).
- **Reversibility**: biologically CD137 is a marker that stays *up* for days
  after a T cell is activated, so you'd still see lots of CD137+ at resection
  even after the drug is mostly gone. The model lets cells switch back off as
  the drug clears, which may be too eager.

Either way, the Heumann 83% is gated on the urelumab side, not on CXCL13.

## 7. The urelumab arm CAN reach 0.83 — but needs two things together

Good news first: the structure is not fundamentally broken. With the niche
forming (EC50 lowered) we found a corner that hits the target — urelumab engaged
(`H_CD137_T` ≈ 0.86) plus a durable CD137+ state (reversal `k_CD137_deact`
0.3 → 0.05) gives **0.834**. Neither lever alone is enough: engagement-only gets
~0.67, durability-only ~0.49. You need both.

Two pieces, then:

**Durability — solid.** The model reverts activated cells at `k_CD137_deact =
0.3/day`, which is too eager. Biologically CD137 (4-1BB) stays up for days after
a T cell is activated — it's a persistent activation mark, not a real-time
occupancy sensor. `k_CD137_deact` is a pure estimate (no washout-decay data), so
lowering it is well-supported and free. This is what lets the fraction stay high
at resection even after the drug clears.

**Engagement — the tension.** To get `H_CD137_T` high enough during the
conversion window, the corner needed `CD137_50` ≈ 0.01 nM — about 50× below its
current ~0.5 nM. That current value is the urelumab agonism EC50 (estimated,
Leitner 4-1BB cross-check). Two things conspire to make engagement weak at the
anchored value:
- **Peak is only ~half-max.** Tumor urelumab peaks at ~0.96 nM, right around
  `CD137_50` (0.53), so even at peak the switch is only ~60% on.
- **It washes out fast.** Tumor urelumab decays with a ~4.8-day half-life
  (versus ~13 days for a real IgG4) and tumor penetration is ~15% of blood — so
  by the day-21 resection it's down to ~0.065 nM, switch barely on.

So hitting 0.83 needs urelumab to engage CD137 strongly during the post-dose
window, which at the measured EC50 it doesn't. Either the PK is too fast (a real
fixable discrepancy — ~3× faster clearance than an IgG4 should have) or the
engagement EC50 needs to drop well below the measured agonism potency (a
stretch). Worth testing whether fixing the PK alone — keeping urelumab around
longer — is enough to engage at the anchored `CD137_50`, before reaching for the
EC50.

**Where this leaves the calibration.** Three estimated parameters set the
urelumab arm: `CXCL13_50_TLA` (form the niche, ~2e-4), `CD137_50` (engage
urelumab), and `k_CD137_deact` (durable CD137+, ~0.05). All three are estimates,
not hard anchors, and we've now confirmed a reachable corner exists. So the clean
path is priors + SBI on these three (centered/wide enough to reach the corner)
rather than hand-setting — once we've checked whether the urelumab PK is the
honest fix for the engagement half.

## 8. The PK is correct — the engagement gap is real

Checked the urelumab PK (`pk_parameters.m`, `case 'urelumab'`). The fast
clearance is **not** a bug — `k_cl = 1.7 L/day` is deliberately set to reproduce
urelumab's *measured* serum half-life of ~5.2-5.6 days (Segal 2017, PMID
27756788), and the comment explicitly notes a normal IgG clearance would give
~19 days, which would be wrong for urelumab. Tumor penetration (`q_T`) is the
framework-generic IgG value (Wang 2019), and tumor:blood peak is ~15%, already on
the generous side for an antibody. So there's no honest PK lever to keep urelumab
around longer — the short residence is real.

That kills the hope that fixing the PK engages CD137 at the anchored EC50. It
also means the durable-CD137+ explanation is *necessary*, not optional: the only
way to read high CD137+ at a resection two weeks after a fast-clearing drug is if
the activation mark persists. But durability alone, at the anchored engagement
EC50, only reaches ~0.49 — to hit 0.83 we still needed `CD137_50` ~50× below its
~0.5 nM estimate, i.e. ~0.01 nM, which is below urelumab's binding affinity and
hard to justify physically.

**Honest bottom line.** With physically-defensible urelumab parameters (real
short PK, generous penetration, measured-range agonism EC50) plus a biologically-
grounded durable CD137+ state, the model produces a strong urelumab effect —
roughly 5% → ~50% within-TLA CD137+ — but caps short of Heumann's 82.7%. Closing
the last gap requires urelumab to engage CD137 harder than standard PK × measured
potency allows. That's a genuine, interesting tension, not a tuning failure:
hitting 82.7% would need either much higher in-tumor exposure or much higher
agonism potency than measured (plausible candidates: strong FcγRIIB-crosslinking-
dependent agonism in vivo being more potent than the reporter EC50, or
measurement effects in a small n=8 ROI-selected cohort).

**Where to go from here (options):**
1. Lower `k_CD137_deact` (durable CD137+ — solid biology, free parameter) and
   accept the model captures the qualitative urelumab jump (~10×) but caps near
   ~50%, flagging the residual gap as a real PK-vs-potency tension in the writeup.
2. Treat `CD137_50` / `k_CD137_deact` as free (they're estimates) and let SBI
   push them toward the reachable corner, accepting the posterior may sit at the
   edge of physical plausibility (CD137_50 below binding affinity).
3. Revisit whether the in-vivo FcγRIIB-crosslinked agonism EC50 is genuinely much
   lower than the reporter value used — i.e. whether ~0.01 nM is defensible after
   all (would need a real anchor).

CXCL13 threshold lowering (~2e-4, phenomenological) is still needed regardless —
the niche has to form for any within-TLA readout.

## 9. Decision and the concrete changes

Checked the potency literature (option 3). The premise holds — for CD137 agonists
Fc-crosslinking, not affinity, drives activity (Qi 2019, PMID 31974274) — so
in-vivo functional potency can exceed a binding/reporter EC50. But our `CD137_50`
(~0.5 nM) is *already* the FcγRIIB-crosslinked reporter value, and urelumab's
low-nM binding affinity is a floor, so the ~50× boost needed for a clean 82.7%
isn't anchored. A more modest ~10× (EC50 ~0.05 nM, "in-vivo crosslinking beats
the reporter") plus durable CD137+ would land the model at ~0.77 — but see the
submodel-target decision below: keeping the Leitner anchor honestly only lets SBI
pull `CD137_50` to ~0.12 (its prior 5th percentile), which lands the urelumab arm
in the mid-0.6s to ~0.7. Either way the model reproduces the *magnitude* of the
urelumab effect (~13–15× jump) without over-claiming a potency we can't anchor.
We don't chase the last few points (n=8, ROI-selected cohort).

### Which submodel targets to demote

Two EC50 targets touch this work; only one gets demoted.

- **`CXCL13_50_TLA` — demote.** Its anchor (Cosgrove 2020) measures B-cell
  *chemotaxis* — the CXCL13 level that drives migration, ~0.1 nM on real CXCL13.
  That is a *different quantity* than what the model uses it for (the threshold
  for niche formation), and it sits on a different scale: the model's CXCL13 is
  an abstract organizer signal ~500× lower than real biochemical CXCL13 (the FDC-
  like organizer cell isn't modeled). No honest translation bridges 500× — it's
  the wrong quantity for our phenomenological threshold. Move to `excluded/`.

- **`CD137_50` — keep.** This anchor (Leitner 2023) is already flagged for what it
  is: `in_vitro_cell_line` reporter, `indication_match: proxy`,
  `tme_compatibility: low`. So it isn't pretending to be the in-vivo number — it's
  a proxy that *already* carries translation uncertainty, and "in-vivo crosslinking
  is more potent than the reporter" is precisely that translation, not a reason to
  throw out real data. We keep it and let the joint SBI pull `CD137_50` down within
  the room the proxy allows. The honest catch: the composed prior spans about
  [0.12, 1.09], so its low tail bottoms out near 0.12 — not the ~0.05 we'd ideally
  want. Going lower would mean either dropping the anchor (throwing out data) or
  claiming a bigger reporter→in-vivo gap than the proxy framing supports (tuning,
  not biology). So we accept the ~0.12 floor and the slightly lower urelumab
  landing. The writeup says "model reproduces the bulk of the urelumab effect,"
  with the honest note that closing fully to 0.83 needs in-vivo potency beyond
  what's anchored.

### Concrete changes

Four estimated parameters, recentered with wide priors so SBI fits them jointly
against the three Heumann arms (GVAX 1.5% / +nivo 0.6% / +urelumab ~80%):
- `CXCL13_50_TLA`: 0.1 → ~2e-4 nM (form the niche; phenomenological organizer
  threshold). Demote its B-cell-migration submodel anchor to `excluded/`.
- `CD137_50`: **no change to the target or the CSV** — the Leitner submodel
  posterior governs this parameter under SBI, and its translation room already
  lets the urelumab arm pull it toward ~0.12. We don't recenter the CSV by hand.
- `k_CD137_deact`: 0.3 → ~0.05 /day (durable CD137+; free estimate).
- `f_act_base`: ~0.03 → ~0.01 and widen (keep the no-urelumab arms low under the
  new durability).

`k_CD137_deact` and `f_act_base` have no submodel targets (free estimates). The
niche-local CXCL13 volume rewrite (section 4) stays. Mechanically: edit
`parameters_PDAC.m` + `pdac_priors.csv` (CXCL13_50_TLA, k_CD137_deact,
f_act_base), move only the `CXCL13_50_TLA` EC50 target to `excluded/`,
`make refresh-cpp`, regen submodel priors, verify by trace.
