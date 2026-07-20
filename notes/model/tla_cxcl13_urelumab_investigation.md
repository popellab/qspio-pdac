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

## 10. The within-TLA number decoupling bug (fixed)

After the niche formed, a second structural bug surfaced. Heumann's Suppl Fig 9
says urelumab changes the *activation state* of within-TLA CD8 but **not their
number** — the C/B within-TLA CD8 count ratio should be ~1.0. The model gave
~2.35: turning on urelumab inflated the niche headcount, not just the CD137+
fraction.

Root cause was a coupling in how cells leave the niche. The activated pool was
the slow-draining one, so with urelumab driving resting→activated conversion,
more cells sat in the slow-draining state, the niche's total residence time rose
with engagement, and the headcount ballooned. Number and state were coupled
through a shared exit.

The fix decouples them. Release is now state-independent (`CD8_TLA_act ->
CD8_TLA` at `k_TLA_release·CD8_TLA_act` plus the resting drain), so total niche
residence no longer depends on how many cells are activated. QSS algebra: with a
single state-independent exit, `T_total = S/(k_release + φ·k_egress)` instead of
the old `S·(1+β)/(k_release + β·k_egress)` where β rose with engagement. Trace
confirms: C/B within-TLA number ratio **2.35 → 0.891**, inside the observed CI
[0.81, 1.27]. The CD137+ *fraction* separation (A/B/C ≈ 8% / 8% / 75%) is
preserved.

## 11. Do the activated CD8 actually kill tumor? (durable memory + throttle-bypass)

Up to here `CD8_TLA_act` was just a *readout* — it matched Heumann Fig 5b but had
no path to the tumor, so urelumab couldn't help tumor fold or survival, which
Heumann reports it does. We built that path, validating the dynamics against
Muth 2021 (mouse 4-1BB durable effector-memory) along the way.

First attempt — an egress-quality multiplier on bulk killing — was **falsified by
trace**: the egressed vicinity pool is only ~0.3% of bulk CD8, so an additive
multiplier on the bulk density moves tumor <1%. Redesigned as two coupled pieces:

- **Durable memory pool `CD8_vic`.** Activated niche CD8 egress into a vicinity
  effector pool (`CD8_TLA_act -> CD8_vic` at `k_TLA_egress`) that is long-lived
  (`k_vic_decay = 0.005/day`, half-life ~139 d) before returning to bulk — the
  effector-memory persistence Muth saw (4-1BB cells outlast the drug).
- **Throttle-bypass killing.** `CD8_vic` kills via a separate rate `k_C_vic_eff`
  that mirrors bulk `k_C_Tcell_eff` but **drops the pore-exclusion `(1-H_pore_T)`
  and the Treg-saturation term**, scaled by `phi_vic_kill = 2.0`. Biology:
  recently-licensed motile effectors that already found their targets aren't
  re-penalized by the stromal pore barrier. The vicinity flux appends to
  `R_Tcell` (model-wide kill / antigen-release accumulator) so it drives antigen
  release too.

We also added a **CD137 reinvigoration arm on the Tpex reservoir**: `CD8_pex ->
CD8` at `k_CD137_reinvig·CD8_pex·H_CD137_T`, parallel to the anti-PD-1
`k_reinvig·CD8_pex·phi_aPD1_C1`. Large substrate (CD8_pex ≈ 1.25e7) but it barely
moves bulk CD8 — the bottleneck is downstream (section 12).

`phi_vic_kill`, `k_vic_decay`, `k_CD137_reinvig` are pinned at their
`parameters_PDAC.m` defaults (not SBI-varied yet) pending submodel anchoring;
extraction guidance for all three is queued in `notes/targets.csv`.

## 12. The base tumor-killing deficit (convergence point)

Building the urelumab path exposed that it bottlenecks on a deficit shared by
*every* treatment-response thread: the model can't reproduce treatment-induced
tumor shrinkage at all. Bulk CD8 supply is fine (~4e7 in V_T, near the
`rho_CD8_max` cap), but killing is throttled to ~16% of the un-throttled rate by
ECM pore exclusion (`H_pore_T ≈ 0.84`), and that throttle is a **steady
diagnosis-state property** (phi_collagen ≈ 24% from day 0), not a treatment
surge. The collagen grounding (section 13) shows the per-cell secretion rate is
literature-anchored, so the throttle isn't an over-production artifact — it's the
pore-exclusion-on-killing formulation. See
`notes/calibration/base_killing_deficit_investigation.md` for the live thread.

## 13. Grounding collagen production (it's myCAF abundance, not the rate)

Concern: the model "produces a lot of collagen" (mass climbs 343 → 537 mg over
30 d, and to ~2500 mg by 180 d). We traced the balance (`trace_collagen_balance.m`)
to see if the secretion rate is over-high. It isn't:

- **Per-cell rate is anchored.** Basal floor `k_col_myCAF_sec·f_col_basal = 7.5
  pg/cell/day`, inside Illsley 2000's 1.7–9.3 pg/cell/day. The realized rate with
  TGFb drive is ~13–14 pg/cell/day (high end, defensible for TGFb-stimulated
  myCAF) and is *steady* across the whole horizon.
- **The accumulation is headcount, not rate.** myCAF grows 5.9e8 → 3.67e9 (6×)
  over 180 d; collagen mass tracks myCAF. The myCAF carrying capacity is
  `f_stroma_max·C_total`-coupled, so CAFs grow with the (uncontrolled) tumor.
- **Slow turnover compounds it.** `k_col_deg = 0.007/day` (~100 d half-life,
  literature-grounded for fibrotic collagen) means secreted collagen accumulates;
  net flux is +5.6 mg/day at diagnosis and grows as myCAF grows.

So collagen is a **participant in a desmoplastic feedback loop** (throttled
killing → tumor grows → C_total-coupled myCAF grows → more collagen → smaller
pores → more throttle), not an independently mis-specified rate. This sharpens
the base-killing lever *away* from "collagen is over-produced" and *toward* the
H_pore_T-on-killing formulation (and, secondarily, whether the diagnosis-state
phi_collagen ≈ 24% / the C_total-coupling lets myCAF run unbounded).

## Integrated-exposure latch for the within-TLA CD137+ fraction (2026-07-19)

**Symptom.** Stage-2 (Path C run): `cd8cd137_pct_inTLA_urelumab_d21` obs **0.827**
lands OUTSIDE the posterior 90% CI **[0.38, 0.80]** — the model cannot reach the
observed within-TLA CD137+ fraction.

**Trace (urelumab scenario, default XML, 12 h cadence).** Urelumab is a single
**day-7** dose; readout is **day 21** (14 d later). `V_T.aCD137` decays t½ ~5.5 d:
1.08 nM (d7.5) → 0.36 (d10) → 0.14 (d14) → 0.070 (d21). So `H_CD137_T` collapses
0.78 → 0.19. Activation (reaction 8) was gated on instantaneous `H_CD137_T`, so the
activated fraction **peaks ~0.67 at d10 then decays to ~0.41 by d21**. Two causes:
1. **Washout** — the activation drive is basically gone by the readout.
2. **Dilution** — fresh CD8 keep being sequestered into the niche as *resting*
   `CD8_TLA` (grows 1.7M → 5.3M over the window) and, with no drug, never activate,
   swelling the denominator.

The observed persistence (83% CD137+ a full two weeks after one dose) means the
CD137+ state is a **durable latched program**, not a live occupancy readout.

**Fix — integrated-exposure latch `L_CD137`.** A parameter with a rate rule
`dL_CD137/dt = k_CD137_latch_on·H_CD137_T·(1 − L_CD137) − k_CD137_latch_off·L_CD137`
(defaults `k_CD137_latch_on` 1.0/day, `k_CD137_latch_off` 0.015/day → t½ ~6 wk).
Reaction 8 now reads `k_CD137_act·(f_act_base + (1−f_act_base)·L_CD137)·CD8_TLA` —
driven by the latch, not `H_CD137_T`. `L` charges during the d7–12 drug window and
stays high, so activation **persists after washout** AND **fresh niche cells keep
getting activated** (fixes both causes). Inert without urelumab (`H_CD137_T=0 → L=0
→` `f_act_base` floor) → Arms A/B untouched. Saturating asymptote
`k_CD137_act/(k_CD137_act+k_CD137_deact+k_TLA_egress+k_TLA_release)` = 1.0/1.18 =
**0.847 > obs 0.827** → reachable. At defaults, hand-calc: L ≈ 0.83 at d21 → fraction
≈ 0.82. Ceiling-formula comment at `parameters_PDAC.m` (had omitted the
`+k_TLA_release` activated-pool loss) corrected. Two new estimated CSV params.

`H_CD137_T` still directly gates the `k_CD137_reinvig`/`k_CD137_prolif` Tpex arm —
instantaneous is correct there (during-drug fluxes, not a latched marker).
