# Treatment-response gain trace (GVAX/nivo arm)

**Goal:** find why the GVAX/nivo day-21 treatment-response targets are frozen /
mutually unreachable, using the cascade gain probe (`scripts/cascade_gain.py`)
to localize the rate-limiting step in each signaling arm — *without going in
circles*. Append findings here as we trace each arm.

Started 2026-06-02. Run dir of record: `figures/sbi_multi_cy_durable/` (30k SBI).

## The symptom (what we're explaining)

PPC medians frozen across the cytokine / PD-L1 / Cy cycles:

| target (gvax_nivo d21) | obs | model PPC median | status |
|---|---|---|---|
| `cd8_fc` (CD8 fold-change) | ~6× | ~2.3× | outside, frozen |
| `tumor_fold` (tumor C(t)/C0) | ~0.84 (shrinks) | ~1.57 (grows) | outside, frozen |
| `m2tam_pct` | ~0.006 | ~0.024 | outside (separate macrophage arm) |

**Joint structure:** `cd8_fc ⊥ tumor_fold`, φ = −0.345 — only 2.8% of prior
draws reach *both*. The model can't expand CD8 **and** shrink the tumor in the
same draw. This is the core puzzle.

## Ruled OUT (don't re-test these)

- **Treg suppression is not the lever.** Cy mechanism halves Treg at d21 → moves
  cd8_fc/tumor_fold PPC medians by ≈0. So is PD-L1 gating, cytokine sources.
  The response is *activation-limited*, not suppression-limited.
- **Antigen supply is not the bottleneck.** `V_ID.P1_GVAX` saturates the
  maturation Hill at **~120–480× EC50** from dose to resection (trace
  confirmed). Injection-site mature APC plateau at ~88k.
- **CD8-expansion *scale* params can't move the fold-change.** `rho_CD8_max`,
  `n_T_expansion_burst` are scale knobs that cancel in the treated/baseline
  ratio. Widening them 10× in a prior-PC smoke moved cd8_fc reachability 20%→21%
  (flat). (cf. `feedback_fold_change_needs_asymmetric_driver`.)
- **`f_mAPC_mcDC1_fate` (mAPC→mcDC1 routing) is not the fix.** Median sweep
  0.3→0.9: mcDC1 1.45→1.77×, CD8 **1.27→1.30×**, tumor **1.22→1.22×**. Tripling
  the CD8-routing fraction does essentially nothing, because vaccine-derived
  mcDC1 is a minority of the total mcDC1 pool (diluted by homeostatic + tumor
  cDC1), and the kill arm downstream is dead regardless.

## The gain probe

`scripts/cascade_gain.py --cascade <name> [--trace-csv <csv>]`. Walks an ordered
cascade, computes treated/baseline fold-change per node, flags the first
strong→weak hand-off as the rate-limiter and names its governing params.
Cascades are a config dict at the top of the script (reusable; add new arms
there).

## Arm-by-arm trace log

### Arm 1 — GVAX → CD8 priming  (cascade `gvax_cd8`)  — TRACED 2026-06-02

Median trace, gvax_nivo, baseline t=5.9d → readout t=21d:

```
GVAX antigen      induced   ~120× EC50 (saturated)
mature APC        induced   ~85k (plateau)
LN mcDC1          1.45–1.77×   ⮕ rate-limiter (per probe)
tumor CD8         1.30×        (mcDC1→CD8 LOSES gain)
tumor burden      1.22× ↑      (CD8→tumor: kill arm DEAD)
```

**Findings:**
- The gain is lost across **three** steps in series, not one:
  1. `mAPC → mcDC1`: throttled to ~1.5–1.8× even with antigen saturated + mAPC
     maxed + 90% routed to CD8. Vaccine mcDC1 is diluted by the homeostatic /
     tumor-cDC1 mcDC1 pool; candidate throttles: migration saturation
     `/(1+mcDC1/K_APC_mig)`, `k_mAPC_death` turnover, mAPC magnitude.
  2. `mcDC1 → CD8`: 1.77× mcDC1 → only 1.30× CD8 (gain < 1; priming/expansion
     barely amplifies in the 14-day window).
  3. `CD8 → tumor`: CD8 up 1.30×, tumor **grows** 1.22× — kill arm unresponsive.
- **Conclusion:** the vaccine→CD8 arm is ~5× under-powered across multiple
  steps, and the terminal kill step is dead at the median. The
  `cd8_fc ⊥ tumor_fold` conflict = self-limiting antigen loop: CD8 expansion is
  tumor-antigen-driven (vaccine path too weak to decouple), and when the kill
  arm works (in some draws) it removes the antigen that drives CD8.

**Next within this arm:** quantify how much of mcDC1 is vaccine- vs
homeostatic/tumor-derived (decomposition trace); probe `K_APC_mig`,
`k_mAPC_death` for the mAPC→mcDC1 throttle.

### Arm 2 — CD8 → tumor kill  — TRACED 2026-06-02  ★ binding constraint

Kill rate (`Teff_module.m:336`):
`k_C_Tcell_eff = p_T_kill·v_search·CD8/V_T · (1-H_pore_T) · CD8/(CD8+K_T_Treg·Treg) · (1-H_PD1_C1) · (1-Emax_TGFb·H_TGFb_Teff)`

Factor decomposition at the median (gvax_nivo d21):

| factor | value | meaning |
|---|---|---|
| `k_C_Tcell_eff` (trace) | **1.5e-5 /day** | vs `k_C1_growth` 0.01/day → kill/growth = **1.5e-3** (dead) |
| **`CD8/(CD8+K_T_Treg·Treg)`** | **0.023** | ★ dominant throttle — Treg suppression |
| `(1-H_TGFb_Teff)` w/ Emax | ~0.16 | TGFβ (secondary) |
| `(1-H_pore_T)` | 0.233 | ECM exclusion (secondary) |
| `(1-H_PD1_C1)` | 1.000 | checkpoint fully relieved (nivo working) |

**Root finding:** at d21 the tumor holds **Treg = 2.98e7 vs CD8 = 2.28e6 (13:1)**.
`K_T_Treg = 1/R50_Treg`, R50_Treg ≈ 0.31 → the kill gate half-inhibits when Treg
is only 31% of CD8. At 13:1 we are ~42× past half-inhibition, so killing is
crushed to **2.3%** and the tumor grows unchecked. `Tregs_ = V_T.Treg` (same
units — not a unit artifact).

**This explains the whole puzzle:**
- **Why Cy did nothing:** halving Treg moves the gate 0.023 → 0.046 — still ~0
  killing. You cannot rescue a 13:1 (post-Cy) gate by halving; you'd need a ~13×
  Treg reduction *or* a ~4× CD8 increase to bring CD8 over Treg.
- **Why cd8_fc ⊥ tumor_fold:** shrinking the tumor needs the kill gate open
  (Treg/CD8 low); high cd8_fc needs tumor antigen (big tumor, high Treg). The
  two corners are mutually exclusive under a Treg:CD8 = 13:1 baseline.
- **Why every suppression-release mechanism (Treg/PD-L1/cytokine) stalled:** the
  binding throttle is the Treg:CD8 *ratio* at the kill gate, and CD8 is ~4× too
  low to ever clear it while Treg sits at 13×.

**Two candidate root fixes (next):**
1. **Treg burden too high** — why is V_T.Treg 13× CD8? (proliferation,
   recruitment, apCAF induction). Is 13:1 realistic for treated PDAC?
2. **Kill gate too aggressive** — R50_Treg ≈ 0.31 (half-inhibition at Treg/CD8 =
   0.31) is very Treg-sensitive. "Estimated from suppression assays" — verify the
   basis. A more forgiving R50 (e.g. 2–5) opens the gate.

Both plausible and not mutually exclusive. Decide via the Treg-burden trace +
R50_Treg provenance check before touching params.

### Arm 2b — Treg burden (why 13:1)  — TRACED 2026-06-02  ★ root cause

Source-flux decomposition into `V_T.Treg` at d21 (gvax_nivo median):

| source | flux (cells/day) | share |
|---|---|---|
| **proliferation `k_Treg_pro_tumor`** | **5.19e6** | **~97%** |
| Th→Treg TGFβ `k_Th_to_Treg` | 1.56e5 | 3% |
| Th→Treg apCAF `k_apCAF_Treg` | 6.3e2 | ~0 |
| recruit baseline `q_Treg_T_in` | 0.43 | ~0 |
| recruit CCR5 `k_CCR5_Treg_rec` | 0.61 | ~0 |

- **Not cap-limited:** Treg = 13% of `rho_Treg_max·V_T` (2.3e8). The cap isn't the
  knob; the proliferation/death balance sets the burden.
- **Recruitment is OFF** — the central pool `V_C.Treg` is only ~321 cells, so all
  recruitment terms are negligible. The Treg wall is built in situ.

**Root asymmetry:**
`k_Treg_pro_tumor = 0.2/day` vs `k_CD8_T_pro = 0.05/day` — **Treg proliferate 4×
faster than CD8 in the tumor** (Treg net +0.1/day, doubling ~7d). So the tumor
fills with Treg to 13:1, the kill gate stays at 0.023, the tumor is unkillable,
and both cd8_fc and tumor_fold freeze. **This single 4× proliferation asymmetry
is the upstream cause of the whole frozen treatment arm.**

**Candidate fixes (sharpened):**
1. **`k_Treg_pro_tumor` (0.2) too high relative to `k_CD8_T_pro` (0.05)?** Is
   intratumoral Treg proliferation really 4× CD8 in PDAC? Check Ki67+ Treg vs
   CD8 literature. Lowering it lets CD8 catch up and opens the gate.
2. **`R50_Treg` ≈ 0.31 kill gate too aggressive?** ← check provenance NEXT.
3. CD8 priming/proliferation too weak (Arm 1) — compounds but isn't the lead.

### Arm 3 — macrophage / m2tam  (cascade `m2tam`)  — TRACED 2026-06-02 (post-C_cap0)

Fresh cloud trace on `figures/sbi_multi` (post-C_cap0 + Bug-1), baseline_no_treatment
at diagnosis (t=1), n=125 draws. **Reframes the arm: it's an ABUNDANCE problem, not a
polarization-split problem** (the old TODO and the 2026-05-05 flux note both chased the
M1/M2 split / `k_M2_pol`).

**Two targets, different stories:**
- `m1_m2_ratio` (= Mac_M1/Mac_M2): med 0.30 vs obs 0.52 — mild, **reachable in tail**
  (p95 0.58). Soft near-miss (obs CI95 [0.07, 3.72]).
- `m2tam_pct` (= Mac_M2 / all nucleated cells): med **0.059 vs obs 0.0074 (~8× high),
  NOT reachable** (p05 0.026 still 3.5× obs). The binding miss.

**Diagnosis — macrophage over-abundance.** Baseline composition: cancer (C1+C_x) 75%,
myeloid (M1+M2+MDSC) 17%, M2 alone 7.5%. The two targets *jointly* require
M1+M2 ≈ 1.1% of nucleated (`M2=0.0074·nuc`, `M1=0.52·M2`); model has 9.8% → **TAMs ~9×
too abundant relative to the cancer+immune pool.** `m1_m2` (a ratio) is nearly right,
so the polarization split is fine; the abundance is the problem, exposed only by the
fraction-of-total target.

**Cloud-split (m2tam low=good vs high):** top separator is `V_T.IFNg` (sep_z +1.47) —
good draws have IFNg ~2 pM, bad ~0.1 pM. Every macrophage-intrinsic param is weak
(`k_M2_pol` −0.49, `k_Mac_rec`/`k_Mac_death` ≈ −0.2, `V_T.C1` +0.10). So m2tam co-varies
with the cold/warm (IFNg→M2→M1 repolarization) axis — **coupled to the T-cell arm**, not
a macrophage-parameter signal.

**Counterfactual sweeps (baseline, 24 draws) — what actually moves it:**

| sweep | m1_m2 (obs 0.52) | m2tam (obs 0.0074) |
|---|---|---|
| `k_IFNg_response` ×25 | 0.28→0.36 | 0.061→**0.061 (inert)** |
| `k_M2_pol` ×0.1 | 0.28→3.13 (overshoots) | 0.061→0.021 (still 3× obs) |
| **`k_Mac_death` ×4** | 0.28→**0.87** | 0.061→**0.0145 (p10 0.0084 = obs)** |

`k_Mac_death` is the one lever that moves BOTH (hits M1/M2 equally, but faster turnover →
less in-tumor residence → less M1→M2 conversion → fewer M2 *and* higher M1/M2). But it's
**submodel-anchored** (BMDM survival); ×4 ⇒ half-life 10d→2.6d, faster than typical
tissue-macrophage turnover — fights the anchor, same shape as cd8_fc's priming.
`k_IFNg_response` is inert (IFNg too low for the term to engage); `k_M2_pol` fixes the
ratio not the abundance.

**★ C_cap0 side-effect (flag):** `m2tam_pct` is M2 / *all nucleated*, and C_cap0 lowered
the diagnosis cancer count (dominant 75% denominator term). Pre-C_cap0 flux note had
model m2tam ≈ 0.024; now 0.059 — **the carrying-capacity floor likely inflated this miss
~2.5× by shrinking the denominator** (a fraction-of-total artifact, not only a macrophage
problem). Affects every %-of-nucleated target.

**Fork (undecided, mirrors cd8_fc):** (a) re-examine the abundance anchors
(`k_Mac_rec`/`k_Mac_death`) as a data question — is ~25% myeloid-of-(cancer+immune) and
the turnover realistic for PDAC?; (b) **check the C_cap0 denominator effect FIRST**
(cheap, touches all %-based targets); (c) accept (m2tam CI95 [0.0017, 0.026] is soft;
arm coupled to the unfixable cold-tumor IFNg state). Recommended order: (b) → (a).

Method note: `trace_at_posterior_overlay.py` t=21 readout bug is fixed (interpolates now);
baseline traces use t=1 (= stop_time) so they were unaffected.

## Running rate-limiter map

| arm | rate-limiter | fix tested | result |
|---|---|---|---|
| GVAX→CD8 | mAPC→mcDC1 (+ mcDC1→CD8) — but moot, see kill arm | `f_mAPC_mcDC1_fate` 0.3→0.9 | ✗ no effect |
| **CD8→kill** | **★ Treg:CD8 = 13:1 crushes kill gate to 0.023** (pre-C_cap0; obsolete) | — | superseded |
| macrophage (post-C_cap0) | **abundance** (M1+M2 ~9× high); lever `k_Mac_death` (anchored) | `k_Mac_death` ×4 | ✓ both targets hit obs, but fights anchor |

## Current synthesis (2026-06-02)

The frozen treatment arm reduces to **one upstream asymmetry**:

> **Treg proliferate 4× faster than CD8 in the tumor** (`k_Treg_pro_tumor`=0.2 vs
> `k_CD8_T_pro`=0.05) → **13:1 Treg:CD8** → kill gate `CD8/(CD8+K_T_Treg·Treg)` =
> **0.023** → tumor unkillable → cd8_fc AND tumor_fold frozen, anti-correlated.

Causal chain (all verified by trace, not assumed):
`k_Treg_pro_tumor 4× k_CD8_T_pro` → Treg 13× CD8 → kill gate 2.3% (R50≈0.31) →
kill/growth 1.5e-3 → tumor grows → no antigen turnover decoupling → cd8_fc ⊥
tumor_fold (φ=−0.345).

Why prior cycles failed: every mechanism (Cy/Treg, PD-L1, cytokines) was
suppression-release on a *non-binding* axis. Cy throttles the right term
(`k_Treg_pro_tumor`) but one capped knob only halves it (13→6.5:1, gate
0.023→0.046, still dead).

**Provenance audit (2026-06-02) — which side of the asymmetry is suspect:**
- `k_Treg_pro_tumor` = 0.2 → **anchored** (Ki67+: Balli 2017 PMID 28007400,
  Plitas 2016 PMID 29089587; Treg ~1.3× Th), has submodel target. Solid.
- `k_CD8_T_pro` = 0.05 → **declared PLACEHOLDER** ("not yet literature-verified");
  submodel posterior ~0.08, still 2.5–4× below the anchored Treg rate. **← soft
  spot.** The 13:1 wall rests on an unverified, likely-too-low CD8 prolif rate.
- `R50_Treg` = 0.31 → **anchored** (Blood 2009 ~39% inhib at Treg:Teff 0.25;
  Robertson-Tessi 2012 PMID 22051568). Defensible in-vitro value. *But* it's
  applied to the **bulk intratumoral Treg:CD8 count** ratio (13:1), whereas the
  assay is a **contact** ratio — a spatial-averaging mismatch that may
  over-suppress. Structural concern, not a "change 0.31" fix.

**Lead fix candidate:** verify / raise `k_CD8_T_pro` (replace the placeholder) —
directly narrows the 13:1 ratio by letting CD8 keep pace, is *replacing a
placeholder* not tuning anchored data, and attacks the binding gate. Secondary:
the R50 bulk-vs-contact-ratio spatial mismatch.

**Test for any candidate:** does it open the kill gate enough to make cd8_fc +
tumor_fold *co-reachable* (break φ=−0.345)? Run the gain probe (kill factor +
Treg:CD8 ratio) and a local prior-PC co-reachability smoke.

**GUARDRAIL FIRED (2026-06-02): the "raise k_CD8_T_pro" fix is dead.**
`k_CD8_T_pro` is anchored — Blessin 2021 (PMID via target) measured **~12% Ki67+
CD8 in PDAC** (SD 13.8%) → k_CD8_T_pro ~0.08–0.13/day. The `parameters_PDAC.m`
"placeholder" note is stale; the submodel target supersedes it. The Treg side is
the same kind of Ki67 anchor (30–60% Ki67+ → 0.2). **Both proliferation rates are
Ki67-anchored; Treg genuinely out-proliferate CD8 in PDAC.** The 4× asymmetry is
real biology — raising CD8 prolif fights data.

## ★ STRUCTURAL VERDICT (2026-06-02): the kill gate is mean-field and over-suppresses

With both prolif rates anchored, the binding issue is the **functional form of
the Treg kill-suppression gate**, not its parameters:

`k_C_Tcell_eff ∝ CD8/(CD8 + K_T_Treg·Treg)` uses the **bulk intratumoral Treg:CD8
count ratio**. R50_Treg = 0.31 is a correct in-vitro *contact*-ratio value
(Blood 2009) applied to the wrong (well-mixed bulk) quantity. Consequence — the
gate crushes killing at **any biologically realistic** Treg:CD8:

| Treg:CD8 (bulk) | kill gate `CD8/(CD8+3.23·Treg)` |
|---|---|
| 0.31:1 (R50) | 0.50 |
| 1:1 (CD8-rich responder) | 0.24 |
| 3:1 (realistic PDAC) | 0.09 |
| 13:1 (model) | 0.023 |

You need CD8 to *outnumber* Treg ~3:1 for half-killing — a phenotype real
responders don't require, because Treg suppression is **local/contact-dependent**,
not bulk-averaged. The mean-field gate makes Treg far too suppressive of
cytotoxicity at the tissue scale.

**Fix direction (structural, not a tweak):** reformulate the Treg
kill-suppression so it is less sensitive to the bulk count ratio — e.g. a higher
*effective* R50 for the bulk ratio (mean-field averaging dilutes local contact
suppression), a saturating/contact-limited suppression term, or decoupling
cytotoxic suppression from the bulk Treg pool. This is the binding constraint on
the whole treatment arm; the priming arm (Arm 1) only matters once this opens.

**Next test:** prototype a softened bulk-ratio gate (raise effective R50 for the
bulk term, keeping the contact-ratio biology) and check via the kill-factor gain
probe + prior-PC co-reachability whether cd8_fc + tumor_fold become co-reachable
(break φ=−0.345). This IS a structural change, so it needs the parity + dim-check
runbook, not just a param edit.

### ★ R50 SWEEP RESULT (2026-06-02): softening the Treg gate ALONE does nothing — CORRECTION

Median sweep of `K_T_Treg` (= 1/R50) at gvax_nivo, full evolve per value:

| R50 | K_T_Treg | kill gate | k_C_Tcell_eff | tumor_fold | cd8_fold |
|---|---|---|---|---|---|
| 0.31 | 3.226 | 0.023 | 1.5e-5 | 1.22× | 1.27× |
| 1.0 | 1.0 | 0.071 | 4.7e-5 | 1.22× | 1.27× |
| 3.0 | 0.333 | 0.187 | 1.2e-4 | 1.22× | 1.27× |
| 10.0 | 0.1 | 0.429 | 2.8e-4 | **1.22×** | 1.27× |

Opening the Treg gate **19×** leaves tumor_fold **flat at 1.22×**. Even the open
gate gives `k_C_Tcell_eff = 2.8e-4` vs `k_C1_growth = 0.01` → **kill is still 35×
below growth.**

**The earlier "Treg gate is THE binding constraint" verdict was incomplete.** The
kill rate is a **product of three independent suppressors**:
`k_C_Tcell_eff ∝ prefactor · (1-H_pore_T)[ECM 0.23] · CD8/(CD8+K_T_Treg·Treg)[Treg 0.023] · (1-Emax·H_TGFb)[TGFb 0.16]`.
Treg × ECM × TGFb = 8.5e-4 combined. Relaxing only Treg (→0.43) still leaves
ECM × TGFb = 0.037 (×27 suppression). Back-of-envelope: only with **all three**
relaxed does the intrinsic rate (~0.018/day) exceed growth (0.01) — margin just
1.8×, thin. **This is distributed multiplicative suppression**
(cf. `feedback_cloud_split_diagnostic`): no single gate is the rate-limiter; they
compound, so no single-knob fix (R50, or one Hill) can shrink the tumor.

**Revised fix direction — pick one, test before committing:**
1. **Multiplicative stacking is the bug.** Three independent suppressors
   multiplying (Treg × ECM × TGFb) may over-suppress vs biology (redundancy /
   dominant-gate / additive-in-log would be gentler). Structural reformulation of
   the kill-rate suppression composition.
2. **Intrinsic kill rate too low.** Even unsuppressed (~0.018) the margin over
   growth (0.01) is 1.8× — fragile. `p_T_kill_per_contact` / `v_T_search_volume`
   provenance, or `k_C1_growth` too high for the treated setting.
3. Both.

**Confirm first:** a combined relax (Treg gate open + ECM + TGFb Hills off) — does
tumor_fold cross below 1? If yes → multiplicative stacking is the culprit (fix #1).
If still no → intrinsic rate / growth (fix #2). Cheap median trace, do before any
structural edit.

### ★★ FINAL DIAGNOSIS (2026-06-02, CORRECTED): TWO-FRONT — low CD8 *and* over-suppression

**Correction of an earlier arithmetic error:** the TGFb factor uses
`Emax_TGFb_Teff = 0.4` (not the ~0.9 I first assumed) → TGFb factor 0.627, not
0.16. Clean back-out from the **baseline median** trace (real params):

`k_C_Tcell_eff = 1.5e-5 = prefactor · gate(0.023) · ECM(0.233) · TGFb(0.627)`
→ **prefactor (intrinsic, all gates=1) = 4.45e-3/day**, vs `k_C1_growth` = 0.01 →
**0.45×. Even with ALL three suppressors removed, the tumor still grows.**

(The combined-relax confirmatory trace was confounded — `d_crit_T` got
overwritten by the submodel overlay so ECM never relaxed — so this clean
analytic back-out from the baseline is the arbiter.)

→ **It is NOT purely the multiplicative stacking. The kill arm is co-limited on
two fronts:**
1. **CD8 too low** — prefactor ∝ CD8 (actually ∝ CD8² at low CD8, since the Treg
   gate also has CD8 in the numerator). At the model's CD8 (2.28e6) the intrinsic
   rate is ~2× below growth *before any brake*. The priming arm (Arm 1) is
   **co-binding, not moot** — earlier call was wrong.
2. **Multiplicative over-suppression** — Treg(0.023) × ECM(0.233) × TGFb(0.627) ≈
   3.4e-3 then crushes that already-sub-growth rate another ~300× to 1.5e-5.

To shrink the tumor you need **both**: less suppression **and** ~2× more CD8
(with full suppression no realistic CD8 helps — break-even needs CD8 ×670). This
is exactly why `cd8_fc ⊥ tumor_fold` and why every single-knob attempt failed:
the killing corner requires high CD8 AND open gates simultaneously, and the model
is deficient on both axes.

**Anchoring check:** `p_T_kill`=0.45 (in-vitro killing), `v_T_search`=1e-4 (Halle
2016), `k_C1_growth`=0.01 (Ryu/Desai), `Emax_TGFb_Teff`=0.4 — all anchored. So
the prefactor shortfall is a **CD8-magnitude** problem (priming), and the
suppression is a **composition** problem (stacking), not bad scalar params.

**THE FIX (two-front, both structural):**
- **Suppression composition** — reformulate `k_C_Tcell_eff` so Treg/ECM/TGFb
  don't multiply as independent brakes (dominant-gate `min()`, or saturating
  combination with a floor). Partly-redundant CTL-suppression mechanisms
  shouldn't triple-count.
- **Vaccine→CD8 magnitude** — strengthen the priming arm so treated CD8 is
  ~2–4× higher (the Arm-1 chain: mAPC→mcDC1 dilution + mcDC1→CD8 amplification).

Neither alone suffices (R50 sweep: suppression-only flat; f-sweep: priming-only
flat). **Test gate before any structural edit:** a *properly* combined relax
(suppression softened in the rule AND CD8 boosted) → tumor_fold<1 and cd8_fc + 
tumor_fold co-reachable. Both are `Teff_module.m` / APC-arm changes → dim-check +
`make parity` + fresh SBI.

**End of diagnostic chain:** binding constraint = a two-front kill deficit
(CD8 magnitude × multiplicative suppression) on `k_C_Tcell_eff`. Not a parameter;
not a single mechanism.

### EC50-corner check (2026-06-02): composition vs EC50 placement

Where each kill-suppressor sits vs its own half-max (baseline median, gvax_nivo d21):

| brake | state vs EC50 | verdict |
|---|---|---|
| **TGFβ** | `V_T.TGFb`=0.84 / `TGFb_50_Teff`=0.14 = **6× EC50** → H=0.93 | deep; **`TGFb_50_Teff` may be too low — audit provenance** (cheap re-anchor) |
| **Treg** | Treg:CD8 13:1 / R50 0.31 = **42× past R50** | deep but **anchored** (Ki67 burden + Blood2009) — not an EC50 artifact |
| **ECM** | `H_pore_T`=**0.767**, but `d_pore`=3.3µm > `d_crit_T`=2.3µm | ⚠️ **INCONSISTENT** — formula `1/(1+(d_pore/d_crit)^n_pore)` with these values gives **0.19**, not 0.77. Either the trace `d_pore` column isn't what feeds `H_pore_T`, or it's over-computed. **Resolve before recompose — if ECM exclusion is mis-stated, fixing it is far cheaper.** |

**Implication:** the max-suppression corner is *partly* questionable individual
terms (TGFβ EC50, the `H_pore_T` discrepancy), not purely the multiplicative
composition. **Revised next step: resolve the `H_pore_T` 0.77-vs-0.19 discrepancy
+ audit `TGFb_50_Teff` provenance BEFORE the structural recompose.** Only the Treg
gate is genuinely anchored-deep. If two of three brakes relax via cheaper fixes,
the composition change shrinks (or the priming arm becomes the dominant remaining
front). Then implement Option 1 (merge Treg+TGFβ, keep ECM separate) + priming
boost together, test as a pair.

### ★ EC50-CORNER RESOLVED (2026-06-02): both "cheap-out" flags were the submodel-overlay confound — both brakes are anchored

Both cheap escape hatches are **dead**. The EC50-corner addendum computed the Hill
values from `parameters_PDAC.m` **defaults**, but the trace was run with
`trace_at_submodel_medians.py`, which overlays submodel-posterior medians on top of
the base XML (see Gotchas). Checking the **actual XML the trace ran with**
(`/tmp/sweepK_0.3333/param_submodel_median_*.xml`) closes both:

**1. `H_pore_T` — NOT a bug.** The trace XML carries submodel-overlaid ECM params,
not the defaults:

| param | default | submodel overlay (trace XML) |
|---|---|---|
| `d_pore_ref` | 3.5 | **6.12** |
| `d_crit_T` | 2.3 | **4.66** |
| `n_pore` | 4 | **3.47** |

`H_pore_T = 1/(1+(d_pore/d_crit_T)^n_pore)` with the sim's own `d_pore=3.31` and
these overlaid params = **0.765** — exactly what the sim reports. The "0.19" in the
addendum used the *default* `d_crit_T=2.3, n_pore=4`. The d_crit_T/n_pore/d_pore_ref
trio is jointly inferred from the ECM submodel targets (Wolf 2013 d_pore_ref, etc.),
so `(1-H_pore_T)=0.235` is **data-anchored**, not over-computed.

**2. `TGFb_50_Teff` — NOT too low / NOT a free knob.** The trace XML uses
`TGFb_50_Teff = 0.061` (submodel posterior from `TGFb_50_Teff_PDAC_deriv001`,
Robertson-Tessi 2012 + Ahmadzadeh 2005 plateau), **not** the 0.14 default the
addendum audited. `H_TGFb_Teff = 0.845/(0.845+0.061) = 0.933` (sim confirms 0.9326),
factor `(1-0.4·0.933) = 0.627` — matches the FINAL DIAGNOSIS. Lowering the EC50 to
the submodel value moves the factor only ~0.66→0.63 because TGFβ already saturates
the Hill. Anchored.

**Net:** all three kill-suppressors are data-anchored under the submodel posterior —

| brake | sim factor | anchor |
|---|---|---|
| ECM `(1-H_pore_T)` | 0.235 | Wolf 2013 ECM submodel (`d_crit_T`/`n_pore`/`d_pore_ref`) |
| TGFβ `(1-Emax·H)` | 0.627 | Robertson-Tessi 2012 + Ahmadzadeh 2005 (`TGFb_50_Teff`, `Emax`) |
| Treg gate | 0.023 | Blood 2009 R50 + Ki67 burden |

There is **no cheap EC50 re-anchor**. The two-front structural verdict stands
unchanged and is now the *only* remaining path: (a) reformulate the multiplicative
suppression composition (Option 1: merge Treg+TGFβ, keep ECM separate), AND (b)
boost the vaccine→CD8 priming magnitude. Implement and test the pair together
(dim-check + `make parity` + fresh SBI). The EC50-corner detour added no new knob;
proceed to prototype.

**Method note for future traces:** the EC50-corner mis-fire is the
`trace_at_submodel_medians.py` overlay confound again (cf. Gotchas, and memory
`feedback_csv_sigma_shadowed_by_submodel`). When sanity-checking a Hill value
against its formula, read the EC50/threshold params from the **trace XML actually
run**, never from `parameters_PDAC.m` defaults.

### GROWTH-RATE BENCHMARK (2026-06-02): the doc's "vs growth 0.01" used the wrong number, but Gompertz makes the *effective* growth ~0.020 — so the two-front picture survives

Two corrections, in sequence. First: every "vs growth 0.01" comparison in this doc
used the `parameters_PDAC.m` literature default, but the trace XML runs the
**submodel posterior `k_C1_growth = 0.0495/day`** (`invgamma` median 0.0495, CV
0.19, tight — Ahn2017 + Jang2015 VDT + organoid 7-day-doubling) — the same
default-vs-overlay confound as the EC50 corners.

**But the bare 0.0495 is NOT what the kill competes against.** Growth is
**Gompertzian**: `dC1/dt = k_C1_growth · C1 · log(C_max/(C_total+cell))`. At the
operating point the log-factor is **0.41** (C_total/C_max ≈ 0.66, stable 0.39–0.42
across the 0–30d window), so the **effective gross growth = 0.0495 · 0.41 ≈
0.0202/day**. (My first growth-correction compared the kill against the bare 0.0495
and concluded "11× short / 0.089×" — that was wrong: it ignored Gompertz. The honest
benchmark is the Gompertz-effective 0.0202.)

**Corrected kill-vs-effective-growth balance** (prefactor back-out re-verified from
trace columns: `9.59e-5 / (ECM 0.235 · Treg-gate 0.148 · TGFb 0.627) = 4.4e-3`
unsuppressed ceiling at model CD8 ≈ 2e6):

| quantity | value (eff. growth 0.0202) |
|---|---|
| unsuppressed kill ceiling / eff-growth, model CD8 | **0.22×** |
| CD8 multiple for *unsuppressed* break-even | **~4.6× (cd8_fc ~5.8 ≈ observed responder)** |
| unsuppressed, at observed responder cd8_fc≈6 | **1.03×** (break-even) |

→ **The handoff's TWO-FRONT diagnosis survives, and is ~4–5× short on EACH front**
(the doc's earlier "2× short" used growth 0.01; the truth with eff-growth 0.020 is
~4–5×). Priming CD8 to the observed responder level (cd8_fc≈6) brings the
**unsuppressed** kill to break-even — but the suppression then re-kills it:

**Quantitative target sweep** (`kill / eff-growth 0.0202`, anchored brakes):

| composition @ CD8 | model (cd8_fc 1.27) | responder (cd8_fc≈6) |
|---|---|---|
| current (product of all 3) | 0.001 | 0.014 |
| Option 1 (merge Treg+TGFβ, ECM separate) | 0.001 | 0.022 |
| dominant-gate (single worst brake only) | 0.005 | 0.094 |
| dominant-gate + R50 mean-field correction | 0.037 | **0.242** (capped by ECM 0.235) |

Even at observed responder CD8 where the *unsuppressed* rate hits break-even, every
suppression composition stays dead: the bulk Treg gate (0.094 even at 6× CD8) and,
once that's relaxed, the **anchored ECM access brake (0.235)** each independently
hold the kill 4–70× below growth. **So both fronts are real and co-binding:** CD8
magnitude (~4.6× needed) AND the suppression composition (Treg gate + ECM access).

### ★★★ UNIFIED STRUCTURAL DIAGNOSIS (2026-06-02): mean-field bulk-density killing — a co-binding two-front deficit

The kill rate
`k_C_Tcell_eff = p_T_kill · v_search · (CD8/V_T) · (1-H_pore_T) · CD8/(CD8+K·Treg) · (1-H_PD1) · (1-Emax·H_TGFb)`
uses **bulk whole-tumor-averaged densities** for BOTH the cytotoxic prefactor
(`CD8/V_T`) AND the Treg-suppression gate (`Treg/CD8`). Mean-field averaging is
wrong in the same direction twice:

- **prefactor too weak** — real CTLs co-localize at tumor nests; effective *local*
  CD8 density ≫ the V_T-bulk average. The bulk-density ceiling (4.4e-3 = 0.22× of
  eff-growth) needs ~4.6× more CD8 to reach unsuppressed break-even. The priming arm
  (Arm 1) is genuinely co-binding here.
- **Treg gate too strong** — bulk Treg:CD8 crushes the gate to ~0.02–0.09 across the
  CD8 range; Treg suppression is local/contact-dependent, not bulk-averaged (per the
  STRUCTURAL VERDICT section). Plus the **anchored ECM access brake (0.235)** sits
  behind it — once the Treg gate opens, ECM becomes the next 4× wall.

**Fix space (revised, honest):**
1. **Re-anchor the growth target to the clinical VDT (recommended — highest leverage,
   cheapest).** The model grows **2.6× too fast vs its own clinical calibration
   data** (Growth-target audit below). Correcting it lowers effective growth from
   0.020 to clinically-consistent ~0.008, at which the unsuppressed kill ceiling is
   0.55× of growth (vs 0.22×) — nearly adequate at model CD8.
2. **Reformulate the kill rate for spatial co-localization** — replace the bulk
   `CD8/V_T` prefactor and bulk `Treg/CD8` gate with local-effective densities
   (co-localization / infiltration-fraction factor), per the `Teff_module.m:333`
   TODO. Lifts the ceiling AND softens the Treg gate together.
3. **Recalibrate effective kill efficiency** (`p_T_kill·v_search`) upward to stand in
   for unmodeled co-localization, keeping the bulk form. Cheaper, less principled.

Likely combine #1 (growth re-anchor) with a priming-arm boost (Arm 1) toward
cd8_fc≈6, then check whether the suppression composition still needs softening.
**Test gate:** properly combined relax (growth re-anchored / suppression softened AND
CD8 boosted) → tumor_fold<1 and cd8_fc+tumor_fold co-reachable (break φ=−0.345).

### ★★★ GROWTH-TARGET AUDIT (2026-06-02, per user request): the model grows ~2.6× too fast vs its own clinical VDT data — the VDT submodel forward-model ignores Gompertz+death

The `k_C1_growth` submodel posterior (0.0495) is built from **three** targets, all
mapping doubling-time → rate via the **naive exponential** `VDT = ln(2)/k`:

| target | VDT | implied k | regime |
|---|---|---|---|
| Ahn2017 (CT, n=100) | 132.3 d | 0.0052 | in-vivo whole-tumor volume |
| Jang2015 (MRI, n=22) | 151.7 d | 0.0046 | in-vivo whole-tumor volume |
| Usman2022 organoid | 7 d | 0.099 | in-vitro low-density intrinsic |

The posterior split the difference at 0.0495. **But `VDT=ln(2)/k` is the wrong
forward-model for the in-vivo VDT targets**: the full model applies a **Gompertz
factor (0.41 at the operating point) AND subtracts death (0.003)** on top of
`k_C1_growth`. So the realized in-model doubling ≠ `ln(2)/k`.

**Direct check (trace):** the model's C1 grows 6.64e8 → 9.82e8 over 30 d (gvax_nivo;
kill negligible at 1.5e-5, so ≈ untreated) → **realized net doubling = 53 days**.
The clinical VDT data it was calibrated against is **132–152 days**. The model
tumor grows **2.5–2.9× too fast vs the very data that constrains its growth rate.**

To make the model's *realized* (Gompertz+death) doubling match clinical VDT
(~140 d), solve `k·0.41 − 0.003 = ln(2)/140`: **`k_C1_growth ≈ 0.020`** (not
0.0495), giving effective growth **0.008/day**. At that growth the unsuppressed kill
ceiling (4.4e-3) is **0.55×** — and at observed responder cd8_fc≈6 the unsuppressed
kill is ~2.6× growth, with margin to spare even after partial suppression. **A large
fraction of the apparent "hopeless kill arm" is the model growing ~3× too fast.**

**Two ways to read the organoid tension (needs a modeling decision):**
- **(a) Re-derive the VDT targets with a Gompertz-aware forward-model** (or
  self-consistently target the model's realized doubling to clinical VDT), and treat
  the organoid (0.099) as an in-vitro *intrinsic* upper bound that should NOT
  directly set the in-vivo net rate. → lowers `k_C1_growth` to ~0.020.
- **(b) Keep organoid-intrinsic (0.099) as the true cell-cycle rate and add the
  missing loss mechanism** — even at the *current* 0.0495 the model can't reach
  clinical 140d (it nets 53d); at the organoid's 0.099 it'd be ~18d. The model lacks
  the quiescence / hypoxia / necrosis loss (~0.03/day) that bridges intrinsic
  proliferation to clinical net growth in real PDAC. This is a model-structure gap
  independent of the kill arm.

Either way, the model presently reproduces neither the clinical VDT (too fast by
2.6×) nor a self-consistent intrinsic→net bridge. **This is the highest-leverage,
cheapest front: a correct growth calibration removes most of the kill deficit before
any kill-rate or priming structural change.** Recommend (a) as the immediate move,
with (b) flagged as a follow-up model-structure question.

### ★★★★ TERMINAL CONCLUSION (2026-06-02): growth re-anchor is NOT cheap — it's coupled to a carrying-capacity redesign. The treatment targets are growth/C_max-limited, not kill-limited.

Prototyping (a) in a worktree (organoid → `excluded/`, regen → `k_C1_growth = 0.008`)
**broke `evolve_to_diagnosis`**: at the clinical-VDT growth the tumor **hard-caps at
1.47 cm** (confirmed not a timescale artifact — tested to 40000 d / 110 yr) and never
reaches the 3.2 cm diagnosis target. Threshold sweep: k=0.015 → 2.89 cm, k=0.020 →
reaches 3.2 cm. So the model needs `k_C1_growth ≥ ~0.020` (≈3× the clinical VDT) just
to grow a diagnosis-size tumor.

**Why — the carrying capacity, not the kill rate, is the binding structure.** Reading
the actual equations (not the kill arm):
- Growth is Gompertzian on `C_max` (`cancer_module.m:66`):
  `k_C1_growth · C · log(max(C_max/(C_total+cell),1))` — hard-stops at `C=C_max`.
- `C_max` is **redefined in `fibroblast_module_enhanced.m:335`**, NOT just vascular:
  `C_max = (V_T.K + k_stroma_support·Σ w_i·CAF_i) · (1 − phi_collagen/(phi_collagen+phi_col_50_Kmax))`.
  At the k=0.020 diagnosis state: `C_max=9.2e8`, of which **vascular `V_T.K` is only
  17%** — the rest is **stromal support (83%)**, collagen-barrier-modulated.
- `V_T` volume **expands with cell count** (`fibroblast_module_enhanced.m:799`):
  `V_T = V_Tmin + (C_x+C_total)·vol_cell + … + V_T.collagen/rho_collagen`. So there is
  **no fixed physical packing limit** — cells always "fit"; `C_max` is the only brake.
- The tumor stalls when net growth `k·log(C_max/C) − k_C1_death` → 0, i.e. at
  `C/C_max = exp(−k_C1_death/k)`. The death term (0.003) is part of the brake.
- `C_max` is **self-referential** (stromal support ∝ `C_total` via the CAF cap
  `f_stroma_max·C_total`) yet sub-linear at scale (vascular `V_T.K`∝C^(1/3),
  collagen barrier rises). Net effect: at the k=0.008 stall (1.47 cm), `C_max ≈ 8e7`
  — **~11× lower than the 9.2e8 at the 3.2 cm state.** A slow tumor builds less
  stroma → lower `C_max` → caps smaller. Self-limiting spiral.

**The inconsistency triangle (pick two — the model can't have all three):**
1. hypovascular/desmoplastic PDAC (anchored: Xiang 2014, Provenzano/Jacobetz) → low `C_max`
2. clinical VDT 132–152 d → `k_C1_growth ≈ 0.005–0.008` (Ahn/Jang)
3. reaches 3.2 cm at diagnosis (clinical fact)

The model "resolved" this by inflating `k_C1_growth` ~6× (organoid-anchored, 0.0495),
which **is why immunotherapy can't shrink the tumor**: the inflated growth (eff. ~0.020)
outruns the kill ceiling (4.4e-3). **The organoid target's inflation is load-bearing —
it compensates for the carrying-capacity structure.** Excluding it (correct in
principle, mirrors the already-excluded Kim2017) and the carrying-capacity fix are
**coupled: they must ship together.** Until the fix lands, the organoid stays ACTIVE
(removing it breaks the model).

**This reframes the entire frozen-target history.** Cy, PD-L1, cytokines, the
suppression recompose — every prior cycle worked the kill/suppression/priming
machinery, but the binding constraint was always growth × carrying-capacity. The
handoff's "two-front kill fix" was destined to be insufficient. **No kill-arm change
can unfreeze `tumor_fold` while growth is inflated.**

**What this means for next steps:** the treatment-response targets are blocked behind
a **carrying-capacity / growth / vasculature / stroma equation redesign** — a scoped
structural sprint, not a parameter edit and not a kill-arm change. Full scoping,
evidence, candidate directions, and the first diagnostic to run are in the handoff:
`notes/HANDOFF_growth_carrying_capacity_redesign.md`.

**Bankable results from this session (durable):** (1) EC50 corners are non-issues
(submodel-overlay confound) — committed; (2) the doc's growth benchmark was the same
confound (eff. growth ~0.020, not 0.01); (3) organoid target is wrong-quantity
(intrinsic vs net in-vivo), exclusion deferred & coupled to the fix; (4) **root cause
of the frozen treatment arm = growth/C_max structure, not the kill arm.** STOP the
kill-arm/suppression/priming line.

---

## ★★★★★ POST-C_cap0 RE-INVESTIGATION (2026-06-02, after PR #221 merged): the kill-arm verdict above is OBSOLETE; cd8_fc is a soft, reachable near-miss with no fixable driver

Everything above this line was traced under the **old inflated growth** (`k_C1_growth`
≈ 0.0495, eff. ~0.020). PR #221 (C_cap0 floor + `k_C1_growth=0.008` + organoid
exclusion) changed exactly that. Re-traced against merged-main (fresh local binary,
run `figures/sbi_multi`, model_version `multi_scenario_v5_qual_migration`):

**1. The "Treg-wall / two-front structural" verdict is dead.** At t=21 the cloud-median
Treg:CD8 ratio **flipped** to ~0.4:1 (was 13:1) — CD8 now *outnumbers* Treg in the bulk.
Median `k_C_Tcell_eff` ≈ 1e-3/day is now competitive with the de-inflated growth, and
p95 (~0.25) is far above it. The kill gate is no longer the binding wall. C_cap0 lifted
`cd8_fc` 2.3→5.1× and `tumor_fold` 1.57→1.1×; both are now **reachable near-misses**
(cd8_fc obs ~6 at p≈0.088, post_q95 5.1; tumor_fold obs ~0.84 just below post_q05).
`corr(cd8_fc, tumor_fold) ≈ −0.07` — essentially independent now, not the φ=−0.345
trade-off. **cd8_fc is the binding target; tumor_fold shrinkage is ~20% reachable.**

**2. cd8_fc is drive-limited, not ceiling-limited.** Median in-tumor CD8 fill is ~4% of
`rho_CD8_max·V_T`; `corr(cd8_fc, fill) ≈ 0`. `rho_CD8_max` is not the lever.

**3. The asymmetric-driver hunt came up EMPTY (do not redo).** Cloud-split (n=125,
corrected t=21) + counterfactual sweeps converge: **no free lever moves cd8_fc.**
- Cloud-split: cd8_fc has no strong separator (all |sep_z| ≤ 0.56). The levers with
  real leverage (`k_T_activation_per_APC`, `n_T_expansion_burst`) are submodel-anchored
  and pinned tight, so barely vary in the posterior.
- Sweeps (at corrected t=21): `k_cDC1_Ag_transfer` ×100 → flat; `f_mAPC_mcDC1_fate`
  0.3→0.9 → flat; `q_CD8_T_in` ×25 → *down* (raises t=0 baseline, cancels in the fold);
  `k_APC_mig_ID_LN` ×9 → p90 tail 2.76→3.4 (best, still ≪6); `v_T_search_volume` ×16 →
  cd8 flat, tumor_fold med 1.3→1.17. The vaccine-specific priming boosters ARE the
  structural-priming levers and they're flat (vaccine mcDC1 diluted by the homeostatic
  pool; the fold is a ratio that cancels scale). Confirms the earlier `f`-sweep.

**4. The priming anchors don't support raising cd8_fc — they point the OTHER way.**
The only levers with leverage are `n_T_expansion_burst` (Butz1998, acute LCMV mouse —
YAML: *"upper bound... true clonal bursts in PDAC likely smaller"*, tme_compat low) and
`k_T_activation_per_APC` (Bousso2003, 1µM-gp33 LN imaging, young tumor-free mice,
tme_compat moderate). Both anchors are permissive-context upper bounds; the data says
PDAC priming should be **equal or weaker**, not stronger. Raising them to hit cd8_fc=6
would be tuning against the evidence (`feedback_submodel_targets_are_data`).

**5. Reachability says it's not structural either.** cd8_fc obs IS reachable
(`diagnostics/prior_joint_reachability.csv`: gvax_nivo 8.6% of prior draws in CI95
[2.70, 8.85]; gvax-mono CI95 **[1.58, 54.3]** → 33%, basically non-binding due to the
n=10 below-detection patient). Reachable-in-tail → posterior *could* pull there; it
doesn't only because the cd8_fc corner is thin joint mass.

### TERMINAL VERDICT (post-C_cap0): cd8_fc ~5.1 is correct behavior given the priming biology — accept the near-miss
The model's cd8_fc ceiling matches what the priming data implies (mouse acute-infection
anchors cap intrinsic expansion; PDAC expected lower), and obs ~6 sits inside the
target's own wide n=10 uncertainty. There is **no principled fix** that moves cd8_fc
further: no free driver (sweeps flat), and the anchored levers are upper bounds. STOP
the cd8_fc/priming line — C_cap0 already did the real work. Only legitimate future move
is a *data*-side multi-source replacement of the cd8_fc target itself (independent PDAC
neoadjuvant paired pan-CD8 fold), not a model change.

**Method bug fixed this session:** `scripts/trace_at_posterior_overlay.py` read
`iloc[-1]` = scenario `stop_time` (t=30 for gvax_nivo), not the requested
`--t-end-days` — silently mis-reading every day-21 decomposition. Now interpolates to
`t_end_days`. `cascade_gain.py` was always fine (it interpolates to `readout_t`).
