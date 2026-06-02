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

### Arm 3 — macrophage / m2tam  (cascade `m2tam`)  — TODO

Separate miss (`m2tam_pct` 4× high). Build a polarization cascade
(M0→M2 drivers vs M1) and find its rate-limiter (`k_M2_pol`, `k_Mac_death`,
IL-10/IL-6 Hills).

## Running rate-limiter map

| arm | rate-limiter | fix tested | result |
|---|---|---|---|
| GVAX→CD8 | mAPC→mcDC1 (+ mcDC1→CD8) — but moot, see kill arm | `f_mAPC_mcDC1_fate` 0.3→0.9 | ✗ no effect |
| **CD8→kill** | **★ Treg:CD8 = 13:1 crushes kill gate to 0.023** | — | binding constraint |
| macrophage | TBD | — | — |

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
