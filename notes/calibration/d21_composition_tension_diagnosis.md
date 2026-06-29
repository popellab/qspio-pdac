# d21 immune-composition tension — why the CD8/CD4 cluster won't drop below 2σ

> **⚠️ SUPERSEDED for cd4_pct (2026-06-21).** This note's verdict that `cd4_pct` is an
> "irreducible cellularity/multi-target conflict" is **overturned**. Fresh v29 PPC shows
> the median is ON the data — the 8.1/6.4σ is pure *over-dispersion* (both tails: ~28%
> saturate >0.20, ~11.5% collapse <0.01), caused by the in-tumor autocatalytic-logistic +
> no-death T-pool structure (a bifurcation), not a cellularity conflict. The "v29
> structural terminus" framing is also wrong. See
> **`notes/calibration/cd4_pct_bistability_formulation.md`** (diagnosis + math) and
> **`scratch/revert_candidates.md`** (the v5→v29 revert/reconsider list, the CD8
> source-flux trace, and the scoped influx–death-skeleton + shared-ceiling fix). The CD8
> source-flux trace (2026-06-21) shows in-tumor proliferation is load-bearing (99% of
> source; trafficking dead), so the fix is source-substitution, not deletion.

**Date:** 2026-06-17 (after k_vas_decay fix, v14 launched)

## The finding

After the v13 CD8 throttle and the v14 k_vas_decay surface-term fix, the
forward-model audit queue is **exhausted** for the remaining failing targets.
The dominant failing cluster (~18 of 24 targets ≥2σ) is a single coherent
**multi-way immune-composition tension**, not a set of independent misfits.

gvax_neoadjuvant d21 fractions (v13 posterior-predictive median vs target median):

| fraction        | model PP | target | model is        |
|-----------------|----------|--------|-----------------|
| cd8_pct_nonLA   | 0.055    | 0.080  | LOW             |
| cd4_pct_nonLA   | 0.028    | 0.055  | **2× LOW**      |
| cd8exh_pct_nonLA| 0.012    | 0.006  | 2× HIGH         |
| treg_pct_nonLA  | 0.019    | 0.006  | 3× HIGH         |
| m2tam_pct_nonLA | 0.035    | 0.007  | **5× HIGH**     |
| cd8cd137_inTLA  | 0.045    | 0.015  | 3× HIGH         |

The model's infiltrate is **over-weighted to suppressive/exhausted cells**
(M2 TAM, Treg, exhausted CD8) and **under-weighted to conventional CD4/CD8**.
The 5× m2tam over-abundance with simultaneously LOW cd4/cd8 is the classic
**denominator signature**: too many TAMs inflate the %-of-total denominator and
deflate every lymphocyte fraction (see `project_macrophage_abundance_arm`).

## Why there is no clean forward-model fix

Lever analysis on the abundance/composition drivers:

- **k_Mac_death** (the abundance lever): audit verdict **CLEAN** — production and
  the BrdU assay are both bare first-order; `1−exp(−kT)` is the correct integral.
  No omitted nonlinearity. The only caveat is a turnover-balance *quantity
  identity* (BrdU proliferation ↦ death assumes in=out), not a forward-model
  defect. Re-anchoring it higher (to shrink TAM abundance) needs **new
  BMDM-survival data** — the queued P1 extraction in
  `notes/calibration/m2_m1_bottleneck_flux_analysis.md`, not a code edit.
- **k_Mac_rec**: has a real omission (drops the `H_vasc` vascular-access gate),
  but biased **LOW** → "correcting" it would recruit *more* TAMs, the wrong
  direction for a 5× over-abundance.
- **k_M2_pol**: known non-lever (the m2tam miss is abundance, not the M1/M2
  split). `phi_M2_skew ÷3` is a real audit flag but doesn't move m2tam.
- **collagen (k_col_deg / f_col_basal)**: audit said biased toward collagen-LOW,
  but the prior-predictive q50 (18.2) is already **above** the target (9.84) at
  the operating point → the fix is wrong-direction. Skipped.
- **k_Treg_pro_tumor / k_Th_pro_tumor**: occupancy at the data point is only
  0.14–0.18 → bias ~1.2×, negligible (downgraded in the audit).

So the suppressive-skew + denominator inflation is genuinely **structural**. It
maps onto known, already-scoped workstreams:

1. **TAM over-abundance** → `project_macrophage_abundance_arm` /
   `project_ccap0_carrying_capacity_floor` (C_cap0 denominator) and the queued
   **k_Mac_death BMDM-survival extraction** (`project_il10_il6_tissue_targets`).
2. **Treg/Th skew** (treg too high, conventional CD4 too low) →
   the CD4/Treg-niche balance (v9 line; treg_pct still 3× high).

These are larger than a forward-model audit fix and were deliberately parked as
projects. Fixing the TAM denominator alone would help cd4/cd8 but *worsen* the
treg/cd8exh fractions (which are high in absolute terms too) — confirming it is a
true multi-way tension requiring a coordinated structural change, not one lever.

## What v14 banks

k_vas_decay (Hahnfeldt surface-term forward-model fix) — touches the clinical /
vasculature axis (clinical_progression cd8_density_declines, treg_cd8_ratio_rises,
and the long-horizon scenarios), not the d21 composition. Expected to move a few
mid-σ mechanistic-trend targets; will NOT dent the CD8/CD4 cluster (different
mechanism). v14 also refreshes the current-prior pool for further structural
diagnosis.

## Next structural angle (for v15)

The highest-leverage shared driver is the TAM denominator. The two tractable
routes, in order of cleanliness:
1. **k_Mac_death re-anchor** — extract a BMDM/TAM half-life submodel target that
   challenges the turnover-balance assumption (TAMs accumulate in PDAC; in-vivo
   half-life may exceed the BrdU-implied turnover). If death is genuinely faster
   than the current anchor, abundance drops, denominator shrinks, cd4/cd8 rise.
2. **C_cap0 denominator** — the carrying-capacity floor work already in flight.

---

## CORRECTION (v14 result, 2026-06-17)

The "structural wall / audit exhausted" conclusion above was **WRONG**. v14
(k_vas_decay) improved the entire CD8/CD4/m2tam composition cluster by 1–5σ
(cd8_pct gvax_nivo 13.6→8.9, cd8exh gvax 16.4→11.9, m2tam gvax 9.2→6.4,
cd4_pct gvax 8.6→6.7; mean W 2.86→2.31, 22 failing vs 24). Coherent across the
whole cluster → signal, not reseed noise.

**Mechanism:** k_vas_decay is a hidden **carrying-capacity / denominator lever**.
The old value (0.004) collapsed vasculature → K crashed during evolve_to_diagnosis
and the 21-day window → C_total (the %-denominator) too small → suppressive
fractions (m2tam/treg/cd8exh) inflated. Restoring k_vas_decay restores K → the
denominator → fractions fall toward data. This is the "check the C_cap0 denominator
first" intuition — k_vas_decay was a major denominator driver in disguise.

**Revised strategy:** the composition cluster IS movable via carrying-capacity /
denominator levers. Keep pulling them. Next = **k_C1_growth** (audit HIGH flag #1):
bare-exponential forward model vs production Gompertzian log-throttle → ~3× too HIGH
→ wrong tumor growth / carrying capacity → wrong denominator. Same fix pattern as
k_vas_decay. Then C_cap0. Regressions to watch: cd8cd137_inTLA_urelumab (1.0→3.2,
newly failing) and treg_pct_gvax (3.1→3.8).

---

## C_max is the AGGREGATE carrying capacity, not just K (2026-06-17)

While renaming the cryptic species `K` → `K_vasc`, found that `C_max` (the
Gompertzian denominator) is NOT `V_T.K`. cancer_module.m:105 initializes
`C_max = V_T.K`, but **fibroblast_module_enhanced.m:355 RE-DEFINES it** at
assembly time:

```
C_max = (C_cap0 + K_vasc + k_stroma_support*(k_stroma_myCAF*myCAF
         + k_stroma_iCAF*iCAF + k_stroma_apCAF*apCAF))
        * (1 - phi_collagen/(phi_collagen + phi_col_50_Kmax))
```

So the cancer carrying capacity = (C_cap0 floor + **vascular K_vasc** + CAF
stromal support) × collagen-barrier factor. `K_vasc` is only the vascular term.

**Three roles `K_vasc` plays** (why k_vas_decay had such reach):
1. Vascular carrying capacity (own Hahnfeldt dynamics).
2. A term inside the aggregate `C_max` (Gompertzian denominator).
3. The immune-access gate: `vasc_ratio = K_vasc/V_T` → `H_vasc`, which gates
   T-cell extravasation AND macrophage/MDSC recruitment (Teff_module). So
   k_vas_decay also changed how many immune cells get INTO the tumor, not just
   the %-denominator.

**Implications for k_C1_growth:** L = log(C_max/(C+cell)) must use the FULL
aggregate C_max (C_cap0 + K_vasc + CAF stroma, ECM-modulated), traced from the
model at the operating point — NOT K_vasc alone. Pin via a qsp_sim trace dumping
the computed `C_max` and `C_total` at diagnosis.

**Stale rationale flagged (not yet fixed):** k_stroma_support_hwang2008 YAML
still describes `C_max = (V_T.K + k_stroma_support*aPSC_total)*(1-phi/...)` —
references the RETIRED `aPSC_total` species and the pre-C_cap0 / pre-CAF-subtype
C_max form. Descriptive only (the submodel forward model is standalone), but
should be refreshed to the current aggregate form.

---

## 2026-06-18 update — C_cap0 ruled out; the residual miss is the CD8 NUMERATOR (net-rate knife-edge)

After v14 (k_vas_decay) shipped, the plan was C_cap0 as the next denominator
lever. Traced it at the gvax_nivo d21 operating point (`figures/sbi_multi`,
8 posterior overlays, `scripts/trace_at_posterior_overlay.py`). Two results
overturn the denominator framing for the residual cluster:

### C_cap0 is NOT a working denominator lever
- C_cap0 is a **fixed constant** (1.7e9 cell), not in `pdac_priors.csv` — SBI
  never touches it. Hand-tuned tumor_fold handle, `derivedFrom={}`, no anchor.
- Sweeping it ×0.1→×30 (absolute 1.7e8…5.1e10): **C_total at d21 is flat**
  (3.77e8 → 4.24e8 → 3.74e8). The tumor does not grow into the expanded
  headroom over the 21-day window, so the floor is inert as a denominator lever.
- Worse, raising C_cap0 *raises* the immune numerators (CD8 1.72e8→3.3e8) via
  larger V_T → more volume-scaled recruitment, pushing fractions the WRONG way.
- **Do not pursue C_cap0.** (Same class of mistake as the reverted k_C1_growth:
  a structurally-plausible lever that moves the d21 composition the wrong way.)

### Where v14's win actually came from — and why it's exhausted
Sweeping k_vas_decay back toward its old v13 value (×40 ≈ 0.0042):
- C_total 3.77e8 → 2.87e8 (denominator genuinely moves with the **vascular** cap,
  unlike the inert C_cap0 floor — K_vasc gates growth dynamics + vascular supply).
- H_vasc 1.0 → 0.48 (immune-access gate). In the v14 regime H_vasc is **pinned
  at 1.0**, so neither lowering k_vas_decay further nor any C_max term helps more.

### The residual miss is the CD8 numerator, not the denominator
Observable: `cd8_pct = CD8_total_T / nucleated_total_T` (denominator = cancer +
all immune + all CAFs/qPSC). At d21 gvax_nivo: model **0.17** vs observed
**0.082** (2.1× high). Denominator breakdown: CAF 44%, cancer 24%, **CD8 17%**,
rest ~15%. The baseline `cd8_density` targets (absolute cells, not fractions)
ALSO fail → this is CD8 over-set, not a denominator artifact.

### Root cause: net-rate knife-edge in in-tumor CD8 self-renewal
`rho_CD8_max` (cap) and `k_CD8_T_pro` (expansion) are **both submodel-anchored**;
the joint posterior sits on the submodel anchors (rho_CD8_max 3.0e7 ≈ anchor
3.2e7; k_CD8_T_pro 0.18–0.245). Editing the CSV priors is a no-op (shadowed).

In-tumor CD8 production is logistic
`k_CD8_T_pro·CD8·(1 − CD8/(rho_CD8_max·V_T))` against linear death
`k_CD8_death·CD8` (=0.1) + exhaustion drains (Teff_module.m:242,263). Net per-cell
rate `k_CD8_T_pro·(1−occ) − losses` is either positive (CD8 → ~94% of cap;
cd8_pct↑) or negative (CD8 collapses). Sweep confirms a **knife-edge**:
k_CD8_T_pro 0.18 → 0.09 drops CD8_total 1.16e8 → 3.5e4 (≈3000×). There is **no
smooth intermediate operating density** — the cd8_pct=0.082 level is not reachable
by tuning k_CD8_T_pro. This is the SAME pathology the recent
`Treg niche fix (Proposal 1)` eliminated for Treg (commit 7024a16:
"make rho_Treg_max bind, kill the net-rate knife-edge").

Contributing data defect: the `k_CD8_T_pro_PDAC_deriv001` forward model assumes
the Blessin2021 cohort (mean 288 cells/mm²) sits at ~80% of carrying capacity,
applying only a 0.20 throttle → re-centers k_CD8_T_pro ~5× HIGH (0.245), pushing
posterior draws into the saturating regime. And Blessin's mean (288) *exceeds*
Bernard2020's P95-of-CD8-high (200) used to anchor `rho_CD8_max` — the two CD8
targets use mutually inconsistent cohorts.

### The fix (next build cycle — structural, mirrors Treg Proposal 1)
Make `rho_CD8_max` bind smoothly as the operating density (re-scoped to the
cohort **median**, not the P95-of-high), restructuring the in-tumor CD8
self-renewal/death so the steady state is the cap rather than the knife-edge net
rate — eliminating the bistability. Then re-examine `k_CD8_T_pro`'s near-capacity
occupancy assumption (the typical tumor is far below cap; Bernard is bimodal).
This is a Teff_module.m structural change + rho_CD8_max/k_CD8_T_pro re-anchor +
full regen + SBI run, NOT a prior tweak. v14 (mean W 2.31) remains the baseline
(the k_C1_growth fix was reverted, 27e085b).

---

## 2026-06-18 — v16 result (CD8 knife-edge fix) + the CD8↔CD4 coupling it exposed

Structural fix shipped (commit 40d8443): removed in-tumor CD8 linear death (bulk
V_T.CD8 + both TLA relabel pools). **v16: mean W 2.31→2.23, median 1.47→1.54.**

**The CD8 cluster improved coherently 1.4–2.1σ** (exactly the targeted set):
cd8_pct_nonLA gvax_nivo 8.93→6.88, m2tam gvax 6.37→4.55, cd8exh gvax 11.93→10.17,
cd8_density liu2015 8.99→7.33, cd8exh gvax_nivo 8.92→7.36, cd8_pct gvax 6.13→4.71,
+ treg_pct/cd8_density_baseline/ratios 0.4–0.96. The knife-edge fix works.

**But cd4_pct REGRESSED** (gvax 6.71→9.51 +2.80; gvax_nivo 5.20→7.67 +2.47) and
cd8cd137_inTLA gvax_nivo 2.12→4.23 (+2.11) — netting the mean to only −0.08.

### Two findings that set the next moves

1. **rho_CD8_max is over-pinned** — the v16 posterior median is 2.8e7 (≈ unchanged
   from v14's 3.0e7). The cap now BINDS (knife-edge gone) but the submodel anchor
   (Bernard P95-of-CD8-high → 3.2e7, σ=0.47) held it against the full-model
   cd8_density pull (which wants ~40–50 cells/mm² ≈ 1e7). So the CD8 targets are
   still 4–10σ. **Next: re-scope rho_CD8_max to the operating/median CD8 density
   (~1e7), mirroring the Treg second commit 87cc975** (the cap now binds → the
   anchored quantity must be the typical density, not the inflamed P95-of-high).

2. **CD8↔CD4 niche coupling** — cd4_pct = (Th + Th_exh + Treg)/nucleated. In v16
   V_T.Th collapsed to ~3.4e3 (median; huge spread → bimodal), so CD4 is almost
   all Treg (2.78e7) → cd4_pct 0.015 vs target 0.055 (3.6× low). The in-tumor Th
   linear death was ALREADY removed (Th-niche fix 2026-06-17), but Th retains a
   RESIDUAL knife-edge: its renewal competes with a linear exhaustion/conversion
   drain stack (TGFb-exh ~0.12 > the removed death 0.086), and the Th niche cap is
   tied to CD8 via alpha_Th_cap (cap = rho_Th_max·V_T·(1+alpha_Th_cap·CD8/(CD8+CD8_50))).
   The CD8 fix lowered/destabilized CD8 → shrank the Th cap → tipped Th over.

   **This couples the two clusters: lowering CD8 (to fix cd8_pct) shrinks the Th
   niche (worsening cd4_pct).** A clean fix needs a JOINT move — re-scope
   rho_CD8_max down AND raise rho_Th_max (both submodel-anchored) to hold the Th
   niche at the lower CD8 — or stabilize CD8 at a fixed lower level (the re-scope)
   so the coupling stops injecting bimodal noise into Th. Decide after the
   rho_CD8_max re-scope: if cd4_pct still fails with a stabilized CD8, raise the Th
   niche / revisit the residual Th exhaustion-drain knife-edge.

The CD8 structural fix is correct and stays (kills a real formulation defect, net
mean improvement, targeted cluster down 1.4–2σ). cd4_pct is the next problem.

---

## 2026-06-18 — v17 (Th-niche decoupling) FAILED + reverted; the CD8↔CD4 coupling is the wall

Hypothesis: v16's cd4_pct regression came from the Th niche cap being tied to the
unstable LIVE V_T.CD8 (which sits on a residual exhaustion-drain knife-edge).
Fix tried: couple the cap to CD8_total_T (= live + exh + pex, stable). Commit
b795c1f, model-version multi_scenario_v17_th_decouple.

**Result: net-negative, REVERTED (b4b93e2).** mean W 2.23 → 2.44.
- cd4_pct did NOT recover (gvax 9.51→10.15, gvax_nivo 7.67→7.68 flat) → the
  coupling-to-live-CD8 was NOT the cause of the cd4_pct regression.
- The CD8 cluster that v16 improved REGRESSED back up: cd8_pct gvax_nivo
  6.88→9.18 (+2.30), cd8_density liu2015 7.33→9.03 (+1.70), cd8exh gvax
  10.17→11.43 (+1.26). Coupling the Th cap to the exh-inflated total perturbed
  the joint posterior unfavorably and pushed CD8 up.
- cd4_helper_density (5.74→4.20) and cd8cd137_inTLA (gvax/gvax_nivo) improved,
  but not enough to offset.

**Lesson (reinforces feedback_trace_before_proposing_fix):** the Th-decoupling
was built on a plausible mechanism without a confirming trace (the rule change
needs a rebuild to test, so it was build-to-test either way — but the hypothesis
should have been pressure-tested harder first).

**The wall = CD8↔CD4 coupling.** CD8 too high (cd8_pct/cd8exh/cd8_density, 4–10σ),
CD4 too low (cd4_pct 9.5σ), Th niche tracks CD8 → any single lever that moves CD8
drags CD4 the opposite way. Swapping WHICH CD8 pool the niche reads does not cut
the conflict.

**Next (joint niche re-scope, not a coupling swap):** set each niche to its own
operating density independently — rho_CD8_max DOWN (~1e7, Bernard operating
density) for the CD8 cluster AND rho_Th_max UP (CD4 operating density) for
cd4_pct. Both submodel-anchored (CSV edits no-op). Needs real operating-density
values for both (no fabrication). Best state remains v16 (mean 2.23, commit
40d8443 + the revert b4b93e2 restoring the v16 model).

---

## 2026-06-18 — TOY-MODEL / SWEEP session: the cd4_pct lever is the Th TGFb-exhaustion knife-edge, NOT rho_Th_max

Prompted to "play with toy models" before building. Ran counterfactual sweeps on
the v16 binary (gvax d21, 8 overlays) instead of jumping to a re-scope. Two results
KILLED the planned rho_Th_max re-scope and found the real lever:

**rho_Th_max is INERT (cap does not bind for Th).** V_T≈17.8 mL → cap =
rho_Th_max·V_T·(1+α·CD8/(CD8+CD8_50)) ≈ 1e9 cells, but Th sits at 1.8e7 (~2% of
cap). Sweeping rho_Th_max ×1→×7 moves median Th only +23% (p95 scales 6× — bimodal:
cap binds only in the high-renewal tail). **Re-scoping rho_Th_max would NOT fix
cd4_pct** — exactly the dead-end the toy-first discipline was meant to catch
(cf. the reverted v17 and k_C1_growth).

**The cd4_pct lever is k_TGFb_Th_exh (TGFb-driven Th exhaustion).** Lever sweep:
| lever (×0.3 / ×1 / ×3) | cd4 effect |
|---|---|
| k_TGFb_Th_exh 0.04/0.13/0.40 | cd4_pct 0.082 / 0.007 / collapse — STRONG, ×0.3 hits target |
| k_Th_pro_tumor 0.06/0.21/0.61 | Th 1e5 / 2e7 / 7.6e8 — strong (the knife-edge partner) |
| k_cell_clear (Th_exh death) | INERT (cd4 flat) |
| rho_Th_max ×1/×3.5/×7 | INERT (cd4 flat) |

Mechanism: effective Th drain k_TGFb_Th_exh·H_TGFb_Th_exh ≈ 0.132·0.94 ≈ 0.124 vs
renewal k_Th_pro_tumor ≈ 0.205. Across the posterior this net rate straddles zero
(knife-edge): when TGFb-exhaustion wins, LIVE Th collapses, renewal (∝ live Th)
dies, and cd4 craters (Th_exh/Treg can't make up the count). The Th-niche death
removal (2026-06-17) did NOT cure this — the exhaustion drain stack is the residual
knife-edge, dominated by k_TGFb_Th_exh.

**Structural asymmetry vs CD8:** CD8's exhausted-progenitor pool (CD8_pex) REFLUXES
to live CD8 (k_pex_reflux + k_reinvig), buffering the renewal engine against
exhaustion collapse. Th_exh is a DEAD END (Th_exh→null via k_cell_clear, no
reflux). So Th is more knife-edge-prone than CD8 by construction.

**Both k_TGFb_Th_exh and TGFb_50_Th_exh are submodel-anchored (Park 2016 joint
target).** So the fix is NOT a CSV knob. Two candidate next moves:
1. **Data/forward-model check of the Park 2016 anchor** — the sweep says the
   effective drain needs ~0.04 (anchored 0.132, ~3.3× higher). Is k_TGFb_Th_exh
   over-anchored (maximal-vs-operating, unit, or omitted-nonlinearity pattern like
   k_vas_decay/rho_CD8_max)? Check before touching.
2. **Structural Th_exh→Th reflux** (mirror CD8 pex reflux) so TGFb-exhaustion does
   not collapse the renewal engine. Cleaner mechanistically but speculative
   (CD4 Tpex less characterized; risk of self-filling overshoot).

Do the data check (1) FIRST — cheaper, and a submodel target is data: question it
before adding mechanism. Best state remains v16 (mean 2.23).

---

## 2026-06-18 — data-check: the Th exhaustion drain is saturated by OVER-PREDICTED bioactive TGFb (root cause upstream of cd4_pct)

Followed the disciplined path (question the submodel data before structural). The
Park2016 k_TGFb_Th_exh/TGFb_50_Th_exh anchor checks out for what it is:
- Fitted EC50 TGFb_50_Th_exh = 0.158 nM is reasonable for the in-vitro PD-1 MFI
  dose-response (doses 0.0002–2.0 nM; PD-1 ~doubles by 0.2 nM).
- pg/mL→nM conversion uses 25 kDa (dimeric) — no obvious dimer/monomer 2× error.

**The real problem is the OPERATING POINT, not the anchor.** Model bioactive tumor
TGFb is **2.48 nM ≈ 62 ng/mL** (baseline AND gvax d21), so it sits ~15× above the
EC50 → H_TGFb_Th_exh pinned at ~0.94 (drain runs at near-maximal k_TGFb_Th_exh).
Realistic *active* TGFb1 in PDAC tissue is ~1–10 ng/mL (0.04–0.4 nM) → the model
over-predicts bioactive TGFb by ~6–60×. This is NOT a latent/active bookkeeping
mismatch: `f_active_TGFb` (cytokine_tcell_module.m) already scales secretion to the
bioactive level the EC50s expect, so V_T.TGFb is genuinely the active pool — the
model just makes too much of it (k_TGFb_Msec/Tsec, f_active_TGFb, or k_TGFb_deg).

**Implication:** TGFb over-prediction is an UPSTREAM, BROAD lever — it saturates the
Th exhaustion Hill (the cd4_pct knife-edge) AND likely every other TGFb-gated Hill
(Teff exhaustion, collagen secretion, CAF activation, IL-1R1 repression). TGFb level
is currently UNCALIBRATED (deferred cytokine target — published as IHC/RNA, not nM).
Fixing the cd4 knife-edge by lowering k_TGFb_Th_exh would be treating a symptom; the
root is the TGFb level.

### Decision fork (handed to user)
A. **TGFb over-prediction** (root cause, high-leverage, broad): audit/lower bioactive
   TGFb production (k_TGFb_Msec ~M2-secretion, k_TGFb_Tsec ~Treg, f_active_TGFb,
   k_TGFb_deg) toward ~1–10 ng/mL active. Touches many mechanisms — bigger scope,
   needs a TGFb-level anchor or production audit. Likely helps cd4 + others at once.
B. **Structural Th_exh→Th reflux** (mirror CD8 pex buffer) — localized cd4 fix,
   speculative.
C. **CD8 cluster instead** (rho_CD8_max operating-density re-scope): note the Th cap
   is INERT, so lowering CD8 does NOT penalize cd4 via the coupling — the rho_CD8_max
   re-scope is now cleaner/unblocked. Well-supported (cap binds for CD8, verified
   sweep cd8_pct→0.06-0.08 at ~1e7). Needs a defensible Bernard operating-density.
D. Accept cd4 miss for now.

Best state: v16 (mean 2.23). Recommendation: A is the true root cause but broad;
C is the cleanest next autonomous win for the largest failing cluster.

---

## 2026-06-18 v18 TGFb audit (f_active) FAILED + PPC two-problem split

**v18 (f_active_TGFb sigma 0.7->1.5) = net regression, REVERTED** (commits f7b6281, 6947fed).
mean W 2.23->2.60. Whole composition cluster worse (cd8_pct gvax_nivo 6.88->10.03,
m2tam_gvax 4.55->7.08, cd8exh_gvax 10.17->12.66, cd8_density_liu2015 7.33->9.28);
cd4_pct did NOT recover (gvax 9.51->10.58, gvax_nivo 7.67->8.58). Only improvements:
collagen/mycaf_frac/CCL2/IL6 (~0.2-0.3 down) -> confirms TGFb IS over-predicted but the
global f_active lever is the wrong tool. Lowering TGFb de-exhausts Teff (H_TGFb_Teff
0.95->0.66) -> inflates immune numerators -> composition FRACTIONS worse. Composition is
DENOMINATOR/numerator-bound, not TGFb-bound. The median sweep misled (3rd time): a
prior-WIDTH change triggers a whole-posterior re-balance the univariate sweep can't see.

**PPC cloud (diagnostics/posterior_predictive.csv) reveals TWO distinct problems:**

1. **CD8 absolute density biased HIGH** -- pp_median 188 cells/mm2 vs golesworthy 25
   (7.5x), liu2015 63 (3.0x), manual cd8_density_baseline 139 (1.36x). The cd8_pct
   *median* is on-target (0.087 vs 0.082, 1.08x) -- its high W is driven by absurd
   posterior WIDTH (q05 7e-8 -> q95 0.33), i.e. non-identification. A tighter binding
   cap (lower rho_CD8_max) lowers the CD8 median toward data AND tightens the spread.
   -> OPTION C: rho_CD8_max operating-density re-scope. The target's own
   identifiability_notes say it's "an approximate UPPER BOUND" (P95-of-CD8-high
   ~200 cells/mm2 -> 5e7); v16 made the cap BIND, so the upper-bound anchor now pins
   operating CD8 at the upper tail. Re-anchor to cohort MEDIAN + median->q75 spread
   (Treg 87cc975 pattern). rho_CD8_max sweep CONFIRMED a smooth lever (no knife-edge
   collapse post-v16). Bernard2020 cohort-median CD8 density extraction dispatched.

2. **Th collapsed to ~0** -- cd4_helper_density pp_median 0.006 vs obs 17 (0.0003x!),
   cd4_pct 0.27-0.38x, treg_fraction_cd4 -> 0.999 (CD4 pool is essentially ALL Treg
   because Th cratered). This is the Th exhaustion knife-edge, a SEPARATE structural
   problem the TGFb lever cannot touch. Root cause (topology): CD8 is buffered by a
   gateway -- 4 CD8->CD8_pex routes each niche-capped on inflow (1 - CD8_pex/
   (rho_pex_max*V_T)) so exhaustion shuts off as the Tpex reservoir fills, + a
   k_pex_reflux CD8_pex->CD8 return. Th has NEITHER: its TGFb drain k_TGFb_Th_exh*Th*H
   is unbounded (no reservoir-fullness throttle, no reflux), so saturated H drains Th
   to zero. -> OPTION B: mirror the CD8 gateway for Th (niche-cap the Th exhaustion
   inflow +/- Th_exh->Th reflux). Heavier structural design; toy-model the Th
   steady-state with the new topology BEFORE building. Do AFTER option C.

---

## 2026-06-18 v19 rho_CD8_max retire-and-widen -- NET WIN (new best)

**mean W 2.23->2.162, median 1.60->1.448** (commit 5350f86). Retired the Bernard
submodel anchor (bad provenance: Tang2018 PMID 30090929 is the real cells/mm2 source,
CD8 median 0.23 range 0.05-0.69; the "~200 cells/mm2" was misattributed and on a
mislabeled x10^3 scale where ~200 = the cohort MEDIAN not a tail). Widened CSV sigma
1.0->1.5; 3 full-model cd8_density targets (golesworthy 25/liu2015 63/manual 139) now
pin the cap. Cohort disagreement is real: golesworthy 25 vs Tang/Bernard ~230 cells/mm2
(~10x span) -- why CD8 density has been hard.

Coherent improvements: cd4_pct gvax 9.51->8.49 / gvax_nivo 7.67->6.68 (BONUS via
denominator -- lowering CD8 shrinks nucleated_total, lifts the under-predicted cd4
fraction), cd8cd137_urelumab 2.29->1.46, cd4_helper 5.74->5.12, cd8exh_gvax 10.17->9.56,
cd8_density liu2015 7.33->6.75 / golesworthy 3.02->2.63, collagen/IL10/IL6 down.

Predicted tension materialized (small): cd8_pct gvax_nivo 6.88->7.21 / gvax 4.71->5.03,
m2tam_gvax 4.55->5.34. CONFIRMS denominator-bound: at v16 cd8_pct median was on-target
(0.087 vs 0.082) only because BOTH CD8 numerator and total cellularity were high; moving
CD8 alone fixes absolute density but drops the fraction below target. The residual
composition-fraction wall (cd8_pct, m2tam, treg_pct) is total-cellularity/C_total-bound,
NOT a single-cell-type numerator problem. The CD8 numerator lever is now exhausted.

Still failing big: cd4_pct (8.49/6.68 -- Th collapse, treg_fraction_cd4->~1), cd8exh_pct
(9.56/7.11), cd8_pct (5.03/7.21), m2tam. NEXT=option B (Th collapse/gateway), the cd4
prize. After that, the composition fractions likely need a DENOMINATOR/cellularity move.

---

## 2026-06-18 Option B toy-model: Th collapse fix design (PRE-BUILD)

Toy ODE for V_T.Th / V_T.Th_exh at gvax_nivo d21 medians (k_Th_pro_tumor=0.172,
cap=4.97e8 [Th rides ~4%, not binding], drains: Th->Treg 0.0189*0.89 + basal
0.0172*0.80 + TGFb 0.170*0.94=0.153 + funnel~0; trafficking inflow ~4 cells/day,
negligible). Net per-capita renewal ~ -0.02 (TGFb drain tips it sub-zero).

Results (Th rescued from collapsed start Th0=1e5):
- **CURRENT**: Th->216 cells, treg_frac_cd4=1.000 (bistable: posterior p05 collapse /
  p95 saturate; collapsed mode drives the cd4 misses). CONFIRMED.
- **B1 niche-cap exhaustion inflow ALONE -> FAILS** (Th->216). Chicken-and-egg: once Th
  collapses, drain inflow to Th_exh is tiny, Th_exh never fills its niche -> throttle~1 ->
  drains stay full. CD8 escapes this via trafficking sustaining its reservoir; Th has none.
- **B2 Th_exh->Th reflux ALONE -> breaks collapse** but has a SHARP threshold (kr=0.005
  collapse / kr=0.010 rescue) i.e. a relocated knife-edge, and Th_exh balloons to ~2.5e8.
- **B1+B2 COMBINED -> MONO-STABLE** (rescues from collapse for ALL k_reflux; Th rides cap
  ~4.4e8; Th_exh bounded by rho_Thexh_max). Eliminates the bistability. THE FIX.

DESIGN (mirror CD8 gateway in Teff_module): (1) add reflux `k_Th_reflux*V_T.Th_exh ->
V_T.Th`; (2) niche-cap each of the 3 Th->Th_exh routes by `(1 - V_T.Th_exh/
(rho_Thexh_max*V_T + cell))`. New params k_Th_reflux, rho_Thexh_max with sibling-informed
priors (CD8 analogs k_pex_reflux, rho_pex_max; defensible, not fabricated). Biological
basis: CD4 exhaustion is partially reversible; Tfh/Th1 progenitor analog of CD8 Tpex.

KNOWN RESIDUAL TENSION (SBI to arbitrate, not toy-resolvable): once mono-stable, Th rides
its cap so rho_Th_max/alpha_Th_cap set the level; toy overshoots (treg_frac 0.045 vs target
0.44). The targets themselves may conflict: treg_fraction_cd4=0.44 wants Th~Treg(~2.4e7),
but Karakhanova Th-density wants Th~3e7/mL and Treg-density pins Treg -> implied frac ~0.08.
Cohort disagreement again. The fix's PRIMARY value is killing the bistable collapse (which
dominates cd4_helper_density/cd4_pct/treg_fraction_cd4); exact frac is a joint-fit outcome.
Structural change -> refresh-cpp + MODEL_VERSION bump + fresh SBI pool.

---

## 2026-06-18 v20 Th_exh gateway -- NET WIN (new best), Th collapse BROKEN

**mean W 2.162->2.145, median 1.448->1.427** (commit f34d780). The structural goal is
achieved: the bistable Th collapse is GONE. cd4_helper_density pp_median 0.006->2.05
(340x up from the collapsed state; obs 17). cd4_pct median now near-target (0.050 vs obs
0.055 gvax). treg_fraction_cd4 pp_median 0.999->0.949 (dropping). Per-target gains:
cd8_pct gvax_nivo 7.21->6.19 / gvax 5.03->4.16 (reversed the v19 regression, now below v16),
cd8exh gvax_nivo 7.11->6.46, cd4_pct gvax_nivo 6.68->6.06 / gvax 8.49->7.91,
treg_fraction_cd4_hiraoka 2.60->2.12, cd4_helper 5.12->4.72, nk_fraction/collagen/cd8_density down.

**Cost = the predicted multi-target tension (NOT a bug):** th_exhausted_fraction 0.85->3.39
regressed -- obs 0.78 (most Th exhausted in chronic PDAC) but model pp_median now 0.445
(reflux brought live Th back, lowering the exhausted fraction). This DIRECTLY conflicts with
cd4_pct/treg_fraction_cd4 (which need live Th present): the reflux strength that rescues cd4
necessarily lowers th_exhausted_fraction. SBI found the compromise (k_Th_reflux post 0.0081;
it PULLED rho_Thexh_max UP 8.5e6->2.28e7 trying to raise the exhausted fraction). Also
treg_pct gvax 3.07->3.97 / gvax_nivo 1.35->1.88 up (more Th -> more Th->Treg conversion),
cd8cd137_urelumab 1.46->2.69. The cohort/target conflict (treg_fraction_cd4 0.44 vs
th_exhausted_fraction 0.78 vs Th-density vs Treg-density) is genuine; joint SBI balances it.
Hand-tuning k_Th_reflux/rho_Thexh_max would just trade cd4 for th_exh -- DON'T.

Still failing big: cd8exh_pct (9.06/6.46), cd4_pct (7.91/6.06), cd8_pct (4.16/6.19), m2tam,
treg_pct. **NEXT FRONTIER: the composition-FRACTION wall is TOTAL-CELLULARITY/C_total-bound**
(established v19: cd8_pct median was on-target only because BOTH numerator and nucleated_total
were high). Single-cell-type numerator levers (rho_CD8_max done, Th gateway done) are largely
exhausted. Need a DENOMINATOR/total-cellularity move at d21 -- trace the nucleated_total
composition (cancer + each immune pool) vs the implied target totals; the cd8_pct/m2tam/treg_pct
fractions all share the same too-small (or mis-proportioned) denominator. Revisit with a trace.

---

## 2026-06-18 NEXT-FRONTIER diagnostic: residual wall = BROAD IMMUNE OVER-ABUNDANCE (not denominator)

v20 PPC cloud decomposition (diagnostics/posterior_predictive.csv, model/obs ratios):
- IMMUNE ABSOLUTE densities too HIGH: treg_density 4.32x, cd8_density 1.6x(manual)/3.6x(liu)/
  8.9x(golesworthy), mdsc 1.43x. m2tam_pct 3.5-4.7x (M2 over-abundant, known arm). m1tam_pct
  0.59x + m1_m2_ratio 0.23-0.40x (M1 too low rel M2).
- FRACTIONS too high: cd8_pct 1.5x, cd8exh_pct 2.16x, treg_pct 2-5x, treg_fraction 2.55x.
- CANCER is FINE/slightly high: tumor_fold 1.34-1.42x. So the immune fractions are high because
  IMMUNE NUMERATORS are over-abundant, NOT because the cancer denominator is too small.
  REVISES the v19/v20 "denominator-bound" framing: it's numerator over-abundance ACROSS pools.

Treg sub-finding (biggest single offender, most-connected): rho_Treg_max posterior 4.04e6 cell/mL
(~16 cells/mm2, NEAR the treg_density obs 13.85), but PPC Treg density ~60 cells/mm2 (1.5e7 cell/mL)
-> Treg sits ~3.7x OVER its renewal cap. So Treg is sustained by EXTERNAL FEED (Th->Treg
conversion k_Th_to_Treg + trafficking/LN supply), NOT by the cap. Lowering rho_Treg_max is a
NO-OP (Treg already exceeds it). NOTE v20 increased Th->Treg (more live Th -> treg_pct regressed):
part of the Treg over-abundance is the gateway side-effect. Lever candidates: k_Th_to_Treg
(conversion), Treg trafficking inflow (q_Treg_T_in/LN supply), Treg death. M2 over-abundance is a
separate arm (k_Mac_death, memory). CD8 still 1.6-3.6x (rho_CD8_max re-scope helped, not fully).

This is the deep BROAD immune-over-abundance / cellularity problem (multiple pools: Treg, M2, CD8,
MDSC over-supplied; possibly a shared recruitment driver -- trafficking gate C^2/(C^2+K_C2)*
(1-H_CXCL12)*H_vasc, but H_vasc pinned 1.0/exhausted v14). NOT a single clean lever like
rho_CD8_max/Th-gateway. See notes/HANDOFF_growth_carrying_capacity_redesign.md. NEXT: sweep the
Treg feeds (k_Th_to_Treg vs q_Treg_T_in vs Treg death) to find if a clean Treg-supply lever exists;
in parallel the M2 arm (k_Mac_death). Toy/sweep BEFORE building. Genuine multi-target tension and
cohort disagreements remain (accept where targets conflict).

---

## 2026-06-18 v21 tau-cohort 0.5 -- NOT A KEEPER; composition wall is degeneracy/cohort-limited

mean 2.145->2.124 (within noise), median 1.427->1.561 (WORSE), targets >=2sigma 22->26 (WORSE).
tau-cohort pulled the big multi-cohort CD8 misses down (cd8_density_liu2015 6.61->5.37, cd8exh_gvax
9.06->8.06, cd4_pct down) but smeared the rest over the line (apcaf +1.21, m2tam +0.95, cdc1 +0.89,
collagen +0.66, treg_pct/fraction up). Net: more targets fail. Posterior-widening to absorb cohort
offsets trades a few big misses for many new ones. Revert to tau=0 (v20 stays best, mean 2.145).

CONCLUSION -- composition-fraction wall is DEGENERACY + GENUINE COHORT-CONFLICT limited, NOT
mechanism-lever-addressable. Clean levers EXHAUSTED this session:
- single-cell numerators: rho_CD8_max re-scope (v19, DONE) + Th gateway (v20, DONE).
- Treg over-supply: NO lever (conversion weak -17%, trafficking inert, cap at target). DISTRIBUTIONAL.
- cohort absorption: tau-cohort 0.5 trades misses (more targets fail). NOT a fix.
- M2 arm: k_Mac_death lowers BOTH M1+M2 but m1_m2_ratio is already 0.23-0.40x (M1 too LOW) so death
  worsens the ratio; "don't re-chase k_M2_pol" (memory). Not clean either.
The irreducible core: golesworthy 25 vs liu 63 vs Tang 230 cells/mm2 CD8 (~10x) and treg_fraction_cd4
0.44 vs th_exhausted_fraction 0.78 are GENUINELY CONFLICTING -- one theta cannot hit both. NPE
capacity sweep already showed R2 flat across NN size -> degeneracy, not network. tumor_fold 1.4x =>
cancer denominator fine, so the carrying-capacity redesign is NOT indicated (problem is immune
numerators/distribution, not cancer denominator).

STRATEGIC FORK (needs user steer): (a) accept irreducible composition misses (conflicting cohorts);
(b) add more/better OBSERVABLES to break degeneracy (data work, not modeling); (c) revisit which
calibration targets to keep when cohorts conflict (e.g. multi-source / drop the outlier cohort);
(d) M2-abundance arm despite the ratio caveat. Mechanism-lever line is exhausted; mean 2.23->2.145
this session via 2 structural wins (v19 rho_CD8_max, v20 Th gateway).

---

## 2026-06-18 v22 CD8-density reconciliation: WORKED for density, PROVED denominator-coupling

Consolidated 3 conflicting CD8-density cohorts -> 1 pooled target (61.8 [32.4,118], commit
7286a47). AUTHORITATIVE result (figures/sbi_multi/diagnostics/posterior_predictive.csv, NOT
the W-history column -- see caveat): the clean single signal pulled model CD8 density
188->87.8 (1.42x, INSIDE CI) -- the SBI finally pinned CD8 once the 3-way conflict was gone.
The v19 retire-and-widen strategy is now COMPLETE (full-model pins decisively).

BUT lowering the CD8 numerator SHRANK the shared nucleated_total denominator -> every other
composition fraction moved AWAY from target: cd8_pct 1.1x->0.59x (overshot below), m2tam_pct
->4.3-5.8x, treg_pct ->4.2x, cd4_pct ->0.46-0.64x (Treg/M2 absolute counts UNCHANGED; their
FRACTIONS rose as the denominator shrank). DEFINITIVE: the composition fractions are a rigidly
COUPLED system through nucleated_total -- cannot satisfy absolute CD8 density AND the fractions
simultaneously with the current cellularity. Net composition-cluster regression.

ROOT (precisely characterized): the model's SUPPRESSIVE-IMMUNE compartment is OVER-ABUNDANT in
absolute terms (treg_density 3.5x, M2 ~5x / m2tam_pct 4.3-5.8x) for a cancer/stroma-dominated
PDAC TME. Once CD8 is correctly pinned low, the inflated Treg+M2 denominator distorts all
fractions. Fix REQUIRES reducing Treg AND M2 together (absolute) -> NO clean single lever
(Treg supply inert/cap-bound, M2 k_Mac_death hits M1 too which is already low). This is the
coordinated-immune-cellularity problem; lever-tuning is exhausted.

CAVEAT (stale-pool recording bug, PR #187 hazard): cal-target-only change leaves config_hash
unchanged (05a2c2ba baseline), so ppc_wasserstein_diff.py --record auto-discovery read an OLD
CD8=188 pool for the new pooled target -> bogus 8.33sigma; the v22_cd8density_pooled W-history
column is UNRELIABLE. Trust diagnostics/posterior_predictive.csv. Need explicit-pool recording
or a config_hash bump for cal-target changes.

STRATEGIC FORK (user): (a) accept the honest setup + composition-fraction misses (they're now
correctly attributed to immune over-abundance, not CD8); (b) coordinated Treg+M2 absolute
reduction -- structural, likely the carrying-capacity/cellularity redesign (HANDOFF doc); the
PDAC TME should be cancer/stroma-dominated with sparse suppressive immune; (c) keep reconciliation
either way (methodologically correct; reverting = re-gaming via cohort conflict). Session: 2
structural wins (v19 rho_CD8_max, v20 Th gateway) + correct CD8-density reconciliation (v22).

## 2026-06-18 v23 rho_Treg_max re-center: Treg over-abundance was a STALE-PRIOR bug, not structural

Phase 0 of HANDOFF_immune_overabundance.md. The v22 root claim ("suppressive over-abundance
needs a carrying-capacity redesign") was HALF right: M2 is a separate arm, but the **Treg 3.5x
over-prediction is a stale-prior bug with a clean fix** -- no redesign needed.

DIAGNOSTIC (trace_at_posterior_overlay, baseline + gvax_nivo d21, figures/sbi_multi):
- In-tumor Treg has NO loss term at diagnosis (linear death removed 2026-06-17; post-Ag
  clearance ~0 when C_total large). Sources (logistic renewal + V_T-trafficking + Th->Treg)
  are balanced ONLY by the logistic cap turning renewal negative -> Treg pins to
  rho_Treg_max*V_T*(1+eps), eps~0.09 (small). So **rho_Treg_max IS the binding lever** and the
  area-density observable is proportional to rho_Treg_max (V_T cancels).
- Budget at cloud median: V_T 4.73 mL (~2.1 cm tumor -- realistic, NOT inflated; kills the
  "V_T-inflated shared root" hypothesis). Treg per-mL 4.4e6 ~ cap 4.04e6 (confirms cap binds).
- Sweep rho_Treg_max down: Treg drops proportionally; **in-tumor CD8 and cancer C1 UNCHANGED**
  at both diagnosis and gvax_nivo d21. Treg is supply/cap-set, NOT load-bearing for CD8
  suppression or tumor control. So lowering it is SAFE for the growth (B) and CD8 (v19/v22) wins.

ROOT: rho_Treg_max prior median 9.12e6 was a STALE residue of the EXCLUDED Brouwer2022 submodel
anchor (submodel_targets/excluded/rho_Treg_max_PDAC_deriv001) carrying a PROJECTION BUG --
Brouwer mapped 36.5 cells/mm^2 -> 9.12e6 cell/mL via a thickness-only (4 um) projection, but the
full-model treg_density observable uses the Abercrombie (thickness+diameter = 11 um) projection,
so 9.12e6 reads back as ~100 cells/mm^2 in-model (2.75x inflated even on Brouwer's own data).
rho_Treg_max is NOT submodel-anchored (Brouwer excluded), so SBI could not overcome the high
prior median (posterior 3.95e6 -> density 48.6 vs Sivagnanam target 14; cd8:treg ratio ~1 vs
target 9.8-23.8). Three Treg targets AGREE Treg is ~3.5x over (Sivagnanam density, Kiryu
Foxp3/CD3 ratio, CD8:Treg ratio) -- not a cohort conflict like CD8, a genuine over-prediction
with a stale-prior cause.

FIX (v23, commit e894a17): re-center rho_Treg_max prior 9.12e6 -> 1.3e6 cell/mL = Sivagnanam
14 cells/mm^2 / 1.1e-5 (the model's own 11-um projection). sigma=1.5 keeps Brouwer/Kiryu/densest
tumors reachable in the tail. Passes all 3 lit-anchor gates (not submodel-anchored; wrong
projection/cohort; re-anchored to the LIVE literature target, not observable-fit). Same pattern
as rho_CD8_max v19. Predicted: Treg cluster (treg_density/treg_fraction/cd8_treg_ratio/treg_pct)
improves; cd8_pct helped via the shrinking Treg in the denominator; tumor + CD8 untouched. M2
over-abundance (m2tam_pct/m1_m2_ratio) is a SEPARATE arm, not addressed here.

## 2026-06-18 v23 RESULT: Treg fix worked; mean driver is CD8/CD4 OVER-DISPERSION, not abundance

Recorded v23 (commit e894a17). rho_Treg_max posterior 3.95e6 -> 1.97e6 (the joint pulled it
slightly above the 1.3e6 prior). Authoritative: figures/sbi_multi/diagnostics/posterior_predictive.csv
+ wasserstein_history v22->v23 (CONFIRMED NOT stale this time -- prior change bumped config_hash
05a2c2ba -> 6a5db35c, fresh pool written 15:23; W tool reads newest-by-mtime = v23; cd8_density 86
& treg_density 28 match the parquet exactly).

TREG CLUSTER IMPROVED as predicted: treg_density 48.6->28.1 (3.5x->2.0x, W 1.03->0.67),
treg_fraction_baseline W 1.58->1.31, treg_pct_gvax W 3.51->2.79, treg_pct/treg_fraction_gvax_nivo
ON target. cd8_pct median nudged up (0.047->0.052). Tumor + cd8_density median untouched (86, in CI).

BUT aggregate mean WORSENED 2.340 -> 2.525 (median 1.579 -> 1.606; #>=2sig 22->21). Cluster split:
- 47 "normal" targets: mean 1.57 -> 1.55 (net IMPROVED, delta-sum -0.73).
- 15 over-dispersed CD8/CD4 targets (cd8_pct, cd8exh_pct, cd4_pct, cd8_density, cd8_fc, cd8gzmb,
  cd8cd137): mean 4.76 -> 5.58 (delta-sum +12.19). THIS CLUSTER ALONE drives the mean regression.

KEY REFRAME (corrects the v22 handoff): these CD8/CD4 targets sit at 5-12 sigma NOT because the
median is wrong (medians are in the 90% CI) but because the predictive is HIDEOUSLY OVER-DISPERSED
-- e.g. cd8_density spans q05=3e-5 to q95=883 cell/mm^2 with 23% of draws BELOW 1 cell/mm^2. The
standardized W (obs-sigma units) punishes that near-zero-to-saturation spread. This is the BISTABLE
CD8/CD4 COLLAPSE (some posterior draws collapse the in-tumor pool to ~0, others saturate). The v20
Th gateway did NOT fully resolve it (cd4_helper_density still collapsed at median 0.06 vs 17, q95
1313). cd8_density shares NO denominator with Treg, yet regressed via more near-zero draws -> this
is joint-NPE re-balance + retraining variance on already-broken multimodal targets, NOT denominator
coupling and NOT caused by the Treg level.

ALSO CORRECTS THE HANDOFF's STALE-POOL CLAIM: the v22 "cd8_density_pooled W=8.33 is bogus, true
~0.3" was a MISDIAGNOSIS -- it conflated median-closeness with the distributional Wasserstein. W
IS ~8-10 because of the over-dispersion; the recording was correct. The stale-pool hazard is real
ONLY for cal-target-only changes (config_hash unchanged); prior/structural changes bump the hash
and record correctly.

VERDICT: KEEP v23 (correctness fix: stale prior + 2.75x projection bug; reverting reinstates a known
bug; improved Treg cluster + the other 47 targets net; removes a confound so the denominator is right
when CD8 is fixed). DECISION: the mean-W frontier is now the CD8/CD4 predictive OVER-DISPERSION
(bistable collapse), NOT Treg or M2 abundance. Next: localize what splits the collapsed vs saturated
CD8/Th draws (--split-by V_T.CD8 / V_T.Th on the posterior cloud).

## 2026-06-18 CD8 over-dispersion ROOT: renewal-vs-exhaustion knife-edge -> unphysical ZERO collapse

Phase 1 of the over-dispersion frontier (the v23 mean driver). Outcome-split (--split-by V_T.CD8,
gvax_nivo d21, 80-draw cloud):
- Top OBSERVABLES separating filled vs collapsed CD8: V_T.CD8_pex (sep_z +2.59), V_T.CD8_exh
  (+2.41). The Tpex reservoir collapses WITH the effector (3.5e7 filled -> 6.4e4 collapsed).
- Top PARAM: k_CD8_T_pro (sep_z +1.91, high=0.29 vs low=0.09). Dominates; everything else <0.9.

MECHANISM (toy /tmp/cd8_collapse_toy.py, confirmed): effector renewal k_CD8_T_pro*CD8*(1-occ)
competes with 4 CD8-proportional exhaustion drains (basal 0.05*0.8, Treg 0.1*[Treg/(CD8+Treg)],
cancer-PD1 ~0 under nivo, stiff 0.02*0.3). Both renewal and drains vanish at CD8=0, so CD8=0 is a
fixed point; its stability flips at k_CD8_T_pro ~ 0.18 (sum of drains). TOY BIFURCATION: bistable
for k_CD8_T_pro in [0.09, 0.18] (collapse branch -> ~0); monostable fill above 0.18. The
Treg-exhaustion per-cell rate -> k_Treg_CD8_exh=0.1 as CD8->0 (Treg >> collapsed CD8), so it's the
dominant collapse driver and v23's lower Treg can't rescue an already-collapsed CD8 (g_Treg->1
regardless).

WHY ~1/3 OF DRAWS COLLAPSE: k_CD8_T_pro is submodel-anchored (Blessin2021 Ki67=12%+/-13.8%,
invgamma median 0.245, cv=INF because data SD>mean -> shape 1.37 < 2 -> infinite variance). The
heavy lower tail drops ~1/3 of virtual patients into [0.09,0.18] -> collapse. The cv=inf is REAL
DATA (inter-patient cold/hot heterogeneity), NOT an artifact -- some PDAC patients ARE immune-cold.

THE ACTUAL DEFECT: the collapse branch goes to LITERALLY ~0 (cd8_density q05 = 3e-5 /mm^2; 23% of
draws < 1 /mm^2), whereas real immune-cold PDAC has low-but-NONZERO CD8 (~5-30 /mm^2). The model's
zero-floor knife-edge is the unphysical part. The standardized W punishes the near-zero mass ->
cd8_pct/cd8exh_pct/cd4_pct/cd8_density at 5-12 sigma.

LIKELY CAUSE: the 2026-06-17 Tpex reformulation made CD8_pex INFLOW-sourced (removed self-renewal
to re-couple cd8exh to exhaustion biology) -- which REMOVED the reflux FLOOR that resisted effector
collapse. Comment claims "stability carried by rho_CD8_max + trafficking inflow, not reservoir
reflux floor" -- but the split shows the effector DOES collapse, so trafficking is NOT a sufficient
floor (q_CD8_T_in gated by H_vasc/C^2 -> vanishes in cold/hypovascular tumors; it was NOT a top
splitter, so it doesn't rescue the low-k_pro group). Traded cd8exh-decoupling for CD8-collapse.

TOY-VALIDATED FIX: a small constant effector floor (~1e5-2e5 cell/day) lifts the collapse branch
from ~0 to a realistic cold-tumor level (~3-6 /mm^2) WITHOUT over-filling the healthy branch
(k_pro=0.245: 7.41e7 -> 7.69e7, +4%). Biological: no tumor has exactly-zero TIL; baseline
homeostatic trafficking/tissue-resident seeding sets a floor. Preserves the Blessin population
spread (cold vs hot stays real) -- just moves "cold" from unphysical 0 to realistic low.

OPEN STRUCTURAL CHOICE (gated to user -- delicate, Tpex reformulated 2026-06-17): (A) small
constitutive effector seed `null -> V_T.CD8` (doesn't touch Tpex, can't re-break cd8exh); (B)
un-gate / floor a small vascularization-independent component of the existing q_CD8_T_in trafficking
(most mechanistic); (C) restore a thin Tpex-reservoir floor (risk: re-decouples cd8exh, the exact
thing 2026-06-17 fixed). Recommendation: (A) or (B), magnitude ~1e5 cell/day (cold ~ few /mm^2).

## 2026-06-18 v24 CD8 effector floor: trafficking ruled out, baseline-immunosurveillance seed is the topology fix

Resolved the open structural choice (user push: "if the topology is so delicate, that might be
something we should change" -- the fragility IS the diagnosis, fix the topology not a band-aid).

KEY TRACES (gvax_nivo d21, split-by V_T.CD8):
- V_C.CD8 (circulating reservoir) is ROCK-STABLE: 74.6 (filled) vs 78.8 (collapsed), sep_z ~0.
  So a stable external CD8 supply EXISTS; the in-tumor collapse is NOT a supply problem.
- H_vasc ~1.0 in BOTH groups (sep_z +0.12) -> the trafficking gate is OPEN, not the culprit
  (kills the "hypovascular shuts off the floor" hypothesis).
- q_CD8_T_in sweep x1/x10/x100/x1000: collapse tail (p05 V_T.CD8) only 6 -> 44 -> 160 -> 230 cells.
  Even x1000 the trafficking can't floor the pool (needs ~2.6e6 -> would require ~x400,000, absurd).
  WHY: trafficking delivers a trickle, but when the in-tumor net rate is negative those delivered
  cells exhaust too. The in-tumor effector+Tpex block is effectively a CLOSED proportional cascade,
  numerically DISCONNECTED (~5 orders) from its own stable reservoir -> structurally bistable.

DIAGNOSIS (sharper): the model has NO baseline tumor immunosurveillance -- no minimum TIL inflow
present just because a tumor + circulating CD8 exist. Real cold PDAC always has 5-30 CD8/mm^2; the
model's cold branch goes to literal 0. That missing inflow term is the load-bearing defect, not a
"sensitivity."

FIX (v24, NOT a band-aid): add the missing baseline-immunosurveillance inflow -- a small constitutive,
cancer-gated CD8 seed into the tumor (k_CD8_seed * V_T * C_total^2/(C_total^2+K_C2_recruit)) that
reconnects the stable reservoir to the in-tumor pool. Seeds the EFFECTOR (not the Tpex reservoir), so
the exhaustion cascade follows naturally and the cd8exh coupling (2026-06-17 reformulation) stays
intact. Cancer-gated so it switches OFF post-eradication (k_cell_clear then drains CD8 to the healthy
attractor -- no spurious floor in cured tumors). k_CD8_seed is an SBI knob (CSV prior median 1e4
cell/(mL*day), sigma 1.5) so the data sets the floor magnitude. Toy: ~1e5 cell/day floor -> collapsed
draws land ~3 /mm^2 (realistic cold) while +4% on the filled branch. New param assembled clean
(make export-sbml passed dim-check). refresh-cpp + parity + SBI v24 next.

## 2026-06-18 v24 RESULT: CD8 seed = NEW BEST (mean 2.026, was 2.145 at v20). Over-dispersion KILLED.

Recorded v24_cd8_seed (commit 732b9f6). mean W 2.525 -> 2.026 (NEW BEST, beats old v20 2.145);
median 1.606 -> 1.588; #>=2sig 21 (flat). Config hash db671126 (structural -> fresh pool).

- OVER-DISPERSION cluster (15 CD8/CD4): 5.58 -> 3.96 (delta-sum -24.3). cd8_pct_gvax_nivo 9.82->3.15,
  cd8exh_gvax 11.87->5.91, cd8exh_gvax_nivo 9.29->3.49, cd8_density_pooled 10.07->4.51, cd8_pct_gvax
  6.68->2.23, m2tam_gvax 6.99->4.02 (helped via denom). The seed killed the near-zero CD8 tail:
  cd8_density q05 3e-5 -> 2.83 (q05/median 1e-7 -> 0.012). EXACTLY as designed.
- 47 "normal" targets: 1.55 -> 1.41 (net improved too).
- k_CD8_seed posterior 7954 ~ prior 1e4 (NOT pushed extreme -> seed is a floor, not an inflator).

TWO FOLLOW-ONS (the v24 costs):
1. cd4_pct REGRESSED (gvax 9.41->12.05, gvax_nivo 7.61->9.67) = SAME knife-edge one compartment over.
   Th is still collapsed (cd4_helper_density median 0.107 vs obs 17; q05 5e-6, q95 1671 -> multimodal),
   and the CD8 seed adds CD8 to nucleated_total -> dilutes the already-low cd4_pct further. The v20 Th
   gateway fixed Th_exh but NOT live-Th collapse. FIX = analog Th seed (v25), mirrors the CD8 seed
   (baseline CD4 TIL immunosurveillance). Same proportional-cascade knife-edge.
2. cd8_density median 86 -> 229 (3.7x over target 62): flooring the cold draws exposed that the FILLED
   branch (rho_CD8_max post 2.65e7 -> ~291/mm^2) is too high; was masked when ~1/3 collapsed to 0.
   rho_CD8_max is a free placeholder (no anchor) -> trim its prior toward the cd8_density_pooled target
   (~62/mm^2 -> ~6e6 cell/mL), same logic as rho_Treg_max v23. ABSOLUTE density, independent of Th.

PATTERN (now fully general): in-tumor T-cell pools collapse via the proportional-cascade knife-edge.
Treg = cap-bound/supply-fed (no collapse; v23 fixed its cap). CD8 = seeded (v24). Th = needs the
same seed (v25). Each is the missing baseline-immunosurveillance inflow that reconnects the in-tumor
pool to its stable circulating reservoir.

## 2026-06-18 v25 RESULT: Th seed = NEW BEST (mean 1.839, first mean < 2sig). Residual = CD8-cap denominator.

v25_th_seed (commit 0d51eea). mean 2.026 -> 1.839 (NEW BEST); median 1.588 -> 1.368; #>=2sig 21 -> 19.
- cd4_helper_density 5.65 -> 1.10 (Th collapse FIXED, absolute Th now ~12.8 vs 17, in CI).
- cd4_pct_gvax 12.05 -> 7.96; cd4_pct_gvax_nivo 9.67 -> 6.56 (recovered, still the worst targets).
- th_exhausted 3.45->2.41, treg_pct/treg_fraction/hiraoka all down.
- Re-balance regressions: cdc1_density 2.47->4.08, cdc2 0.79->1.63, m2tam_gvax 4.02->4.84, collagen 3.29->3.90.

RESIDUAL DIAGNOSIS (v25 PPC): absolute Th is now correct (cd4_helper 0.75x) but cd4_pct (FRACTION) is
still LOW (0.45x gvax / 0.34x nivo) -> the DENOMINATOR (nucleated_total) is inflated by OVER-abundant
pools: cd8exh_pct 4x, m2tam_pct 3.2-4.5x, treg_pct 2.45x (gvax), cd8_density 2.7x, cd8_pct 1.4x. The
v24 CD8 seed OVER-corrected CD8 upward (cd8_pct was LOW pre-seed, now 1.4x OVER), and CD8/cd8exh/
cd8_density are all capped by rho_CD8_max (free PLACEHOLDER, posterior 2.65e7 -> ~291/mm2, no anchor).

NEXT (v26, cheap CSV-only): trim rho_CD8_max prior 1e7 -> 5e6 toward the cd8_density_pooled target
(62/mm2). UNAMBIGUOUS multi-target win -- cd8_density (2.7x), cd8_pct (1.4x), cd8exh (4x) ALL want
LESS CD8, and shrinking the denominator LIFTS cd4_pct. Same legit placeholder-re-center as rho_Treg_max
v23 (free param, live density target, passes lit-anchor gates). The seed floor prevents re-collapse.
Then: m2tam (macrophage arm, separate/known) + cdc1/cdc2 re-balance + collagen (ECM).

## 2026-06-18 v26 RESULT + cd4_pct residual = denominator-coupling trap (end of clean structural levers)

v26_rhocd8_trim (commit 5caf91d): mean 1.839 -> 1.621 (NEW BEST); median 1.368 -> 1.180; #>=2sig 19 -> 16.
CD8 cluster came down as predicted: cdc1_density 4.08->1.20 (v25 regression reversed), cd8_density
4.39->3.05, cd8_pct_nivo 3.48->2.15, cd8exh 5.65->4.44 & 3.68->2.45, cd8cd137_urelumab 3.09->1.61.

SESSION ARC (structural immunosurveillance-seed insight): mean 2.145 (v20) -> 1.621 (v26), median 1.18,
#>=2sig 22->16. v23 rho_Treg_max re-center, v24 CD8 seed, v25 Th seed, v26 rho_CD8_max trim. Every
in-tumor T pool was on a proportional-cascade knife-edge disconnected from its stable circulating
reservoir -> ~1/3 collapsed to unphysical 0 -> the near-zero tail drove the 5-12sig W. Seeds fixed it.

cd4_pct RESIDUAL (8.1/6.5sig, now the dominant outlier) -- DENOMINATOR-COUPLING TRAP, NOT a clean lever:
- nucleated_total_T decomp (gvax_nivo d21, median): cancer C1 3.83e8 + CAF 4.8e8 (myCAF 4.07e8 ALONE >
  cancer!) = 72% of nucleated; immune 28%. cd4_pct = (Th+Th_exh+Treg)/nucleated.
- cd4_pct is LOW (0.34-0.45x) while cd8_pct/cd8exh/m2tam/treg are HIGH (1.4-4.5x). So lowering the
  cancer/CAF denominator would LIFT cd4_pct but INFLATE the already-over fractions -> coupled, no clean
  denominator move. And cd4_pct numerator is the Th+Th_exh+Treg SUM, so redistributing within CD4
  (Th<->Th_exh, the th_exhausted 0.78 tension) doesn't change it. Raising total CD4 overshoots
  cd4_helper (Th already 0.75x, ~at target). => cd4_pct is largely IRREDUCIBLE here: a genuine
  multi-target tension (cd4_pct vs cd8/m2/treg fractions vs cd4_helper absolute vs th_exhausted).

REMAINING >=2sig (16) are now HETEROGENEOUS & harder (no shared structural lever):
- CD4 sub-composition conflict: cd4_pct (8.1/6.5), th_exhausted (2.2), treg_fraction_cd4 (2.2),
  treg_pct (2.1) -- over-constrained, partly irreducible.
- Macrophage arm (m2tam 4.9/2.3): known separate, k_Mac rates anchored ([[project_macrophage_abundance_arm]]).
- CD8 cytotoxic FUNCTION (cd8_fc 4.2, cd8gzmb 3.1, cd8cd137 2.4): fold-change/effector-function axis,
  different from abundance.
- ECM/fibroblast (collagen1 3.4; myCAF over-abundance also inflates the cd4_pct denominator).
- Residual CD8 abundance (cd8_density 3.05, cd8exh 4.4/2.5, cd8_pct 2.1): seed/cap balance, partly the
  cd8exh-too-high downstream of the seed.
END OF CLEAN STRUCTURAL LEVERS for the composition cluster -- remaining work is per-mechanism (CAF/myCAF
abundance, CD8 effector function, macrophage arm) or accept-the-conflict (CD4 sub-composition).

---
MACROPHAGE ARM TRACE (2026-06-19, v26 parquet fractions) -- OVERTURNS the "abundance-only, don't touch
the split" diagnosis ([[project_macrophage_abundance_arm]], 2026-06-02). Model vs target at d21:
  m1tam_pct: model 0.0031 vs target 0.0053 (slightly LOW); m2tam_pct: model 0.0376 vs target 0.0074 (5x HIGH).
  => model M2/M1 ratio ~11.5 vs observed ~1.4 (m1tam/m2tam targets) / ~3.4 (m1_m2_ratio_gvax_nivo target 0.296).
  total TAM pct: model 0.0407 vs target 0.0127 (~3.2x high).
So it is BOTH: (a) total TAM ~3x over-abundant (no carrying cap on free k_Mac_rec recruitment), AND
(b) the d21 split is ~3-8x too M2-skewed (M1 is actually a touch low). A carrying cap ALONE does not fix it
(capping total at the 11.5 ratio overshoots m1tam low and leaves m2tam high); polarization rebalance alone
does not fix it (total still 3x high). BOTH moves land both targets: cap total ~3.2x AND shift M2/M1 11.5->1.4.
m1_m2_ratio targets (baseline 0.518, gvax_nivo 0.296) sit at ~0.24sig because their bootstrap CI95 is huge
(non-informative, like tam_density CI [27.6,~250]); the tight constraint is m2tam_pct. NEXT: check whether
GM-CSF (GVAX) -> M1 repolarization exists in the model -- if missing, the d21 M2-skew is a missing-mechanism
(GVAX is GM-CSF-secreting, classically myelopoietic/M1-inflammatory), not just a phi_M2_skew parameter. Then
toy/size rho_Mac_max niche cap. Held-out lock in calibration_targets/heldout_lock.yaml is in effect first.

---
MACROPHAGE FIX — TOY + SWEEP (2026-06-19, scripts/toy_macrophage_cap.py + k_Mac_rec posterior sweep):
TOY (rigorous): summing the M1/M2 ODEs, polarization cancels -> total TAM = R/k_death, SPLIT-INDEPENDENT.
A logistic recruitment cap rho_Mac_max sets the abundance ceiling: to cut total 3.2x, rho ~ 0.31*M*.
SWEEP (ground truth, gvax d21, k_Mac_rec x1.0/x0.3/x0.1):
  M2/M1   10.6 -> 8.9 -> 7.0      (10x recruitment cut only improves split 1.5x)
  phi     0.88 -> 0.83 -> 0.79    (barely moves)
  IL10    0.067-> 0.023-> 0.012   (strongly M2-coupled)
  TGFb    0.72 -> 0.64 -> 0.64    (myCAF-dominated, NOT M2 -> phi stays high)
=> The M2->TGFb/IL10->phi feedback is WEAK (TGFb is myCAF-sourced). Cap fixes abundance but NOT the split,
and cap-alone WORSENS m1tam (M1 already 0.58x; cutting total 3.2x at ratio ~7 drops M1 further). The 11.5
ratio is driven by the ENTRY-SPLIT (monocytes recruited directly to M2 at fraction phi~0.88, macrophage_module
line 154 "bypassing the M1 state"). FIX = TWO levers, both in macrophage_module.m, ONE build:
  (1) rho_Mac_max niche carrying cap on recruitment (abundance ~3.2x; prior ~1.5e6 cell/mL, SBI-calibrated).
  (2) recruit monocytes to M1, M2 forms via M1->M2 polarization (removes the entry-split front-loading;
      standard QSP-IO topology; preserves Chen-2015 total-TAM anchor since total=R/k_death either way).
Then refresh-cpp + parity + trace_at_posterior_overlay to verify m1tam->0.0053 / m2tam->0.0074, then SBI
(--drop-observables gvax_nivo_urelumab per heldout_lock). OVERTURNS project_macrophage_abundance_arm
("not the split, dont re-chase k_M2_pol") — the split IS the dominant lever; it's the entry-split structure,
not k_M2_pol per se. GM-CSF confirmed out-of-compartment (V_ID depot only) so NOT the missing arm.

---
v27 RESULT (2026-06-19, macrophage two-lever fix, 20k HPC, --drop-observables gvax_nivo_urelumab):
CONDITIONED targets (61, excl held-out urelumab lock): mean W 1.621 -> 1.437 (-0.184), #>=2sig 16 -> 10. NEW BEST.
- m2tam FIXED: gvax 4.94->0.66, nivo 2.30->0.61 (the headline 4.9sig outlier gone). M2/M1 11.5->~2.5 as the trace predicted.
- COUPLED payoff (suppression/denominator shrink): cd8exh_gvax 4.44->2.98, cd8_density 3.05->2.02, cd8cd137_nivo 2.41->1.33,
  icaf 1.35->0.59, treg_nivo 1.05->0.49, cdc2 improvements.
- Minor regressions: tam_density 0.15->1.63 (cap slightly AGGRESSIVE -> total TAM now a touch LOW; rho_Mac_max 1.5e6->~2.5e6
  would recover it + m1tam, m2tam 0.66 has headroom — deferred, <2sig), treg_fraction_baseline 0.57->1.23, cd8_pct_nivo 2.15->2.57.
- Held-out urelumab cd8cd137 1.61->11.59: the LOCK working as designed (now a held-out PREDICTION, not a fit). The mean
  including it is 1.601 (misleading); report the 61-conditioned mean 1.437. Earlier scenario-out had urelumab gap -0.31 at v26;
  under v27 it does NOT generalize unsupervised -> worth noting but it's held-out info, not a regression.
- cd4_pct did NOT improve (gvax 8.14->7.87, nivo 6.51->6.84): the ~3x TAM cut barely moved the denominator because it is
  CAF/CANCER-dominated (72%), TAM is a small slice of the 28% immune. CONFIRMS cd4_pct's denominator problem is the myCAF/CAF
  over-abundance, NOT TAM. NEXT STRUCTURAL TARGET = CAF/myCAF abundance (also drives collagen1 3.00 + the cd4_pct denominator).
Remaining >=2sig (10): cd4_pct gvax 7.87 / nivo 6.84 (CAF denominator), cd8_fc 4.08 + cd8gzmb 3.09 (CD8 effector FUNCTION axis),
collagen1 3.00 (myCAF), cd8exh 2.98/2.31, cd8_pct_nivo 2.57, cd8_density_declines 2.13, cd8_density 2.02.

---
v27 CAF/cd4_pct RE-SCOPE (2026-06-19, trace + target audit) — cd4_pct CONFIRMED IRREDUCIBLE; CAF not a lever:
- CAF trace (baseline, v27 overlay): CAF:cancer = 1.17 (myCAF:cancer 0.90), BELOW the f_stroma_max cap 2.43 (cap NOT
  binding) and f_stroma_max is submodel-anchored (Torphy/Ogawa). stromal_fraction W=0.56, mycaf/icaf/apcaf fractions
  0.40/0.59/1.09 ALL FIT -> CAF abundance + subtype split match data. Lowering CAF would BREAK stromal_fraction. NOT a lever.
- cd4_pct denominator audit: source (Li/Zheng 2022 Cancer Cell Fig S3H) measured CD4 as "% of all nucleated cells" =
  SAME denominator as the model (nucleated_total). NOT a definition mismatch. (And the note says model should slightly
  OVER-estimate since B cells absent from denom -> opposite of the 0.45x miss.)
- So: stromal_fraction + CAF subtypes + cancer (tumor_fold) + absolute CD4 (cd4_helper 1.11) ALL FIT, yet cd4_pct 2x low.
  => GENUINE multi-target/cellularity CONFLICT (can't fit all those AND a high CD4 fraction). IRREDUCIBLE by clean levers.
  Confirmed 3 ways: not TAM (v27), not CAF (this trace), not denominator-definition (this audit). ACCEPT-THE-MISS /
  needs-new-observable or a cellularity reconciliation; do NOT chase (would overfit or break a fit target).
- REMAINING CLEAN LEVERS (re-scoped): (1) collagen1 3.0 = collagen OVER-SECRETION (cross-model audit flagged ~10x high;
  k_col_sec / collagen reaction fibroblast_module_enhanced.m:649; independent of CAF count -> won't break stromal_fraction).
  (2) CD8 effector-FUNCTION axis cd8_fc 4.08 + cd8gzmb 3.09 (check project_cd8fc_resolved_accept history first).
  (3) residual CD8 abundance cd8exh 2.98/2.31, cd8_pct_nivo 2.57, cd8_density 2.02/2.13 (seed/cap balance).

---
v27 CONVERGENCE ASSESSMENT (2026-06-19) — CLEAN STRUCTURAL LEVERS EXHAUSTED at mean 1.437 / #>=2sig 10.
Each remaining >=2sig target classified (NONE is a clean hands-off structural lever):
- cd4_pct 7.87/6.84 = IRREDUCIBLE cellularity/multi-target conflict (CAF+cancer+absolute-CD4 all fit, denom matches
  Li/Zheng2022; can't also give a 2x-higher CD4 FRACTION). Accept-the-miss or needs-new-observable.
- cd8_fc 4.08 + cd8gzmb 3.09 = CD8 effector-FUNCTION; already deep-dived (structural-outlier loop iters 3-6, 2026-06-08)
  and given a structural fix (f_IL2_synaptic, commit 16b1239); residual ACCEPTED as near-miss. Re-treading not warranted.
- collagen1 3.0 = secretion (k_col_myCAF_sec, Illsley) AND degradation (k_col_deg) both submodel-ANCHORED; the "10x
  secretion" audit flag was REFUTED (max-vs-basal, 2026-06-03). Residual = data/target abundance tension, not a rate bug.
- cd8exh 2.98/2.31 + cd8_pct_nivo 2.57 + cd8_density 2.02/2.13 = OVER-DISPERSION tails of the RESOLVED CD8 cluster
  (all 12 CD8 obs in posterior 90% CI since 2026-05-18); spread reflects real Blessin Ki67 cold/hot heterogeneity (cv->INF),
  not a defect. Narrowing = misrepresenting biology.
=> Session arc: v20 2.145/22 -> v26 1.621/16 -> v27 1.437/10 via the immunosurveillance SEEDs + the macrophage two-lever fix.
This is the principled WALL: every next move is an overfit-risk trade (tune CD8 seed/cap balance), an anchored no-op, or
accept-the-miss. Per the model-form-uncertainty methodology (notes/calibration/model_form_uncertainty.md) DON'T add flexibility
to chase these. DECISION GATE for the user: (a) accept v27 + move to writeup/PR; (b) invest in NEW OBSERVABLES to break the
cd4_pct cellularity conflict; (c) knowingly accept overfit-risk to shave the CD8 over-dispersion residuals. Recommend (a)+(b).

---
v29 cd8_fc IL-2-GATED CAP = NEW BEST (2026-06-19, commit 74cf69e, KEPT after LOO-gate):
Mean W 1.573 -> 1.396, median 1.201 -> 0.995, #>=2sig 14 -> 12 (62 targets, urelumab conditioned).
FIX: V_T CD8 cap made IL-2-niche-responsive rho_CD8_max*(1+alpha_IL2_cap*H_IL2_cap), H_IL2_cap a cooperative
(n=2) Hill of f_IL2_synaptic*V_LN.IL2 (the only signal 8x-asymmetric AND equal across gvax/gvax+nivo; same niche
f_IL2_synaptic uses for division destiny). alpha_IL2_cap=2.4, IL2_cap_50=0.0195nM SBI-cal. Diagnosis: treated CD8
was CAP-limited (Spearman +0.56, trafficking inert) and barely rose (1.07x) -> cd8_fc ~1.3 vs target ~6; both
treated targets wanted more CD8 (conflict-free). Toy scripts/toy_cd8fc_il2gate.py (n=2 -> <5% baseline leak).
RESULTS: cd8gzmb_gvax 3.26->1.89 (cleared), cd8_fc_nivo 4.24->3.20 (partial, still >2sig), cd8_fc_gvax 1.76->1.35.
Coupled (both treated targets wanted more CD8): cd8_pct_nivo 3.26->1.82, cd8exh_nivo 2.75->1.94, cd8_pct_gvax
2.19->1.38, cd8cd137_nivo 2.59->1.59, cdc1 3.10->1.37 (all cleared). LEAK GUARD PASSED: cd8_density 2.07->1.36 (NOT
inflated -- gate H=0.009 at baseline). Regressions (overshoot): cd8exh_gvax 3.00->3.75 (gate fires in gvax arm too,
extra CD8->exhaustion, no nivo to relieve), treg_pct_gvax 1.40->2.65, cdc2_gvax 1.35->2.15.
LOO-GATE (cluster-LOO, IN_SAMPLE=v29): cd8_function cluster gap +1.49 BUT decomposed: cd8_fc/cd8gzmb/checkpoint
ALL generalize (gaps +0.06..+0.39, -0.19) = the fix is REAL not propped. The +1.49 is ENTIRELY the cd8cd137 targets
(gvax +1.27, nivo +2.90, urelumab +6.99) = the SEPARATE CD137-agonist mechanism problem (urelumab tension), which is
PROPPED -> confirms CD137 needs its own mechanism fix (the v29 cd8cd137_nivo 2.59->1.59 "win" is conditioning-propped,
not real). cd8_abundance cluster gap +0.59 (coupled side-effect, moderate). VERDICT: KEEP -- cd8_fc fix verified.
REMAINING for cd8_fc: cd8_fc_nivo 3.20 still >2sig + cd8exh_gvax overshoot 3.75. NEXT v30 = make the cap gate
NIVO-AWARE: add the de-exhaustion signal (H_PD1_C1 0.51->0.001 ONLY under nivo) so the nivo arm gets MORE cap boost
and gvax LESS -> finishes cd8_fc_nivo + removes the gvax-exhaustion overshoot. Then CD137 mechanism (cd8cd137 propped).

---
v30 NIVO-AWARE GATE = TRIED + REVERTED (2026-06-19, build a71134b -> revert db4280b; v29 stays BEST):
Made the IL-2 CD8-cap boost scale by (f_IL2cap_basal + (1-f_IL2cap_basal)*(1-H_PD1_C1)) so the nivo arm
(H_PD1_C1->0.001) gets full niche expansion, gvax (H_PD1_C1~0.51) only the floor. Trace-verified the de-coupling
(nivo CD8 3.7e8 > gvax 3.09e8; equal at v29), parity 5/5. THE GOALS WERE ACHIEVED: cd8_fc_nivo 3.20->2.83,
cd8exh_gvax 3.75->3.09 (overshoot recovered), no gvax re-break (cd8gzmb 1.89->1.76, cd8_pct 1.38->1.27), no leak
(cd8_density 1.36->1.07). BUT NET WORSE: mean 1.396->1.430, #>=2sig 12->13 (mean diff within reseed noise ~0.06,
but the count went UP and cd8_fc_nivo did NOT clear 2sig). The new f_IL2cap_basal param gave the SBI re-balance
freedom that TRADED composition elsewhere: cdc1_density 1.37->2.39, cdc2_gvax 2.15->3.11, cdc2_density 0.59->1.28
(real DC re-balance), th_exhausted 2.14->2.70. (cd8cd137_nivo 1.59->3.46 is the PROPPED CD137 target UN-propping,
not a real loss -- its v29 1.59 was conditioning-fake per the LOO; held-out 4.49.) VERDICT: REVERT per protocol
(not a net new best). The nivo-aware MECHANISM is sound (de-couples the arms, improves the whole CD8 axis) but the
implementation netted worse because the extra param's re-fit cost DC > the CD8 gain. RETRY PATHS if revisited:
(a) tighter f_IL2cap_basal prior (sigma 0.5->0.2, center near 0.5) to constrain the re-balance; (b) understand the
CD8-cap <-> DC(cdc1/cdc2) coupling (more CD8 freedom shifted the priming/DC params). cd8_fc is now at the practical
limit of the IL-2-cap line: cd8_fc_nivo 3.20 (v29) is the accepted residual unless (a) works. NEXT: CD137 mechanism
(cd8cd137 propped, urelumab tension) + rho_Mac_max 1.5e6->2.5e6 (tam_density). BEST stays v29 (mean 1.396/#>=2sig 12).

---
CD137 MECHANISM = NOT A LEVER (2026-06-19, diagnosed, no build): the cd8cd137_pct targets (CD137+ within-TLA CD8
fraction; tla_module.m CD8_TLA -> CD8_TLA_act gated by H_CD137_T=aCD137/(aCD137+CD137_50), f_act_base floor) are
ALL FIT at v29 in-sample (gvax 0.66, nivo 1.59, urelumab 1.32, all <2sig). Target asymmetry is huge (gvax 0.015,
nivo 0.006, urelumab 0.827 -- the agonist drives 82.7% CD137+). The LOO-propping is INHERENT not a defect: urelumab
is the ONLY arm with the CD137 agonist, so it is the only data constraining k_CD137_act; held-out, nothing predicts
an 82.7% activation only that drug produces. Single-arm-data limitation, conditioned-and-fit. NOTHING TO FIX.
v29 CONVERGENCE STATE (mean 1.396, #>=2sig 12): no fresh clean structural lever remains. The 12 are: cd4_pct x2
(irreducible cellularity), collagen1 (both rates anchored), th_exhausted + PDAC_IL10 (established conflict/accept),
cd8exh_gvax + cd8_fc_nivo (cd8_fc IL-2-cap line at its limit, v30 reverted), treg_pct_gvax + cdc2_exceeds (v29
cd8_fc-fix re-balance costs), treg_fraction_hiraoka + cd8_density_declines + treg_cd8_ratio (Treg/temporal mechanistic,
likely the cd4-sub multi-target conflict). Session arc 2.145 -> 1.396. Near the practical wall again, at a better point.
