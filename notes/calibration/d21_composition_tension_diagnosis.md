# d21 immune-composition tension — why the CD8/CD4 cluster won't drop below 2σ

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
