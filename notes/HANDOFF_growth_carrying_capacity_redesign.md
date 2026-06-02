# Handoff: tumor growth × carrying-capacity × vasculature × stroma redesign

**Date:** 2026-06-02
**Author context:** terminal conclusion of the GVAX/nivo "frozen treatment-response
target" investigation (`notes/model/treatment_response_gain_trace.md`).
**Branch:** `feature/growth-rate-audit` (primary checkout — has the trace doc + this note).

---

## TL;DR (read this first)

The frozen GVAX/nivo day-21 targets (`cd8_fc`, `tumor_fold`) are **not** a kill-rate /
suppression / priming problem. They are downstream of a **tumor-growth ×
carrying-capacity structural inconsistency**. The model cannot simultaneously be
(1) hypovascular/desmoplastic, (2) growing at the clinical volume-doubling time
(132–152 d), and (3) a 3.2 cm tumor at diagnosis. It currently "resolves" this by
inflating `k_C1_growth` ~6× above the clinical-VDT value, and **that inflated growth
is exactly what makes immunotherapy unable to shrink the tumor** (growth outruns the
kill ceiling by ~5×). **No kill-arm change can unfreeze `tumor_fold` until the core
growth/`C_max` equations are fixed.** This is a scoped structural sprint on the
cancer-growth + carrying-capacity + vasculature + stroma coupling — not a parameter
edit, not a kill-arm change. **STOP the kill/suppression/priming line until this lands.**

---

## Why this blocks everything

Every prior calibration cycle that touched the treatment arm — Cy durable effect,
PD-L1 rebaseline, cytokine sources, the planned suppression recompose + priming boost
— worked the **kill / suppression / priming** machinery. They all failed to move
`tumor_fold` (stuck ~1.57 vs obs ~0.84). The reason is now clear: the binding
constraint is the **growth rate the kill competes against**, which is inflated to
~0.020/day (effective) because the model needs a fast intrinsic rate to grow a
diagnosis-size tumor under its carrying-capacity structure. The kill ceiling
(~4.4e-3/day at the model's CD8) is ~5× below that. You cannot win the kill arm
against inflated growth, and you cannot lower growth without the tumor failing to
reach diagnosis size. **The growth/`C_max` equations gate the whole treatment arm.**

---

## The current equations (the map)

All references are to the **active** model
(`scripts/immune_oncology_model_PDAC.m` assembles modules; cancer is called as
`'Gompertzian'` at `:62`).

### Cancer growth & death — `core/modules/cancer_module.m`
- **Growth (`:66`, Gompertzian):**
  `k_C1_growth · V_T.C · log(max(C_max/(C_total+cell), 1))`
  → hard-stops at `C = C_max` (the `max(...,1)` floor makes growth exactly 0 once
  `C_total ≥ C_max`; the tumor can never exceed `C_max`).
- **Death (`:73`):** `k_C1_death · V_T.C → V_T.C_x` (linear; feeds the dead/necrotic
  pool `C_x`).

### Carrying capacity `C_max` — **redefined** in `core/modules/fibroblast_module_enhanced.m:335`
(`cancer_module.m:101` sets `C_max = V_T.K`; the fibroblast module `strrep`-replaces it):
```
C_max = (V_T.K + k_stroma_support · (k_stroma_myCAF·V_T.myCAF
                                    + k_stroma_iCAF·V_T.iCAF
                                    + k_stroma_apCAF·V_T.apCAF))
        · (1 − phi_collagen/(phi_collagen + phi_col_50_Kmax))
```
- vascular `V_T.K` + **stromal-support** term (subtype-weighted CAF sum), the whole
  thing **down-modulated by a collagen barrier**.
- **At the k=0.020 diagnosis state: `C_max = 9.2e8`, of which `V_T.K` is only 17% —
  stromal support is ~83%.** `C_max` is stroma-dominated, not vascular.

### Vasculature `V_T.K` — `cancer_module.m:102–106`
- VEGF secretion `k_vas_Csec·C_total`; degradation `k_vas_deg·V_T.VEGF`.
- K growth `k_vas_growth·C_total·VEGF/(VEGF+VEGF_50)`.
- K decay `k_vas_decay·V_T.K·(C_total/cell·2.57e-6)^(2/3)` (∝ surface area).
- Steady state ⇒ `V_T.K ∝ C^(1/3)·H_VEGF` (sub-linear in C).

### CAF carrying capacity (stromal support source) — fibroblast module
- CAF cap ≈ `f_stroma_max · C_total + K_stiff_niche · H_stiff_fib` (stroma scales
  with cancer paracrine + a stiffness niche). So the stromal-support term in `C_max`
  is **itself ∝ C_total** ⇒ `C_max` is partly **self-referential**.

### Tumor volume `V_T` — `fibroblast_module_enhanced.m:799`
```
V_T = V_Tmin + ((C_x+C_total)·vol_cell + (CD8_exh+Th_exh+T_total)·vol_Tcell + …)
      + V_T.collagen/rho_collagen
```
- **`V_T` expands with cell count + collagen.** There is **no fixed physical volume**
  — cells always "fit." So `C_max` (carrying capacity) is the *only* brake on cell
  number; a "physical packing limit `C_phys`" concept does NOT apply here (this killed
  one of the candidate fixes below).

### Key parameter values
| param | value | source / note |
|---|---|---|
| `k_C1_growth` | **0.0495** (submodel posterior, organoid-inflated) | CSV default 0.01 (Ryu/Desai); TVDT-only would be ~0.008 |
| `k_C1_death` | 0.003 | Palsson 2013 |
| `k_vas_growth` | 0.15 | "reduced ~50× from HCC for PDAC hypovascularity" (Xiang 2014) |
| `k_vas_decay` | 0.004 | "increased 10× for stromal vessel compression" (Provenzano 2012 / Jacobetz 2013) |
| `VEGF_50` | 2.41e3 | Xiang 2014 |
| `K_initial` | 1.03e4 | Xiang 2014 |
| `k_stroma_support`, `k_stroma_{my,i,ap}CAF` | — | Xu 2010 + Hwang 2008 orthotopic dose-response submodel targets |
| `phi_col_50_Kmax`, `f_stroma_max` | — | ECM module |
| `initial_tumour_diameter` (diagnosis target) | 3.2 cm | varied 1–5 cm |

> **NOTE:** several of these are themselves submodel-anchored. The redesign is
> **structural (equation form)**, not free-knob tuning — changes must keep the
> existing vascular/stromal/ECM/VDT submodel targets satisfied (see "Constraints").

---

## The inconsistency triangle (the core problem)

Pick any two — the current structure can't deliver all three:

1. **Hypovascular / desmoplastic PDAC** (anchored: Xiang 2014, Provenzano/Jacobetz)
   → low vascular `V_T.K`, collagen-suppressed `C_max`.
2. **Clinical VDT 132–152 d** (anchored: Ahn 2017 n=100, Jang 2015 n=22)
   → `k_C1_growth ≈ 0.005–0.008/day`.
3. **3.2 cm tumor at diagnosis** (clinical fact for resectable PDAC).

The model picked (1)+(3) and **broke (2)** by inflating `k_C1_growth` to 0.0495.

### The growth mechanism that creates the cap
Net growth `= k_C1_growth·log(C_max/C) − k_C1_death`. The tumor stalls when this → 0,
i.e. at `C/C_max = exp(−k_C1_death/k)`. With `C_max` stroma-dominated and
self-referential (∝ `C_total`) but **sub-linear at scale** (vascular `V_T.K`∝C^(1/3);
collagen barrier rises as collagen accumulates), a **slow tumor builds less stroma →
lower `C_max` → caps at a smaller size**. Self-limiting spiral.

### Quantitative evidence (all from C++ `qsp_sim` traces this session)
- **k=0.008 (clinical VDT) hard-caps the tumor at 1.47 cm** — confirmed NOT a
  timescale artifact (tested to `max_days=40000` ≈ 110 yr; same 1.47 cm).
- Threshold sweep: k=0.015 → 2.89 cm; **k=0.020 → reaches 3.2 cm.** So min viable
  `k_C1_growth ≈ 0.018–0.020`, still ~3× the clinical VDT.
- k=0.020 diagnosis state: `C_total=5.9e8`, `C_max=9.2e8` (C/C_max=0.64, Gompertz
  log=0.445), `V_T.K=1.52e8` (17%), `myCAF=5.4e8`, `iCAF=2.1e8`, `apCAF=3.9e7`,
  `phi_collagen=0.138`, `C_x=4.1e7`.
- k=0.008 stall (~1.47 cm): back-of-envelope `C_max ≈ 8e7` — **~11× lower** than the
  9.2e8 at 3.2 cm. The carrying capacity itself collapses for the slow tumor.
- Effective growth `k·Gompertz − death`: **current k=0.0495 → ~0.020/day**
  (realized net VDT ~53 d, vs clinical 132–152 d → ~2.6–3× too fast); k=0.020 → eff
  ~0.009 (realized net VDT ~306 d at the diagnosis operating point).
- Kill ceiling (unsuppressed, model CD8 ~2e6) ≈ **4.4e-3/day**. Ratio kill/eff-growth:
  **0.22×** (current 0.0495), **0.50×** (k=0.020), **1.35×** (k=0.008). I.e. lowering
  growth toward clinical is what makes the kill arm winnable.
- `tumor_fold` (21 d, gvax_nivo): **1.57** (current) → **1.05** (k=0.020) → obs **0.84**.
  Halving growth already gets most of the way; the rest is the kill arm — but only
  *after* growth is fixed.

---

## The coupling you must not get wrong

The **organoid `k_C1_growth` target** (`k_C1_growth_intrinsic_PDAC_deriv001.yaml`,
Usman 2022, 7-day organoid doubling → 0.099) measures **intrinsic cell-cycle
proliferation**, not net in-vivo growth. It is the same parameter-semantic mismatch
already documented for the **excluded** `k_C1_growth_kim2017` (2D-monolayer doubling)
— see `calibration_targets/submodel_targets/excluded/README.md`. It is the organoid
target that pulls the posterior from the TVDT-implied ~0.005–0.008 up to 0.0495.

**Excluding the organoid is correct in principle, BUT it is coupled to the
carrying-capacity fix and MUST NOT ship alone:**
- With the organoid excluded, the submodel posterior drops to `k_C1_growth ≈ 0.008`.
- At 0.008, **most SBI draws fail `evolve_to_diagnosis`** (can't reach 3.2 cm) → sim
  success collapses (the same failure mode the Kim2017 exclusion note warned about).
- So **the organoid's inflation is currently load-bearing** — it compensates for the
  carrying-capacity structure. Keep the organoid target **ACTIVE** until the
  carrying-capacity redesign lands; then exclude it + regen + fresh SBI **together**.

(This session prototyped the exclusion in a now-discarded worktree purely to *confirm*
the coupling — see "State of the repo" below. The organoid target remains active on
`main`/`feature/growth-rate-audit`.)

---

## Scoping the redesign

**Design question:** how should the tumor reach a clinical-size (3.2 cm), partly-
necrotic, desmoplastic mass at a clinical-VDT growth rate, under hypovascularity —
without the carrying-capacity hard-cap stalling it small?

### Candidate directions (NOT yet decided — needs the diagnostic below first)
1. **Re-examine whether the carrying-capacity terms over-restrict.** `C_max` is
   stroma-dominated; PDAC stroma is enormous and PDAC *does* reach 3–4 cm. Is the
   collagen barrier `(1 − phi_collagen/(phi_collagen+phi_col_50_Kmax))` suppressing
   `C_max` too hard? Is the stromal-support scaling too weak at scale? Is the
   hypovascular vasculature tuning (k_vas_growth 50×↓, k_vas_decay 10×↑) appropriate
   for `C_max`'s 17% vascular share, or is it dragging the cap down?
2. **Make death/loss density- or hypoxia-gated instead of constant.** The constant
   `k_C1_death=0.003` is part of the stall (`C/C_max = exp(−death/k)`). A hypoxia/
   crowding-gated death (low in well-perfused rim, high in core) would let the
   oxygenated rim keep proliferating while the core becomes necrotic — the
   biologically real PDAC picture — and decouple the stall from a constant brake.
3. **Decouple "proliferation capacity" from "vascular support."** Let proliferation
   run against stromal/space capacity while vasculature gates a **hypoxic-necrosis
   death** term (`→ C_x`). CAUTION: naive arithmetic says bridging clinical-k to
   3.2 cm purely via necrosis needs ~90% necrosis (unrealistic) — so this only works
   if combined with (1) raising the effective capacity; necrosis alone is not the fix.
4. **Reconsider the diagnosis-state calibration anchor.** `evolve_to_diagnosis` grows
   from healthy to a fixed 3.2 cm within `[min_days 120, max_days 7300]`
   (`resources/cpp/healthy_state.yaml`). Is "single fixed diameter reached within 20
   yr" the right constraint, or should the natural-history duration / diameter
   distribution be part of the calibration?

### ⚠️ Dead ends (do NOT re-explore)
- **"Physical packing limit `C_phys`"** — `V_T` volume expands with cells
  (`fibroblast_module_enhanced.m:799`), so there is no fixed-volume packing cap.
- **Kill-arm fronts** (suppression composition / `max()` recompose, priming boost,
  `R50_Treg`, Treg-gate mean-field) — cannot win while growth is inflated; revisit
  only AFTER growth is fixed (then re-run the kill-factor gain probe).
- **EC50 corners** (`H_pore_T`, `TGFb_50_Teff`) — both anchored; were a
  submodel-overlay confound, not bugs (see trace doc).
- **Pure `k_C1_growth` re-anchor** — coupled to `C_max` structure; breaks evolve.

### Constraints the redesign must keep satisfied (don't break these)
- VDT targets `k_C1_growth_PDAC_deriv001/002` (Ahn/Jang) — the redesign should let the
  model *reproduce* these (realized net VDT 132–152 d) at the data-correct rate.
- Stromal/`C_max` submodel targets: `k_stroma_support` (Xu 2010, Hwang 2008),
  `stromal_fraction` (Ogawa 2021), `f_stroma_max`.
- ECM/collagen targets (`phi_col_ref`, `d_crit_T`, etc.: Wolf 2013, Rubiano 2018,
  Grizzi 2019) — `phi_collagen` feeds the `C_max` barrier and many Hills.
- Any vascular/VEGF targets (audit `calibration_targets/` for these before editing
  the vasculature terms).
- The necrotic fraction (if a necrosis mechanism is added) should match PDAC histology
  (typically modest; PDAC is more hypocellular-fibrotic than grossly necrotic) — this
  is a *new calibration handle*, ideally anchored to an extracted necrotic-% target.

---

## Q1 DIAGNOSTIC RESULTS (2026-06-02) — refines/corrects the diagnosis below

Ran the entry-point diagnostic via `qsp_sim --evolve-trajectory-out` at clinical
k=0.008 vs the inflated k=0.0495 (submodel medians overlaid, primary binary, no
equation change; artifacts `/tmp/growth_q1_20260602/`). **Three findings; the
"hard-cap" and "kill-downstream" framings above are partly WRONG:**

1. **The k=0.008 stall is a SOFT equilibrium, not a Gompertz hard-cap.** At the
   1.4676 cm asymptote `C/C_max = 0.405` (NOT `C≈C_max`); Gompertz log still 0.90;
   realized net rate 2.4e-9/day (true equilibrium, flat to t=7300 d). Measured
   `C_max = 1.38e8` (the "back-of-envelope `C_max≈8e7`" above was wrong).

2. **The binding term is the STROMAL-SUPPORT magnitude — collagen barrier and
   vasculature are not it.** `C_max` collapse stall→ref: stromal support 8.07e7→
   7.66e8 (**9.5×**, tracks C_total), vascular `V_T.K` 6.95e7→1.46e8 (2.1×),
   collagen barrier factor 0.916→0.930 (**inert, ~8% in both** — φ≈0.13 ≪
   φ_col_50=1.55). **Candidate "is the collagen barrier too hard?" is RULED OUT.**

3. **Immune killing is NOT the natural-history brake.** Knocking out CD8+NK
   (`k_C_CD8`,`k_NK_kill`→0) leaves the stall at 1.53 cm. The residual non-growth
   sink is M1 phagocytosis (`macrophage_module.m:268`), death-like. The "kill
   ceiling vs growth" story is real for the TREATMENT arm but the natural-history
   stall is purely growth-vs-capacity.

4. **Capacity, not growth, is the lever (direct confirmation).** At k=0.008: 5×
   `k_stroma_support` → 3.2 cm at 656 d; 5× `f_stroma_max` → 3.2 cm at 813 d.

**Root cause (sharpened):** `C_max` is ~proportional to current tumor size
(stroma ∝C, vasc ∝C^⅓), so **headroom `C_max/C` is pinned at ~1.9–2.5× at EVERY
size** ⇒ Gompertz net growth `k·log(headroom)−death` is size-independent and ≈0 at
clinical k. The inflated k=0.0495 brute-forces `k·log` above death. **Fix = a
FUNCTIONAL-FORM change giving the small tumor more headroom, WITHOUT scaling the
anchored stroma params** (`f_stroma_max` Ogawa2021 stromal_fraction 66% TSP;
`k_stroma_support` Xu/Hwang) — scaling those breaks stromal_fraction. Candidate
forms under side-by-side evaluation: (a) C-independent capacity floor in the
`C_max` rule (distinct from the ruled-out `C_phys` volume-packing dead-end — this
is a capacity term, not a volume constraint), (b) lagged/decoupled stroma-build
timescale, (c) growth-law swap (logistic small-C behavior). Necrosis is OPTIONAL
for the size problem (capacity alone reaches 3.2 cm) though still relevant to the
treatment arm.

---

## First diagnostic to run (the entry point) — DONE, see Q1 RESULTS above

**Decompose the `k=0.008` STALL state** to identify which `C_max` term binds the
1.47 cm cap (vascular `V_T.K` vs stromal support vs collagen barrier):
1. `evolve_to_diagnosis.cpp` has a trajectory dump (`write_traj_row`/`finalize_traj`).
   Find/enable its output path (check `qsp_sim` CLI for an evolve-traj flag, or add a
   `--dump-state` at the stall) and read `C_total`, `C_max`, `V_T.K`, the three CAF
   subtypes, `phi_collagen`, and the collagen-barrier factor along the trajectory.
2. At the 1.47 cm asymptote, confirm whether it's the Gompertz cap (`C≈C_max`) or
   net-growth = death, and which `C_max` component is limiting (i.e. is the vascular
   floor, the under-developed stroma, or the collagen barrier responsible for
   `C_max ≈ 8e7`?).
3. That pins the structural lever → then pick the candidate direction(s) above.

Setup: use a debug worktree (`scripts/setup_debug_worktree.sh <label> feature/growth-rate-audit`).
Note the setup script aborts on dangling SUNDIALS doc symlinks during `_deps` seeding;
finish manually (snapshot `.compare_cache/`, symlink `.venv`, copy `.env`) and — since
the diagnostic involves NO model-equation change — reuse the primary `qsp_sim` binary
(identical). For traces use `scripts/trace_at_submodel_medians.py` (overlays submodel
medians; remember it overwrites params present in `submodel_priors.yaml` — read EC50/
rate values from the **trace XML actually run**, not `parameters_PDAC.m` defaults).

---

## Validation gates (when implementing the fix)

Per `notes/workflows/iterative_model_debugging.md` + `feedback_simbio_dim_check_first`:
1. MATLAB edit (`cancer_module.m` and/or `fibroblast_module_enhanced.m`) → **SimBiology
   dim-check via `evolve_to_diagnosis`** FIRST (SimBiology rejects ill-formed reactions
   that C++ codegen silently passes).
2. Confirm `evolve_to_diagnosis` reaches 3.2 cm at clinical `k_C1_growth ≈ 0.008`, with
   a sane necrotic fraction and realized net VDT ~132–152 d.
3. `make refresh-cpp` + **`make parity`** (MATLAB↔C++ agreement).
4. Re-parity the *other* observables that depend on `C_max`/growth/stroma
   (`stromal_fraction`, vascular, density targets) — make sure the redesign didn't
   break them.
5. THEN exclude the organoid target (`git mv` to `excluded/` + README entry, drafted
   below) → `regen_submodel_priors.py --invalidate k_C1_growth` → fresh SBI cycle →
   re-run the kill-factor gain probe + `local_prior_pc_smoke` on `cd8_fc`+`tumor_fold`
   co-reachability (does φ=−0.345 break?).

### Drafted organoid-exclusion README entry (apply in step 5, not before)
The exclusion rationale is ready (mirrors the Kim2017 entry). When the fix lands, move
`k_C1_growth_intrinsic_PDAC_deriv001.yaml` → `excluded/` and add a "parameter-semantic
mismatch" entry: Usman 2022 organoid 7-day doubling = in-vitro intrinsic cell-cycle
proliferation (0.099), not the net in-vivo rate `k_C1_growth` represents; same class
as the excluded Kim2017; was load-bearing only because it compensated for the old
carrying-capacity cap.

---

## State of the repo (as of this handoff)

- **`feature/growth-rate-audit`** (primary checkout, pushed): the trace doc
  `notes/model/treatment_response_gain_trace.md` (EC50 resolution + growth audit +
  this terminal carrying-capacity conclusion) and this handoff note. No model-code
  changes. The organoid target is **ACTIVE** (unchanged); `submodel_priors.yaml`
  unchanged at `k_C1_growth=0.0495`. The model still works.
- **Worktree `pdac-build-growth-reanchor`** (`feature/growth-reanchor`): a prototype
  that moved the organoid to `excluded/` + regen'd to k=0.008 — used only to confirm
  the coupling (k=0.008 breaks evolve). **Discarded** after this handoff; nothing from
  it ships. (All confirming numbers are recorded above.)
- **Memory:** `project_model_grows_too_fast_vs_clinical_vdt.md` (index in MEMORY.md).
- **Prior commits this thread:** `c939ff5` (EC50 + growth audit).

---

## References
- Trace doc: `notes/model/treatment_response_gain_trace.md` (read the TERMINAL
  CONCLUSION + GROWTH-TARGET AUDIT sections).
- Equations: `core/modules/cancer_module.m:64–106`,
  `core/modules/fibroblast_module_enhanced.m:335` (C_max), `:799` (V_T volume).
- Diagnosis evolve: `cpp/sim/evolve_to_diagnosis.cpp`; config in
  `resources/cpp/healthy_state.yaml` (`min_days`/`max_days`).
- Growth targets: `calibration_targets/submodel_targets/k_C1_growth_PDAC_deriv001.yaml`
  (Ahn2017), `_deriv002.yaml` (Jang2015), `k_C1_growth_intrinsic_PDAC_deriv001.yaml`
  (Usman2022, to-exclude-with-fix); `excluded/.../k_C1_growth_kim2017_...` (precedent)
  + `excluded/README.md`.
- Memory: `feedback_simbio_dim_check_first`, `feedback_no_cross_worktree_artifact_sharing`,
  `feedback_submodel_targets_are_data`, `feedback_csv_sigma_shadowed_by_submodel`,
  `project_model_grows_too_fast_vs_clinical_vdt`.
