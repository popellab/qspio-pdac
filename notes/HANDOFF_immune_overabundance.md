# Handoff: suppressive-immune over-abundance (the composition-fraction wall)

**Date:** 2026-06-18
**Author context:** terminal conclusion of the autonomous convergence loop that landed
two structural wins (v19 rho_CD8_max retire-and-widen, v20 Th_exh gateway) plus the
v22 CD8-density cohort reconciliation. Best state v20: mean standardized Wasserstein
2.145, median 1.427. Branch `feature/tla-compartment` (PR #239, open for review).
Diagnosis log: `notes/calibration/d21_composition_tension_diagnosis.md` (2026-06-18 sections).

---

## TL;DR (read this first)

After the structural fixes above, the residual failing targets are the TME
*composition fractions* — `cd8_pct`, `cd8exh_pct`, `m2tam_pct`, `treg_pct`,
`cd4_pct` (4–9 sigma). They are NOT addressable by single-parameter tuning: that line
is exhausted (see "Dead ends"). The root, from the v22 reconciliation, is that the
model's *suppressive-immune compartment is over-abundant in absolute terms* — Treg
density ~3.5x and M2/TAM ~5x (total TAM ~9x per prior work) too high for a
cancer/stroma-dominated PDAC TME. Because the fractions share one denominator
(`nucleated_total`), they are a rigidly coupled system: fixing one numerator (e.g.
pulling CD8 down to its pooled density target in v22) shrinks the denominator and
pushes the others further off. So the fix has to lower the *over-abundant suppressive
pools* (Treg + M2), not chase individual fractions.

**Leading hypothesis (the reason this is scopeable, not open-ended): one shared root.**
Both over-abundant pools are fed by **V_T-proportional influx**, and `V_T` (tumor
volume) has no fixed physical cap — it expands with cell count + collagen. So immune
recruitment scales with an unbounded, inflated volume. If that holds, a single
structural change moves Treg, M2 *and* MDSC together, and it ties into the already-open
**GitHub #229 (V_T <-> C_max volume-budget unification)**. Phase 0 below tests this
hypothesis cheaply before any build.

This is genuinely harder than the growth/C_max sprint (`HANDOFF_growth_carrying_capacity_redesign.md`,
now DONE — see note at the end): that one had its diagnostic finished and a written
candidate fix. Here the homework is the diagnostic itself, and it may legitimately
bottom out in "the rates are right and the residual is degeneracy + cohort conflict" —
in which case the honest outcome is *accept the miss*, not force it.

---

## The current mechanism map (verified on feature/tla-compartment, 2026-06-18)

### Macrophages / TAM — `core/modules/macrophage_module.m`
Abundance is pure **recruitment vs death, with NO carrying cap**:
- Recruit M1: `k_Mac_rec * V_T * (CCL2/(CCL2+CCL2_50)) * H_vasc * (1 - phi_M2_skew)` (`:150`)
- Recruit M2: `k_Mac_rec * V_T * (CCL2/(CCL2+CCL2_50)) * H_vasc * phi_M2_skew` (`:153`)
- Death (both): `k_Mac_death * Mac` (`:165`, `:168`) + a post-eradication `k_cell_clear`
  funnel that is ~0 at diagnosis.
- Polarization: M1->M2 `k_M2_pol*M1*phi_M2_skew` (`:243`); M2->M1 `k_M1_pol*M2*(IL12/IFNg-gated)` (`:258`).
- No proliferation term — TAM is recruitment-sourced.

So total TAM steady state ~ `k_Mac_rec * V_T * CCL2gate * H_vasc / k_Mac_death`, and the
M1/M2 split is set by `phi_M2_skew` + the polarization fluxes. m2tam_pct runs 4.3–5.8x
over; m1tam_pct ~0.6x and m1_m2_ratio 0.23–0.40x (M1 too LOW relative to M2). Prior work
(memory `project_macrophage_abundance_arm`) found the dominant error is total TAM
over-abundance, not the split.

### Treg — `core/modules/Treg_module.m` (+ in-tumor renewal/trafficking)
- LN pipeline: nCD4 -> aTreg activation (`k_Treg_act`, APC+antigen gated) -> Treg
  proliferation (`k_Treg_pro`) -> export to circulation; death `k_Treg_death` in C/P/LN.
- In-tumor: logistic renewal capped at `rho_Treg_max` + trafficking-in
  `q_Treg_T_in * V_T * (C^2/(C^2+K_C2)) * (1-H_CXCL12) * H_vasc` + Th->Treg conversion
  `k_Th_to_Treg*Th*H_TGFb_Th2Treg`.
- This session's sweeps: rho_Treg_max posterior 4.04e6 cell/mL ~ the treg_density target
  (3.46e6); Treg sits ~1.5–3.7x OVER that cap, sustained by external feed. Th->Treg
  conversion is a WEAK lever (x0.2 -> -17%); the trafficking *rate* q_Treg_T_in is INERT
  in a sweep. So Treg is supply-fed but not by a rate you can turn down — note the
  trafficking term is `* V_T` (volume-scaled, like TAM recruitment).

### Tumor volume `V_T` — `core/model_compilation/simbio_init.m:147`
```
V_T = V_Tmin + ((C_x+C_total)*vol_cell + (CD8_exh+CD8_pex+Th_exh+T_total)*vol_Tcell)/Ve_T
      + V_T.collagen/rho_collagen
```
No fixed physical volume — V_T grows with cells + collagen. Recruitment/trafficking that
scale with V_T therefore scale with an unbounded volume. (GitHub #229 proposes unifying
V_T and C_max into one tissue-volume budget; flagged in `fibroblast_module_enhanced.m:185–191`.)

### Anchored vs free (the lever audit)
| lever | role | status |
|---|---|---|
| `k_Mac_rec` | TAM recruitment rate | **submodel-anchored** (CSV no-op) |
| `k_Mac_death` | TAM death rate | **submodel-anchored** (CSV no-op) |
| `CCL2_50` | TAM recruitment gate | **submodel-anchored** (CSV no-op) |
| `phi_M2_skew` | M1/M2 recruitment split | free, fixed constant (not in priors CSV) |
| `k_Treg_pro_tumor` | in-tumor Treg renewal | **submodel-anchored** (CSV no-op) |
| `rho_Treg_max` | in-tumor Treg cap | free (SBI-pinned ~ at target) |
| `q_Treg_T_in` | Treg trafficking-in | free, but INERT in sweep |
| `k_Th_to_Treg` | Th->Treg conversion | free, but WEAK (x0.2 -> -17%) |

The takeaway: the rate knobs that set TAM abundance are all anchored, and the Treg
supply knobs are either anchored, inert, or weak. So a free-parameter fix is unlikely;
the realistic options are a structural change (a cap / a bounded recruiting volume) or
an anchor re-examination, decided by the Phase 0 diagnostic.

---

## The scoped sprint

### Phase 0 — Diagnostic (NO model change; traces/decomposition only)
Run on the compiled binary via `scripts/trace_at_posterior_overlay.py` (overlay the
v20/current posterior; sweep with `--sweep-multipliers` for posterior params,
`--sweep-values` for fixed constants). Use the run diagnostics
(`figures/sbi_multi/diagnostics/posterior_predictive.csv`) for authoritative PPC values,
NOT `ppc_wasserstein_diff --record` (see the recording-bug caveat below).

1. **TAM budget.** At diagnosis + gvax_nivo d21, decompose recruitment flux
   (`k_Mac_rec*V_T*CCL2gate*H_vasc`) vs death (`k_Mac_death*Mac`). Confirm there is no
   cap, and attribute the excess: is it `V_T`, CCL2 over-production, or the anchored
   rates? Quantify total TAM vs cancer+immune (the ~9x claim).
2. **Treg budget.** Decompose in-tumor Treg renewal (capped) vs V_T-trafficking vs
   Th->Treg vs LN export, and confirm what holds it above its cap.
3. **Test the V_T hypothesis (the crux).** Is `V_T` itself inflated, and how much of it
   is collagen vs cells? Compare model V_T (mL) to a realistic resected-PDAC tumor
   volume. Sweep the V_T-scaled influx terms (Treg trafficking, TAM recruitment) and
   see whether immune abundance tracks V_T. If immune influx ∝ V_T and V_T is inflated,
   the shared root is found.
4. **Re-check the anchors** (`k_Mac_rec`, `k_Mac_death`, `CCL2_50`, `k_Treg_pro_tumor`)
   for the same provenance / wrong-quantity problems that bit rho_CD8_max (Bernard).
   An anchor measuring the wrong thing is a legitimate data fix, not prior-tuning.

### Phase 1 — Pick the lever from what Phase 0 shows
- **V_T-driven** -> structural fix to how recruitment scales: bound the recruiting
  volume, or add a niche-cap on immune influx mirroring the CD8 Tpex / Th_exh gateway
  pattern (`Teff_module.m`, `Th_module.m`), or pursue the #229 V_T<->C_max unification.
  Highest leverage (hits Treg + M2 + MDSC together).
- **Anchor-wrong** -> re-anchor the specific rate (data move, like the v22 CD8-density
  reconciliation / v19 rho_CD8_max).
- **Neither** -> degeneracy + cohort conflict; report honestly and accept the miss.

### Phase 2 — Toy-model the candidate's steady state BEFORE building
This discipline caught every dead end this session (niche-cap-alone for Th, rho_Th_max
inertness, the f_active/tau-cohort backfires). For a candidate immune cap or
bounded-recruitment form, write the small ODE for the affected pool(s) at the operating
point and confirm it lands near the density targets without collapse or a relocated
knife-edge.

### Phase 3 — Build only if a clean structural fix emerges
MATLAB edit -> SimBiology dim-check via `evolve_to_diagnosis` FIRST (rejects ill-formed
reactions that C++ codegen silently passes) -> `make refresh-cpp` -> `make parity`
(MATLAB<->C++) -> fresh SBI cycle. Per the runbook `notes/workflows/iterative_model_debugging.md`.

---

## Dead ends — do NOT re-explore (all tested this session)
- **TGFb / f_active_TGFb** — wrong lever for composition; lowering TGFb de-exhausts
  effectors and inflates immune numerators -> fractions worse (v18, reverted).
- **Single-cell numerator caps** — rho_CD8_max (v19) and the Th gateway (v20) are DONE.
- **Treg supply rates** — q_Treg_T_in inert, k_Th_to_Treg weak, rho_Treg_max already at
  target (swept this session).
- **tau-cohort** — trades misses (targets >=2sigma 22->26 at tau=0.5); v21, not kept.
- **k_M2_pol / the M1/M2 split** — the error is total TAM abundance, not the split
  (memory `project_macrophage_abundance_arm`).
- **k_Mac_death as a free knob** — submodel-anchored (CSV no-op); also lowers M1 (already
  too low), worsening m1_m2_ratio.

## Constraints the fix must keep satisfied
- **Growth fix (B) HOLDS** — `tumor_fold` (~1.3–1.4 sigma), `tumor_doubling_time`,
  `tumor_no_regression`, the diameter targets. Don't reintroduce the growth/C_max
  inconsistency.
- **v19 / v22 CD8** — `cd8_density_baseline_pooled` (61.8 [32.4,118]); the model was
  pulled to ~88 to satisfy it. Lowering the *suppressive* pools should let cd8_pct
  recover without re-inflating CD8.
- **v20 Th gateway** — the bistable Th collapse must stay fixed (cd4_helper_density,
  treg_fraction_cd4). Note treg_fraction_cd4 (0.44) genuinely conflicts with
  th_exhausted_fraction (0.78) — a real multi-target tension, not all reconcilable.
- Submodel anchors stay data: don't tune `k_Mac_rec`/`k_Mac_death`/`CCL2_50`/
  `k_Treg_pro_tumor` to fit observables; question/replace the anchor or change mechanism.

## Honest caveats
- The realistic outcome distribution: ~50% a V_T/recruitment structural lever exists
  (good — multi-pool win), ~50% it bottoms out in degeneracy + cohort conflict
  (golesworthy-vs-Tang-style ~10x disagreements; treg_fraction-vs-th_exhausted). Phase 0
  is cheap and decides which world we're in, so it's low-regret to run.
- The composition fractions share `nucleated_total` — any change is evaluated on the
  whole cluster, not one target (v22's lesson).

## Tooling caveats (bit us this session)
- **Stale-pool W recording (PR #187 hazard):** a cal-target-only change leaves the pool
  `config_hash` unchanged, so `ppc_wasserstein_diff.py --record` auto-discovery can read
  an OLD posterior_predictive parquet and report a bogus W (it did for the v22 pooled
  target: 8.33 vs the true ~0.3 from diagnostics). Trust
  `figures/sbi_multi/diagnostics/posterior_predictive.csv`, or bump the config_hash for
  cal-target changes / add an explicit-pool flag.
- **Stale `k_C1_growth` submodel cache:** v15-revert residue left untouched this session
  to keep comparisons clean; refresh deliberately (`regen_submodel_priors.py --invalidate
  k_C1_growth`) when convenient.

## References
- Equations: `core/modules/macrophage_module.m` (recruit/death/polarize),
  `core/modules/Treg_module.m`, in-tumor Treg trafficking/renewal, `V_T` rule in
  `core/model_compilation/simbio_init.m:147`, `fibroblast_module_enhanced.m:185–191`
  (V_T<->C_max unification note).
- Diagnosis: `notes/calibration/d21_composition_tension_diagnosis.md` (2026-06-18:
  v18–v22 sections, the over-abundance decomposition, the denominator-coupling proof).
- Wasserstein history: `notes/calibration/wasserstein_history.csv` (v16–v22 columns).
- Growth sprint (DONE, superseded): `notes/HANDOFF_growth_carrying_capacity_redesign.md`
  — its fix (C_cap0 floor + clinical k_C1_growth=0.008 + organoid exclusion) is already
  shipped on this branch; tumor/growth targets now pass.
- GitHub #229: V_T<->C_max volume-budget unification (the structural home for a
  bounded-volume recruitment fix).
- Memory: `project_kvasdecay_and_composition_wall`, `project_macrophage_abundance_arm`,
  `feedback_trace_before_proposing_fix`, `feedback_submodel_targets_are_data`,
  `feedback_simbio_dim_check_first`.

## State of the repo (as of this handoff)
- Branch `feature/tla-compartment`, PR #239 open (not merged), best v20 mean 2.145.
- No SBI in flight. Working tree clean. Growth fix (B) shipped; CD8/Th structural wins
  shipped; CD8-density cohorts reconciled. No model-code change pending for Problem A —
  this note IS the entry point.
