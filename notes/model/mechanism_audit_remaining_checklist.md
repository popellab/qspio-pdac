# Mechanism-audit REMAINING — post-mid-tier worklist

**Created:** 2026-06-05
**Source:** `notes/model/mechanism_audit_reconciliation.md` (everything not yet
resolved by the consensus tier, the mid-tier checklist, or the prior cleanup /
collagen / consensus-hvasc branches).
**Sibling trackers:** `mechanism_audit_mid_tier_checklist.md` (Quad A/B/D — done),
this file (the long tail).
**Triage axes:** **T** = textbook biology · **M** = matters for *our* scenarios
(baseline / GVAX / GVAX+nivo, stroma-dominant TME). Same convention as the mid-tier
tracker. Most "value too high/low" items are false positives — apply the 3-gate
checklist in the reconciliation doc (`submodel-anchored? → right quantity? → only
then lit-anchor, never observable-fit`) before touching any value.

---

## Already resolved (do NOT re-work)

- **Consensus tier** (`feature/consensus-hvasc-symmetry`, `feature/audit-cleanup`):
  H_vasc symmetry; GVAX→`H_P1` (#2); monocyte→M2 split at entry (#3); CD4-help/CD40L
  licensing of cDC1 (#7); antigen-release-vs-killing assembly order (#6); ArgI Th→Treg
  additive (#4 real bug); IL-10 Treg→CD8 gate kept multiplicative (#5 false positive);
  V8 TGFβ baseline split into source+sink.
- **Dead code:** `hypoxia_module` + `metabolism_module` deleted (V1); 6 dead params
  removed (`K_T_C`, `k_Th_act`, `k_CD8_act`, `k_C_CD8`, `N_aT0`, `H_IL10_M2`) + `H_mAPC`;
  CCL2 annotation corrected.
- **Dim-check (action item 2):** all "unit/volume omitted" findings refuted (V3 GM-CSF,
  m2-A-CYT-02, m2-A-CCL5-01) — SimBiology does unit conversion at build time; `make parity`
  is the end-to-end proof. Remaining cytokine issues are *value* (k_IFNg_Tsec, §G) or
  *structural* (V8, done), not units.
- **Collagen cluster (`feature/collagen-cluster`):** V2 refuted (maximal-vs-basal),
  V10 `f_col_basal` shadowed/Illsley-anchored, m2-A-FIB-02 logistic damper kept
  (= mid-tier #11), V9 deferred (below).
- **V12 clonal-burst double-count** removed (`n_T_expansion_burst`, commit `a210711`).
- **Mid tier #1–#20** (this branch) — Quad A/B/D; #5/#16 deferred (§A).

---

## Staleness & relevance audit (2026-06-05)

The audit findings are dated 2026-06-03; the consensus, collagen, and this mid-tier
branch have changed code since, so some findings have drifted. A verification pass
(targeted greps against current source) found:

- **STALE — already gone:** `H_PD1_APC` computed-but-unused (x1-DC-B01) no longer
  exists in `core/modules/` (removed). Dropped from §E.
- **STALE framing — reaction exists, just unassembled:** anti-CTLA4 Treg ADCC
  (§C) — `Treg_ADCC_module.m` *has* the depletion reaction `k_CTLA4_ADCC·V_T.Treg·H_Treg_T`;
  it's simply not assembled in `immune_oncology_model_PDAC.m` (no anti-CTLA4 scenario),
  same disposition as nabpaclitaxel/`TGFb_50_chemores`. Effort = assemble + add scenario,
  not "write the reaction." Reframed in §C.
- **PARTLY STALE:** Treg IL-2 dependence (cA-R1, §D) — Treg IL-2 *consumption* IS modeled
  (`w_IL2_Treg·k_IL2_cons·V_LN.Treg·V_LN.IL2/(IL2_50_Treg+V_LN.IL2)`, `cytokine_tcell_module.m:208`);
  only IL-2-*dependent Treg fitness* (survival/proliferation) is missing. Narrowed in §D.
- **BY-DESIGN (low priority):** M2→M1 unsaturated-linear `k_IFNg_response` (cC-A7, §E) —
  the `max(0, 1-k_IFNg_response·IFNg)` clamp + spatial-coverage rationale are present and
  documented (`macrophage_module.m:249-259`); the linear form deliberately replaced the
  `IFNg_50` Hill. Effectively addressed; left as a watch-item, not an action.
- **CONFIRMED OPEN:** efferocytosis / M2 apoptotic-cell clearance (x2-B-EFFER-01) is
  genuinely absent (no `effero`/apoptotic-clearance reaction anywhere).

**Relevance ratings (for current baseline / GVAX / GVAX+nivo scenarios), per section:**
§A growth-core = **High** (drives tumor_fold + every density denominator; gated on #229).
§B = **High** (V7 MDSC) / Med (V11). §C = **Low now** (all need absent therapies/horizons).
§D = **Med-High** for NK→cDC1 (PDAC cDC1 paucity) + crowding/hypoxia death (T2, load-bearing);
**Low-Med** for the rest (add when a scenario constrains them). §E/§F = mostly **Low**
(hygiene/singletons), except m1-A11 catalytic transfer (**Med**, elevated by #15) and
x2-DC-02 APC_total_T pollution (**Med**, touches the cDC-subtype machinery). §G = **Med**
(k_IFNg_Tsec gates the IFN-γ niche branch).

---

## A. Growth-core cluster — RE-ADJUDICATED 2026-06-06 (post-C_cap0 / post-absorbing-floor): substantially closed; only #229 + the C_cap0 anchor remain, both correctly deferred

**State change since this section was written (2026-06-05):** the original §A framing
predates the landed work. PR #221 (C_cap0 floor + `k_C1_growth=0.008` + organoid
exclusion) and `dc369de` (absorbing eradication floor) already shipped the bulk of this
cluster. Re-traced against `figures/sbi_multi` (posterior cloud, n=26 valid) at both
operating points — C_max decomposition `C_max = (C_cap0 + V_T.K + k_stroma_support·ΣCAF)·barrier`:

| | baseline (t=1) | gvax_nivo (d21) |
|---|---|---|
| C_max median | 2.63e9 | 2.82e9 |
| C_total median | 2.81e8 | 3.63e8 |
| **headroom C_max/C_total** | **9.4×** | **7.8×** |
| C_cap0 share of pre-barrier sum | **~60%** | **~55%** |
| p95 C_total vs p05 C_max | 1.21e9 < 1.72e9 | 1.57e9 < 1.78e9 |

- [x] **#5 self-referential / tumor-slaved `C_max`** — cA-F1/K2, cC-A1. **RESOLVED by
  C_cap0 (no change).** The C-independent floor `C_cap0=1.7e9` is now the *dominant* C_max
  term (~60% baseline / ~55% treatment), so C_max no longer tracks ∝`C_total`. Headroom
  is 7.8–9.4× across operating points (vs the pre-C_cap0 pinned ~1.9–2.5× the Q1 diagnostic
  measured). The "near-fixed CAF:cancer ratio" concern is structurally broken. `stromal_fraction`
  reach_rate ~0.78 (non-binding) confirms the residual ∝C stromal term isn't pinning anything.
- [x] **#16 Gompertz `max(·,1)` clamp** — cA-T1/K3 et al. **INERT (no change).** The clamp
  floors `log(C_max/(C_total+cell))` at 0 only when `C_total ≥ C_max`; across the whole
  cloud `C_total ≪ C_max` (p95 C_total < p05 C_max in *both* scenarios), so the clamp never
  engages. And treatment-induced `tumor_fold` shrinkage is carried by the kill/death
  reactions, not the growth term — the clamp cannot block regression it was feared to.
- [x] **V6 0.01-cell regrowth + V13 ungated-floor regrowth hazard** — **RESOLVED** by the
  absorbing eradication event (`cancer_module.m:124`, `V_T.C < 0.5·cell → 0`, commit `dc369de`).
  `V_T.C=0` is an ODE invariant (every cancer term carries a leading `V_T.C`), so no
  carrying-capacity gating is needed — zero headroom is irrelevant at zero cells. Inert on all
  current (non-sterilizing) scenarios.
- [~] **V13 residual — anchor `C_cap0=1.7e9`** (value-only; `derivedFrom={}` placeholder).
  **Honesty Note fixed 2026-06-06** — the propagated `.Notes` field now flags it as an UN-ANCHORED
  fitted `tumor_fold` handle (the big comment block already said so; the one-line `.Notes` did not).
  Remaining decision: extract the queued `C_cap0` row in `reconciliation_targets.csv` (max cancer-cell
  count from PDAC microanatomy) vs leave documented-as-handle. **CAVEAT in that row:** the #229
  unification would *derive* `C_cap0 = baseline parenchymal volume / vol_cell` and dissolve this
  target — so a cell-count literature anchor may be throwaway. Pending user call (extract vs document).
- [x] **V9 `V_T` packing `(1-φ_collagen)` factor** — **stale comment FIXED 2026-06-06**
  (`fibroblast_module_enhanced.m` ~L804: the "Option A" block described a packing factor the
  bare-additive rule never applies; rewritten to match reality + the accurate ~L177 comment).
  Installing the factor itself stays **deferred to #229** (circular-dependency/runaway hazard;
  `stromal_fraction` non-binding at reach 0.78).

**Net: the only open §A work is (1) the C_cap0 value-anchor extraction and (2) the #229
V_T↔C_max unification — and #229's own promotion trigger ("`stromal_fraction` binding OR
C_cap0 anchoring stalls") is NOT met (stromal_fraction reach 0.78). Both correctly stay
deferred; no structural edit is justified right now.**

## B. Deferred behaviour-change consensus residuals (own traced branch)

- [x] ~~**V7 MDSC string-rewrite no-op** — replace the substring insertion with a named
  intermediate (`R_CD8_kill_C1`) referenced by reaction + Rule 5 + antigen source.
  Behaviour change; needs its own branch + trace.~~ **VERIFIED RESOLVED 2026-06-05 — the
  behaviour bug is already fixed (commit `dc369de`); the §B framing was stale.** Confirmed
  end-to-end in the assembled C++ (`cpp/qsp/ode`): `k_C_Tcell_eff` carries `(1-H_MDSC)` exactly
  ONCE, alongside `(1-H_PD1_C1)` and the TGFb factor; the killing reaction is just
  `k_C_Tcell_eff*V_T.C1` (no leftover `*(1-H_MDSC)` append → no double-count); and because
  R_Tcell + antigen-release both reference `k_C_Tcell_eff`, all three (killing flux, R_Tcell,
  antigen release) are now suppressed consistently by exactly one factor. So the no-op /
  over-count is gone — nothing to trace. The ONLY residual is cleanliness: the injection is
  still a brittle `insertAfter` on the `(1-H_PD1_C1)` substring (the `model_rules(5)` magic-index
  pattern). That hardening (named intermediate / by-name lookup, covering rules 1–5 not just
  MDSC) is already tracked as **GitHub #231** — deliberately NOT done in isolation here to avoid
  colliding with that refactor's scope. See `MDSC_module.m:215-233`.
- [x] **V11 `K_apCAF_Treg`** value correction — **3-GATE RUN 2026-06-06, NO CHANGE.**
  Gate 1 (submodel-anchored?): no dedicated submodel target (the `k_apCAF_prolif_PDAC_deriv001`
  target is a *different* param, apCAF proliferation); but `K_apCAF_Treg` IS SBI-varied, sitting
  at its `pdac_priors.csv` prior median (`mu=ln(1e8)`). Gate 2/3 (right quantity / lit-anchor):
  the apCAF→Treg induction mechanism is data-thin / contested (Elyada 2019 vs Huang 2022, see §E
  cA-F5), so there is **no clean literature anchor** to re-anchor to; the value (1e8 = top of the
  ~1e7–1e8 substantial-CAF-fraction range) is already honestly labelled `derivedFrom={'estimated'}`
  and the stale "raised to 1e7" note was already corrected. Nothing to fix without observable-fit
  (forbidden). Closes V11.

## C. Quad C — textbook biology, low current-scenario relevance

Deferred by the same bar as mid-tier #8 (real but premature on current observables;
build when a motivating scenario/observable exists).

- [ ] **LOX cross-linking absent from stiffness law** — cA-F4, m2-B-CAF-01 (2-pass).
  Stiffness keys off collagen *amount* only; no cross-link/mature-collagen state, so
  LOX-targeting antifibrotics can't act. Build trigger: a LOX-inhibitor scenario.
- [ ] **anti-CTLA4 Treg ADCC** — m1-B1 et al. *(audit framing "no depletion reaction" is
  STALE):* `Treg_ADCC_module.m` already contains the depletion reaction
  `k_CTLA4_ADCC·V_T.Treg·H_Treg_T`; it's just **not assembled** in
  `immune_oncology_model_PDAC.m` (no anti-CTLA4 scenario). Build trigger: assemble the
  module + add an anti-CTLA4 (e.g. ipilimumab) scenario — the reaction is already written.
- [ ] **No memory T-cell compartment** — cC-B1, m2-B-CD8-01. Build trigger: long-horizon
  recurrence / re-challenge readouts.
- [ ] **NK recruitment from `null`, ignores peripheral pool** — m2-A-NK-01, x1-DEAD-03.

## D. Backlog — missing biological richness (action item 4)

Mostly "add a mechanism." Each adds parameters → weigh against the degeneracy bottleneck;
prefer adding only when a scenario/observable constrains it (same logic as mid-tier #8/#15).

- [ ] **NK→cDC1 / XCL1 recruitment axis** — cA-D2 (High; PDAC cDC1 paucity is real and
  therapy-relevant). Highest-value backlog item.
- [ ] **HA / IFP delivery axis** — cA-F3, m1-B6, x1-CAF-B01 (= mid-tier #8). Designed shape
  + build trigger recorded in the mid-tier tracker.
- [ ] **crowding/hypoxia/nutrient-scaled cancer death** — cA-T2. Load-bearing now: V1
  confirmed there is NO stress-scaled tumor death anywhere in the assembled model
  (constant `k_d` only; no necrotic-core mechanism).
- [ ] **CTLA-4 trans-endocytosis of DC costimulation** — cA-R4, m1-B5, m2-B-TREG-01.
- [ ] **Treg IL-2 *fitness* dependence** — cA-R1 *(PARTLY STALE):* Treg IL-2 *consumption*
  IS modeled (`w_IL2_Treg·k_IL2_cons·V_LN.Treg·V_LN.IL2/(IL2_50_Treg+V_LN.IL2)`,
  `cytokine_tcell_module.m:208`). Missing piece is IL-2-*dependent Treg survival/proliferation*
  (Tregs are IL-2-addicted) — Treg fitness here has no IL-2 term.
- [ ] **latent-TGFβ activation loop** — cA-F2 (αvβ6/integrin activation of latent TGFβ).
- [ ] **Th subsets (Th1/Th2/Th17)** — cA-H1, m1-B3 (2-pass). Single aggregate Th.
- [ ] **immunoediting / MHC-I escape** — cA-T3 (disabled).
- [ ] **IL-12 autocrine maturation loops** — cA-D1/M4.
- [ ] **IFN-γ→myCAF→iCAF Poisson-niche reprogramming** — branch `feature/subtype-stroma-ifng`
  (tip `ea8c272`), issue #223. Therapy-responsive stromal lever; currently INERT — gated on
  the `k_IFNg_Tsec` re-anchor (§G) and the `IFNg_50` vs `k_IFNg_response` reconciliation.

## E. Singletons — 1-pass, verified / high-value (1 pass each unless noted)

- [x] ~~**aggregate `APC_total_T` lets cDC2 uptake pollute cDC1's `H_P1`** — x2-DC-02.~~
  **ADJUDICATED 2026-06-05 — NO CHANGE (representative-APC framework convention, sibling of
  mid-tier #19).** Traced the antigen chain: the only place `APC_total_T = cDC1+cDC2` appears is
  the free-antigen SINK `V_T.P→null` at `k_up·APC_total_T·V_T.P·V_T` (`antigen_module.m:116`) —
  this is conservation-correct: both subtypes phagocytose tumor antigen and deplete the free
  pool (real inter-DC competition). The endosomal SOURCE that actually loads presentation,
  `null→V_e.P` at `k_up·cell·V_T.P·V_e` (`:119`), uses the constant `cell` (a single
  *representative* APC endosome), NOT `APC_total_T`. So cDC2 is never *credited* with MHC-I
  cross-presentation; it only competes for free antigen. Both `H_P1` (MHC-I → CD8 priming, via
  the KPR chain on `A_s.Mp`) and `H_P1_II` (MHC-II → CD4 priming, `V_e.P1` direct,
  `Th_module.m:93`) read from this one shared representative pool — the framework's
  representative-APC abstraction (same disposition as #19's representative synapse). Per-subtype
  endosomal pools (`V_e_cDC1`/`V_e_cDC2` + separate KPR chains) would be a major structural
  change unconstrained by baseline/GVAX/GVAX+nivo. The `:117` Note ("all DC subtypes (cDC1+cDC2)")
  is already accurate. Not "pollution" — competition + a representative endosome.
- [ ] **all-TIL-CD8 counted as tumor-reactive → kill inflation** — x2-CD8-01.
- [ ] **efferocytosis / M2 clearance of apoptotic cells absent** — x2-B-EFFER-01 (distinct
  from the resolved monocyte→M2 entry split).
- [ ] **Cy depletes only tumor Tregs** (not LN/systemic) — x2-B-CY-01.
- [x] ~~**IL-6 EC50 note ≠ value** — x2-A-IL6NOTE-01 + x1-OBS-02 `IL6_50_MDSC` (2-pass).~~
  **RESOLVED 2026-06-05 — doc fix (stale note).** `IL6_50_MDSC.Value = 0.015` but the Note
  claimed "raised from 0.02 to 0.06 to avoid saturation" — never matched. All three IL6_50
  members (MDSC/M2/iCAF) sit at the same 0.015 CSV value because each is a *placeholder
  shadowed by its submodel target* (`IL6_50_{MDSC,M2,iCAF}_PDAC_deriv001.yaml`); the iCAF note
  already says "median kept at 0.015 placeholder." So the realized EC50s come from the
  submodel posteriors, not the CSV — the stale "0.06 / most-sensitive" narrative was superseded.
  Rewrote the MDSC Note to state the placeholder-shadowed-by-submodel reality and drop the
  stale narrative (`parameters_PDAC.m:2672`). Not a value bug; no decision needed.
- [x] ~~**`H_PD1_APC` computed but unused** — x1-DC-B01~~ **STALE — already removed** (no
  longer in `core/modules/`; verified 2026-06-05). No action.
- [ ] **aTreg→Treg homeostatic not clonal** — cA-R2, m2-A-TREG-01 (`N_aT0` already removed
  as dead; the homeostatic-vs-clonal modeling point may remain).
- [ ] **in-tumor CD8 logistic ungated by antigen/PD-1** — cA-C2 (flagged "defensible at anchor").
- [ ] **antigen-clearance funnel → exhausted pool (wrong fate)** — cA-C1/H4, cC-A2.
- [ ] **help-pool = Treg-precursor coupling** (cA-H2); **Th cap ∝ CD8** (cA-H3); **± stroma-sign
  identifiability hazard** (cA-K1, growth core sign-correct but fragile to identify).
- [ ] **GVAX injection-site recruitment saturation `K/(K+APC+mAPC)` never reaches zero / no
  hard cap above capacity** — m2-A-GVAX-03.
- [ ] **no CCR7/CCL19-21 lymphatic-migration biology** (tumor→LN egress is bare first-order
  `k_APC_mig`) — m2-B-DC-01.
- [~] **M2→M1 repolarization uses unsaturated linear `k_IFNg_response×IFNg`** — cC-A7
  *(BY-DESIGN, low priority):* the `max(0, 1-k_IFNg_response·IFNg)` clamp + spatial-coverage
  rationale are present and documented (`macrophage_module.m:249-259`); the linear form
  deliberately replaced the `IFNg_50` Hill. Watch-item only; relates to §G `IFNg_50`
  reconciliation.
- [x] ~~**Treg IL-10 cites an unverifiable 2025 paper as a quantitative anchor** — m2-A-MAC-02.~~
  **RESOLVED 2026-06-05 — citation IS verifiable; honesty fix to `derivedFrom`.** Verified the
  DOI via CrossRef: `10.3389/fimmu.2025.1582305` resolves to a real paper (Pan/Li/Qiao et al.,
  *Front Immunol* 2025, "Immunosuppressive TME in pancreatic cancer") — NOT fabricated. But it
  is a **review**, so it carries no per-cell secretion rate; `k_IL10_sec_Treg = 1.5e-12` is an
  estimate. The Note already said "Initial estimate, SBI-calibrated"; the only false implication
  was `derivedFrom = {'Pan 2025'}` (implies the rate was *derived* from it). Set `derivedFrom = {}`
  and reworded the Note to scope Pan 2025 to qualitative-mechanism support only
  (`parameters_PDAC.m:1662`). No value change.
- [ ] **apCAF→Treg tolerogenic node mechanistically contested / data-thin** — cA-F5
  (Elyada 2019 vs Huang 2022).

## F. Lower-tier cross-check adds (single-pass, completeness)

- [x] ~~**catalytic / unconserved GVAX antigen transfer; mcDC2 not consumed → unbounded cDC1
  maturation** — m1-A11.~~ **ADJUDICATED 2026-06-05 — NO CHANGE.** Three sub-claims, all
  dissolve: (1) *"unconserved antigen transfer"* is a mischaracterization — no antigen species
  appears in the reaction (`V_LN.cDC1→V_LN.mcDC1` at `k_cDC1_Ag_transfer·cDC1·mcDC2`); it is a
  pure count-gated maturation, so there is nothing to conserve. Antigen accounting lives
  separately in the `V_e.P1`→`H_P1` chain. (2) *"mcDC2 not consumed (catalytic)"* is correct
  biology — a migratory antigen-loaded DC cross-dresses/licenses many resident cDC1 without
  being destroyed; the donor isn't consumed by handoff. (3) *"unbounded"* is theoretical only:
  `V_LN.cDC1` IS the consumed substrate and is replenished solely by its homeostatic source
  (APC_module #10), and at the calibrated scale the effective first-order rate
  `k_cDC1_Ag_transfer·mcDC2 = 1e-7·mcDC2 ≈ 1e-3..1e-1/day` (LN mcDC2 ≲ 1e6) sits well below
  cDC1 turnover — no runaway. The one real abstraction (rate keys off mcDC2 *count*, not
  antigen *load*) is acceptable: the load dependence enters downstream at the `H_P1`-gated CD8
  priming step (`Teff_module.m:201`), so maturation-count and priming-efficacy are factored
  cleanly. Note: the route fires at baseline too (tumor-derived mcDC2), not GVAX-only — a
  general mcDC2→cDC1 cross-licensing, which is fine. Adjudication recorded in the reaction Note
  (`gvax_module.m:379`). No submodel target needed; `k_cDC1_Ag_transfer` stays SBI-varied.
- [ ] **antigen *release* multiplied by `n_clones`** — m1-A4 (possibly compensated by the TCR
  module's clone division; never adjudicated).
- [x] **`H_APC_Treg` saturated by construction at default counts** — m1-A20 (sibling of V4).
  **RESOLVED 2026-06-05 — ACCEPTED as-is, biology documented in code** (`APC_module.m` H_APC_Treg
  rule + `Th_module.m` header). User decision: leave the dynamics, document the biology. The
  saturating Treg form is the faithful one; the mass-action CD8/Th forms are the (immaterial-now)
  deviation. Revisit only if a scenario drives large cDC2 swings.
  **TRACED 2026-06-05 (submodel-median overlay, diagnosis state) — CONFIRMED LIVE; needs a
  modeling DECISION (co-work, not a solo fix).** At diagnosis: `V_LN.mcDC2 = 6.7e4`,
  `V_LN.nCD4 = 90`, so the numerator `n_sites_APC·mcDC2 = 6.7e5` overwhelms the CD4 denom term
  `nCD4·n_CD4_clones = 3.2e3` by ~210× → **H_APC_Treg = 0.995** (pinned). Decisive structural
  point: the Treg activation rate is `(1-f_nTreg)·k_Treg_act·H_APC_Treg·H_P1·V_LN.nCD4`
  (`Treg_module.m:164-174`) — **mcDC2 enters Treg priming ONLY through this saturated Hill**, so
  Treg priming is effectively insensitive to cDC2 abundance AND to naive-CD4 competition.
  Contrast Th priming `k_T_act·V_LN.mcDC2·H_P1_II·nCD4` (`Th_module.m:99`), where mcDC2 enters
  *linearly*. So the two CD4-fate branches use structurally different priming kinetics. This is
  relevant to GVAX (GM-CSF-matured APCs route to `V_LN.mcDC2`): expanding cDC2 raises Th help
  but NOT Treg priming. That may be desirable (vaccine favors effectors over Tregs) or an
  artifact of the saturation. Unlike V4 there is no EC50 to re-center — the levers are
  `n_sites_APC` (=10) or restructuring to Th's linear-mcDC2 form. **DECISION for the user:** is
  Treg priming intended to be APC-saturated (defensible: DC-flush LN, naive-CD4-limited) or
  should it scale with cDC2 like Th (consistency)? Don't fix solo.

  **GVAX trace + literature follow-up (2026-06-05):** ran the GVAX scenario (21 d) at the
  submodel overlay to settle whether the mass-action effector form self-limits.
  - *Trace refutes the pool-depletion hypothesis:* under GVAX, `V_LN.mcDC2` rises only 1.68×
    (6.7e4→1.13e5) but `V_LN.nCD4` stays FLAT (0.97×, ~88) — the naive pool is buffered by
    influx, NOT drawn down. So the mass-action Th/CD8 form has NO emergent ceiling; it is
    genuinely unbounded in mcDC2. (`V_LN.nCD8` also flat, 1.01×.)
  - *But the asymmetry is immaterial in current scenarios:* the GVAX helper burst (`V_T.Th` 60×,
    `aTh` priming flux ~250×) is driven by ANTIGEN presentation (`H_P1_II`, from the consensus-#2
    GVAX→`V_e.P1` fix), not by the 1.68× mcDC2 rise. The Th-vs-Treg mcDC2-form difference
    contributes only a ~1.7× wrinkle, swamped by the antigen lever. (`V_T.Treg` falls 0.07×.)
  - *Literature says the saturating form is the faithful one:* priming commitment has a threshold
    and saturates with pMHC-per-DC and DC density per LN (Henrickson 2008, Nat Immunol, PMID
    18223650; Mempel/Henrickson/von Andrian 2004, PMID 14712275). Tumor-specific naive T cells
    are RARE (20–200 cells/mouse per epitope, Moon/Jenkins 2007, PMID 17707129), so the
    tumor-draining LN sits in the DC-abundant / naive-T-limited regime where priming SHOULD
    saturate in DC count — i.e. the Treg branch is biologically faithful and the mass-action
    CD8/Th branches are the deviation (Miller-2004 scanning supports mass-action only in the
    rare-cognate-DC regime, not the DC-flush tumor LN). Treg split is otherwise sound: `f_nTreg`
    (antigen-independent) ≈ thymic tTreg (homeostatic, correctly DC-insensitive); `(1-f_nTreg)`
    (H_P1-gated) ≈ peripheral pTreg (DC+antigen-induced, PMC3689032).
  - *Net:* harmonize TOWARD saturation (restore the competition Hill on CD8/Th — what the
    pre-refactor model had as `H_APC_Th`/`H_mAPC`), not away from it. But it's LOW priority:
    immaterial in baseline/GVAX/GVAX+nivo (antigen lever dominates, mcDC2 barely swings), and
    restoring effector Hills needs core-machinery edits + recalibration. Lowest-risk move =
    document the biology and leave the dynamics; revisit if a scenario drives large cDC2 swings.
  - **FINAL DECISION 2026-06-06 — ACCEPT (closes the "needs decision" flag above).** Leave the
    saturating-Treg / mass-action-effector asymmetry as-is; harmonization toward saturation stays
    deferred (low priority). Reinforced by this session's posterior-cloud trace: mcDC2 barely swings
    and the immune counts are unconstrained, so the asymmetry is immaterial in current scenarios.
    Revisit only if a scenario drives large cDC2 swings AND the immune composition is pinned.
- [x] ~~**NK killing `×(1+H_IL12_NK)` with no Emax ceiling** — m2-A-NK-02.~~ **REFUTED
  2026-06-05 — NO CHANGE.** The factor is bounded: `H_IL12_NK = V_T.IL12/(IL12_50_NK + V_T.IL12)`
  is Michaelis-Menten saturating at 1 (`NK_module.m:74`), so `(1+H_IL12_NK) ∈ [1, 2]` — a hard
  2× IL-12 ceiling, not unbounded. Same bounded factor in all four uses (IFNγ sec :111, XCL1
  sec :141, killing :168/:173). The audit's "no Emax ceiling" is factually wrong.
- [x] ~~**iCAF IL-6 feedback uses IL-6 as its own driver / LIF-proxy collapse** — m2-A-FIB-04.~~
  **TRACED 2026-06-05 (submodel overlay + autocrine-gain sweep) — NO INSTABILITY, no change.**
  Swept the autocrine gain `k_IL6_sec_iCAF` ×0.1→×5 (50× range): `V_T.IL6` moves smoothly
  0.049→0.65 nM, `H_IL6_iCAF` 0.84→0.99 (saturating), but `V_T.iCAF` barely moves (1.92e8→1.96e8,
  ~2%) and `V_T.myCAF` is flat. So the loop is **monostable and heavily buffered** — no runaway
  (the Hill saturates, capping gain), no bistable cliff (smooth monotone). iCAF abundance is set
  by carrying capacity / cancer-paracrine, not the autocrine IL-6 gain at the operating point;
  the loop only sets the IL-6 *level*. The model evolving cleanly to diagnosis (parity 5/5)
  already implied a stable attractor; the sweep confirms it. The saturation (H=0.94) does mean
  iCAF resists *moderate* IL-6/LIF reduction — a watch-item for a future anti-IL6/anti-LIF
  scenario, not a current bug. LIF-proxy abstraction already documented in the `IL6_50_iCAF` Note.
- [x] ~~**CXCL12 source attribution contradicts species notes** — m2-A-ECM-01.~~ **RESOLVED
  2026-06-05 — doc fix; code was right.** The reaction secretes CXCL12 from iCAF
  (`k_CXCL12_sec_iCAF·V_T.iCAF`, `:668`) + cancer cells (`:673`); the param name, species Note,
  and Elyada/Ogawa cites all say iCAF. Literature confirms iCAFs (αSMA-negative, IL6/CXCL12-rich,
  NFκB-driven) are the primary PDAC CXCL12 source driving CXCR4 T-cell exclusion — so the *code
  is correct*. Only the module header (lines 5-6, 39) and **CLAUDE.md** wrongly listed CXCL12
  under myCAF. Fixed the header + iCAF/myCAF species Notes + CLAUDE.md to attribute CXCL12 to
  iCAF.
- [ ] **signal-2/costim not required for activation; no anergy branch** — cA-D3.
- [ ] **five additive exhaustion routes** — cA-C3 (*contested*: cB and cC both cleared the
  partition; low priority).
- [x] **comments/citations overstate quantitative support** (umbrella sweep) — m2-A-OBS-01.
  **SWEPT 2026-06-06.** `IL6_50_MDSC`/`_M2`/`_iCAF`: already honest (submodel-anchored;
  IL6_50_MDSC note fixed in the §E pass). `K_apCAF_Treg`: already honest (`'estimated'`, stale
  note corrected — see V11 above). **`f_col_basal`: REAL overstatement, FIXED** — its `.Notes`
  stated a bare uncited "Range 0.4-0.65" while the value (0.15) is shadowed to the submodel
  posterior (~0.25) via Illsley 2000 + Shek 2002; rewrote the Note to cite the anchor and
  reconcile value/posterior/lit-range (`parameters_PDAC.m`). Annotation-only (no value change).
- [x] ~~**IL-12 source comment "mAPC secretion" omits cDC2 / uses only `mcDC1`** — m2-A-MAC-01.~~
  **RESOLVED 2026-06-05 — doc fix; mcDC1-only is correct.** Using `V_T.mcDC1` is right biology:
  cDC1 is the IL-12p70-producing DC subtype, cDC2 do not make IL-12 (and M1 macrophages are a
  separate IL-12 source via `k_IL12_Msec·Mac_M1`, `macrophage_module.m:178`). The reaction Note
  (`:175`) already said "mature cDC1"; only the *param* Note (`:43`) carried the stale "by mAPC"
  wording. Fixed it.

## G. Value re-anchors (decoupled from the dim-check, own traces)

- [!] **`k_IFNg_Tsec` (#223)** — ORIGINAL framing: `2e-13 nmol/cell/day ≈ 120 molecules/cell/day`,
  ~10³–10⁵× below single-cell secretion → "needs a value re-anchor."
  **TRACED 2026-06-05 — the re-anchor is MOOT; the real issue is a structurally inert IFN-γ axis
  (bigger than the audit flag). User decision needed (genuine co-work).**
  **⚠ CORRECTED 2026-06-06 — the "structurally inert / NK owns 100% / 1000× below EC50" magnitudes
  below were a `trace_at_submodel_medians.py` ARTIFACT (deprecated single-point overlay landing in
  a pathological corner: CD8=301, NK=2.84e6, Treg=1.75e8, Treg:CD8≈580,000:1).** Re-traced against
  the POSTERIOR CLOUD (`trace_at_posterior_overlay.py --run figures/sbi_multi`, n=14–15):
  - *Baseline cloud medians:* CD8 1.06e5, Th 46, Treg 1.48e7, NK 8.6e5 (NK:CD8 ≈ 8:1, NOT 10,000:1),
    IFNg 9.4e-5 nM ≈ 0.094 pM (p95 7.1e-3 nM ≈ 7 pM — DOES reach the EC50 range in the tail). NK ≈ 70%
    of the IFNg source, CD8 ≈ 23%, Th ≈ negligible — NOT 100%/0.07%.
  - *gvax_nivo d21 cloud medians:* CD8 2.38e5 (2.2×), Th 6.77e3 (148× — but trivial absolute base),
    Treg 7.17e6 (0.5×), NK 1.2e6 (1.4×), **IFNg 8.1e-5 nM (0.86× — FLAT).**
  - *Net (the durable, cloud-confirmed finding):* the IFNg axis is **weakly engaged + treatment-flat**,
    NOT "structurally inert." It's flat under therapy because the DOMINANT source (NK, ~70%) is a
    priming-independent constant pump that barely expands, while the T-cell sources rise on too small
    an absolute base (Th 6,770 cells even after 148×). So the §G *direction* (NK-dominated, treatment-
    flat) holds; the *magnitudes* (100%, 1000× below, axis-can't-fire) were the overlay. The
    `k_IFNg_response` / EC50 / Poisson-niche "engagement gap" framing is therefore overstated — the
    real lever is making the T-cell sources DOMINATE the flat NK source (or pinning NK with data).
  - *Cal-target gap (2026-06-06):* baseline has CD8/CD4/Treg/TAM/MDSC/cDC1/cDC2 density targets + a
    CD8:Treg ratio target — but **NO NK density target.** NK abundance is entirely unconstrained.
    `k_NK_rec` note already carries the anchor (NK ~5–15 cells/mm² vs M2 ~120) → ready to extract.
  - *NK constant-pump verdict:* in the cloud, NK ≈ 1.7–2.7% of M2 — biologically appropriate for
    NK-poor PDAC (if anything slightly LOW vs the 4–12% the note implies), so the constant-pump FORM
    and `k_NK_rec=4.5e4` magnitude are defensible relative to macrophages. NK is NOT over-recruited;
    its priming-INDEPENDENCE is just why it dominates IFNg whenever CD8 collapses. Fix = add the NK
    density target (pin it) rather than change the pump.
  See [[feedback_submodel_overlay_pathological_corner]]. The "Sweeps settle the source" /
  "Consequence — axis cannot fire" bullets below are OVERLAY-DERIVED — read them through this lens.
  - *Gate 1 (submodel-anchored):* `k_IFNg_Tsec` is anchored to the Biller-2001 submodel target
    (realized exp(mu) = 1.52e-12 ≈ 915 molecules/cell/day, ~8× the .m default). Editing the CSV
    is a no-op.
  - *Gate 2 (right quantity):* the model rate is a POPULATION-AVERAGE per-(all-CD8) secretion
    (`k_IFNg_Tsec·V_T.CD8`), anchored to Biller's bulk 24-h supernatant ÷ cell count — also a
    population average. The audit compared it to PEAK single-cell secretion (wrong comparator;
    single-cell platforms see IFN-γ in only ~17% of *activated* cells, iSECRETE PMC11516109).
  - *Sweeps settle the source:* `V_T.IFNg ∝ k_IFNg_NK_sec` (×0.01/×1/×100 → 4.7e-5/4.4e-3/0.45 pM,
    linear) — **tumor IFN-γ is ~entirely NK-derived.** `k_IFNg_Tsec ×100 → +7%`; `k_IFNg_Thsec
    ×100 → +0%` (inert). NK is ~constant (~2.9e6) and does NOT rise under treatment, so
    `V_T.IFNg` stays pinned ~0.004 pM at baseline AND under GVAX+nivo (Th rose 60×, CD8 climbed).
  - *Consequence — the IFN-γ→M1 axis cannot fire:* the M2→M1 coverage term
    `max(0, 1-k_IFNg_response·IFNg)` is engaged <0.1% in every scenario (needs IFN-γ ~5 pM at
    `k_IFNg_response=0.2/pM`; tumor IFN-γ is ~0.004 pM, ~1000× below, and ~0.45 pM even at NK×100).
    Treatment-induced M1/M2 repolarization (0.026→0.035) is carried entirely by IL-12. The
    canonical "activated T cells → IFN-γ → repolarize TAMs to M1" mechanism is structurally inert.
  - *`k_IFNg_Thsec` "export bug" — RETRACTED 2026-06-05, it is NOT a bug (caught by user one-cell
    sanity check).* `param_all.xml` stores `40.1476` but with units **`1/day`** (molecule-equivalent),
    NOT nmol/cell/day. The C++ codegen applies the matching unit-conversion constant
    (`ODE_system.cpp:539`: `×1.15740740740741e-05` = day→s), giving internal value **4.6467e-4** —
    *identical* to what the intended `6.67e-14 nmol/cell/day` gives under its own constant
    (`×6.97e9`, line 537). The two constants differ by exactly Avogadro/1e9 = 6.022e14, which cancels
    the 6.022e14 in the stored value. Net: the simulator uses the correct rate; the per-cell ratio
    `k_IFNg_Tsec_internal/k_IFNg_Thsec_internal = 3.0` exactly (= `r_IFNg`). MATLAB and C++ both
    correct → parity passes because both are RIGHT, not both wrong. SimBiology just chose a confusing
    molecule-based representation when deriving `k_IFNg_Tsec/r_IFNg`. Th source is sized correctly
    (1/3 of CD8); it's inert only because Th counts are low and NK dominates — a modeling question,
    not a bug. No code change; cosmetic-only (the `1/day` SBML label is ugly but simulates correctly).
  - *Real questions (not the audit's value re-anchor; `k_IFNg_Thsec` "bug" retracted above):*
    (1) should CD8/Th1-derived IFN-γ be a meaningful tumor IFN-γ source so treatment raises it
    (biologically yes — Th1/CTL are primary IFN-γ producers; PDAC is NK-poor)? (2) re-scale the
    IFN-γ pool and/or steepen `k_IFNg_response` so the M2→M1 axis can engage at tumor-realistic
    IFN-γ. Same root issue gates the §D myCAF→iCAF niche branch (IFN-γ-driven). `k_IFNg_Tsec`'s
    value itself is a ~7% lever on a pool that can't engage the axis — re-anchoring it changes
    nothing. **USER DECISION (2026-06-05): CD8/Th1 SHOULD be a meaningful source; NK presence in
    the model is questioned.** Rebalancing design tracked below.
  - **★ FINAL DECISION (2026-06-06): ACCEPT + PIN NK + DOCUMENT (no model rebalance for send-off).**
    Superseded the 2026-06-05 lean toward rebalancing, because the corrected verdict is milder
    ("weakly engaged + treatment-flat," not "structurally inert") and the model is being finalized.
    Done: (1) **manuscript M4 box rewritten** (`mechanism_audit_part2.tex`) to report the IFN-γ
    M2→M1 term as quantitatively dormant (NK-dominated ~70%, treatment-flat IFN-γ ~0.1 pM) so
    repolarisation is IL-12-carried and the canonical activated-T-cell→IFN-γ→TAM route does not fire;
    tag A/C→A/B/C, severity Low→Low–Med, summary table synced. **Pending (NK-pin, in progress):** the
    `nk_density_baseline` CalibrationTarget (`notes/cal_targets.csv`, commit c4181db) to ground the
    NK-dominance. Lit search done — intratumoral NK density in cells/mm² for treatment-naive PDAC is
    scarce (most papers report IHC scores / % / RNA). Assessed-and-rejected: Persky 2024 (score 0–300,
    neoadjuvant included), Ding 2021 large-section (categorical median-split), an Australian TIL study
    (no NK). Strong candidate needing full-text assessment + Zotero/digitization: **Lundgren et al.,
    periampullary multiplex TMA (PMC7511775, n=175, NKp46/CD56, intratumoral split)**; runner-up
    Frontiers Immunol 2025 peri-tumoural neighbourhoods. Not ship-blocking — M4 already documents the
    finding + suggests NK-pinning as the remediation.
- [ ] **`IFNg_50` vs `k_IFNg_response` reconciliation** — `IFNg_50` was deliberately retired for
  the linear `k_IFNg_response`; the §D niche branch reintroduces an `IFNg_50_myCAF` Hill.
  Decide EC50-vs-coverage before resuming that branch. **Deferred with the §D #223 niche branch**
  (no rebalance shipped, so the niche branch stays gated; this reconciliation rides with it).

---

## Sequencing / couplings

- **§A is substantially closed** (re-adjudicated 2026-06-06): #5/#16 resolved by C_cap0
  (trace-confirmed inert), V6/V13-regrowth resolved by the absorbing floor, V9 comment fixed.
  Only the C_cap0 value-anchor and the #229 unification remain — both deferred (the #229
  trigger is not met). The "do them all together after #229" sequencing applied to the
  *pre-C_cap0* structural sprint and is now moot for the landed items.
- **§F m1-A11 and §E x2-DC-02** both touch the GVAX/cDC-subtype machinery the mid-tier
  #3/#15 work just changed — cheapest to look at while that context is fresh.
- **§G k_IFNg_Tsec → §D IFN-γ niche** is a fixed chain (value re-anchor unblocks the branch).
- Apply the reconciliation doc's **3-gate "value too high/low" checklist** to every value
  item (B/E/G) before editing — trace at the submodel overlay, not CSV defaults.
