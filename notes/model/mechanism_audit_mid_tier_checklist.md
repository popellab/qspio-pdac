# Mechanism-audit MID TIER — structural worklist

**Created:** 2026-06-05
**Source:** `notes/model/mechanism_audit_reconciliation.md` (mid-tier table, line 115) + 2026-06-03 cross-check additions.
**Scope:** purely **structural** model edits at this stage — no overlay traces, no calibration/SBI, no PPC adjudication. (PPC breaks deferred per handoff.)
**Triage axes:** **T** = textbook PDAC biology · **M** = matters for *our* model (GVAX/nivo, stroma-dominant TME). Order is Quad A → B → D. **Quad C deferred** (textbook but low relevance to current scenarios — LOX cross-linking, anti-CTLA4 ADCC, memory T cells, NK peripheral pool).

---

## Quad A — textbook PDAC biology, high relevance

- [x] **1. GM-CSF drives DC *maturation* (wrong mediator)** — cA-G1 / x1-GVAX-B01 ✅ *structural done*
  Maturation should be DAMP/CD40L/IFN-licensed, not GM-CSF-gated (`J_mature_ID ∝ H_GMCSF_ID`). Pairs with the merged CD40L-licensing consensus row.
  **Fix:** depot maturation now licensed by HMGB1 (representative DAMP) from dying GVAX cells — added `H_HMGB1_ID = (k_GVAX_clearance·V_ID.GVAX_cells)/(…+HMGB1_50_ID)`, swapped `H_GMCSF_ID`→`H_HMGB1_ID` in `J_mature_ID`; GM-CSF kept in recruitment only. Renamed tumor-side `H_DAMP`→`H_HMGB1`, `DAMP_50`→`HMGB1_50` (named for the mediator it's anchored to). No species (QSS collapse).
  **Deferred (calibration):** `HMGB1_50`/`HMGB1_50_ID` values flux-anchored as before; literature-anchor route `HMGB1_50 = EC50·k_deg·V/q_release` logged — release/cell (~0.04–0.1 pg/cell) + t½ (~17 min–3 h) grounded, DC-maturation **EC50 is the open factor** → single future submodel-extraction target. Mechanistic estimate hints baseline licensing is weaker than the hand-set 0.8 (tumor HMGB1 ~tens ng/mL vs EC50 ~µg/mL) — magnitude TBD in calibration. No dim-check/refresh-cpp yet (batched).
- [x] **2. exhausted CD8 irreversible / no anti-PD-1 reinvigoration** — cA-C4 / cC-C4 / x1-CD8-B01 ✅ *structural done*
  `CD8_exh` is a one-way death sink. Add a progenitor-exhausted state so checkpoint blockade can rescue already-exhausted cells.
  **Fix (Option B — single pool):** added reaction `V_T.CD8_exh → V_T.CD8` at `k_reinvig·CD8_exh·phi_aPD1_C1`, gated by anti-PD-1 occupancy (`phi_aPD1_C1`, new repeatedAssignment in `checkpoint_module.m`, C1 synapse only, =0 without nivo). Rescuable fraction is **emergent** (competition with `k_CD8_exh_death`), not a separate param — caps at Tpex fraction, terminal cells not rescued. Chose B over Tpex/Ttex split (Option A) — the split is unidentifiable from current aggregate exhausted-fraction observables; B is identifiable (one param, nivo-anchored) and forward-compatible.
  **`k_reinvig` provenance = derived, not "estimated":** `f = k_reinvig/(k_reinvig+k_CD8_exh_death)` = Tpex fraction → `k_reinvig = k_CD8_exh_death·f/(1−f)`. Provisional `0.0375/day` (f~0.20). **Submodel target queued** (`notes/reconciliation_targets.csv`, `k_reinvig_PDAC_deriv001`): Tpex-fraction anchor exists in lit (HNSCC/lymphoma/melanoma + PDAC-specific) — extract post-structural; posterior will shadow CSV. No dim-check/refresh-cpp yet (batched).
- [x] **3. Th priming uses CD8 MHC-I `H_P1` / `n_CD4_clones` (no MHC-II axis)** — cA-H4 / m2-A-TH-01 / x1-TH-01 / x2-CHK-01 ✅ *structural done*
  Conventional Th priming gated on `H_P1` — the MHC-**I** tumor-antigen cross-presentation pMHC pool that licenses CD8 — conflating the two antigen-processing pathways (Treg already had its own `H_P0`; only conventional Th borrowed the CD8 gate).
  **Fix (reduced MHC-II Hill):** added `H_P1_II = V_e.P1/(V_e.P1 + p1_II_50)` in `Th_module.m`, saturating on the internalized endosomal tumor antigen (same antigen cDC2 endocytoses) but decoupled from the MHC-I surface-complex/KPR cascade; swapped `H_P1 → H_P1_II` in both Th priming reactions. MHC-II loading/display collapsed to QSS — no new species (parsimony of #1/#2). Rejected the full second presentation chain (`antigen_module('2')` → `H_P2` via a CD4-TCR KPR): ~10 new params, unidentifiable vs our single aggregate CD4 axis. `n_CD4_clones` unchanged (correct — shared CD4 clone diversity).
  **`p1_II_50` provenance = algebraic-derived, not "estimated":** anchored to the ~50–200 surface pMHC-II/APC CD4-activation threshold (Demotz 1990 / Harding 1990; Frontiers Immunol 2013, 10.3389/fimmu.2013.00340). Mapping the surface count to an internalized-antigen molarity needs the loading geometry collapsed here → realized EC50 is the **open factor** (like #1's HMGB1 EC50). **Scale is UNANCHORED** (V_e.P1 operating range not traced this structural pass) — placeholder `1e-9 M`, wide prior (σ=2.0); a future calibration pass must trace-center it (cf. Th_50_help) or the MHC-II axis risks pinning at 0/1. **Submodel target queued** (`notes/reconciliation_targets.csv`, `p1_II_50`). No dim-check/refresh-cpp yet (batched).
- [x] **4. checkpoint: APC synapse uses `A_cell` not `A_APC`** — m1-A13 / m2-A-CHK-01 / x1-CHK-01 ✅ *structural done*
  The `CD8`–`APC` synapse *initializes* PD-L1/PD-L2/CD80/CD86 density with `/A_APC` (correctly branched, `checkpoint_module.m` ~285-299), but the **dynamic** PD-L1/PD-L2 reactions — the IFNγ-secretion ceiling and the internalization baseline — hardcoded `/A_cell` (the cancer-cell area) unconditionally, so the APC synapse's PD-L1 was driven toward a target computed with cancer geometry, inconsistent with its own initial condition.
  **Fix:** added an `A_pre` selector alongside the existing `Param_name`/`gamma`/`compDrug` cell-type switch (`A_cell` for cancer, `A_APC` for APC); substituted it into the four dynamic-reaction rates. No new params — `A_APC` already exists (Agrawal 1996). **Magnitude note:** numerically <1% today because `A_cell` (4π(D_cell/2)², D_cell=17µm → ~908µm²) ≈ `A_APC` (900µm²); the fix matters because `A_cell` is *derived* from `D_cell` and would leak cancer-cell geometry into the APC synapse if the diameter changes. No dim-check/refresh-cpp yet (batched).
- [ ] **5. self-referential / tumor-slaved carrying capacity** — cA-F1/K2 / cC-A1
  Stroma term ∝ `C_total` → near-fixed CAF:cancer ratio (wrong for stroma-dominant PDAC). **Gated on #229 (V_T↔C_max) + deferred `C_cap0`** — bigger refactor; sequence last in A.

## Quad B — textbook biology, moderate relevance

- [x] **6. antigen uptake sink ∝ APC count but endosomal source doesn't** — m1-A3 / m2-A-ANT-01 ✅ *reviewed — no change (intentional abstraction)*
  Flagged as mass-balance/conservation. **Adjudicated as a false-positive (constraint-blind) flag, not a bug.** `V_e` is a *single representative APC endosome* (per-APC, intensive concentration), not the aggregate endosomal pool. The free-antigen **sink** (`V_T.P → null` at `k_up·APC_total_T·V_T.P·V_T`) drains the shared tumor pool at a rate set by the total DC count (all DCs eating); the endosomal **source** (`null → V_e.P` at `k_up·cell·V_T.P·V_e`) fills *one* DC's endosome at the one-APC rate. These answer different questions — "how fast does the tumor pool drain" (∝ #DCs) vs "how loaded is one DC" (∝ antigen concentration, NOT #DCs). The APC count re-enters downstream: `H_P1` is a per-APC surface density and priming multiplies by `mcDC1`/`mcDC2` separately. Scaling the source by APC count would be *wrong* (more DCs ⇏ a fuller single endosome). The consensus-tier `k_GVAX_present` work uses the identical per-APC convention (`k_GVAX_present·cell·…·V_e`), confirming the framework. No code change.
- [x] **7. M2/TAM exert no *direct* CD8 suppression** — cA-M3 ✅ *structural done*
  M2 TAMs suppressed CD8 only indirectly (TGFβ via `H_TGFb_Teff`, IL-10) — the direct arginase-1/iNOS edge was missing, even though the model **already** has a full myeloid arginase/NO suppression chain (`V_T.ArgI`/`V_T.NO` → `H_ArgI_Teff`/`H_NO` → `H_MDSC` → `(1-H_MDSC)` gate on `k_C_Tcell_eff` and NK killing). The gap was purely that `V_T.ArgI`/`V_T.NO` were sourced *only* from MDSCs.
  **Fix:** added `null → V_T.ArgI` at `k_ArgI_sec·V_T.Mac_M2` in `macrophage_module.m` (runs after MDSC_module, so `V_T.ArgI` + `k_ArgI_sec` exist) — M2 TAMs feed the **shared** arginase pool, so the existing `(1-H_MDSC)` killing gate now carries the M2 contribution. No new gate, no new EC50, **zero new params** (per-cell arginase rate reused from MDSC `k_ArgI_sec`, Rodriguez PMID 19201693 — both are Arg1-high myeloid cells; aggregate `V_T.ArgI` is unidentifiable by source). **Arginase only, NOT NO** — iNOS/NO is the M1 (classically-activated) product, not M2. PD-L1-on-TAM and IDO deferred (need a TAM–CD8 synapse / new species). **Naming note:** `H_MDSC` now represents combined MDSC+M2 myeloid arginase suppression; kept the name to avoid rippling through `NK_module` + the `insertAfter` gate logic. No dim-check/refresh-cpp yet (batched).
- [~] **8. ECM collagen-only; no hyaluronan/IFP delivery axis** — cA-F3 / m1-B6 / x1-CAF-B01 ⏸️ *deferred — real but premature for current scope*
  Canonical PDAC biology (HA is hygroscopic → raises interstitial fluid pressure → collapses vessels → impairs convective delivery of drugs + immune cells; the rationale for PEGPH20/hyaluronidase). **Deferred after a necessity review** (not a false positive like #6 — this one is real, just premature):
  - **Functionally redundant on current observables.** Immune exclusion is already encoded four ways — `H_vasc` (vessel outgrowth), `H_CXCL12_Texcl` (myCAF CXCL12), `H_pore_T`/`H_pore_APC` (collagen pore sieving), `H_stiff_Texh` (stiffness). HA/IFP is *mechanistically* distinct but its *observable* consequence (reduced infiltration) is identical to these. It becomes non-redundant only with (a) a PEGPH20/hyaluronidase scenario degrading HA specifically, (b) an HA/IFP observable, or (c) HA-high/low stratified response — **none of which exist in current scenarios**.
  - **Net-negative cost now.** A 5th exclusion gate pushing on the *same* infiltration observables would add 3 unconstrained params (no HA/IFP data), shift baseline infiltration down (forcing the other exclusion params to recalibrate/absorb it), and **increase** the parameter degeneracy the PRCC/NPE work is already fighting (per CLAUDE.md, the calibration bottleneck).
  - **Designed shape (for when it's built):** new `V_T.HA` species, myCAF/TGFβ-secreted (mirrors collagen), degraded at HA turnover rate; `H_IFP = V_T.HA/(V_T.HA+HA_50)` (QSS, no separate mmHg state); fold `(1-H_IFP)` into the single `H_vasc` rule (`Teff_module.m:155`) so all blood→tumor recruitment is attenuated from one edit point. ~3 new params (`k_HA_sec`, `k_HA_deg`, `HA_50`); `HA_50` scale anchored to PEGPH20 HA-high/low tumor-HA strata via a submodel target. **Build trigger:** a HA-targeting therapy scenario or HA/IFP-stratified data lands. Same disposition as Quad C (textbook but low relevance to current scenarios).
- [x] **9. LN APC PD-L1 driven by tumor `V_T.IFNg` (no LN IFNγ)** — m1-A23 / x1-CHK-01 ✅ *structural done*
  The checkpoint PD-L1/PD-L2 IFNγ-upregulation term is *shared* between the cancer synapse (`CD8`–`C1`, tumor → `V_T.IFNg` correct) and the APC priming synapse (`CD8`–`APC`, in the LN), but both read `V_T.IFNg` — a cross-compartment leak driving LN-APC PD-L1 off *tumor* inflammation. `V_LN.IFNg` didn't exist (IFNγ was tumor-only).
  **Fix:** added a `V_LN.IFNg` species in `cytokine_tcell_module.m`, fed by LN effector T cells (`k_IFNg_Tsec·V_LN.CD8` + `k_IFNg_Thsec·V_LN.Th`) with degradation `k_IFNg_deg·V_LN.IFNg` — mirrors the tumor IFNγ block, **zero new params**. Added an `IFNg_src` selector in `checkpoint_module.m` (alongside the #4 `A_pre` switch): `V_T.IFNg` for cancer, `V_LN.IFNg` for APC; routed both PD-L1/PD-L2 secretion terms through it. Other `V_T.IFNg` consumers (phagocytosis M–C synapse, M1 polarization, CXCL9 chemotaxis) are genuine tumor processes — unchanged. **No IFNγ inter-compartment transport** (matches the model's local-pool cytokine convention; t½≈2h makes the tumor/LN pools near-independent; transport would re-couple what #9 decouples). No dim-check/refresh-cpp yet (batched).

## Quad D — modeling hygiene / numerical correctness (off the PDAC-biology axis)

- [ ] **10. negative-capable `null->` source reactions** — m1-A21 / m2(A-CYT-03/A-FIB-03/A-APC-01/A-CHK-02) / x1(CAF-01/OBS-01) / x2-CAF-03
  Recurring pattern: qPSC, cDC homeostasis, PDL1, Treg/Th/CD8 logistic birth above cap.
- [ ] **11. collagen secretion `(1−φ_collagen)²` symmetric about φ=1** — m2-A-FIB-02
  Secretion reappears for φ>1. **Couples to V2** (collagen 10× too high).
- [ ] **12. `H_vasc` denominator uses `V_T.K` (cell count) as a vascular-volume proxy** — m2-A-CARRY-03
  Questions construction of the #1 consensus gate, not just its application.
- [ ] **13. generic `TGFb_50` shared across Th→Treg *and* M1→M2** — cB-F12
  Split into context-specific EC50s, matching the rest of the TGFβ family.
- [ ] **14. GVAX migration-split flux not preserved** — m1-A12 / m2-A-GVAX-04 / x1-GVAX-02 / x2-C-GVAX-01
  Split routes use different saturation denominators (`1+mcDC2/K` vs `1+mcDC1/K`); total ≠ single-route flux unless mcDC1=mcDC2.
- [ ] **15. direct moDC→`mcDC1` lineage conflation / double-count w/ handoff** — cA-G3 / m1-C6 / m2-C-GVAX-01 / x2-GVAX-03
- [ ] **16. Gompertz `max(·,1)` clamp prevents capacity-driven regression** — cA-T1/K3 / m1-A19 / m2-A-CMAX-01 / x2-TUM-02
  **Couples to `C_cap0` and item 5.**
- [ ] **17. mature DC no death sink in tumor (migration-only)** — cC-A3 / m2-A-APC-02 / x2-DC-03
- [ ] **18. `K_C2_recruit` cell² half-max ~4.5k (= V5)** — m1-A1 / x2-PARAM-01
- [ ] **19. single representative phagocytosis synapse gates all M1 killing** — m1-A24 / m2-A-PHAGO-01
- [ ] **20. magic constant `2.57e-6` in vascular sink** — cA(min) / cB-F11

---

## Structural couplings to track

- **5 ↔ 16** — carrying capacity ↔ Gompertz clamp, both via `C_cap0` / #229.
- **11 ↔ V2** — collagen secretion symmetry ↔ the 10× collagen singleton.
- **12** — questions the construction of the same `H_vasc` gate the consensus tier just made symmetric.
