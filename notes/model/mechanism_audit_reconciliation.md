# Mechanism-Audit Reconciliation — 7 independent passes

**Date:** 2026-06-03
**Scope:** adaptive/immune + stromal arms of the QSPIO–PDAC SimBiology model
(GVAX priming, cDC1/cDC2, CD8 effector/killing, macrophage/TAM, CAF/ECM, tumor
growth, carrying capacity, Treg, Th).

This reconciles seven independent, static, code-grounded audits into one
prioritized view. It supersedes the per-pass summaries in
`mechanism_audit/`, `mechanism_audit_independent/`,
`mechanism_audit_independent2/`, and `mechanism_audit_gpt5/`.

## The seven passes

| Tag | Source | Model | Effort | Findings | Notes |
|---|---|---|---|---|---|
| **cA** | `mechanism_audit/` (2-part) | Claude Opus 4.8 | — | ~23 | broadest arm coverage |
| **cB** | `mechanism_audit_independent/` | Claude Opus 4.8 | — | 12 | tight, magnitude spot-checks |
| **cC** | `mechanism_audit_independent2/` | Claude Opus 4.8 | — | 11 | read hypoxia module |
| **m1** | `mechanism_audit_gpt5/response_20260602_234652.md` | gpt-5.5 | medium* | 39 | *requested xhigh; silently ran medium |
| **m2** | `…/response_20260603_075123.md` | gpt-5.5 | medium* | 55 | *same — API-confirmed medium |
| **x1** | `…/response_20260603_113147.md` | gpt-5.5 | **xhigh** | 32 | server-confirmed xhigh, 13m43s |
| **x2** | `…/response_20260603_115403.md` | gpt-5.5 | **xhigh** | 38 | server-confirmed xhigh, 19m44s |

\* m1/m2 were *intended* as xhigh but the cross-model script's 600s client read
timeout cut every xhigh attempt off (xhigh needs ~14 min) and silently fell back
to the server-default `medium`. This was diagnosed by retrieving the stored
response object (`Reasoning(effort='medium')`) and fixed (background mode +
applied-effort readback). m1's metrics are unrecoverable (unlogged); it is
treated as medium by the identical fallback mechanism. See
`scripts/cross_model_audit.py` and its `run_log.jsonl`.

---

## Headline results

1. **No single pass is a superset.** Across all seven, every pass both caught and
   missed High-severity, code-verifiable findings. The one verified High bug from
   the *clonal-burst double-count* (cB-F1) was caught by exactly **1 of 7**. The
   *10× collagen-secretion error* was caught by exactly **1 of 7** (x2). The
   *GM-CSF unit bug* was caught by 3 passes but **missed by x1** (a confirmed
   xhigh run). Ensemble > any single run, at any effort.

2. **`xhigh` beat `medium`, but did not subsume it.** The two xhigh runs uniquely
   surfaced ~8 verified findings the medium runs and all Claude passes missed
   (collagen 10×, 0.01-cell regrowth floor, `f_col_basal`, aggregate
   `APC_total_T` cross-pollination, all-TIL-CD8 kill inflation, efferocytosis,
   Cy-tumor-only, IL-6 note), and *recovered* two consensus-Claude findings both
   medium runs missed (CD4 help/CD40L licensing; exhausted-CD8 reinvigoration).
   But x1 missed the GM-CSF unit bug that medium caught. Cost: ~$0.70–0.92/xhigh
   run vs ~$0.46/medium.

4. **The reconciliation needs re-adjudicating too.** A second pass over all seven
   audits found a **4-of-7** finding (GVAX migration-split flux not preserved;
   both xhigh runs included) that this very document originally dropped — plus a
   handful of single-pass misses. The lesson the doc preaches (ensemble > any
   single run) applies to the ensemble's own synthesis: see the *Cross-check
   additions* section below. Net effect on the action list is small (one mid-tier
   promotion, a few singletons), but it is the cleanest in-doc evidence for
   "ensemble, then re-adjudicate the ensemble."

3. **One Claude finding was refuted.** cC asserted `hypoxia_module` is wired
   ("hypoxia→PD-L1 / hypoxia→M2 … no finding there"). All four GPT passes — and a
   direct grep — confirm `hypoxia_module()` is **never called** in
   `scripts/immune_oncology_model_PDAC.m`. It is dead code; cC's "positive check"
   was wrong (it read the module, not the assembly). cA-T2's hypoxia caveat is
   therefore moot — T2 stands fully.

---

## Verified bugs (checked against code — fix tier)

All confirmed by direct inspection during reconciliation.

| # | Finding | Caught by | Sev | Verification |
|---|---|---|---|---|
| V1 | **`hypoxia_module` never assembled** (HIF→PD-L1/VEGF/M2 mechanisms are dead) | m1,m2,x1,x2 | Med | grep: `hypoxia_module()` invoked nowhere; cC wrongly said wired |
| ~~V2~~ | ~~**collagen secretion 10× over note & lit**~~ → **REFUTED (2026-06-03 submodel-overlay trace)**: maximal-vs-basal confusion. `k_col_myCAF_sec` is the **TGFβ-saturated MAXIMAL** rate; the "1.7–9.3 pg/cell/day" lit is **basal** secretion = `k_col_myCAF_sec·f_col_basal`. Submodel target `k_col_myCAF_sec_illsley2000` jointly anchors `k·f_col_basal ≈ 10 pg/cell/day` basal, satisfied at the posterior (k≈4e-8, f_col_basal≈0.25). Editing the CSV is a **no-op anyway** — the param is submodel-shadowed. (Residual: collagen-content fold-change ≈24 at the SBI baseline vs target ~10 — a degradation/abundance/target *tension*, NOT a secretion-value bug; both secretion and degradation are data-anchored.) | x2 (string-read, didn't account for max-vs-basal or submodel anchor) | ~~High~~ → none | `submodel_priors.yaml` k_col_myCAF_sec mu=-17.03 → 4e-8; Illsley basal ≈9.3 pg/cell/day matches k·f product |
| ~~V3~~ | ~~**GM-CSF concentration-rate added as amount**~~ → **REFUTED (2026-06-03 dim-check)**: unit-consistent in both MATLAB *and* C++. GMCSF is an **amount** species (`nanomole`); SimBiology's UnitConversion multiplies the concentration-rate constant by `V_ID`, and codegen replicates this exactly (`ODE_system.cpp:3274` emits `* PARAM(P_V_ID)`). Downstream Hill divides back (`:2552`, `V_ID.GMCSF/V_ID`). Magnitude sane: `[GMCSF]≈k_prod·GVAX/k_deg ≈ 1 nM` at 5e8-cell dose, ~340× EC50 → Hill ON then tapers. **No 10⁴×, no fix.** | m1,m2,x2 flagged from reaction string; **x1 correctly skipped** | ~~High~~ → none | The flagging passes read `k_GMCSF_prod * V_ID.GVAX_cells` without accounting for SimBiology volume conversion. Codegen proves both sides apply `·V_ID` |
| V4 | **[RESOLVED 2026-06-05 — re-center landed.** `HMGB1_50` (the renamed `DAMP_50`) is now `1e6 cell/day` in `parameters_PDAC.m:692` + `pdac_priors.csv:70` + `param_all.xml`; a fresh submodel-overlay diagnosis trace gives **H_HMGB1 = 0.77** (mid-range, IL-12 amplification arm has ~23% headroom), no longer pinned. The text below is the original 2026-06-03 finding at the old 1e4.]** ~~`H_DAMP` saturated at diagnosis~~ — `DAMP_50=1e4 cell/day` vs basal death ~1e7/day → H_DAMP≈1 (DC maturation constitutively on) → **CONFIRMED LIVE & prior-unreachable (2026-06-03 overlay trace)**: H_DAMP=**0.9977** at the diagnosis attractor (R_Tcell=4.3e6 cell/day ÷ DAMP_50=1e4). The prior (lognormal median 1e4, σ=1.0) tops out at DAMP_50≈2e5 (+3σ) → H_DAMP≈0.96; de-saturating to 0.5 needs **+6.1σ**. So H_DAMP∈[0.96, 0.9998] across *all* prior draws, and the IL-12 *amplification* arm in the OR-gate `(1−(1−H_DAMP)(1−H_IL12))` is **inert** (IL-12 0.11→1 moves the gate 0.998→1.0, ≈0.2%), defeating the "DAMP bootstrap, IL-12 amplify" design (`APC_module.m:8`). **Fix = prior re-center, NOT a build:** DAMP_50 median 1e4 → ~1e6 (the param's own "half-max ≈ operating death flux" definition, gate-3-legitimate), then SBI re-fit to validate. SBI-varied (`pdac_priors.csv:68`), so the `.m` default doesn't independently bind. | m1,x1,x2 (m2 missed) | High | `parameters_PDAC.m:640`; `APC_module.m:114,143,180`; trace `/tmp/trace_baseline_no_treatment_2026-06-03` |
| V5 | **`K_C2_recruit` is `cell²`** (2.02e7) → half-max ≈ √ = ~4.5k cells, not 2.02e7; all `C²/(C²+K)` gates flip at microscopic tumor → **BY-DESIGN AT REALISTIC SCALE (2026-06-03)**: at the diagnosis attractor C≈4e7 → C²/(C²+K)≈**1.0** (recruitment fully on — intended) and the post-clearance funnel K/(C²+K)≈1e-8≈0 (intended off). The cell²-vs-cell switch-point ambiguity only changes behaviour below ~4.5k cells — the near-eradication regime, which no PDAC scenario reaches (couples to V6/V13). Not SBI-shadowed but inert in the active regime. Defer to the V6/V13 regrowth cluster. | m1,x2 | Med | `parameters_PDAC.m:1301-1302` confirmed; gates ≈1 at C=4e7 |
| V6 | **0.01-cell eradication floor** — `addevent('V_T.C<0.5*cell','V_T.C=0.01*cell')` resets near-cure, enabling deterministic regrowth | **x2 only** | Med-High | `cancer_module.m:110` confirmed; regrowth is *enabled by* V13's ungated `C_cap0` headroom — x2's fix is to not combine the 0.01 floor with an ungated `C_cap0`, so V6 and V13 must be fixed together. **INERT EDGE-CASE (2026-06-03):** the 0.5-cell event never fires — no PDAC scenario (GVAX/nivo neoadjuvant ~21d, longterm untreated, clinical progression) is sterilizing; the tumor stays ≫1e7 cells throughout. So the regrowth hazard is a theoretical edge case, not an active behaviour. **FIXED (2026-06-04, `feature/audit-vclass-batch`) — ROOT CAUSE was the floor, not the capacity:** every cancer-ODE term carries a leading `V_T.C` factor (growth = `k_growth*V_T.C*log(...)`), so `V_T.C = 0` is an invariant — a truly eradicated tumor CANNOT regrow regardless of `C_max`. Regrowth occurred only because the eradication event re-seeded `V_T.C = 0.01*cell` (a nonzero, growing remnant). Changed the event target to `V_T.C = 0*cell` (absorbing extinction threshold: sub-1-cell survival is stochastic, not deterministic). This makes any carrying-capacity gating unnecessary (a `g_tumor` gate was prototyped then reverted — it treated the symptom). Parity-neutral on all live scenarios (event never fires; nothing sterilizes). |
| V7 | **MDSC string-rewrite no-op** — searches `*(1-H_PD1_C1)` (inside the `k_C_Tcell_eff` rule, not the reaction rate) / checks `reaction` not `ReactionRate` → R_Tcell & antigen source not updated | m1,m2 | High | `MDSC_module.m`; `antigen_rate.m` lacks the substring |
| ~~V8~~ | ~~**TGFβ baseline = negative-capable source, no explicit degradation**~~ → **REFRAMED — "missing degradation" REFUTED (2026-06-03 code read)**: the baseline reaction `null -> V_T.TGFb` at `k_TGFb_deg*(f_active*TGFb_baseline − V_T.TGFb)*V_T` (`cytokine_tcell_module.m:192-193`) **expands to a constant source `+k_TGFb_deg·f_active·TGFb_baseline·V_T` MINUS a first-order sink `−k_TGFb_deg·V_T.TGFb·V_T`**. That sink acts on the *full* TGFb pool — including the Treg (`:196-197`) and myCAF secretion — so TGFb is bounded (`TGFb_ss = f_active·TGFb_baseline + secretion/(k_TGFb_deg·V_T)`); it does NOT accumulate unbounded. The audit read the reaction string in isolation and missed the embedded degradation. **Two real but lower residuals (mid-tier hygiene, not "missing sink"):** (1) the baseline reaction is a negative-capable `null->` source (the recurring negative-source pattern, m1-A21 et al.) — stylistic, mathematically correct, a clean 2-reaction split is zero-behaviour; (2) the baseline production is *not gated by cancer presence*, so the TGFb set-point persists post-eradication (sibling of the ungated-`C_cap0` concern). Neither is a degradation bug. | cC(minor),m1,m2,x1,x2 | ~~High~~ → low (hygiene) | `cytokine_tcell_module.m:192-197`; sink term `−k_TGFb_deg·V_T.TGFb·V_T` embedded in the relaxation form |
| V9 | **V_T packing comment ≠ code** — documented `(1-φ_collagen)` cell factor not installed (hits stromal_fraction 0.94 vs 0.67) | cB,cC,m1,m2,x1,x2 (**cA missed**) | Med-High | `fibroblast_module_enhanced.m:788-812` confirmed. **REFRAMED (2026-06-04):** real comment-vs-code gap, but the `(1-φ)` factor was *deliberately dropped* (it caused a circular dependency + φ runaway; fix was bare-volume φ normalization — the comment is stale). Non-binding: `stromal_fraction`≈0.75 ∈ CI at the SBI baseline (the 0.94 was a CSV-default trace artifact). The factor is also the **first step of the larger `V_T`↔`C_max` unification** (the same collagen-saturation that *is* installed in `C_max` but missing from `V_T`) — see GitHub issue #229 (V_T↔C_max volume-budget unification). Cheap interim: fix the stale comment. Structural: deferred (high blast radius — `V_T` is every concentration's denominator; revisit if joint-reachability shows `stromal_fraction` binding). |
| ~~V10~~ | ~~**`f_col_basal=0.15` vs note "Range 0.4–0.65"**~~ → **data-anchored / shadowed no-op (2026-06-03)**: `f_col_basal` is jointly constrained by the Illsley 2000 submodel target (`f_col_basal_tgfb_fold` + `k_col_myCAF_sec_illsley2000`); composite posterior median **0.251**, so the CSV/.m default is shadowed (editing it does nothing in SBI). The note's "0.4–0.65" range is a stale/other-source claim; the data anchor says 0.25. Left the default at 0.15 (cosmetic). | x2 | ~~Low~~ → none | `submodel_priors.yaml` f_col_basal mu=-1.382 → 0.251 |
| V11 | **`K_apCAF_Treg=1e8` vs note "raised to 1e7"** → **NOTE-ONLY DISCREPANCY, FIXED (2026-06-03)**: the `.m` value (1e8) and the `pdac_priors.csv` prior median (1e8, mu=18.42) **agree**; only the stale Notes string claimed "raised to 1e7." Corrected the Notes to match (no value/behaviour change). Param is `estimated` + SBI-varied, so the `.m` default is a prior centre, not a hard set-point. | m1,x2 | Low | `parameters_PDAC.m:2794-2796`; `pdac_priors.csv` K_apCAF_Treg=1e8 |
| V12 | **clonal-burst double-count** — `n_T_expansion_burst`(=800, "2¹⁰") × `2^N_aT` (N_aT∈[2,16]) both encode the burst; compensated by `k_T_activation_per_APC=1e-6` → **ANCHORED PARAMETERIZATION-REDUNDANCY, NOT A VALUE BUG (2026-06-03)**: gate-1 — **both** `n_T_expansion_burst` (Butz1998, `n_T_expansion_burst_PDAC_deriv001.yaml`) **and** `k_T_activation_per_APC` (`k_T_activation_per_APC_PDAC_deriv001.yaml`) are submodel-anchored, so the product is calibrated and CSV/.m edits are shadowed no-ops. The two burst encodings are a structural redundancy (degenerate identifiability), not a behavioural error — SBI sees only the product. The downstream symptom (GVAX→CD8 fold-change soft-spot) is a *joint-reachability* question, not fixable by editing either constant. Defer to the fold-change joint pass. | **cB-F1 only** | High | `Teff_module.m:186-187,193-194`; both params in `submodel_priors.yaml` |
| V13 | **`C_cap0=1.7e9` carrying-capacity floor unanchored** — large C-independent `C_max` floor dominates early growth (vasculature/stroma no longer constrain it) and, being ungated, keeps `C_max` large after eradication → drives V6 regrowth | m2(A-CMAX-02), x2(TUM-01/TUM-03) | Med (by-design handle, needs PPC) | `parameters_PDAC.m` `C_cap0=1.7e9` + `fibroblast_module_enhanced.m` `C_max` rule confirmed; **NB: deliberate `tumor_fold` handle**, not a bug — but biologically unanchored: anchor to pancreatic microanatomic volume or calibrate as nuisance with PPC, and gate by tumor presence (`C_cap0*H_tumor_present`) per x2. **By-design handle, regrowth concern inert (2026-06-03):** the floor's LIVE role is the calibrated `tumor_fold` headroom (see memory `project_ccap0_carrying_capacity_floor`, coupled with `k_C1_growth=0.008`) — working as intended. The "ungated → post-eradication regrowth" hazard is **inert** because eradication never occurs (see V6). So the remaining task is *PPC-calibration / microanatomic anchoring* of the floor value, NOT a behaviour fix. Do not remove or gate it without re-validating `tumor_fold`. **REGROWTH FIXED via the V6 absorbing floor, NOT by gating capacity (2026-06-04, `feature/audit-vclass-batch`):** the regrowth was a re-seed artifact (see V6) — `C_cap0` is *correctly* tumor-independent (it represents persistent pancreatic parenchyma a nascent tumor grows into, the `tumor_fold` handle; that tissue does not vanish on eradication, so gating it to 0 would be the biologically odd move). Once the eradication event absorbs `V_T.C → 0`, the leading-`V_T.C` factor in the growth term makes a large `C_max`/`C_cap0` harmless (0·log(…) = 0). A `g_tumor` gate on `(C_cap0 + stroma)` was prototyped and **reverted** — redundant (`V_T.K` already self-collapses via its own event; CAF stroma clears via the `K_C2_recruit` funnel) and symptom-treating. The `C_cap0` *value*-anchoring / PPC task remains open and separate. |

---

## Consensus tier (flagged by ~5–7 of 7 — rock-solid, act now)

| Theme | cA | cB | cC | m1 | m2 | x1 | x2 | Sev |
|---|:--:|:--:|:--:|:--:|:--:|:--:|:--:|---|
| **`H_vasc` asymmetric** (gates CD8/CXCR3 only, not baseline Treg/Th/NK/MDSC/CCL5-Treg) | R3 | F2 | A5 | A14/A26 | A-TREG-02 | TH-02 | TRAF-01 | High |
| **GVAX antigen never feeds `H_P1`** (vaccine = DC count, not pMHC) | G4 | F5 | — | A10 | A-GVAX-01 | GVAX-01 | GVAX-01 | High |
| **All M2/TAM via M1; no monocyte→M2 / resident TAM** | M1 | F6 | B2 | B4 | B-MAC-01 | TAM-B01 | B-EFFER† | High |
| **MDSC ArgI made *required* for TGFβ Th→Treg** (mult. not additive) | — | F9 | — | A17 | A-MDSC-01 | MDSC-01 | TREG-01 | High |
| **IL-10 *gates* (not amplifies) Treg→CD8 exhaustion** | — | — | A4 | A16 | A-CD8-02 | TREG-01 | TREG-02 | Med-High |
| **antigen release misses macrophage/NK killing** (assembly order) | — | F3 | — | A5 | A-APC-03 | ANT-01 | DEATH-01 | High |
| **dead params** (`K_T_C`,`H_mAPC`,`k_Th_act`,`N_aT0`,`k_CD8_act`,`k_C_CD8`) | D4 | F7 | C1 | C1/C2 | C-DEAD-01..06 | DEAD-01 | C-DEAD-01 | Low |
| **CCL2 cancer-only despite "MDSC+cancer" annotation** | M4 | F10 | min | A18 | — | CCL2-01 | MAC-01 | Low-Med |
| **No CD4 help / CD40L licensing of cDC1** | G2 | F4 | B3 | — | — | TH-B01 | B-HELP-01 | High |
| **No Treg CTLA-4 trans-endocytosis of DC costim** | R4 | — | — | B5 | B-TREG-01 | TREG-B01 | B-TREG-CTLA4 | Med |
| **TGFβ baseline negative source / no degradation** (= V8) | — | — | min | A8 | A-CYT-01 | TGFb-01 | CYTO-01 | High |
| **V_T packing comment ≠ code** (= V9) | — | F8 | A6 | A15 | A-FIB-01 | ECM-01 | CAF-01 | Med-High |

† x2's macrophage-arm contribution here is the efferocytosis gap (B-EFFER-01), a
sibling of the monocyte→M2 finding.

---

## Mid tier (2–4 passes)

| Theme | Passes | Sev |
|---|---|---|
| Gompertz `max(·,1)` clamp prevents capacity-driven regression | cA(T1/K3), m1(A19), m2(A-CMAX-01), x2(TUM-02) | Med |
| **Self-referential / tumor-slaved carrying capacity** — both `V_T.K` (vascular) and the stromal term scale ∝ `C_total`, so `C_max` tracks tumor burden (near-fixed CAF:cancer ratio, wrong for stroma-dominant PDAC); only the collagen barrier is genuinely C-independent | cA(F1/K2), cC(A1) | Med-High |
| Th priming uses CD8 MHC-I `H_P1` / `n_CD4_clones` (no MHC-II axis) | cA(H4), m2(A-TH-01), x1(TH-01), x2(CHK-01) | Med-High |
| aTreg→Treg homeostatic not clonal / `N_aT0` unused | cA(R2), m2(A-TREG-01), x1(TREG-02), x2(TREG-03) | Med |
| antigen uptake sink ∝ APC count but endosomal source doesn't | m1(A3), m2(A-ANT-01) | High |
| mature DC no death sink in tumor (migration-only) | cC(A3), m2(A-APC-02), x2(DC-03) | Med |
| direct moDC→`mcDC1` lineage conflation / double-count w/ handoff | cA(G3), m1(C6), m2(C-GVAX-01), x2(GVAX-03) | Med |
| **GVAX migration-split flux not preserved** — comment claims "Total migration flux is preserved" but the two split routes use different saturation denominators (`1+mcDC2/K` vs `1+mcDC1/K`), so total ≠ single-route flux unless mcDC1=mcDC2 | m1(A12), m2(A-GVAX-04), x1(GVAX-02), x2(C-GVAX-01) | Med |
| ECM collagen-only; no hyaluronan/IFP delivery axis | cA(F3), m1(B6), x1(CAF-B01) | Med |
| **LOX cross-linking absent from stiffness law** — stiffness keys off collagen *amount* only; no cross-link / mature-collagen state, so cross-link-targeting antifibrotics can't act | cA(F4), m2(B-CAF-01) | Low-Med |
| anti-CTLA4 Treg ADCC params exist but no depletion reaction | m1(B1), m2(C-DEAD-07), x1(DEAD-04), x2(C-ADCC-01) | Med/dead |
| in-tumor CD8 logistic ungated by antigen/PD-1 (defensible at anchor) | cA(C2), m1(A22), x1(CD8-01) | Med |
| antigen-clearance funnel → exhausted pool (wrong fate) | cA(C1/H4), cC(A2) | Med |
| **exhausted CD8 irreversible / no anti-PD-1 reinvigoration** — `CD8_exh` is a one-way sink (death exit only); no progenitor-exhausted state, so checkpoint blockade can't rescue already-exhausted cells | cA(C4), cC(C4), x1(CD8-B01) | Med |
| **M2/TAM exert no *direct* CD8 suppression** — no macrophage term in the killing rate; M2 act on CD8 only indirectly via TGFβ/IL-10 (no arginase/iNOS/IDO/PD-L1 edge). Distinct from the abundance-arm consensus row | cA(M3) | Med |
| checkpoint: APC synapse uses `A_cell` not `A_APC` | m1(A13), m2(A-CHK-01), x1(CHK-01) | High |
| LN APC PD-L1 driven by tumor `V_T.IFNg` (no LN IFNγ) | m1(A23), x1(CHK-01) | Med |
| **negative-capable `null->` source reactions** (qPSC, cDC homeostasis, PDL1, Treg/Th/CD8 logistic birth above cap) — recurring structural pattern | m1(A21), m2(A-CYT-03/A-FIB-03/A-APC-01/A-CHK-02), x1(CAF-01/OBS-01), x2(CAF-03) | Med |
| K_C2_recruit cell² half-max ~4.5k (= V5) | m1(A1), x2(PARAM-01) | Med |
| magic constant `2.57e-6` in vascular sink | cA(min), cB(F11) | Low |
| no memory T-cell compartment | cC(B1), m2(B-CD8-01) | Med |
| single representative phagocytosis synapse gates all M1 killing | m1(A24), m2(A-PHAGO-01) | Low-Med |
| NK recruitment from `null`, ignores peripheral pool | m2(A-NK-01), x1(DEAD-03) | Med |

---

## Singletons worth keeping (1 pass, but real/verified or high-value)

**xhigh-unique, verified:** collagen 10× (x2/V2), 0.01-cell regrowth (x2/V6),
`f_col_basal` (x2/V10), aggregate `APC_total_T` lets cDC2 uptake pollute cDC1's
`H_P1` (x2-DC-02), all-TIL-CD8 counted as tumor-reactive → kill inflation
(x2-CD8-01), efferocytosis/M2 absent (x2-B-EFFER-01), Cy depletes only tumor
Tregs (x2-B-CY-01), IL-6 EC50 note≠value (x2-A-IL6NOTE-01), `H_PD1_APC` computed
but unused (x1-DC-B01).

**cB-unique, verified High:** clonal-burst double-count (V12) — the marquee
"caught by 1 of 7" finding.

**cA-unique (broad-coverage, mostly missing-richness):** NK→cDC1/XCL1 axis (D2,
High, PDAC cDC1 paucity), IL-12 autocrine maturation loops (D1/M4), averaged-Hill
M1→M2 ⅓ ceiling (M2), latent-TGFβ activation loop (F2), immunoediting/MHC-I escape
disabled (T3), Treg IL-2 dependence (R1), help-pool=Treg-precursor coupling (H2),
Th cap∝CD8 (H3), the ± stroma-sign identifiability hazard (K1; cB explicitly
*cleared* the growth core on sign-correctness — compatible: correct form, fragile
to identify). [Th subsets (H1), LOX cross-linking (F4), and self-referential
C_max (K2/cC-A1) moved up — see *Third re-adjudication*.]

**Other single-pass, kept (2nd re-adjudication):** GVAX injection-site recruitment
saturation `K/(K+APC+mAPC)` never reaches zero / no hard cap above capacity
(m2-A-GVAX-03); no CCR7/CCL19-21 lymphatic-migration biology — tumor→LN DC egress
is a bare first-order `k_APC_mig` (m2-B-DC-01); M2→M1 repolarization uses an
*unsaturated linear* `k_IFNg_response × IFNg` (no Hill, fragile near the clamp;
cC-A7 — relates to the retired-`IFNg_50` reparameterization); Treg IL-10 cites an
unverifiable 2025 paper as a quantitative anchor (m2-A-MAC-02; cf. the
no-fabricated-citations rule); apCAF→Treg tolerogenic node mechanistically
contested/data-thin (cA-F5, Elyada 2019 vs Huang 2022).

---

## Cross-check additions (2026-06-03 re-adjudication)

A second read of all seven passes against the tiers above surfaced findings the
first reconciliation dropped. The flux finding (now promoted to mid-tier above)
is the headline: a **4-of-7** finding — both xhigh runs included — that the
reconciliation itself initially missed.

- **GM-CSF drives DC *maturation* (wrong biological signal).** cA-G1 (High);
  x1-GVAX-B01 sibling (no DAMP/type-I-IFN licensing of GVAX maturation beyond
  GM-CSF). **Distinct from V3** (which is the GM-CSF *unit/volume* bug): the doc
  recorded the magnitude bug but dropped the wrong-mediator point. Maturation
  should be DAMP/CD40L/IFN-licensed, not GM-CSF-gated (`J_mature_ID ∝
  H_GMCSF_ID`). Pairs with the CD40L-licensing consensus row.
- **Single generic `TGFb_50` shared across Th→Treg *and* M1→M2.** cB-F12 (Low),
  cB-only. Verified: the parameter's own Notes read "Th-to-Treg differentiation /
  M1-to-M2 polarization"; used at `cytokine_tcell_module.m:124` and
  `macrophage_module.m:208`. Outlier vs the model's otherwise context-specific
  TGFβ EC50 family (`TGFb_50_Teff/Th_exh/NK/CAF_act/col_sec/IL1R1`).
- **Collagen secretion `(1−φ_collagen)²` is symmetric about φ=1** → secretion
  *reappears* for φ>1. m2-A-FIB-02, m2-only. Verified
  `fibroblast_module_enhanced.m:634`. Couples to **V2** (collagen 10× too high
  pushes φ toward/over the packing limit) — trace with the φ-collagen cluster.
- **`H_vasc` denominator uses `V_T.K` (a carrying-capacity *cell count*) as a
  vascular-volume proxy.** m2-A-CARRY-03, m2-only. Questions the construction of
  the gate that is the #1 consensus finding, not just its asymmetric application.
- **Cytokine unit/volume inconsistency is broader than GM-CSF.** m2-A-CYT-02
  (soluble-cytokine sources mix amount with volume-omitted degradation),
  m2-A-CCL5-01 (CCL5 amount/conc). The dim-check (action item 2) should sweep
  *all* cytokine source/deg reactions, not just GM-CSF.

**Lower-tier (single-pass, kept for completeness):** antigen *release* multiplied
by `n_clones` (m1-A4, High per m1, possibly compensated by the TCR module's clone
division — never adjudicated here); catalytic/unconserved GVAX antigen transfer,
mcDC2 not consumed → unbounded cDC1 maturation (m1-A11, **distinct** from the
captured moDC→mcDC1 lineage double-count); `H_APC_Treg` saturated by construction
at default counts (m1-A20, sibling of V4); NK killing `×(1+H_IL12_NK)` with no
Emax ceiling (m2-A-NK-02); iCAF IL-6 feedback uses IL-6 as its own driver /
LIF-proxy collapse (m2-A-FIB-04); CXCL12 source attribution contradicts species
notes (m2-A-ECM-01); signal-2/costim not required for activation, no anergy
branch (cA-D3); five additive exhaustion routes (cA-C3 — *contested*: cB and cC
both cleared the partition; disagreement worth noting).

---

## Second re-adjudication (2026-06-03, independent)

A third read (independent extraction of all seven finding inventories, cross-checked
against the tiers) added the following and corrected a few citations. Same lesson as
the first cross-check: re-adjudicate the ensemble.

**Promoted / newly tabulated:**
- **`C_cap0=1.7e9` unanchored floor (V13)** — 2-pass (m2-A-CMAX-02, x2-TUM-01/TUM-03),
  entirely absent from the first synthesis despite being a top-relevance growth-core
  parameter and the actual cause of V6's regrowth. Cleanest in-doc evidence for the
  doc's own thesis.
- **Exhausted-CD8 irreversibility / no reinvigoration** — was prose-only in headline
  #2; now a mid-tier row (cA-C4, cC-C4, x1-CD8-B01).
- **M2/TAM no direct CD8 suppression (cA-M3)** — distinct from the abundance arm;
  added to mid-tier.

**Citation / count corrections:**
- `A_cell`-vs-`A_APC` is **3-pass** (m1-A13, m2, x1), was tabulated as 2.
- Negative-source pattern also caught by m1-A21 and x1-OBS-01 (added).
- antigen-clearance-funnel row's `x2(TH-01)` cite was **wrong** (see *Things a pass
  got wrong*); row is cA+cC.

**Dead-code beyond the 6-param consensus row** (all m1, confirmed in source): `H_IL10_M2`
rule defined but the M1→M2 reaction uses an inline IL-10 Hill (m1-C4); legacy aggregate
`f_cDC1`/`APC0_T`/`APC0_LN` superseded by split-cDC subtype params (m1-C5); Th trafficking
reuses `q_Treg_*` parameter names (m1-A25). Fold into the action-item-1 dead-param sweep.

---

## Third re-adjudication (2026-06-03, independent — full re-extraction)

A third independent read (complete finding-inventory extraction of all seven passes,
cross-checked against the tiers) found one in-table error plus a few
undercounts/omissions. Same lesson a third time: re-adjudicate the ensemble.

**Corrected in place (factual error):**
- **The HA/IFP mid-tier row mis-cited `m2-B-CAF-01`.** That finding is *"No explicit
  LOX/crosslinking state"* (`mechanism_audit_gpt5/response_20260603_075123.md:1716`,
  summary-table row confirms), **not** hyaluronan/IFP. Fixed: HA/IFP is 3-pass
  (cA-F3, m1-B6, x1-CAF-B01); **LOX cross-linking is 2-pass (cA-F4 + m2-B-CAF-01)**
  and is now its own mid-tier row, removed from the cA-unique singletons. (m2 has no
  HA/IFP finding at all.)

**Promoted / newly tabulated:**
- **Self-referential / tumor-slaved `C_max`** — now a mid-tier growth-core row
  (cA-F1/K2 + cC-A1). `cC-A1` independently raised the self-referential-capacity
  point and was previously **uncredited**; the doc had collapsed it into the
  cA-unique "K1/K2" singleton. Distinct from V13/`C_cap0` but in the same growth-core
  cluster — both say "the carrying capacity is not an independent set-point." cA-F1
  adds the specific biological miss (near-fixed CAF:cancer ratio, wrong for
  stroma-dominant PDAC).
- **cA-T2 — constant `k_d` cancer death; no crowding/hypoxia/nutrient-scaled death**
  (no necrotic-core mechanism) — added to backlog (action item 4). The doc affirmed
  "T2 stands fully" in Headline #3 but never tiered it; **V1 (hypoxia module dead)
  strengthens it** — there is genuinely no stress-scaled tumor death anywhere in the
  assembled model.

**Pass-count corrections:**
- **Th subsets (no Th1/Th2/Th17) is 2-pass** (cA-H1 + m1-B3), was listed cA-unique.
- **IL-6 EC50 note≠value is 2-pass** (x2-A-IL6NOTE-01 + x1-OBS-02 `IL6_50_MDSC`),
  was tabulated as x2-only.

**Minor singletons added (low value, completeness):** m2-A-MAC-01 (IL-12 source
comment "mAPC secretion" omits cDC2 / uses only `mcDC1` — stale note, partly
by-design per CLAUDE.md); m2-A-OBS-01 (body-only, absent from m2's own summary table —
a general "comments/citations overstate quantitative support" sweep, the umbrella
over the scattered note≠value items: `f_col_basal`, `K_apCAF_Treg`, IL-6 EC50,
`IL6_50_MDSC`).

**Net effect on the action list:** unchanged. No missed *verified bug* (V1–V13
complete). The adds are one backlog mechanism (T2), one growth-core row that
reinforces the existing V13 cluster, and bookkeeping; the LOX mis-citation was the
only outright error.

---

## Things a pass got wrong (don't propagate)

- **cC:** `hypoxia_module` "wired" — **false**, it's dead code (V1).
- **m1:** `K_C2_recruit` "note says half-maximal cancer cell number" — the note is
  only a citation; the magnitude point holds but the comment-contradiction framing
  doesn't.
- **x1:** Th_exh "PD-1/Treg/ECM routes absent, contradicting mirror comment" —
  **overstated**; Th_exh has chronic-antigen + TGFβ routes (`Th_module.m:93-99`),
  i.e. 3 of CD8's 5 routes by design. Not a clean bug.
- **x2 / TH-01:** `Th_exh` cleared by generic `k_cell_clear` rather than a dedicated
  `k_Th_exh_death` — **by design**, the deliberate inverse of the CD8_exh fix
  (CLAUDE.md: CD8_exh got the purpose-built `k_CD8_exh_death`; Th_exh decay stays on
  `k_cell_clear`). Not a bug. (NB: the mid-tier antigen-clearance-funnel row
  previously mis-cited this as `x2(TH-01)`; corrected — that row is cA+cC only.)
- **m2 / A-CD8-01:** baseline exhaustion ×(1-H_PD1) "lets anti-PD1 increase
  exhaustion" — this is the deliberate avoid-double-count partition cC explicitly
  deemed sound. Contested, likely not a bug.

---

## Prioritized action list

> **Status (2026-06-03, `feature/audit-cleanup`):** the zero-behavior-change
> subset of item 1 has landed — see *Cleanup-branch resolutions* below. The
> behaviour-changing items (V7 MDSC, `H_vasc`, IL-10/ArgI signs) and the
> value corrections (V10/V11) are deferred to their own traced branches.

> **⚠ How to adjudicate a "value too high/low vs note/lit" item (V2/V10/V11/…)
> — a 3-gate checklist, in order. Most of these are false positives.**
> 1. **Is the param submodel-anchored?** Grep `notes/calibration/submodel_priors.yaml`
>    (and `calibration_targets/submodel_targets/`). If it has an entry, the CSV/.m
>    default is **shadowed** — SBI uses the submodel posterior, so editing the CSV
>    is a *no-op*. The real question becomes "is the submodel target right?" (data
>    question), not "fix the value." Use `exp(mu)` to read the posterior median
>    (`marginal.median` underflows to 0 for tiny lognormals).
> 2. **Did the audit compare the right quantity?** A "10× over lit" flag is often
>    a unit/definition mismatch: maximal vs basal rate, dimer vs monomer, total vs
>    secreted, per-cell vs per-mass. Reconcile the param's *definition* against what
>    the cited measurement actually reports before believing the ratio.
> 3. **Only if it passes 1–2 (genuinely unanchored + right quantity):** re-center
>    the prior median on the parameter's own *literature value* (both
>    `parameters_PDAC.m` and `pdac_priors.csv`), then *check reachability* — does
>    σ keep the target observable's range reachable in the tail? If yes, any
>    residual observable gap is a finding for SBI to arbitrate. **NEVER pick the
>    value that makes a calibration observable land on target — that is prior
>    tweaking** (the tell: your justification cites the target's median/CI rather
>    than the parameter's measured value).
>
> **Worked example — V2 collagen secretion (every gate fired):** gate 1 — both
> `k_col_myCAF_sec` and `f_col_basal` are anchored to Illsley 2000
> (`submodel_priors.yaml`), so the CSV edit was a no-op; gate 2 — `k_col_myCAF_sec`
> is the TGFβ-*maximal* rate while the "1.7–9.3 pg/cell/day" lit is *basal*
> (`k·f_col_basal`), and the posterior (k≈4e-8 · f_col_basal≈0.25 = 10 pg/cell/day
> basal) matches Illsley. The audit's 10× evaporated at gates 1–2; no value change
> was warranted. The hazard that surfaced it: tracing at CSV defaults instead of
> the **submodel overlay** (see `iterative_model_debugging.md` §"trace baseline ≠
> SBI sampling baseline"). See memory `feedback_literature_anchor_not_observable_fit`.

**1 — Fix now (verified, low-risk, mostly mechanical):**
- `hypoxia_module` dead (V1): assemble it or delete it — PD-L1/VEGF/M2 hypoxia
  mechanisms you may assume exist currently **don't**. **[DONE — deleted.**
  Also discovered `metabolism_module` is a dead *pair* with it (Warburg/glucose/
  lactate; never assembled, and its `params.*` are defined nowhere — would crash
  if wired in) and deleted it too.]
- MDSC string-rewrite no-op (V7): replace substring insertion with a named
  intermediate (`R_CD8_kill_C1`) referenced by reaction, Rule 5, and antigen source.
  *[deferred — behaviour change, own branch + trace]*
- `H_vasc` symmetry (consensus): apply the shared vascular gate to every
  blood→tumor extravasation term; keep chemokine gates subset-specific.
  *[deferred — behaviour change]*
- IL-10 / ArgI sign fixes (consensus): change `…*H_IL10_Treg` and `…*H_ArgI_Treg`
  from required multiplicative gates to additive `(a + b·H)` amplifiers.
  **[RESOLVED 2026-06-04, `feature/consensus-hvasc-symmetry` — the two halves
  diverged once adjudicated against their anchors:**
  - **ArgI (#4) — REAL BUG, FIXED additive.** `k_Th_to_Treg` is anchored to
    Davidson 2007 (TGFβ+IL-2 iTreg induction, **arginase-FREE**, 83% Foxp3+), so
    the calibrated rate is the arginase-free *floor*. The old `…*H_ArgI_Treg`
    (H<1 always) suppressed conversion *below* the anchored rate AND made arginase
    required. New form `k_Th_to_Treg·Th·H_TGFb·(1 + Emax_ArgI_Treg·H_ArgI_Treg)`:
    TGFβ floor preserved, arginase amplifies above it. New weakly-ID param
    `Emax_ArgI_Treg` (lognormal median 0.75, σ1.0; `derivedFrom={}`); submodel
    anchor queued in `reconciliation_targets.csv`.
  - **IL-10 (#5) — FALSE POSITIVE, kept multiplicative.** `k_Treg_CD8_exh` is
    one of *five* CD8→CD8_exh routes (`Teff_module.m:234-253`); the other four are
    IL-10-independent, so the gate doesn't make CD8 exhaustion IL-10-dependent
    overall. Its anchor (Sawant 2019 Fig 3d) defines it at *saturating* IL-10/IL-35
    (WT, H→1); the Treg-cytokine double-KO collapses exhaustion 52.6%→0.1% (~basal)
    **while CTLA-4/contact machinery stay intact** → the IL-10-independent Treg
    floor measures ~0, so additive `(a+(1-a)·H)` would just recover the gate.
    No-change; rationale documented in `macrophage_module.m`. Residual: model has
    no IL-35 (H_IL10_Treg is a lumped IL-10/IL-35 proxy) — refinement, not a bug.]
- GVAX antigen → `H_P1` (consensus #2). **[RESOLVED 2026-06-04,
  `feature/consensus-hvasc-symmetry`.** Vaccine antigen now feeds the shared
  endosomal pMHC pool: new reaction `null → V_e.P1` at
  `k_GVAX_present·cell·(V_ID.P1_GVAX/V_ID)·V_e` in `gvax_module.m` (a copy of the
  tumor-uptake source `k_up·cell·V_T.P·V_e` with vaccine antigen swapped in), so
  GVAX raises `H_P1` and strengthens CD8/CD4 priming instead of only adding DC
  count. New param `k_GVAX_present` (median 14.4 = `k_up`, lognormal σ1.0,
  `derivedFrom={}`); no GM-CSF gate (depot concentration + DC-count step already
  carry the dose dependence — avoids double-count). Anchor queued in
  `reconciliation_targets.csv`.
  ADDENDUM (2026-06-04, re-audit vs the #8 single-source-file failure mode): GVAX
  antigen was NOT fully decoupled from CD8 priming pre-fix — it fed priming via two
  COUNT routes: (1) direct depot-maturation→migration to `V_LN.mcDC1`/`mcDC2`, and
  (2) cDC1 cross-licensing `V_LN.cDC1→V_LN.mcDC1` at `k_cDC1_Ag_transfer·cDC1·mcDC2`
  (Ferris 2022, `gvax_module.m:344`). The #2 framing ("count, not load") still holds:
  both raise the mcDC1 COUNT (the cross-licensing rate keys off mcDC2 count, not
  `P1_GVAX` concentration); `P1_GVAX` itself only reached {depot maturation Hill,
  degradation→null, consumption→null} and never `V_e.P1`/`H_P1` (verified). So unlike
  #7 (where I wrongly claimed "zero Th→CD8 coupling" while the IL-2 help arm existed),
  #2's claim was correctly scoped. WATCH at SBI: `H_P1` now multiplies the cross-
  licensed `mcDC1` too, so GVAX→CD8 priming compounds across count (×2 routes) and load
  — `k_GVAX_present` ↔ `k_cDC1_Ag_transfer` may trade off / over-boost; distinct
  count-vs-load axes, not a hard double-count.]
- All M2/TAM via M1 / no monocyte→M2 (consensus #3). **[RESOLVED 2026-06-04,
  `feature/consensus-hvasc-symmetry` — sub-finding (a) only; (b) resident TAM
  deferred.** Monocyte recruitment now splits between M1 and M2 fates AT ENTRY by
  the local milieu, so monocytes in a suppressive tumor differentiate directly to
  M2-like TAM without transiting M1 (Movahedi 2010, Franklin 2014). The single
  `null → Mac_M1` door became two flux-conserving doors gated by `(1 − phi_M2_skew)`
  and `phi_M2_skew`, where `phi_M2_skew = (H_TGFb + H_IL10_M2 + H_IL6_M2)/3` is the
  *same* averaged drive now lifted into a named repeatedAssignment and reused by the
  `Mac_M1 → Mac_M2` polarization reaction. **Zero new parameters**; total flux
  unchanged so the Chen-2015 `k_Mac_rec` (pan-CD68) and `k_Mac_death`/`k_M2_pol`
  anchors are preserved exactly. Honest caveat: degenerate with `k_M2_pol` at the
  *static* diagnosis snapshot; payoff is dynamic/perturbation fidelity (M2 source
  ∝ recruitment×milieu, not just M1×polarization). **(b) resident self-renewing
  TAM NOT added** — `k_renew`+`M_cap` are non-identifiable without a CCR2/CSF1R
  knockout scenario (degenerate with `k_Mac_rec` at SS); documented as a known
  limitation for a future perturbation-scenario sprint.]
- No CD4 help / CD40L licensing of cDC1 (consensus #7). **[RESOLVED 2026-06-04,
  `feature/consensus-hvasc-symmetry`.** CORRECTION (2026-06-04): an EARLIER framing
  here said CD8 priming was "100% CD4-help-independent / zero Th coupling" — that is
  WRONG. CD4 help has two arms and the IL-2 arm ALREADY existed: activated Th secrete
  IL-2 (`cytokine_tcell_module.m:142`, `k_IL2_sec·V_LN.aTh → V_LN.IL2`) which drives
  the CD8 division BURST (`N_aT = … + N_IL2_CD8·V_LN.IL2/(IL2_50+V_LN.IL2)`). What was
  genuinely MISSING is the second arm — CD40L LICENSING of cDC1 (raises priming
  rate/quality), with no CD40/CD40L anywhere in the model (verified). #7 adds only that
  arm (textbook three-cell model: Bennett/Schoenberger/Ridge 1998; cDC1-specific Ferris
  2020). NOT a duplicate of the IL-2 arm: different output (rate via `H_CD4_help` vs
  burst via `N_aT`), different Th pool (`V_LN.Th` vs `V_LN.aTh`); biologically help does
  both. Added a help multiplier
  `H_CD4_help` on **both** halves of the CD8 priming pair (mcDC1 branch only; the
  Th/mcDC2 branch is untouched — helpers are the help). Form is an additive
  amplifier with a help-independent floor, mirroring the ArgI #4 fix:
  `H_CD4_help = f_help_indep + (1−f_help_indep)·V_LN.Th/(V_LN.Th+Th_50_help)`.
  `f_help_indep` = residual innate DAMP/IL-12 cross-priming floor (~0.2, PDAC
  innate-poor); `Th_50_help` = half-max LN-helper density (cell-count PLACEHOLDER
  1e5, must be re-centered on simulated `V_LN.Th` at the end-of-session trace or
  the Hill pins inert). Anchor-safe: `k_T_activation_per_APC` (Miller-2004 help-
  agnostic scanning rate) is untouched; the multiplier only sets the productively-
  licensed fraction. Declared in `Teff_module.m` (default 1 fallback), rule in
  `Th_module.m` (owns `V_LN.Th`; mirrors the `H_IL6_M2` cross-module pattern since
  Teff@67 runs before Th@88). 2 new weakly-ID params + extraction notes queued in
  `reconciliation_targets.csv`. **Watch at SBI:** steeper cold-tumor CD8 priming
  (antigen now hits priming directly via `H_P1` AND indirectly via Th→help) —
  bounded by the floor + Hill saturation (no runaway), but nudges the known cd8_fc
  near-miss; (b) resident-TAM-style "required gate" rejected for the same floor
  reason as #5.]
- No Treg CTLA-4 trans-endocytosis of DC costim (consensus #8). **[DEFERRED +
  DOCUMENTED 2026-06-04, `feature/consensus-hvasc-symmetry`. Premise corrected on
  inspection.** The finding read as "costim is frozen," but it is NOT: `H_CD28_APC`
  is a live 0→1 CD28–CD80/CD86 synapse-occupancy Hill (`PDAC_model.sbml:5238`
  assignmentRule, built by `checkpoint_module(CD8,APC)`; the `0.1` in `simbio_init.m`
  is only the initial value). The CD8↔APC priming synapse already models CD28–CD80
  competition and the priming CD8's **own** CTLA-4 (CTLA4_CD80, PDL1_CD80_CTLA4),
  plus aCTLA4/aPDL1 drug binding. The genuine residual gap is narrower: Tregs — the
  dominant agents of CD80/86 trans-endocytosis (Qureshi 2011) — are **excluded** from
  the synapse (checkpoint_module header states this explicitly). Modeling it faithfully
  means a `V_LN.Treg`-dependent depletion sink on the DC B7 **supply**
  (`APC_CD80_total`/`APC_CD86_total`), flowing through the existing synapse — NOT a Hill
  multiplier (would collide with the assignmentRule). **Deferred** (Med severity):
  invasive surgery on the most detailed module, overlaps the anti-CTLA-4 PK, and the
  costim axis is already dynamic/checkpoint-aware — a refinement, not a core hole.
  Limitation documented in `checkpoint_module.m` header. **Lesson:** characterized
  `H_CD28_APC` from `simbio_init.m` alone; the rule lives in `checkpoint_module` and
  the compiled SBML — verify against the compiled model, not a single source file
  (cf. memory `feedback_grep_before_claiming_missing`, `feedback_check_renderer_before_assuming_format`).]
- Antigen release misses macrophage/NK killing (consensus #6). **[RESOLVED 2026-06-04,
  `feature/consensus-hvasc-symmetry`.** Verified the real bug: the antigen source
  (`null→V_T.P`, rate from `antigen_rate.m`) string-matched ONLY `k_C_Tcell_eff` (CTL
  killing) and ran at assembly BEFORE macrophage/NK modules, so mac (`k_M1_phago`) and
  NK (`k_NK_kill`) killing released DAMPs (via `R_Tcell`→`H_DAMP`, which DID include
  them) but, inconsistently, NO antigen. Fix: `antigen_rate.m` now builds the source as
  `n_clones·P_Ci·R_Tcell` — referencing the model-wide killing accumulator `R_Tcell`
  BY NAME. `R_Tcell` already sums death+therapy+CTL+mac+NK (each module appends), so
  this is COMPLETE (adds the missing mac+NK antigen flux), CONSISTENT with the DAMP arm
  (same `R_Tcell`), and ORDER-ROBUST (by-name reference resolves against the fully-
  appended rule at sim time — no assembly-order dependence, no string-match). The
  realized-rate fidelity is preserved: `R_Tcell`'s CTL term is `k_C_Tcell_eff·C1` (=the
  old matched reaction rate, incl. suppression), and the mac/NK appends carry their own
  `(1-H_Mac_C)(1-H_IL10_phago)` / NK suppression. Behaviour change (more antigen when
  mac/NK kill → higher `H_P1` → more priming) — lands in the end-of-session parity/trace
  gate. Single-cancer (C1) exact; multi-cancer would need per-clone `R_Tcell_Ci`
  (documented in `antigen_rate.m`). The brittle `model_rules(5)` magic-index pattern
  (and siblings 1–4) is split out to GitHub issue #231 for a separate by-name-lookup
  refactor — NOT fixed here. Sibling V7 (MDSC `*(1-H_PD1_C1)` not in `R_Tcell`) remains
  separately deferred; #6 doesn't worsen it (antigen now tracks `R_Tcell` consistently).]
- Note/value corrections: `f_col_basal` (V10), `K_apCAF_Treg` (V11), CCL2
  annotation, dead params (V-tier) — plus `H_IL10_M2`, legacy `f_cDC1`/`APC0_T`/
  `APC0_LN`, and the `q_Treg_*`-named Th transport params (2nd re-adjudication).
  **[CCL2 annotation + dead params DONE; V10/V11 deferred — value changes.]**

### Cleanup-branch resolutions (`feature/audit-cleanup`)

Zero-behavior-change tier. Diagnosis-state evolve is **byte-identical** pre/post
(md5 unchanged); baseline + clinical MATLAB↔C++ parity pass; the 3 residual
parity failures (365d default-IC `t=0.17` interpolation noise; GVAX-depot
`V_ID.GVAX_cells` at t=6.97) are **pre-existing on `main`**, in species the
cleanup never touches.

- **Deleted dead modules:** `hypoxia_module.m` (V1) **and** `metabolism_module.m`
  (a dead pair — neither assembled; the metabolism module's `params.*` are
  defined nowhere). No assembled module consumes their outputs (`HIF`,
  `VEGF_norm_50`, `H_lac_M2`, lactate, glucose).
- **Removed 6 verified-dead params/rules** (none SBI-varied, none observed, none
  consumed by any rate): `K_T_C`, `k_Th_act`, `k_CD8_act`, `k_C_CD8`, `N_aT0`,
  `H_IL10_M2` (M1→M2 IL-10 drive is inlined in the polarization rate). Also the
  dead `H_APC = 'H_mAPC'` local in `Teff_module`, and `H_mAPC` itself (rule +
  the `simbio_init.m` param declaration) — back-compat not needed.
- **CCL2 annotation** corrected (rate is `k_CCL2_sec*C_total`, cancer-only; the
  "MDSC + cancer" comment was wrong). [2026-06-04 follow-up: the LIVE reaction is
  `MDSC_module.m:68` (runs before macrophage), already corrected and confirmed in the
  compiled SBML. The stale "MDSC + cancer" annotation persisted in the GUARDED
  FALLBACK dupe at `macrophage_module.m:113` (try/catch, never assembled because MDSC
  creates CCL2 first) — that copy kept making the finding *look* open on a grep; now
  synced to match. No behaviour change.]
- **Doc claims rejected by verification:** `f_cDC1` is **live** in
  `set_healthy_populations.m` (kept); `APC0_T`/`APC0_LN` already gone (no-op);
  `q_Treg_*` Th-transport reuse is a design question (Th shares Treg trafficking
  rates), not dead code — deferred, not removed.

**2 — MATLAB dim-check (your `simbio_dim_check_first` rule): [DONE — 2026-06-03]**
- **GM-CSF units (V3): REFUTED.** Resolved by reading the *generated* code rather
  than re-running MATLAB (codegen is exported from SimBiology's dimensional
  analysis, so it is the faithful record of what UnitConversion did). The
  GMCSF production flux is `ReactionFlux290 = k_GMCSF_prod * V_ID.GVAX_cells *
  V_ID` (`ODE_system.cpp:3274`) — the `* V_ID` that the audit thought was
  "omitted" is inserted by SimBiology (because GMCSF is an **amount** species
  fed a **concentration-rate** constant) and replicated by codegen. Downstream
  Hill divides back (`:2552`). No 10⁴×; magnitude ≈ 1 nM at dose (~340× EC50).
- **Cytokine sweep: all consistent.** Codegen integrates *every* species as an
  internal **amount** (e.g. `V_T.IL10` internal unit `nanomolarity·mL`,
  `:2196`). So the concentration-species cytokines (IL10/IL12/TGFb/CCL5/CCL2/
  IFNg/IL6/IL1) need **no** volume factor in their secretion flux
  (`k_sec·cells` is already amount/day) and the amount-species GMCSF needs the
  `·V_ID` it gets. Both conventions reach amount/time consistently. No
  amount-vs-concentration bug anywhere in the cytokine sources. The
  negative-capable TGFβ source (V8) is a *missing-degradation* issue, not a
  unit issue — kept in tier 3.
- **`k_IFNg_Tsec` (the #223 "10⁵× low" concern) is NOT in this tier.** It is a
  *parameter-value* question, not a unit bug: `2e-13 nmol/cell/day ≈ 120 IFN-γ
  molecules/cell/day`, which looks low vs single-cell secretion (~10³–10⁵
  molecules over hours), but the flux is unit-consistent. So #223 is **no
  longer gated by V3** — it needs a value re-anchor (and the `IFNg_50` vs
  `k_IFNg_response` reconciliation), tracked under tier 4, decoupled from the
  dim-check.

> **General principle (resolves the whole "unit bug" class).** SimBiology does
> *all* unit conversion at build time; an ill-formed reaction is *rejected*, not
> silently mis-scaled. So if the MATLAB model builds and `evolve_to_diagnosis`
> runs (it does), the exported SBML is unit-correct **by construction**, and the
> C++ codegen — generated *from* that SBML — inherits the same conversions
> (the `·V_ID` on GMCSF is the visible fingerprint). **`make parity` holding is
> the end-to-end proof.** Therefore every audit finding of the form "reaction
> rate has the wrong units / omits a volume factor" (V3, m2-A-CYT-02,
> A-CCL5-01) is a false positive produced by reading a reaction string in
> isolation. Real bugs in this neighborhood are *value* errors (wrong magnitude
> for a correctly-dimensioned constant, e.g. `k_IFNg_Tsec`) or *structural*
> errors (a missing reaction, e.g. V8's absent TGFβ degradation) — neither of
> which a unit re-derivation would surface.

**3 — Trace before touching (interacting, hit live calibration targets):**
- collagen 10× (V2) + V_T packing (V9) + `f_col_basal` (V10) + collagen-secretion
  `(1−φ)²` symmetry (m2-A-FIB-02) — all converge on `stromal_fraction` /
  φ_collagen. **WORKED 2026-06-03 on `feature/collagen-cluster`; outcome below.**
  - **V2 REFUTED, V10 shadowed/data-anchored** (see verified-bug table) — both
    `k_col_myCAF_sec`/`f_col_basal` are Illsley-2000-anchored; the "10×" was
    maximal-vs-basal. Edits reverted; no value change shipped.
  - **m2-A-FIB-02 logistic damper KEPT** (the only surviving change on the
    branch): `(1−φ)²` → `(1 − φ/phi_col_max)`, `phi_col_max=0.5` placeholder.
    Inert at the diagnosis attractor (φ≈0.13 ≪ 0.5; the two forms agree to ~2%),
    so it's a *post-therapy / high-myCAF scar* bound — prevents the quadratic
    form's drift toward φ→1 under sustained myCAF expansion. `phi_col_max` queued
    for submodel extraction in `notes/reconciliation_targets.csv`. Its decisive
    longterm-scenario scar trace is still the open validation. (This supersedes
    the stale `feature/collagen-logistic` #224 branch, which was pre-cleanup and
    re-carried deleted dead modules.)
  - **V9 DEFERRED** — `stromal_fraction` is within CI [0.424–0.863] at the SBI
    baseline (0.75); the documented `(1−φ)` packing factor isn't needed to rescue
    it and carries an observable-numerator-consistency wrinkle. Revisit only if a
    joint-reachability pass shows stromal_fraction binding.
  - **Real residual (for SBI, not a value fix):** collagen-content fold-change
    ≈24 at the SBI baseline vs target ~10. Secretion *and* degradation
    (`k_col_deg`, `k_MMP_M2`) are both data-anchored, so this is a content-target
    *tension* (matches the tension-note `stromal × collagen1` conflict), possibly
    structurally unreachable — quantify in the joint-reachability pass.
- clonal-burst double-count (V12) — likely entangled with the GVAX→CD8 fold-change
  soft spot.
- `H_DAMP` saturation (V4), `K_C2_recruit` switch-point (V5).
- 0.01-cell regrowth floor (V6) **+ `C_cap0=1.7e9` ungated floor (V13)** — fix
  together: the regrowth hazard is the *interaction* of the fractional-cell reset
  with the ungated capacity headroom, not the event alone. Mind the deliberate
  `tumor_fold` role of `C_cap0` — the move is to anchor/PPC-calibrate it and gate
  by tumor presence, not to remove it.

**4 — Backlog (missing biological richness):** NK→cDC1/XCL1, CD4-help licensing,
monocyte→M2 / efferocytosis, Treg IL-2 dependence, CTLA-4 trans-endocytosis,
latent-TGFβ loop, hyaluronan/IFP, LOX cross-linking, crowding/hypoxia-scaled
cancer death (cA-T2 — now load-bearing: V1 confirms no hypoxia death anywhere in
the assembled model), Th subsets, memory compartment, immunoediting.
- **IFN-γ→myCAF→iCAF Poisson-niche reprogramming** — branch
  `feature/subtype-stroma-ifng` (tip `ea8c272`, tag `wip/subtype-stroma-ifng-2b`),
  issue #223. A therapy-responsive stromal lever (CD8 infiltration reprograms
  myCAF→iCAF) using a Poisson-coverage niche cytokine model instead of well-mixed.
  **Currently inert**: depends on action item #2 (the `k_IFNg_Tsec` is ~10⁵× below
  single-cell IFN-γ secretion — same unit class as V3/m2-A-CYT-02 — so niche IFN-γ
  is fM not pM and the Hill ≈ 0). Also reintroduces an IFN-γ EC50 Hill
  (`IFNg_50_myCAF`) after `IFNg_50` was deliberately retired for `k_IFNg_response`;
  reconcile before resuming. Sequence: action item #2 → CAF cluster (item #3)
  stabilizes → EC50-vs-coverage decision → rebase + `make refresh-all` + SBI.

---

## Method note (for the next audit)

The cross-model pass added the most *because* it was decorrelated from Claude AND
did rigorous magnitude/assembly checks (it caught the dead hypoxia module by
reading the assembly script — a cross-check the Claude passes skipped). The
empirical lesson, now across seven passes: **ensemble and verify**; don't chase a
single "perfect" run. `xhigh` is worth its ~$0.25 premium over `medium` for the
extra magnitude/note-contradiction catches, but a fifth pass of any kind has low
marginal yield — candidate generation is saturated; the remaining work is
adjudication (traces, dim-checks) on the verified-bug tier above.
