# Ranked Model Additions for the PDAC QSP Model

*Based on qualitative gaps identified in the feedback loop topology analysis (`feedback_loop_analysis_results.md`, Section 9.2) and their impact on the feature-based transition analysis (Idea 28 in `model_interrogation_ideas.md`).*

---

## Ranking Criteria

Each addition is scored on four axes:

- **Topological impact:** Does this close a feedback loop, create a new one, or change the sign/gain of existing loops? Additions that close open loops or connect currently disconnected subsystems rank highest.
- **Clinical relevance for PDAC:** Does this address a known failure mode of PDAC immunotherapy (checkpoint blockade failure, stromal barrier, antigen presentation deficiency)?
- **Connection to transition analysis:** Does this addition create or sharpen qualitative transitions (Idea 28) that the current model cannot exhibit?
- **Feasibility:** How many new species, reactions, and parameters are needed? Can this be implemented as a module without restructuring existing code?

---

## Implementation Audit (Feb 2026)

Code review of the assembled model (module load order in `immune_oncology_model_PDAC.m`) revealed that several mechanisms exist in individual modules but are non-functional after assembly. The macrophage module aggressively rewrites APC dynamics at assembly time, and a stale parameter name from Phase 6 breaks antigen release coupling.

### Bugs and disconnections

| Mechanism | Module where defined | Status in assembled model | Root cause |
|-----------|---------------------|--------------------------|------------|
| Killing-dependent antigen release | `antigen_rate.m:29` | **BROKEN** — T-cell killing contributes zero antigen | `antigen_rate.m` searches for `k_C_CD8` in reaction rates, but Phase 6 reparameterization changed killing to use `k_C_Tcell_eff`. Search finds nothing; `R_T` defaults to `0*cell/day`. |
| DAMP-mediated APC maturation | `APC_module.m:55,92-94` | **DELETED** — species `c`, params `DAMPs`, `k_c`, `c50`, `c0` all removed | `macrophage_module.m:222-255` replaces APC maturation with `k_APC_mat*V_T.APC*H_IL12*(1-H_IL10)`, then deletes the cytokine `c` species and all DAMP-related parameters. |
| `R_Tcell` (Rule 5) | `simbio_init.m:155-157` | **VESTIGIAL** — computed (accumulates CD8 + macrophage killing) but nothing reads it | Was used by the DAMP release reaction (`R_Tcell*DAMPs`), which is deleted by macrophage module. |
| CCL2-driven APC recruitment | Described in changelog (9e22186, Feb 9) | **NOT IN CODE** — `k_APC_recruit_T` and `CCL2_50_APC` don't exist | APC recruitment still uses relaxation dynamics: `k_APC_death*(APC0_T*V_T-V_T.APC)`. Changelog entry may describe planned work or a different branch. |

### PDAC-specific APC maturation problem

The current intratumoral APC maturation formula (set by `macrophage_module.m:228`):

```matlab
k_APC_mat * V_T.APC * H_IL12 * (1 - H_IL10)
```

creates a **chicken-and-egg problem** in PDAC's immunologically cold TME:
- IL-12 comes from mAPCs (`k_IL12_sec*V_T.mAPC`) and M1 macrophages (`k_IL12_Msec*V_T.Mac_M1`)
- But you need IL-12 to mature APCs into mAPCs
- M1→M2 repolarization requires IL-12 or IFNg, both scarce in a cold TME
- Result: in a cold baseline, intratumoral APC maturation is near-zero with no way to bootstrap

The GVAX injection site is unaffected — its maturation (`J_mature_ID`, `gvax_module.m:174`) depends on GM-CSF + antigen, not IL-12. But endogenous intratumoral immune activation cannot self-start.

**Recommended fix**: restore a DAMP/danger signal term using OR logic with IL-12, add TGFb inhibition:

```matlab
% H_DAMP proportional to tumor cell death rate (use R_Tcell, currently vestigial)
% OR logic: either DAMPs or IL-12 can drive maturation; both inhibited by IL-10 and TGFb
k_APC_mat * V_T.APC * (1 - (1-H_DAMP)*(1-H_IL12)) * (1-H_IL10) * (1-H_TGFb_APC)
```

This:
- Restores the bootstrap (tumor death → DAMPs → APC maturation → antigen presentation → T cell priming → more killing)
- Keeps IL-12 positive feedback from the existing activated immune system
- Makes `R_Tcell` functional again (currently vestigial)
- Adds TGFb inhibition of APC maturation, missing but important for PDAC's TGFb-rich stroma (Batlle & Massague 2019)
- Preserves IL-10 inhibition already present

### Other PDAC-specific issues identified

1. **~~No TGFb inhibition of APC maturation.~~** [IMPLEMENTED — commit 9579f11] TGFb inhibition `*(1-H_TGFb_APC)` added to APC maturation formula in `APC_module.m:82`.

2. **~~ECM does not impede APC migration.~~** [IMPLEMENTED] Added `H_ECM_APC_mig` Hill function (ECM_level/(ECM_50_APC_mig+ECM_level)) to both APC migration (`k_APC_mig*V_T.mAPC*(1-H_ECM_APC_mig)`) and APC recruitment. `f_ECM_50_APC_mig=0.12` (12% of ECM_max, higher than T cell 6% — DCs use podosome/MMP-dependent migration).

3. **~~No tumor-derived CXCL12.~~** [IMPLEMENTED] Added `k_CXCL12_sec_cancer` parameter (5e-11 nM·L/(cell·day)) and reaction `null -> V_T.CXCL12` at rate `k_CXCL12_sec_cancer*C_total` in `fibroblast_module_enhanced.m`. Makes T cell exclusion partially tumor-autonomous.

4. **~~APC recruitment uses relaxation dynamics.~~** [IMPLEMENTED] Split relaxation into separate recruitment (`k_APC_death*APC0_T*V_T*(1-H_ECM_APC_mig)`) and death (`k_APC_death*V_T.APC`) reactions in `APC_module.m`. New equilibrium: `APC_eq = APC0_T*V_T*(1-H_ECM_APC_mig)`. Identical to original at zero ECM.

---

## Rank 1: Close the Cancer Immunity Cycle (Gaps 1 + 2)

**What's missing.** The most important positive feedback loop in immuno-oncology — tumor killing → antigen release → APC maturation → T cell priming → trafficking → more killing — does not appear as a coherent loop. The model has all the pieces (CD8 killing in `Teff_module.m`, antigen processing in `antigen_module.m`, APC maturation in `APC_module.m`, T cell priming in `TCR_module.m`) but they don't form a closed cycle in the feedback loop analysis. Additionally, C1 (tumor cells) is absent from all biology-only feedback loops — it's a passive target rather than an active participant.

**What to add.**

1. **Killing-dependent antigen release.** [STATUS: **BROKEN** — mechanism exists in `antigen_rate.m` but search string `k_C_CD8` is stale after Phase 6 reparameterization. One-line fix: change `k_C_CD8` → `k_C_Tcell_eff` at `antigen_rate.m:29`.] When CD8 T cells kill C1 cells (producing C_x dead cells), some fraction of intracellular antigen (P1) should be released into the extracellular space. Currently, C_x accumulates and is cleared, but no antigen is liberated. The new reaction:

       C1 death → P1 release (proportional to killing rate × C1 × CD8 interactions)

   This creates the edge: **C1 death → P1 → APC uptake → mAPC → T cell priming → CD8 → C1 killing**, closing the adaptive immunity positive feedback loop.

2. **Tumor cell cytokine/chemokine production.** [STATUS: **PARTIALLY DONE** — TGFb baseline drive exists in `fibroblast_module_enhanced.m`; CCL2 secretion by cancer cells exists in `macrophage_module.m:99` (`k_CCL2_sec*C_total`). **Remaining gap**: CXCL12 is only produced by aPSCs, not tumor cells.] C1 currently produces only c_vas (angiogenic factors). Real PDAC tumor cells also secrete:
   - **TGFb** (immunosuppressive) — creates edge: C1 → TGFb → immunosuppressive cascade
   - **CCL2** (monocyte recruitment) — creates edge: C1 → CCL2 → macrophage/MDSC recruitment
   - **CXCL12** (T cell exclusion) — currently produced only by aPSC; adding C1 as a source strengthens the exclusion mechanism

   These close C1 into the immunosuppressive feedback loops, making tumor burden a driver of suppression rather than just a readout.

3. **DAMP-mediated APC activation.** [STATUS: **DELETED** — `APC_module.m` adds this mechanism via cytokine `c` and `DAMPs` parameter, but `macrophage_module.m:222-255` replaces APC maturation with IL-12-driven formula, then deletes `c`, `DAMPs`, `k_c`, `c50`, `c0`. See Implementation Audit above for recommended fix using OR logic with IL-12.] Tumor cell death (especially necrotic/immunogenic death) releases DAMPs that activate immature APCs independently of antigen processing. A simple implementation: C_x (dead tumor cells) drives APC maturation at a rate proportional to the death rate. This creates a second, faster path through the immunity cycle that bypasses the slow antigen-processing steps.

**Topological impact.** This is the highest-impact addition because it closes *the* central positive feedback loop of cancer immunology. Currently, immunotherapy in the model works by removing brakes (anti-PD-1) or providing an exogenous kick (GVAX). With a closed immunity cycle, immunotherapy can create a *self-sustaining* response — the hallmark of durable clinical benefit.

**Impact on transition analysis (Idea 28).** The immune activation threshold (Transition 3, transcritical analog) becomes sharper and more meaningful. Currently, the model lacks the amplification mechanism that makes immune activation self-sustaining. With the immunity cycle closed, there is a genuine positive feedback loop whose gain determines whether a perturbation (GVAX, checkpoint blockade) triggers a self-amplifying cascade or decays. The threshold for this cascade is the most clinically important qualitative transition in the model.

**Feasibility.** Low complexity. No new species needed — P1, C_x, APC, mAPC all exist. Requires 2-3 new reactions and 3-5 new parameters (antigen release rate per killed cell, DAMP activation rate, C1 cytokine secretion rates). Can be implemented as additions to `cancer_module.m` and `antigen_module.m`.

**Literature.** Chen & Mellman (2013, "Oncology meets immunology: the cancer-immunity cycle"); Galluzzi et al. (2017, immunogenic cell death); Binnewies et al. (2018, PDAC immune evasion mechanisms).

---

## Rank 2: CAF Heterogeneity — iCAF/myCAF Split (Gap 4)

**What's missing.** Real PDAC CAFs have at least two functionally distinct subtypes:

- **Inflammatory CAFs (iCAFs):** IL6-producing, located distal to tumor cells, driven by IL1/JAK-STAT signaling. iCAFs promote MDSC recruitment, M2 polarization, and systemic inflammation.
- **Myofibroblastic CAFs (myCAFs):** ECM-producing, located adjacent to tumor cells, driven by TGFb signaling. myCAFs build the physical stromal barrier that excludes T cells.

The current model has a single aPSC state that produces both IL6 and ECM. This conflates two opposing therapeutic targets: iCAFs are harmful (drive immunosuppression) while myCAFs may be protective (physically restrain tumor growth — the Ozdemir et al. 2014 paradox).

**What to add.**

Split `aPSC` into two species: `iCAF` and `myCAF`, both derived from `qPSC` activation.

- **qPSC → iCAF:** Driven by IL1 (or a proxy cytokine; could use IL6 as a self-amplifying loop). iCAFs produce IL6 and CCL2.
- **qPSC → myCAF:** Driven by TGFb. myCAFs produce ECM and CXCL12.
- **iCAF ↔ myCAF interconversion:** TGFb pushes iCAF → myCAF (consistent with Biffi et al. 2019). This creates a competition for the qPSC pool — the balance between iCAF and myCAF depends on the IL1/TGFb ratio in the microenvironment.

**Topological impact.** This splits the current fibroblast loops (which already have 5-6 decade gain variability) into two distinct circuits:

- An **immunosuppressive circuit**: iCAF → IL6 → MDSC → ArgI → T cell suppression
- A **barrier circuit**: myCAF → ECM → T cell exclusion

These have different therapeutic implications. Targeting iCAFs (JAK inhibitors) would reduce immunosuppression without removing the physical barrier. Targeting myCAFs (anti-TGFb) would reduce the barrier but might paradoxically release tumor cells from physical confinement (the Ozdemir paradox). The model currently cannot distinguish these effects.

**Impact on transition analysis.** The desmoplastic irreversibility transition (Transition 6) becomes richer. With iCAF/myCAF split, you can sweep TGFb and observe whether the stroma transitions from iCAF-dominated (immunosuppressive but physically permeable) to myCAF-dominated (physically barrier-forming but less immunosuppressive). This transition has direct implications for stromal targeting strategy selection — the phase diagram of IL1 × TGFb would map which stromal phenotype dominates.

**Feasibility.** Moderate complexity. Adds 1 new species (split aPSC into iCAF + myCAF), modifies the activation reactions, and redistributes existing cytokine production. Requires 4-6 new parameters (interconversion rates, phenotype-specific secretion rates). The existing `fibroblast_module_enhanced.m` provides the scaffold.

**Literature.** Biffi et al. (2019, iCAF vs myCAF in PDAC); Ohlund et al. (2017, CAF heterogeneity); Ozdemir et al. (2014, myofibroblast depletion accelerates PDAC); Elyada et al. (2019, single-cell CAF subtypes in PDAC).

---

## Rank 3: Hypoxia–HIF–VEGF Feedback (Gap 3)

**What's missing.** PDAC is among the most hypoxic solid tumors (median pO2 ~2.7 mmHg vs ~50 mmHg in normal pancreas). Hypoxia drives a multi-arm positive feedback loop:

1. **Hypoxia → HIF-1α → VEGF → aberrant vasculature → more hypoxia** (vascular positive feedback)
2. **Hypoxia → HIF-1α → PD-L1 upregulation** (adaptive resistance, independent of IFNg)
3. **Hypoxia → HIF-1α → M2 macrophage polarization** (immunosuppression)
4. **Hypoxia → metabolic shift → lactate accumulation → T cell dysfunction** (connects to Gap 5)

The model already has `c_vas` (VEGF-like angiogenic factor) and `K` (vascular carrying capacity), so there is a hook for the vascular arm. But there is no oxygen tension, no HIF signaling, and VEGF does not feed back onto immune cells.

**What to add.**

1. **Oxygen tension species** (`pO2`): Determined by the balance of vascular supply (`K`) and metabolic demand (C1 + immune cells). Low pO2 = hypoxia.
2. **HIF-1α activity** (or a dimensionless "hypoxia index"): Activated at low pO2. Drives VEGF production, PD-L1 upregulation, and M2 polarization.
3. **VEGF → vascular normalization/aberration:** Connect existing `c_vas` and `K` dynamics to oxygen delivery. High VEGF → high K but aberrant (leaky, poorly functional) → low pO2 delivery per unit K.

**Topological impact.** Creates an entirely new positive feedback loop (hypoxia → VEGF → aberrant vasculature → more hypoxia) and connects it to existing immunosuppressive circuits. HIF-driven PD-L1 upregulation adds a second, IFNg-independent source of checkpoint resistance — this matters because anti-PD-1 would be less effective against constitutive (hypoxia-driven) PD-L1 than against adaptive (IFNg-driven) PD-L1.

**Impact on transition analysis.** The response threshold (Transition 1) becomes dependent on oxygenation. A well-vascularized tumor might be above the immune activation threshold, while a hypoxic tumor of the same size might be below it — because hypoxia simultaneously upregulates PD-L1 and polarizes macrophages toward M2. This creates a new axis in the phase diagram (Transition 8): TGFb × pO2 would reveal whether oxygenation and TGFb are redundant or synergistic immunosuppressive mechanisms.

**Feasibility.** Moderate-high complexity. Adds 2-3 new species (pO2 or hypoxia index, HIF activity, possibly lactate as a bridge to Gap 5), modifies existing VEGF and vascular dynamics, and adds HIF-dependent terms to PD-L1 expression and macrophage polarization. Requires 6-10 new parameters. Could be implemented as a standalone `hypoxia_module.m`.

**Literature.** Koong et al. (2000, PDAC hypoxia measurements); Semenza (2012, HIF and cancer); Noman et al. (2014, HIF-1α → PD-L1); Jain (2014, vascular normalization hypothesis).

---

## Rank 4: NK Cells (Gap 6, partial)

**What's missing.** Natural killer cells provide antigen-independent innate killing of tumor cells. In PDAC, NK cell function is suppressed by TGFb, IL-10, and MDSC-derived factors — but NK cells remain an important innate surveillance mechanism and a target of emerging therapies (anti-NKG2A, IL-15 superagonists, NK cell engagers).

**What to add.**

1. **NK cell species** in tumor and peripheral compartments (`V_T.NK`, `V_P.NK`)
2. **NK killing of C1:** Contact-dependent, modulated by NKG2D ligand expression on tumor cells (stress-induced) and inhibited by MHC-I expression.
3. **TGFb/IL-10 suppression of NK function:** Connects NK cells to existing immunosuppressive cytokine network.
4. **NK-derived IFNg:** NK cells produce IFNg upon tumor contact, feeding into existing macrophage polarization circuits.

**Topological impact.** Creates a second, antigen-independent killing loop alongside CD8 T cells. This is important because it provides a killing mechanism that does not require antigen presentation or T cell priming — it can respond to tumor cells that have downregulated MHC-I (a common immune evasion mechanism not currently in the model). NK-derived IFNg also creates a new entry point into the Th self-liberation loop.

**Impact on transition analysis.** NK cells create a "floor" of immune pressure that exists even when the adaptive immune system is suppressed. This could change the character of the immune activation threshold (Transition 3): instead of a sharp on/off switch for adaptive immunity, there would be a basal level of NK-mediated control with a separate threshold for adaptive amplification on top of it. The feature sweep of TGFb might show two thresholds — one where NK killing becomes insufficient and one where adaptive immunity fails — rather than a single transition.

**Feasibility.** Moderate complexity. Adds 2 species, ~5 reactions (trafficking, killing, IFNg production, TGFb/IL-10 suppression, death), ~8 parameters. Can be a standalone `NK_module.m`.

**Literature.** Peng et al. (2021, NK cells in PDAC); Lim et al. (2017, TGFb suppression of NK cells); Andre et al. (2018, anti-NKG2A in cancer).

---

## Rank 5: Metabolic Competition — Glucose/Lactate (Gap 5)

**What's missing.** PDAC tumor cells are highly glycolytic (Warburg effect), consuming glucose and producing lactate. Both create immunosuppressive conditions:

- **Glucose depletion:** T cells require glucose for activation, proliferation, and effector function. In glucose-poor environments, T cells shift to a quiescent/anergic state.
- **Lactate accumulation:** Acidifies the microenvironment (pH ~6.5-6.8 in PDAC), directly inhibiting T cell cytotoxicity and IFNg production, and promoting M2 macrophage polarization.

**What to add.**

1. **Glucose species** (`V_T.glucose`): Supplied by vasculature (K-dependent), consumed by C1 (proportional to growth rate and cell number) and immune cells (proportional to activation state).
2. **Lactate species** (`V_T.lactate`): Produced by C1 (proportional to glucose consumption), cleared by vasculature (K-dependent).
3. **Glucose-dependent T cell function:** CD8 and Th effector functions (killing, cytokine production) are multiplied by a Hill function of glucose availability. Below a glucose threshold, T cells become functionally impaired.
4. **Lactate-driven M2 polarization:** Lactate promotes M2 macrophage polarization independently of TGFb/IL-10, adding a metabolic immunosuppression axis.

**Topological impact.** Creates a new positive feedback loop: **C1 growth → glucose consumption → T cell impairment → reduced killing → more C1 growth.** This is a tumor-immune competition loop that operates through resource depletion rather than cytokine signaling. It also connects vascular dynamics (K) to immune function through nutrient delivery, creating a bridge between the angiogenesis subsystem and immune dynamics.

**Impact on transition analysis.** Adds a metabolic dimension to the phase diagram. The immune activation threshold (Transition 3) becomes dependent on tumor size — larger tumors consume more glucose, creating a stronger metabolic barrier to immune activation. This could explain why immunotherapy works better in smaller tumors (lower metabolic competition) and creates a tumor-size-dependent qualitative transition.

**Feasibility.** Moderate-high complexity. Adds 2 species, modifies multiple existing rate laws (T cell killing, macrophage polarization, T cell proliferation), and requires careful parameterization of glucose consumption/production rates. Requires 8-12 new parameters. The vascular dynamics (`K`, `c_vas`) provide the supply-side hook. Could be a `metabolism_module.m`.

**Literature.** Chang et al. (2015, glucose competition in tumors); Brand et al. (2016, lactate and T cell function); Ho et al. (2015, phosphoenolpyruvate and T cell function); Halbrook et al. (2023, PDAC metabolism review).

---

## Rank 6: Dendritic Cell Subtypes — cDC1 vs cDC2 (Gap 6, partial)

**What's missing.** The model has a single APC type that handles both antigen uptake and T cell priming. Real dendritic cells have functionally distinct subtypes:

- **cDC1 (BATF3+):** Specialized for cross-presentation of tumor antigens to CD8 T cells. Critical for anti-tumor immunity. Rare in PDAC tumors.
- **cDC2 (IRF4+):** Present antigens to CD4 T helper cells. More abundant but less critical for cytotoxic responses.

In PDAC, cDC1 scarcity is a major barrier to anti-tumor immunity. The tumor actively excludes or suppresses cDC1s through beta-catenin signaling and lipid accumulation.

**What to add.**

Split `APC/mAPC` into `cDC1/cDC2` with distinct functions:
- **cDC1:** Cross-presents to CD8 T cells, produces IL-12, recruited by XCL1 (from NK cells — synergy with Rank 4). Suppressed by IL-10 and TGFb.
- **cDC2:** Presents to CD4 Th cells, produces IL-6 and IL-23. Less affected by immunosuppressive cytokines.

**Topological impact.** Creates a bottleneck in the cancer immunity cycle (Rank 1): even if antigen is released by tumor killing, effective CD8 priming requires cDC1 cross-presentation. If cDC1s are scarce or suppressed, the immunity cycle cannot close. This makes cDC1 abundance a gatekeeping variable for the immune activation threshold.

**Impact on transition analysis.** The immune activation threshold (Transition 3) becomes cDC1-dependent. The feature sweep of cDC1 recruitment rate would reveal whether there is a critical cDC1 density below which the immunity cycle cannot engage — a distinct threshold from the macrophage polarization threshold (M1/M2) or the TGFb threshold.

**Feasibility.** Moderate complexity. Splits existing APC species into two subtypes, modifies T cell priming reactions to route through the appropriate DC subtype. Requires 4-6 new parameters (subtype-specific migration, maturation, and antigen presentation rates). Depends on Rank 1 being implemented first (closed immunity cycle) for full benefit.

**Literature.** Hildner et al. (2008, BATF3 DCs essential for cross-priming); Broz et al. (2014, cDC1 in tumor immunity); Binnewies et al. (2019, cDC1 scarcity in non-responsive tumors); Lin et al. (2020, cDC1 in PDAC).

---

## Rank 6b: IFNg-Driven T Cell Chemotaxis — CXCL9/CXCL10 Loop

**What's missing.** T cell recruitment to the tumor is currently driven purely by tumor size (`C_total^2/(C_total^2 + Kc_rec)`) and modulated negatively by CXCL12 exclusion. There is no positive, inflammation-dependent signal for T cell trafficking. In reality, the distinction between "immune-hot" and "immune-cold" tumors — the single most important predictor of immunotherapy response — is largely driven by IFNg-induced chemokines:

- **CXCL9 (MIG) and CXCL10 (IP-10):** Produced by tumor cells, macrophages, and stromal cells in response to IFNg (via JAK-STAT1). These are the dominant CXCR3 ligands that recruit activated CD8 T cells and NK cells to the tumor.
- **Positive feedback loop:** T cells → IFNg → CXCL9/10 → CXCR3-mediated T cell recruitment → more T cells → more IFNg. This makes immune infiltration self-reinforcing once it begins.

Without this loop, the model's T cell infiltration is a passive, size-dependent process. The model can distinguish "primed vs unprimed" (via the cancer immunity cycle, Rank 1) but cannot distinguish "infiltrated vs excluded" as separate stable states. Anti-PD-1 response predictions will underestimate the positive feedback where checkpoint blockade → more killing → more IFNg → more CXCL9/10 → more T cell recruitment.

**What to add.**

1. **CXCL9/10 species** (`V_T.CXCL9`, lumped as single species representing total CXCR3 ligands): Produced by tumor cells, M1 macrophages, and cDC1s in response to IFNg. Degraded at first order.
2. **IFNg-dependent CXCL9/10 production:** `k_CXCL9_sec * (C_total + V_T.Mac_M1 + V_T.mcDC1) * H_IFNg_CXCL9` where `H_IFNg_CXCL9 = V_T.IFNg / (IFNg_50_CXCL9 + V_T.IFNg)`.
3. **CXCL9/10-dependent T cell recruitment:** Multiply CD8 (and Th) tumor entry rates by `(1 + H_CXCL9_Trec)` where `H_CXCL9_Trec = V_T.CXCL9 / (CXCL9_50_Trec + V_T.CXCL9)`. This means baseline recruitment (size-dependent) is unchanged, but CXCL9/10 can up to double it. The balance between CXCL9/10 attraction and CXCL12 exclusion determines net infiltration.
4. **NK recruitment boost:** CXCL9/10 also recruit NK cells via CXCR3. Modify NK tumor entry similarly.

**Topological impact.** Creates the trafficking-level positive feedback loop that complements the priming-level loop (Rank 1). Together, these create two nested positive feedback loops:
- **Inner (priming) loop:** killing → antigen → DAMP → APC maturation → T cell priming → more T cells
- **Outer (trafficking) loop:** T cells in tumor → IFNg → CXCL9/10 → more T cell recruitment → more IFNg

The outer loop controls whether primed T cells actually reach the tumor. A tumor with high CXCL12 and low CXCL9/10 can have a fully primed adaptive immune system in the lymph node that never infiltrates — a clinically recognized scenario in PDAC ("immune-excluded" phenotype).

This also creates a natural antagonism between CXCL9/10 (attraction) and CXCL12 (exclusion), producing a chemokine balance that determines the infiltration phenotype. The balance is influenced by:
- IFNg levels (driven by Th, CD8, NK cells) → CXCL9/10
- myCAF density → CXCL12
- TGFb → suppresses IFNg-producing cells → reduces CXCL9/10

**Impact on transition analysis.** The immune activation threshold (Transition 3) splits into two distinct thresholds:
1. **Priming threshold:** Can the immunity cycle generate enough primed T cells? (Already captured by Rank 1)
2. **Infiltration threshold:** Can enough primed T cells overcome CXCL12 exclusion via CXCL9/10 recruitment? (New)

These thresholds can be independently modulated: a tumor with high TGFb might fail at priming, while a tumor with high myCAF/CXCL12 but intact priming might fail at infiltration. This maps to the clinically observed "immune-desert" vs "immune-excluded" phenotypes, which have different therapeutic implications (the former needs priming help like GVAX; the latter needs stromal remodeling like anti-CXCR4).

**Feasibility.** Low complexity. Adds 1 species (CXCL9/10 lumped), modifies existing T cell and NK recruitment reactions at assembly time. Requires 3-4 new parameters (CXCL9/10 secretion rate, degradation rate, EC50 for T cell recruitment, EC50 for IFNg induction). Can be a standalone `chemotaxis_module.m` or added to existing modules.

**Literature.** Mikucki et al. (2015, CXCR3 required for T cell infiltration of tumors, PMID: 26056112); Peng et al. (2015, IFNg/CXCL9 axis in anti-PD-1 response); Dangaj et al. (2019, CXCL9 defines T cell-inflamed tumors, PMID: 30728497); Spranger et al. (2017, T cell exclusion mechanisms in non-inflamed tumors); Feig et al. (2013, CXCL12 vs CXCL9/10 balance in PDAC, PMID: 24264993).

---

## Rank 7: B Cells and Tertiary Lymphoid Structures (Gap 6, partial)

**What's missing.** B cells and organized tertiary lymphoid structures (TLS) are increasingly recognized as positive prognostic factors in PDAC. TLS-positive PDAC tumors have better outcomes across treatment modalities.

- **B cells:** Produce antibodies that can opsonize tumor cells for phagocytosis/ADCC (links to macrophages and potential NK cell addition). Regulatory B cells (Bregs) produce IL-10 and TGFb.
- **TLS:** Organized lymphoid aggregates within the tumor that provide local antigen presentation and T cell priming, bypassing the need for trafficking to draining lymph nodes.

**What to add.**

1. **B cell species** (`V_T.Bcell`, `V_LN.Bcell`): Activated by antigen-presenting cDC2s, produce antibodies.
2. **Antibody species** (`V_T.IgG`): Opsonizes tumor cells, enhancing phagocytosis (existing `phagocytosis_module.m`) and ADCC (if NK cells are added per Rank 4).
3. **TLS as a local priming compartment:** A simplified additional "lymphoid" compartment within the tumor that allows local T cell priming without trafficking to V_LN. TLS formation driven by CXCL13 (produced by activated B cells and follicular DCs).

**Topological impact.** Creates an alternative, local path through the cancer immunity cycle that does not require lymph node trafficking. This short-circuits the long multi-compartment loop (tumor → LN → peripheral → tumor) with a local loop (tumor killing → antigen → local TLS priming → CD8 expansion → killing). The local loop would be faster but weaker (fewer APCs, less co-stimulation).

**Impact on transition analysis.** TLS presence could create a second immune activation threshold — a lower bar for local immune engagement that does not require the full systemic immunity cycle. Patients with TLS would have a broader basin of attraction for the immune-active state, making them easier to tip with immunotherapy.

**Feasibility.** High complexity. Adds 3-5 new species, a potential new compartment (TLS), and requires interaction with both the APC/DC system and T cell priming. This is the most architecturally complex addition and should be considered only after Ranks 1 and 6 are implemented. Requires 10-15 new parameters.

**Literature.** Helmink et al. (2020, B cells and TLS in immunotherapy response); Cabrita et al. (2020, TLS in cancer immunotherapy); Castino et al. (2016, TLS in PDAC prognosis); Schumacher & Thommen (2022, TLS review).

---

## Summary Table

| Rank | Addition | New Species | New Params | Loops Closed/Created | Key Transition Affected |
|------|----------|-------------|------------|---------------------|------------------------|
| 1 | Cancer immunity cycle | 0 | 3-5 | Closes the central adaptive immunity loop | Transition 3 (immune activation threshold) |
| 2 | iCAF/myCAF split | 1 | 4-6 | Splits fibroblast loops into immunosuppressive vs barrier circuits | Transition 6 (desmoplastic irreversibility) |
| 3 | Hypoxia–HIF–VEGF | 2-3 | 6-10 | Creates vascular positive feedback + HIF-driven immunosuppression | Transition 1 (response threshold), new phase axis |
| 4 | NK cells | 2 | ~8 | Creates antigen-independent innate killing loop | Transition 3 (adds basal immune pressure floor) |
| 5 | Glucose/lactate | 2 | 8-12 | Creates metabolic competition loop (tumor vs immune) | Transition 3 (size-dependent immune threshold) |
| 6 | cDC1/cDC2 split | 2 | 4-6 | Creates cross-presentation bottleneck in immunity cycle | Transition 3 (cDC1-dependent immune activation) |
| 6b | CXCL9/10 T cell chemotaxis | 1 | 3-4 | Creates trafficking-level positive feedback (IFNg→CXCL9→T cell recruitment) | Transition 3 (infiltration threshold, hot vs cold) |
| 7 | B cells + TLS | 3-5 | 10-15 | Creates local immunity cycle bypass | Transition 3 (local vs systemic immune activation) |

---

## Recommended Implementation Order

**Phase 1 (immediate, high impact, low complexity):**
- Rank 1: Close the cancer immunity cycle. This requires no new species and transforms the model's qualitative behavior by enabling self-sustaining immune responses.

**Phase 2 (near-term, moderate complexity):**
- Rank 2: iCAF/myCAF split. This directly enables the stromal targeting predictions (Idea 8 in `model_interrogation_ideas.md`) and sharpens the desmoplastic irreversibility transition.
- Rank 4: NK cells. This adds innate killing and complements the closed immunity cycle with an antigen-independent arm.

**Phase 3 (medium-term, requires careful parameterization):**
- Rank 3: Hypoxia. This creates an entirely new signaling axis and requires integration with existing vascular dynamics.
- Rank 5: Metabolic competition. This adds a resource-based immunosuppression mechanism orthogonal to the cytokine-based mechanisms already in the model.

**Phase 4 (long-term, depends on earlier additions):**
- Rank 6: DC subtypes. Maximum value only after the immunity cycle (Rank 1) is closed.
- Rank 7: B cells/TLS. Architecturally complex, depends on Ranks 1 and 6.

---

## Guiding Principle

Each addition should be validated against the feature-based transition analysis (Idea 28) before and after implementation. The question is not just "does the addition make the model more realistic?" but "does it create, sharpen, or move a qualitative transition that matters clinically?" An addition that changes quantitative outputs without affecting the transition landscape is low-priority regardless of biological realism. An addition that creates a new qualitative transition (e.g., the metabolic threshold for immune activation) or sharpens an existing one (e.g., the immunity cycle making the immune activation threshold crisper) is high-priority even if it adds only modest quantitative accuracy.

⏺ Excellent research. Here's the comparison between our CSV values and what the literature says:                                                       
  ┌──────────────────┬───────────────────┬─────────────────────────┬─────────────────────────────┐
  │    Population    │  Our CSV median   │   Literature estimate   │           Status            │
  ├──────────────────┼───────────────────┼─────────────────────────┼─────────────────────────────┤
  │ CD8+ density     │ 34,831 cells/mm³  │ 5,000–7,000 cells/mm³   │ ~5–7x too high              │                                                            
  ├──────────────────┼───────────────────┼─────────────────────────┼─────────────────────────────┤
  │ Treg density     │ 2,416 cells/mm³   │ 750–1,000 cells/mm³     │ ~2.5–3x too high            │                                                            
  ├──────────────────┼───────────────────┼─────────────────────────┼─────────────────────────────┤                                                          
  │ Th density       │ 8,028 cells/mm³   │ 1,000–1,500 cells/mm³   │ ~5–8x too high              │                                                            
  ├──────────────────┼───────────────────┼─────────────────────────┼─────────────────────────────┤                                                            
  │ MDSC density     │ 12,789 cells/mm³  │ 1,500–5,000 cells/mm³   │ ~3–8x too high              │                                                            
  ├──────────────────┼───────────────────┼─────────────────────────┼─────────────────────────────┤                                                            
  │ TAM density      │ 8,747 cells/mm³   │ 10,000–25,000 cells/mm³ │ Reasonable (low end)        │                                                            
  ├──────────────────┼───────────────────┼─────────────────────────┼─────────────────────────────┤                                                            
  │ Cancer density   │ 376,310 cells/mm³ │ 20,000–50,000 cells/mm³ │ ~8–19x too high             │                                                            
  ├──────────────────┼───────────────────┼─────────────────────────┼─────────────────────────────┤                                                            
  │ CD8/Treg ratio   │ 4.2               │ 1.5–3.5                 │ Slightly high but plausible │                                                            
  ├──────────────────┼───────────────────┼─────────────────────────┼─────────────────────────────┤                                                            
  │ CD4/CD8 ratio    │ 2.017             │ 0.8–2.0                 │ Reasonable                  │
  ├──────────────────┼───────────────────┼─────────────────────────┼─────────────────────────────┤                                                            
  │ Stromal fraction │ 0.55              │ 0.70–0.75               │ A bit low                   │                                                            
  └──────────────────┴───────────────────┴─────────────────────────┴─────────────────────────────┘                                                            
  The densities are systematically inflated — all of them by roughly the same factor (~5–10x). This suggests a systematic conversion error in how these values
   were originally derived (e.g., using cells/mm² directly as cells/mm³ without the section thickness correction, or using a density assumption that's off).

  The ratios are actually more consistent with literature than the densities are, which makes sense — ratio errors cancel out when numerator and denominator
  are inflated by the same factor.

  Given this, what do you want to do? Two options:

  1. Fix the densities to match literature (~5-10x reduction) and keep the ratios roughly as-is (they'll be naturally consistent at the lower densities)
  2. Leave them for now since these are calibration targets that get updated when we run SBI anyway — the model will produce whatever it produces at
  diagnosis, and we'll compare
