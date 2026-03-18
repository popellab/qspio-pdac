# Fibroblast Module Parameter Audit

Date: 2025-03-18

Comprehensive audit of all parameters in `fibroblast_module_enhanced.m`. For each: current value, whether it has a submodel target, whether it's in `pdac_priors.csv`, and calibration status.

**All fibroblast params are now in `pdac_priors.csv`.** As of this audit, the 16 previously-fixed params (cell volumes, degradation rates, IL-1 pathway, TGFb_50 splits) were added. `collagen_base` and `collagen_MW` were removed from both the model and priors (dead parameters).

**Priors CSV reverted to base values.** An autouse pytest fixture (`tests/conftest.py`) and module-level call in `workflows/obed_workflow.py` were silently overwriting `pdac_priors.csv` with submodel target posteriors on every run. Both removed. The CSV now holds original literature defaults matching `parameters_PDAC.m`. Submodel target posteriors live in the YAML files and should be composed at SBI runtime.

---

## Parameters WITH Submodel Targets (10 params, all DONE)

| Parameter | Value | Units | Target Source | Contraction |
|-----------|-------|-------|---------------|-------------|
| `d_pore_ref` | 3.5→4.0 | μm | Wolf 2013 (Fig 1D, 4-pt power law) | 0.53 |
| `phi_col_ref` | 0.12→0.13 | dimensionless | Wolf 2013 + Rubiano 2018 (shared) | 0.69 |
| `d_crit_T` | 2.3→3.97 | μm | Wolf 2013 (Fig 7A, filter transmigration) | 0.97 |
| `n_pore` | 4→8.27 | dimensionless | Wolf 2013 (Fig 7A, 3-pt Hill fit) | 0.86 |
| `E_ref` | 1.0→0.91 | dimensionless | Rubiano 2018 (normal pancreas SSM) | 0.80 |
| `n_stiff` | 1.8→1.65 | dimensionless | Rubiano 2018 (collagen gel power law) | 0.34 |
| `k_col_myCAF_sec` | 5e-9→1.3e-8 | mg/(cell·day) | Illsley 2000 (OHpro HPLC) | 0.68 |
| `f_col_basal` | 0.5→0.566 | dimensionless | Illsley 2000 (TGFb fold-change) | 0.34 |
| `k_col_deg` | 0.007→0.0038 | 1/day | Decaris 2015 (hepatic collagen FSR) | 0.99 |
| `f_stroma_max` | 3.0→1.44 | dimensionless | Torphy 2018 (autopsy stromal fraction) | 0.80 |

---

## Parameters WITHOUT Submodel Targets — In Priors

These are varied by SBI but have no literature-derived submodel constraint. Ordered by calibration priority.

### Priority 1: CAF interconversion + activation (unblocked by IL-1 addition)

| Parameter | Value | Units | σ | Notes |
|-----------|-------|-------|---|-------|
| `k_iCAF_to_myCAF` | 0.1 | 1/day | 1.0 | Biffi 2019 qualitative only. ~24-48h myofibroblast timescale. |
| `k_myCAF_to_iCAF` | 0.05 | 1/day | 0.7 | Biffi 2019 qualitative only. |
| `k_psc_activation_myCAF` | 0.4 | 1/day | 1.0 | Fitted heuristically. |
| `k_psc_activation_iCAF` | 0.2 | 1/day | 1.0 | Base rate before IL-6 amplification. |
| `k_psc_activation_apCAF` | 0.01 | 1/day | 1.0 | Elyada 2019 apCAF ~2-5%. |

**Target data:** Elyada 2019 KPC flow cytometry iCAF:myCAF:apCAF = 44:45:10. Constrains steady-state ratios jointly. Need PDF.

### Priority 2: Coupled equilibrium params

| Parameter | Value | Units | σ | Notes |
|-----------|-------|-------|---|-------|
| `K_stiff_niche` | 1e5 | cell | 1.0 | Max CAFs sustained by stiff ECM alone. Theoretical, no direct data. |
| `k_stroma_support` | 1.0 | dimensionless | 0.7 | Stromal support of cancer carrying capacity. Rhim 2014/Ozdemir 2014. |
| `phi_col_50_Kmax` | 2.0 | dimensionless | 0.7 | Intentionally >1 (stroma depletion paradox). |

**Target data:** Stromal fraction at diagnosis (Torphy 2018 median=0.74, Vendittelli 2024 median=0.85). These constrain the equilibrium outcome of cancer+CAF+collagen dynamics jointly. f_stroma_max already extracted; remaining params need equilibrium submodel target.

### Priority 3: Immune-dependent ECM degradation

| Parameter | Value | Units | σ | Notes |
|-----------|-------|-------|---|-------|
| `k_MMP_M1` | 1e-8 | mL/(cell·day) | 1.2 | No literature constraint. Enables GVAX stroma remodeling. |

**Target data:** Needs paired pre/post therapy biopsy collagen + immune infiltration data. FOLFIRINOX pre/post most available; Zheng 2022 if stromal fraction measured.

### Priority 4: CAF proliferation rates

| Parameter | Value | Units | σ | Notes |
|-----------|-------|-------|---|-------|
| `k_myCAF_prolif` | 0.15 | 1/day | 1.0 | Inherited from k_apsc_prolif. No subtype-specific data. |
| `k_iCAF_prolif` | 0.10 | 1/day | 1.0 | Set slightly lower than myCAF. |
| `k_apCAF_prolif` | 0.05 | 1/day | 1.0 | Elyada 2019 apCAF fraction maintained by low proliferation. |

**Target data:** Stellate cell / fibroblast proliferation assays (BrdU/Ki67). Haber 1999 PSC proliferation with PDGF. Ki67 staining in KPC tumors by CAF subtype.

### Priority 5: Mechanosensing thresholds

| Parameter | Value | Units | σ | Notes |
|-----------|-------|-------|---|-------|
| `E_50_Texh` | 4.0 | dimensionless | 0.7 | T cell exhaustion vs substrate stiffness. No direct data. |
| `E_50_fib` | 5.0 | dimensionless | 0.7 | YAP/TAZ activation threshold. Liu 2015 candidate. |

**Target data:** Liu 2015 (YAP nuclear translocation vs stiffness in fibroblasts). Dupont 2011 (YAP/TAZ as mechanotransducers). For T cells: Saitakis 2017 (T cell activation vs substrate stiffness).

### Priority 6: PSC encounter / homeostasis

| Parameter | Value | Units | σ | Notes |
|-----------|-------|-------|---|-------|
| `k_psc_encounter` | 1e6 | cell/(mL·day) | 1.0 | Sudo 2009 PSC density 145±9.38 cells/0.785mm². |
| `k_psc_const` | 2e6 | cell/mL | 1.0 | Normal pancreas PSC density. |

**Target data:** Sudo 2009 (PMID: 19289585) PSC density in normal vs chronic pancreatitis pancreas. Could extract as SubmodelTarget if quantitative density data available.

### Priority 7: CAF death rates

| Parameter | Value | Units | σ | Notes |
|-----------|-------|-------|---|-------|
| `k_qpsc_death` | 0.0165 | 1/day | 0.5 | Hao 2015 PMID: 25225370 |
| `k_iCAF_death` | 0.0165 | 1/day | 0.5 | Same source, all subtypes identical. |
| `k_myCAF_death` | 0.0165 | 1/day | 0.5 | Same source. |
| `k_apCAF_death` | 0.0165 | 1/day | 0.5 | No source — aligned with others. |

**Target data:** Hao 2015 has fibroblast apoptosis data. Subtype-specific death rates unlikely to be available.

### Priority 8: Cytokine dynamics (secretion + EC50s)

| Parameter | Value | Units | σ | Notes |
|-----------|-------|-------|---|-------|
| `k_PDGF_sec` | 2e-11 | nM·L/(cell·day) | 1.0 | Estimated, no source. |
| `PDGF_50` | 0.1 | nM | 1.2 | PDGFR activation EC50. |
| `k_CXCL12_sec_iCAF` | 1e-10 | nM·L/(cell·day) | 1.2 | Elyada 2019, Ogawa 2021. |
| `k_CXCL12_sec_cancer` | 5e-11 | nM·L/(cell·day) | 1.2 | Feig 2013. |
| `CXCL12_50_Texcl` | 2.0 | nM | 1.2 | Critical for immune desert phenotype. |
| `k_IL6_sec_iCAF` | 4e-11 | nM·L/(cell·day) | 0.7 | Elyada 2019, Mace 2018. |
| `IL6_50_MDSC` | 0.06 | nM | 0.7 | Recalibrated to avoid baseline saturation. |
| `IL6_50_M2` | 0.2 | nM | 0.7 | Recalibrated to match model IL-6 range. |
| `IL6_50_iCAF` | 0.1 | nM | 0.7 | Autocrine feedback. |
| `f_IL6_iCAF` | 3.0 | dimensionless | 0.7 | 4x fold-enhancement at saturating IL-6. |
| `k_TGFb_sec_myCAF` | 2e-11 | nM·L/(cell·day) | 1.0 | Calon 2015, Pickup 2013. |
| `k_vas_myCAF_sec` | 8.5e-6 | pg/(cell·day) | 1.0 | ~50% of M2 macrophage VEGF rate. |
| `k_CCL5_sec_iCAF` | 1e-12 | nmol/(cell·day) | 0.7 | Estimated. |

**Note:** Cytokine secretion/EC50 params are listed in `notes/calibration/pdac_cytokine_chemokine_targets.csv` as deferred targets. Strategy: constrain indirectly through cell density targets first, then extract submodel targets for cytokines that drive clinically relevant outputs (per PRCC ranking).

### Priority 9: apCAF tolerogenic presentation

| Parameter | Value | Units | σ | Notes |
|-----------|-------|-------|---|-------|
| `k_P1_up_apCAF` | 1.44 | 1/(cell·day) | 1.0 | ~0.1× professional APC uptake. |
| `k_apCAF_Treg` | 0.03 | 1/day | 1.0 | No literature backing. |
| `K_apCAF_Treg` | 1e7 | cell | 1.2 | Estimated. |
| `P1_50_apCAF` | 1e-9 | M | 1.2 | Estimated. |

**Target data:** Huang 2022 (apCAF co-culture with naive CD4 → Treg). Thin literature.

---

## Previously Fixed Parameters (now in priors with tight σ)

All 16 previously-fixed params were added to `pdac_priors.csv` with conservative sigmas.

### Physical/material constants (σ=0.3)

| Parameter | Value | Units | σ | Rationale |
|-----------|-------|-------|---|-----------|
| `rho_collagen` | 0.025 | g/mL | 0.3 | Material constant. Antoine 2014. |
| `vol_qPSCcell` | 1600 | μm³ | 0.3 | Encyclopedia of Life Sciences. |
| `vol_iCAFcell` | 1600 | μm³ | 0.3 | Inherited; no subtype-specific data. |
| `vol_myCAFcell` | 1600 | μm³ | 0.3 | Inherited. |
| `vol_apCAFcell` | 1600 | μm³ | 0.3 | Inherited. |

### Degradation rates / EC50s (σ=0.5–0.7)

| Parameter | Value | Units | σ | Rationale |
|-----------|-------|-------|---|-----------|
| `k_PDGF_deg` | 5.0 | 1/day | 0.5 | PMID: 2167330 (t½ ~2-5h). |
| `k_CXCL12_deg` | 2.0 | 1/day | 0.5 | Chemokine t½ 4-12h. |
| `k_IL6_deg` | 10.0 | 1/day | 0.5 | Castell 1988 (t½ ~100 min). |
| `PDGF_50_prolif` | 0.2 | nM | 0.7 | Set 2× PDGF_50; no source. |
| `d_crit_APC` | 2.1 | μm | 0.5 | DCs more deformable; no arrest data. |

### IL-1 pathway (σ=0.5–1.0)

| Parameter | Value | Units | σ | Notes |
|-----------|-------|-------|---|-------|
| `k_IL1_sec` | 1e-12 | nmol/(cell·day) | 1.0 | Placeholder. Need PDAC cell line IL-1alpha ELISA. |
| `k_IL1_deg` | 6.93 | 1/day | 0.5 | t½ ~2.4h; typical pro-inflammatory cytokine. |
| `IL1_50` | 0.01 | nM | 1.0 | Basal EC50. Biffi 2019 used 20 ng/mL (~1.2 nM) in organoid assays. |
| `TGFb_50_IL1R1` | 0.07 | nM | 0.7 | Set equal to TGFb_50; needs independent constraint. |

### TGFb_50 split params (σ=0.7)

| Parameter | Value | Units | σ | Notes |
|-----------|-------|-------|---|-------|
| `TGFb_50_CAF_act` | 0.07 | nM | 0.7 | SMAD activation dose-response needed. |
| `TGFb_50_col_sec` | 0.07 | nM | 0.7 | Illsley 2000 fold-change may constrain. |

---

## Coverage Summary

| Category | Total | Has SubmodelTarget | In Priors (no target) | Computed |
|----------|-------|--------------------|-----------------------|----------|
| ECM constitutive relations | 6 | 6 (100%) | 0 | 0 |
| Collagen dynamics | 4 | 3 (75%) | 1 | 0 |
| CAF carrying capacity | 4 | 1 (25%) | 3 | 0 |
| CAF activation/interconversion | 7 | 0 (0%) | 5 | 2 |
| CAF proliferation | 3 | 0 (0%) | 3 | 0 |
| CAF death | 4 | 0 (0%) | 4 | 0 |
| Cytokine secretion/EC50 | 13 | 0 (0%) | 13 | 0 |
| IL-1 pathway | 4 | 0 (0%) | 4 | 0 |
| TGFb EC50 split | 2 | 0 (0%) | 2 | 0 |
| Mechanosensing thresholds | 2 | 0 (0%) | 2 | 0 |
| PSC encounter | 2 | 0 (0%) | 2 | 0 |
| apCAF presentation | 4 | 0 (0%) | 4 | 0 |
| Cell volumes | 4 | 0 (0%) | 4 | 0 |
| Pore/stiffness (misc) | 2 | 0 (0%) | 2 | 0 |
| **Total** | **61** | **10 (16%)** | **49 (80%)** | **2 (3%)** |

All non-computed parameters are now in `pdac_priors.csv`. The "Fixed" category no longer exists — previously-fixed params were added with tight σ (0.3–0.5).

---

## Next Steps: Literature Targets to Find

### Tier 1 — High impact, data likely exists

1. **Elyada 2019 CAF ratios** → constrains activation rates + interconversion jointly. PDF needed.
2. **Biffi 2019 organoid IL-1alpha concentration** → constrains IL1_50 (20 ng/mL = ~1.2 nM used in assays).
3. **Liu 2015 / Dupont 2011 YAP nuclear translocation vs stiffness** → constrains E_50_fib.
4. **Saitakis 2017 T cell activation vs substrate stiffness** → constrains E_50_Texh.
5. **PSC proliferation with PDGF** (Haber 1999, Jaster 2003) → constrains k_myCAF_prolif, PDGF_50_prolif.

### Tier 2 — Moderate impact, data may exist

6. **PDGF secretion by PDAC cell lines** (ELISA) → constrains k_PDGF_sec.
7. **CXCL12 ELISA in PDAC conditioned media** → constrains k_CXCL12_sec_iCAF.
8. **IL-1alpha ELISA from PDAC cell lines** → constrains k_IL1_sec.
9. **Pre/post neoadjuvant therapy stromal fraction** → constrains k_MMP_M1 jointly with k_col_deg.

### Tier 3 — Low impact or thin literature

10. **DC migration in 3D collagen** → constrains d_crit_APC. Wolf 2013 only did T cells.
11. **apCAF co-culture Treg conversion** → constrains k_apCAF_Treg, K_apCAF_Treg.
12. **TGFb dose-response on SMAD activation in PSCs** → constrains TGFb_50_CAF_act.
