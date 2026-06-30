# Submodel forward-model audit — APC/DC, antigen, GVAX, tumor growth (group D)

READ-ONLY. Pattern: a submodel target infers a QSP param via a `forward_model`; DEFECT
= production applies a state-dependent nonlinearity (logistic/cap, Hill, OR-gate,
competition denom, coupling) the forward model treats as ≈1 at the operating point.
Module sources: `core/modules/cancer_module.m`, `APC_module.m`, `gvax_module.m`,
`antigen_rate.m`, `macrophage_module.m`, `NK_module.m`.
PDAC uses **Gompertzian** growth (`scripts/immune_oncology_model_PDAC.m:62`).

---

### k_C1_growth — k_C1_growth_PDAC_deriv001.yaml AND deriv002.yaml
- PRODUCTION FORM (`cancer_module.m:66`, model_type='gompertzian'):
  `k_C1_growth*V_T.C*log(max(C_max/(C_total+cell),1))`; death is a SEPARATE reaction
  `k_C1_death*V_T.C` (`:73`). Net per-capita = `k·log(C_max/(C+cell)) − k_C1_death`.
- FORWARD-MODEL FORM: `VDT = ln(2)/k_C1_growth` (both derivs). Treats k as the NET
  per-capita doubling-rate constant; pure exponential.
- MISMATCH: YES — omits (a) the Gompertzian multiplicative log-throttle
  `log(C_max/(C+cell))` and (b) the death subtraction `k_C1_death`.
- BIAS DIR: **too HIGH** (production over-grows). At sub-capacity tumor sizes the log
  factor is an AMPLIFIER >1 (e.g. ~2.5–3 at the relevant sizes), so production growth =
  k·(2.5–3) — the documented "model grows too fast" defect (model VDT ~53 d vs clinical
  132–152 d ≈ 2.5–2.9× too fast, exactly the log-factor magnitude). To reproduce clinical
  VDT, k_C1_growth must be ~2.5–3× lower than ln2/VDT.
- SEVERITY: HIGH. CONFIDENCE: HIGH.
- NOTE: Both deriv001 (Ahn2017 CT VDT) and deriv002 (Jang2015 MRI VDT, 151.7 d) share this.
  deriv001's `study_interpretation` explicitly assumes the "carrying-cap not yet limiting"
  regime (log≈1), but at the QSP operating point (3.2 cm diagnosis tumor, C_max ~83%
  stromal) the log factor is materially ≠1. This is the direct analog of the confirmed
  k_CD8_T_pro template and the repo's known "grows too fast vs clinical VDT" project.

### k_APC_recruit_ID — k_APC_recruit_ID_PDAC_deriv001.yaml
- PRODUCTION FORM (`gvax_module.m:283`):
  `(k_APC_recruit0 + k_APC_recruit_ID*H_GMCSF_ID)*K_APC_ID/(K_APC_ID+V_ID.APC+V_ID.mAPC)`.
  Recruitment is throttled by a depot-niche saturation denominator.
- FORWARD-MODEL FORM: `acc = (r_scaffold_baseline + k_APC_recruit_ID*H)*t` — LINEAR
  accumulation; omits the `K_APC_ID/(K_APC_ID+APC+mAPC)` denominator (treats =1).
- MISMATCH: YES — omitted recruitment-saturation denominator.
- BIAS DIR: **too LOW** if the Kim scaffold assay's accumulated APC reaches a
  non-negligible fraction of K_APC_ID (sub-linear endpoint fit to a linear rate yields the
  throttled effective rate, < bare k).
- SEVERITY: MED. CONFIDENCE: MED (single collection time, saturation level reached in the
  assay is unknown; could be benign if APC << K_APC_ID).
- NOTE: Hill is fixed n=1 and uses a scaffold-specific nuisance EC50 (GMCSF_50_ID_MSR_ng),
  decoupled from production EC50_GMCSF — fine, the shared quantity is the rate.

### k_APC_mat_cDC1 — k_APC_mat_cDC1_PDAC_deriv001.yaml
- PRODUCTION FORM (`APC_module.m:150`):
  `k_APC_mat_cDC1*V_T.cDC1*(1-(1-H_HMGB1)*(1-H_IL12))*(1-H_IL10_APC)*(1-H_TGFb_APC)`.
  Rate is gated by a DAMP+IL12 OR-gate and multiplied by IL10/TGFb inhibition.
- FORWARD-MODEL FORM: first-order `fraction_mature=1-exp(-k·t)`, `t_95% = 3/k`. Treats all
  gates ≈1.
- MISMATCH: YES (technically) — omits OR-gate + IL10/TGFb inhibition.
- BIAS DIR: low/none. k_APC_mat_cDC1 is the MAXIMAL maturation-rate constant; the gates are
  intended TME modulators applied on top. A clean LPS/DAMP-stimulus in-vitro maturation
  assay operates at OR-gate≈1, no IL10/TGFb → inferred k = maximal rate, which is correct.
  Possible mild too-LOW only if the assay stimulus was sub-saturating (H_HMGB1<1).
- SEVERITY: LOW. CONFIDENCE: LOW.

### k_APC_mature_ID — k_APC_mature_ID_PDAC_deriv001.yaml
- PRODUCTION FORM (`gvax_module.m:218`):
  `J_mature_ID = k_APC_mature_ID*H_HMGB1_ID*V_ID.APC*(P1_GVAX/V_ID)/((P1_GVAX/V_ID)+EC50_P1_mature)`.
  Gated by a DAMP Hill (H_HMGB1_ID) AND a P1-antigen saturation Hill.
- FORWARD-MODEL FORM: `CD80_pct(t)=baseline+(max-baseline)(1-exp(-k·t))` — first-order,
  both Hills treated ≈1.
- MISMATCH: YES (technically) — omits DAMP + antigen Hills.
- BIAS DIR: low/none — same maximal-rate logic as k_APC_mat_cDC1; in-vitro maturation assay
  at saturating stimulus/antigen → inferred k ≈ maximal. Mild too-LOW only if assay
  sub-saturating.
- SEVERITY: LOW. CONFIDENCE: LOW.

### k_APC_death — k_APC_death_PDAC_deriv001.yaml
- PRODUCTION FORM (`APC_module.m:136,146,184,193`): pure first-order DC death
  `k_APC_death*V_T.cDC1` (also drives recruitment-source magnitude via separate target
  densities, `:132,180`).
- FORWARD-MODEL FORM: two-pool first-order decay `dU=-k·(r)·U` with turnover-ratio nuisance.
- MISMATCH: NO. Death role is first-order in both; the recruitment-influx coupling uses
  separate `*_recruit_target` params and doesn't bias the death-rate inference.
- SEVERITY: — . CONFIDENCE: HIGH. CLEAN.

### k_mAPC_death — k_mAPC_death_PDAC_deriv001.yaml
- PRODUCTION FORM (`APC_module.m:167,171,207,211`): first-order mature-DC death
  `k_mAPC_death*V_T.mcDC1` (pure death; migration is a separate efflux).
- FORWARD-MODEL FORM: `T90=ln(10)/k_mAPC_death`, first-order loss.
- MISMATCH: NO. First-order in both. CLEAN. CONFIDENCE: HIGH.

### k_APC_mig — k_APC_mig_PDAC_deriv001.yaml
- PRODUCTION FORM (`APC_module.m:154,201`): `k_APC_mig*V_T.mcDC1*(1-H_pore_APC)` —
  ECM-pore-impeded egress.
- FORWARD-MODEL FORM: k_APC_mig = effective first-order egress rate (mu_eff); also reports
  k_mAPC_death t_half.
- MISMATCH: NO (operationally). k_APC_mig is the UNIMPEDED egress rate; (1-H_pore_APC) is a
  separate fibroblast-module ECM modulation applied on top. A standard DC→LN migration assay
  has no dense PDAC ECM → factor≈1, so the param is correctly identified as the maximal rate.
- SEVERITY: — . CONFIDENCE: MED-HIGH. CLEAN (note: production realized egress is much lower
  in fibrotic TME, but that is intended, not a parameterization bias).

### k_APC_mig_ID_LN (+K_APC_mig) — k_APC_mig_ID_LN_PDAC_deriv001.yaml
- PRODUCTION FORM (`gvax_module.m:367`): `k_APC_mig_ID_LN*V_ID.mAPC/(1+V_LN.mcDC2/K_APC_mig)`
  — egress with an LN-niche saturation denominator.
- FORWARD-MODEL FORM: ODE `flux = k*m_id_competent/denom`, `denom=1+ln_cells/K_APC_mig` —
  INCLUDES the saturation denominator.
- MISMATCH: NO — the competition term is present in both. CLEAN. CONFIDENCE: HIGH.

### k_APC_recruit0 — k_APC_recruit0_PDAC_deriv001.yaml
- PRODUCTION FORM (`gvax_module.m:283`): same recruitment expr with the K_APC_ID denom.
- FORWARD-MODEL FORM: returns k_APC_recruit0 (baseline: H_GMCSF=0, APC<<K_APC_ID → denom≈1).
- MISMATCH: NO at the stated baseline operating point (denom≈1 is explicitly assumed and
  defensible for unstimulated, low-APC baseline). CLEAN. CONFIDENCE: MED-HIGH.

### k_cDC1_Ag_transfer (+k_mAPC_death) — k_cDC1_Ag_transfer_PDAC_deriv001.yaml
- PRODUCTION FORM (`gvax_module.m:382`): `k_cDC1_Ag_transfer*V_LN.cDC1*V_LN.mcDC2` —
  bimolecular cross-dressing (catalytic in mcDC2).
- FORWARD-MODEL FORM: A_ss = k·D·C/(k·D+k_mAPC_death) with bimolecular activation k·D·C and
  first-order loss k_mAPC_death — captures the second-order coupling.
- MISMATCH: NO — bimolecular form matched; shared k_mAPC_death consistent. CLEAN. CONF: HIGH.

### k_GVAX_present (+k_P1_deg) — k_GVAX_present_PDAC_deriv001.yaml
- PRODUCTION FORM (`gvax_module.m:323`): `k_GVAX_present*cell*(V_ID.P1_GVAX/V_ID)*V_e` —
  LINEAR (first-order) in antigen concentration; no Hill/saturation on P1.
- FORWARD-MODEL FORM: ODE with in-vitro MP-uptake saturation (nuisance H_MP, K_MP_ratio) and
  sequential P1→pMHC; explicitly notes absolute k_GVAX_present is prior-dominated (only
  k×MFI-gain is identified).
- MISMATCH: NO omitted PRODUCTION throttle (H_MP is an in-vitro nuisance, not in the QSP
  model; production presentation is linear). CLEAN re: the template.
- NOTE: k_GVAX_present is WEAKLY IDENTIFIED by this MFI data (degenerate with mfi_scale), so
  the posterior is essentially prior-set — a separate concern, not a forward-model bias.

### k_GMCSF_prod — k_GMCSF_prod_PDAC_deriv001.yaml
- PRODUCTION FORM (`gvax_module.m:246`): `k_GMCSF_prod*V_ID.GVAX_cells` — first-order
  per-cell secretion.
- FORWARD-MODEL FORM: `q = k·cells·time·MW` — per-cell secretion. Matched. CLEAN. CONF: HIGH.
- NOTE: V_ID=1 L concentration convention caveat (unit scaling, not a state nonlinearity).

### k_GMCSF_deg — k_GMCSF_deg_PDAC_deriv001.yaml
- PRODUCTION FORM (`gvax_module.m:255`): `k_GMCSF_deg*V_ID.GMCSF` first-order.
- FORWARD-MODEL FORM: `t_half=ln2/k`. Matched. CLEAN. CONFIDENCE: HIGH.

### k_GVAX_clearance — k_GVAX_clearance_PDAC_deriv001.yaml
- PRODUCTION FORM (`gvax_module.m:237`): `k_GVAX_clearance*V_ID.GVAX_cells` first-order.
- FORWARD-MODEL FORM: direct measurement (no code), irradiated-cell clearance rate.
  First-order match. CLEAN. CONFIDENCE: HIGH.

### k_P1_deg_ID — k_P1_deg_ID_PDAC_deriv001.yaml
- PRODUCTION FORM (`gvax_module.m:273`): `k_P1_deg_ID*V_ID.P1_GVAX` first-order.
- FORWARD-MODEL FORM: `t_half=ln2/k`. Matched. CLEAN. CONFIDENCE: HIGH.

### y_Ag_per_cell — y_Ag_per_cell_PDAC_deriv001.yaml
- PRODUCTION FORM (`gvax_module.m:265`): `y_Ag_per_cell*k_GVAX_clearance*V_ID.GVAX_cells` —
  per-cell antigen yield × clearance (stoichiometric).
- FORWARD-MODEL FORM: molecules/cell = y·Avogadro. Direct stoichiometric. CLEAN. CONF: HIGH.

### k_C1_death — k_C1_death_PDAC_deriv001.yaml
- PRODUCTION FORM (`cancer_module.m:73`): `k_C1_death*V_T.C` first-order, separate from growth.
- FORWARD-MODEL FORM: `f_apop = k·t_apop` (steady-state apoptotic fraction).
- MISMATCH: NO — first-order death, standard apoptotic-fraction relation. CLEAN. CONF: HIGH.
- NOTE: the growth/death interplay bias lives entirely in k_C1_growth (above), not here.

### Ve_T — Ve_T_PDAC_deriv001.yaml
- PRODUCTION FORM: extracellular volume fraction (geometric).
- FORWARD-MODEL FORM: `ve_DCE = 1 - Ve_T`. Direct geometric identity. CLEAN. CONF: HIGH.

### EC50_GMCSF — EC50_GMCSF_PDAC_deriv001.yaml
- PRODUCTION: `H_GMCSF_ID = GMCSF/(EC50_GMCSF+GMCSF)` (`gvax_module.m:166`). Direct EC50.
- FM: returns EC50_GMCSF (identity). No rate-throttle. CLEAN.
- NOTE: FM rationale labels it "EC50 for myeloid activation (proliferation/CD11b)" while
  production uses it for recruitment — a quantity-context question, not a throttle bias.

### EC50_P1_mature — EC50_P1_mature_PDAC_deriv001.yaml
- PRODUCTION: P1-antigen Hill half-max in J_mature_ID (`gvax_module.m:218`). Direct EC50.
- FM: direct measurement (no code). No throttle bias. CLEAN.

### XCL1_50_cDC1 — XCL1_50_cDC1_PDAC_deriv001.yaml
- PRODUCTION: XCL1 EC50 for cDC1 recruitment Hill (`NK_module.m:125`). Direct EC50.
- FM: direct measurement (no code). No throttle bias. CLEAN.

### IL10_50_APC — IL10_50_APC_dcmaturation_PDAC_deriv001.yaml
- PRODUCTION: `H_IL10_APC = V_T.IL10/(IL10_50_APC+V_T.IL10)` (`macrophage_module.m:290`),
  enters maturation as `(1-H_IL10_APC)`. Direct EC50 of IL10-suppression dose-response.
- FM: direct measurement (no code). EC50, not a throttled rate. CLEAN.

### TGFb_50_APC — TGFb_50_APC_PDAC_deriv001.yaml
- PRODUCTION: `H_TGFb_APC` half-max, enters maturation as `(1-H_TGFb_APC)` (`APC_module.m:150`).
- FM: `IC50 = TGFb_50_APC` (identity from dose-response). EC50, not a rate. CLEAN.

---

## Ranked flags
| param | omitted term | bias dir | severity | confidence |
|---|---|---|---|---|
| k_C1_growth (deriv001+002) | Gompertzian log-throttle `log(C_max/(C+cell))` (>1 amplifier at sub-cap) + separate death `k_C1_death` | too HIGH (grows too fast) | HIGH | HIGH |
| k_APC_recruit_ID | depot-niche recruitment saturation `K_APC_ID/(K_APC_ID+APC+mAPC)` | too LOW (if assay APC ~K_APC_ID) | MED | MED |
| k_APC_mat_cDC1 | DAMP+IL12 OR-gate × IL10/TGFb inhibition | too LOW (only if assay sub-saturating) | LOW | LOW |
| k_APC_mature_ID | H_HMGB1_ID DAMP Hill × P1-antigen Hill | too LOW (only if assay sub-saturating) | LOW | LOW |

## Clean
k_APC_death, k_mAPC_death, k_APC_mig, k_APC_mig_ID_LN (+K_APC_mig; saturation denom IS in FM),
k_APC_recruit0 (baseline denom≈1, stated), k_cDC1_Ag_transfer (+k_mAPC_death; bimolecular matched),
k_GVAX_present (+k_P1_deg; production linear — weakly identified, not biased), k_GMCSF_prod,
k_GMCSF_deg, k_GVAX_clearance, k_P1_deg_ID, y_Ag_per_cell, k_C1_death, Ve_T, EC50_GMCSF,
EC50_P1_mature, XCL1_50_cDC1, IL10_50_APC, TGFb_50_APC.
