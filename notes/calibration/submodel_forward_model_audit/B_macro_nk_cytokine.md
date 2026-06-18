# Submodel forward-model audit — Macrophage / MDSC / NK / their cytokines & EC50s

Diagnostic: does the QSP parameter enter PRODUCTION through a Hill / logistic /
saturation / competitive-denominator / coupling / polarization-balance term that
the submodel `forward_model` treats as absent (≈1) or replaces with a simpler
form? Mismatch matters only when the omitted factor is far from 1 *at the assay
operating point* (vs the production operating point).

Template pattern (`k_CD8_T_pro`, NOT re-audited): production logistic throttle
`(1 − CD8/cap)` omitted by the submodel → near-capacity SS measurement maps to
the un-throttled intrinsic rate → param biased LOW.

Key general principle used below: for an *in-vitro dose-response* assay where the
production gate is OFF (suppressor cytokine absent, TGFb absent, etc.), the
production Hill collapses to the bare form the forward model uses → **CLEAN at the
assay operating point** even though the gate is far from 1 in vivo. The in-vivo
gate is the model *using* the param, not biasing its *inference*.

---

## k_Mac_death
- PRODUCTION (`macrophage_module.m:165-170`): first-order death, `k_Mac_death*Mac_M1` and `k_Mac_death*Mac_M2`. No throttle/Hill.
- FORWARD-MODEL (`k_Mac_death_PDAC_deriv001`): `BrdU% = 100*(1 − exp(−k_Mac_death·T))` — first-order labeling (proliferation/turnover) kinetics.
- MISMATCH: **no** (on the nonlinearity axis). Both are bare first-order; `1−exp(−kT)` is the correct integral of a first-order rate.
- CAVEAT (not the audit pattern): the assay measures BrdU *proliferation*; mapping it to the *death* rate assumes steady-state turnover balance (in = out). That is a quantity-identity assumption, not an omitted state-dependent nonlinearity.
- SEVERITY: CLEAN. CONFIDENCE: HIGH.

## k_Mac_rec  (+k_M1_pol/k_M2_pol coupling)
- PRODUCTION (`macrophage_module.m:150-155`): recruitment `k_Mac_rec*V_T*(CCL2/(CCL2+CCL2_50))*H_vasc*(1∓phi_M2_skew)`; the two M1/M2 branches sum to `k_Mac_rec*V_T*H_CCL2*H_vasc`. SS total TAM = `k_Mac_rec*V_T*H_CCL2*H_vasc/k_Mac_death` (polarization fluxes cancel in the M1+M2 sum, correctly noted in the forward model).
- FORWARD-MODEL (`k_Mac_rec_PDAC_deriv001`): SS density = `k_Mac_rec*H_CCL2/k_Mac_death`, fit to in-vivo Chen2015 CD68/HPF. Includes H_CCL2 (as nuisance) **but omits H_vasc**.
- MISMATCH: **yes** — omitted term = **H_vasc** (vascular-access Hill, `Teff_module.m:172-173`: `vasc_ratio^n/(1+vasc_ratio^n)`). The in-vivo CD68 density already reflects H_vasc-gated recruitment, so the forward model lumps H_vasc into the effective k_rec; production then multiplies by H_vasc *again* → double-discount → production under-recruits at the inferred value.
- BIAS DIRECTION: k_Mac_rec inferred **too LOW** for production (by factor ~H_vasc). k_M1_pol/k_M2_pol are read but cancel in the total, so the coupling itself adds no bias here.
- SEVERITY: MED (PDAC is hypovascular; H_vasc plausibly 0.3–0.5 at diagnosis → 2–3× under-recruitment, but unconfirmed by trace). CONFIDENCE: MED.

## k_M2_pol
- PRODUCTION (`macrophage_module.m:243-244`): `k_M2_pol*Mac_M1*phi_M2_skew`, where `phi_M2_skew = (H_TGFb_M2pol + H_IL10_M2 + H_IL6_M2)/3` (`:294`) — an **averaged** three-Hill drive divided by 3, never the bare rate.
- FORWARD-MODEL (`k_M2_pol_PDAC_deriv001`, type `saturation`): `f_M2c(t)` approaches plateau at rate `k_M2_pol`; submodel_rationale **explicitly assumes the gating term ≈ 1** (saturating IL-10, no IL-6).
- MISMATCH: **yes** — omitted term = the **÷3 averaging in phi_M2_skew**. Under the assay (IL-10 saturating → H_IL10=1; IL-6 absent → 0; TGFb ~0 initially, rising via autocrine), phi_M2_skew = (H_TGFb+1+0)/3 ∈ **[1/3, 2/3]**, NOT 1. So the observed polarization rate ≈ k_M2_pol_true · (1/3–2/3); the forward model assigns the whole observed rate to k_M2_pol.
- BIAS DIRECTION: k_M2_pol inferred **too LOW** by ~1.5–3×.
- SEVERITY: HIGH. CONFIDENCE: MED. (This is the strongest flag in the set and matches the watch-item warning about isolated M0→M2 assays ignoring the balance/abundance structure. Reverse M2→M1 flux is ~0 in the assay since IL-12/IFNg are absent, so it is not a contributor.)

## K_M1_phago / k_M1_phago
- PRODUCTION (`macrophage_module.m:309`): `k_M1_phago*C*Mac_M1/(Mac_M1+K_M1_phago*C_total+cell)*(1−H_Mac_C)*(1−H_IL10_phago)`.
- FORWARD-MODEL (`K_M1_phago_PDAC_deriv001`): `kill_frac = 1−exp(−k_M1_phago·r/(r+K_M1_phago)·T)`, r = E:T. The competitive denominator `Mac/(Mac+K·C) = r/(r+K)` is **faithfully reproduced**. CD47 gate H_Mac_C handled via `beta·(1−H)` in the PDAC phagocytic-index arm (Song2020), with anti-CD47 setting H→0.
- MISMATCH: **no** for K_M1_phago (denominator identical). Minor caveat for k_M1_phago: the CCK-8 kill arm (Ma2025) omits `(1−H_Mac_C)`/`(1−H_IL10_phago)`; in-vitro IL-10 is absent (H_IL10_phago=0), and CD47 handling is partially modeled. Possible small LOW under-estimate of k_M1_phago if those lines retain intact CD47.
- BIAS DIRECTION: K_M1_phago none; k_M1_phago marginally LOW at worst.
- SEVERITY: CLEAN (LOW residual on k_M1_phago). CONFIDENCE: MED.

## k_MDSC_rec  (+k_MDSC_death)
- PRODUCTION (`MDSC_module.m:114-119`): recruitment `k_MDSC_rec*V_T*(CCL2/(CCL2+CCL2_50))*(1+H_IL6_MDSC)*H_vasc`; death `k_MDSC_death*MDSC`. SS frac = `k_MDSC_rec*V_T*H_CCL2*(1+H_IL6)*H_vasc/k_MDSC_death / rho`.
- FORWARD-MODEL (`k_MDSC_rec_PDAC_deriv001`): `density = k_rec*H_CCL2*(1+H_IL6)/k_death`. Includes H_CCL2 and (1+H_IL6) **but omits H_vasc**, fit to in-vivo B16/LLC MDSC fractions.
- MISMATCH: **yes** — omitted term = **H_vasc** (same double-discount logic as k_Mac_rec).
- BIAS DIRECTION: k_MDSC_rec inferred **too LOW** for production by ~factor H_vasc.
- SEVERITY: MED. CONFIDENCE: MED.

## k_NK_kill
- PRODUCTION (`NK_module.m:167-168`): `k_NK_kill*C*NK/(NK+K_NK_C*C_total+cell)*(1−H_IL10_NK)*(1−H_TGFb_NK)*(1−H_MDSC)*(1+H_IL12_NK)`.
- FORWARD-MODEL (`k_NK_kill_PDAC_deriv001`): `kills_per_16h = k_NK_kill·(16/24)`; comment assumes saturating E:T (denominator→1) and a clean assay.
- MISMATCH: **no**. The four suppressor/activator Hills are all ≈ their off-values in a clean in-vitro cytotoxicity assay (no IL-10/TGFb/MDSC/IL-12) → product ≈ 1. The saturating E:T denominator is the only assumption; if assay E:T is sub-saturating the inferred k would be slightly LOW, but the assumption is acknowledged.
- BIAS DIRECTION: none (slight LOW only if E:T not saturating). SEVERITY: CLEAN (LOW residual). CONFIDENCE: MED.

## IL10_50_M2
- PRODUCTION (`macrophage_module.m:294`): `H_IL10_M2 = IL10/(IL10+IL10_50_M2)` (n=1), summed in phi_M2_skew/3. EC50 position is unaffected by the ÷3 averaging or by being summed with independent Hills.
- FORWARD-MODEL (`IL10_50_M2_PDAC_deriv001`): `IC50 = IL10_50_M2`, IL-10 IC50 for inhibition of LPS-induced TNFα in monocytes.
- MISMATCH: **no** (faithful standalone Hill EC50). NOTE: proxy readout (TNFα suppression vs M2c polarization); possible IL-10 homodimer/monomer 2× molar trap (cf. IL10_50_Treg/Gorby2020) — verify source molarity convention.
- SEVERITY: CLEAN. CONFIDENCE: MED.

## IL10_50_NK (deriv001 + deriv002)
- PRODUCTION (`NK_module.m:72`): `H_IL10_NK = IL10/(IL10+IL10_50_NK)` used as `(1−H_IL10_NK)` **suppression** of NK killing/IFNg, multiplied with independent Hills (no shared denominator → EC50 meaning preserved).
- FORWARD-MODEL (deriv001 Park-type cytotox+IFNg; deriv002 Carson lysis): Hill of same form, same EC50.
- MISMATCH: **no** on the nonlinearity axis (faithful Hill, product-of-independent-Hills). **STRONG NOTE / data-direction concern**: both datasets show IL-10 **enhancing** NK function (cytotox/lysis fold-change > 1), but production uses IL-10 as a **suppressor** `(1−H)`. The half-max *dose* still transfers as an EC50, but an enhancement-curve EC50 anchoring a suppression Hill is a sign/relevance mismatch worth scrutiny.
- SEVERITY: CLEAN (structural); flagged in NOTE. CONFIDENCE: MED.

## IL10_50_Treg
- PRODUCTION (`macrophage_module.m:291,346-347`): `H_IL10_Treg = IL10/(IL10+IL10_50_Treg)` applied multiplicatively to the Treg-route CD8→CD8_pex exhaustion increment. Standalone Hill.
- FORWARD-MODEL (`IL10_50_Treg_PDAC_deriv001`): `EC50 = IL10_50_Treg`, IL-10R pSTAT3 EC50 on activated CD8. Dimer/monomer ×2 already applied in extraction (per MEMORY, Gorby2020).
- MISMATCH: **no** (faithful standalone Hill EC50).
- SEVERITY: CLEAN. CONFIDENCE: HIGH.

## IL12_50_NK
- PRODUCTION (`NK_module.m:74`): `H_IL12_NK = IL12/(IL12+IL12_50_NK)` used as `(1+H_IL12_NK)` enhancement of NK IFNg/XCL1 secretion and killing.
- FORWARD-MODEL (`IL12_50_NK_PDAC_deriv001`): `ED50 = IL12_50_NK`, NK IFNγ-secretion ED50 — directly matches the production NK-IFNg enhancement use.
- MISMATCH: **no** (faithful, well-matched readout).
- SEVERITY: CLEAN. CONFIDENCE: HIGH.

## IL12_50
- PRODUCTION (`macrophage_module.m:259`): M2→M1 rate `k_M1_pol*Mac_M2*(1−(1−IL12/(IL12+IL12_50))·max(0,1−k_IFNg_response·IFNg))`. IL12 Hill embedded in OR-logic with the IFNg linear term.
- FORWARD-MODEL (`IL12_50_PDAC_deriv001`, type direct_fit/hill): NO fold-change vs IL-12 dose (Silveira2025), ec50 = IL12_50, n=1.
- MISMATCH: **no**. In the assay IFNg is absent → the OR-term collapses: `1−(1−H_IL12)·1 = H_IL12 = IL12/(IL12+IL12_50)`. So the EC50 maps faithfully at the assay operating point. NOTE: NO induction is an M1 *effector* readout, a proxy for the M2→M1 *transition* EC50.
- SEVERITY: CLEAN. CONFIDENCE: MED.

## IL6_50_M2
- PRODUCTION (`fibroblast_module_enhanced.m:779`): `H_IL6_M2 = IL6/(IL6_50_M2+IL6)` (n=1), summed in phi_M2_skew/3.
- FORWARD-MODEL (`IL6_50_M2_PDAC_deriv001`): arginase = baseline+(max−baseline)·Hill(IL6, IL6_50_M2, **n_IL6_M2**).
- MISMATCH: **no** (EC50 position faithful). NOTE: forward model fits a free Hill coefficient n_IL6_M2 while production is fixed n=1 — shape differs but half-max position (the EC50) is preserved. Proxy: arginase as M2 marker.
- SEVERITY: CLEAN (LOW shape residual). CONFIDENCE: MED.

## IL6_50_MDSC
- PRODUCTION (`fibroblast_module_enhanced.m:773` + `MDSC_module.m:115`): `H_IL6_MDSC = IL6/(IL6_50_MDSC+IL6)` (n=1) entering recruitment as `(1+H_IL6_MDSC)` (implicit Emax=1).
- FORWARD-MODEL (`IL6_50_MDSC_PDAC_deriv001`): `MDSC = k_base·(1+Emax_IL6_MDSC·Hill(IL6, IL6_50_MDSC))`.
- MISMATCH: **no** (EC50 faithful). NOTE: forward model fits a free Emax_IL6_MDSC whereas production hard-codes amplitude 1 — amplitude differs, EC50 half-max preserved.
- SEVERITY: CLEAN (LOW amplitude residual). CONFIDENCE: MED.

## IL2_50
- PRODUCTION — **dual use**:
  - Division destiny (`cytokine_tcell_module.m:149,152`): `N_IL2_CD8·f_IL2_synaptic·IL2/(IL2_50 + f_IL2_synaptic·IL2)`. Half-max in **bulk** IL2 occurs at `IL2 = IL2_50/f_IL2_synaptic` → the *effective bulk* EC50 is shifted by f_IL2_synaptic (~1e2–1e4 per module comment); IL2_50 is the *sensed*-concentration EC50 (de Jong 1998).
  - IL2 consumption (`:220,224`): plain Hill `IL2/(IL2_50+IL2)` — bulk EC50 used directly.
- FORWARD-MODEL (`IL2_50_PDAC_deriv001`): `predicted EC50 = IL2_50` from CD3-stimulated T-cell activation dose-responses.
- MISMATCH: **yes** — omitted term = the **f_IL2_synaptic effective-EC50 shift** in the division-destiny denominator. If the measured EC50 is a bulk added-IL-2 dose-response, equating it to IL2_50 (sensed) leaves the division-destiny effective bulk threshold = IL2_50/f_IL2_synaptic, far off; if the measurement is receptor-sensed, it is consistent. The consumption use is faithful.
- BIAS DIRECTION: **uncertain** (depends on whether the assay EC50 is sensed vs bulk).
- SEVERITY: MED. CONFIDENCE: LOW.

## IL1_50
- PRODUCTION (`fibroblast_module_enhanced.m:471`): `IL1_ratio = IL1/(IL1_50·(1+Emax_IL1R1·TGFb/(TGFb_50_IL1R1+TGFb)))` — effective EC50 **shifted rightward by TGFb** (IL-1R1 repression).
- FORWARD-MODEL (`IL1_50_PDAC_deriv001`): plain Hill `(c/IL1_50)^n/(1+(c/IL1_50)^n)` — omits the TGFb shift.
- MISMATCH: **no** at the assay operating point. Tjomsland/Biffi assays have **no TGFb co-treatment** → effective EC50 = IL1_50·(1+0) = IL1_50. The TGFb shift only acts in vivo (production use), not in inference.
- SEVERITY: CLEAN. CONFIDENCE: HIGH.

## IL1_50_CXCL8
- PRODUCTION: same IL1_50/n_IL1 + TGFb-shifted denominator as IL1_50.
- FORWARD-MODEL (`IL1_50_CXCL8_PDAC_deriv001`, direct_fit/hill, ec50=IL1_50, n_hill=n_IL1, max=CXCL8_fold_max nuisance): CXCL8 mRNA fold-change vs IL-1β, **no TGFb** → effective EC50 = IL1_50.
- MISMATCH: **no** (same reasoning as IL1_50).
- SEVERITY: CLEAN. CONFIDENCE: HIGH.

## IL1_50_IL6
- PRODUCTION: same IL1_50/n_IL1 + TGFb-shifted denominator.
- FORWARD-MODEL (`IL1_50_IL6_PDAC_deriv001`, direct_fit/hill): IL-6 mRNA fold-change vs IL-1β, **no TGFb** (rationale explicitly notes effective EC50 simplifies to IL1_50).
- MISMATCH: **no**.
- SEVERITY: CLEAN. CONFIDENCE: HIGH.

## TGFb_50_M2pol
- PRODUCTION (`macrophage_module.m:294`): `TGFb/(TGFb+TGFb_50_M2pol)` (n=1), summed in phi_M2_skew/3.
- FORWARD-MODEL (`TGFb_50_M2pol_PDAC_deriv001`, direct_fit/hill, n=1): CD163% = baseline+Emax·C/(C+TGFb_50_M2pol).
- MISMATCH: **no** (EC50 position faithful; ÷3 averaging does not shift EC50; amplitude in CD163_Emax nuisance). NOTE: CD163 surface marker as proxy for polarization transition.
- SEVERITY: CLEAN. CONFIDENCE: HIGH.

## TGFb_50_NK (deriv001 + deriv002)
- PRODUCTION (`NK_module.m:73`): `H_TGFb_NK = TGFb/(TGFb_50_NK+TGFb)` used as `(1−H_TGFb_NK)` suppression of NK killing/IFNg/XCL1, product with independent Hills.
- FORWARD-MODEL: direct_fit/hill, n=1, baseline/max anchored to data endpoints. deriv001 = GZMB suppression (Wilson2011); deriv002 = IFNg suppression (Lee2014) — deriv002 matches the NK-IFNg suppression use exactly.
- MISMATCH: **no** (faithful standalone Hill EC50; well-matched, especially deriv002).
- SEVERITY: CLEAN. CONFIDENCE: HIGH.

## TGFb_50_Teff
- PRODUCTION (`Teff_module.m:404`): killing factor `(1 − Emax_TGFb_Teff·H_TGFb_Teff)`, `H_TGFb_Teff = TGFb/(TGFb+TGFb_50_Teff)`. Note the **Emax_TGFb_Teff amplitude scalar** (suppression is not a bare (1−H)).
- FORWARD-MODEL (`TGFb_50_Teff_PDAC_deriv001`, direct_fit/hill): IFNg-suppression dose-response with baseline_unsupp / maximum_unsupp nuisances absorbing amplitude.
- MISMATCH: **no**. The Emax amplitude is absorbed by the maximum/baseline nuisances; the EC50 (half-max position of H_TGFb_Teff) is at TGFb_50_Teff regardless of Emax.
- SEVERITY: CLEAN. CONFIDENCE: HIGH.

## TGFb_50_Th2Treg
- PRODUCTION (`cytokine_tcell_module.m:159`; rate in `Th_module.m`/`MDSC_module.m:259`): `H_TGFb_Th2Treg = TGFb/(TGFb+TGFb_50_Th2Treg)` in Th→Treg rate `k_Th_to_Treg·Th·H_TGFb_Th2Treg·(1+Emax_ArgI_Treg·H_ArgI_Treg)`.
- FORWARD-MODEL (`TGFb_50_Th2Treg_PDAC_deriv001`, direct_fit/hill): Foxp3+ conversion vs active TGFβ (Davidson, **no arginase/MDSC**).
- MISMATCH: **no**. In the assay H_ArgI_Treg=0 → arginase factor =1 → production collapses to the bare TGFb Hill the forward model fits. EC50 faithful.
- SEVERITY: CLEAN. CONFIDENCE: HIGH.

## IFNg_50_CXCL9
- PRODUCTION (`chemotaxis_module.m:79`): `H_IFNg_CXCL9 = IFNg/(IFNg+IFNg_50_CXCL9)` (n=1) driving CXCL9/10 secretion. Standalone Hill.
- FORWARD-MODEL (`IFNg_50_CXCL9_PDAC_deriv001`): CXCL9/CXCL10 = max·IFNg/(IFNg_50_CXCL9+IFNg). Direct match.
- MISMATCH: **no**.
- SEVERITY: CLEAN. CONFIDENCE: HIGH.

## IFNg_50_ind
- PRODUCTION (`checkpoint_module.m`): PD-L1 induction Hill `IFNg/(IFNg+IFNg_50_ind)`. Standalone.
- FORWARD-MODEL (`IFNg_50_ind_PDAC_deriv001`): `EC50 = IFNg_50_ind`, measured IFNγ EC50 for surface PD-L1 induction. Direct match.
- MISMATCH: **no**.
- SEVERITY: CLEAN. CONFIDENCE: HIGH.

## ArgI_50_Treg
- PRODUCTION (`MDSC_module.m:158`): `H_ArgI_Treg = ArgI/(ArgI_50_Treg+ArgI)` — Hill in **arginase concentration**.
- FORWARD-MODEL (`ArgI_50_Treg_PDAC_deriv001`): readout is Foxp3/IL-10 vs **L-arginine** concentration; converts via a Michaelis step `Arg_50 = Arg_basal/(1+ArgI_50/Km)`. Enzyme↔substrate inversion.
- MISMATCH: **no** on the nonlinearity axis (production Hill is standalone; the forward model performs a substrate↔enzyme quantity transform, not an omitted production throttle). NOTE: the inversion adds modeling uncertainty and couples to Km/arginine-basal nuisances.
- SEVERITY: CLEAN (LOW). CONFIDENCE: MED.

## Emax_ArgI_Treg
- PRODUCTION (`MDSC_module.m:259`): amplification `(1+Emax_ArgI_Treg·H_ArgI_Treg)`, `H_ArgI_Treg = ArgI/(ArgI+ArgI_50_Treg)` graded.
- FORWARD-MODEL (`Emax_ArgI_Treg_PDAC_deriv001`): Foxp3 fold (1% arg / 100% arg) = `1+Emax_ArgI_Treg`, **assuming H_ArgI_Treg = 1 at 1% arginine and 0 at 100%**.
- MISMATCH: **yes** — omitted term = the **graded H_ArgI_Treg Hill at the assay endpoints** (treated as a step {1,0}). If at 1% L-arginine the arginase signal does NOT fully saturate H_ArgI_Treg (<1), the observed fold = 1+Emax·H_actual < 1+Emax.
- BIAS DIRECTION: Emax_ArgI_Treg inferred **too LOW** (if endpoints under-saturate the Hill). Coupled with ArgI_50_Treg (jointly inferred).
- SEVERITY: MED. CONFIDENCE: LOW.

## k_IFNg_Tsec
- PRODUCTION (`cytokine_tcell_module.m:187`): `k_IFNg_Tsec*V_T.CD8` zero-order per-cell secretion; degradation `k_IFNg_deg`.
- FORWARD-MODEL (`k_IFNg_Tsec_PDAC_deriv001`): batch accumulation `IFNg = k·density·t·MW` (no degradation).
- MISMATCH: **no** (secretion is linear/zero-order — no Hill/saturation). CAVEAT: pure-accumulation omits k_IFNg_deg during the culture window (standard batch caveat); negligible for stable IFNg over 24–48 h.
- SEVERITY: CLEAN (LOW). CONFIDENCE: HIGH.

## k_IL12_sec
- PRODUCTION (`macrophage_module.m:174`): `k_IL12_sec*V_T.mcDC1` zero-order.
- FORWARD-MODEL (`k_IL12_sec_PDAC_deriv001`, batch_accumulation): per-cell secretion → supernatant IL-12p70.
- MISMATCH: **no** (linear). CAVEAT: degradation omitted (batch).
- SEVERITY: CLEAN (LOW). CONFIDENCE: HIGH.

## k_IL1_sec (+k_IL1_deg)
- PRODUCTION (`fibroblast_module_enhanced.m:711-716`): `k_IL1_sec*C_total` secretion; `k_IL1_deg*IL1` degradation. Both linear.
- FORWARD-MODEL (`k_IL1_sec_PDAC_deriv001`): steady-state balance `C_ss = k_IL1_sec·N/(k_IL1_deg·V)` — **includes degradation** (not pure accumulation). Faithful SS of a linear source/sink.
- MISMATCH: **no**.
- SEVERITY: CLEAN. CONFIDENCE: HIGH.

## k_IL2_cons (+IL2_50_Treg)
- PRODUCTION (`cytokine_tcell_module.m:224`): `w_IL2_Treg·k_IL2_cons·V_LN.Treg·IL2/(IL2_50_Treg+IL2)` — saturable Michaelis-Menten consumption.
- FORWARD-MODEL (`k_IL2_cons_PDAC_deriv001`): `log(C_final/C0) = −k_IL2_cons·f·N·t/(V·IL2_50_Treg)` — the **linearized (IL2 ≪ IL2_50_Treg)** limit (drops the `+IL2` in the denominator).
- MISMATCH: **yes** — omitted term = the **MM saturation `+IL2` in the IL2_50_Treg denominator**. If assay IL2 ≳ IL2_50_Treg, the linear form over-predicts consumption per unit k → inferred k is discounted.
- BIAS DIRECTION: k_IL2_cons inferred **too LOW** by ~factor IL2_50_Treg/(IL2_50_Treg+IL2_assay) (only if assay IL2 ≳ K_m). NOTE: production weight w_IL2_Treg is also absent from the forward model (replaced by f_cd25hi scaling).
- SEVERITY: MED. CONFIDENCE: MED.

## k_IL2_deg
- PRODUCTION (`cytokine_tcell_module.m:216`): `k_IL2_deg*IL2*V_LN` first-order.
- FORWARD-MODEL (`k_IL2_deg_PDAC_deriv001`): `t_half = ln2/k_IL2_deg`. Faithful.
- MISMATCH: **no**. (Unit note: forward model 1/min vs production 1/day — conversion, not the audit pattern.)
- SEVERITY: CLEAN. CONFIDENCE: HIGH.

## k_IL2_sec
- PRODUCTION (`cytokine_tcell_module.m:179,183`): `k_IL2_sec*V_LN.aCD8` / `*V_LN.aTh` zero-order per activated cell.
- FORWARD-MODEL (`k_IL2_sec_PDAC_deriv001`): pure unit conversion (nmol/cell/hr → molecules/s). No dynamics, no gate.
- MISMATCH: **no**.
- SEVERITY: CLEAN. CONFIDENCE: HIGH.

## k_TGFb_Tsec
- PRODUCTION (`cytokine_tcell_module.m:261`): `f_active_TGFb·k_TGFb_Tsec·V_T.Treg` zero-order; k_TGFb_Tsec is the **total** secretion rate, f_active converts to bioactive.
- FORWARD-MODEL (`k_TGFb_Tsec_PDAC_deriv001`, batch_accumulation): total-TGFb supernatant accumulation → infers **total** k_TGFb_Tsec. f_active applied separately downstream.
- MISMATCH: **no** (linear; the total-vs-bioactive split is handled correctly by f_active outside the inference). CAVEAT: degradation omitted (batch).
- SEVERITY: CLEAN (LOW). CONFIDENCE: HIGH.

## k_CCL2_sec
- PRODUCTION (`MDSC_module.m:69` / `macrophage_module.m:120`): `k_CCL2_sec*C_total` zero-order (cancer-only); degradation `k_CCL2_deg`.
- FORWARD-MODEL (`k_CCL2_sec_PDAC_deriv001`): batch accumulation `CCL2 = k·cells·t·MW/vol` (no degradation).
- MISMATCH: **no** (linear). CAVEAT: degradation omitted (batch).
- SEVERITY: CLEAN (LOW). CONFIDENCE: HIGH.

## CCL2_50
- PRODUCTION (`MDSC_module.m:115` + `macrophage_module.m:151,154`): `CCL2/(CCL2+CCL2_50)` (n=1) standalone Hill gating CCR2-mediated monocyte/MDSC recruitment, in both modules.
- FORWARD-MODEL (`CCL2_50_PDAC_deriv001`): `EC50 = CCL2_50`, measured MCP-1 monocyte-chemotaxis EC50. Direct match.
- MISMATCH: **no**.
- SEVERITY: CLEAN. CONFIDENCE: HIGH.

## cy_treg_recovery (Emax_Cy_Treg / k_Cy_eff_decay)
- PRODUCTION (`gvax_module.m:479`): Treg suppression factor `(1 − Emax_Cy_Treg·Cy_eff/(Cy_eff_50+Cy_eff))` — a saturable Hill in the effect-compartment Cy_eff, scaled by Emax_Cy_Treg; Cy_eff decays first-order at k_Cy_eff_decay.
- FORWARD-MODEL (`cy_treg_recovery_PDAC_deriv001`): (1) t=2 nadir fractional suppression = **Emax_Cy_Treg** (assumes the Cy_eff/Cy_eff_50 Hill is **saturated** under sustained metronomic Cy); (2) t=8 residual = `Emax·exp(−k_Cy_eff_decay·washout)`.
- MISMATCH: **yes** — omitted term = the **Cy_eff/(Cy_eff_50+Cy_eff) Hill (assumed = 1)** at the nadir. If Cy_eff does not saturate the Hill, observed nadir suppression = Emax·H < Emax.
- BIAS DIRECTION: Emax_Cy_Treg inferred **too LOW** (Hill not saturated). k_Cy_eff_decay (first-order, faithful) is coupled to Emax via the t=8 endpoint.
- SEVERITY: MED. CONFIDENCE: LOW. (The forward model explicitly flags wide uncertainty / treats t=2 as a proxy and t=8 as a one-sided bound, partially mitigating.)

## k_Cy_clear
- PRODUCTION (`gvax_module.m:433`): `k_Cy_clear*V_C.Cy` first-order PK clearance.
- FORWARD-MODEL (`k_Cy_clear_PDAC_deriv001`): `t_half = ln2·hours_per_day/k_Cy_clear`. Faithful.
- MISMATCH: **no**.
- SEVERITY: CLEAN. CONFIDENCE: HIGH.

---

## Ranked flags
(MISMATCH = yes only; HIGH → LOW)

| param | omitted production term | bias direction | severity | confidence |
|---|---|---|---|---|
| k_M2_pol | ÷3 averaging in `phi_M2_skew` (single-axis IL-10 assay gives drive ≈1/3–2/3, not 1) | inferred LOW (~1.5–3×) | HIGH | MED |
| k_Mac_rec | `H_vasc` vascular-access gate (in-vivo fit double-discounts) | inferred LOW (~×H_vasc) | MED | MED |
| k_MDSC_rec | `H_vasc` vascular-access gate (same double-discount) | inferred LOW (~×H_vasc) | MED | MED |
| k_IL2_cons | MM saturation `+IL2` in `IL2_50_Treg` denominator (linearized) | inferred LOW (if assay IL2 ≳ K_m) | MED | MED |
| IL2_50 | `f_IL2_synaptic` effective-EC50 shift in division-destiny denom (dual use) | uncertain | MED | LOW |
| Emax_ArgI_Treg | graded `H_ArgI_Treg` Hill at endpoints (treated as step {1,0}) | inferred LOW (if under-saturated) | MED | LOW |
| Emax_Cy_Treg (cy_treg_recovery) | `Cy_eff/(Cy_eff_50+Cy_eff)` Hill assumed saturated at nadir | inferred LOW (if under-saturated) | MED | LOW |

## Clean
k_Mac_death (first-order; BrdU→death is a turnover-identity caveat, not a nonlinearity) · k_NK_kill (clean cytotoxicity assay zeros all gates) · K_M1_phago/k_M1_phago (competitive denominator faithfully reproduced; minor CD47-gate residual on k_M1_phago) · IL10_50_M2 (faithful Hill; proxy + dimer caveat) · IL10_50_NK 001/002 (faithful Hill; STRONG data-direction note — enhancement curve vs suppression Hill) · IL10_50_Treg (faithful) · IL12_50_NK (faithful, well-matched) · IL12_50 (IFNg-OR term collapses in assay) · IL6_50_M2 (EC50 faithful; n shape note) · IL6_50_MDSC (EC50 faithful; Emax amplitude note) · IL1_50 / IL1_50_CXCL8 / IL1_50_IL6 (TGFb-shift off in no-TGFb assays) · TGFb_50_M2pol (faithful; ÷3 doesn't shift EC50) · TGFb_50_NK 001/002 (faithful) · TGFb_50_Teff (Emax absorbed by nuisances) · TGFb_50_Th2Treg (arginase factor =1 in Davidson assay) · IFNg_50_CXCL9 (faithful) · IFNg_50_ind (faithful) · ArgI_50_Treg (standalone Hill; enzyme↔substrate inversion note) · k_IFNg_Tsec / k_IL12_sec / k_TGFb_Tsec / k_CCL2_sec (linear secretion; batch degradation caveat) · k_IL1_sec (SS includes degradation) · k_IL2_deg / k_IL2_sec / k_Cy_clear (linear) · CCL2_50 (faithful chemotaxis EC50).
