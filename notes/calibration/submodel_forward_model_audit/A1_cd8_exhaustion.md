# A1 — CD8 + exhaustion + reservoir submodel forward-model audit

READ-ONLY audit. Pattern hunted: production applies a state-dependent nonlinearity
(logistic throttle, Hill, competitive denominator, cytokine coupling) that the
forward model treats as ≈1 / omits, so the inferred param is biased **when that
omitted factor is far from 1 in the experimental condition the forward model fits**.

Key structural fact for this cohort: all four CD8→CD8_pex exhaustion routes
(basal/Treg/cancer/stiff) carry a niche-cap factor `(1 - V_T.CD8_pex/(rho_pex_max*V_T + cell))`
in production (Teff_module.m:273,283,287,291). **This cap is omitted by every
exhaustion forward model, but the cap ≈ 1 in the in-vitro / ex-vivo assays (no
progenitor reservoir in the dish), so it does NOT bias the inferred intrinsic
rate.** The cap only throttles the realized flux in the TME — a downstream model
behavior, not a calibration-target defect. So the cap is recorded as a caveat, not
a flag, except where another gating factor is genuinely <1 in the assay itself.

---

### k_CD8_basal_exh — k_CD8_basal_exh_PDAC_deriv001.yaml
- PRODUCTION FORM (Teff_module.m:273): `k_CD8_basal_exh*V_T.CD8 * C_total/(C_total+K_C_exh+cell) * (1-H_PD1_C1) * (1 - CD8_pex/(rho_pex_max*V_T+cell))`. Transition CD8→CD8_pex.
- FORWARD-MODEL FORM (custom_ode, Bucks2009 chronic-flu spleen): chronic arm `dCD8 = -(k_CD8_death + k_CD8_basal_exh)*CD8`. Pure first-order loss; no Hill, no PD-1 gate, no cap.
- MISMATCH: y. Omitted = antigen Hill `C/(C+K_C_exh)`, PD-1 gate `(1-H_PD1_C1)`, niche cap. In chronic flu antigen is abundant (Hill≈1, OK); PD-1 is upregulated in chronic stimulation, so `(1-H_PD1_C1)` is plausibly <1 *in the assay*. Forward model folds that gating into k.
- BIAS DIRECTION: too LOW (inferred k absorbs the `(1-H_PD1_assay)` factor; model then re-applies `(1-H_PD1_TME)` → double-gated realized rate).
- SEVERITY: MED (LOW if PD-L1 engagement in Bucks spleen is weak; antigen Hill is benign here).
- CONFIDENCE: MED — depends on how engaged PD-1 was in the Bucks model, which is not reported.
- NOTE: Also co-constrains k_CD8_death via the single-prime arm (faithful linear decay there). Niche cap ≈1 in spleen.

### k_CD8_death — k_CD8_death_PDAC_deriv001.yaml
- PRODUCTION FORM (Teff_module.m:234,237,240,243): `k_CD8_death*V_{C,P,LN,T}.CD8`. Pure linear death in every compartment.
- FORWARD-MODEL FORM (algebraic): `k_net = k_CD8_death - k_CD8_division_memory`; subtracts a fixed Akondy2017 homeostatic division rate from the observed net memory-pool loss.
- MISMATCH: n. Linear death matches linear production; the division correction is a legitimate net-turnover bookkeeping term, not an omitted state nonlinearity.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: HIGH
- NOTE: Interpreted (correctly, per its own note) as a lower bound on TME CD8 death.

### k_CD8_exh_death — k_CD8_exh_death_PDAC_deriv001.yaml
- PRODUCTION FORM (Teff_module.m:296): `k_CD8_exh_death*V_T.CD8_exh`. Linear death of terminal exhausted pool.
- FORWARD-MODEL FORM (algebraic): `f_apop = 1 - exp(-k*tau)` with nuisance `tau_CD8_exh_apop` (apoptotic-window duration). Maps the linear rate to an Annexin-V+ steady-state fraction.
- MISMATCH: n. First-order kinetics faithfully represented; the saturating form is just the fraction-observable mapping, not an omitted production nonlinearity.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: HIGH
- NOTE: k·tau product only weakly identified; carried by a strong tau prior. Not a forward-model structural defect.

### k_CD8_pro — k_CD8_pro_PDAC_deriv001.yaml
- PRODUCTION FORM (Teff_module.m:226,229): LN expansion cascade `k_CD8_pro/N_aT*V_LN.aCD8` + `k_CD8_pro/N_aT*2^(N_aT)*V_LN.aCD8`. No carrying-capacity throttle on aCD8.
- FORWARD-MODEL FORM (algebraic, Butz1998): `t_div = ln(2)/k_CD8_pro` interdivision time.
- MISMATCH: n. k_CD8_pro is a per-division rate; the LN aCD8 expansion is unthrottled in production, so the doubling-rate identity is faithful.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: HIGH
- NOTE: Acute LCMV → upper bound vs immunosuppressed PDAC (translation, not structural). Division-count double-count already removed (audit V12).

### k_C_CD8_exh — k_C_CD8_exh_PDAC_deriv001.yaml
- PRODUCTION FORM (Teff_module.m:287): `k_C_CD8_exh*V_T.CD8 * C_total/(C_total+V_T.CD8+cell) * H_PD1_C1 * (1 - CD8_pex/cap)`. Cancer/PD-1-driven.
- FORWARD-MODEL FORM (algebraic, PD-L1+ vs PD-L1KO EV culture): `delta = f_prog*(1 - exp(-k*T))`. Identifiability note explicitly assumes `C/(C+CD8)*H_PD1_C1 ≈ 1` (saturating PD-L1+ EVs).
- MISMATCH: n (effectively). The forward model's `H_PD1_C1 ≈ 1` assumption is VALID in the experiment by design (PD-L1+ EVs are saturating), so the inferred k is the intrinsic max-PD-1 rate; the model then correctly re-applies the partial `H_PD1_C1` in the TME. Competition `C/(C+CD8)` mapped through the measured f_prog rather than assumed.
- BIAS DIRECTION: — (assay condition matches the gating=1 assumption)
- SEVERITY: CLEAN
- CONFIDENCE: MED-HIGH — relies on PD-L1+ EVs being genuinely saturating; if sub-saturating, mild too-LOW bias.
- NOTE: Niche cap ≈1 in the 3-day culture. Single timepoint → effective-rate interpretation.

### k_Treg_CD8_exh — k_Treg_CD8_exh_PDAC_deriv001.yaml
- PRODUCTION FORM (Teff_module.m:283 + macrophage_module.m:347 append): `k_Treg_CD8_exh*V_T.CD8 * Tregs_/(V_T.CD8+Tregs_+cell) * (1 - CD8_pex/cap) * H_IL10_Treg`.
- FORWARD-MODEL FORM (algebraic, B16 WT vs Il10/Ebi3 DKO, d14): `f = 1-exp(-k_eff*t)`, `k_eff_WT = k_basal + k_Treg`, `k_eff_DKO = k_basal`. Assumes `Tregs_/(CD8+Tregs_)*H_IL10_Treg → 1` in WT and `H_IL10_Treg → 0` in DKO.
- MISMATCH: y. The genotype switch via H_IL10_Treg is correctly modeled, but the Treg-competition denominator `Tregs_/(CD8+Tregs_)` is assumed saturating (=1) in WT B16; if Tregs are not >> CD8 at d14, the true factor is <1 and gets absorbed into k_Treg.
- BIAS DIRECTION: too LOW (inferred k_Treg = k_true × competition_assay; model re-applies competition_TME).
- SEVERITY: MED
- CONFIDENCE: MED — hinges on the WT B16 Treg:CD8 ratio, not measured in the submodel.
- NOTE: H_IL10_Treg is a lumped IL-10/IL-35 proxy (no IL-35 species); EC50 is IL-10-specific. Niche cap ≈1 in data.

### k_stiff_CD8_exh (with E_50_Texh, n_Texh) — k_stiff_CD8_exh_PDAC_deriv001.yaml
- PRODUCTION FORM (Teff_module.m:291 + fibroblast_module_enhanced.m:291): `k_stiff_CD8_exh*V_T.CD8 * H_stiff_Texh * (1-CD8_pex/cap)`, where `H_stiff_Texh = stiffness^n_Texh/(E_50_Texh^n_Texh + stiffness^n_Texh)` and `stiffness = E_ref*(phi/phi_ref)^n_stiff`, E_ref=1.0 (kPa-scaled, ~1 kPa at normal pancreas).
- FORWARD-MODEL FORM (algebraic, 3 stiffness conditions 5/40/200 kPa): `f_exh = 100*k*H*t/(1+k*H*t)`, `H = E^n/(E_50^n+E^n)` with E in kPa.
- MISMATCH: n. The Hill is reproduced verbatim, and because model `stiffness` is kPa-scaled (E_ref=1 at ~1 kPa), the kPa Hill argument and the dimensionless E_50_Texh live on the same numeric scale — no unit/scale bug. The `100*k*H*t/(1+k*H*t)` is a fraction-observable saturating mapping, not an omitted production term.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: MED-HIGH — assumes model `stiffness` genuinely tracks kPa across the PDAC operating range (E_ref/n_stiff jointly calibrated to do so).
- NOTE: Niche cap omitted but ≈1 in vitro. k–H correlation handled by 3-point dose-response + the Saitakis IFNg/TNFa targets sharing E_50_Texh/n_Texh.

### rho_CD8_max — rho_CD8_max_PDAC_deriv001.yaml
- PRODUCTION FORM (Teff_module.m:263): logistic cap in `k_CD8_T_pro*V_T.CD8*(1 - V_T.CD8/(rho_CD8_max*V_T+cell))`; also the trafficking-cap denominator via tla_module.m:161.
- FORWARD-MODEL FORM (algebraic): observable = `rho_CD8_max` itself, equated to an upper-tail PDAC CD8 IHC density.
- MISMATCH: n. Pure identity; rho_CD8_max IS the carrying capacity, and the max observed density is where the logistic saturates (CD8 ≈ rho_CD8_max), so the equating is self-consistent.
- BIAS DIRECTION: possibly too LOW (data-interpretation: most-inflamed PDAC may not have reached true capacity), but this is sampling/percentile, not an omitted nonlinearity.
- SEVERITY: CLEAN
- CONFIDENCE: HIGH (structure); the order-of-magnitude caveat is acknowledged in the YAML.

### k_reinvig — k_reinvig_PDAC_deriv001.yaml
- PRODUCTION FORM (Teff_module.m:340): `k_reinvig*V_T.CD8_pex*phi_aPD1_C1`. Anti-PD-1 reflux from the **explicit Tpex pool** (CD8_pex), competing against k_pex_diff (→terminal), k_pex_death, and constitutive k_pex_reflux.
- FORWARD-MODEL FORM (algebraic): observable = `k_reinvig`, anchored from a steady-state exhausted-subset ratio via the identity `f = k_reinvig/(k_reinvig + k_CD8_exh_death)` (OLD lumped single-exhausted-pool topology).
- MISMATCH: y. The competition denominator in the derivation (`k_reinvig + k_CD8_exh_death`) no longer matches production: reinvigoration now competes with k_pex_diff + k_pex_death + k_pex_reflux out of a *separate* progenitor pool, NOT with terminal-exhausted death. The forward-model code comment itself flags the mapping as stale ("that mapping must be revisited in the phase-2 checkpoint-coupling pass").
- BIAS DIRECTION: indeterminate, likely too LOW for the new topology — the old denominator used the terminal-death rate (k_CD8_exh_death ≈ 0.15/day) where the new effective competing outflow from Tpex (k_pex_diff+k_pex_death+k_pex_reflux) differs; the anchor was built for a competition that no longer exists.
- SEVERITY: MED-HIGH (genuine topology/structure mismatch, not just a missing multiplicative factor).
- CONFIDENCE: HIGH — confirmed by the in-code comment; arm is inert at baseline (phi_aPD1_C1=0) so it only matters under nivo, but the anchor is provably mis-derived.
- NOTE: The biggest *structural* defect in this cohort. Needs re-derivation against the Tpex topology before it constrains checkpoint-response scenarios.

### K_C_exh — K_C_exh_PDAC_deriv001.yaml
- PRODUCTION FORM (Teff_module.m:273; also Th_module.m:158): antigen-load EC50 in `C_total/(C_total+K_C_exh+cell)`.
- FORWARD-MODEL FORM (direct_fit, LCMV NP396 inoculum dose-response): fits K_C_exh to fractional exhaustion loss vs antigen dose, n=1 Hill.
- MISMATCH: n. The EC50 is fit through the same Michaelis/Hill saturation that production uses; this is the matching nonlinearity, not an omitted one.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: MED — units are pfu treated as an abstract antigen-load scale (translation to C_total via translation_sigma), and digitized ratios exceed 1 forcing a fractional-loss reparam; both are data/units issues, not structural omissions.

### k_cell_clear — k_cell_clear_PDAC_deriv001.yaml
- PRODUCTION FORM (Teff_module.m:278; simbio_init.m:78; broadly across modules): `k_cell_clear*V_T.CD8*(K_C2_recruit/(C_total^2+K_C2_recruit))` — antigen-clearance funnel, gated to engage only as C_total→0.
- FORWARD-MODEL FORM (first_order_decay, irradiated mouse thymus apoptotic clusters): `dA/dt = -k_cell_clear*A`. Pure first-order.
- MISMATCH: n. The `K_C2_recruit/(C^2+K_C2_recruit)` gate is a model-side switch that is conceptually =1 in the tumor-free apoptosis assay (clearance fully on); production simply gates the *same* max clearance rate by tumor presence. The assay measures the unthrottled intrinsic rate.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: HIGH (structure). Interpreted as upper-bound clearance (efficient lymphoid environment) — translation, not structural.

### E_50_Texh_IFNg — E_50_Texh_IFNg_PDAC_deriv001.yaml
- PRODUCTION FORM: same H_stiff_Texh Hill as k_stiff_CD8_exh (E_50_Texh, n_Texh), stiffness kPa-scaled.
- FORWARD-MODEL FORM (direct_fit, Saitakis2017, 3 stiffness 0.5–100 kPa): `H = E^n/(E_50^n+E^n)` on cytokine output; nuisance IFNg_max absorbs absolute scale.
- MISMATCH: n. Hill faithful; kPa↔dimensionless-stiffness scale consistent (E_ref=1). IFNg_max nuisance correctly soaks the scale.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: HIGH

### E_50_Texh_TNFa — E_50_Texh_TNFa_PDAC_deriv001.yaml
- PRODUCTION FORM: same H_stiff_Texh Hill (E_50_Texh, n_Texh).
- FORWARD-MODEL FORM (direct_fit, Saitakis2017 TNFα readout): identical Hill structure, nuisance TNFa_max for scale; second independent observable sharing E_50_Texh/n_Texh.
- MISMATCH: n. Faithful, scale-consistent.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: HIGH

---

## Ranked flags
(MISMATCH=y only; HIGH→LOW)

| param | omitted / mismatched term | bias dir | severity | confidence |
|---|---|---|---|---|
| k_reinvig | competition denominator from OLD lumped-pool identity `k_reinvig/(k_reinvig+k_CD8_exh_death)`; production now refluxes from explicit Tpex pool vs k_pex_diff+k_pex_death+k_pex_reflux (code-comment-confirmed stale) | indeterminate (likely too LOW) | MED-HIGH | HIGH |
| k_CD8_basal_exh | `(1-H_PD1_C1)` PD-1 gate (and antigen Hill) treated as 1; PD-1 plausibly engaged in chronic-flu assay | too LOW | MED | MED |
| k_Treg_CD8_exh | Treg-competition denominator `Tregs_/(CD8+Tregs_)` assumed saturating (=1) in WT B16 | too LOW | MED | MED |

## Clean
k_CD8_death (linear death + division-bookkeeping) · k_CD8_exh_death (linear; saturating form is fraction-observable) · k_CD8_pro (unthrottled LN cascade; doubling-rate identity) · k_C_CD8_exh (assay PD-L1+ EVs make H_PD1_C1≈1 valid) · k_stiff_CD8_exh (Hill faithful, kPa scale consistent) · rho_CD8_max (algebraic carrying-capacity identity) · K_C_exh (matching antigen Hill) · k_cell_clear (gate is model-side switch, =1 in tumor-free assay) · E_50_Texh_IFNg · E_50_Texh_TNFa.

Cohort-wide caveat (not a flag): the `(1 - CD8_pex/(rho_pex_max*V_T+cell))` niche cap on all four exhaustion routes is omitted by every exhaustion forward model but ≈1 in the assays (no progenitor reservoir in vitro), so it does not bias the inferred intrinsic rates; it only throttles realized TME flux downstream.
