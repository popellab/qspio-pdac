# C1 — CAF dynamics / PSC activation / stromal capacity forward-model audit

Read-only audit. Production reactions are in `core/modules/fibroblast_module_enhanced.m`.
Pattern audited: production applies a state-dependent nonlinearity (logistic/niche
cap, Hill, competitive denominator, coupling) that the in-vitro forward model omits
or treats as ≈1, biasing the inferred QSP parameter when that factor is far from 1
at the in-vivo operating point.

Key production forms (file:line):
- qPSC→myCAF (activation, NO logistic cap): `k_PSC_to_myCAF*qPSC*TGFb/(TGFb_50_CAF_act+TGFb)` — L536-537
- qPSC→iCAF: `k_PSC_to_iCAF*qPSC*H_IL1_eff*(1 + f_IL6_iCAF*H_IL6_iCAF)` — L541-542
- qPSC→apCAF (constitutive): `k_PSC_to_apCAF*qPSC` — L546-547
- iCAF→myCAF: `k_iCAF_to_myCAF*iCAF*TGFb/(TGFb_50_CAF_act+TGFb)` — L553-554
- myCAF→iCAF: `k_myCAF_to_iCAF*myCAF*H_IL1_eff*(1 + f_IL6_iCAF*H_IL6_iCAF)` — L558-559
- myCAF prolif (logistic on subtype-partitioned cap): `k_myCAF_prolif*myCAF*(1 - myCAF/((1-f_apCAF_of_total)*(1-f_iCAF_of_non_apCAF)*(f_stroma_max*C_total + K_stiff_niche*H_stiff_fib)+cell))` — L579-580
- iCAF/apCAF prolif: same logistic, subtype share of `(f_stroma_max*C_total + K_stiff_niche*H_stiff_fib)` — L584-590
- myCAF death: `k_myCAF_death*myCAF` (constitutive) — L626-627; PLUS eradication clearance `k_cell_clear*myCAF*(K_C2_recruit/(C_total^2+K_C2_recruit))*(1-H_stiff_fib)` — L607-609
- qPSC encounter: `k_CAF_encounter*V_T*((k_CAF_const-(qPSC/V_T))/k_CAF_const)` — L526-527
- C_max: `(C_cap0 + V_T.K + k_stroma_support*(k_stroma_myCAF*myCAF+k_stroma_iCAF*iCAF+k_stroma_apCAF*apCAF))*(1 - phi_collagen/(phi_collagen+phi_col_50_Kmax))` — L355
- H_IL1_eff (saturating, capped at 1+Emax_IL1R1, with ^n_IL1): IL1_ratio=`IL1/(IL1_50*(1+Emax_IL1R1*TGFb/(TGFb_50_IL1R1+TGFb)))`, H=`IL1_ratio^n_IL1/(1+IL1_ratio^n_IL1)` — L469-475

---

### f_stroma_max — f_stroma_max_ogawa2021_PDAC_deriv001
PRODUCTION FORM: f_stroma_max enters the CAF carrying capacity additively-with-a-second-term:
total CAF cap = `f_stroma_max*C_total + K_stiff_niche*H_stiff_fib` (L580/585/590), and the
whole C_max is then multiplied by the collagen ECM barrier `(1-phi/(phi+phi_col_50_Kmax))` (L355).
Realized CAF:cancer ratio ≈ `f_stroma_max + K_stiff_niche*H_stiff_fib/C_total`.
FORWARD-MODEL FORM: maps the observed (ACTA2+FAP)/(CAF+collagen) area fraction to a single
count ratio `f_stroma_max`, treating the observed CAF:cancer ratio as = f_stroma_max alone
(nuisance densities convert count→area).
MISMATCH: y — omits the additive stiffness-niche term `K_stiff_niche*H_stiff_fib` (and the
multiplicative ECM barrier). The whole observed CAF abundance is attributed to f_stroma_max.
BIAS DIR: too HIGH (f_stroma_max absorbs the stiffness-niche CAF contribution). Partly opposed
by incomplete logistic saturation (realized < cap), but in stiff PDAC ECM H_stiff_fib→1 so the
additive niche term dominates.
SEVERITY: MED-HIGH (depends on K_stiff_niche*H_stiff_fib magnitude vs f_stroma_max*C_total at diagnosis).
CONFIDENCE: MED.
NOTE: f_stroma_max is the literature-anchored TOTAL-CAF budget scale; over-estimating it inflates
the stromal carrying-capacity ceiling. This is the stiffness-niche omission called out in the domain watch.

### k_stroma_support — k_stroma_support_PDAC_deriv001 (Xu2010)
PRODUCTION FORM: `C_max = (C_cap0 + V_T.K + k_stroma_support*Σ(k_stroma_subtype*CAF))*(1 - phi/(phi+phi_col_50_Kmax))` (L355).
The stromal-support term is multiplied by the state-dependent collagen ECM barrier (<1) and weighted by
subtype-specific k_stroma_{myCAF,iCAF,apCAF} (1.0/0.2/0.05).
FORWARD-MODEL FORM: `density_with_PSC = density_without_PSC*(1 + k_stroma_support*psc_per_cancer)` — bare
linear scaling, NO ECM barrier, NO subtype weights (bulk PSC count).
MISMATCH: y — omits the `(1-phi/(phi+phi_col_50_Kmax))` barrier multiplier. Adding PSCs raises myCAF→collagen,
lowering the barrier (negative feedback) — the forward model fits k_stroma_support to the NET observed density
gain; the QSP then re-applies the barrier downstream, double-counting the suppression.
BIAS DIR: too LOW (net-effect fit, barrier reapplied in production). Subtype-weight omission is ~neutral if
co-injected PSCs become myCAF-dominant (weight 1.0).
SEVERITY: MED (PDAC phi high → barrier substantially <1 at operating point).
CONFIDENCE: MED.
NOTE: k_stroma_support is the global stromal-capacity scale; biasing it low under-feeds the carrying capacity.

### k_stroma_support — k_stroma_support_hwang2008_PDAC_deriv001
PRODUCTION FORM: same C_max as above (L355): stromal-support term × state-dependent ECM barrier × subtype weights.
FORWARD-MODEL FORM: tumor weight = basal + `α*(k_stroma_support*HPSC + bxpc3)*ecm_saturation_factor*v_c*ρ + HPSC mass`.
Includes a FIXED nuisance `ecm_saturation_factor` standing in for the barrier; omits subtype weights and C_cap0.
MISMATCH: y (partial) — the ECM barrier is included only as a constant nuisance, not the state-dependent
`(1-phi/(phi+phi_col_50_Kmax))` that varies with the co-injected PSC dose (1:1 vs 1:5 differ in collagen→phi→barrier).
BIAS DIR: too LOW (same direction as Xu2010, but mitigated by the explicit ecm_saturation_factor lump).
SEVERITY: MED-LOW (barrier acknowledged, just dose-invariant).
CONFIDENCE: MED.
NOTE: Cleaner than the Xu2010 sibling because the barrier is at least represented.

### k_myCAF_to_iCAF — k_myCAF_to_iCAF_PDAC_deriv001 (Zhang2025)
PRODUCTION FORM: `k_myCAF_to_iCAF*myCAF*H_IL1_eff*(1 + f_IL6_iCAF*H_IL6_iCAF)` (L558-559).
FORWARD-MODEL FORM: two-state algebraic, `k_fwd_EIPA = k_myCAF_to_iCAF*H_IL1_EIPA*(1 + f_IL6*H_IL6_EIPA)`
with `f_IL6_iCAF_fixed = 0` (explicitly zeroed "to preserve form / avoid degeneracy"), H_IL1≈1, H_TGFb≈0.
MISMATCH: y — the IL-6 autocrine multiplier `(1 + f_IL6_iCAF*H_IL6_iCAF)` is forced to 1. If the
Zhang2025 metabolic-stress cultures (iCAFs secreting IL-6) had H_IL6>0, the inferred bare k_myCAF_to_iCAF
absorbs that feedback; production then re-applies `(1+f_IL6*H_IL6)` on top.
BIAS DIR: too HIGH at the in-vivo operating point (IL-6 present → double-counted feedback). Also H_IL1_EIPA
is hard-set to 1.0 (assumed maximal) — if true assay H_IL1<1, k inflates further.
SEVERITY: MED (magnitude scales with f_IL6_iCAF*H_IL6_iCAF in TME).
CONFIDENCE: MED.
NOTE: caf_interconversion (Biffi2019) target also omits this same IL-6 term for the reverse rate (rationale
states "IL-6 autocrine feedback omitted for tractability"); but there k_myCAF_to_iCAF is only weakly identified.

### k_PSC_to_apCAF — k_PSC_to_apCAF_PDAC_deriv001 (Huang2022)
PRODUCTION FORM: apCAF abundance is set by (a) constitutive activation `k_PSC_to_apCAF*qPSC` (NO Hill gate,
unlike myCAF/iCAF which carry H_TGFb / H_IL1_eff), (b) logistic prolif capped at `f_apCAF_of_total*cap_total`
(L589-590), and (c) k_apCAF_prolif/k_apCAF_death. The steady-state apCAF FRACTION is pinned by the
carrying-capacity simplex (f_apCAF_of_total), not by the activation branching ratio.
FORWARD-MODEL FORM: `f_apCAF = k_PSC_to_apCAF/(k_PSC_to_apCAF+k_PSC_to_iCAF+k_PSC_to_myCAF)` — pure activation
branching ratio, assuming "loss and proliferation rates of the three subtypes are comparable" and ignoring
the per-reaction Hill gates.
MISMATCH: y — omits the activation Hill gates (myCAF×H_TGFb, iCAF×H_IL1_eff, apCAF×1) AND the cap-simplex /
prolif / death asymmetries that actually determine subtype fractions in production.
BIAS DIR: ambiguous; most likely too LOW (observed apCAF rarity is attributed entirely to a small activation
rate, when in production rarity also comes from the small f_apCAF_of_total cap and low k_apCAF_prolif).
SEVERITY: MED (the observable the model maps to is not actually governed by the inferred ratio).
CONFIDENCE: MED-LOW (2 observables, 3 activation rates → weakly identified; partner-constrained by the TGFb
activation targets for k_PSC_to_myCAF).
NOTE: structural/identifiability mismatch rather than a simple throttle factor.

### k_myCAF_death — k_myCAF_death_PDAC_deriv001 (Kisseleva, liver fibrosis resolution)
PRODUCTION FORM: constitutive `k_myCAF_death*myCAF` (L626-627) is faithfully first-order; BUT total myCAF
removal also includes a separate stiffness-gated eradication-clearance reaction
`k_cell_clear*myCAF*(K_C2_recruit/(C_total^2+K_C2_recruit))*(1-H_stiff_fib)` (L607-609).
FORWARD-MODEL FORM: `total_HSC = non_mfb + alpha_SMA_fib*exp(-k_myCAF_death*t)` — single first-order decay
attributing the whole fibrosis-resolution MFB loss to k_myCAF_death.
MISMATCH: y (pathway conflation) — fibrosis resolution (stimulus withdrawn, no cancer) is the analog of the
tumor-absent eradication-clearance regime, not the constitutive (tumor-present) death the parameter is used for.
BIAS DIR: too HIGH (resolution clearance is faster than constitutive turnover; the eradication pathway's
contribution is folded into k_myCAF_death).
SEVERITY: MED.
CONFIDENCE: MED (the k_myCAF_death reaction itself is plain first-order — this is a data-regime mismatch,
not a missing factor on the same reaction).
NOTE: identifiability_notes already concede "effective k absorbs both apoptosis and inactivation pathways."

### k_iCAF_to_myCAF / TGFb_50_CAF_act / k_iCAF_prolif / k_myCAF_prolif — caf_interconversion_PDAC_deriv001 (Biffi2019)
PRODUCTION FORM: iCAF→myCAF `k_iCAF_to_myCAF*iCAF*TGFb/(TGFb_50_CAF_act+TGFb)` (L553-554); prolif logistic
on cap (L580/585).
FORWARD-MODEL FORM: custom ODE with `interconv_fwd = k_im*H_TGFb*i_mix` (H_TGFb=tgfb/(ec50+tgfb)) and logistic
prolif `k*X*(1-(X/K_well)^n)` with K_well a fitted nuisance.
MISMATCH: n for k_iCAF_to_myCAF and the prolif rates — the interconversion Hill matches production exactly,
interconversion has no logistic cap in production, and the prolif throttle is reproduced via the K_well nuisance
(throttle NOT omitted, just relabeled). TGFb_50_CAF_act enters identically.
BIAS DIR / SEVERITY: — / CLEAN for k_iCAF_to_myCAF, k_iCAF_prolif, k_myCAF_prolif, TGFb_50_CAF_act.
NOTE: H_IL1_eff form differs from production — forward uses UNBOUNDED linear TGFb antagonism
`il1/(ec50_il1*(1+tgfb/ec50_il1r1)+il1)` (no Emax cap, no `^n_IL1`); production saturates at (1+Emax_IL1R1)
and raises to `^n_IL1`. This biases the co-inferred IL1_50 / TGFb_50_IL1R1 (scale-centering EC50s, low priority),
and the omitted `(1+f_IL6_iCAF*H_IL6_iCAF)` biases the weakly-identified reverse rate k_myCAF_to_iCAF (see its row).

### k_iCAF_prolif / k_myCAF_prolif — caf_prolif_rates_PDAC_deriv001
PRODUCTION FORM: logistic prolif on subtype-partitioned cap (L580/585).
FORWARD-MODEL FORM: Richards logistic `x(t)=K/(1+((K/x0)^n-1)exp(-k n t))^(1/n)` with K_well, n_logistic nuisances.
MISMATCH: n — the in-vitro logistic throttle (well capacity) is explicitly modeled and fitted, so the recovered
k is the MAXIMAL rate constant, exactly what production uses; the in-vivo stromal cap is a separate downstream factor.
BIAS DIR / SEVERITY: — / CLEAN.
NOTE: This is the CORRECT pattern (vs the k_CD8_T_pro defect) — saturation is captured, not omitted.

### k_myCAF_prolif — k_myCAF_prolif_PDAC_deriv001 (BrdU)
PRODUCTION FORM: logistic prolif (L580).
FORWARD-MODEL FORM: `brdu_pct = (1-exp(-k_myCAF_prolif*t_label))` — PURE exponential, NO logistic term.
MISMATCH: omits the throttle in form, BUT the assay is 10% FCS subconfluent (operating-point throttle≈1; the
error model uses ONLY the saturating-FCS condition to recover the maximal rate).
BIAS DIR / SEVERITY: — / CLEAN (throttle≈1 at the in-vitro operating point → maximal rate recovered with
negligible bias).
NOTE: identifiability_notes flag the current prior (0.15/day) as possibly too LOW vs the 0.24–0.92/day estimates —
that is a prior-scale concern, not a forward-model throttle bias.

### k_apCAF_prolif — k_apCAF_prolif_PDAC_deriv001 (Jiang2024)
PRODUCTION FORM: logistic apCAF prolif on `f_apCAF_of_total*cap_total` (L589-590).
FORWARD-MODEL FORM: pure exponential `dCAF = k_apCAF_prolif*CAF` (logistic "approximated as ~1"); 3CK-induced
senescent CAFs proxy apCAFs.
MISMATCH: omits the throttle in form, BUT Jiang2024 0–7 d curves show monotonic non-saturating growth
(operating-point throttle≈1).
BIAS DIR / SEVERITY: — / CLEAN on the throttle axis (maximal rate recovered).
NOTE: residual risk is the DATA-MAPPING proxy (3CK-senescent CAF ≈ apCAF), not a forward-model nonlinearity omission.

### k_PSC_to_myCAF / TGFb_50_CAF_act / k_myCAF_prolif — k_psc_activation_PDAC_deriv002
PRODUCTION FORM: activation `k_PSC_to_myCAF*qPSC*H_TGFb` (NO logistic cap, L536-537) + prolif logistic (L580).
FORWARD-MODEL FORM: ODE `dA = k_act*h_tgfb*Q + k_pro*A*(1-total/K)`; h_tgfb=tgfb/(ec50+tgfb), K a nuisance well cap.
MISMATCH: n — activation Hill matches; activation carries no production logistic cap; prolif throttle reproduced
via K nuisance.
BIAS DIR / SEVERITY: — / CLEAN.

### k_PSC_to_myCAF / TGFb_50_CAF_act / k_myCAF_prolif — psc_activation_myCAF_PDAC_deriv001 (Biffi2019)
PRODUCTION FORM: same activation + prolif as above.
FORWARD-MODEL FORM: ODE `activation = k_act*H_TGFb*q_act`; logistic prolif with K_well, n_logistic.
MISMATCH: n — matches production activation Hill and reproduces the prolif throttle via nuisance well cap.
BIAS DIR / SEVERITY: — / CLEAN.

### TGFb_50_CAF_act / k_PSC_to_myCAF — TGFb_50_CAF_act_PDAC_deriv001
PRODUCTION FORM: activation `k_PSC_to_myCAF*qPSC*TGFb/(TGFb_50_CAF_act+TGFb)` (NO logistic cap on activation, L536-537).
FORWARD-MODEL FORM: `alpha_SMA_frac = 1-exp(-k_act*H_TGFb*t)`, analytic solution of pure first-order Q→A
with Q+A const (no prolif/death).
MISMATCH: n — activation Hill and rate match production exactly; the observable is the activated FRACTION, and
production activation has no carrying-capacity throttle, so no omitted nonlinearity.
BIAS DIR / SEVERITY: — / CLEAN.

### k_CAF_encounter / k_CAF_const — k_CAF_encounter_PDAC_deriv001 (Apte1998/Tansi2024)
PRODUCTION FORM: `k_CAF_encounter*V_T*((k_CAF_const-(qPSC/V_T))/k_CAF_const)` → per-density first-order approach
to k_CAF_const (L526-527); qPSC is ALSO drained by activation (k_PSC_to_*) and constitutive death (k_qpsc_death).
FORWARD-MODEL FORM: `qPSC_density(t)=k_CAF_const*(1-exp(-(k_CAF_encounter/k_CAF_const)*t))` — exact analytic
solution of the encounter saturation; nuisance scale maps density→fraction.
MISMATCH: minor — the encounter `(k_CAF_const-q)/k_CAF_const` saturation is reproduced EXACTLY; only the qPSC
drains (activation + death) are omitted, which in production lower the realized plateau below k_CAF_const and
speed the apparent approach.
BIAS DIR: k_CAF_encounter modest HIGH (approach-rate inflated by ignoring drains), k_CAF_const plateau absorbed
by nuisance scale.
SEVERITY: LOW. CONFIDENCE: LOW-MED.
NOTE: the target's own saturation nonlinearity is faithfully reproduced — this is the cleanest of the set.

---

## Ranked flags

| param | omitted term | bias dir | severity | confidence |
|---|---|---|---|---|
| f_stroma_max | additive `K_stiff_niche*H_stiff_fib` niche term (+ ECM barrier) on CAF cap | too HIGH | MED-HIGH | MED |
| k_stroma_support (Xu2010) | `(1-phi/(phi+phi_col_50_Kmax))` collagen ECM barrier on C_max | too LOW | MED | MED |
| k_myCAF_to_iCAF | `(1 + f_IL6_iCAF*H_IL6_iCAF)` IL-6 autocrine multiplier (forced =1) | too HIGH | MED | MED |
| k_PSC_to_apCAF | activation Hill gates + cap-simplex/prolif/death asymmetry (branching-ratio fallacy) | LOW (likely) | MED | MED-LOW |
| k_myCAF_death | stiffness-gated eradication-clearance pathway folded into constitutive death | too HIGH | MED | MED |
| k_stroma_support (Hwang2008) | state-dependent ECM barrier (only a fixed nuisance, dose-invariant) | too LOW | MED-LOW | MED |
| k_CAF_encounter | qPSC drains (activation + death) omitted → approach-rate inflated | HIGH (modest) | LOW | LOW-MED |

## Clean
- k_iCAF_to_myCAF (interconversion Hill matches; no logistic cap on interconversion)
- TGFb_50_CAF_act (activation Hill matches across 3 targets; activation uncapped in production)
- k_PSC_to_myCAF (activation Hill matches; constrained by 3 activation targets)
- k_iCAF_prolif (Richards logistic with K_well nuisance → maximal rate recovered)
- k_myCAF_prolif (logistic K_well in prolif targets; BrdU pure-exp but subconfluent op-point throttle≈1)
- k_apCAF_prolif (pure-exp but non-saturating Jiang2024 data; throttle≈1)
- k_CAF_const (plateau absorbed by nuisance scale; encounter saturation reproduced exactly)
- IL1_50 / TGFb_50_IL1R1 — form mismatch in H_IL1_eff antagonism (unbounded-linear vs saturating, missing n_IL1)
  noted but LOW priority (scale-centering EC50s, weakly identified)
