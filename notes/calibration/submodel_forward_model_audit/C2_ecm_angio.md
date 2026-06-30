# C2 — ECM / collagen / stiffness / pore / angiogenesis / CAF-secreted forward-model audit

Pattern hunted: production applies a state-dependent nonlinearity (saturation,
`(1-phi/phi_col_max)` space-limit, Hill, power-law coupling, additive competing
pathway) that the submodel `forward_model` treats as ≈1 / omits → biased
inference when that factor is far from 1 at the operating point.

Production rate forms read from `core/modules/fibroblast_module_enhanced.m`,
`core/modules/cancer_module.m`, `core/modules/tla_module.m`. Read-only; nothing edited.

---

### E_ref — E_ref_PDAC_deriv001
PRODUCTION FORM: `stiffness = E_ref * (phi_collagen/phi_col_ref)^n_stiff` (fibroblast L287).
FORWARD-MODEL FORM: identity, `E_ref_kPa = E_ref`.
MISMATCH: n. Identity returns the reference-stiffness coefficient; no production nonlinearity to drop. CLEAN.

### E_50_fib / n_fib — E_50_fib_PDAC_deriv001
PRODUCTION FORM: `H_stiff_fib = stiffness^n_fib/(E_50_fib^n_fib + stiffness^n_fib)` (L295), with `stiffness` dimensionless kPa-scaled (E_ref~1 kPa).
FORWARD-MODEL FORM: Hill (`curve: hill`, ec50=E_50_fib, n=n_fib) of YAP nuc/cyt ratio vs substrate Young's modulus E (kPa) — x_input is direct substrate stiffness.
MISMATCH: n. Same Hill functional form; substrate-E directly stands in for production `stiffness` under the E_ref≈1 kPa convention. CLEAN.

### stiffness power law (E_ref, n_stiff, phi_col_ref) — stiffness_collagen_power_law_PDAC_deriv001
PRODUCTION FORM: `stiffness = E_ref * (phi_collagen/phi_col_ref)^n_stiff` (L287).
FORWARD-MODEL FORM: `power_law` coefficient=E_ref, exponent=n_stiff, reference_x=phi_col_ref — identical structure, x=phi_gel.
MISMATCH: n. Exact production form inverted. CLEAN (underdetermined alone, but no omitted term).

### d_pore_ref / phi_col_ref — d_pore_ref_phi_col_ref_PDAC_deriv001
PRODUCTION FORM: `d_pore = d_pore_ref*(phi_col_ref/(phi_collagen+1e-6))^0.5` (L246).
FORWARD-MODEL FORM: same `d_pore = d_pore_ref*(phi_col_ref/phi)^0.5`.
MISMATCH: n. CLEAN.

### d_crit_APC / n_pore — d_crit_APC_PDAC_deriv001
PRODUCTION FORM: `H_pore_APC = 1/(1+(d_pore/d_crit_APC)^n_pore)` (L254).
FORWARD-MODEL FORM: `P_pass(d) = pmax*d^n/(d_crit_APC^n + d^n)` = `1 - H_pore_APC/pmax`; x = measured channel widths.
MISMATCH: n. Consistent inversion of the same pore-exclusion Hill. CLEAN.

### d_crit_T / n_pore — d_crit_T_n_pore_PDAC_deriv001
PRODUCTION FORM: `H_pore_T = 1/(1+(d_pore/d_crit_T)^n_pore)` (L250) — exclusion.
FORWARD-MODEL FORM: `transmigration = (d_pore/d_crit_T)^n/(1+(d_pore/d_crit_T)^n)` = permissive fraction = `1 - H_pore_T`; d_pore injected as x.
MISMATCH: n. Complement of the same Hill; consistent. CLEAN.

### phi_col_50_Kmax — phi_col_50_Kmax_PDAC_deriv001
PRODUCTION FORM: carrying-capacity ECM barrier `C_max *= (1 - phi_collagen/(phi_collagen + phi_col_50_Kmax))` (L355). `phi_collagen` is **absolute bare-volume fraction** (0–1, default 0.12; PDAC ~0.3–0.5). Default phi_col_50_Kmax=2.0, explicitly ">1 = barrier never reaches half-max" (parameters_PDAC.m L2515-2517).
FORWARD-MODEL FORM: identity — returns phi_col_50_Kmax as a threshold **normalized to median clinical collagen ("fold of median", Ashina2023)**; the production Hill is not replicated.
MISMATCH: y — (a) the production saturation Hill is collapsed to an identity, and (b) the threshold is calibrated in fold-of-median units while production applies it as an absolute volume fraction against bare-normalized phi_collagen. A value learned near ~1–2 fold-of-median is applied where phi tops out at ~0.5 → the barrier under-engages relative to what the data implies.
BIAS DIR: ECM carrying-capacity barrier under-engaged (parameter effectively too HIGH vs production phi scale).
SEVERITY: MED. CONFIDENCE: LOW-MED (hinges on whether the Ashina median equals production's operating phi; if they coincide it degrades to CLEAN).
NOTE: Normalization/units reinterpretation, adjacent to but not the canonical throttle-omission; flag for unit-basis reconciliation, not a forward-model code fix per se.

### phi_col_max — phi_col_max_PDAC_deriv001
PRODUCTION FORM: logistic secretion ceiling `(1 - phi_collagen/phi_col_max)` (L650).
FORWARD-MODEL FORM: identity; max observed collagen area fraction is a lower bound on phi_col_max.
MISMATCH: n. Ceiling constant, no state-dependent term to omit. CLEAN.

### phi_col_ref — phi_col_ref_grizzi2019_PDAC_deriv001
PRODUCTION FORM: reference fraction in `d_pore`/`stiffness` power laws (L228, L246, L287).
FORWARD-MODEL FORM: `100*phi_col_ref` (fraction→percent to match Sirius-red %).
MISMATCH: n. Unit scaling only. CLEAN.

### rho_collagen (+ phi_col_ref) — rho_collagen_valderrama1991_PDAC_deriv001
PRODUCTION FORM: `phi_collagen = (V_T.collagen/rho_collagen)/(...)` (L194-201); rho material constant (L174).
FORWARD-MODEL FORM: `c_mass = phi_col_ref*rho_collagen/protein_per_wet_volume*1000` (µg/mg).
MISMATCH: n. Static algebraic conversion, no dynamic term. CLEAN.

### f_col_basal — f_col_basal_PDAC_deriv001
PRODUCTION FORM: collagen secretion `∝ (f_col_basal + (1-f_col_basal)*V_T.TGFb/(TGFb_50_col_sec+V_T.TGFb))` (L650). Max/basal fold (H_TGFb→1) = `1/f_col_basal`.
FORWARD-MODEL FORM: `fold_change = 1/f_col_basal` — implicitly assumes the experimental TGFb dose drives H_TGFb→1.
MISMATCH: y — Illsley2000 used a single **1 ng/mL TGFb1** dose (fold 1.31–1.91). That dose is plausibly near/below TGFb_50_col_sec (Fine1987's EC50 sits within 1–10 ng/mL), so H_TGFb < 1 and the measured fold understates the saturated `1/f_col_basal`. Equating the two over-estimates f_col_basal (basal floor too high → collagen secretion under-responds to TGFb).
BIAS DIR: f_col_basal HIGH. SEVERITY: MED. CONFIDENCE: MED (depends on 1 ng/mL vs the EC50).

### k_col_myCAF_sec (+ f_col_basal) — k_col_myCAF_sec_PDAC_deriv001
PRODUCTION FORM: `k_col_myCAF_sec*(1 - phi_collagen/phi_col_max)*V_T.myCAF*(f_col_basal + ...)` (L650).
FORWARD-MODEL FORM: `basal_rate = k_col_myCAF_sec*f_col_basal`, converted to pmol OHpro/1e5 cells/h.
MISMATCH: n (for the space-limit). Forward picks the basal (TGFb-free) branch and omits `(1-phi/phi_col_max)`, but the in vitro dermal-fibroblast secretion assay has negligible accumulated matrix volume fraction (phi≈0 → factor≈1), so the omission is correct in-regime; the inferred constant is the true unthrottled rate that production then throttles. CLEAN (inherits f_col_basal's saturation caveat above, but that lands on f_col_basal, not this rate).

### k_col_deg (constitutive) — k_col_deg_PDAC_deriv001
PRODUCTION FORM: `(k_col_deg + k_MMP_M2*V_T.Mac_M2/V_T*f_nascent)*V_T.collagen` (L655) — constitutive term is one of two **additive** degradation pathways.
FORWARD-MODEL FORM: `k_col_deg = FSR` (fractional synthesis = degradation at steady state), from Decaris2015 human liver D2O-labeling FSR 0.2–0.6%/day.
MISMATCH: y — in-vivo FSR is **total** collagen turnover and includes cell/MMP-mediated degradation, which production models separately via the k_MMP_M2 term. Forward attributes all of FSR to the constitutive constant. CLAUDE.md notes M2 TAMs are the dominant collagen degraders, so the constitutive share should be a minority of total turnover; equating k_col_deg=FSR double-counts (production then adds the M2 term on top → total degradation too fast, collagen too low). Tempered by f_nascent throttling the M2 term in crosslinked fibrotic ECM.
BIAS DIR: k_col_deg HIGH (collagen biased LOW in production). SEVERITY: MED. CONFIDENCE: MED.

### k_MMP_M2 (+ k_col_deg) — k_MMP_M2_PDAC_deriv001
PRODUCTION FORM: M2 term gated by `f_nascent = phi_cross_50/(phi_cross_50+phi_collagen)` (L655, L172).
FORWARD-MODEL FORM: `log_frac = -(k_base + k_MMP_M2*f_M2_eff*monocyte_density)*t` — omits `f_nascent`.
MISMATCH: n. The fresh in vitro fibroblast+monocyte collagen gel is uncrosslinked (phi small / no LOX) → f_nascent≈1; omitting it is correct in-regime, and this is the explicit design intent of phi_cross_50 ("reconciles fresh-gel in vitro MMP rates phi~0→f_nascent~1 with in vivo fibrotic half-life"). k_MMP_M2 is the true max MMP rate constant; production throttles it via f_nascent. CLEAN.

### TGFb_50_col_sec — TGFb_50_col_sec_PDAC_deriv001
PRODUCTION FORM: `V_T.TGFb/(TGFb_50_col_sec + V_T.TGFb)` inside collagen secretion (L650).
FORWARD-MODEL FORM: Hill (ec50=TGFb_50_col_sec, baseline=Coll_baseline_nmol, maximum=Coll_max_nmol) of hydroxyproline vs TGFb dose; `(1-phi/phi_col_max)`≈1 for the confluent IMR-90 monolayer.
MISMATCH: n. Same EC50 in the same Hill; the f_col_basal offset is absorbed by the fitted baseline. CLEAN.

### f_IL6_iCAF — f_IL6_iCAF_PDAC_deriv001
PRODUCTION FORM: iCAF formation `∝ H_IL1_eff*(1 + f_IL6_iCAF*H_IL6_iCAF)` (L542/L559).
FORWARD-MODEL FORM: `ratio = 1 + f_IL6_iCAF*H_IL6_context` (±IL6 marker ratio; H context as nuisance).
MISMATCH: n. The shared H_IL1_eff factor cancels in the ±IL6 ratio, correctly isolating the `(1 + f*H)` enhancement. CLEAN.

### IL6_50_iCAF — IL6_50_iCAF_PDAC_deriv001
PRODUCTION FORM: `H_IL6_iCAF = V_T.IL6/(IL6_50_iCAF + V_T.IL6)` (L787).
FORWARD-MODEL FORM: Hill (ec50=IL6_50_iCAF, n=1, baseline=1, max=IL6_fold_max) of pSTAT3 vs rIL6 dose.
MISMATCH: n. Same EC50/Hill. CLEAN.

### k_IL6_sec_iCAF (+ k_IL6_deg) — k_IL6_sec_iCAF_PDAC_deriv001
PRODUCTION FORM: `null->IL6` at `k_IL6_sec_iCAF*V_T.iCAF`; `IL6->null` at `k_IL6_deg*IL6*V_T` (L686/L705) — first-order.
FORWARD-MODEL FORM: steady state `C_ss = k_sec*N/(k_deg*V_L)` → pg/mL.
MISMATCH: n. Plain first-order secretion/clearance. CLEAN.

### k_CCL5_sec_iCAF — k_CCL5_sec_iCAF_PDAC_deriv001
PRODUCTION FORM: `null->CCL5` at `k_CCL5_sec_iCAF*V_T.iCAF` (L733) — first-order.
FORWARD-MODEL FORM: accumulation `C(t)=k_sec_pg*(1-e^{-k_deg t})/k_deg`.
MISMATCH: n. First-order. CLEAN.

### k_CXCL12_sec_cancer (+ k_CXCL12_deg) — k_CXCL12_sec_cancer_PDAC_deriv001
PRODUCTION FORM: `null->CXCL12` at `k_CXCL12_sec_cancer*C_total`; `k_CXCL12_deg*CXCL12*V_T` (L674/L679) — first-order.
FORWARD-MODEL FORM: accumulation to steady state.
MISMATCH: n. First-order. CLEAN.

### k_CXCL12_sec_iCAF (+ k_CXCL12_deg) — k_CXCL12_sec_iCAF_PDAC_deriv001 / deriv002
PRODUCTION FORM: `null->CXCL12` at `k_CXCL12_sec_iCAF*V_T.iCAF` (L669) — first-order.
FORWARD-MODEL FORM: deriv001 growth+secretion analytic; deriv002 steady state `C_ss=k_sec*n_cells/(k_deg*V_L)`.
MISMATCH: n. First-order secretion; deriv001 adds an exponential-growth correction for cell count, not a production term. CLEAN (both).

### k_CXCL13_deg — k_CXCL13_deg_PDAC_deriv001
PRODUCTION FORM: appears in QSS denominators of the CXCL13 assignment (tla_module L115).
FORWARD-MODEL FORM: `t_half = ln(2)/k_CXCL13_deg` from MCP-1 half-life proxy.
MISMATCH: n. First-order decay constant. CLEAN.

### k_CXCL13_ff — k_CXCL13_ff_PDAC_deriv001
PRODUCTION FORM: feedforward term `k_CXCL13_ff*V_T.CD8_TLA/(k_CXCL13_deg*(TLA+1e-6)*V_T)` in the CXCL13 QSS assignment (tla_module L115).
FORWARD-MODEL FORM: `batch_accumulation`, no code — measured CXCL13 concentration from CD8 TIL constrains the per-cell ff secretion constant directly.
MISMATCH: n (for the omission pattern). Production embeds the constant in an unusual `1/(TLA+1e-6)` QSS algebra, but the assay constrains the secretion rate constant itself; no saturation/throttle is applied to the constant in-regime. CLEAN (note: production QSS form is structurally idiosyncratic — out of scope here).

### k_CXCL13_sec — k_CXCL13_sec_PDAC_deriv001
PRODUCTION FORM: `k_CXCL13_sec*V_ID.mAPC/(k_CXCL13_deg*V_T)` in CXCL13 QSS (tla_module L115).
FORWARD-MODEL FORM: `batch_accumulation`, no code — LPS/IL10 macrophage CXCL13 concentration constrains the secretion constant.
MISMATCH: n. Direct rate-constant measurement. CLEAN.

### k_vas_Csec — k_vas_Csec_PDAC_deriv001
PRODUCTION FORM: `null->VEGF` at `k_vas_Csec*C_total` (cancer_module L106) — first-order.
FORWARD-MODEL FORM: `mass = k*norm_cells*t_day` (VEGF accumulation per 1e6 cells).
MISMATCH: n. First-order. CLEAN.

### k_vas_decay — k_vas_decay_PDAC_deriv001
PRODUCTION FORM: `V_T.K -> null` at `k_vas_decay*V_T.K*(max(C_total,0)/cell*vas_inhib_vol_scale)^(2/3)` (cancer_module L109) — Hahnfeldt-1999 endogenous-inhibition **surface power-law coupling to tumor burden**. `vas_inhib_vol_scale=2.57e-6` so `C_total/cell*scale` = tumor volume in mm^3; `(vol)^(2/3)` ≈ 580 for a ~3 cm (≈1.4e4 mm^3) tumor.
FORWARD-MODEL FORM: `first_order_decay`, `K_rel(t)=exp(-k_vas_decay*t)`, fit to Cao2014 BxPC-3 xenograft Fp decline (~5–10% over 21 d ≈ 0.003/day). The `(C_total)^(2/3)` factor is set to 1.
MISMATCH: y — the production surface-inhibition power-law is omitted entirely. The forward equates k_vas_decay to the bare net decay observed in a macroscopic tumor; production then re-multiplies by `(vol)^(2/3)` ≈ 10^2–10^3 at diagnosis, giving an effective vascular-collapse rate ~O(1/day) — physiologically implausible.
BIAS DIR: k_vas_decay HIGH (vasculature/carrying-capacity K collapses far too fast in production). SEVERITY: HIGH. CONFIDENCE: MED-HIGH (structural omission certain; exact effective magnitude depends on operating tumor size, but the factor is ≫1 at every macroscopic scale, including the fit's own xenograft).

### k_vas_growth — k_vas_growth_PDAC_deriv001
PRODUCTION FORM: `null->V_T.K` at `k_vas_growth*C_total*V_T.VEGF/(V_T.VEGF+VEGF_50)` (cancer_module L108) — Hill-gated by VEGF.
FORWARD-MODEL FORM: `D_late = D_early + k_vas_growth*H_vegf*∫C_norm dt` with `H_vegf=1.0` **assumed saturating**.
MISMATCH: y (soft) — the VEGF Hill is assumed at its saturated limit. If VEGF was sub-saturating in the PANC-1 orthotopic 4–8 wk window, the forward over-states the gate (1 vs <1) and under-estimates k_vas_growth; production then re-applies the Hill → vascular growth too slow.
BIAS DIR: k_vas_growth LOW (if regime sub-saturating). SEVERITY: LOW-MED. CONFIDENCE: LOW (documented assumption; plausibly saturating in an angiogenic tumor).

### k_vas_myCAF_sec — k_vas_myCAF_sec_PDAC_deriv001
PRODUCTION FORM: `null->VEGF` at `k_vas_myCAF_sec*V_T.myCAF` (fibroblast L793) — first-order.
FORWARD-MODEL FORM: `conc = k_sec*cells_norm*t_day/V_well`.
MISMATCH: n. First-order. CLEAN.

### VEGF_50 — VEGF_50_PDAC_deriv001
PRODUCTION FORM: `V_T.VEGF/(V_T.VEGF+VEGF_50)` Hill in vascular growth (cancer_module L108).
FORWARD-MODEL FORM: identity — EC50 for BAE endothelial growth = VEGF_50.
MISMATCH: n. Direct EC50 identification. CLEAN.

### k_TGFb_sec_myCAF — k_TGFb_sec_myCAF_PDAC_deriv001
PRODUCTION FORM: `null->TGFb` at `f_active_TGFb*k_TGFb_sec_myCAF*V_T.myCAF` (fibroblast L520) — first-order, scaled by bioactive fraction.
FORWARD-MODEL FORM: `production_fmol = k_TGFb_sec_myCAF*1e6`.
MISMATCH: n. The `f_active_TGFb` multiplier is intentionally separate: k_TGFb_sec_myCAF is the **total** secretion rate (Bachem1992 total), and TGFb ELISAs measure total (post-activation); production applies f_active to derive bioactive. Omitting f_active in the forward is correct since the data is total. CLEAN (same design as k_MMP_M2/f_nascent).

---

## Ranked flags
| param | omitted term | bias dir | severity | confidence |
|---|---|---|---|---|
| k_vas_decay | Hahnfeldt `(C_total/cell·vas_inhib_vol_scale)^(2/3)` surface-inhibition power-law coupling (≈580× at 3 cm) | param HIGH → K collapses too fast | HIGH | MED-HIGH |
| k_col_deg | additive `k_MMP_M2·Mac_M2/V_T·f_nascent` pathway (in-vivo FSR = total turnover over-attributed to constitutive) | param HIGH → collagen too low | MED | MED |
| f_col_basal | sub-saturation of single 1 ng/mL TGFb dose (treats measured fold as max `1/f_col_basal`) | param HIGH → collagen under-responds to TGFb | MED | MED |
| phi_col_50_Kmax | C_max-suppression Hill collapsed to identity + fold-of-median vs absolute-phi normalization mismatch | barrier under-engaged | MED | LOW-MED |
| k_vas_growth | VEGF Hill assumed saturated (`H_vegf=1`) | param LOW → vascular growth too slow (if sub-saturating) | LOW-MED | LOW |

## Clean
E_ref, E_50_fib/n_fib, stiffness_collagen_power_law (E_ref/n_stiff/phi_col_ref), d_pore_ref/phi_col_ref, d_crit_APC/n_pore, d_crit_T/n_pore, phi_col_max, phi_col_ref_grizzi2019, rho_collagen, k_col_myCAF_sec, k_MMP_M2, TGFb_50_col_sec, f_IL6_iCAF, IL6_50_iCAF, k_IL6_sec_iCAF/k_IL6_deg, k_CCL5_sec_iCAF, k_CXCL12_sec_cancer/k_CXCL12_deg, k_CXCL12_sec_iCAF (deriv001+deriv002), k_CXCL13_deg, k_CXCL13_ff, k_CXCL13_sec, k_vas_Csec, k_vas_myCAF_sec, VEGF_50, k_TGFb_sec_myCAF.
