# A2 — CD4/Treg/Th + activation + trafficking + TLA + clones: forward-model faithfulness audit

READ-ONLY audit. Pattern hunted: a submodel `forward_model` infers a QSP param from in-vitro/ex-vivo data via a formula that OMITS a state-dependent nonlinearity (logistic throttle, Hill saturation, competition denominator, niche cap, coupling) which production applies — biasing the inferred param when that omitted factor is far from 1 at the in-vivo operating point.

Template (confirmed, not re-audited): `k_CD8_T_pro` — production `k*CD8*(1-CD8/cap)` logistic, forward model `1-exp(-k*tau)` omits throttle → k ~5x too LOW, HIGH.

Module reference points:
- Th proliferation (Th_module.m:216-219): `k_Th_pro_tumor*V_T.Th*(1 - V_T.Th/(rho_Th_max*V_T*(1 + alpha_Th_cap*V_T.CD8/(V_T.CD8+CD8_50_Tcap)) + cell))`. Tumoral linear Th death REMOVED 2026-06-17 → cap binds; live Th ~0.41×cap.
- Treg proliferation (Treg_module.m:222-225): `k_Treg_pro_tumor*V_T.Treg*(1 - V_T.Treg/(rho_Treg_max*V_T + cell))`. Tumoral linear Treg death REMOVED → cap binds; Treg rides AT cap (small overshoot above).
- CD8 priming mass-action (Teff_module.m:218-223): `k_T_activation_per_APC*V_LN.mcDC1*H_P1*V_LN.nCD8*H_CD4_help`. Th priming mass-action (Th_module.m:105-109): `k_T_activation_per_APC*V_LN.mcDC2*H_P1_II*V_LN.nCD4`. NO competition denominator on k_T_activation_per_APC (the old H_APC Hills were retired; only H_APC_Treg keeps the n_sites/clone competition denom, and that drives k_Treg_act, not k_T_activation_per_APC).
- N_aT cascade (cytokine_tcell_module.m:149): `N_aT = N_div_base + N_div_costim*H_CD28_APC + N_IL2_CD8*f_IL2_synaptic*V_LN.IL2/(IL2_50+f_IL2_synaptic*V_LN.IL2)`. Used as `2^N_aT` in the LN proliferation burst.

---

### rho_Th_max — rho_Th_max_PDAC_deriv001.yaml
- PRODUCTION FORM: niche carrying-capacity cap in Th_module.m:216-219; effective cap = `rho_Th_max*V_T*(1 + alpha_Th_cap*CD8/(CD8+CD8_50_Tcap))`. Linear tumoral Th death removed → cap binds; module note: live Th ~0.41×cap, total lineage ~1.6×cap (Th_exh ~2.95×Th).
- FORWARD-MODEL FORM (algebraic): `Th_density = rho_Th_max * f_occupancy`, f_occupancy = 0.5 (heuristic band 0.3-0.7). Infers rho_Th_max ≈ 2× IHC-derived Th density.
- MISMATCH: y — omits (a) the `alpha_Th_cap` CD8-inflammation multiplier that scales the cap UP (≥1) and (b) the influx-driven overshoot of the lineage above cap. Forward model uses a single static occupancy fudge.
- BIAS DIRECTION: at diagnosis (cold tumor, low CD8) the inflammation multiplier ≈1, so the dominant effect is the heuristic f=0.5 vs production live-Th occupancy ~0.41 — modest, slightly biases rho_Th_max HIGH. Under inflamed/treatment states the omitted multiplier would bias it further.
- SEVERITY: MED — at the diagnosis operating point the omitted factor is near 1; the f=0.5 heuristic already brackets the production occupancy.
- CONFIDENCE: MED.
- NOTE: this is a soft heuristic forward model (occupancy fudge), not a hard throttle omission; the band 0.3-0.7 partly absorbs the gap. Real exposure is the alpha_Th_cap multiplier if the target were ever evaluated off the cold-tumor baseline.

### k_T_activation_per_APC — k_T_activation_per_APC_PDAC_deriv001.yaml
- PRODUCTION FORM: mass-action per-DC-per-naive-T activation (Teff_module.m:218-223 CD8; Th_module.m:105-109 Th). Linear in mcDC1/mcDC2 and nCD8/nCD4 — NO competition/saturation denominator on this rate. Gated multiplicatively by antigen Hills (H_P1 / H_P1_II) and H_CD4_help.
- FORWARD-MODEL FORM: `f_engaged_20h = 1 - exp(-k_T_activation_per_APC * N_DC_experiment * t_20h_days)` — first-order engagement saturation (Miller/Marzo P14+splenic-DC scanning, high-antigen).
- MISMATCH: n. The exponential is just the time-integral of the constant per-cell hazard k·N_DC; it correctly inverts a "fraction engaged by 20h" datum into the mass-action rate constant. Production priming is plain mass-action (no logistic/Hill on k). The H_P1/H_CD4_help gates apply on top of the same k and are ≈1 in the high-antigen in-vitro assay, so they are not an omitted operating-point factor.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: MED-HIGH.
- NOTE: forward model measures the maximal scanning rate; in-vivo antigen/help gates (<1) multiply this same k in production by design, not a measurement bias.

### k_Th_basal_exh — k_Th_basal_exh_PDAC_deriv001.yaml
- PRODUCTION FORM: `k_Th_basal_exh*V_T.Th*C_total/(C_total+K_C_exh+cell)` (Th_module.m:157-159) — chronic-antigen Hill gate.
- FORWARD-MODEL FORM: first-order decay of functional Th fraction at rate k_Th_basal_exh (Lawton2024 chronic CD3/CD28 IL-2 loss). submodel_rationale explicitly assumes the cancer Hill is near-saturating (≈1) in PDAC.
- MISMATCH: n (conditional). The omitted factor is `C_total/(C_total+K_C_exh)`; with PDAC tumor cell numbers >> K_C_exh this Hill ≈1, matching the saturating in-vitro CD3/CD28 condition.
- BIAS DIRECTION: — (if the Hill is genuinely saturated at diagnosis).
- SEVERITY: CLEAN
- CONFIDENCE: MED — rests on C_total >> K_C_exh at the operating point (K_C_exh is shared with the CD8 baseline route; plausibly saturated but worth a one-line check against the diagnosis-state C_total).

### k_Th_pro_tumor — k_Th_pro_tumor_PDAC_deriv001.yaml
- PRODUCTION FORM: net renewal prefactor in the Th logistic (Th_module.m:216-219); multiplied by throttle `(1 - V_T.Th/cap)`. Operating point: live Th ~0.41×cap → throttle ~0.59.
- FORWARD-MODEL FORM (algebraic): `Ki67_fraction_CD4_TIL = k_Th_pro_tumor / k_CD4_cycle_rate` (GBM CD4 TIL Ki67). Maps bare prefactor directly to Ki67.
- MISMATCH: y — omits the logistic throttle `(1 - Th/cap)`. In-vivo Ki67 reflects REALIZED division = k_Th_pro_tumor·(1-Th/cap); forward model equates Ki67 to the bare k.
- BIAS DIRECTION: k_Th_pro_tumor inferred too LOW (forward infers the realized rate; the bare prefactor needed is realized/(1-Th/cap) ≈ realized/0.59 ≈ 1.7× higher).
- SEVERITY: MED — same defect class as k_CD8_T_pro, but throttle ~0.59 (not ≈0), so ~1.7× not ~5×.
- CONFIDENCE: MED-HIGH.
- NOTE: module comments frame k_Th_pro_tumor as a "net renewal rate that keeps its Ki67 anchor," but the equation multiplies it by the throttle, so the Ki67 anchor and the prefactor are not the same quantity once the cap binds.

### k_Th_to_Treg — k_Th_to_Treg_PDAC_deriv001.yaml
- PRODUCTION FORM: `k_Th_to_Treg*V_T.Th*H_TGFb_Th2Treg`, H_TGFb_Th2Treg = TGFb/(TGFb+TGFb_50_Th2Treg) (Th_module.m:119-121; Hill in cytokine_tcell_module.m:159).
- FORWARD-MODEL FORM: `F_Treg(t) = F_inf*(1 - exp(-k_Th_to_Treg*t))` — Foxp3+ induction time course under TGFb+IL2.
- MISMATCH: y (weak) — omits H_TGFb_Th2Treg. Intended reading: k_Th_to_Treg is the MAXIMAL conversion rate measured under the inducing (TGFb+IL2) condition, with production applying the tumor-TGFb Hill on top — the standard max-rate-at-saturating-ligand design.
- BIAS DIRECTION: only biased (too LOW) if the in-vitro TGFb dose is sub-saturating (H_invitro<1). Typical Treg-induction TGFb (~2 ng/mL ≈ 0.08 nM) sits near the default TGFb_50_Th2Treg (0.07 nM), so H_invitro could be ~0.5 — the exponential approach rate would then under-measure the max k.
- SEVERITY: LOW-MED.
- CONFIDENCE: LOW — depends on the (unstated) in-vitro TGFb concentration vs EC50.
- NOTE: F_inf nuisance absorbs the asymptotic level but NOT the rate; if the assay TGFb is near EC50 the inferred k is the assay-rate, ~2× below the production-intended max.

### k_Treg_death — k_Treg_death_PDAC_deriv001.yaml
- PRODUCTION FORM: circulating first-order death `k_Treg_death*V_{C,P,LN}.Treg` (Treg_module.m:185-193). Tumoral linear Treg death REMOVED (folded into logistic); k_Treg_death no longer sets the tumoral level.
- FORWARD-MODEL FORM (algebraic): `dstar = k_Treg_death` — identity to human Treg deuterium disappearance rate (Vukmanovic-Stejic).
- MISMATCH: n. Plain first-order death = measured disappearance rate. Faithful identity.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: HIGH.

### k_Treg_pro_tumor — k_Treg_pro_tumor_PDAC_deriv001.yaml
- PRODUCTION FORM: net renewal prefactor in the Treg logistic (Treg_module.m:222-225); throttle `(1 - V_T.Treg/cap)`. Module note: cap BINDS, Treg rides AT cap with a small overshoot ABOVE it → throttle ≈ 0 (or slightly negative) at the operating point.
- FORWARD-MODEL FORM (algebraic): `Ki67_fraction = 100*k_Treg_pro_tumor*Treg_cell_cycle_duration` (Szeponik2021 tumor Treg Ki67 30-60%). Maps bare prefactor to Ki67.
- MISMATCH: y — omits the logistic throttle, which is ≈0 here (Treg at cap). This is the most severe instance of the k_CD8_T_pro template: realized model division at steady state ≈0 while the empirical Ki67 is 30-60%, so the Ki67 anchor and the bare prefactor are structurally decoupled.
- BIAS DIRECTION: k_Treg_pro_tumor inferred too LOW relative to what would reproduce the observed Ki67 in vivo; equivalently the throttle makes the model's realized Treg Ki67 collapse far below target.
- SEVERITY: HIGH — throttle ≈0 at the operating point (cap binds), maximal decoupling.
- CONFIDENCE: MED-HIGH.
- NOTE: modelers treat k_Treg_pro_tumor as an approach-speed/overshoot parameter, but they also anchor it to a GROSS-division (Ki67) measurement; the two are inconsistent once rho_Treg_max binds.

### k_nCD8_death (+k_Treg_death) — k_nCD8_death_PDAC_deriv001.yaml
- PRODUCTION FORM: naive CD8 first-order death `k_nCD8_death*V_{C,P,LN}.nCD8` (Teff_module.m:193-201); k_Treg_death first-order (as above).
- FORWARD-MODEL FORM (algebraic): identity — observed naive-CD8 turnover = k_nCD8_death; observed Treg disappearance = k_Treg_death.
- MISMATCH: n. Plain first-order death = measured turnover/disappearance. Faithful.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: HIGH.

### k_nTreg_death — k_nTreg_death_PDAC_deriv001.yaml
- PRODUCTION FORM: naive Treg (nCD4) first-order death `k_nTreg_death*V_{C,P,LN}.nCD4` (Treg_module.m:138-146).
- FORWARD-MODEL FORM (algebraic): identity `k_nTreg_death = naiveCD4_turnover × (Ki67_naiveTreg/Ki67_naiveTconv)` under steady-state homeostasis (division≈loss).
- MISMATCH: n. Death is plain first-order; the saturating naive-proliferation Hill (K_nTreg_pro) is a separate reaction not in this death-rate identity. Faithful.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: MED-HIGH.

### k_TLA_decay — k_TLA_decay_PDAC_deriv001.yaml
- PRODUCTION FORM: TLA niche rate rule (tla_module.m:127) `d(TLA)/dt = k_TLA_form*H_CXCL13*(1-TLA) - k_TLA_decay*TLA`; k_TLA_decay is plain first-order decay of the niche fraction.
- FORWARD-MODEL FORM (algebraic): `fraction_remaining = exp(-k_TLA_decay * t)` (BALT dissolution after organizer/oxytetracycline removal).
- MISMATCH: n. With the formation/organizer term removed (matching the antibiotic-withdrawal experiment), production decay is exactly exp(-k_TLA_decay·t). Faithful.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: HIGH.

### k_TLA_egress (+k_CD8_death) — k_TLA_egress_PDAC_deriv001.yaml
- PRODUCTION FORM: CD8_TLA_act exits (tla_module.m): egress `k_TLA_egress*CD8_TLA_act`, death `k_CD8_death*CD8_TLA_act`, plus reversion `k_CD137_deact*CD8_TLA_act`.
- FORWARD-MODEL FORM (algebraic): `R = k_egress/(k_egress+k_death)*(exp((k_egress+k_death)t)-1)` — photoconversion egressed:remaining ratio (two competing first-order rates).
- MISMATCH: n (minor). Egress and death are plain first-order; the forward model is their exact competing-rate closed form. It omits the k_CD137_deact reversion channel, but the photoconversion assay tracks generic cognate-T egress vs death (no deactivation channel in the experiment), so the omission does not bias k_TLA_egress against its data.
- BIAS DIRECTION: — (reversion is a separate parameter, not an operating-point multiplier on k_TLA_egress).
- SEVERITY: CLEAN
- CONFIDENCE: MED-HIGH.

### k_TLA_form (+k_TLA_decay) — k_TLA_form_PDAC_deriv001.yaml
- PRODUCTION FORM: logistic niche formation toward a CXCL13-set ceiling (tla_module.m:127), driven by `k_TLA_form*H_CXCL13*(1-TLA)`.
- FORWARD-MODEL FORM (algebraic): `TLA(t) = (kf·H/(kf·H+kd))(1-exp(-(kf·H+kd)t))` — the EXACT closed-form ODE solution with `H_CXCL13 = 1` hard-coded.
- MISMATCH: y (mild) — omits H_CXCL13 by setting it to 1. The code comment itself flags "k_TLA_form is a lower bound if H < 1."
- BIAS DIRECTION: k_TLA_form inferred too LOW if the post-GVAX CXCL13 organizer is sub-saturating during the 14-day window (the realized driver is kf·H; attributing all of it to kf understates kf).
- SEVERITY: LOW-MED — structure is the exact ODE solution; only the saturating-H assumption is at risk.
- CONFIDENCE: LOW — depends on whether the GVAX depot saturates CXCL13.

### tla_seq_release_partition (k_TLA_seq, k_TLA_release, k_CD8_death) — tla_seq_release_partition_PDAC_deriv001.yaml
- PRODUCTION FORM: sequestration `k_TLA_seq*a_TLA*V_T.CD8` (uses the constant area fraction a_TLA≈0.0055, NOT the dynamic TLA dial), release `k_TLA_release*CD8_TLA`, death `k_CD8_death*CD8_TLA` (tla_module.m:175-200).
- FORWARD-MODEL FORM (algebraic): `dwell_h = 24/k_TLA_release`; `LA:nonLA density ratio = k_TLA_seq*(1-a_tla)/(k_TLA_release+k_CD8_death)`.
- MISMATCH: n. The ratio is the correct steady-state count partition `k_seq·a_TLA/(k_rel+k_death)` re-expressed as an areal density ratio (the a_TLA→(1-a_TLA) algebra matches production's a_TLA-scaled inflow exactly). The dwell `1/k_release` omits the death and (baseline-floor) activation-conversion exits, but on the hours-scale dwell those are negligible (k_CD8_death~0.1/day, urelumab off at baseline).
- BIAS DIRECTION: — (negligible omitted exits).
- SEVERITY: CLEAN
- CONFIDENCE: MED-HIGH.

### CD137_50 — CD137_50_PDAC_deriv001.yaml
- PRODUCTION FORM: `H_CD137_T = V_T.aCD137/(V_T.aCD137 + CD137_50)` (tla_module.m:95) — clean single-ligand occupancy Hill.
- FORWARD-MODEL FORM (algebraic): `functional_EC50_nM = CD137_50` — identity to a measured functional EC50.
- MISMATCH: n. EC50 enters a plain saturation Hill with no competition denominator or ligand shift; direct identity is faithful (despite the domain-watch flag on CD137_50).
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: HIGH.

### k_CD137_act — k_CD137_act_PDAC_deriv001.yaml
- PRODUCTION FORM: `k_CD137_act*(f_act_base + (1-f_act_base)*H_CD137_T)*V_T.CD8_TLA` (tla_module.m:183-184); at saturating urelumab H_CD137_T→1 so rate→k_CD137_act.
- FORWARD-MODEL FORM (algebraic): `surface_CD137_MFI(t) = MFI_plateau*(1-exp(-k_CD137_act*t))` at saturating anti-CD137 agonist.
- MISMATCH: n. First-order rise to plateau = the conversion at rate k_CD137_act under saturating agonist (the production-intended maximal rate); the H_CD137_T and f_act_base gates multiply this same k in production by design.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: MED-HIGH.

### PD1_50 / n_PD1 — PD1_50_PDAC_deriv001.yaml
- PRODUCTION FORM: `H_PD1_C1 = ((PD1_PDL1+PD1_PDL2)/PD1_50)^n_PD1 / (((PD1_PDL1+PD1_PDL2)/PD1_50)^n_PD1 + 1)` (checkpoint_module.m:409) — Hill on the SUM of both PD-1:ligand complexes.
- FORWARD-MODEL FORM: builds the complex `C = R*a/(1+a)`, `a = PDL1/Kd1 + PDL2/Kd2` (competitive 2D binding, both ligands, QSS of the production kon/koff reactions), then `H = C^n_PD1/(C^n_PD1+PD1_50^n_PD1)`, `IL2 = IL2_max*(1-H)`.
- MISMATCH: n. Exemplary faithful submodel — it reproduces the dual-ligand complex SUM, the same Hill, the same EC50 and coefficient, and the (1-H) inhibition. The competitive-binding closed form is the correct QSS of the production binding network.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: HIGH.

### CD28_CD8X_50 — CD28_CD8X_50_PDAC_deriv001.yaml
- PRODUCTION FORM: `H_CD28_C = ((CD28_CD80 + CD28_CD86 + 2*CD28_CD80_CD28 + PDL1_CD80_CD28)/CD28_CD8X_50)^n / (...+1)` (checkpoint_module.m:418) — EC50 acts on the SUM of bound CD28-costim COMPLEX densities.
- FORWARD-MODEL FORM (direct/algebraic): returns CD80_DC_density, CD86_DC_density, and CD28_CD8X_50 by identity; formula describes CD28_CD8X_50 as "EC50 for total CD80+CD86 (free-ligand) density for half-max costim."
- MISMATCH: y (mild) — unlike its PD1_50 sibling (which reconstructs the bound complex), this forward model identifies CD28_CD8X_50 with a FREE-LIGAND density EC50, omitting the CD28↔CD80/CD86 binding step. Production's EC50 is on the bound-complex sum.
- BIAS DIRECTION: uncertain — depends on whether the literature EC50 is reported as ligand density or complex density and on the binding occupancy.
- SEVERITY: LOW — the costim binding is high-affinity and the quantities coincide near 1:1 occupancy; only a quantity-definition mismatch.
- CONFIDENCE: LOW.

### N_IL2_CD8 — N_IL2_CD8_PDAC_deriv001.yaml
- PRODUCTION FORM: enters `N_aT = N_div_base + N_div_costim*H_CD28_APC + N_IL2_CD8*f_IL2_synaptic*IL2/(IL2_50+f_IL2_synaptic*IL2)` (cytokine_tcell_module.m:149), then proliferation burst `2^N_aT`.
- FORWARD-MODEL FORM (algebraic): `fold_increase = 2^N_IL2_CD8` (Castro IL2-IC vs control OT-I expansion).
- MISMATCH: n. The IL2-IC condition saturates the IL2 Hill (→1) while control contributes ~0 IL2-driven divisions, so the fold ratio reads the MAXIMAL added generations 2^N_IL2_CD8 — exactly the production max parameter. Production gates it by the IL2 Hill at the in-vivo operating point by design.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: MED.

### division_destiny_summation (N_div_base, N_div_costim, N_IL2_CD4) — division_destiny_summation_PDAC_deriv001.yaml
- PRODUCTION FORM: additive destiny `N_aT/N_aTh = N_div_base + N_div_costim*H_CD28_APC + N_IL2_*·IL2hill` (cytokine_tcell_module.m:149,152); burst `2^N`.
- FORWARD-MODEL FORM (algebraic): `destiny = N_div_base + N_div_costim*antiCD28/(antiCD28+EC50_CD28_div_destiny)` (Marchingo anti-CD28 dose-response) + `N_IL2_CD4` returned directly.
- MISMATCH: n. The additive base+costim·Hill summation matches production's destiny form exactly; EC50_CD28_div_destiny is a nuisance for the in-vitro anti-CD28 bead dose; at saturating dose costim→N_div_costim. Faithful.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: MED-HIGH.

### f_IL2_synaptic — f_IL2_synaptic_PDAC_deriv001.yaml
- PRODUCTION FORM: niche-to-bulk IL-2 enhancement multiplying V_LN.IL2 inside the division-destiny Hills only (cytokine_tcell_module.m:149,152).
- FORWARD-MODEL FORM (algebraic): identity — f_IL2_synaptic = geometric occupancy 1/phi_active from measured niche cluster geometry.
- MISMATCH: n. This parameter IS the correction factor for the bulk-vs-niche IL-2 discrepancy; its inference is purely geometric and maps by identity. No omitted production nonlinearity.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: MED.

### f_help_indep — f_help_indep_PDAC_deriv001.yaml
- PRODUCTION FORM: `H_CD4_help = f_help_indep + (1-f_help_indep)*V_LN.Th/(V_LN.Th+Th_50_help)` multiplying cDC1→CD8 priming (Th_module.m:89 / Teff_module.m).
- FORWARD-MODEL FORM (algebraic): `f_help_indep = (no-help priming)/(full-help priming)` — exact ratio at the two Hill limits (H=f_help_indep at Th→0, H=1 at Th→∞); common prefactors cancel.
- MISMATCH: n. The Hill is explicitly inverted at its limits; the ratio identity is exact. Faithful.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: HIGH.

### n_CD8_clones — n_CD8_clones_PDAC_deriv001.yaml
- PRODUCTION FORM: n_CD8_clones is a linear multiplier on CD8 activation commitment and free-antigen P1 per cancer cell (Teff_module.m:38).
- FORWARD-MODEL FORM (algebraic): `total_clonotypes = n_CD8_clones * n_tumors` (Meng2023, 93 reactive clonotypes / 9 PDAC).
- MISMATCH: n. Linear count, no nonlinearity. Faithful.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: HIGH.

### n_CD4_clones — n_CD4_clones_PDAC_deriv001.yaml
- PRODUCTION FORM: linear multiplier on CD4/Treg activation commitment; ALSO appears in the H_APC_Treg competition denominator `n_sites_APC*mcDC2/(...+nCD4*n_CD4_clones)` (APC_module.m:231).
- FORWARD-MODEL FORM (algebraic): `n_clones = n_CD4_clones` — identity to repertoire diversity (Kwok2012, 200-1000 clonotypes/epitope).
- MISMATCH: n. The target identifies a clone COUNT from repertoire data; the count's downstream nonlinear role in the priming denominator does not bias the direct count-identity measurement.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: MED-HIGH.

### q_Treg_T_in — q_Treg_T_in_PDAC_deriv001.yaml
- PRODUCTION FORM: `q_Treg_T_in*V_T*V_C.Treg*(C_total^2/(C_total^2+K_C2_recruit))*H_vasc` (Treg_module.m:236-237) — blood→tumor flux gated by a cancer-recruitment Hill AND vascular-access H_vasc (no CXCL12 exclusion on Treg).
- FORWARD-MODEL FORM (algebraic): `homing_fraction = q_Treg_T_in*V_T*t_min/V_blood`; code assumes the C_total recruitment Hill ≈1 (large Wang2012 tumor) and OMITS H_vasc entirely.
- MISMATCH: y — omits H_vasc (and assumes the C_total Hill saturates). In a hypovascular PDAC tumor H_vasc can be substantially <1.
- BIAS DIRECTION: if the Wang2012 assay tumor is well-vascularized (H_vasc≈1 in the assay), q_Treg_T_in is correctly inferred as the un-gated max rate and production applies H_vasc on top — faithful. Bias arises (q too HIGH) only if the assay tumor itself had reduced vascular access.
- SEVERITY: LOW-MED — q_Treg_T_in is the intended maximal extravasation rate constant; H_vasc is an in-vivo operating-point gate applied in production by design.
- CONFIDENCE: LOW — hinges on the assay tumor's vascularity.

### q_nCD8_LN_in — q_nCD8_LN_in_PDAC_deriv001.yaml
- PRODUCTION FORM: `q_nCD8_LN_in*V_C.nCD8` (Teff_module.m:210-211) — plain first-order blood→LN transport.
- FORWARD-MODEL FORM (algebraic): `q_in = q_out*ratio_LN_blood` (steady-state balance), returns q_nCD8_LN_in by identity.
- MISMATCH: n. Plain first-order rate constant; faithful identity.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: HIGH.

### q_nCD8_P_out (+k_CD8_death) — q_nCD8_P_out_PDAC_deriv001.yaml
- PRODUCTION FORM: `q_nCD8_P_out*V_P.nCD8` (Teff_module.m:206-207) — plain first-order peripheral exit.
- FORWARD-MODEL FORM (algebraic): `t_res_hours = 24/q_nCD8_P_out` (spleen residence time).
- MISMATCH: n. Residence = 1/rate; the only co-exit (naive CD8 death k_nCD8_death ~0.002-0.01/day) is negligible on the hours-scale residence. Faithful.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: MED-HIGH.

### CXCL12_50_Texcl — CXCL12_50_Texcl_PDAC_deriv001.yaml
- PRODUCTION FORM: `H_CXCL12_Texcl = CXCL12/(CXCL12_50_Texcl+CXCL12)` (n=1 Hill; Teff_module.m:155 + chemotaxis), multiplies `(1-H)` on CD8/Th tumor entry.
- FORWARD-MODEL FORM (algebraic): `predicted_Kd = CXCL12_50_Texcl` — EC50=Kd identity (CXCR4 Scatchard).
- MISMATCH: n. EC50 of an n=1 occupancy Hill = binding Kd; no competition or ligand shift embedded. Faithful (despite the domain-watch flag).
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: HIGH.

### CXCL9_50_Trec — CXCL9_50_Trec_PDAC_deriv001.yaml
- PRODUCTION FORM: `H_CXCL9_Trec = CXCL9/(CXCL9_50_Trec+CXCL9)` (n=1 Hill, CXCR3 recruitment; chemotaxis_module).
- FORWARD-MODEL FORM: `hill(x) = baseline + (max-baseline)*x/(ec50+x)` on the ASCENDING limb of the transwell dose-response + binding-Kd identity.
- MISMATCH: n. Standard monotonic occupancy Hill; the forward model correctly uses only the ascending limb (production has no high-dose desensitization), with EC50=Kd. Faithful.
- BIAS DIRECTION: —
- SEVERITY: CLEAN
- CONFIDENCE: HIGH.

---

## Ranked flags (MISMATCH=y only; HIGH → LOW)

| param | omitted term | bias dir | severity | confidence |
|---|---|---|---|---|
| k_Treg_pro_tumor | logistic throttle `(1-Treg/cap)` ≈ 0 (Treg rides AT cap) | too LOW (Ki67 anchor decoupled from bare prefactor) | HIGH | MED-HIGH |
| k_Th_pro_tumor | logistic throttle `(1-Th/cap)` ≈ 0.59 (live Th ~0.41×cap) | too LOW (~1.7×) | MED | MED-HIGH |
| rho_Th_max | `alpha_Th_cap` CD8-inflammation cap multiplier + influx overshoot above cap | slightly HIGH (under inflamed states larger) | MED | MED |
| k_TLA_form | `H_CXCL13` hard-set to 1 | too LOW (explicit lower bound) | LOW-MED | LOW |
| q_Treg_T_in | `H_vasc` vascular-access gate (+ C_total recruitment Hill assumed 1) | HIGH-if-assay-hypovascular, else faithful max-rate | LOW-MED | LOW |
| k_Th_to_Treg | `H_TGFb_Th2Treg` gate (if in-vitro TGFb sub-saturating, ~EC50) | too LOW | LOW-MED | LOW |
| CD28_CD8X_50 | CD28↔CD80/CD86 binding step (EC50 on bound complex vs free ligand) | uncertain | LOW | LOW |

## Clean (faithful / linear / max-rate-by-design)

k_T_activation_per_APC, k_Th_basal_exh (rests on C_total≫K_C_exh), k_Treg_death, k_nCD8_death, k_nTreg_death, k_TLA_decay, k_TLA_egress, tla_seq_release_partition, CD137_50, k_CD137_act, PD1_50 / n_PD1, N_IL2_CD8, division_destiny_summation, f_IL2_synaptic, f_help_indep, n_CD8_clones, n_CD4_clones, q_nCD8_LN_in, q_nCD8_P_out, CXCL12_50_Texcl, CXCL9_50_Trec.
