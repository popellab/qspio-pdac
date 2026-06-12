% T-cell Cytokine Module
%
% Centralizes all T-cell related cytokine species, parameters, reactions,
% and activation generation rules.
%
% Assembly position: After Th_module, before MDSC_module.
% All T-cell species (nCD8, aCD8, CD8, nCD4, aTreg, Treg, aTh, Th) exist.
%
% Reactions are split into two sections:
%
%   CLONE-SPECIFIC — Processes performed only by the antigen-specific clone
%     tracked in the model (e.g., IL2/IFNg secretion upon TCR activation).
%
%   SHARED — Consumption, degradation, and constitutive secretion reactions
%     centralized from the individual T-cell modules. Rate expressions match
%     the original implementations exactly (no diversity scaling).
%
% NOTE: Diversity scaling (×div_CD8/div_Treg) on shared reactions is a
% candidate structural change for a future commit.
%
% Inputs: model  -- SimBiology model object with T-cell species already added
%         params -- object containing model parameter Values, Units, and Notes
%
% Outputs: model -- SimBiology model with cytokine reactions added

function model = cytokine_tcell_module(model, params)

%% Species
IL2 = addspecies(model.Compartment(4), 'IL2', 1.9e-4, 'InitialAmountUnits', 'nanomolarity');
    set(IL2, 'Notes', 'Concentration of IL2 in the lymph node compartment');
IFNg = addspecies(model.Compartment(3), 'IFNg', 0, 'InitialAmountUnits', 'nanomolarity');
    set(IFNg, 'Notes', 'IFNg in the tumor compartment');
% LN-local IFNg milieu (mechanism #9, m1-A23). The tumor-draining LN has its own
% IFNg, produced by effector T cells priming there -- distinct from tumor IFNg.
% Used by the APC checkpoint synapse's PD-L1 upregulation (checkpoint_module.m),
% which previously keyed off V_T.IFNg (a cross-compartment leak: tumor inflammation
% drove LN-APC PD-L1). Sources/degradation mirror the tumor IFNg block below,
% reusing the same per-cell rates (k_IFNg_Tsec/k_IFNg_Thsec/k_IFNg_deg).
IFNg_LN = addspecies(model.Compartment(4), 'IFNg', 0, 'InitialAmountUnits', 'nanomolarity');
    set(IFNg_LN, 'Notes', 'IFNg in the lymph node compartment (local priming milieu)');
TGFb = addspecies(model.Compartment(3), 'TGFb', 0, 'InitialAmountUnits', 'nanomolarity');
    set(TGFb, 'Notes', 'TGFb in the tumor compartment');

%% Parameters — IL2
p = addparameter(model, 'k_IL2_deg', params.k_IL2_deg.Value, 'ValueUnits', params.k_IL2_deg.Units, 'Notes', 'rate of IL2 degradation ');
p.UserData.Source = params.k_IL2_deg.Notes;
    p.UserData.derivedFrom = params.k_IL2_deg.derivedFrom;
p = addparameter(model, 'k_IL2_sec', params.k_IL2_sec.Value, 'ValueUnits', params.k_IL2_sec.Units, 'Notes', 'rate of IL2 secretion per activated T cell ');
p.UserData.Source = params.k_IL2_sec.Notes;
    p.UserData.derivedFrom = params.k_IL2_sec.derivedFrom;
p = addparameter(model, 'k_IL2_cons', params.k_IL2_cons.Value, 'ValueUnits', params.k_IL2_cons.Units, 'Notes', 'rate of IL2 consumption per T cell (all clones) ');
p.UserData.Source = params.k_IL2_cons.Notes;
    p.UserData.derivedFrom = params.k_IL2_cons.derivedFrom;
p = addparameter(model, 'IL2_50', params.IL2_50.Value, 'ValueUnits', params.IL2_50.Units, 'Notes', 'T cell activation half-maximal IL2 concentration ');
p.UserData.Source = params.IL2_50.Notes;
    p.UserData.derivedFrom = params.IL2_50.derivedFrom;
p = addparameter(model, 'IL2_50_Treg', params.IL2_50_Treg.Value, 'ValueUnits', params.IL2_50_Treg.Units, 'Notes', 'Treg activation half-maximal IL2 concentration ');
p.UserData.Source = params.IL2_50_Treg.Notes;
    p.UserData.derivedFrom = params.IL2_50_Treg.derivedFrom;
p = addparameter(model, 'w_IL2_CD8', params.w_IL2_CD8.Value, 'ValueUnits', params.w_IL2_CD8.Units, 'Notes', 'IL-2 consumption weight for CD8 cells ');
    p.UserData.derivedFrom = params.w_IL2_CD8.derivedFrom;
p = addparameter(model, 'w_IL2_Treg', params.w_IL2_Treg.Value, 'ValueUnits', params.w_IL2_Treg.Units, 'Notes', 'IL-2 consumption weight for Treg cells ');
    p.UserData.derivedFrom = params.w_IL2_Treg.derivedFrom;

%% Parameters — Activation generations
p = addparameter(model, 'N_div_base', params.N_div_base.Value, 'ValueUnits', params.N_div_base.Units, 'Notes', 'number of activated T cell generations by TCR signaling only');
p.UserData.Source = params.N_div_base.Notes;
    p.UserData.derivedFrom = params.N_div_base.derivedFrom;
p = addparameter(model, 'N_div_costim', params.N_div_costim.Value, 'ValueUnits', params.N_div_costim.Units, 'Notes', 'number of activated T cell generations by co-stimulatory signaling only ');
p.UserData.Source = params.N_div_costim.Notes;
    p.UserData.derivedFrom = params.N_div_costim.derivedFrom;
p = addparameter(model, 'N_IL2_CD8', params.N_IL2_CD8.Value, 'ValueUnits', params.N_IL2_CD8.Units, 'Notes', 'maximum number of activated T cell generations due to IL2 (CD8) ');
p.UserData.Source = params.N_IL2_CD8.Notes;
    p.UserData.derivedFrom = params.N_IL2_CD8.derivedFrom;
p = addparameter(model, 'N_IL2_CD4', params.N_IL2_CD4.Value, 'ValueUnits', params.N_IL2_CD4.Units, 'Notes', 'maximum number of activated T cell generations due to IL2 (CD4) ');
p.UserData.Source = params.N_IL2_CD4.Notes;
    p.UserData.derivedFrom = params.N_IL2_CD4.derivedFrom;
% Synaptic/niche-to-bulk IL-2 enhancement: the division-destiny EC50 (IL2_50) is a
% sensed-concentration value (de Jong 1998), but V_LN.IL2 is a bulk well-mixed pool
% ~1e2-1e4x below the local niche (Busse 2010, Oyler-Yaniv 2017). Multiplies V_LN.IL2
% in the division-destiny Hills only (N_aT, N_aTh) — NOT the bulk-calibrated IL-2
% consumption reactions below.
p = addparameter(model, 'f_IL2_synaptic', params.f_IL2_synaptic.Value, 'ValueUnits', params.f_IL2_synaptic.Units, 'Notes', 'synaptic/niche-to-bulk IL-2 enhancement for division destiny ');
p.UserData.Source = params.f_IL2_synaptic.Notes;
    p.UserData.derivedFrom = params.f_IL2_synaptic.derivedFrom;
% CD137 / 4-1BB agonist (urelumab) division-destiny costim (Heumann Arm C).
p = addparameter(model, 'N_div_CD137', params.N_div_CD137.Value, 'ValueUnits', params.N_div_CD137.Units, 'Notes', 'additional activated T cell generations at saturating CD137 (4-1BB) agonism');
p.UserData.Source = params.N_div_CD137.Notes;
    p.UserData.derivedFrom = params.N_div_CD137.derivedFrom;
p = addparameter(model, 'CD137_50', params.CD137_50.Value, 'ValueUnits', params.CD137_50.Units, 'Notes', 'half-maximal urelumab (anti-CD137) concentration for CD137 engagement');
p.UserData.Source = params.CD137_50.Notes;
    p.UserData.derivedFrom = params.CD137_50.derivedFrom;

%% Parameters — IFNg
p = addparameter(model, 'k_IFNg_Tsec', params.k_IFNg_Tsec.Value, 'ValueUnits', params.k_IFNg_Tsec.Units, 'Notes', 'rate of IFNg secretion per CD8 T cell in tumor ');
p.UserData.Source = params.k_IFNg_Tsec.Notes;
    p.UserData.derivedFrom = params.k_IFNg_Tsec.derivedFrom;
p = addparameter(model, 'k_IFNg_Thsec', params.k_IFNg_Thsec.Value, 'ValueUnits', params.k_IFNg_Thsec.Units, 'Notes', 'rate of IFNg secretion per Th cell in tumor ');
p.UserData.Source = params.k_IFNg_Thsec.Notes;
    p.UserData.derivedFrom = params.k_IFNg_Thsec.derivedFrom;
p = addparameter(model, 'k_IFNg_deg', params.k_IFNg_deg.Value, 'ValueUnits', params.k_IFNg_deg.Units, 'Notes', 'IFNg degradation rate ');
p.UserData.Source = params.k_IFNg_deg.Notes;
    p.UserData.derivedFrom = params.k_IFNg_deg.derivedFrom;
p = addparameter(model, 'IFNg_50_ind', params.IFNg_50_ind.Value, 'ValueUnits', params.IFNg_50_ind.Units, 'Notes', 'Half-Maximal IFNg level for PD-L1 induction ');
p.UserData.Source = params.IFNg_50_ind.Notes;
    p.UserData.derivedFrom = params.IFNg_50_ind.derivedFrom;

%% Parameters — TGFb
p = addparameter(model, 'k_TGFb_Tsec', params.k_TGFb_Tsec.Value, 'ValueUnits', params.k_TGFb_Tsec.Units, 'Notes', 'TGFb secretion rate per Treg cell (all clones) ');
p.UserData.Source = params.k_TGFb_Tsec.Notes;
    p.UserData.derivedFrom = params.k_TGFb_Tsec.derivedFrom;
p = addparameter(model, 'k_TGFb_deg', params.k_TGFb_deg.Value, 'ValueUnits', params.k_TGFb_deg.Units, 'Notes', 'TGFb degradation rate ');
p.UserData.Source = params.k_TGFb_deg.Notes;
    p.UserData.derivedFrom = params.k_TGFb_deg.derivedFrom;
p = addparameter(model, 'TGFb_baseline', params.TGFb_baseline.Value, 'ValueUnits', params.TGFb_baseline.Units, 'Notes', 'Baseline TGFb level in PDAC tumor ');
p.UserData.Source = params.TGFb_baseline.Notes;
    p.UserData.derivedFrom = params.TGFb_baseline.derivedFrom;
% Context-specific TGFb EC50s (mid-tier #13: split the generic TGFb_50 that
% conflated Th->Treg differentiation, M1->M2 polarization, and chemoresistance,
% matching the rest of the TGFb-50 family). All default to the Robertson-Tessi
% 2012 value (0.07 nM) so behaviour is unchanged; each is now independently
% calibratable. TGFb_50_M2pol is consumed by macrophage_module's phi_M2_skew.
p = addparameter(model, 'TGFb_50_Th2Treg', params.TGFb_50_Th2Treg.Value, 'ValueUnits', params.TGFb_50_Th2Treg.Units, 'Notes', 'Half-maximal TGFb for Th-to-Treg differentiation');
p.UserData.Source = params.TGFb_50_Th2Treg.Notes;
    p.UserData.derivedFrom = params.TGFb_50_Th2Treg.derivedFrom;
p = addparameter(model, 'TGFb_50_M2pol', params.TGFb_50_M2pol.Value, 'ValueUnits', params.TGFb_50_M2pol.Units, 'Notes', 'Half-maximal TGFb for M1-to-M2 macrophage polarization');
p.UserData.Source = params.TGFb_50_M2pol.Notes;
    p.UserData.derivedFrom = params.TGFb_50_M2pol.derivedFrom;
p = addparameter(model, 'TGFb_50_chemores', params.TGFb_50_chemores.Value, 'ValueUnits', params.TGFb_50_chemores.Units, 'Notes', 'Half-maximal TGFb for chemoresistance development (nab-paclitaxel)');
p.UserData.Source = params.TGFb_50_chemores.Notes;
    p.UserData.derivedFrom = params.TGFb_50_chemores.derivedFrom;
p = addparameter(model, 'TGFb_50_Teff', params.TGFb_50_Teff.Value, 'ValueUnits', params.TGFb_50_Teff.Units, 'Notes', 'Half-Maximal TGFb level for CD8 T cell inhibition ');
p.UserData.Source = params.TGFb_50_Teff.Notes;
    p.UserData.derivedFrom = params.TGFb_50_Teff.derivedFrom;
p = addparameter(model, 'TGFb_50_Th_exh', params.TGFb_50_Th_exh.Value, 'ValueUnits', params.TGFb_50_Th_exh.Units, 'Notes', 'Half-Maximal TGFb level for CD4 helper T cell exhaustion');
p.UserData.Source = params.TGFb_50_Th_exh.Notes;
    p.UserData.derivedFrom = params.TGFb_50_Th_exh.derivedFrom;
% Bioactive fraction scalar: scales every total-TGFb secretion rate into the
% bioactive pool represented by V_T.TGFb. Lets the EC50 family (calibrated
% against bioactive recombinant TGFb) act consistently on the V_T.TGFb
% species without renaming or splitting.
p = addparameter(model, 'f_active_TGFb', params.f_active_TGFb.Value, 'ValueUnits', params.f_active_TGFb.Units, 'Notes', 'Bioactive fraction of secreted TGFb');
p.UserData.Source = params.f_active_TGFb.Notes;
    p.UserData.derivedFrom = params.f_active_TGFb.derivedFrom;

%% Rules — CD137 / 4-1BB agonist engagement (urelumab, Heumann Arm C)
% Hill of the LN urelumab concentration (priming compartment) gating the
% division-destiny CD137 costim term. =0 when urelumab is not dosed
% (V_LN.aCD137=0), so the N_aT/N_aTh additions below leave baseline behaviour
% unchanged. V_LN.aCD137 is the 4-1BB-agonist drug species added by pk_module.
p = addparameter(model, 'H_CD137', 0, 'ValueUnits', 'dimensionless', 'ConstantValue', false, 'Notes', 'Hill function of urelumab (anti-CD137) for division-destiny costim');
addrule(model, 'H_CD137 = V_LN.aCD137/(V_LN.aCD137 + CD137_50)', 'repeatedAssignment');

%% Rules — Activation generations
% Division destiny integrates additive costim signals (Marchingo 2014): TCR
% baseline + CD28 + IL-2, plus +N_div_CD137*H_CD137 (4-1BB/urelumab, Arm C).
p = addparameter(model, 'N_aT', 1, 'ValueUnits', 'dimensionless', 'ConstantValue', false, 'Notes', 'Number of Activated CD8+ T Cell Generations (see Rules)');
addrule(model, 'N_aT = N_div_base + N_div_costim*H_CD28_APC + N_div_CD137*H_CD137 + N_IL2_CD8*f_IL2_synaptic*V_LN.IL2/(IL2_50+f_IL2_synaptic*V_LN.IL2)', 'repeatedAssignment');

p = addparameter(model, 'N_aTh', 1, 'ValueUnits', 'dimensionless', 'ConstantValue', false, 'Notes', 'Number of Activated T Helper Cell Generations (see Rules)');
addrule(model, 'N_aTh = N_div_base + N_div_costim*H_CD28_APC + N_div_CD137*H_CD137 + N_IL2_CD4*f_IL2_synaptic*V_LN.IL2/(IL2_50+f_IL2_synaptic*V_LN.IL2)', 'repeatedAssignment');

%% Rules — TGFb Hill functions
% Context-specific TGFb Hills (mid-tier #13). M1->M2 polarization inlines its
% Hill in macrophage_module's phi_M2_skew (TGFb_50_M2pol), so only the Th->Treg
% and chemoresistance Hills are named here.
p = addparameter(model, 'H_TGFb_Th2Treg', 1, 'ValueUnits', 'dimensionless', 'ConstantValue', false, 'Notes', 'Hill function of TGFb for Th-to-Treg differentiation');
addrule(model, 'H_TGFb_Th2Treg = V_T.TGFb/(V_T.TGFb+TGFb_50_Th2Treg)', 'repeatedAssignment');
p = addparameter(model, 'H_TGFb_chemores', 1, 'ValueUnits', 'dimensionless', 'ConstantValue', false, 'Notes', 'Hill function of TGFb for chemoresistance development');
addrule(model, 'H_TGFb_chemores = V_T.TGFb/(V_T.TGFb+TGFb_50_chemores)', 'repeatedAssignment');

p = addparameter(model, 'H_TGFb_Teff', 1, 'ValueUnits', 'dimensionless', 'ConstantValue', false, 'Notes', 'Hill function of TGFb for Teff inhibition and chemoresistance development');
addrule(model, 'H_TGFb_Teff = V_T.TGFb/(V_T.TGFb+TGFb_50_Teff)', 'repeatedAssignment');

p = addparameter(model, 'H_TGFb_Th_exh', 1, 'ValueUnits', 'dimensionless', 'ConstantValue', false, 'Notes', 'Hill function of TGFb for CD4 helper T cell exhaustion (PD-1+, dysfunction)');
addrule(model, 'H_TGFb_Th_exh = V_T.TGFb/(V_T.TGFb+TGFb_50_Th_exh)', 'repeatedAssignment');

%% ========================================================================
%  CLONE-SPECIFIC REACTIONS
%  Processes performed only by the antigen-specific clone tracked in the
%  model. These cells were activated by specific antigen presentation and
%  secrete cytokines as part of their effector program. Rate expressions use
%  clone-level species counts directly — no diversity scaling.
%  ========================================================================

% IL2 secretion by activated CD8 T cells (tumor-antigen-specific clone)
reaction = addreaction(model, 'null -> V_LN.IL2');
    set(reaction, 'ReactionRate', 'k_IL2_sec*V_LN.aCD8');
    set(reaction, 'Notes', 'IL2 secretion from activated CD8 T cells (clone-specific, TCR-triggered)');
% IL2 secretion by activated Th cells (tumor-antigen-specific clone)
reaction = addreaction(model, 'null -> V_LN.IL2');
    set(reaction, 'ReactionRate', 'k_IL2_sec*V_LN.aTh');
    set(reaction, 'Notes', 'IL2 secretion from activated Th cells (clone-specific, TCR-triggered)');
% IFNg secretion by CD8 T cells in tumor (tumor-reactive effectors)
reaction = addreaction(model, 'null -> V_T.IFNg');
    set(reaction, 'ReactionRate', 'k_IFNg_Tsec*V_T.CD8');
    set(reaction, 'Notes', 'IFNg secretion from CD8 T cells in tumor (clone-specific effectors)');
% IFNg secretion by Th cells in tumor (tumor-reactive Th1 cells)
reaction = addreaction(model, 'null -> V_T.IFNg');
    set(reaction, 'ReactionRate', 'k_IFNg_Thsec*V_T.Th');
    set(reaction, 'Notes', 'IFNg secretion from Th cells in tumor (clone-specific effectors)');
% IFNg secretion by effector T cells in the LN (mechanism #9): LN-local milieu for
% APC PD-L1 upregulation during priming. Mirrors the tumor sources, same per-cell rates.
reaction = addreaction(model, 'null -> V_LN.IFNg');
    set(reaction, 'ReactionRate', 'k_IFNg_Tsec*V_LN.CD8');
    set(reaction, 'Notes', 'IFNg secretion from CD8 effector T cells in the lymph node');
reaction = addreaction(model, 'null -> V_LN.IFNg');
    set(reaction, 'ReactionRate', 'k_IFNg_Thsec*V_LN.Th');
    set(reaction, 'Notes', 'IFNg secretion from Th effector T cells in the lymph node');

%% ========================================================================
%  SHARED REACTIONS
%  Cytokine production, consumption, and degradation reactions centralized
%  from the individual T-cell modules. Rate expressions match the original
%  module implementations exactly (no diversity scaling).
%
%  NOTE: Diversity scaling (multiplying by div_CD8/div_Treg to convert
%  clone-level counts to total cell counts) is a candidate structural
%  change for a future commit. It would require simultaneous parameter
%  rescaling to maintain behavioral equivalence.
%  ========================================================================

% IL2 degradation (concentration-dependent, no cell counts)
reaction = addreaction(model, 'V_LN.IL2 -> null');
    set(reaction, 'ReactionRate', 'k_IL2_deg*V_LN.IL2*V_LN');
    set(reaction, 'Notes', 'IL2 degradation');
% IL2 consumption by CD8 T cells
reaction = addreaction(model, 'V_LN.IL2 -> null');
    set(reaction, 'ReactionRate', 'w_IL2_CD8*k_IL2_cons*V_LN.CD8*V_LN.IL2/(IL2_50+V_LN.IL2)');
    set(reaction, 'Notes', 'IL2 consumption by CD8 T cells');
% IL2 consumption by Tregs
reaction = addreaction(model, 'V_LN.IL2 -> null');
    set(reaction, 'ReactionRate', 'w_IL2_Treg*k_IL2_cons*V_LN.Treg*V_LN.IL2/(IL2_50_Treg+V_LN.IL2)');
    set(reaction, 'Notes', 'IL2 consumption by Tregs');
% IFNg degradation (concentration-dependent, no cell counts)
reaction = addreaction(model, 'V_T.IFNg -> null');
    set(reaction, 'ReactionRate', 'k_IFNg_deg*V_T.IFNg');
    set(reaction, 'Notes', 'IFNg degradation in tumor');
reaction = addreaction(model, 'V_LN.IFNg -> null');
    set(reaction, 'ReactionRate', 'k_IFNg_deg*V_LN.IFNg');
    set(reaction, 'Notes', 'IFNg degradation in lymph node (mechanism #9)');

% V_T.TGFb represents the bioactive-equivalent TGFb pool. Every
% secretion-rate parameter anchored to total-TGFb measurements (Ivanović
% 2003, Liyanage 2002 via Yang 2013, Matsuo 2000, Bachem 1992) is scaled
% by f_active_TGFb so the EC50 family (calibrated against bioactive
% recombinant TGFb) acts on a physically consistent species.

% TGFb baseline bioactive production by cancer cells + explicit first-order
% degradation. These two reactions together drive V_T.TGFb toward its set-point
% f_active_TGFb*TGFb_baseline + (other secretion)/(k_TGFb_deg*V_T). They were
% previously written as a single negative-capable relaxation source
% 'null -> V_T.TGFb' at k_TGFb_deg*(f_active_TGFb*TGFb_baseline - V_T.TGFb)*V_T,
% which hid the degradation term inside the source and could go negative (audit
% V8 flagged it as "no explicit degradation" -- a false positive: the sink was
% embedded). Split here into a constant source + an explicit V_T.TGFb -> null
% sink. This is mathematically IDENTICAL (the source minus the first-order sink
% expands to the same rate) but makes the degradation explicit and removes the
% negative-capable null-> pattern. The sink acts on the FULL TGFb pool (baseline
% + Treg + myCAF secretion), so TGFb remains bounded. TGFb_baseline is the
% literature total; scaling by f_active converts to bioactive-equivalent baseline.
reaction = addreaction(model, 'null -> V_T.TGFb');
    set(reaction, 'ReactionRate', 'k_TGFb_deg*f_active_TGFb*TGFb_baseline*V_T');
    set(reaction, 'Notes', 'Bioactive TGFb baseline production by PDAC cancer cells (scaled by f_active_TGFb).');
reaction = addreaction(model, 'V_T.TGFb -> null');
    set(reaction, 'ReactionRate', 'k_TGFb_deg*V_T.TGFb*V_T');
    set(reaction, 'Notes', 'First-order TGFb degradation (acts on the full bioactive TGFb pool: baseline + Treg + myCAF secretion).');
% TGFb secretion by Tregs (bioactive fraction of total Liyanage 2002 rate)
reaction = addreaction(model, 'null -> V_T.TGFb');
    set(reaction, 'ReactionRate', 'f_active_TGFb*k_TGFb_Tsec*V_T.Treg');
    set(reaction, 'Notes', 'Bioactive TGFb secretion by Tregs in tumor (scaled by f_active_TGFb).');

end
