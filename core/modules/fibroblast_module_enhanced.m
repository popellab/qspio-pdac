% Enhanced Fibroblast Module (PSC-based)
%
% Models pancreatic stellate cell (PSC) biology in PDAC tumor microenvironment
%
% KEY IMPROVEMENTS FROM ORIGINAL:
% 1. PSC nomenclature: Fib -> qPSC (quiescent), CAF -> aPSC (activated)
% 2. PDGF re-enabled for realistic PSC activation and proliferation
% 3. aPSC proliferation added (major source of CAF accumulation)
% 4. CXCL12 secretion by aPSCs (T cell exclusion mechanism)
% 5. IL-6 secretion by aPSCs (myeloid recruitment/polarization)
% 6. CAF contribution to angiogenic factors (c_vas)
% 7. Non-zero initial conditions recommended for qPSC
%
% Inputs: model        -- SimBiology model object with four compartments
%         params       -- object containing model parameter Values, Units, and Notes
%
% Outputs: model -- SimBiology model object with enhanced fibroblast module

function model = fibroblast_module_enhanced(model,params)

% Add Species
qPSC = addspecies(model.Compartment(3),'qPSC',0,'InitialAmountUnits','cell');
    set(qPSC,'Notes',['Quiescent pancreatic stellate cells in tumor compartment. ' ...
        'In normal pancreas, PSCs store vitamin A and maintain stromal homeostasis. ' ...
        'Recommend non-zero initial condition: ~0.04 * initial cancer cells']);

aPSC = addspecies(model.Compartment(3),'aPSC',0,'InitialAmountUnits','cell');
    set(aPSC,'Notes',['Activated pancreatic stellate cells (primary CAF population in PDAC). ' ...
        'aPSCs lose vitamin A, express αSMA, secrete ECM and immunosuppressive factors. ' ...
        'Recommend small non-zero initial: ~0.01 * initial cancer cells']);

ECM = addspecies(model.Compartment(3),'ECM',0,'InitialAmountUnits','milligram');
    set(ECM,'Notes',['Extracellular matrix (collagen, fibronectin, hyaluronic acid) in tumor (total mass in mg). ' ...
        'Drives desmoplastic reaction, impairs T cell motility, induces T cell exhaustion. ' ...
        'Effective MW ~300 kDa (collagen type I).']);

PDGF = addspecies(model.Compartment(3),'PDGF',0,'InitialAmountUnits','nanomolarity');
    set(PDGF,'Notes','Platelet-derived growth factor in tumor compartment. Key activator of PSCs and driver of aPSC proliferation.');

CXCL12 = addspecies(model.Compartment(3),'CXCL12',0,'InitialAmountUnits','nanomolarity');
    set(CXCL12,'Notes','CXCL12/SDF-1 chemokine secreted by aPSCs. Major T cell exclusion mechanism in PDAC via CXCR4 signaling.');

IL6 = addspecies(model.Compartment(3),'IL6',0,'InitialAmountUnits','nanomolarity');
    set(IL6,'Notes','Interleukin-6 inflammatory cytokine. Promotes MDSC recruitment, M2 polarization, tumor progression.');

% Add Parameters - PSC Dynamics
k_psc_encounter = addparameter(model,'k_psc_encounter',params.k_psc_encounter.Value,'ValueUnits',params.k_psc_encounter.Units, 'Notes', 'Rate of encountering resident PSCs as tumor expands into pancreas');
k_psc_encounter.UserData.Source = params.k_psc_encounter.Notes;
    k_psc_encounter.UserData.derivedFrom = params.k_psc_encounter.derivedFrom;

k_psc_const = addparameter(model,'k_psc_const',params.k_psc_const.Value,'ValueUnits',params.k_psc_const.Units, 'Notes', 'Constitutive PSC density in pancreatic tissue');
k_psc_const.UserData.Source = params.k_psc_const.Notes;
    k_psc_const.UserData.derivedFrom = params.k_psc_const.derivedFrom;

k_psc_activation = addparameter(model,'k_psc_activation',params.k_psc_activation.Value,'ValueUnits',params.k_psc_activation.Units, 'Notes', 'PSC activation rate (qPSC -> aPSC)');
k_psc_activation.UserData.Source = params.k_psc_activation.Notes;
    k_psc_activation.UserData.derivedFrom = params.k_psc_activation.derivedFrom;

k_apsc_prolif = addparameter(model,'k_apsc_prolif',params.k_apsc_prolif.Value,'ValueUnits',params.k_apsc_prolif.Units, 'Notes', 'aPSC proliferation rate');
k_apsc_prolif.UserData.Source = params.k_apsc_prolif.Notes;
    k_apsc_prolif.UserData.derivedFrom = params.k_apsc_prolif.derivedFrom;

% ECM parameters
k_ECM_qpsc_sec = addparameter(model,'k_ECM_qpsc_sec',params.k_ECM_qpsc_sec.Value,'ValueUnits',params.k_ECM_qpsc_sec.Units, 'Notes', 'ECM secretion rate by quiescent PSCs');
k_ECM_qpsc_sec.UserData.Source = params.k_ECM_qpsc_sec.Notes;
    k_ECM_qpsc_sec.UserData.derivedFrom = params.k_ECM_qpsc_sec.derivedFrom;

k_ECM_apsc_sec = addparameter(model,'k_ECM_apsc_sec',params.k_ECM_apsc_sec.Value,'ValueUnits',params.k_ECM_apsc_sec.Units, 'Notes', 'ECM secretion rate by activated PSCs (typically 5-10x higher than qPSC)');
k_ECM_apsc_sec.UserData.Source = params.k_ECM_apsc_sec.Notes;
    k_ECM_apsc_sec.UserData.derivedFrom = params.k_ECM_apsc_sec.derivedFrom;

k_ECM_deg = addparameter(model,'k_ECM_deg',params.k_ECM_deg.Value,'ValueUnits',params.k_ECM_deg.Units, 'Notes', 'ECM degradation rate (homeostatic turnover)');
k_ECM_deg.UserData.Source = params.k_ECM_deg.Notes;
    k_ECM_deg.UserData.derivedFrom = params.k_ECM_deg.derivedFrom;

ECM_base = addparameter(model,'ECM_base',params.ECM_base.Value,'ValueUnits',params.ECM_base.Units, 'Notes', 'Baseline ECM level in normal pancreas');
ECM_base.UserData.Source = params.ECM_base.Notes;
    ECM_base.UserData.derivedFrom = params.ECM_base.derivedFrom;

ECM_max = addparameter(model,'ECM_max',params.ECM_max.Value,'ValueUnits',params.ECM_max.Units, 'Notes', 'Maximum ECM level (saturation)');
ECM_max.UserData.Source = params.ECM_max.Notes;
    ECM_max.UserData.derivedFrom = params.ECM_max.derivedFrom;

ECM_level = addparameter(model,'ECM_level',params.ECM_level.Value,'ValueUnits',params.ECM_level.Units,'ConstantValue',false, 'Notes', 'Current ECM concentration (computed)');
ECM_level.UserData.Source = params.ECM_level.Notes;
    ECM_level.UserData.derivedFrom = params.ECM_level.derivedFrom;

ECM_MW = addparameter(model,'ECM_MW',params.ECM_MW.Value,'ValueUnits',params.ECM_MW.Units, 'Notes', 'Average ECM molecular weight');
ECM_MW.UserData.Source = params.ECM_MW.Notes;
    ECM_MW.UserData.derivedFrom = params.ECM_MW.derivedFrom;

ECM_density = addparameter(model,'ECM_density',params.ECM_density.Value,'ValueUnits',params.ECM_density.Units, 'Notes', 'ECM mass density for volume calculation');
ECM_density.UserData.Source = params.ECM_density.Notes;
    ECM_density.UserData.derivedFrom = params.ECM_density.derivedFrom;

% Death rates
k_qpsc_death = addparameter(model,'k_qpsc_death',params.k_qpsc_death.Value,'ValueUnits',params.k_qpsc_death.Units, 'Notes', 'Death rate of quiescent PSCs');
k_qpsc_death.UserData.Source = params.k_qpsc_death.Notes;
    k_qpsc_death.UserData.derivedFrom = params.k_qpsc_death.derivedFrom;

k_apsc_death = addparameter(model,'k_apsc_death',params.k_apsc_death.Value,'ValueUnits',params.k_apsc_death.Units, 'Notes', 'Death rate of activated PSCs');
k_apsc_death.UserData.Source = params.k_apsc_death.Notes;
    k_apsc_death.UserData.derivedFrom = params.k_apsc_death.derivedFrom;

% ECM effects on T cells - fraction-based parameterization (calibratable)
% f_ECM_50 = fraction of ECM_max at which 50% effect occurs (0-1 scale)
% Directly comparable to histological stromal fraction
f_ECM_50_T_exh = addparameter(model,'f_ECM_50_T_exh',params.f_ECM_50_T_exh.Value,'ValueUnits',params.f_ECM_50_T_exh.Units, 'Notes', 'Desmoplasia severity (ECM/ECM_max) for 50% T cell exhaustion');
f_ECM_50_T_exh.UserData.Source = params.f_ECM_50_T_exh.Notes;
    f_ECM_50_T_exh.UserData.derivedFrom = {params.f_ECM_50_T_exh.Notes};

f_ECM_50_T_mot = addparameter(model,'f_ECM_50_T_mot',params.f_ECM_50_T_mot.Value,'ValueUnits',params.f_ECM_50_T_mot.Units, 'Notes', 'Desmoplasia severity (ECM/ECM_max) for 50% T cell motility inhibition');
f_ECM_50_T_mot.UserData.Source = params.f_ECM_50_T_mot.Notes;
    f_ECM_50_T_mot.UserData.derivedFrom = {params.f_ECM_50_T_mot.Notes};

f_ECM_50_APC_mig = addparameter(model,'f_ECM_50_APC_mig',params.f_ECM_50_APC_mig.Value,'ValueUnits',params.f_ECM_50_APC_mig.Units, 'Notes', 'Desmoplasia severity (ECM/ECM_max) for 50% APC migration inhibition');
f_ECM_50_APC_mig.UserData.Source = params.f_ECM_50_APC_mig.Notes;
    f_ECM_50_APC_mig.UserData.derivedFrom = {params.f_ECM_50_APC_mig.Notes};

% ECM_50 values computed from fractions (for backward compatibility with Hill functions)
ECM_50_T_exh = addparameter(model,'ECM_50_T_exh',params.ECM_50_T_exh.Value,'ValueUnits',params.ECM_50_T_exh.Units,'ConstantValue',false, 'Notes', 'EC50 for ECM exhaustion (derived: f_ECM_50_T_exh * ECM_max)');
ECM_50_T_exh.UserData.Source = params.ECM_50_T_exh.Notes;
    ECM_50_T_exh.UserData.derivedFrom = params.ECM_50_T_exh.derivedFrom;

ECM_50_T_mot = addparameter(model,'ECM_50_T_mot',params.ECM_50_T_mot.Value,'ValueUnits',params.ECM_50_T_mot.Units,'ConstantValue',false, 'Notes', 'EC50 for ECM motility (derived: f_ECM_50_T_mot * ECM_max)');
ECM_50_T_mot.UserData.Source = params.ECM_50_T_mot.Notes;
    ECM_50_T_mot.UserData.derivedFrom = params.ECM_50_T_mot.derivedFrom;

ECM_50_APC_mig = addparameter(model,'ECM_50_APC_mig',params.ECM_50_APC_mig.Value,'ValueUnits',params.ECM_50_APC_mig.Units,'ConstantValue',false, 'Notes', 'EC50 for ECM APC migration inhibition (derived: f_ECM_50_APC_mig * ECM_max)');
ECM_50_APC_mig.UserData.Source = params.ECM_50_APC_mig.Notes;
    ECM_50_APC_mig.UserData.derivedFrom = params.ECM_50_APC_mig.derivedFrom;

% Rules to compute ECM_50 from fractions (ensures consistency if f_ECM_50 varied during calibration)
addrule(model, 'ECM_50_T_exh = f_ECM_50_T_exh * ECM_max', 'repeatedAssignment');
addrule(model, 'ECM_50_T_mot = f_ECM_50_T_mot * ECM_max', 'repeatedAssignment');
addrule(model, 'ECM_50_APC_mig = f_ECM_50_APC_mig * ECM_max', 'repeatedAssignment');

% Cell volumes
vol_qPSCcell = addparameter(model,'vol_qPSCcell',params.vol_qPSCcell.Value,'ValueUnits',params.vol_qPSCcell.Units, 'Notes', 'Volume of quiescent PSC');
vol_qPSCcell.UserData.Source = params.vol_qPSCcell.Notes;
    vol_qPSCcell.UserData.derivedFrom = params.vol_qPSCcell.derivedFrom;

vol_aPSCcell = addparameter(model,'vol_aPSCcell',params.vol_aPSCcell.Value,'ValueUnits',params.vol_aPSCcell.Units, 'Notes', 'Volume of activated PSC (typically larger than qPSC)');
vol_aPSCcell.UserData.Source = params.vol_aPSCcell.Notes;
    vol_aPSCcell.UserData.derivedFrom = params.vol_aPSCcell.derivedFrom;

% PDGF parameters
k_PDGF_sec = addparameter(model,'k_PDGF_sec',params.k_PDGF_sec.Value,'ValueUnits',params.k_PDGF_sec.Units, 'Notes', 'PDGF secretion rate by cancer cells');
k_PDGF_sec.UserData.Source = params.k_PDGF_sec.Notes;
    k_PDGF_sec.UserData.derivedFrom = params.k_PDGF_sec.derivedFrom;

k_PDGF_deg = addparameter(model,'k_PDGF_deg',params.k_PDGF_deg.Value,'ValueUnits',params.k_PDGF_deg.Units, 'Notes', 'PDGF degradation rate');
k_PDGF_deg.UserData.Source = params.k_PDGF_deg.Notes;
    k_PDGF_deg.UserData.derivedFrom = params.k_PDGF_deg.derivedFrom;

PDGF_50 = addparameter(model,'PDGF_50',params.PDGF_50.Value,'ValueUnits',params.PDGF_50.Units, 'Notes', 'EC50 for PDGF-driven PSC activation');
PDGF_50.UserData.Source = params.PDGF_50.Notes;
    PDGF_50.UserData.derivedFrom = params.PDGF_50.derivedFrom;

PDGF_50_prolif = addparameter(model,'PDGF_50_prolif',params.PDGF_50_prolif.Value,'ValueUnits',params.PDGF_50_prolif.Units, 'Notes', 'EC50 for PDGF-driven aPSC proliferation');
PDGF_50_prolif.UserData.Source = params.PDGF_50_prolif.Notes;
    PDGF_50_prolif.UserData.derivedFrom = params.PDGF_50_prolif.derivedFrom;

% CXCL12 parameters
k_CXCL12_sec = addparameter(model,'k_CXCL12_sec',params.k_CXCL12_sec.Value,'ValueUnits',params.k_CXCL12_sec.Units, 'Notes', 'CXCL12 secretion rate by aPSCs');
k_CXCL12_sec.UserData.Source = params.k_CXCL12_sec.Notes;
    k_CXCL12_sec.UserData.derivedFrom = params.k_CXCL12_sec.derivedFrom;

k_CXCL12_deg = addparameter(model,'k_CXCL12_deg',params.k_CXCL12_deg.Value,'ValueUnits',params.k_CXCL12_deg.Units, 'Notes', 'CXCL12 degradation rate');
k_CXCL12_deg.UserData.Source = params.k_CXCL12_deg.Notes;
    k_CXCL12_deg.UserData.derivedFrom = params.k_CXCL12_deg.derivedFrom;

CXCL12_50_Texcl = addparameter(model,'CXCL12_50_Texcl',params.CXCL12_50_Texcl.Value,'ValueUnits',params.CXCL12_50_Texcl.Units, 'Notes', 'EC50 for CXCL12-mediated T cell exclusion');
CXCL12_50_Texcl.UserData.Source = params.CXCL12_50_Texcl.Notes;
    CXCL12_50_Texcl.UserData.derivedFrom = params.CXCL12_50_Texcl.derivedFrom;

% IL-6 parameters
k_IL6_sec_apsc = addparameter(model,'k_IL6_sec_apsc',params.k_IL6_sec_apsc.Value,'ValueUnits',params.k_IL6_sec_apsc.Units, 'Notes', 'IL-6 secretion rate by aPSCs');
k_IL6_sec_apsc.UserData.Source = params.k_IL6_sec_apsc.Notes;
    k_IL6_sec_apsc.UserData.derivedFrom = params.k_IL6_sec_apsc.derivedFrom;

k_IL6_deg = addparameter(model,'k_IL6_deg',params.k_IL6_deg.Value,'ValueUnits',params.k_IL6_deg.Units, 'Notes', 'IL-6 degradation rate');
k_IL6_deg.UserData.Source = params.k_IL6_deg.Notes;
    k_IL6_deg.UserData.derivedFrom = params.k_IL6_deg.derivedFrom;

IL6_50_MDSC = addparameter(model,'IL6_50_MDSC',params.IL6_50_MDSC.Value,'ValueUnits',params.IL6_50_MDSC.Units, 'Notes', 'EC50 for IL-6 enhancement of MDSC recruitment');
IL6_50_MDSC.UserData.Source = params.IL6_50_MDSC.Notes;
    IL6_50_MDSC.UserData.derivedFrom = params.IL6_50_MDSC.derivedFrom;

IL6_50_M2 = addparameter(model,'IL6_50_M2',params.IL6_50_M2.Value,'ValueUnits',params.IL6_50_M2.Units, 'Notes', 'EC50 for IL-6 promotion of M2 polarization');
IL6_50_M2.UserData.Source = params.IL6_50_M2.Notes;
    IL6_50_M2.UserData.derivedFrom = params.IL6_50_M2.derivedFrom;

% Angiogenic factor contribution
k_vas_apsc_sec = addparameter(model,'k_vas_apsc_sec',params.k_vas_apsc_sec.Value,'ValueUnits',params.k_vas_apsc_sec.Units, 'Notes', 'Angiogenic factor secretion rate by aPSCs');
k_vas_apsc_sec.UserData.Source = params.k_vas_apsc_sec.Notes;
    k_vas_apsc_sec.UserData.derivedFrom = params.k_vas_apsc_sec.derivedFrom;

%% TGF-β (try to add, may already exist from other modules)
first_call = true;
try
    % TGFb in tumor
    s = addspecies(model.Compartment(3),'TGFb',0,'InitialAmountUnits','nanomolarity', 'Notes', ['TGFb in tumor compartment']);
    % TGFb Parameters
    p = addparameter(model,'k_TGFb_Tsec',params.k_TGFb_Tsec.Value,'ValueUnits',params.k_TGFb_Tsec.Units, 'Notes', 'TGFb secretion rate by Treg');
    p.UserData.Source = params.k_TGFb_Tsec.Notes;
        p.UserData.derivedFrom = params.k_TGFb_Tsec.derivedFrom;
    p = addparameter(model,'k_TGFb_deg',params.k_TGFb_deg.Value,'ValueUnits',params.k_TGFb_deg.Units, 'Notes', 'TGFb degradation rate');
    p.UserData.Source = params.k_TGFb_deg.Notes;
        p.UserData.derivedFrom = params.k_TGFb_deg.derivedFrom;
    p = addparameter(model,'k_TGFb_Msec',params.k_TGFb_Msec.Value,'ValueUnits',params.k_TGFb_Msec.Units, 'Notes', 'Secretion rate of TGFb by macrophage');
    p.UserData.Source = params.k_TGFb_Msec.Notes;
        p.UserData.derivedFrom = params.k_TGFb_Msec.derivedFrom;
    p = addparameter(model,'TGFbase',params.TGFbase.Value,'ValueUnits',params.TGFbase.Units, 'Notes', 'Baseline TGFb level in PDAC');
    p.UserData.Source = params.TGFbase.Notes;
        p.UserData.derivedFrom = params.TGFbase.derivedFrom;
    p = addparameter(model,'TGFb_50',params.TGFb_50.Value,'ValueUnits',params.TGFb_50.Units, 'Notes', 'EC50 for TGFb effects');
    p.UserData.Source = params.TGFb_50.Notes;
        p.UserData.derivedFrom = params.TGFb_50.derivedFrom;

    % TGFb secretion and consumption by cancer cells
    % Drives concentration towards TGFbase
    reaction = addreaction(model,'null -> V_T.TGFb');
        set(reaction,'ReactionRate','k_TGFb_deg*(TGFbase - V_T.TGFb)*V_T');
        set(reaction,'Notes','TGFb secretion by cancer cells (drives towards baseline)');
    % TGFb Secretion by Activated Treg Cells
    reaction = addreaction(model,'null -> V_T.TGFb');
       set(reaction,'ReactionRate','k_TGFb_Tsec*V_T.Treg');
       set(reaction,'Notes','TGFb secretion from activated Tregs in tumor');
    % Secretion of TGFb by M2 macrophages
    reaction = addreaction(model,'null -> V_T.TGFb');
        set(reaction,'ReactionRate','k_TGFb_Msec*V_T.Mac_M2');
        set(reaction,'Notes','Secretion of TGFb by M2 macrophages in tumor');
catch
    first_call = false;
    % TGFb already added by another module - this is expected
end

% TGF-β secretion by aPSCs (major source in PDAC)
% This is added OUTSIDE the try-catch since aPSCs are unique to enhanced fibroblast module
try
    k_TGFb_sec_apsc = addparameter(model,'k_TGFb_sec_apsc',params.k_TGFb_sec_apsc.Value,'ValueUnits',params.k_TGFb_sec_apsc.Units, 'Notes', 'TGF-β secretion rate by activated PSCs');
    k_TGFb_sec_apsc.UserData.Source = params.k_TGFb_sec_apsc.Notes;
    if isfield(params.k_TGFb_sec_apsc, 'derivedFrom')
        k_TGFb_sec_apsc.UserData.derivedFrom = params.k_TGFb_sec_apsc.derivedFrom;
    end
catch
    % Parameter may already exist
end

% TGF-β secretion reaction by aPSCs
reaction = addreaction(model,'null -> V_T.TGFb');
    set(reaction,'ReactionRate','k_TGFb_sec_apsc*V_T.aPSC');
    set(reaction,'Notes','TGF-β secretion by activated PSCs (major source in PDAC, creates positive feedback loop)');

%% Add Reactions - PSC Dynamics

% Encounter resident PSCs as tumor expands into pancreatic tissue
reaction = addreaction(model,'null -> V_T.qPSC');
    set(reaction,'ReactionRate','k_psc_encounter*V_T*((k_psc_const-(V_T.qPSC/V_T))/k_psc_const)');
    set(reaction,'Notes','Encounter resident PSCs as tumor expands into pancreas');

% Activation: qPSC -> aPSC (driven by TGF-β and PDGF)
reaction = addreaction(model,'V_T.qPSC -> V_T.aPSC');
    set(reaction,'ReactionRate','k_psc_activation*V_T.qPSC*(V_T.TGFb/(TGFb_50 + V_T.TGFb))*(V_T.PDGF/(PDGF_50 + V_T.PDGF))');
    set(reaction,'Notes','PSC activation by TGF-β and PDGF (qPSC -> aPSC)');

% aPSC Proliferation (driven by PDGF)
reaction = addreaction(model,'null -> V_T.aPSC');
    set(reaction,'ReactionRate','k_apsc_prolif*V_T.aPSC*(V_T.PDGF/(PDGF_50_prolif + V_T.PDGF))');
    set(reaction,'Notes','aPSC proliferation driven by PDGF');

% qPSC death upon tumor eradication
reaction = addreaction(model,'V_T.qPSC -> null');
    set(reaction,'ReactionRate','k_cell_clear*V_T.qPSC*(Kc_rec/(C_total^2 + Kc_rec))');
    set(reaction,'Notes','qPSC clearance upon tumor eradication');

% aPSC death upon tumor eradication
reaction = addreaction(model,'V_T.aPSC -> null');
    set(reaction,'ReactionRate','k_cell_clear*V_T.aPSC*(Kc_rec/(C_total^2 + Kc_rec))');
    set(reaction,'Notes','aPSC clearance upon tumor eradication');

% Constitutive death of qPSC
reaction = addreaction(model,'V_T.qPSC -> null');
    set(reaction,'ReactionRate','k_qpsc_death*V_T.qPSC');
    set(reaction,'Notes','Constitutive death of quiescent PSCs');

% Constitutive death of aPSC
reaction = addreaction(model,'V_T.aPSC -> null');
    set(reaction,'ReactionRate','k_apsc_death*V_T.aPSC');
    set(reaction,'Notes','Constitutive death of activated PSCs');

%% ECM Dynamics

% ECM secretion by qPSC (basal + TGF-β enhanced)
reaction = addreaction(model,'null -> V_T.ECM');
    set(reaction,'ReactionRate','k_ECM_qpsc_sec*((ECM_max-ECM_level)/ECM_max)*V_T.qPSC*(0.1 + 0.9*V_T.TGFb/(TGFb_50 + V_T.TGFb))');
    set(reaction,'Notes','ECM secretion by qPSCs (10% basal + 90% TGF-β-dependent)');

% ECM secretion by aPSC (high constitutive + TGF-β enhanced)
reaction = addreaction(model,'null -> V_T.ECM');
    set(reaction,'ReactionRate','k_ECM_apsc_sec*((ECM_max-ECM_level)/ECM_max)*V_T.aPSC*(V_T.TGFb/(TGFb_50 + V_T.TGFb))');
    set(reaction,'Notes','ECM secretion by aPSCs (high rate, TGF-β-dependent)');

% ECM degradation (first-order turnover)
reaction = addreaction(model,'V_T.ECM -> null');
    set(reaction,'ReactionRate','k_ECM_deg*V_T.ECM');
    set(reaction,'Notes','ECM degradation (first-order turnover by MMPs)');

%% PDGF Dynamics

% PDGF secretion by cancer cells
reaction = addreaction(model,'null -> V_T.PDGF');
    set(reaction,'ReactionRate','k_PDGF_sec*C_total');
    set(reaction,'Notes','PDGF secretion by cancer cells');

% PDGF degradation
reaction = addreaction(model,'V_T.PDGF -> null');
    set(reaction,'ReactionRate','k_PDGF_deg*V_T.PDGF*V_T');
    set(reaction,'Notes','PDGF degradation in tumor');

%% CXCL12 Dynamics (T cell exclusion)

% Cancer-derived CXCL12 parameter
k_CXCL12_sec_cancer = addparameter(model,'k_CXCL12_sec_cancer',params.k_CXCL12_sec_cancer.Value,'ValueUnits',params.k_CXCL12_sec_cancer.Units, 'Notes', 'CXCL12 secretion rate by tumor cells');
k_CXCL12_sec_cancer.UserData.Source = params.k_CXCL12_sec_cancer.Notes;
    k_CXCL12_sec_cancer.UserData.derivedFrom = params.k_CXCL12_sec_cancer.derivedFrom;

% CXCL12 secretion by aPSCs
reaction = addreaction(model,'null -> V_T.CXCL12');
    set(reaction,'ReactionRate','k_CXCL12_sec*V_T.aPSC');
    set(reaction,'Notes','CXCL12 secretion by activated PSCs (T cell exclusion mechanism)');

% CXCL12 secretion by tumor cells (partially tumor-autonomous T cell exclusion)
reaction = addreaction(model,'null -> V_T.CXCL12');
    set(reaction,'ReactionRate','k_CXCL12_sec_cancer*C_total');
    set(reaction,'Notes','CXCL12 secretion by PDAC tumor cells (Feig et al. 2013)');

% CXCL12 degradation
reaction = addreaction(model,'V_T.CXCL12 -> null');
    set(reaction,'ReactionRate','k_CXCL12_deg*V_T.CXCL12*V_T');
    set(reaction,'Notes','CXCL12 degradation in tumor');

%% IL-6 Dynamics (inflammatory/immunosuppressive)

% IL-6 secretion by aPSCs
reaction = addreaction(model,'null -> V_T.IL6');
    set(reaction,'ReactionRate','k_IL6_sec_apsc*V_T.aPSC');
    set(reaction,'Notes','IL-6 secretion by activated PSCs');

% IL-6 degradation
reaction = addreaction(model,'V_T.IL6 -> null');
    set(reaction,'ReactionRate','k_IL6_deg*V_T.IL6*V_T');
    set(reaction,'Notes','IL-6 degradation in tumor');

%% Add rules for Hill functions used by immune modules
% These Hill functions are created by immune modules (Teff, MDSC, macrophage)
% but the rules are added here once CXCL12 and IL-6 species exist

% CXCL12-mediated T cell exclusion (used by Teff_module)
try
    addrule(model,'H_CXCL12_Texcl = V_T.CXCL12/(CXCL12_50_Texcl + V_T.CXCL12)','repeatedAssignment');
catch
    % Rule may already exist or parameter doesn't exist - not critical
end

% IL-6-mediated MDSC recruitment (used by MDSC_module)
try
    addrule(model,'H_IL6_MDSC = V_T.IL6/(IL6_50_MDSC + V_T.IL6)','repeatedAssignment');
catch
    % Rule may already exist or parameter doesn't exist - not critical
end

% IL-6-mediated M2 polarization (used by macrophage_module)
try
    addrule(model,'H_IL6_M2 = V_T.IL6/(IL6_50_M2 + V_T.IL6)','repeatedAssignment');
catch
    % Rule may already exist or parameter doesn't exist - not critical
end

%% Angiogenic Factor (c_vas) Contribution

if ~isempty(sbioselect(model, 'Name', 'c_vas'))
    % aPSC contribution to angiogenic factors
    reaction = addreaction(model,'null -> V_T.c_vas');
        set(reaction,'ReactionRate','k_vas_apsc_sec*V_T.aPSC');
        set(reaction,'Notes','Angiogenic factor secretion by aPSCs (complements M2 macrophage secretion)');
end

%% Rules

% ECM concentration level (mg/mL)
addrule(model,'ECM_level = V_T.ECM/V_T','repeatedAssignment');

% Update tumor Volume (includes PSC and ECM contributions)
model_rules = get(model,'Rules');
volume_rule = model_rules(1);
rule = get(volume_rule,'Rule');
set(volume_rule,'Rule',[rule '+V_T.qPSC*vol_qPSCcell/Ve_T+V_T.aPSC*vol_aPSCcell/Ve_T+V_T.ECM/ECM_density']);

%% Clean up legacy parameters (if present)
idx = [];
for i = 1:length(model.parameters)
    if strcmp(model.parameters(i).Name, 'k_c')
        idx = [idx i];
    elseif strcmp(model.parameters(i).Name, 'DAMPs')
        idx = [idx i];
    elseif strcmp(model.parameters(i).Name, 'c50')
        idx = [idx i];
    elseif strcmp(model.parameters(i).Name, 'c0')
        idx = [idx i];
    end
end
if ~isempty(idx)
    delete(model.parameters(idx))
end

idx = [];
for i = 1:length(model.species)
    if strcmp(model.species(i).Name, 'c')
        idx = [idx i];
    end
end
if ~isempty(idx)
    delete(model.species(idx))
end

end
