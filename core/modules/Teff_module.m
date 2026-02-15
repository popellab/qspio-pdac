% Teff Module
%
% Models Teff transport and activation by APCs [Use before antigen corresponding module]
%
% Inputs: model        -- SimBiology model object with four compartments
%         ID           -- T cell-antigen ID number [must be unique]
%         params       -- object containing model parameter Values, Units, and Notes:
%         cancer_types -- cell array of strings containing names of cancer types Teff kill
%
% Outputs: model -- SimBiology model object with new Tcell module


function model = Teff_module(model,params,cancer_types)

% Species Names
species_name = 'CD8';
antigen = 'P1';

% Add Species
% Naive T cells
nCD8_C  = addspecies(model.Compartment(1),'nT',params.nCD8_C.Value/params.nCD8_div.Value,'InitialAmountUnits','cell');
    set(nCD8_C,'Notes',['Number of naive ' species_name ' cells in the central compartment']);
nCD8_P  = addspecies(model.Compartment(2),'nT',params.nCD8_P.Value/params.nCD8_div.Value,'InitialAmountUnits','cell');
    set(nCD8_P,'Notes',['Number of naive ' species_name ' cells in the peripheral compartment']);
% nCD8_T  = addspecies(model.Compartment(3),'nT',0,'InitialAmountUnits','cell');
%     set(nCD8_T,'Notes',['Number of naive ' species_name ' cells in the tumor compartment']);
nCD8_LN = addspecies(model.Compartment(4),'nT',params.nCD8_LN.Value/params.nCD8_div.Value,'InitialAmountUnits','cell', 'Notes', ['Number of naive ' species_name ' cells in the lymph node']);
% Activated T cells
aT = addspecies(model.Compartment(4),'aT',0,'InitialAmountUnits','cell', 'Notes', ['Number of activated ' species_name ' cells in the lymph node']);
% aT_T = addspecies(model.Compartment(3),'aT',0,'InitialAmountUnits','cell');
%     set(aT_T,'Notes',['Number of activated ' species_name ' cells in the tumor comparment']);
% Mature T cells
T_C = addspecies(model.Compartment(1),'T',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the central compartment']);
T_P = addspecies(model.Compartment(2),'T',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the peripheral compartment']);
T_T = addspecies(model.Compartment(3),'T',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the tumor compartment']);
T_LN = addspecies(model.Compartment(4),'T',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the lymph node compartment']);

% Determine if first call
first_call = true;
try % add IL2 if it does not exist yet
IL2 = addspecies(model.Compartment(4),'IL2',1.9e-4,'InitialAmountUnits','nanomolarity'); % PMID: 21774806, 'Notes', 'Concentration of IL2 in the lymph node compartment'
% IL2_T = addspecies(model.Compartment(3),'IL2',1e-18,'InitialAmountUnits','molarity');
%     set(IL2_T,'Notes','Concentration of IL2 in the tumor compartment');
catch
    first_call = false;
    % IL2 already added by another module - this is expected
end
% Add Hill Functions for APC/mAPC
H_APC = 'H_mAPC';

% Add Parameters
nCD8_div = addparameter(model,'nCD8_div',params.nCD8_div.Value,'ValueUnits',params.nCD8_div.Units, 'Notes', 'T Cell Diversity ');
nCD8_div.UserData.Source = params.nCD8_div.Notes;
    nCD8_div.UserData.derivedFrom = params.nCD8_div.derivedFrom;
n_clones_tum = addparameter(model,'n_clones_tum',params.n_clones_tum.Value,'ValueUnits',params.n_clones_tum.Units, 'Notes', 'Number of tumor-specific T cell clones ');
n_clones_tum.UserData.Source = params.n_clones_tum.Notes;
    n_clones_tum.UserData.derivedFrom = params.n_clones_tum.derivedFrom;
q_nCD8_LN_in = addparameter(model,'q_nCD8_LN_in',params.q_nCD8_LN_in.Value,'ValueUnits',params.q_nCD8_LN_in.Units, 'Notes', 'Rate of naive T cell transport into the LN ');
q_nCD8_LN_in.UserData.Source = params.q_nCD8_LN_in.Notes;
    q_nCD8_LN_in.UserData.derivedFrom = params.q_nCD8_LN_in.derivedFrom;
q_CD8_LN_out = addparameter(model,'q_CD8_LN_out',params.q_CD8_LN_out.Value,'ValueUnits',params.q_CD8_LN_out.Units, 'Notes', 'Rate of activated T cell transport out of the LN ');
q_CD8_LN_out.UserData.Source = params.q_CD8_LN_out.Notes;
    q_CD8_LN_out.UserData.derivedFrom = params.q_CD8_LN_out.derivedFrom;
q_nCD8_LN_out = addparameter(model,'q_nCD8_LN_out',params.q_nCD8_LN_out.Value,'ValueUnits',params.q_nCD8_LN_out.Units, 'Notes', 'Rate of naive T cell transport out of the LN ');
q_nCD8_LN_out.UserData.Source = params.q_nCD8_LN_out.Notes;
    q_nCD8_LN_out.UserData.derivedFrom = params.q_nCD8_LN_out.derivedFrom;
k_nCD8_act = addparameter(model,'k_nCD8_act',params.k_nCD8_act.Value,'ValueUnits',params.k_nCD8_act.Units, 'Notes', [species_name ' activation rate']);
k_nCD8_act.UserData.Source = params.k_nCD8_act.Notes;
    k_nCD8_act.UserData.derivedFrom = params.k_nCD8_act.derivedFrom;
k_CD8_pro = addparameter(model,'k_CD8_pro',params.k_CD8_pro.Value,'ValueUnits',params.k_CD8_pro.Units, 'Notes', [species_name ' proliferation rate']);
k_CD8_pro.UserData.Source = params.k_CD8_pro.Notes;
    k_CD8_pro.UserData.derivedFrom = params.k_CD8_pro.derivedFrom;
% Mechanistic T cell activation parameters
k_T_activation_per_APC = addparameter(model,'k_T_activation_per_APC',params.k_T_activation_per_APC.Value,'ValueUnits',params.k_T_activation_per_APC.Units, 'Notes', 'Rate of naive T cell activation per mature APC');
k_T_activation_per_APC.UserData.Source = params.k_T_activation_per_APC.Notes;
    k_T_activation_per_APC.UserData.derivedFrom = params.k_T_activation_per_APC.derivedFrom;
n_T_expansion_burst = addparameter(model,'n_T_expansion_burst',params.n_T_expansion_burst.Value,'ValueUnits',params.n_T_expansion_burst.Units, 'Notes', 'Clonal expansion burst size');
n_T_expansion_burst.UserData.Source = params.n_T_expansion_burst.Notes;
    n_T_expansion_burst.UserData.derivedFrom = params.n_T_expansion_burst.derivedFrom;
k_CD8_death = addparameter(model,'k_CD8_death',params.k_CD8_death.Value,'ValueUnits',params.k_CD8_death.Units, 'Notes', [species_name ' death rate']);
k_CD8_death.UserData.Source = params.k_CD8_death.Notes;
    k_CD8_death.UserData.derivedFrom = params.k_CD8_death.derivedFrom;
q_CD8_P_in = addparameter(model,'q_CD8_P_in',params.q_CD8_P_in.Value,'ValueUnits',params.q_CD8_P_in.Units, 'Notes', 'rate of CD8+ T cell transport into the peripheral compartment ');
q_CD8_P_in.UserData.Source = params.q_CD8_P_in.Notes;
    q_CD8_P_in.UserData.derivedFrom = params.q_CD8_P_in.derivedFrom;
q_CD8_P_out = addparameter(model,'q_CD8_P_out',params.q_CD8_P_out.Value,'ValueUnits',params.q_CD8_P_out.Units, 'Notes', 'rate of CD8+ T cell transport out of the peripheral compartment ');
q_CD8_P_out.UserData.Source = params.q_CD8_P_out.Notes;
    q_CD8_P_out.UserData.derivedFrom = params.q_CD8_P_out.derivedFrom;
q_CD8_T_in = addparameter(model,'q_CD8_T_in',params.q_CD8_T_in.Value,'ValueUnits',params.q_CD8_T_in.Units, 'Notes', 'rate of CD8+ T cell transport into the tumor compartment ');
q_CD8_T_in.UserData.Source = params.q_CD8_T_in.Notes;
    q_CD8_T_in.UserData.derivedFrom = params.q_CD8_T_in.derivedFrom;
q_nCD8_P_in = addparameter(model,'q_nCD8_P_in',params.q_nCD8_P_in.Value,'ValueUnits',params.q_nCD8_P_in.Units, 'Notes', 'rate of naive CD8+ T cell transport into the peripheral compartment ');
q_nCD8_P_in.UserData.Source = params.q_nCD8_P_in.Notes;
    q_nCD8_P_in.UserData.derivedFrom = params.q_nCD8_P_in.derivedFrom;
% q_nCD8_T_in = addparameter(model,'q_nCD8_T_in',params.q_nCD8_T_in.Value,'ValueUnits',params.q_nCD8_T_in.Units);
%     set(q_nCD8_T_in,'Notes',['rate of n' species_name ' transport into the tumor compartment ' params.q_nCD8_T_in.Notes]);
q_nCD8_P_out = addparameter(model,'q_nCD8_P_out',params.q_nCD8_P_out.Value,'ValueUnits',params.q_nCD8_P_out.Units, 'Notes', 'rate of naive CD8+ T cell transport out of the peripheral compartment ');
q_nCD8_P_out.UserData.Source = params.q_nCD8_P_out.Notes;
    q_nCD8_P_out.UserData.derivedFrom = params.q_nCD8_P_out.derivedFrom;
Q_nCD8_thym = addparameter(model,'Q_nCD8_thym',params.Q_nCD8_thym.Value,'ValueUnits',params.Q_nCD8_thym.Units, 'Notes', 'Thymic output of naive CD8+ T cells');
Q_nCD8_thym.UserData.Source = params.Q_nCD8_thym.Notes;
    Q_nCD8_thym.UserData.derivedFrom = params.Q_nCD8_thym.derivedFrom;
k_nCD8_pro = addparameter(model,'k_nCD8_pro',params.k_nCD8_pro.Value,'ValueUnits',params.k_nCD8_pro.Units, 'Notes', 'rate of naive CD8+ T cell proliferation ');
k_nCD8_pro.UserData.Source = params.k_nCD8_pro.Notes;
    k_nCD8_pro.UserData.derivedFrom = params.k_nCD8_pro.derivedFrom;
K_nT_pro = addparameter(model,'K_nT_pro',params.K_nT_pro.Value,'ValueUnits',params.K_nT_pro.Units, 'Notes', 'half-maximal peripheral proliferation of of naive CD8+ T cells');
K_nT_pro.UserData.Source = params.K_nT_pro.Notes;
    K_nT_pro.UserData.derivedFrom = params.K_nT_pro.derivedFrom;
k_nT_death = addparameter(model,'k_nT_death',params.k_nT_death.Value,'ValueUnits',params.k_nT_death.Units, 'Notes', 'rate of naive CD8+ T cell death ');
k_nT_death.UserData.Source = params.k_nT_death.Notes;
    k_nT_death.UserData.derivedFrom = params.k_nT_death.derivedFrom;

% IL2 Parameters
if (first_call)
    p = addparameter(model,'k_IL2_deg',params.k_IL2_deg.Value,'ValueUnits',params.k_IL2_deg.Units, 'Notes', 'rate of IL2 degradation ');
    p.UserData.Source = params.k_IL2_deg.Notes;
        p.UserData.derivedFrom = params.k_IL2_deg.derivedFrom;
    p = addparameter(model,'k_IL2_cons',params.k_IL2_cons.Value,'ValueUnits',params.k_IL2_cons.Units, 'Notes', 'rate of IL2 consumption by T cells ');
    p.UserData.Source = params.k_IL2_cons.Notes;
        p.UserData.derivedFrom = params.k_IL2_cons.derivedFrom;
    p = addparameter(model,'k_IL2_sec',params.k_IL2_sec.Value,'ValueUnits',params.k_IL2_sec.Units, 'Notes', 'rate of IL2 secretion from T cells ');
    p.UserData.Source = params.k_IL2_sec.Notes;
        p.UserData.derivedFrom = params.k_IL2_sec.derivedFrom;
    p = addparameter(model,'IL2_50',params.IL2_50.Value,'ValueUnits',params.IL2_50.Units, 'Notes', 'T cell activation half-maximal IL2 concentration ');
    p.UserData.Source = params.IL2_50.Notes;
        p.UserData.derivedFrom = params.IL2_50.derivedFrom;
    p = addparameter(model,'IL2_50_Treg',params.IL2_50_Treg.Value,'ValueUnits',params.IL2_50_Treg.Units, 'Notes', 'Treg activation half-maximal IL2 concentration ');
    p.UserData.Source = params.IL2_50_Treg.Notes;
        p.UserData.derivedFrom = params.IL2_50_Treg.derivedFrom;
    p = addparameter(model,'N0',params.N0.Value,'ValueUnits',params.N0.Units, 'Notes', 'numer of activated T cell generation by TCR signaling only');
    p.UserData.Source = params.N0.Notes;
        p.UserData.derivedFrom = params.N0.derivedFrom;
    p = addparameter(model,'N_costim',params.N_costim.Value,'ValueUnits',params.N_costim.Units, 'Notes', 'numer of activated T cell generation by co-stimulatory signaling only ');
    p.UserData.Source = params.N_costim.Notes;
        p.UserData.derivedFrom = params.N_costim.derivedFrom;
    p = addparameter(model,'N_IL2_CD8',params.N_IL2_CD8.Value,'ValueUnits',params.N_IL2_CD8.Units, 'Notes', 'maximum number of activated T cell generations due to IL2 ');
    p.UserData.Source = params.N_IL2_CD8.Notes;
        p.UserData.derivedFrom = params.N_IL2_CD8.derivedFrom;
    p = addparameter(model,'N_IL2_CD4',params.N_IL2_CD4.Value,'ValueUnits',params.N_IL2_CD4.Units, 'Notes', 'maximum number of activated T cell generations due to IL2 ');
    p.UserData.Source = params.N_IL2_CD4.Notes;
        p.UserData.derivedFrom = params.N_IL2_CD4.derivedFrom;
end

k_Tcell = addparameter(model,'k_Tcell',params.k_Tcell.Value,'ValueUnits',params.k_Tcell.Units, 'Notes', 'Rate of T cell exhaustion by cancer cells ');
k_Tcell.UserData.Source = params.k_Tcell.Notes;
    k_Tcell.UserData.derivedFrom = params.k_Tcell.derivedFrom;
k_C_Tcell = addparameter(model,'k_C_Tcell',params.k_C_Tcell.Value,'ValueUnits',params.k_C_Tcell.Units, 'Notes', 'Rate of cancer cell death by T cells ');
k_C_Tcell.UserData.Source = params.k_C_Tcell.Notes;
    k_C_Tcell.UserData.derivedFrom = params.k_C_Tcell.derivedFrom;

k_Tcell_ECM = addparameter(model,'k_Tcell_ECM',params.k_Tcell_ECM.Value,'ValueUnits',params.k_Tcell_ECM.Units, 'Notes', 'Rate of T cell exhaustion by ECM');
k_Tcell_ECM.UserData.Source = params.k_Tcell_ECM.Notes;
    k_Tcell_ECM.UserData.derivedFrom = params.k_Tcell_ECM.derivedFrom;
% Baseline exhaustion parameters (chronic antigen exposure)
k_CD8_basal_exh = addparameter(model,'k_CD8_basal_exh',params.k_CD8_basal_exh.Value,'ValueUnits',params.k_CD8_basal_exh.Units, 'Notes', 'Baseline exhaustion rate from chronic TCR stimulation');
k_CD8_basal_exh.UserData.Source = params.k_CD8_basal_exh.Notes;
    k_CD8_basal_exh.UserData.derivedFrom = params.k_CD8_basal_exh.derivedFrom;
K_C_exh = addparameter(model,'K_C_exh',params.K_C_exh.Value,'ValueUnits',params.K_C_exh.Units, 'Notes', 'Cancer cell number for half-maximal exhaustion induction');
K_C_exh.UserData.Source = params.K_C_exh.Notes;
    K_C_exh.UserData.derivedFrom = params.K_C_exh.derivedFrom;
% Exhausted T cell death rate (prevents indefinite accumulation)
k_CD8_exh_death = addparameter(model,'k_CD8_exh_death',params.k_CD8_exh_death.Value,'ValueUnits',params.k_CD8_exh_death.Units, 'Notes', 'Death rate of exhausted CD8 T cells');
k_CD8_exh_death.UserData.Source = params.k_CD8_exh_death.Notes;
    k_CD8_exh_death.UserData.derivedFrom = params.k_CD8_exh_death.derivedFrom;
H_ECM_T_mot = addparameter(model,'H_ECM_T_mot',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for reduced cancer killing due to decreased T cell motility ');
H_ECM_T_exh = addparameter(model,'H_ECM_T_exh',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for ECM mediated T cell exhaustion');

addrule(model,'H_ECM_T_exh = ECM_level/(ECM_50_T_exh+ECM_level)','repeatedAssignment');
addrule(model,'H_ECM_T_mot = ECM_level/(ECM_50_T_mot+ECM_level)','repeatedAssignment');

% CXCL12-mediated T cell exclusion (PDAC-specific)
% Create Hill function (will be 0 unless rule is added by fibroblast module)
H_CXCL12_Texcl = addparameter(model,'H_CXCL12_Texcl',0,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for CXCL12-mediated T cell exclusion');
% Rule will be added by fibroblast_module_enhanced if CXCL12 exists

try % only add once
    k_Treg = addparameter(model,'k_Treg',params.k_Treg.Value,'ValueUnits',params.k_Treg.Units, 'Notes', params.k_Treg.Notes);
    k_Treg.UserData.Source = params.k_Treg.Notes;
        k_Treg.UserData.derivedFrom = params.k_Treg.derivedFrom;
catch
    % k_Treg already added by another module - this is expected
end

try
    p = addparameter(model,'k_IFNg_Tsec',params.k_IFNg_Tsec.Value,'ValueUnits',params.k_IFNg_Tsec.Units, 'Notes', 'rate of IFNg secretion from CD8 T cells ');
    p.UserData.Source = params.k_IFNg_Tsec.Notes;
        p.UserData.derivedFrom = params.k_IFNg_Tsec.derivedFrom;
    s = addspecies(model.Compartment(3),'IFNg',0,'InitialAmountUnits','nanomolarity', 'Notes', ['IFNg in the tumor comparment']);
catch
    % IFNg already added by another module - this is expected
end

% Antigen Default Hill Function
p = addparameter(model,['H_' antigen],1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', ['Hill function of tumor antigen ' antigen]);

% Add Reactions
% Thymic output of naive T cell
reaction = addreaction(model,'null -> V_C.nT');
    set(reaction,'ReactionRate','Q_nCD8_thym/nCD8_div');
    set(reaction,'Notes','Thymic output of naive T cell to blood');
% Naive T cell proliferation in the peripheral compartment and the LN compartment
reaction = addreaction(model,'null -> V_P.nT');
    set(reaction,'ReactionRate','k_nCD8_pro/nCD8_div*V_P.nT/(K_nT_pro/nCD8_div+V_P.nT)');
    set(reaction,'Notes','Naive T cell proliferation in the peripheral compartment');
% reaction = addreaction(model,'null -> V_C.nT');
%     set(reaction,'ReactionRate','k_nCD8_pro/nCD8_div*V_C.nT/(K_nT_pro/nCD8_div+V_C.nT)');
%     set(reaction,'Notes','Naive T cell proliferation in the central compartment');
% reaction = addreaction(model,'null -> V_T.nT');
%     set(reaction,'ReactionRate','k_nCD8_pro/nCD8_div*V_T.nT/(K_nT_pro/nCD8_div+V_T.nT)');
%     set(reaction,'Notes','Naive T cell proliferation in the Tumor compartment');
reaction = addreaction(model,'null -> V_LN.nT');
    set(reaction,'ReactionRate','k_nCD8_pro/nCD8_div*V_LN.nT/(K_nT_pro/nCD8_div+V_LN.nT)');
    set(reaction,'Notes','Naive T cell proliferation in the TDLN compartment');
% Naive T cell death in the peripheral compartment and the central compartment
reaction = addreaction(model,'V_P.nT -> null');
    set(reaction,'ReactionRate','k_nT_death*V_P.nT');
    set(reaction,'Notes','Naive T cell death in the peripheral compartment');
reaction = addreaction(model,'V_C.nT -> null');
    set(reaction,'ReactionRate','k_nT_death*V_C.nT');
    set(reaction,'Notes','Naive T cell death in the central compartment');
reaction = addreaction(model,'V_LN.nT -> null');
    set(reaction,'ReactionRate','k_nT_death*V_LN.nT');
    set(reaction,'Notes','Naive T cell death in the TDLN compartment');
% reaction = addreaction(model,'V_T.nT -> null');
%     set(reaction,'ReactionRate','k_nT_death*V_T.nT');
%     set(reaction,'Notes','Naive T cell death in the tumor compartment');
% Naive T cell transport into and out of the peripheral compartment
reaction = addreaction(model,'V_C.nT -> V_P.nT');
    set(reaction,'ReactionRate','q_nCD8_P_in*V_C.nT');
    set(reaction,'Notes','Naive T cell entry into the peripheral compartment');
reaction = addreaction(model,'V_P.nT -> V_C.nT');
    set(reaction,'ReactionRate','q_nCD8_P_out*V_P.nT');
    set(reaction,'Notes','Naive T cell exit from the peripheral compartment');
% Naive T cell transport into and out of the lymph node
reaction = addreaction(model,'V_C.nT -> V_LN.nT');
    set(reaction,'ReactionRate','q_nCD8_LN_in*V_C.nT');
    set(reaction,'Notes','Naive T cell entry into the lymph node');
reaction = addreaction(model,'V_LN.nT -> V_C.nT');
    set(reaction,'ReactionRate','q_nCD8_LN_out*V_LN.nT');
    set(reaction,'Notes','Naive T cell exit from the lymph node');
% Naive T cell transport into the tumor compartment
% reaction = addreaction(model,'V_C.nT -> V_T.nT');
%     set(reaction,'ReactionRate','q_nCD8_T_in*V_T*V_C.nT');
%     set(reaction,'Notes','Naive T cell entry into the tumor compartment');

% Naive T cell activation - mechanistic clonal expansion model
% Direct APC-driven activation (no competition with existing T cells)
reaction = addreaction(model,'V_LN.nT -> null');
    set(reaction,'ReactionRate',['k_T_activation_per_APC*V_LN.mcDC1*H_' antigen '*V_LN.nT']);
    set(reaction,'Notes','Naive CD8 T cell activation by mature cDC1 (cross-presentation)');
reaction = addreaction(model,'null -> V_LN.aT');
    set(reaction,'ReactionRate',['k_T_activation_per_APC*V_LN.mcDC1*H_' antigen '*V_LN.nT*n_T_expansion_burst*n_clones_tum']);
    set(reaction,'Notes','Clonal expansion of activated T cells (mechanistic formulation)');
% Activated T cell proliferation
reaction = addreaction(model,'V_LN.aT -> null');
    set(reaction,'ReactionRate','k_CD8_pro/N_aT*V_LN.aT');
    set(reaction,'Notes',['a' species_name ' cell proliferation']);
reaction = addreaction(model,'null -> V_LN.T');
    set(reaction,'ReactionRate','k_CD8_pro/N_aT*2^(N_aT)*V_LN.aT'); % *(1-H_PD1_APC)
    set(reaction,'Notes',['a' species_name ' cell proliferation']);

% T cell Death
reaction = addreaction(model,'V_C.T -> null');
    set(reaction,'ReactionRate','k_CD8_death*V_C.T');
    set(reaction,'Notes','T cell death in the central compartment');
reaction = addreaction(model,'V_P.T -> null');
    set(reaction,'ReactionRate','k_CD8_death*V_P.T');
    set(reaction,'Notes','T cell death in the peripheral compartment');
reaction = addreaction(model,'V_LN.T -> null');
    set(reaction,'ReactionRate','k_CD8_death*V_LN.T');
    set(reaction,'Notes','T cell death in the lymph node compartment');
reaction = addreaction(model,'V_T.T -> null');
    set(reaction,'ReactionRate','k_CD8_death*V_T.T');
    set(reaction,'Notes','T cell death in the tumor compartment');
% Baseline T cell exhaustion from chronic antigen exposure (distinct from death)
reaction = addreaction(model,'V_T.T -> V_T.CD8_exh');
    set(reaction,'ReactionRate','k_CD8_basal_exh*V_T.T*C_total/(C_total+K_C_exh+cell)');
    set(reaction,'Notes','Baseline T cell exhaustion from chronic antigen exposure');

% T cell clearance upon Ag clearance
reaction = addreaction(model,'V_T.T -> V_T.CD8_exh');
    set(reaction,'ReactionRate','k_cell_clear*V_T.T*(Kc_rec/(C_total^2 + Kc_rec))');
    set(reaction,'Notes','T cell clearance upon antigen clearance');

% T cell exhaustion from Treg (Treg-mediated suppression -> exhausted phenotype)
reaction = addreaction(model,'V_T.T -> V_T.CD8_exh');
    set(reaction,'ReactionRate','k_Treg*V_T.T*Tregs_/(V_T.T+Tregs_+cell)');
    set(reaction,'Notes','T cell exhaustion from Tregs');
% T cell exhaustion from cancer (PD-1/PD-L1 mediated)
reaction = addreaction(model,'V_T.T -> V_T.CD8_exh');
    set(reaction,'ReactionRate','k_Tcell*V_T.T*C_total/(C_total+V_T.T+cell)*H_PD1_C1');
    set(reaction,'Notes','T cell exhaustion from cancer (PD-1 mediated)');
% T cell exhaustion from ECM (desmoplasia-induced)
reaction = addreaction(model,'V_T.T -> V_T.CD8_exh');
    set(reaction,'ReactionRate','k_Tcell_ECM*V_T.T*H_ECM_T_exh');
    set(reaction,'Notes','T cell exhaustion from ECM');
% T cell exhaustion from APCs
% reaction = addreaction(model,'V_T.T -> V_T.T_exh');
%     set(reaction,'ReactionRate','k_Tcell*V_T.T*V_T.mAPC/(V_T.mAPC+V_T.APC+V_T.CD8+V_T.Treg+cell)*H_PD1_APC');
%     set(reaction,'Notes','T cell death from mAPCs');

% Exhausted T cell death (prevents indefinite accumulation)
reaction = addreaction(model,'V_T.CD8_exh -> null');
    set(reaction,'ReactionRate','k_CD8_exh_death*V_T.CD8_exh');
    set(reaction,'Notes','Death of exhausted CD8 T cells');

% T cell transport
% Central & Peripheral
reaction = addreaction(model,'V_C.T -> V_P.T');
    set(reaction,'ReactionRate','q_CD8_P_in*V_C.T');
    set(reaction,'Notes','T cell transport into the peripheral compartment');
reaction = addreaction(model,'V_P.T -> V_C.T');
    set(reaction,'ReactionRate','q_CD8_P_out*V_P.T');
    set(reaction,'Notes','T cell transport out of the peripheral compartment');
% Central & tumor (with CXCL12-mediated exclusion for PDAC)
reaction = addreaction(model,'V_C.T -> V_T.T');
    set(reaction,'ReactionRate','q_CD8_T_in*V_T*V_C.T*(C_total^2/(C_total^2 + Kc_rec))*(1-H_CXCL12_Texcl)');
    set(reaction,'Notes','T cell transport into the tumor compartment (reduced by CXCL12-mediated exclusion)');
% Central & LN
reaction = addreaction(model,'V_LN.T -> V_C.T');
    set(reaction,'ReactionRate','q_CD8_LN_out*V_LN.T');
    set(reaction,'Notes','T cell transport out of the lymph node compartment');
% IL2 Reactions
if (first_call)
    % IL2 consumption weighting factors
    w_IL2_CD8 = addparameter(model,'w_IL2_CD8',params.w_IL2_CD8.Value,'ValueUnits',params.w_IL2_CD8.Units, 'Notes', 'IL-2 consumption weight for CD8 cells ');
    w_IL2_CD8.UserData.Source = params.w_IL2_CD8.Notes;
        w_IL2_CD8.UserData.derivedFrom = params.w_IL2_CD8.derivedFrom;
    w_IL2_Treg = addparameter(model,'w_IL2_Treg',params.w_IL2_Treg.Value,'ValueUnits',params.w_IL2_Treg.Units, 'Notes', 'IL-2 consumption weight for Treg cells ');
    w_IL2_Treg.UserData.Source = params.w_IL2_Treg.Notes;
        w_IL2_Treg.UserData.derivedFrom = params.w_IL2_Treg.derivedFrom;
    w_IL2_aCD8 = addparameter(model,'w_IL2_aCD8',params.w_IL2_aCD8.Value,'ValueUnits',params.w_IL2_aCD8.Units, 'Notes', 'IL-2 consumption weight for activated CD8 cells ');
    w_IL2_aCD8.UserData.Source = params.w_IL2_aCD8.Notes;
    
        w_IL2_aCD8.UserData.derivedFrom = params.w_IL2_aCD8.derivedFrom;
    % IL2 Degradation
    reaction = addreaction(model,'V_LN.IL2 -> null');
        set(reaction,'ReactionRate','k_IL2_deg*V_LN.IL2*V_LN');
        set(reaction,'Notes','IL2 degradation');
    % IL2 Consumption by CD8 cells (weighted)
    reaction = addreaction(model,'V_LN.IL2 -> null');
        set(reaction,'ReactionRate','w_IL2_CD8*k_IL2_cons*V_LN.CD8*V_LN.IL2/(IL2_50+V_LN.IL2)');
        set(reaction,'Notes','IL2 consumption by CD8 T cells (weighted)');
end
% IL2 Secretion by Activated T Cells
reaction = addreaction(model,'null -> V_LN.IL2');
    set(reaction,'ReactionRate','k_IL2_sec*V_LN.aT');
    set(reaction,'Notes','IL2 secretion from activated T cells');
% IFNg Secretion by cytotoxic CD8 T Cells
reaction = addreaction(model,'null -> V_T.IFNg');
    set(reaction,'ReactionRate','k_IFNg_Tsec*V_T.T');
    set(reaction,'Notes','IFNg secretion from CD8 T cells in tumor');

% Add Rules
if (first_call)
    % Set Number of Activated T Cell Generations
    p = addparameter(model,'N_aT',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', ['Number of Activated CD8+ T Cell Generations (see Rules)']);

    addrule(model,'N_aT = N0 + N_costim*H_CD28_APC + N_IL2_CD8*V_LN.IL2/(IL2_50+V_LN.IL2)','repeatedAssignment');
end

% Get Model Rules for Updating
model_rules = get(model,'Rules');

% Update Total T Cells in tumor (Rule 3)
Tcell_rule = model_rules(3);
rule = get(Tcell_rule,'Rule');
set(Tcell_rule,'Rule',[rule '+V_T.' species_name]);

% Update Total T Cells in LN (Rule 4)
Tcell_rule = model_rules(4);
rule = get(Tcell_rule,'Rule');
set(Tcell_rule,'Rule',[rule '+V_LN.' species_name]);

K_T_C = addparameter(model,'K_T_C',params.K_T_C.Value,'ValueUnits',params.K_T_C.Units, 'Notes', 'Dependence of Teff killing rate on Teff/C ratio ');
K_T_C.UserData.Source = params.K_T_C.Notes;
    K_T_C.UserData.derivedFrom = params.K_T_C.derivedFrom;

% R50_Treg: Treg:Teff ratio for 50% inhibition of killing (PRIMARY calibration parameter)
% This is the measurable quantity from suppression assays
R50_Treg = addparameter(model,'R50_Treg',params.R50_Treg.Value,'ValueUnits',params.R50_Treg.Units, 'Notes', 'Treg:Teff ratio for 50% inhibition of T cell killing');
R50_Treg.UserData.Source = params.R50_Treg.Notes;
    R50_Treg.UserData.derivedFrom = {params.R50_Treg.Notes};

% K_T_Treg: Derived from R50_Treg for use in equations (K_T_Treg = 1/R50_Treg)
% Kept for backward compatibility with equation structure
K_T_Treg = addparameter(model,'K_T_Treg',params.K_T_Treg.Value,'ValueUnits',params.K_T_Treg.Units,'ConstantValue',false, 'Notes', 'Treg inhibition factor (derived: 1/R50_Treg)');
K_T_Treg.UserData.Source = params.K_T_Treg.Notes;
    K_T_Treg.UserData.derivedFrom = params.K_T_Treg.derivedFrom;
% Add rule to compute K_T_Treg from R50_Treg (ensures consistency if R50_Treg is varied)
addrule(model, 'K_T_Treg = 1/R50_Treg', 'repeatedAssignment');
% Mechanistic tumor killing parameters
v_T_search_volume = addparameter(model,'v_T_search_volume',params.v_T_search_volume.Value,'ValueUnits',params.v_T_search_volume.Units, 'Notes', 'Volume searched by one T cell per day');
v_T_search_volume.UserData.Source = params.v_T_search_volume.Notes;
    v_T_search_volume.UserData.derivedFrom = params.v_T_search_volume.derivedFrom;
p_T_kill_per_contact = addparameter(model,'p_T_kill_per_contact',params.p_T_kill_per_contact.Value,'ValueUnits',params.p_T_kill_per_contact.Units, 'Notes', 'Kill probability per T cell-tumor contact');
p_T_kill_per_contact.UserData.Source = params.p_T_kill_per_contact.Notes;
    p_T_kill_per_contact.UserData.derivedFrom = params.p_T_kill_per_contact.derivedFrom;

% Effective T cell killing rate (computed parameter)
k_C_Tcell_eff = addparameter(model,'k_C_Tcell_eff',0,'ValueUnits','1/day','ConstantValue',false, 'Notes', 'Effective T cell killing rate including all inhibition factors');

% Add repeated assignment rule for effective T cell killing rate
% Mechanistic search-based killing: k_eff = p_kill × v_search × T_density / V_tumor / cell_unit
% Per tumor cell death rate = (T cells × search vol × kill prob) / (tumor volume × cell unit)
% Units: dimensionless × mm³/day × cells / mm³ / cell = 1/day ✓
tcellEffRuleTxt = 'k_C_Tcell_eff = p_T_kill_per_contact * v_T_search_volume * V_T.T / V_T / cell * (1-H_ECM_T_mot) * V_T.T/(V_T.T+K_T_Treg*Tregs_+cell) * (1-H_PD1_C1) * (1-H_TGFb_Teff)';

% Get existing rules to check for duplicates
R = sbioselect(model,'Type','rule');
didReplaceTcellEff = false;
for k = 1:numel(R)
    if contains(strrep(R(k).Rule,' ',''), 'k_C_Tcell_eff=')
        set(R(k),'Rule',tcellEffRuleTxt); didReplaceTcellEff = true;
    end
end
if ~didReplaceTcellEff
    addrule(model, tcellEffRuleTxt, 'repeatedAssignment');
end

% Update Cancer Killing by T Cells (Rule 5)
% V_T.T+cell)*V_T.T/(V_T.T+K_T_Treg*Tregs_+cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_ECM_T_mot)
if (exist('cancer_types','var'))
    for i = 1:length(cancer_types)
        reaction = addreaction(model,['V_T.' cancer_types{i} ' -> V_T.C_x']);
           %set(reaction,'ReactionRate',['k_C_Tcell*V_T.' cancer_types{i} '*V_T.T/(K_T_C*V_T.' cancer_types{i} '+V_T.T+cell)*V_T.T/(V_T.T+K_T_Treg*Tregs_+cell)*(1-H_PD1_C1)*(1-H_TGFb_Teff)*(1-H_ECM_T_mot)']);
            set(reaction,'ReactionRate',['k_C_Tcell_eff*V_T.' cancer_types{i}]);
            set(reaction,'Notes','Cancer cell killing by T cells');
        rule = get(model_rules(5),'Rule');
           %set(model_rules(5),'Rule',[rule,'+(k_' cancer_types{i} '_death+k_' cancer_types{i} '_therapy)*V_T.' cancer_types{i} '+k_C_Tcell*V_T.' cancer_types{i} '*V_T.T/(K_T_C*V_T.' cancer_types{i} '+V_T.T+cell)*V_T.T/(V_T.T+K_T_Treg*Tregs_+cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_ECM_T_mot)']);
            set(model_rules(5),'Rule',[rule,'+(k_' cancer_types{i} '_death+k_' cancer_types{i} '_therapy)*V_T.' cancer_types{i} '+k_C_Tcell_eff*V_T.' cancer_types{i}]);
    end
end

% Rename Objects with 'species_name'
rename(nCD8_div,['div_' species_name]);
rename(n_clones_tum,['n_' species_name '_clones']);
rename(nCD8_C,['n' species_name]);
rename(nCD8_P,['n' species_name]);
% rename(nCD8_T,['n' species_name]);
rename(nCD8_LN,['n' species_name]);
rename(aT,['a' species_name]);
% rename(aT_T,['a' species_name]);
rename(T_C,species_name);
rename(T_P,species_name);
rename(T_T,species_name);
rename(T_LN,species_name);
rename(q_CD8_LN_out,['q_' species_name '_LN_out']);
rename(k_nCD8_act,['k_' species_name '_act']);
rename(k_CD8_pro,['k_' species_name '_pro']);
rename(k_CD8_death,['k_' species_name '_death']);
rename(q_CD8_P_in,['q_' species_name '_P_in']);
rename(q_CD8_P_out,['q_' species_name '_P_out']);
rename(q_CD8_T_in,['q_' species_name '_T_in']);
rename(q_nCD8_P_in,['q_n' species_name '_P_in']);
% rename(q_nCD8_T_in,['q_n' species_name '_T_in']);
rename(q_nCD8_LN_in,['q_n' species_name '_LN_in']);
rename(q_nCD8_P_out,['q_n' species_name '_P_out']);
rename(q_nCD8_LN_out,['q_n' species_name '_LN_out']);
rename(Q_nCD8_thym,['Q_n' species_name '_thym']);
rename(k_nCD8_pro,['k_n' species_name '_pro']);
rename(K_nT_pro,['K_n' species_name '_pro']);
rename(k_nT_death,['k_n' species_name '_death']);
rename(k_Tcell,['k_' species_name]);
rename(k_C_Tcell,['k_C_' species_name]);

warning('off','SimBiology:DimAnalysisNotDone_MatlabFcn_Dimensionless');
