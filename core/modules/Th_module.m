% Helper T Cell Module
%
% Models Th activation and transport
%
% Inputs: model        -- SimBiology model object with four compartments
%         params       -- object containing the default parameters
%
% Outputs: model -- SimBiology model object with new Th module


function model = Th_module(model,params)

% nCD4 is the shared naive CD4+ pool (consumed by both Th and Treg activation)
species_name = ['Th'];

% Add Species
% Activated T cells
aT = addspecies(model.Compartment(4),'aT',0,'InitialAmountUnits','cell', 'Notes', ['Number of activated ' species_name ' cells in the lymph node']);
% aT_T = addspecies(model.Compartment(3),'aT',0,'InitialAmountUnits','cell');
%     set(aT_T,'Notes',['Number of activated ' species_name ' cells in the tumor comparment']);
% Mature T cells
T_C = addspecies(model.Compartment(1),'T',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the central compartment']);
T_P = addspecies(model.Compartment(2),'T',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the peripheral compartment']);
T_T = addspecies(model.Compartment(3),'T',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the tumor compartment']);
T_LN = addspecies(model.Compartment(4),'T',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the lymph node compartment']);

s = addspecies(model.Compartment(3),'TGFb',0,'InitialAmountUnits','nanomolarity', 'Notes', ['TGFb in the tumor comparment']);
try
s = addspecies(model.Compartment(3),'IFNg',0,'InitialAmountUnits','nanomolarity', 'Notes', ['IFNg in the tumor comparment']);
catch
    % IFNg already added by another module - this is expected
end

% Add Hill Functions for APC/mAPC
H_APC = 'H_APC_Th';

% Add Parameters
k_Th_act = addparameter(model,'k_Th_act',params.k_Th_act.Value,'ValueUnits',params.k_Th_act.Units, 'Notes', 'Rate of T helper cell activation ');
k_Th_act.UserData.Source = params.k_Th_act.Notes;
    k_Th_act.UserData.derivedFrom = params.k_Th_act.derivedFrom;
k_Th_Treg = addparameter(model,'k_Th_Treg',params.k_Th_Treg.Value,'ValueUnits',params.k_Th_Treg.Units, 'Notes', [species_name ' differentiation rate to Treg']);
k_Th_Treg.UserData.Source = params.k_Th_Treg.Notes;
    k_Th_Treg.UserData.derivedFrom = params.k_Th_Treg.derivedFrom;
k_TGFb_Tsec = addparameter(model,'k_TGFb_Tsec',params.k_TGFb_Tsec.Value,'ValueUnits',params.k_TGFb_Tsec.Units, 'Notes', 'TGFb secretion rate by Treg');
k_TGFb_Tsec.UserData.Source = params.k_TGFb_Tsec.Notes;
    k_TGFb_Tsec.UserData.derivedFrom = params.k_TGFb_Tsec.derivedFrom;
k_TGFb_deg = addparameter(model,'k_TGFb_deg',params.k_TGFb_deg.Value,'ValueUnits',params.k_TGFb_deg.Units, 'Notes', 'TGF degradtion rate ');
k_TGFb_deg.UserData.Source = params.k_TGFb_deg.Notes;
    k_TGFb_deg.UserData.derivedFrom = params.k_TGFb_deg.derivedFrom;
k_CD4_pro = addparameter(model,'k_CD4_pro',params.k_CD4_pro.Value,'ValueUnits',params.k_CD4_pro.Units, 'Notes', 'CD4 proliferation rate');
k_CD4_pro.UserData.Source = params.k_CD4_pro.Notes;

    k_CD4_pro.UserData.derivedFrom = params.k_CD4_pro.derivedFrom;
k_CD4_death = addparameter(model,'k_CD4_death',params.k_CD4_death.Value,'ValueUnits',params.k_CD4_death.Units, 'Notes', 'CD4 death rate');
k_CD4_death.UserData.Source = params.k_CD4_death.Notes;

    k_CD4_death.UserData.derivedFrom = params.k_CD4_death.derivedFrom;
TGFb_50 = addparameter(model,'TGFb_50',params.TGFb_50.Value,'ValueUnits',params.TGFb_50.Units, 'Notes', 'Half-Maximal TGFb level for Th-to-Treg differentiation / chemoresistance development / M1-to-M2 polarization ');
TGFb_50.UserData.Source = params.TGFb_50.Notes;
    TGFb_50.UserData.derivedFrom = params.TGFb_50.derivedFrom;
TGFb_50_Teff = addparameter(model,'TGFb_50_Teff',params.TGFb_50_Teff.Value,'ValueUnits',params.TGFb_50_Teff.Units, 'Notes', 'Half-Maximal TGFb level for CD8 T cell inhibition ');
TGFb_50_Teff.UserData.Source = params.TGFb_50_Teff.Notes;
    TGFb_50_Teff.UserData.derivedFrom = params.TGFb_50_Teff.derivedFrom;
Kc_rec = addparameter(model,'Kc_rec',params.Kc_rec.Value,'ValueUnits',params.Kc_rec.Units, 'Notes', 'Half-Maximal cancer cell number for T cell recruitment ');
Kc_rec.UserData.Source = params.Kc_rec.Notes;
    Kc_rec.UserData.derivedFrom = params.Kc_rec.derivedFrom;
TGFbase = addparameter(model,'TGFbase',params.TGFbase.Value,'ValueUnits',params.TGFbase.Units, 'Notes', 'Baseline TGFb level in PDAC tumor ');
TGFbase.UserData.Source = params.TGFbase.Notes;
    TGFbase.UserData.derivedFrom = params.TGFbase.derivedFrom;
k_IFNg_Thsec = addparameter(model,'k_IFNg_Thsec',params.k_IFNg_Thsec.Value,'ValueUnits',params.k_IFNg_Thsec.Units, 'Notes', 'IFNg secretion rate by T helper cell ');
k_IFNg_Thsec.UserData.Source = params.k_IFNg_Thsec.Notes;
    k_IFNg_Thsec.UserData.derivedFrom = params.k_IFNg_Thsec.derivedFrom;
k_IFNg_deg = addparameter(model,'k_IFNg_deg',params.k_IFNg_deg.Value,'ValueUnits',params.k_IFNg_deg.Units, 'Notes', 'IFNg degradation rate ');
k_IFNg_deg.UserData.Source = params.k_IFNg_deg.Notes;
    k_IFNg_deg.UserData.derivedFrom = params.k_IFNg_deg.derivedFrom;
IFNg_50_ind = addparameter(model,'IFNg_50_ind',params.IFNg_50_ind.Value,'ValueUnits',params.IFNg_50_ind.Units, 'Notes', 'Half-Maximal IFNg level for PD-L1 induction ');
IFNg_50_ind.UserData.Source = params.IFNg_50_ind.Notes;
    IFNg_50_ind.UserData.derivedFrom = params.IFNg_50_ind.derivedFrom;

p = addparameter(model,'H_TGFb',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function of TGFb for Th-to-Treg differentiation / chemoresistance development / M1-to-M2 polarization');
addrule(model,'H_TGFb = V_T.TGFb/(V_T.TGFb+TGFb_50)','repeatedAssignment');
p = addparameter(model,'H_TGFb_Teff',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function of TGFb for Teff inhibition and chemoresistance development');
addrule(model,'H_TGFb_Teff = V_T.TGFb/(V_T.TGFb+TGFb_50_Teff)','repeatedAssignment');

% Add Reactions
% Naive T cell activation
reaction = addreaction(model,'V_LN.nCD4 -> null');
    set(reaction,'ReactionRate',['k_Th_act*' H_APC '*H_P1*V_LN.nCD4']);
    set(reaction,'Notes','Naive CD4 activation to Th (antigen-dependent)');
reaction = addreaction(model,'null -> V_LN.aT');
    set(reaction,'ReactionRate',['k_Th_act*' H_APC '*H_P1*V_LN.nCD4*n_CD4_clones']);
    set(reaction,'Notes','Naive CD4 activation to Th (antigen-dependent, clonal expansion)');
% Activated T cell proliferation
reaction = addreaction(model,'V_LN.aT -> null');
    set(reaction,'ReactionRate','(k_CD4_pro/N_aTh)*V_LN.aT');
    set(reaction,'Notes',['a' species_name ' cell proliferation']);
reaction = addreaction(model,'null -> V_LN.T');
    set(reaction,'ReactionRate','(k_CD4_pro/N_aTh)*2^N_aTh*V_LN.aT'); % *(1-H_PD1_APC)
    set(reaction,'Notes',['a' species_name ' cell proliferation']);
% Differentiation between Treg and Th Cells
reaction = addreaction(model,'V_T.T -> V_T.Treg');
    set(reaction,'ReactionRate','k_Th_Treg*V_T.T*H_TGFb');
    set(reaction,'Notes',['Differentiation between Treg and Th Cells']);

% T cell Death
reaction = addreaction(model,'V_C.T -> null');
    set(reaction,'ReactionRate','k_CD4_death*V_C.T');
    set(reaction,'Notes','T cell death in the central compartment');
reaction = addreaction(model,'V_P.T -> null');
    set(reaction,'ReactionRate','k_CD4_death*V_P.T');
    set(reaction,'Notes','T cell death in the peripheral compartment');
reaction = addreaction(model,'V_LN.T -> null');
    set(reaction,'ReactionRate','k_CD4_death*V_LN.T');
    set(reaction,'Notes','T cell death in the lymph node compartment');
reaction = addreaction(model,'V_T.T -> V_T.Th_exh');
    set(reaction,'ReactionRate','k_CD4_death*V_T.T');
    set(reaction,'Notes','T cell death in the tumor compartment');

% T cell clearance upon Ag clearance
reaction = addreaction(model,'V_T.T -> V_T.Th_exh');
    set(reaction,'ReactionRate','k_cell_clear*V_T.T*(Kc_rec/(C_total^2 + Kc_rec))');
    set(reaction,'Notes','T cell clearance upon antigen clearance');

% T cell transport
% Central & Peripheral
reaction = addreaction(model,'V_C.T -> V_P.T');
    set(reaction,'ReactionRate','q_Treg_P_in*V_C.T');
    set(reaction,'Notes','T cell transport into the peripheral compartment');
reaction = addreaction(model,'V_P.T -> V_C.T');
    set(reaction,'ReactionRate','q_Treg_P_out*V_P.T');
    set(reaction,'Notes','T cell transport out of the peripheral compartment');

% Central & tumor (with CXCL12-mediated exclusion for PDAC, same as CD8)
reaction = addreaction(model,'V_C.T -> V_T.T');
    set(reaction,'ReactionRate','q_Treg_T_in*V_T*V_C.T*(C_total^2/(C_total^2 + Kc_rec))*(1-H_CXCL12_Texcl)');
    set(reaction,'Notes','T cell transport into the tumor compartment (reduced by CXCL12-mediated exclusion)');
% Central & LN
reaction = addreaction(model,'V_LN.T -> V_C.T');
    set(reaction,'ReactionRate','q_Treg_LN_out*V_LN.T');
    set(reaction,'Notes','T cell transport out of the lymph node compartment');

% Tumor-local Th proliferation (PDAC TME-driven)
% Th1 cells are Ki67+ 20-30% in TME (lower than Treg 30-60%)
% Logistic carrying capacity: K = rho_Th_max * V_T (density-limited)
k_Th_pro_tumor = addparameter(model,'k_Th_pro_tumor',params.k_Th_pro_tumor.Value,...
    'ValueUnits',params.k_Th_pro_tumor.Units,...
    'Notes', 'Tumor-local Th proliferation rate (Ki67+ 20-30% in PDAC TME)');
k_Th_pro_tumor.UserData.Source = params.k_Th_pro_tumor.Notes;
    k_Th_pro_tumor.UserData.derivedFrom = params.k_Th_pro_tumor.derivedFrom;
rho_Th_max = addparameter(model,'rho_Th_max',params.rho_Th_max.Value,...
    'ValueUnits',params.rho_Th_max.Units,...
    'Notes', 'Max Th density in tumor (carrying capacity for local proliferation)');
rho_Th_max.UserData.Source = params.rho_Th_max.Notes;
    rho_Th_max.UserData.derivedFrom = params.rho_Th_max.derivedFrom;

reaction = addreaction(model,'null -> V_T.T');
    set(reaction,'ReactionRate',...
        'k_Th_pro_tumor*V_T.T*(1 - V_T.T/(rho_Th_max*V_T + cell))');
    set(reaction,'Notes','Tumor-local Th proliferation with density-limited carrying capacity');

% IL2 Reactions
% IL2 Secretion by Activated T Cells
reaction = addreaction(model,'null -> V_LN.IL2');
   set(reaction,'ReactionRate','k_IL2_sec*V_LN.aT');
   set(reaction,'Notes','IL2 secretion from activated T cells');

% TGFb Reactions
% TGFb secretion and consumption by cancer cells
reaction = addreaction(model,'null -> V_T.TGFb');
    set(reaction,'ReactionRate','k_TGFb_deg*(TGFbase - V_T.TGFb)*V_T');
    set(reaction,'Notes','TGFb secretion by PDAC cancer cells');
% TGFb Secretion by Activated Treg Cells
reaction = addreaction(model,'null -> V_T.TGFb');
   set(reaction,'ReactionRate','k_TGFb_Tsec*V_T.Treg');
   set(reaction,'Notes','TGFb secretion from activated T cells in tumor');


% IFNg Secretion by CD4 T helper Cells
reaction = addreaction(model,'null -> V_T.IFNg');
    set(reaction,'ReactionRate','k_IFNg_Thsec*V_T.T');
    set(reaction,'Notes','IFNg secretion from CD4 T cells in tumor');
% IFNg Degradation
reaction = addreaction(model,'V_T.IFNg -> null');
    set(reaction,'ReactionRate','k_IFNg_deg*V_T.IFNg');
    set(reaction,'Notes','IFNg degradtion in tumor');

% Add Rules
% Set Number of Activated T Cell Generations
p = addparameter(model,'N_aTh',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', ['Number of Activated T Helper Cell Generations (see Rules)']);
addrule(model,'N_aTh = N0 + N_costim*H_CD28_APC + N_IL2_CD4*V_LN.IL2/(IL2_50+V_LN.IL2)','repeatedAssignment');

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

% Rename Objects with 'species_name'
rename(aT,['a' species_name]);
% rename(aT_T,['a' species_name]);
rename(T_C,species_name);
rename(T_P,species_name);
rename(T_T,species_name);
rename(T_LN,species_name);

warning('off','SimBiology:DimAnalysisNotDone_MatlabFcn_Dimensionless');
