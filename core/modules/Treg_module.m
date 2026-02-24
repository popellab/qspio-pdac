% Treg Module
%
% Models Treg transport and activation by APCs [Use before antigen corresponding module]
%
% Inputs: model        -- SimBiology model object with four compartments
%         params       -- object containing model parameter Values, Units, and Notes:
%
% Outputs: model -- SimBiology model object with new Tcell module


function model = Treg_module(model,params)

% Species Names
species_name = 'Treg';
antigen = 'P0';

% Add Species
% Naive T cells
nCD4_C  = addspecies(model.Compartment(1),'nT',params.nCD4_C.Value/params.nCD4_div.Value,'InitialAmountUnits','cell');
    set(nCD4_C,'Notes',['Number of naive ' species_name ' cells in the central compartment']);
nCD4_P  = addspecies(model.Compartment(2),'nT',params.nCD4_P.Value/params.nCD4_div.Value,'InitialAmountUnits','cell');
    set(nCD4_P,'Notes',['Number of naive ' species_name ' cells in the peripheral compartment']);
% nCD4_T  = addspecies(model.Compartment(3),'nT',0,'InitialAmountUnits','cell');
%     set(nCD4_T,'Notes',['Number of naive ' species_name ' cells in the tumor compartment']);
nCD4_LN = addspecies(model.Compartment(4),'nT',params.nCD4_LN.Value/params.nCD4_div.Value,'InitialAmountUnits','cell', 'Notes', ['Number of naive ' species_name ' cells in the lymph node']);
% Activated T cells
aT = addspecies(model.Compartment(4),'aT',0,'InitialAmountUnits','cell', 'Notes', ['Number of activated ' species_name ' cells in the lymph node']);
% aT_T = addspecies(model.Compartment(3),'aT',0,'InitialAmountUnits','cell');
%     set(aT_T,'Notes',['Number of activated ' species_name ' cells in the tumor comparment']);
% Mature T cells
T_C = addspecies(model.Compartment(1),'T',0,'InitialAmountUnits','cell'); % params.nTreg_C.Value, 'Notes', ['Number of ' species_name ' cells in the central compartment']
T_P = addspecies(model.Compartment(2),'T',0,'InitialAmountUnits','cell'); % params.nTreg_P.Value, 'Notes', ['Number of ' species_name ' cells in the peripheral compartment']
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
H_APC = 'H_APC';
% Add Treg Variable
addrule(model,'Tregs_ = V_T.Treg','repeatedAssignment');

% Add Parameters
nCD4_div = addparameter(model,'nCD4_div',params.nCD4_div.Value,'ValueUnits',params.nCD4_div.Units, 'Notes', 'T Cell Diversity ');
nCD4_div.UserData.Source = params.nCD4_div.Notes;
    nCD4_div.UserData.derivedFrom = params.nCD4_div.derivedFrom;
n_clones_slf = addparameter(model,'n_clones_slf',params.n_clones_slf.Value,'ValueUnits',params.n_clones_slf.Units, 'Notes', 'Number of self-antigen-specific T cell clones ');
n_clones_slf.UserData.Source = params.n_clones_slf.Notes;
    n_clones_slf.UserData.derivedFrom = params.n_clones_slf.derivedFrom;
q_nCD4_LN_in = addparameter(model,'q_nCD4_LN_in',params.q_nCD4_LN_in.Value,'ValueUnits',params.q_nCD4_LN_in.Units, 'Notes', 'Rate of naive T cell transport into the LN ');
q_nCD4_LN_in.UserData.Source = params.q_nCD4_LN_in.Notes;
    q_nCD4_LN_in.UserData.derivedFrom = params.q_nCD4_LN_in.derivedFrom;
q_CD4_LN_out = addparameter(model,'q_CD4_LN_out',params.q_CD4_LN_out.Value,'ValueUnits',params.q_CD4_LN_out.Units, 'Notes', 'Rate of activated T cell transport out of the LN ');
q_CD4_LN_out.UserData.Source = params.q_CD4_LN_out.Notes;
    q_CD4_LN_out.UserData.derivedFrom = params.q_CD4_LN_out.derivedFrom;
q_nCD4_LN_out = addparameter(model,'q_nCD4_LN_out',params.q_nCD4_LN_out.Value,'ValueUnits',params.q_nCD4_LN_out.Units, 'Notes', 'Rate of naive T cell transport out of the LN ');
q_nCD4_LN_out.UserData.Source = params.q_nCD4_LN_out.Notes;
    q_nCD4_LN_out.UserData.derivedFrom = params.q_nCD4_LN_out.derivedFrom;
k_nCD4_act = addparameter(model,'k_nCD4_act',params.k_nCD4_act.Value,'ValueUnits',params.k_nCD4_act.Units, 'Notes', 'Treg activation rate');
k_nCD4_act.UserData.Source = params.k_nCD4_act.Notes;
    k_nCD4_act.UserData.derivedFrom = params.k_nCD4_act.derivedFrom;
k_Treg_pro = addparameter(model,'k_Treg_pro',params.k_Treg_pro.Value,'ValueUnits',params.k_Treg_pro.Units, 'Notes', 'Treg proliferation rate');
k_Treg_pro.UserData.Source = params.k_Treg_pro.Notes;

    k_Treg_pro.UserData.derivedFrom = params.k_Treg_pro.derivedFrom;
k_Treg_death = addparameter(model,'k_Treg_death',params.k_Treg_death.Value,'ValueUnits',params.k_Treg_death.Units, 'Notes', 'Treg death rate');
k_Treg_death.UserData.Source = params.k_Treg_death.Notes;

    k_Treg_death.UserData.derivedFrom = params.k_Treg_death.derivedFrom;
k_Treg_pro_tumor = addparameter(model,'k_Treg_pro_tumor',params.k_Treg_pro_tumor.Value,...
    'ValueUnits',params.k_Treg_pro_tumor.Units,...
    'Notes', 'Tumor-local Treg proliferation rate (Ki67+ 30-60% in PDAC TME)');
k_Treg_pro_tumor.UserData.Source = params.k_Treg_pro_tumor.Notes;
    k_Treg_pro_tumor.UserData.derivedFrom = params.k_Treg_pro_tumor.derivedFrom;
rho_Treg_max = addparameter(model,'rho_Treg_max',params.rho_Treg_max.Value,...
    'ValueUnits',params.rho_Treg_max.Units,...
    'Notes', 'Max Treg density in tumor (carrying capacity for local proliferation)');
rho_Treg_max.UserData.Source = params.rho_Treg_max.Notes;
    rho_Treg_max.UserData.derivedFrom = params.rho_Treg_max.derivedFrom;
q_CD4_P_in = addparameter(model,'q_CD4_P_in',params.q_CD4_P_in.Value,'ValueUnits',params.q_CD4_P_in.Units, 'Notes', 'rate of Treg transport into the peripheral compartment ');
q_CD4_P_in.UserData.Source = params.q_CD4_P_in.Notes;
    q_CD4_P_in.UserData.derivedFrom = params.q_CD4_P_in.derivedFrom;
q_CD4_P_out = addparameter(model,'q_CD4_P_out',params.q_CD4_P_out.Value,'ValueUnits',params.q_CD4_P_out.Units, 'Notes', 'rate of Treg transport out of the peripheral compartment ');
q_CD4_P_out.UserData.Source = params.q_CD4_P_out.Notes;
    q_CD4_P_out.UserData.derivedFrom = params.q_CD4_P_out.derivedFrom;
q_CD4_T_in = addparameter(model,'q_CD4_T_in',params.q_CD4_T_in.Value,'ValueUnits',params.q_CD4_T_in.Units, 'Notes', 'rate of Treg transport into the tumor compartment ');
q_CD4_T_in.UserData.Source = params.q_CD4_T_in.Notes;
    q_CD4_T_in.UserData.derivedFrom = params.q_CD4_T_in.derivedFrom;
q_nCD4_P_in = addparameter(model,'q_nCD4_P_in',params.q_nCD4_P_in.Value,'ValueUnits',params.q_nCD4_P_in.Units, 'Notes', 'rate of naive Treg transport into the peripheral compartment ');
q_nCD4_P_in.UserData.Source = params.q_nCD4_P_in.Notes;
    q_nCD4_P_in.UserData.derivedFrom = params.q_nCD4_P_in.derivedFrom;
% q_nCD4_T_in = addparameter(model,'q_nCD4_T_in',params.q_nCD4_T_in.Value,'ValueUnits',params.q_nCD4_T_in.Units);
%     set(q_nCD4_T_in,'Notes',['rate of n' species_name ' transport into the tumor compartment ' params.q_nCD4_T_in.Notes]);
q_nCD4_P_out = addparameter(model,'q_nCD4_P_out',params.q_nCD4_P_out.Value,'ValueUnits',params.q_nCD4_P_out.Units, 'Notes', 'rate of naive Treg transport out of the peripheral compartment');
q_nCD4_P_out.UserData.Source = params.q_nCD4_P_out.Notes;
    q_nCD4_P_out.UserData.derivedFrom = params.q_nCD4_P_out.derivedFrom;
Q_nCD4_thym = addparameter(model,'Q_nCD4_thym',params.Q_nCD4_thym.Value,'ValueUnits',params.Q_nCD4_thym.Units, 'Notes', 'Thymic output of naive Treg cells');
Q_nCD4_thym.UserData.Source = params.Q_nCD4_thym.Notes;
    Q_nCD4_thym.UserData.derivedFrom = params.Q_nCD4_thym.derivedFrom;
k_nCD4_pro = addparameter(model,'k_nCD4_pro',params.k_nCD4_pro.Value,'ValueUnits',params.k_nCD4_pro.Units, 'Notes', 'rate of naive Treg proliferation ');
k_nCD4_pro.UserData.Source = params.k_nCD4_pro.Notes;
    k_nCD4_pro.UserData.derivedFrom = params.k_nCD4_pro.derivedFrom;
K_nT_pro = addparameter(model,'K_nT_pro',params.K_nT_pro.Value,'ValueUnits',params.K_nT_pro.Units, 'Notes', 'half-maximal peripheral proliferation of of naive Treg');
K_nT_pro.UserData.Source = params.K_nT_pro.Notes;
    K_nT_pro.UserData.derivedFrom = params.K_nT_pro.derivedFrom;
k_nT_death = addparameter(model,'k_nT_death',params.k_nT_death.Value,'ValueUnits',params.k_nT_death.Units, 'Notes', 'rate of naive Treg death ');
k_nT_death.UserData.Source = params.k_nT_death.Notes;
    k_nT_death.UserData.derivedFrom = params.k_nT_death.derivedFrom;

f_nTreg = addparameter(model,'f_nTreg',params.f_nTreg.Value,'ValueUnits',params.f_nTreg.Units, 'Notes', 'Fraction of naturally-occurring Tregs');
f_nTreg.UserData.Source = params.f_nTreg.Notes;
    f_nTreg.UserData.derivedFrom = params.f_nTreg.derivedFrom;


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
    p  = addparameter(model,'w_IL2_CD8',params.w_IL2_CD8.Value,'ValueUnits',params.w_IL2_CD8.Units, 'Notes', 'Relative fraction of IL2 that mature CD8+ T cells consume ');   % CD8 << Treg
        p.UserData.derivedFrom = params.w_IL2_CD8.derivedFrom;
    p  = addparameter(model,'w_IL2_Treg',params.w_IL2_Treg.Value,'ValueUnits',params.w_IL2_Treg.Units, 'Notes', 'Relative fraction of IL2 that Tregs consume ');   % CD8 << Treg
        p.UserData.derivedFrom = params.w_IL2_Treg.derivedFrom;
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

try % only add once
    k_Treg = addparameter(model,'k_Treg',params.k_Treg.Value,'ValueUnits',params.k_Treg.Units, 'Notes', params.k_Treg.Notes);
    k_Treg.UserData.Source = params.k_Treg.Notes;
        k_Treg.UserData.derivedFrom = params.k_Treg.derivedFrom;
catch
    % k_Treg already added by another module - this is expected
end

% Antigen Default Hill Function
p = addparameter(model,['H_' antigen],1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', ['Hill function of tumor antigen' antigen]);

% Add Reactions
% Thymic output of naive T cell
reaction = addreaction(model,'null -> V_C.nT');
    set(reaction,'ReactionRate','Q_nCD4_thym/nCD4_div');
    set(reaction,'Notes','Thymic output of naive T cell to blood');
% Naive T cell proliferation in the peripheral compartment and the LN compartment
reaction = addreaction(model,'null -> V_P.nT');
    set(reaction,'ReactionRate','k_nCD4_pro/nCD4_div*V_P.nT/(K_nT_pro/nCD4_div+V_P.nT)');
    set(reaction,'Notes','Naive T cell proliferation in the peripheral compartment');
% reaction = addreaction(model,'null -> V_C.nT');
%     set(reaction,'ReactionRate','k_nCD4_pro/nCD4_div*V_C.nT/(K_nT_pro/nCD4_div+V_C.nT)');
%     set(reaction,'Notes','Naive T cell proliferation in the central compartment');
% reaction = addreaction(model,'null -> V_T.nT');
%     set(reaction,'ReactionRate','k_nCD4_pro/nCD4_div*V_T.nT/(K_nT_pro/nCD4_div+V_T.nT)');
%     set(reaction,'Notes','Naive T cell proliferation in the Tumor compartment');
reaction = addreaction(model,'null -> V_LN.nT');
    set(reaction,'ReactionRate','k_nCD4_pro/nCD4_div*V_LN.nT/(K_nT_pro/nCD4_div+V_LN.nT)');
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
    set(reaction,'ReactionRate','q_nCD4_P_in*V_C.nT');
    set(reaction,'Notes','Naive T cell entry into the peripheral compartment');
reaction = addreaction(model,'V_P.nT -> V_C.nT');
    set(reaction,'ReactionRate','q_nCD4_P_out*V_P.nT');
    set(reaction,'Notes','Naive T cell exit from the peripheral compartment');
% Naive T cell transport into and out of the lymph node
reaction = addreaction(model,'V_C.nT -> V_LN.nT');
    set(reaction,'ReactionRate','q_nCD4_LN_in*V_C.nT');
    set(reaction,'Notes','Naive T cell entry into the lymph node');
reaction = addreaction(model,'V_LN.nT -> V_C.nT');
    set(reaction,'ReactionRate','q_nCD4_LN_out*V_LN.nT');
    set(reaction,'Notes','Naive T cell exit from the lymph node');
% Naive T cell transport into the tumor compartment
% reaction = addreaction(model,'V_C.nT -> V_T.nT');
%     set(reaction,'ReactionRate','q_nCD4_T_in*V_T*V_C.nT');
%     set(reaction,'Notes','Naive T cell entry into the tumor compartment');

% Naive T cell activation (antigen-dependent for induced Tregs)
reaction = addreaction(model,'V_LN.nT -> null');
    set(reaction,'ReactionRate',['(1-f_nTreg)*k_nCD4_act*' H_APC '*H_' antigen '*V_LN.nT']);
    set(reaction,'Notes','Naive T cell activation (antigen-dependent)');
reaction = addreaction(model,'null -> V_LN.aT');
    set(reaction,'ReactionRate',['(1-f_nTreg)*k_nCD4_act*' H_APC '*H_' antigen '*V_LN.nT*n_clones_slf']);
    set(reaction,'Notes','Naive T cell activation (antigen-dependent)');
% Constitutive activation for naturally occurring Tregs
reaction = addreaction(model,'V_LN.nT -> null');
    set(reaction,'ReactionRate',['f_nTreg*k_nCD4_act*' H_APC '*V_LN.nT']);
    set(reaction,'Notes','Constitutive Treg activation (antigen-independent)');
reaction = addreaction(model,'null -> V_LN.aT');
    set(reaction,'ReactionRate',['f_nTreg*k_nCD4_act*' H_APC '*V_LN.nT*n_clones_slf']);
    set(reaction,'Notes','Constitutive Treg activation (antigen-independent)');
% Activated T cell proliferation (homeostatic, not clonal expansion)
reaction = addreaction(model,'V_LN.aT -> null');
    set(reaction,'ReactionRate','k_Treg_pro*V_LN.aT');
    set(reaction,'Notes',['a' species_name ' cell proliferation']);
reaction = addreaction(model,'null -> V_LN.T');
    set(reaction,'ReactionRate','k_Treg_pro*V_LN.aT');
    set(reaction,'Notes',['a' species_name ' cell proliferation']);

% T cell Death
reaction = addreaction(model,'V_C.T -> null');
    set(reaction,'ReactionRate','k_Treg_death*V_C.T');
    set(reaction,'Notes','T cell death in the central compartment');
reaction = addreaction(model,'V_P.T -> null');
    set(reaction,'ReactionRate','k_Treg_death*V_P.T');
    set(reaction,'Notes','T cell death in the peripheral compartment');
reaction = addreaction(model,'V_LN.T -> null');
    set(reaction,'ReactionRate','k_Treg_death*V_LN.T');
    set(reaction,'Notes','T cell death in the lymph node compartment');
reaction = addreaction(model,'V_T.T -> null');
    set(reaction,'ReactionRate','k_Treg_death*V_T.T');
    set(reaction,'Notes','T cell death in the tumor compartment');

% T cell clearance upon Ag clearance (only induced Tregs, not nTregs)
reaction = addreaction(model,'V_T.T -> null');
    set(reaction,'ReactionRate','(1-f_nTreg)*k_cell_clear*V_T.T*(Kc_rec/(C_total^2 + Kc_rec))');
    set(reaction,'Notes','Induced Treg clearance upon antigen clearance (nTregs persist)');

% Tumor-local Treg proliferation (PDAC TME-driven)
% Tregs are highly Ki67+ (30-60%) in PDAC tumors (Balli 2017, Plitas 2016)
% Logistic carrying capacity: K = rho_Treg_max * V_T (density-limited)
% Grows with tumor volume; prevents unbounded Treg accumulation
reaction = addreaction(model,'null -> V_T.T');
    set(reaction,'ReactionRate',...
        'k_Treg_pro_tumor*V_T.T*(1 - V_T.T/(rho_Treg_max*V_T + cell))');
    set(reaction,'Notes','Tumor-local Treg proliferation with density-limited carrying capacity');

% T cell transport
% Central & Peripheral
reaction = addreaction(model,'V_C.T -> V_P.T');
    set(reaction,'ReactionRate','q_CD4_P_in*V_C.T');
    set(reaction,'Notes','T cell transport into the peripheral compartment');
reaction = addreaction(model,'V_P.T -> V_C.T');
    set(reaction,'ReactionRate','q_CD4_P_out*V_P.T');
    set(reaction,'Notes','T cell transport out of the peripheral compartment');
% Central & tumor
reaction = addreaction(model,'V_C.T -> V_T.T');
    set(reaction,'ReactionRate','q_CD4_T_in*V_T*V_C.T*(C_total^2/(C_total^2 + Kc_rec))');
    set(reaction,'Notes','T cell transport into the tumor compartment');
% Central & LN
reaction = addreaction(model,'V_LN.T -> V_C.T');
    set(reaction,'ReactionRate','q_CD4_LN_out*V_LN.T');
    set(reaction,'Notes','T cell transport out of the lymph node compartment');
% IL2 Reactions
if (first_call)
    % IL2 Degradation
    reaction = addreaction(model,'V_LN.IL2 -> null');
        set(reaction,'ReactionRate','k_IL2_deg*V_LN.IL2*V_LN');
        set(reaction,'Notes','IL2 degradation');
    % IL2 Consumption
    reaction = addreaction(model,'V_LN.IL2 -> null');
        set(reaction,'ReactionRate','w_IL2_CD8*k_IL2_cons*V_LN.CD8*V_LN.IL2/(IL2_50+V_LN.IL2)');
        set(reaction,'Notes','IL2 consumption by T cells');
end

% IL2 Consumption by Tregs (weighted)
reaction = addreaction(model,'V_LN.IL2 -> null');
    set(reaction,'ReactionRate','w_IL2_Treg*k_IL2_cons*V_LN.T*V_LN.IL2/(IL2_50_Treg+V_LN.IL2)');
    set(reaction,'Notes','IL2 consumption by Tregs (weighted)');

% Add Rules
if (first_call)
    % Set Number of Activated T Cell Generations
    p = addparameter(model,'N_aT',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', ['Number of Activated CD8+ T Cell Generations']);

    addrule(model,'N_aT = N0 + N_costim*H_CD28_APC + N_IL2_CD8*V_LN.IL2/(IL2_50+V_LN.IL2)','repeatedAssignment');

    p = addparameter(model,'N_aT0',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', ['Number of Activated Treg Generations']);

    addrule(model,'N_aT0 = N0 + N_costim*H_CD28_APC + N_IL2_CD4*V_LN.IL2/(IL2_50+V_LN.IL2)','repeatedAssignment');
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

% Rename Objects with 'species_name'
rename(nCD4_div,['div_' species_name]);
rename(n_clones_slf,['n_' species_name '_clones']);
rename(nCD4_C,['n' species_name]);
rename(nCD4_P,['n' species_name]);
% rename(nCD4_T,['n' species_name]);
rename(nCD4_LN,['n' species_name]);
rename(aT,['a' species_name]);
% rename(aT_T,['a' species_name]);
rename(T_C,species_name);
rename(T_P,species_name);
rename(T_T,species_name);
rename(T_LN,species_name);
rename(q_CD4_LN_out,['q_' species_name '_LN_out']);
rename(k_nCD4_act,['k_' species_name '_act']);
% Use Treg-specific kinetic parameters (k_Treg_pro, k_Treg_death) for realistic dynamics
% These parameters are already renamed to be Treg-specific in parameter definitions above
rename(q_CD4_P_in,['q_' species_name '_P_in']);
rename(q_CD4_P_out,['q_' species_name '_P_out']);
rename(q_CD4_T_in,['q_' species_name '_T_in']);
rename(q_nCD4_P_in,['q_n' species_name '_P_in']);
% rename(q_nCD4_T_in,['q_n' species_name '_T_in']);
rename(q_nCD4_LN_in,['q_n' species_name '_LN_in']);
rename(q_nCD4_P_out,['q_n' species_name '_P_out']);
rename(q_nCD4_LN_out,['q_n' species_name '_LN_out']);
rename(Q_nCD4_thym,['Q_n' species_name '_thym']);
rename(k_nCD4_pro,['k_n' species_name '_pro']);
rename(K_nT_pro,['K_n' species_name '_pro']);
rename(k_nT_death,['k_n' species_name '_death']);

warning('off','SimBiology:DimAnalysisNotDone_MatlabFcn_Dimensionless');
