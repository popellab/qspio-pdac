% APC Module
%
% Models APC recruitment, maturation, migration, and death.
%
% APC maturation is driven by DAMPs (bootstrap from tumor cell death) and IL-12
% (amplification from activated immune system), using OR logic. Maturation is
% inhibited by IL-10 and TGFb. H_IL12 and H_IL10 are created by macrophage_module;
% H_DAMP and H_TGFb_APC are created here with rules.
%
% Inputs: model        -- simbio model object with four compartments
%         params       -- object containing model parameter Values, Units, and Notes:
%                         - k_APC_mat--rate of APC maturation
%                         - k_APC_mig--rate of APC migration
%                         - k_APC_death--rate of APC death
%                         - k_mAPC_death--rate of mAPC death
%                         - APC0_T--baseline APC density in tumour
%                         - APC0_LN--baseline APC density in LN
%                         - DAMP_50--half-max death rate for DAMP-mediated maturation
%                         - TGFb_50_APC--half-max TGFb for APC maturation inhibition
%
% Requires from fibroblast_module_enhanced:
%   ECM_level, ECM_50_APC_mig -- for H_ECM_APC_mig Hill function
%
% Outputs: model -- SimBiology model object with new APC module


function model = APC_module(model,params)

% Add Species
APC = addspecies(model.Compartment(3),'APC',0,'InitialAmountUnits','cell', 'Notes', 'Number of naive antigen presenting cells in the tumour');
APC = addspecies(model.Compartment(4),'APC',0,'InitialAmountUnits','cell', 'Notes', 'Number of naive antigen presenting cells in the lymph node');
mAPC = addspecies(model.Compartment(3),'mAPC',0,'InitialAmountUnits','cell', 'Notes', 'Number of mature antigen presenting cells in the tumour');
mAPC = addspecies(model.Compartment(4),'mAPC',0,'InitialAmountUnits','cell', 'Notes', 'Number of mature antigen presenting cells in the lymph node');

% Add Parameters
k_APC_mat = addparameter(model,'k_APC_mat',params.k_APC_mat.Value,'ValueUnits',params.k_APC_mat.Units, 'Notes', 'Maximum rate of APC maturation ');
k_APC_mat.UserData.Source = params.k_APC_mat.Notes;
    k_APC_mat.UserData.derivedFrom = params.k_APC_mat.derivedFrom;
k_APC_mig = addparameter(model,'k_APC_mig',params.k_APC_mig.Value,'ValueUnits',params.k_APC_mig.Units, 'Notes', 'Rate of APC migration ');
k_APC_mig.UserData.Source = params.k_APC_mig.Notes;
    k_APC_mig.UserData.derivedFrom = params.k_APC_mig.derivedFrom;
k_APC_death = addparameter(model,'k_APC_death',params.k_APC_death.Value,'ValueUnits',params.k_APC_death.Units, 'Notes', 'Rate of APC death ');
k_APC_death.UserData.Source = params.k_APC_death.Notes;
    k_APC_death.UserData.derivedFrom = params.k_APC_death.derivedFrom;
k_mAPC_death = addparameter(model,'k_mAPC_death',params.k_mAPC_death.Value,'ValueUnits',params.k_mAPC_death.Units, 'Notes', 'Rate of mAPC death');
k_mAPC_death.UserData.Source = params.k_mAPC_death.Notes;
    k_mAPC_death.UserData.derivedFrom = params.k_mAPC_death.derivedFrom;
APC0_T = addparameter(model,'APC0_T',params.APC0_T.Value,'ValueUnits',params.APC0_T.Units, 'Notes', 'Steady state density of CD103+ APCs in the tumor, calculated to fit basal APC equal to 26000/cm^3 from (Lavin 2017, PMID: 28475900)');
APC0_LN = addparameter(model,'APC0_LN',params.APC0_LN.Value,'ValueUnits',params.APC0_LN.Units, 'Notes', 'Steady state density of all APC subtypes in the LN (Catron 2004, PMID: 15357945)- divided by 10 to only take CD103+ based on (Lavin 2017, PMID: 28475900)');
n_sites = addparameter(model,'n_sites_APC',params.n_sites_APC.Value,'ValueUnits',params.n_sites_APC.Units, 'Notes', 'Maxium number of T Cells an APC can interact with ');
n_sites.UserData.Source = params.n_sites_APC.Notes;
    n_sites.UserData.derivedFrom = params.n_sites_APC.derivedFrom;

% DAMP-mediated APC maturation parameters
% R_Tcell (Rule 5, defined in simbio_init) accumulates total cancer death rate;
% H_DAMP converts this to a [0,1] maturation signal
DAMP_50 = addparameter(model,'DAMP_50',params.DAMP_50.Value,'ValueUnits',params.DAMP_50.Units, 'Notes', 'Half-maximal tumor death rate for DAMP-mediated APC maturation');
DAMP_50.UserData.Source = params.DAMP_50.Notes;
    DAMP_50.UserData.derivedFrom = params.DAMP_50.derivedFrom;
H_DAMP = addparameter(model,'H_DAMP',0,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for DAMP-mediated APC maturation (uses R_Tcell = total cancer death rate)');

% TGFb inhibition of APC maturation (PDAC-specific: TGFb-rich stroma suppresses DC function)
TGFb_50_APC = addparameter(model,'TGFb_50_APC',params.TGFb_50_APC.Value,'ValueUnits',params.TGFb_50_APC.Units, 'Notes', 'Half-maximal TGFb for inhibition of APC maturation');
TGFb_50_APC.UserData.Source = params.TGFb_50_APC.Notes;
    TGFb_50_APC.UserData.derivedFrom = params.TGFb_50_APC.derivedFrom;
H_TGFb_APC = addparameter(model,'H_TGFb_APC',0,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for TGFb inhibition of APC maturation');

% ECM inhibition of APC migration/recruitment (PDAC-specific: dense stroma impedes DC trafficking)
H_ECM_APC_mig = addparameter(model,'H_ECM_APC_mig',0,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for ECM inhibition of APC migration and recruitment');

% Rules for DAMP, TGFb, and ECM Hill functions
addrule(model,'H_DAMP = R_Tcell/(R_Tcell+DAMP_50)','repeatedAssignment');
addrule(model,'H_TGFb_APC = V_T.TGFb/(V_T.TGFb+TGFb_50_APC)','repeatedAssignment');
addrule(model,'H_ECM_APC_mig = ECM_level/(ECM_50_APC_mig+ECM_level)','repeatedAssignment');

% Add Reactions
% APC recruitment into tumor (impeded by ECM)
reaction = addreaction(model,'null -> V_T.APC');
    set(reaction,'ReactionRate','k_APC_death*APC0_T*V_T*(1-H_ECM_APC_mig)');
    set(reaction,'Notes','APC recruitment into tumor (reduced by stromal ECM barrier)');
% APC death in tumor
reaction = addreaction(model,'V_T.APC -> null');
    set(reaction,'ReactionRate','k_APC_death*V_T.APC');
    set(reaction,'Notes','APC death/turnover in tumor');
% APC Recruitment/Death in LN
reaction = addreaction(model,'null -> V_LN.APC');
    set(reaction,'ReactionRate','k_APC_death*(APC0_LN*V_LN-V_LN.APC)');
    set(reaction,'Notes','APC recruitment/death in LN');
% APC Maturation
% OR logic: either DAMPs (bootstrap) or IL-12 (amplification) can drive maturation.
% Inhibited by IL-10 and TGFb. H_IL12 and H_IL10 are created by macrophage_module.
reaction = addreaction(model,'V_T.APC -> V_T.mAPC');
    set(reaction,'ReactionRate','k_APC_mat*V_T.APC*(1-(1-H_DAMP)*(1-H_IL12))*(1-H_IL10)*(1-H_TGFb_APC)');
    set(reaction,'Notes','APC maturation in the tumour (DAMP+IL12 driven, IL10+TGFb inhibited)');
% APC Migration to LN (impeded by ECM)
reaction = addreaction(model,'V_T.mAPC -> V_LN.mAPC');
    set(reaction,'ReactionRate','k_APC_mig*V_T.mAPC*(1-H_ECM_APC_mig)');
    set(reaction,'Notes','APC migration to the lymph node (reduced by stromal ECM barrier)');
% mAPC Death in T
reaction = addreaction(model,'V_T.mAPC -> null');
    set(reaction,'ReactionRate','k_mAPC_death*V_T.mAPC');
    set(reaction,'Notes','mAPC death in the tumour');
% mAPC Death in LN
reaction = addreaction(model,'V_LN.mAPC -> null');
    set(reaction,'ReactionRate','k_mAPC_death*V_LN.mAPC');
    set(reaction,'Notes','mAPC death in the lymph node');

% Update Hill Functions for APCs
addrule(model,'H_APC = n_sites_APC*V_LN.mAPC/(n_sites_APC*V_LN.mAPC+V_LN.nTreg*n_Treg_clones+cell)','repeatedAssignment');
addrule(model,'H_mAPC = n_sites_APC*V_LN.mAPC/(n_sites_APC*V_LN.mAPC+V_LN.nCD8*n_CD8_clones+cell)','repeatedAssignment');
addrule(model,'H_APCh = n_sites_APC*V_LN.mAPC/(n_sites_APC*V_LN.mAPC+V_LN.nTreg*n_CD8_clones+cell)','repeatedAssignment');
