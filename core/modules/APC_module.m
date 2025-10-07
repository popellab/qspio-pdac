% APC Module
%
% Models APC activation and transport
%
% Inputs: model        -- simbio model object with four compartments
%         species_name -- name of Tcells [must be unique]
%         params       -- object containing model parameter Values, Units, and Notes:
%                         - k_APC_mat--rate of APC maturation
%                         - k_APC_mig--rate of APC migration
%                         - k_APC_dth--rate of APC death
%                         - k_mAPC_dth--rate of mAPC death
%                         - APC0_T--baseline APC density in tumour
%                         - APC0_LN--baseline APC density in LN
%                         - k_c--cytokine time constant
%                         - c0--baseline cytokine concentration
%                         - c50--cytokine concentration for half-maximal APC maturation
%                         - DAMPS--concentration of cytokines released per dying cancer cell
%
% Outputs: model -- SimBiology model object with new APC module


function model = APC_module(model,params)

% Add Species
APC = addspecies(model.Compartment(3),'APC',0,'InitialAmountUnits','cell', 'Notes', 'Number of naive antigen presenting cells in the tumour');
APC = addspecies(model.Compartment(4),'APC',0,'InitialAmountUnits','cell', 'Notes', 'Number of naive antigen presenting cells in the lymph node');
mAPC = addspecies(model.Compartment(3),'mAPC',0,'InitialAmountUnits','cell', 'Notes', 'Number of mature antigen presenting cells in the tumour');
mAPC = addspecies(model.Compartment(4),'mAPC',0,'InitialAmountUnits','cell', 'Notes', 'Number of mature antigen presenting cells in the lymph node');
c = addspecies(model.Compartment(3),'c',0,'InitialAmountUnits','molarity', 'Notes', 'Concentration of maturation cytokines in the tumour');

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
k_c = addparameter(model,'k_c',params.k_c.Value,'ValueUnits',params.k_c.Units, 'Notes', 'Cytokine rate constant ');
k_c.UserData.Source = params.k_c.Notes;
    k_c.UserData.derivedFrom = params.k_c.derivedFrom;
c0 = addparameter(model,'c0',params.c0.Value,'ValueUnits',params.c0.Units, 'Notes', 'Baseline cytokine concentration ');
c0.UserData.Source = params.c0.Notes;
    c0.UserData.derivedFrom = params.c0.derivedFrom;
c50 = addparameter(model,'c50',params.c50.Value,'ValueUnits',params.c50.Units, 'Notes', 'Cytokine concentration for half-maximal APC maturation ');
c50.UserData.Source = params.c50.Notes;
    c50.UserData.derivedFrom = params.c50.derivedFrom;
DAMPs = addparameter(model,'DAMPs',params.DAMPs.Value,'ValueUnits',params.DAMPs.Units, 'Notes', 'Concentration of cytokines released per dying cancer cell ');
DAMPs.UserData.Source = params.DAMPs.Notes;
    DAMPs.UserData.derivedFrom = params.DAMPs.derivedFrom;
n_sites = addparameter(model,'n_sites_APC',params.n_sites_APC.Value,'ValueUnits',params.n_sites_APC.Units, 'Notes', 'Maxium number of T Cells an APC can interact with ');
n_sites.UserData.Source = params.n_sites_APC.Notes;
    n_sites.UserData.derivedFrom = params.n_sites_APC.derivedFrom;

% Add Reactions
% APC Reacruitment/Death in the Tumour
reaction = addreaction(model,'null -> V_T.APC');
    set(reaction,'ReactionRate','k_APC_death*(APC0_T*V_T-V_T.APC)');
    set(reaction,'Notes','APC recruitment/death in the tumour');
% APC Recruitment/Death in LN
reaction = addreaction(model,'null -> V_LN.APC');
    set(reaction,'ReactionRate','k_APC_death*(APC0_LN*V_LN-V_LN.APC)');
    set(reaction,'Notes','APC recruitment/death in LN');
% APC Maturation
reaction = addreaction(model,'V_T.APC -> V_T.mAPC');
    set(reaction,'ReactionRate','k_APC_mat*c/(c+c50)*V_T.APC');
    set(reaction,'Notes','APC maturation in the tumour');
% APC Migration to LN
reaction = addreaction(model,'V_T.mAPC -> V_LN.mAPC');
    set(reaction,'ReactionRate','k_APC_mig*V_T.mAPC');
    set(reaction,'Notes','APC migration to the lymph node');
% mAPC Death in T
reaction = addreaction(model,'V_T.mAPC -> null');
    set(reaction,'ReactionRate','k_mAPC_death*V_T.mAPC');
    set(reaction,'Notes','mAPC death in the tumour');
% mAPC Death in LN
reaction = addreaction(model,'V_LN.mAPC -> null');
    set(reaction,'ReactionRate','k_mAPC_death*V_LN.mAPC');
    set(reaction,'Notes','mAPC death in the lymph node');
% Baseline Cytokine Secretion/Degradation
reaction = addreaction(model,'null -> V_T.c');
    set(reaction,'ReactionRate','k_c*(c0-V_T.c)');
    set(reaction,'Notes','Baseline cytokine secretion/degradation');
% Cytokine Release in Response to the Tumour
reaction = addreaction(model,'null -> V_T.c');
    set(reaction,'ReactionRate','R_Tcell*DAMPs');
    set(reaction,'Notes','Cytokine release in response to the tumour');

% Update Hill Functions for APCs
addrule(model,'H_APC = n_sites_APC*V_LN.mAPC/(n_sites_APC*V_LN.mAPC+V_LN.nTreg*n_Treg_clones+cell)','repeatedAssignment');
addrule(model,'H_mAPC = n_sites_APC*V_LN.mAPC/(n_sites_APC*V_LN.mAPC+V_LN.nCD8*n_CD8_clones+cell)','repeatedAssignment');
addrule(model,'H_APCh = n_sites_APC*V_LN.mAPC/(n_sites_APC*V_LN.mAPC+V_LN.nTreg*n_CD8_clones+cell)','repeatedAssignment');
