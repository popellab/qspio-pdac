% Enhanced Fibroblast Module (PSC-based) with CAF Subtype Differentiation
%
% Models pancreatic stellate cell (PSC) biology in PDAC tumor microenvironment
% with three functionally distinct CAF subtypes:
%   - iCAF: inflammatory CAFs (IL-6, CCL5 secretion -> immunosuppression)
%   - myCAF: myofibroblastic CAFs (ECM, CXCL12, TGFb, VEGF -> desmoplasia)
%   - apCAF: antigen-presenting CAFs (tolerogenic antigen presentation -> Treg induction)
%
% Based on: Elyada 2019 (PMID: 31197017), Biffi 2019 (PMID: 30366930)
%
% KEY FEATURES:
% 1. PSC nomenclature: qPSC (quiescent) -> iCAF/myCAF/apCAF (activated subtypes)
% 2. TGFb-dependent lineage commitment: high TGFb -> myCAF, low TGFb -> iCAF
% 3. IL-6/JAK/STAT3 autocrine feedback promotes iCAF phenotype (Biffi 2019)
% 4. iCAF/myCAF interconversion (Biffi 2019 plasticity)
% 5. Redistributed cytokine production by subtype
% 6. apCAF tolerogenic antigen presentation (Elyada 2019)
% 7. aPSC_total backward-compatibility parameter (sum of all subtypes)
%
% Inputs: model        -- SimBiology model object with four compartments
%         params       -- object containing model parameter Values, Units, and Notes
%
% Outputs: model -- SimBiology model object with enhanced fibroblast module

function model = fibroblast_module_enhanced(model,params)

%% Add Species
qPSC = addspecies(model.Compartment(3),'qPSC',0,'InitialAmountUnits','cell');
    set(qPSC,'Notes',['Quiescent pancreatic stellate cells in tumor compartment. ' ...
        'In normal pancreas, PSCs store vitamin A and maintain stromal homeostasis.']);

iCAF = addspecies(model.Compartment(3),'iCAF',0,'InitialAmountUnits','cell');
    set(iCAF,'Notes',['Inflammatory cancer-associated fibroblasts. ' ...
        'Secrete IL-6 and CCL5, driving MDSC recruitment and M2 polarization. ' ...
        'Favored when TGFb is low (Biffi 2019, Elyada 2019).']);

myCAF = addspecies(model.Compartment(3),'myCAF',0,'InitialAmountUnits','cell');
    set(myCAF,'Notes',['Myofibroblastic cancer-associated fibroblasts. ' ...
        'Secrete ECM, CXCL12, TGFb, VEGF. Build desmoplastic barrier. ' ...
        'Favored by TGFb signaling (Biffi 2019).']);

apCAF = addspecies(model.Compartment(3),'apCAF',0,'InitialAmountUnits','cell');
    set(apCAF,'Notes',['Antigen-presenting cancer-associated fibroblasts. ' ...
        'Express MHC-II, present tumor antigen tolerogenically -> Treg induction. ' ...
        'Rarest subtype ~2-5% of CAFs (Elyada 2019).']);

ECM = addspecies(model.Compartment(3),'ECM',0,'InitialAmountUnits','milligram');
    set(ECM,'Notes',['Extracellular matrix (collagen, fibronectin, hyaluronic acid) in tumor (total mass in mg). ' ...
        'Drives desmoplastic reaction, impairs T cell motility, induces T cell exhaustion. ' ...
        'Effective MW ~300 kDa (collagen type I).']);

PDGF = addspecies(model.Compartment(3),'PDGF',0,'InitialAmountUnits','nanomolarity');
    set(PDGF,'Notes','Platelet-derived growth factor in tumor compartment. Key activator of PSCs and driver of CAF proliferation.');

CXCL12 = addspecies(model.Compartment(3),'CXCL12',0,'InitialAmountUnits','nanomolarity');
    set(CXCL12,'Notes','CXCL12/SDF-1 chemokine secreted by iCAFs. Major T cell exclusion mechanism in PDAC via CXCR4 signaling (Elyada 2019, Ogawa 2021).');

IL6 = addspecies(model.Compartment(3),'IL6',0,'InitialAmountUnits','nanomolarity');
    set(IL6,'Notes','Interleukin-6 inflammatory cytokine secreted by iCAFs. Promotes MDSC recruitment, M2 polarization, tumor progression.');

%% Add Parameters - PSC Dynamics
k_psc_encounter = addparameter(model,'k_psc_encounter',params.k_psc_encounter.Value,'ValueUnits',params.k_psc_encounter.Units, 'Notes', 'Rate of encountering resident PSCs as tumor expands into pancreas');
k_psc_encounter.UserData.Source = params.k_psc_encounter.Notes;
    k_psc_encounter.UserData.derivedFrom = params.k_psc_encounter.derivedFrom;

k_psc_const = addparameter(model,'k_psc_const',params.k_psc_const.Value,'ValueUnits',params.k_psc_const.Units, 'Notes', 'Constitutive PSC density in pancreatic tissue');
k_psc_const.UserData.Source = params.k_psc_const.Notes;
    k_psc_const.UserData.derivedFrom = params.k_psc_const.derivedFrom;

% CAF subtype activation rates
p = addparameter(model,'k_psc_activation_myCAF',params.k_psc_activation_myCAF.Value,'ValueUnits',params.k_psc_activation_myCAF.Units, 'Notes', 'qPSC->myCAF activation rate (TGFb-driven)');
p.UserData.Source = params.k_psc_activation_myCAF.Notes;
    p.UserData.derivedFrom = params.k_psc_activation_myCAF.derivedFrom;

p = addparameter(model,'k_psc_activation_iCAF',params.k_psc_activation_iCAF.Value,'ValueUnits',params.k_psc_activation_iCAF.Units, 'Notes', 'qPSC->iCAF activation rate (low TGFb)');
p.UserData.Source = params.k_psc_activation_iCAF.Notes;
    p.UserData.derivedFrom = params.k_psc_activation_iCAF.derivedFrom;

p = addparameter(model,'k_psc_activation_apCAF',params.k_psc_activation_apCAF.Value,'ValueUnits',params.k_psc_activation_apCAF.Units, 'Notes', 'qPSC->apCAF activation rate (constitutive low)');
p.UserData.Source = params.k_psc_activation_apCAF.Notes;
    p.UserData.derivedFrom = params.k_psc_activation_apCAF.derivedFrom;

% Interconversion rates
p = addparameter(model,'k_iCAF_to_myCAF',params.k_iCAF_to_myCAF.Value,'ValueUnits',params.k_iCAF_to_myCAF.Units, 'Notes', 'iCAF->myCAF interconversion (TGFb-driven)');
p.UserData.Source = params.k_iCAF_to_myCAF.Notes;
    p.UserData.derivedFrom = params.k_iCAF_to_myCAF.derivedFrom;

p = addparameter(model,'k_myCAF_to_iCAF',params.k_myCAF_to_iCAF.Value,'ValueUnits',params.k_myCAF_to_iCAF.Units, 'Notes', 'myCAF->iCAF interconversion (low TGFb)');
p.UserData.Source = params.k_myCAF_to_iCAF.Notes;
    p.UserData.derivedFrom = params.k_myCAF_to_iCAF.derivedFrom;

% Proliferation rates
p = addparameter(model,'k_myCAF_prolif',params.k_myCAF_prolif.Value,'ValueUnits',params.k_myCAF_prolif.Units, 'Notes', 'myCAF proliferation rate');
p.UserData.Source = params.k_myCAF_prolif.Notes;
    p.UserData.derivedFrom = params.k_myCAF_prolif.derivedFrom;

p = addparameter(model,'k_iCAF_prolif',params.k_iCAF_prolif.Value,'ValueUnits',params.k_iCAF_prolif.Units, 'Notes', 'iCAF proliferation rate');
p.UserData.Source = params.k_iCAF_prolif.Notes;
    p.UserData.derivedFrom = params.k_iCAF_prolif.derivedFrom;

p = addparameter(model,'k_apCAF_prolif',params.k_apCAF_prolif.Value,'ValueUnits',params.k_apCAF_prolif.Units, 'Notes', 'apCAF proliferation rate (lower than iCAF/myCAF)');
p.UserData.Source = params.k_apCAF_prolif.Notes;
    p.UserData.derivedFrom = params.k_apCAF_prolif.derivedFrom;

% Stromal carrying capacity (shared across all CAF subtypes)
p = addparameter(model,'f_stroma_max',params.f_stroma_max.Value,'ValueUnits',params.f_stroma_max.Units, 'Notes', 'Max CAF:cancer ratio — logistic carrying capacity for stromal cells');
p.UserData.Source = params.f_stroma_max.Notes;
    p.UserData.derivedFrom = params.f_stroma_max.derivedFrom;

% ECM parameters
k_ECM_qpsc_sec = addparameter(model,'k_ECM_qpsc_sec',params.k_ECM_qpsc_sec.Value,'ValueUnits',params.k_ECM_qpsc_sec.Units, 'Notes', 'ECM secretion rate by quiescent PSCs');
k_ECM_qpsc_sec.UserData.Source = params.k_ECM_qpsc_sec.Notes;
    k_ECM_qpsc_sec.UserData.derivedFrom = params.k_ECM_qpsc_sec.derivedFrom;

p = addparameter(model,'k_ECM_myCAF_sec',params.k_ECM_myCAF_sec.Value,'ValueUnits',params.k_ECM_myCAF_sec.Units, 'Notes', 'ECM secretion rate by myCAFs');
p.UserData.Source = params.k_ECM_myCAF_sec.Notes;
    p.UserData.derivedFrom = params.k_ECM_myCAF_sec.derivedFrom;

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

p = addparameter(model,'k_iCAF_death',params.k_iCAF_death.Value,'ValueUnits',params.k_iCAF_death.Units, 'Notes', 'Death rate of iCAFs');
p.UserData.Source = params.k_iCAF_death.Notes;
    p.UserData.derivedFrom = params.k_iCAF_death.derivedFrom;

p = addparameter(model,'k_myCAF_death',params.k_myCAF_death.Value,'ValueUnits',params.k_myCAF_death.Units, 'Notes', 'Death rate of myCAFs');
p.UserData.Source = params.k_myCAF_death.Notes;
    p.UserData.derivedFrom = params.k_myCAF_death.derivedFrom;

p = addparameter(model,'k_apCAF_death',params.k_apCAF_death.Value,'ValueUnits',params.k_apCAF_death.Units, 'Notes', 'Death rate of apCAFs');
p.UserData.Source = params.k_apCAF_death.Notes;
    p.UserData.derivedFrom = params.k_apCAF_death.derivedFrom;

% ECM effects on T cells - fraction-based parameterization (calibratable)
f_ECM_50_T_exh = addparameter(model,'f_ECM_50_T_exh',params.f_ECM_50_T_exh.Value,'ValueUnits',params.f_ECM_50_T_exh.Units, 'Notes', 'Desmoplasia severity (ECM/ECM_max) for 50% T cell exhaustion');
f_ECM_50_T_exh.UserData.Source = params.f_ECM_50_T_exh.Notes;
    f_ECM_50_T_exh.UserData.derivedFrom = {params.f_ECM_50_T_exh.Notes};

f_ECM_50_T_mot = addparameter(model,'f_ECM_50_T_mot',params.f_ECM_50_T_mot.Value,'ValueUnits',params.f_ECM_50_T_mot.Units, 'Notes', 'Desmoplasia severity (ECM/ECM_max) for 50% T cell motility inhibition');
f_ECM_50_T_mot.UserData.Source = params.f_ECM_50_T_mot.Notes;
    f_ECM_50_T_mot.UserData.derivedFrom = {params.f_ECM_50_T_mot.Notes};

f_ECM_50_APC_mig = addparameter(model,'f_ECM_50_APC_mig',params.f_ECM_50_APC_mig.Value,'ValueUnits',params.f_ECM_50_APC_mig.Units, 'Notes', 'Desmoplasia severity (ECM/ECM_max) for 50% APC migration inhibition');
f_ECM_50_APC_mig.UserData.Source = params.f_ECM_50_APC_mig.Notes;
    f_ECM_50_APC_mig.UserData.derivedFrom = {params.f_ECM_50_APC_mig.Notes};

% ECM_50 values computed from fractions
ECM_50_T_exh = addparameter(model,'ECM_50_T_exh',params.ECM_50_T_exh.Value,'ValueUnits',params.ECM_50_T_exh.Units,'ConstantValue',false, 'Notes', 'EC50 for ECM exhaustion (derived: f_ECM_50_T_exh * ECM_max)');
ECM_50_T_exh.UserData.Source = params.ECM_50_T_exh.Notes;
    ECM_50_T_exh.UserData.derivedFrom = params.ECM_50_T_exh.derivedFrom;

ECM_50_T_mot = addparameter(model,'ECM_50_T_mot',params.ECM_50_T_mot.Value,'ValueUnits',params.ECM_50_T_mot.Units,'ConstantValue',false, 'Notes', 'EC50 for ECM motility (derived: f_ECM_50_T_mot * ECM_max)');
ECM_50_T_mot.UserData.Source = params.ECM_50_T_mot.Notes;
    ECM_50_T_mot.UserData.derivedFrom = params.ECM_50_T_mot.derivedFrom;

ECM_50_APC_mig = addparameter(model,'ECM_50_APC_mig',params.ECM_50_APC_mig.Value,'ValueUnits',params.ECM_50_APC_mig.Units,'ConstantValue',false, 'Notes', 'EC50 for ECM APC migration inhibition (derived: f_ECM_50_APC_mig * ECM_max)');
ECM_50_APC_mig.UserData.Source = params.ECM_50_APC_mig.Notes;
    ECM_50_APC_mig.UserData.derivedFrom = params.ECM_50_APC_mig.derivedFrom;

% Rules to compute ECM_50 from fractions
addrule(model, 'ECM_50_T_exh = f_ECM_50_T_exh * ECM_max', 'repeatedAssignment');
addrule(model, 'ECM_50_T_mot = f_ECM_50_T_mot * ECM_max', 'repeatedAssignment');
addrule(model, 'ECM_50_APC_mig = f_ECM_50_APC_mig * ECM_max', 'repeatedAssignment');

% ECM_50 for carrying capacity (stromal constraint on cancer growth)
f_ECM_50_Kmax = addparameter(model,'f_ECM_50_Kmax',params.f_ECM_50_Kmax.Value,...
    'ValueUnits',params.f_ECM_50_Kmax.Units,...
    'Notes',params.f_ECM_50_Kmax.Notes);
f_ECM_50_Kmax.UserData.Source = params.f_ECM_50_Kmax.Notes;

ECM_50_Kmax = sbioselect(model,'Type','parameter','Name','ECM_50_Kmax');
if isempty(ECM_50_Kmax)
    ECM_50_Kmax = addparameter(model,'ECM_50_Kmax',params.ECM_50_Kmax.Value,...
        'ValueUnits',params.ECM_50_Kmax.Units,'ConstantValue',false);
end
set(ECM_50_Kmax, 'Notes', params.ECM_50_Kmax.Notes);
addrule(model, 'ECM_50_Kmax = f_ECM_50_Kmax * ECM_max', 'repeatedAssignment');

% Stromal support of carrying capacity
k_stroma_support = addparameter(model,'k_stroma_support',params.k_stroma_support.Value,...
    'ValueUnits',params.k_stroma_support.Units,'ConstantValue',true,...
    'Notes',params.k_stroma_support.Notes);
k_stroma_support.UserData.Source = params.k_stroma_support.Notes;
k_stroma_support.UserData.derivedFrom = params.k_stroma_support.derivedFrom;

% Restructure C_max: vasculature + stromal support, minus ECM barrier
% CAFs provide nutrients/growth factors that partially compensate for poor vasculature
% ECM barrier is capped — stroma depletion worsens PDAC (Rhim 2014, Ozdemir 2014)
cmaxRuleTxt = 'C_max = (V_T.K + k_stroma_support * aPSC_total) * (1 - ECM_level/(ECM_level + ECM_50_Kmax))';
R = sbioselect(model,'Type','rule');
didReplaceCmax = false;
for k = 1:numel(R)
    if contains(strrep(R(k).Rule,' ',''), 'C_max=')
        set(R(k),'Rule', cmaxRuleTxt);
        set(R(k),'Notes','PDAC carrying capacity: vasculature + stromal support - ECM barrier');
        didReplaceCmax = true;
    end
end
if ~didReplaceCmax
    newRule = addrule(model, cmaxRuleTxt, 'repeatedAssignment');
    set(newRule,'Notes','PDAC carrying capacity: vasculature + stromal support - ECM barrier');
end

% Cell volumes
vol_qPSCcell = addparameter(model,'vol_qPSCcell',params.vol_qPSCcell.Value,'ValueUnits',params.vol_qPSCcell.Units, 'Notes', 'Volume of quiescent PSC');
vol_qPSCcell.UserData.Source = params.vol_qPSCcell.Notes;
    vol_qPSCcell.UserData.derivedFrom = params.vol_qPSCcell.derivedFrom;

p = addparameter(model,'vol_iCAFcell',params.vol_iCAFcell.Value,'ValueUnits',params.vol_iCAFcell.Units, 'Notes', 'Volume of iCAF');
p.UserData.Source = params.vol_iCAFcell.Notes;
    p.UserData.derivedFrom = params.vol_iCAFcell.derivedFrom;

p = addparameter(model,'vol_myCAFcell',params.vol_myCAFcell.Value,'ValueUnits',params.vol_myCAFcell.Units, 'Notes', 'Volume of myCAF');
p.UserData.Source = params.vol_myCAFcell.Notes;
    p.UserData.derivedFrom = params.vol_myCAFcell.derivedFrom;

p = addparameter(model,'vol_apCAFcell',params.vol_apCAFcell.Value,'ValueUnits',params.vol_apCAFcell.Units, 'Notes', 'Volume of apCAF');
p.UserData.Source = params.vol_apCAFcell.Notes;
    p.UserData.derivedFrom = params.vol_apCAFcell.derivedFrom;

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

PDGF_50_prolif = addparameter(model,'PDGF_50_prolif',params.PDGF_50_prolif.Value,'ValueUnits',params.PDGF_50_prolif.Units, 'Notes', 'EC50 for PDGF-driven CAF proliferation');
PDGF_50_prolif.UserData.Source = params.PDGF_50_prolif.Notes;
    PDGF_50_prolif.UserData.derivedFrom = params.PDGF_50_prolif.derivedFrom;

% CXCL12 parameters (iCAF-derived, Elyada 2019, Ogawa 2021)
p = addparameter(model,'k_CXCL12_sec_iCAF',params.k_CXCL12_sec_iCAF.Value,'ValueUnits',params.k_CXCL12_sec_iCAF.Units, 'Notes', 'CXCL12 secretion rate by iCAFs');
p.UserData.Source = params.k_CXCL12_sec_iCAF.Notes;
    p.UserData.derivedFrom = params.k_CXCL12_sec_iCAF.derivedFrom;

k_CXCL12_deg = addparameter(model,'k_CXCL12_deg',params.k_CXCL12_deg.Value,'ValueUnits',params.k_CXCL12_deg.Units, 'Notes', 'CXCL12 degradation rate');
k_CXCL12_deg.UserData.Source = params.k_CXCL12_deg.Notes;
    k_CXCL12_deg.UserData.derivedFrom = params.k_CXCL12_deg.derivedFrom;

CXCL12_50_Texcl = addparameter(model,'CXCL12_50_Texcl',params.CXCL12_50_Texcl.Value,'ValueUnits',params.CXCL12_50_Texcl.Units, 'Notes', 'EC50 for CXCL12-mediated T cell exclusion');
CXCL12_50_Texcl.UserData.Source = params.CXCL12_50_Texcl.Notes;
    CXCL12_50_Texcl.UserData.derivedFrom = params.CXCL12_50_Texcl.derivedFrom;

% IL-6 parameters (iCAF-derived)
p = addparameter(model,'k_IL6_sec_iCAF',params.k_IL6_sec_iCAF.Value,'ValueUnits',params.k_IL6_sec_iCAF.Units, 'Notes', 'IL-6 secretion rate by iCAFs');
p.UserData.Source = params.k_IL6_sec_iCAF.Notes;
    p.UserData.derivedFrom = params.k_IL6_sec_iCAF.derivedFrom;

k_IL6_deg = addparameter(model,'k_IL6_deg',params.k_IL6_deg.Value,'ValueUnits',params.k_IL6_deg.Units, 'Notes', 'IL-6 degradation rate');
k_IL6_deg.UserData.Source = params.k_IL6_deg.Notes;
    k_IL6_deg.UserData.derivedFrom = params.k_IL6_deg.derivedFrom;

IL6_50_MDSC = addparameter(model,'IL6_50_MDSC',params.IL6_50_MDSC.Value,'ValueUnits',params.IL6_50_MDSC.Units, 'Notes', 'EC50 for IL-6 enhancement of MDSC recruitment');
IL6_50_MDSC.UserData.Source = params.IL6_50_MDSC.Notes;
    IL6_50_MDSC.UserData.derivedFrom = params.IL6_50_MDSC.derivedFrom;

IL6_50_M2 = addparameter(model,'IL6_50_M2',params.IL6_50_M2.Value,'ValueUnits',params.IL6_50_M2.Units, 'Notes', 'EC50 for IL-6 promotion of M2 polarization');
IL6_50_M2.UserData.Source = params.IL6_50_M2.Notes;
    IL6_50_M2.UserData.derivedFrom = params.IL6_50_M2.derivedFrom;

% IL-6 autocrine feedback on iCAF phenotype (Biffi 2019)
p = addparameter(model,'IL6_50_iCAF',params.IL6_50_iCAF.Value,'ValueUnits',params.IL6_50_iCAF.Units, 'Notes', 'EC50 for IL-6 autocrine feedback promoting iCAF phenotype');
p.UserData.Source = params.IL6_50_iCAF.Notes;
    p.UserData.derivedFrom = params.IL6_50_iCAF.derivedFrom;

p = addparameter(model,'f_IL6_iCAF',params.f_IL6_iCAF.Value,'ValueUnits',params.f_IL6_iCAF.Units, 'Notes', 'Fold-enhancement of iCAF formation by IL-6 feedback');
p.UserData.Source = params.f_IL6_iCAF.Notes;
    p.UserData.derivedFrom = params.f_IL6_iCAF.derivedFrom;

H_IL6_iCAF = addparameter(model,'H_IL6_iCAF',0,'ValueUnits','dimensionless','ConstantValue',false, ...
    'Notes', 'Hill function for IL-6 autocrine feedback on iCAF phenotype (Biffi 2019)');

% Angiogenic factor contribution (myCAF-derived)
p = addparameter(model,'k_vas_myCAF_sec',params.k_vas_myCAF_sec.Value,'ValueUnits',params.k_vas_myCAF_sec.Units, 'Notes', 'Angiogenic factor secretion rate by myCAFs');
p.UserData.Source = params.k_vas_myCAF_sec.Notes;
    p.UserData.derivedFrom = params.k_vas_myCAF_sec.derivedFrom;

% apCAF-specific parameters
p = addparameter(model,'k_P1_up_apCAF',params.k_P1_up_apCAF.Value,'ValueUnits',params.k_P1_up_apCAF.Units, 'Notes', 'Antigen uptake rate by apCAFs');
p.UserData.Source = params.k_P1_up_apCAF.Notes;
    p.UserData.derivedFrom = params.k_P1_up_apCAF.derivedFrom;

p = addparameter(model,'k_apCAF_Treg',params.k_apCAF_Treg.Value,'ValueUnits',params.k_apCAF_Treg.Units, 'Notes', 'Max Th->Treg conversion rate via apCAF');
p.UserData.Source = params.k_apCAF_Treg.Notes;
    p.UserData.derivedFrom = params.k_apCAF_Treg.derivedFrom;

p = addparameter(model,'K_apCAF_Treg',params.K_apCAF_Treg.Value,'ValueUnits',params.K_apCAF_Treg.Units, 'Notes', 'Half-max apCAF count for Treg induction saturation');
p.UserData.Source = params.K_apCAF_Treg.Notes;
    p.UserData.derivedFrom = params.K_apCAF_Treg.derivedFrom;

p = addparameter(model,'P1_50_apCAF',params.P1_50_apCAF.Value,'ValueUnits',params.P1_50_apCAF.Units, 'Notes', 'EC50 for antigen-dependent Treg induction by apCAFs');
p.UserData.Source = params.P1_50_apCAF.Notes;
    p.UserData.derivedFrom = params.P1_50_apCAF.derivedFrom;

% Backward-compatible aPSC_total parameter (sum of all subtypes)
aPSC_total = addparameter(model,'aPSC_total',0,'ValueUnits','cell','ConstantValue',false, ...
    'Notes', 'Total activated PSC count (iCAF+myCAF+apCAF). Backward compatibility for test statistics.');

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

% TGF-β secretion by myCAFs (major source in PDAC)
try
    p = addparameter(model,'k_TGFb_sec_myCAF',params.k_TGFb_sec_myCAF.Value,'ValueUnits',params.k_TGFb_sec_myCAF.Units, 'Notes', 'TGF-β secretion rate by myCAFs');
    p.UserData.Source = params.k_TGFb_sec_myCAF.Notes;
    if isfield(params.k_TGFb_sec_myCAF, 'derivedFrom')
        p.UserData.derivedFrom = params.k_TGFb_sec_myCAF.derivedFrom;
    end
catch
    % Parameter may already exist
end

% TGF-β secretion reaction by myCAFs
reaction = addreaction(model,'null -> V_T.TGFb');
    set(reaction,'ReactionRate','k_TGFb_sec_myCAF*V_T.myCAF');
    set(reaction,'Notes','TGF-β secretion by myCAFs (major source in PDAC, creates positive feedback loop)');

%% Add Reactions - PSC Dynamics

% Encounter resident PSCs as tumor expands into pancreatic tissue
reaction = addreaction(model,'null -> V_T.qPSC');
    set(reaction,'ReactionRate','k_psc_encounter*V_T*((k_psc_const-(V_T.qPSC/V_T))/k_psc_const)');
    set(reaction,'Notes','Encounter resident PSCs as tumor expands into pancreas');

%% Activation: qPSC -> iCAF/myCAF/apCAF (TGFb-dependent lineage commitment)
% H_TGFb_act: high TGFb favors myCAF, (1-H_TGFb_act) favors iCAF
% H_PDGF: PDGF required for both myCAF and iCAF activation
% apCAF activation is constitutive (not dependent on TGFb/PDGF)

% qPSC -> myCAF (TGFb-driven, Biffi 2019)
reaction = addreaction(model,'V_T.qPSC -> V_T.myCAF');
    set(reaction,'ReactionRate','k_psc_activation_myCAF*V_T.qPSC*(V_T.TGFb/(TGFb_50 + V_T.TGFb))*(V_T.PDGF/(PDGF_50 + V_T.PDGF))');
    set(reaction,'Notes','PSC activation to myCAF (TGFb + PDGF driven, Biffi 2019)');

% qPSC -> iCAF (favored when TGFb low, enhanced by IL-6 autocrine feedback, Biffi 2019)
reaction = addreaction(model,'V_T.qPSC -> V_T.iCAF');
    set(reaction,'ReactionRate','k_psc_activation_iCAF*V_T.qPSC*(1 - V_T.TGFb/(TGFb_50 + V_T.TGFb))*(V_T.PDGF/(PDGF_50 + V_T.PDGF))*(1 + f_IL6_iCAF*H_IL6_iCAF)');
    set(reaction,'Notes','PSC activation to iCAF (low TGFb + PDGF + IL-6 feedback, Biffi 2019)');

% qPSC -> apCAF (constitutive low rate, Elyada 2019)
reaction = addreaction(model,'V_T.qPSC -> V_T.apCAF');
    set(reaction,'ReactionRate','k_psc_activation_apCAF*V_T.qPSC');
    set(reaction,'Notes','PSC activation to apCAF (constitutive low rate, Elyada 2019)');

%% Interconversion (iCAF <-> myCAF plasticity, Biffi 2019)

% iCAF -> myCAF (TGFb-driven)
reaction = addreaction(model,'V_T.iCAF -> V_T.myCAF');
    set(reaction,'ReactionRate','k_iCAF_to_myCAF*V_T.iCAF*(V_T.TGFb/(TGFb_50 + V_T.TGFb))');
    set(reaction,'Notes','iCAF->myCAF interconversion (TGFb-driven plasticity, Biffi 2019)');

% myCAF -> iCAF (favored when TGFb drops, enhanced by IL-6 autocrine feedback)
reaction = addreaction(model,'V_T.myCAF -> V_T.iCAF');
    set(reaction,'ReactionRate','k_myCAF_to_iCAF*V_T.myCAF*(1 - V_T.TGFb/(TGFb_50 + V_T.TGFb))*(1 + f_IL6_iCAF*H_IL6_iCAF)');
    set(reaction,'Notes','myCAF->iCAF interconversion (low TGFb + IL-6 feedback, Biffi 2019)');

%% Proliferation (PDGF-driven, logistic, shared carrying capacity)
% Shared stromal carrying capacity: K_stroma = f_stroma_max * C_total
% All CAF subtypes (aPSC_total = iCAF + myCAF + apCAF) compete for the same niche.
% Scales with cancer cell count — stroma exists because cancer cells recruit it.

% myCAF proliferation
reaction = addreaction(model,'null -> V_T.myCAF');
    set(reaction,'ReactionRate','k_myCAF_prolif*V_T.myCAF*(V_T.PDGF/(PDGF_50_prolif + V_T.PDGF))*(1 - aPSC_total/(f_stroma_max*C_total + cell))');
    set(reaction,'Notes','myCAF proliferation driven by PDGF, logistic carrying capacity (CAF:cancer ratio)');

% iCAF proliferation
reaction = addreaction(model,'null -> V_T.iCAF');
    set(reaction,'ReactionRate','k_iCAF_prolif*V_T.iCAF*(V_T.PDGF/(PDGF_50_prolif + V_T.PDGF))*(1 - aPSC_total/(f_stroma_max*C_total + cell))');
    set(reaction,'Notes','iCAF proliferation driven by PDGF, logistic carrying capacity (CAF:cancer ratio)');

% apCAF proliferation (lower rate than iCAF/myCAF, same PDGF-driven logistic pattern)
reaction = addreaction(model,'null -> V_T.apCAF');
    set(reaction,'ReactionRate','k_apCAF_prolif*V_T.apCAF*(V_T.PDGF/(PDGF_50_prolif + V_T.PDGF))*(1 - aPSC_total/(f_stroma_max*C_total + cell))');
    set(reaction,'Notes','apCAF proliferation driven by PDGF, logistic carrying capacity (lower rate, Elyada 2019)');

%% Death reactions

% qPSC death upon tumor eradication
reaction = addreaction(model,'V_T.qPSC -> null');
    set(reaction,'ReactionRate','k_cell_clear*V_T.qPSC*(Kc_rec/(C_total^2 + Kc_rec))');
    set(reaction,'Notes','qPSC clearance upon tumor eradication');

% iCAF death upon tumor eradication
reaction = addreaction(model,'V_T.iCAF -> null');
    set(reaction,'ReactionRate','k_cell_clear*V_T.iCAF*(Kc_rec/(C_total^2 + Kc_rec))');
    set(reaction,'Notes','iCAF clearance upon tumor eradication');

% myCAF death upon tumor eradication
reaction = addreaction(model,'V_T.myCAF -> null');
    set(reaction,'ReactionRate','k_cell_clear*V_T.myCAF*(Kc_rec/(C_total^2 + Kc_rec))');
    set(reaction,'Notes','myCAF clearance upon tumor eradication');

% apCAF death upon tumor eradication
reaction = addreaction(model,'V_T.apCAF -> null');
    set(reaction,'ReactionRate','k_cell_clear*V_T.apCAF*(Kc_rec/(C_total^2 + Kc_rec))');
    set(reaction,'Notes','apCAF clearance upon tumor eradication');

% Constitutive death of qPSC
reaction = addreaction(model,'V_T.qPSC -> null');
    set(reaction,'ReactionRate','k_qpsc_death*V_T.qPSC');
    set(reaction,'Notes','Constitutive death of quiescent PSCs');

% Constitutive death of iCAF
reaction = addreaction(model,'V_T.iCAF -> null');
    set(reaction,'ReactionRate','k_iCAF_death*V_T.iCAF');
    set(reaction,'Notes','Constitutive death of iCAFs');

% Constitutive death of myCAF
reaction = addreaction(model,'V_T.myCAF -> null');
    set(reaction,'ReactionRate','k_myCAF_death*V_T.myCAF');
    set(reaction,'Notes','Constitutive death of myCAFs');

% Constitutive death of apCAF
reaction = addreaction(model,'V_T.apCAF -> null');
    set(reaction,'ReactionRate','k_apCAF_death*V_T.apCAF');
    set(reaction,'Notes','Constitutive death of apCAFs');

%% ECM Dynamics

% ECM secretion by qPSC (basal + TGF-β enhanced)
reaction = addreaction(model,'null -> V_T.ECM');
    set(reaction,'ReactionRate','k_ECM_qpsc_sec*((ECM_max-ECM_level)/ECM_max)*V_T.qPSC*(0.1 + 0.9*V_T.TGFb/(TGFb_50 + V_T.TGFb))');
    set(reaction,'Notes','ECM secretion by qPSCs (10% basal + 90% TGF-β-dependent)');

% ECM secretion by myCAF (30% basal + 70% TGF-β enhanced)
% myCAFs are committed to the myofibroblastic program and produce ECM
% constitutively, with TGFb further enhancing production
reaction = addreaction(model,'null -> V_T.ECM');
    set(reaction,'ReactionRate','k_ECM_myCAF_sec*((ECM_max-ECM_level)/ECM_max)*V_T.myCAF*(0.3 + 0.7*V_T.TGFb/(TGFb_50 + V_T.TGFb))');
    set(reaction,'Notes','ECM secretion by myCAFs (30% basal + 70% TGF-β-dependent)');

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

%% CXCL12 Dynamics (T cell exclusion, iCAF-derived per Elyada 2019/Ogawa 2021)

% Cancer-derived CXCL12 parameter
k_CXCL12_sec_cancer = addparameter(model,'k_CXCL12_sec_cancer',params.k_CXCL12_sec_cancer.Value,'ValueUnits',params.k_CXCL12_sec_cancer.Units, 'Notes', 'CXCL12 secretion rate by tumor cells');
k_CXCL12_sec_cancer.UserData.Source = params.k_CXCL12_sec_cancer.Notes;
    k_CXCL12_sec_cancer.UserData.derivedFrom = params.k_CXCL12_sec_cancer.derivedFrom;

% CXCL12 secretion by iCAFs (reassigned from myCAF: scRNA-seq shows CXCL12 is iCAF marker)
reaction = addreaction(model,'null -> V_T.CXCL12');
    set(reaction,'ReactionRate','k_CXCL12_sec_iCAF*V_T.iCAF');
    set(reaction,'Notes','CXCL12 secretion by iCAFs (T cell exclusion, Elyada 2019, Ogawa 2021)');

% CXCL12 secretion by tumor cells
reaction = addreaction(model,'null -> V_T.CXCL12');
    set(reaction,'ReactionRate','k_CXCL12_sec_cancer*C_total');
    set(reaction,'Notes','CXCL12 secretion by PDAC tumor cells (Feig et al. 2013)');

% CXCL12 degradation
reaction = addreaction(model,'V_T.CXCL12 -> null');
    set(reaction,'ReactionRate','k_CXCL12_deg*V_T.CXCL12*V_T');
    set(reaction,'Notes','CXCL12 degradation in tumor');

%% IL-6 Dynamics (inflammatory/immunosuppressive, iCAF-derived)

% IL-6 secretion by iCAFs
reaction = addreaction(model,'null -> V_T.IL6');
    set(reaction,'ReactionRate','k_IL6_sec_iCAF*V_T.iCAF');
    set(reaction,'Notes','IL-6 secretion by iCAFs (drives MDSC recruitment and M2 polarization)');

% IL-6 degradation
reaction = addreaction(model,'V_T.IL6 -> null');
    set(reaction,'ReactionRate','k_IL6_deg*V_T.IL6*V_T');
    set(reaction,'Notes','IL-6 degradation in tumor');

%% CCL5 Secretion by iCAFs (moved from CCL5_Treg_module)
% CCL5 is inflammatory -> attributed to iCAFs

% CCL5 secretion parameter (iCAF-derived)
p = addparameter(model,'k_CCL5_sec_iCAF',params.k_CCL5_sec_iCAF.Value,'ValueUnits',params.k_CCL5_sec_iCAF.Units, 'Notes', 'CCL5 secretion rate by iCAFs');
p.UserData.Source = params.k_CCL5_sec_iCAF.Notes;
    p.UserData.derivedFrom = params.k_CCL5_sec_iCAF.derivedFrom;

% Note: CCL5 species is created by CCL5_Treg_module. This reaction is added
% after CCL5 species exists because fibroblast_module runs after CCL5_Treg_module
% in assembly. If CCL5 species doesn't exist yet, skip gracefully.
if ~isempty(sbioselect(model, 'Type', 'species', 'Name', 'CCL5'))
    reaction = addreaction(model,'null -> V_T.CCL5');
        set(reaction,'ReactionRate','k_CCL5_sec_iCAF*V_T.iCAF');
        set(reaction,'Notes','CCL5 secretion by iCAFs (inflammatory chemokine, Treg recruitment)');
end

%% apCAF Tolerogenic Antigen Presentation (Elyada 2019)

% Reaction A: Antigen sequestration by apCAFs
% apCAFs take up P1 but do NOT process it into productive T cell activation - it's a sink
% Competes with professional APC uptake (k_up * V_T.APC * V_T.P1 * V_T)
if ~isempty(sbioselect(model, 'Type', 'species', 'Name', 'P1'))
    reaction = addreaction(model,'V_T.P1 -> null');
        set(reaction,'ReactionRate','k_P1_up_apCAF*V_T.apCAF*V_T.P1*V_T');
        set(reaction,'Notes','Antigen sequestration by apCAFs (competes with professional APC uptake, Elyada 2019)');
end

% Reaction B: Tolerogenic Th -> Treg conversion by apCAFs
% ADDITIONAL to existing TGFb-dependent Th->Treg pathway in Th_module
% Creates distinct antigen-dependent, cell-contact-dependent tolerance circuit
% H_P1_apCAF rule for antigen-dependent Treg induction
if ~isempty(sbioselect(model, 'Type', 'species', 'Name', 'P1')) && ...
   ~isempty(sbioselect(model, 'Type', 'species', 'Name', 'Th'))
    H_P1_apCAF = addparameter(model,'H_P1_apCAF',0,'ValueUnits','dimensionless','ConstantValue',false, ...
        'Notes', 'Hill function for antigen-dependent apCAF Treg induction');
    addrule(model, 'H_P1_apCAF = V_T.P1/(V_T.P1 + P1_50_apCAF)', 'repeatedAssignment');

    reaction = addreaction(model,'V_T.Th -> V_T.Treg');
        set(reaction,'ReactionRate','k_apCAF_Treg*V_T.Th*(V_T.apCAF/(V_T.apCAF + K_apCAF_Treg))*H_P1_apCAF');
        set(reaction,'Notes','Tolerogenic Th->Treg conversion by apCAFs (antigen-dependent, Elyada 2019)');
end

%% Add rules for Hill functions used by immune modules

% CXCL12-mediated T cell exclusion (used by Teff_module)
try
    addrule(model,'H_CXCL12_Texcl = V_T.CXCL12/(CXCL12_50_Texcl + V_T.CXCL12)','repeatedAssignment');
catch
end

% IL-6-mediated MDSC recruitment (used by MDSC_module)
try
    addrule(model,'H_IL6_MDSC = V_T.IL6/(IL6_50_MDSC + V_T.IL6)','repeatedAssignment');
catch
end

% IL-6-mediated M2 polarization (used by macrophage_module)
try
    addrule(model,'H_IL6_M2 = V_T.IL6/(IL6_50_M2 + V_T.IL6)','repeatedAssignment');
catch
end

% IL-6 autocrine feedback on iCAF phenotype (Biffi 2019)
% IL-1a from tumor cells initiates NF-kB -> IL-6 -> JAK/STAT3 -> iCAF program
% IL-1 initiation is implicit (tumor cells always present); this captures the
% downstream autocrine loop where iCAF-derived IL-6 reinforces iCAF identity
addrule(model,'H_IL6_iCAF = V_T.IL6/(IL6_50_iCAF + V_T.IL6)','repeatedAssignment');

%% VEGF Contribution (myCAF-derived)

if ~isempty(sbioselect(model, 'Name', 'VEGF'))
    reaction = addreaction(model,'null -> V_T.VEGF');
        set(reaction,'ReactionRate','k_vas_myCAF_sec*V_T.myCAF');
        set(reaction,'Notes','Angiogenic factor secretion by myCAFs (complements M2 macrophage secretion)');
end

%% Rules

% ECM concentration level (mg/mL)
addrule(model,'ECM_level = V_T.ECM/V_T','repeatedAssignment');

% aPSC_total backward compatibility (sum of all CAF subtypes)
addrule(model,'aPSC_total = V_T.iCAF + V_T.myCAF + V_T.apCAF','repeatedAssignment');

% Update tumor Volume (includes PSC and ECM contributions)
model_rules = get(model,'Rules');
volume_rule = model_rules(1);
rule = get(volume_rule,'Rule');
set(volume_rule,'Rule',[rule '+V_T.qPSC*vol_qPSCcell/Ve_T+V_T.iCAF*vol_iCAFcell/Ve_T+V_T.myCAF*vol_myCAFcell/Ve_T+V_T.apCAF*vol_apCAFcell/Ve_T+V_T.ECM/ECM_density']);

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
