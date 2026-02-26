% Gemcitabine Module
%
% Models gemcitabine PK-PD for PDAC adjuvant chemotherapy.
%
% PK: 2-compartment linear model (Jiang 2008, PMID: 17961191)
% PD: Hill-function cancer cell killing with penetration limit
%     Low intrinsic efficacy reflecting PDAC chemoresistance
% Immune: MDSC-selective depletion (Suzuki 2005, PMID: 16166452;
%         Eriksson 2016, PMID: 27687804)
%
% No C2 resistance clone — PDAC gemcitabine resistance is primarily
% intrinsic (desmoplastic stroma barrier + metabolic).
%
% Inputs: model  -- SimBiology model object
%         params -- object containing the default parameters
%
% Outputs: model -- SimBiology model object with gemcitabine module

function model = gemcitabine_module(model, params)

%% PK Compartments (2-compartment linear)
comp_Vc = addcompartment(model, 'V_gem_c', params.Vc_gem.Value, ...
    'CapacityUnits', 'liter', 'ConstantCapacity', false);
set(comp_Vc, 'Notes', 'Central compartment for gemcitabine PK');

comp_Vp = addcompartment(model, 'V_gem_p', params.Vp_gem.Value, ...
    'CapacityUnits', 'liter', 'ConstantCapacity', false);
set(comp_Vp, 'Notes', 'Peripheral compartment for gemcitabine PK');

%% PK Parameters
p = addparameter(model, 'CL_gem', params.CL_gem.Value, ...
    'ValueUnits', params.CL_gem.Units, ...
    'Notes', 'Gemcitabine clearance from central compartment');
p.UserData.Source = params.CL_gem.Notes;
p.UserData.derivedFrom = params.CL_gem.derivedFrom;

p = addparameter(model, 'Q_gem', params.Q_gem.Value, ...
    'ValueUnits', params.Q_gem.Units, ...
    'Notes', 'Intercompartmental clearance for gemcitabine');
p.UserData.Source = params.Q_gem.Notes;
p.UserData.derivedFrom = params.Q_gem.derivedFrom;

%% PK Species
addspecies(comp_Vc, 'Gem', 0, 'InitialAmountUnits', 'microgram/liter', ...
    'Notes', 'Gemcitabine concentration in central compartment');
addspecies(comp_Vp, 'Gem', 0, 'InitialAmountUnits', 'microgram/liter', ...
    'Notes', 'Gemcitabine concentration in peripheral compartment');

%% PK Reactions (linear 2-compartment)
% Central elimination (first-order)
r = addreaction(model, 'V_gem_c.Gem -> null');
set(r, 'ReactionRate', 'CL_gem / V_gem_c * V_gem_c.Gem');
set(r, 'Notes', 'First-order elimination of gemcitabine from central compartment');

% Intercompartmental distribution
r = addreaction(model, 'V_gem_c.Gem <-> V_gem_p.Gem');
set(r, 'ReactionRate', 'Q_gem / V_gem_c * V_gem_c.Gem - Q_gem / V_gem_p * V_gem_p.Gem');
set(r, 'Notes', 'Intercompartmental distribution of gemcitabine');

%% PD Parameters
p = addparameter(model, 'r_gem', params.r_gem.Value, ...
    'ValueUnits', params.r_gem.Units, 'ConstantValue', false, ...
    'Notes', 'Tumor to plasma concentration ratio of gemcitabine');
p.UserData.Source = params.r_gem.Notes;
p.UserData.derivedFrom = params.r_gem.derivedFrom;

p = addparameter(model, 'k_C_gem', params.k_C_gem.Value, ...
    'ValueUnits', params.k_C_gem.Units, 'ConstantValue', false, ...
    'Notes', 'Cancer cell killing rate by gemcitabine');
p.UserData.Source = params.k_C_gem.Notes;
p.UserData.derivedFrom = params.k_C_gem.derivedFrom;

p = addparameter(model, 'IC50_gem', params.IC50_gem.Value, ...
    'ValueUnits', params.IC50_gem.Units, 'ConstantValue', false, ...
    'Notes', 'Half-maximal gemcitabine concentration for cancer cell killing');
p.UserData.Source = params.IC50_gem.Notes;
p.UserData.derivedFrom = params.IC50_gem.derivedFrom;

p = addparameter(model, 'MW_gem', params.MW_gem.Value, ...
    'ValueUnits', params.MW_gem.Units, ...
    'Notes', 'Molecular weight of gemcitabine');
p.UserData.Source = params.MW_gem.Notes;
p.UserData.derivedFrom = params.MW_gem.derivedFrom;

p = addparameter(model, 'Kc_gem', params.Kc_gem.Value, ...
    'ValueUnits', params.Kc_gem.Units, ...
    'Notes', 'Half-maximal cancer cell number for gemcitabine tumor penetration');
p.UserData.Source = params.Kc_gem.Notes;
p.UserData.derivedFrom = params.Kc_gem.derivedFrom;

%% Tumor drug concentration (same pattern as nabpaclitaxel)
addspecies(model.Compartment(3), 'Gem', 0, ...
    'InitialAmountUnits', 'nanomolarity', ...
    'Notes', 'Gemcitabine concentration in tumor');

addrule(model, 'V_T.Gem = r_gem * V_gem_c.Gem / MW_gem', 'repeatedAssignment');

%% Cancer cell killing (same Hill pattern as nabpaclitaxel)
reaction = addreaction(model, 'V_T.C1 -> V_T.C_x');
set(reaction, 'ReactionRate', ...
    'k_C_gem * V_T.C1 * (V_T.Gem / (V_T.Gem + IC50_gem)) * min(C_total, Kc_gem) / C_total');
set(reaction, 'Notes', 'Cancer cell death by gemcitabine');

%% MDSC Depletion (Suzuki 2005 PMID: 16166452, Eriksson 2016 PMID: 27687804)
p = addparameter(model, 'k_gem_MDSC', params.k_gem_MDSC.Value, ...
    'ValueUnits', params.k_gem_MDSC.Units, 'ConstantValue', false, ...
    'Notes', 'MDSC depletion rate by gemcitabine');
p.UserData.Source = params.k_gem_MDSC.Notes;
p.UserData.derivedFrom = params.k_gem_MDSC.derivedFrom;

p = addparameter(model, 'IC50_gem_MDSC', params.IC50_gem_MDSC.Value, ...
    'ValueUnits', params.IC50_gem_MDSC.Units, 'ConstantValue', false, ...
    'Notes', 'Half-maximal gemcitabine concentration for MDSC depletion');
p.UserData.Source = params.IC50_gem_MDSC.Notes;
p.UserData.derivedFrom = params.IC50_gem_MDSC.derivedFrom;

reaction = addreaction(model, 'V_T.MDSC -> null');
set(reaction, 'ReactionRate', ...
    'k_gem_MDSC * V_T.MDSC * (V_T.Gem / (V_T.Gem + IC50_gem_MDSC))');
set(reaction, 'Notes', 'MDSC depletion by gemcitabine (Suzuki 2005, Eriksson 2016)');

end
