% CCL2-Driven APC Recruitment Module
%
% Models CCL2 secretion by M1 macrophages and CCL2-dependent recruitment
% of dendritic cells (cDC1 and cDC2) to the tumor. Makes APC recruitment
% inflammation-dependent rather than purely homeostatic.
%
% No new species — reuses existing V_T.CCL2 from macrophage_module.
%
% Inputs: model  -- SimBiology model object with four compartments
%         params -- object containing model parameters
%
% Outputs: model -- SimBiology model object with CCL2-APC module
%
% Dependencies: macrophage_module (V_T.CCL2, Mac_M1 species must exist)
%               APC_module (cDC1, cDC2, f_cDC1, H_ECM_APC_mig must exist)
%
% Assembly order: after macrophage_module, before NK_module
%
% References:
%   Nagarsheth et al. (2017) Chemokines in the cancer microenvironment and
%   their relevance in cancer immunotherapy. Nat Rev Immunol. PMID: 28291677
%
%   Fridlender et al. (2011) Monocyte chemoattractant protein-1 blockade
%   inhibits lung cancer tumor growth. Cancer Res.
%
%   Ruffell et al. (2012) Macrophage IL-10 blocks CD8+ T cell-dependent
%   responses to chemotherapy. J Exp Med.

function model = CCL2_APC_module(model, params)

% Add Parameters
p = addparameter(model, 'CCL2_50_APC', params.CCL2_50_APC.Value, 'ValueUnits', params.CCL2_50_APC.Units);
set(p, 'Notes', 'Half-maximal CCL2 concentration for CCR2-mediated APC recruitment');
p.UserData.Source = params.CCL2_50_APC.Notes;
p.UserData.derivedFrom = params.CCL2_50_APC.derivedFrom;

p = addparameter(model, 'k_CCL2_Msec', params.k_CCL2_Msec.Value, 'ValueUnits', params.k_CCL2_Msec.Units);
set(p, 'Notes', 'CCL2 secretion rate by M1 macrophages');
p.UserData.Source = params.k_CCL2_Msec.Notes;
p.UserData.derivedFrom = params.k_CCL2_Msec.derivedFrom;

p = addparameter(model, 'k_APC_recruit_CCL2', params.k_APC_recruit_CCL2.Value, 'ValueUnits', params.k_APC_recruit_CCL2.Units);
set(p, 'Notes', 'CCL2-dependent APC recruitment rate to tumor (additive to baseline)');
p.UserData.Source = params.k_APC_recruit_CCL2.Notes;
p.UserData.derivedFrom = params.k_APC_recruit_CCL2.derivedFrom;

% Hill Function for CCL2-dependent APC recruitment
p = addparameter(model, 'H_CCL2_APC', 0, 'ValueUnits', 'dimensionless', 'ConstantValue', false);
set(p, 'Notes', 'Hill function for CCL2/CCR2-mediated APC recruitment');
addrule(model, 'H_CCL2_APC = V_T.CCL2/(CCL2_50_APC + V_T.CCL2)', 'repeatedAssignment');

% Reactions
% M1 macrophage CCL2 secretion (additive to cancer cell CCL2 in macrophage_module)
reaction = addreaction(model, 'null -> V_T.CCL2');
set(reaction, 'ReactionRate', 'k_CCL2_Msec*V_T.Mac_M1');
set(reaction, 'Notes', 'CCL2 secretion by M1 macrophages (innate amplification loop)');

% CCL2-dependent cDC1 recruitment (additive to baseline in APC_module)
reaction = addreaction(model, 'null -> V_T.cDC1');
set(reaction, 'ReactionRate', 'k_APC_recruit_CCL2*f_cDC1*V_T*H_CCL2_APC*(1-H_ECM_APC_mig)');
set(reaction, 'Notes', 'CCL2-dependent cDC1 recruitment (additive, ECM-impeded)');

% CCL2-dependent cDC2 recruitment (additive to baseline in APC_module)
reaction = addreaction(model, 'null -> V_T.cDC2');
set(reaction, 'ReactionRate', 'k_APC_recruit_CCL2*(1-f_cDC1)*V_T*H_CCL2_APC*(1-H_ECM_APC_mig)');
set(reaction, 'Notes', 'CCL2-dependent cDC2 recruitment (additive, ECM-impeded)');

warning('off', 'SimBiology:DimAnalysisNotDone_MatlabFcn_Dimensionless');

end
