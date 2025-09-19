function model = gvax_module(model, params)
% GVAX module with additive reactions for APC recruitment and maturation
% - Basic PK: GVAX_cells (dosed cells) with decay
% - Additive reactions: GVAX enhances APC recruitment and maturation directly
%
% Dosing is handled through schedule_dosing('GVAX') which doses into V_T.GVAX_cells

%% ---- Add GVAX PK species and parameters ----
% Add GVAX_cells species in tumor compartment (target for dosing)
V_T = sbioselect(model, 'Name', 'V_T', 'Type', 'compartment');
if ~isempty(V_T)
    gvax_cells = sbioselect(model, 'Name', 'GVAX_cells', 'Type', 'species');
    if isempty(gvax_cells)
        gvax_cells = addspecies(V_T, 'GVAX_cells', 0, 'InitialAmountUnits', 'cell');
    end
    
    % Add GM-CSF species (produced by GVAX cells)
    gmcsf = sbioselect(model, 'Name', 'GMCSF', 'Type', 'species');
    if isempty(gmcsf)
        gmcsf = addspecies(V_T, 'GMCSF', 0, 'InitialAmountUnits', 'nanomolarity');
        set(gmcsf, 'Notes', 'GM-CSF concentration produced by GVAX cells');
    end
    
    % Add P1_GVAX species (tracks only GVAX-contributed antigen)
    p1_gvax = sbioselect(model, 'Name', 'P1_GVAX', 'Type', 'species');
    if isempty(p1_gvax)
        p1_gvax = addspecies(V_T, 'P1_GVAX', 0, 'InitialAmountUnits', 'nanomolarity');
        set(p1_gvax, 'Notes', 'P1 antigen contributed exclusively by GVAX cells');
    end
end

% Load parameters from params structure
k_GVAX = sbioselect(model,'Type','parameter','Name','k_GVAX_clearance');
if isempty(k_GVAX), k_GVAX = addparameter(model,'k_GVAX_clearance',params.k_GVAX_clearance.Value,'ValueUnits',params.k_GVAX_clearance.Units); end
set(k_GVAX, 'Notes', params.k_GVAX_clearance.Notes);

% GM-CSF production and degradation parameters
k_GMCSF_prod = sbioselect(model,'Type','parameter','Name','k_GMCSF_prod');
if isempty(k_GMCSF_prod), k_GMCSF_prod = addparameter(model,'k_GMCSF_prod',params.k_GMCSF_prod.Value,'ValueUnits',params.k_GMCSF_prod.Units); end
set(k_GMCSF_prod, 'Notes', params.k_GMCSF_prod.Notes);

k_GMCSF_deg = sbioselect(model,'Type','parameter','Name','k_GMCSF_deg');
if isempty(k_GMCSF_deg), k_GMCSF_deg = addparameter(model,'k_GMCSF_deg',params.k_GMCSF_deg.Value,'ValueUnits',params.k_GMCSF_deg.Units); end
set(k_GMCSF_deg, 'Notes', params.k_GMCSF_deg.Notes);

% GM-CSF effect parameters
k_GMCSF_recruit = sbioselect(model,'Type','parameter','Name','k_GMCSF_recruit');
if isempty(k_GMCSF_recruit), k_GMCSF_recruit = addparameter(model,'k_GMCSF_recruit',params.k_GMCSF_recruit.Value,'ValueUnits',params.k_GMCSF_recruit.Units); end
set(k_GMCSF_recruit, 'Notes', params.k_GMCSF_recruit.Notes);

EC50_GMCSF = sbioselect(model,'Type','parameter','Name','EC50_GMCSF');
if isempty(EC50_GMCSF), EC50_GMCSF = addparameter(model,'EC50_GMCSF',params.EC50_GMCSF.Value,'ValueUnits',params.EC50_GMCSF.Units); end
set(EC50_GMCSF, 'Notes', params.EC50_GMCSF.Notes);

k_GMCSF_mature = sbioselect(model,'Type','parameter','Name','k_GMCSF_mature');
if isempty(k_GMCSF_mature), k_GMCSF_mature = addparameter(model,'k_GMCSF_mature',params.k_GMCSF_mature.Value,'ValueUnits',params.k_GMCSF_mature.Units); end
set(k_GMCSF_mature, 'Notes', params.k_GMCSF_mature.Notes);

% GVAX antigen release parameters (reduced to background level)
k_GVAX_antigen = sbioselect(model,'Type','parameter','Name','k_GVAX_antigen');
if isempty(k_GVAX_antigen), k_GVAX_antigen = addparameter(model,'k_GVAX_antigen',params.k_GVAX_antigen.Value,'ValueUnits',params.k_GVAX_antigen.Units); end
set(k_GVAX_antigen, 'Notes', params.k_GVAX_antigen.Notes);

% --- 1) Add ONE new parameter (gain) ---
alpha_xpres = sbioselect(model,'Type','parameter','Name','alpha_xpres');
if isempty(alpha_xpres), alpha_xpres = addparameter(model,'alpha_xpres',params.alpha_xpres.Value,'ValueUnits',params.alpha_xpres.Units); end
set(alpha_xpres, 'Notes', params.alpha_xpres.Notes);

% --- 2) Make a dimensionless multiplier H_xpres (no new species/reactions) ---
if isempty(sbioselect(model,'Type','parameter','Name','H_xpres'))
    addparameter(model,'H_xpres',0,'ValueUnits','dimensionless','ConstantValue',false);
end
addrule(model,'H_xpres = 1 + alpha_xpres * H_GMCSF','repeatedAssignment');

%% ---- Add GVAX clearance reaction ----
% Add GVAX clearance reaction: GVAX_cells -> null
clearanceRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'GVAX_clearance');
if isempty(clearanceRxn)
    clearanceRxn = addreaction(model, 'V_T.GVAX_cells -> null');
    set(clearanceRxn, 'Name', 'GVAX_clearance');
    set(clearanceRxn, 'ReactionRate', 'k_GVAX_clearance * GVAX_cells');
end

%% ---- Add GM-CSF production and degradation reactions ----
% GM-CSF production by GVAX cells
gmcsfProdRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'GMCSF_production');
if isempty(gmcsfProdRxn)
    gmcsfProdRxn = addreaction(model, 'null -> V_T.GMCSF');
    set(gmcsfProdRxn, 'Name', 'GMCSF_production');
    set(gmcsfProdRxn, 'ReactionRate', 'k_GMCSF_prod * GVAX_cells');
    set(gmcsfProdRxn, 'Notes', 'GM-CSF production by GVAX vaccine cells');
end

% GM-CSF degradation
gmcsfDegRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'GMCSF_degradation');
if isempty(gmcsfDegRxn)
    gmcsfDegRxn = addreaction(model, 'V_T.GMCSF -> null');
    set(gmcsfDegRxn, 'Name', 'GMCSF_degradation');
    set(gmcsfDegRxn, 'ReactionRate', 'k_GMCSF_deg * GMCSF');
    set(gmcsfDegRxn, 'Notes', 'GM-CSF degradation/clearance');
end

%% ---- Add Hill function parameters for GM-CSF effects ----
% Hill functions (normalized to [0,1])
H_GMCSF = sbioselect(model,'Type','parameter','Name','H_GMCSF');
if isempty(H_GMCSF), H_GMCSF = addparameter(model,'H_GMCSF',0,'ValueUnits','dimensionless','ConstantValue',false); end

%% ---- Add Hill function rules (simple Michaelis-Menten, n=1) ----
gmcsfRuleTxt = 'H_GMCSF = GMCSF / (EC50_GMCSF + GMCSF)';

% Replace existing rules if present, else add
R = sbioselect(model,'Type','rule');
didReplaceGMCSF = false;
for k = 1:numel(R)
    if contains(strrep(R(k).Rule,' ',''), 'H_GMCSF=')
        set(R(k),'Rule',gmcsfRuleTxt); didReplaceGMCSF = true;
    end
end
if ~didReplaceGMCSF
    addrule(model, gmcsfRuleTxt, 'repeatedAssignment');
end

%% ---- Add GM-CSF-mediated APC reactions ----
% GM-CSF-induced APC recruitment
recruitRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'GMCSF_APC_recruitment');
if isempty(recruitRxn)
    recruitRxn = addreaction(model, 'null -> V_T.APC');
    set(recruitRxn, 'Name', 'GMCSF_APC_recruitment');
    set(recruitRxn, 'ReactionRate', 'k_GMCSF_recruit * H_GMCSF * V_T');
    set(recruitRxn, 'Notes', 'GM-CSF-induced APC recruitment to tumor');
end

% GM-CSF-enhanced APC maturation
matureRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'GMCSF_APC_maturation');
if isempty(matureRxn)
    matureRxn = addreaction(model, 'V_T.APC -> V_T.mAPC');
    set(matureRxn, 'Name', 'GMCSF_APC_maturation');
    
    % Check if macrophage module loaded (IL-12/IL-10 present)
    if ~isempty(sbioselect(model, 'Name', 'IL12', 'Type', 'species'))
        set(matureRxn, 'ReactionRate', 'k_GMCSF_mature * H_GMCSF * V_T.APC * H_IL12 * (1-H_IL10)');
    else
        set(matureRxn, 'ReactionRate', 'k_GMCSF_mature * H_GMCSF * V_T.APC');
    end
    set(matureRxn, 'Notes', 'GM-CSF-enhanced APC maturation in tumor');
end


% GVAX-induced direct antigen release to P1_GVAX (pure GVAX signal)
gvaxAntigenRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'GVAX_P1_release');
if isempty(gvaxAntigenRxn)
    gvaxAntigenRxn = addreaction(model, 'null -> V_T.P1_GVAX');
    set(gvaxAntigenRxn, 'Name', 'GVAX_P1_release');
    set(gvaxAntigenRxn, 'ReactionRate', 'k_GVAX_antigen * GVAX_cells');
    set(gvaxAntigenRxn, 'Notes', 'Direct P1 antigen release from GVAX vaccine cells');
end

% P1_GVAX degradation (matches P1 degradation kinetics)
gvaxAntigenDegRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'GVAX_P1_degradation');
if isempty(gvaxAntigenDegRxn)
    gvaxAntigenDegRxn = addreaction(model, 'V_T.P1_GVAX -> null');
    set(gvaxAntigenDegRxn, 'Name', 'GVAX_P1_degradation');
    set(gvaxAntigenDegRxn, 'ReactionRate', 'k_xP1_deg * P1_GVAX * V_T');
    set(gvaxAntigenDegRxn, 'Notes', 'P1_GVAX degradation (same kinetics as P1)');
end

% P1_GVAX uptake by APCs (matches P1 uptake kinetics)
gvaxAntigenUptakeRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'GVAX_P1_uptake');
if isempty(gvaxAntigenUptakeRxn)
    gvaxAntigenUptakeRxn = addreaction(model, 'V_T.P1_GVAX -> null');
    set(gvaxAntigenUptakeRxn, 'Name', 'GVAX_P1_uptake');
    set(gvaxAntigenUptakeRxn, 'ReactionRate', 'k_P1_up * V_T.mAPC * P1_GVAX * V_T');
    set(gvaxAntigenUptakeRxn, 'Notes', 'P1_GVAX uptake by mature APCs (same kinetics as P1)');
end

% GVAX-induced direct antigen release to total P1 pool (background contribution)
antigenRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'GVAX_antigen_release');
if isempty(antigenRxn)
    % Check if P1 (tumor antigen) exists in the model (don't specify compartment)
    P1_species = sbioselect(model, 'Name', 'P1', 'Type', 'species');
    if ~isempty(P1_species)
        % Handle case where multiple P1 species exist - find the one in V_T
        for i = 1:length(P1_species)
            P1_compartment = P1_species(i).Parent.Name;
            if strcmp(P1_compartment, 'V_T')
                antigenRxn = addreaction(model, 'null -> V_T.P1');
                set(antigenRxn, 'Name', 'GVAX_antigen_release');
                set(antigenRxn, 'ReactionRate', 'k_GVAX_antigen * GVAX_cells');
                set(antigenRxn, 'Notes', 'Direct antigen release from GVAX vaccine cells');
                break; % Found V_T P1, stop searching
            end
        end
    end
end
end


