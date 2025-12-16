% Initial Conditions Module
%
% Sets initial conditions from density-based priors, with optional
% equilibration simulation.
%
% Inputs: model    -- pre-initialized SimBiology model object
%         varargin -- 'Variant': variant object
%                  -- 'Debug': true/false for debug mode
%                  -- 'BurnInDays': equilibration time (default: 0)
%                     If 0, skips burn-in and uses density priors directly.
%
% Outputs: model   -- initialized SimBiology model
%          success -- true if initialization completed without errors
%          simData -- equilibration simulation data (empty if BurnInDays=0)
%
% Note: Uses set_baseline_populations() to convert density priors to
%       absolute cell counts based on initial_tumour_diameter.
%       With BurnInDays=0, baseline densities are preserved exactly.


function [model_out,success,simData] = initial_conditions(model_in, varargin)

% Optional Inputs
p = inputParser;
addParameter(p,'Variant','');
addParameter(p,'Debug','');
addParameter(p,'BurnInDays', 0);  % Default: no burn-in, use density priors directly
parse(p,varargin{:});
Variant = p.Results.Variant;
Debug = p.Results.Debug;
BurnInDays = p.Results.BurnInDays;
if (isempty(Debug))
    Debug = false;
end

model = copyobj(model_in);

% List of density-based IC parameters that need to be applied from variant
ic_params = {'C1_density_initial', 'CD8_density_initial', 'Treg_density_initial', ...
             'Th_density_initial', 'MDSC_density_initial', 'TAM_density_initial', ...
             'm1_m2_ratio_initial', 'aPSC_density_initial', 'qPSC_density_initial', ...
             'APC_density_initial', 'apc_maturation_ratio_initial', 'ECM_fraction_initial', ...
             'CCL2_conc_initial', 'TGFb_conc_initial', 'c_vas_conc_initial', ...
             'initial_tumour_diameter'};

if (~isempty(Variant))
    % Apply IC parameters from variant to model before equilibration
    % This is necessary because set_baseline_populations uses model parameter values
    % to set species InitialAmounts, which must happen before equilibration
    for i = 1:length(Variant.content)
        variantParam = Variant.content{i};
        param_name = variantParam{2};
        if ismember(param_name, ic_params)
            model_param = sbioselect(model, 'Type', 'parameter', 'Name', param_name);
            if ~isempty(model_param)
                model_param(1).Value = variantParam{4};
            end
        end
    end
end

% Set baseline populations from density priors
% This converts densities to absolute counts using tumor volume from initial_tumour_diameter
model = set_baseline_populations(model, 'Verbose', Debug);

% If BurnInDays is 0, skip equilibration and return immediately
% This preserves the exact baseline densities from priors
if BurnInDays == 0
    if Debug
        fprintf('BurnInDays=0: Skipping equilibration, using density priors directly.\n');
    end
    model_out = copyobj(model);
    delete(model);
    success = true;
    simData = [];
    return
end

% Get User-Defined Configuration Settings
config = getconfigset(model);
user_output_times = config.SolverOptions.OutputTimes;
user_abs_tol = get(config.SolverOptions,'AbsoluteTolerance');
user_rel_tol = get(config.SolverOptions,'RelativeTolerance');

% Configure for burn-in equilibration
set(config,'StopTime', BurnInDays);
set(config.SolverOptions,'OutputTimes',[]);
set(config.SolverOptions,'MaxStep', 0.5);  % Smaller step for stability

if Debug
    fprintf('Running %d-day burn-in equilibration...\n', BurnInDays);
end

% Run equilibration simulation
try
    if (~isempty(Variant))
        simData = sbiosimulate(model, Variant);
    else
        simData = sbiosimulate(model);
    end
    success = true;
catch ME
    if Debug
        fprintf('Equilibration failed: %s\n', ME.message);
    end
    model_out = copyobj(model);
    success = false;
    simData = [];
    return
end

% Extract final state from equilibration (end of burn-in period)
idx = size(simData.Data, 1);  % Last time point

% Reset User Defined Configuration Settings
set(config,'StopTime',user_output_times(end));
set(config.SolverOptions,'OutputTimes',user_output_times);

% Set New ICs for Species from end of equilibration
for i = 1:length(model.Species)
    % Boundary check
    if i > size(simData.Data, 2)
        continue;
    end

    try
        new_value = simData.Data(idx, i);
        % Only set if value is valid (not negative, Inf, or NaN)
        if isfinite(new_value) && new_value >= 0
            model.Species(i).InitialAmount = new_value;
        else
            model.Species(i).InitialAmount = 0;
        end
    catch
        model.Species(i).InitialAmount = 0;
    end
end

% Set New ICs for varying Parameters
for i = 1:length(model.Parameters)
    if ~(isempty(find(strcmp(simData.DataNames,model.Parameters(i).Name ))))
        k = find(strcmp(simData.DataNames, model.Parameters(i).Name));
        model.Parameters(i).Value = simData.Data(idx,k);
    end
end

% Set New ICs for size-changing Compartment
for i = 1:length(model.Compartments)
    if ~(isempty(find(strcmp(simData.DataNames,model.Compartments(i).Name ))))
        k = find(strcmp(simData.DataNames, model.Compartments(i).Name));
        model.Compartments(i).Capacity = simData.Data(idx,k);
    end
end

% Reset Initial Assignment Rules
for k = 1:length(model.Rules)
    if strcmp(model.Rules(k).RuleType,'initialAssignment')
        model.Rules(k).Active = false;
    end
end

if Debug
    % Report final tumor volume after equilibration
    V_T_idx = find(strcmp(simData.DataNames, 'V_T'));
    if ~isempty(V_T_idx)
        V_T_final = simData.Data(idx, V_T_idx);
        V_T_units = simData.DataInfo{V_T_idx}.Units;
        fprintf('Equilibration complete. Final V_T = %.3f %s\n', V_T_final, V_T_units);
    end
end

model_out = copyobj(model);
delete(model)

end
