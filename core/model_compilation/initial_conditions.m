% Initial Conditions Module
%
% Generates initial conditions by running equilibration simulation
%
% Inputs: model    -- pre-initialized SimBiology model object
%         varargin -- 'Variant': variant object
%                  -- 'Debug': true/false for debug mode
%
% Outputs: model   -- initialized SimBiology model
%          success -- shows if it reached the initial tumor diameter
%          simData -- initial condition data
%
% Note: Use set_baseline_populations() before calling this function to
%       initialize resident cell populations for realistic equilibration


function [model_out,success,simData] = initial_conditions(model_in, varargin)

% Optional Inputs
p = inputParser;
addParameter(p,'Variant','');
addParameter(p,'Debug','');
parse(p,varargin{:});
Variant = p.Results.Variant;
Debug = p.Results.Debug;
if (isempty(Debug))
    Debug = false;
end

model = copyobj(model_in);

if (~isempty(Variant))
variantWithInitialTumourDiameter = false;
% Check if 'Variant Object' Contains Initial Tumour Diameter
    for i = 1:length(Variant.content)
        variantParam = Variant.content{i};
        if strcmp(variantParam(2),'initial_tumour_diameter')
            % Get Initial Tumour Diameter from 'variant'
            D_Ti = sbioselect(model,'Name','initial_tumour_diameter');
            tumour_diameter.Value = variantParam{4};
            tumour_diameter.Units = D_Ti.ValueUnits;
            tumour_diameter.Notes = D_Ti.Notes;

            variantWithInitialTumourDiameter = true;
        end
    end
    if ~variantWithInitialTumourDiameter
        % Get Initial Tumour Diameter from 'model'
        D_Ti = sbioselect(model,'Name','initial_tumour_diameter');
        tumour_diameter.Value = D_Ti.Value;
        tumour_diameter.Units = D_Ti.ValueUnits;
        tumour_diameter.Notes = D_Ti.Notes;
    end
else
% Get Initial Tumour Diameter from 'model'
D_Ti = sbioselect(model,'Name','initial_tumour_diameter');
% if (nargin == 2)
%     D_Ti = sbioselect(varargin{1},'Name','initial_tumour_diameter');
% end
tumour_diameter.Value = D_Ti.Value;
tumour_diameter.Units = D_Ti.ValueUnits;
tumour_diameter.Notes = D_Ti.Notes;
end
% Calculate Target Tumour Volume
tumour_volume = 4/3*pi*(tumour_diameter/2)^3;

% Get User-Defined Confiuration Settings
config = getconfigset(model);
user_output_times = config.SolverOptions.OutputTimes;
user_abs_tol = get(config.SolverOptions,'AbsoluteTolerance');
user_rel_tol = get(config.SolverOptions,'RelativeTolerance');

% Reset Output Times for IC Simulation (assumes time in days)
set(config,'StopTime',8000);
set(config.SolverOptions,'OutputTimes',[]);
set(config.SolverOptions,'MaxStep',1);

% Validate minimum tumor diameter (left truncation for priors)
params = model.Parameters;
min_diameter_param = sbioselect(params, 'Name', 'initial_tumour_diameter_min');
if ~isempty(min_diameter_param)
    min_diameter_cm = min_diameter_param.Value;
    if tumour_diameter.Value < min_diameter_cm
        warning('initial_tumour_diameter (%.3f cm) is below minimum threshold (%.3f cm). Equilibration may fail.', ...
            tumour_diameter.Value, min_diameter_cm);
    end
end

% IC Simulation
t_ic_start = tic;
if ((Debug)&&(~isempty(Variant)))
    simData = sbiosimulate(model, Variant);
elseif ((Debug)&&(isempty(Variant)))
    simData = sbiosimulate(model);
elseif ((~Debug)&&(isempty(Variant)))
    simData = sbiosimulate(model);
    %{
    try
        simData = sbiosimulate(model);
    catch
        disp('There was an error while finding the initial conditions');
        model_out = copyobj(model);
        success = false;
        simData = [];
        return
    end
    %}
elseif ((~Debug)&&(~isempty(Variant)))
    try
        simData = sbiosimulate(model, Variant);
    catch
        % disp('There was an error while finding the initial conditions');
        model_out = copyobj(model);
        success = false;
        simData = [];
        return
    end
end
t_ic_sim = toc(t_ic_start);

% Get Time to Reach Target Tumour Size
% Get Tumour Volume from Simulation
for i = 1:size(simData.Data,2)
    if (strcmp(simData.DataInfo{i}.Name,'V_T'))
        idx = i;
        break;
    end
end
V_T = simData.Data(:,idx);
V_T_units = simData.DataInfo{idx}.Units;
% Convert Units of Target Volume to Units in Simulation
zero.Value = 0; % define 'zero' parameter object with same units as simulation
zero.Units = V_T_units;
tumour_volume = zero + tumour_volume; % operator converts to units of first input
target_V_T = tumour_volume.Value; % tumour volume in same units as simulation
% Get Time of Target Tumour Size
idx = find((target_V_T-V_T)<0,1); % difference should cross zero at target time

% Re-Initialize Model with New ICs
t_mapping = 0; % Initialize in case IC fails
if isempty(idx) % tumour did not reach target size
    success = false;
else
    success = true;
    % Reset User Defined Configuration Settings
    set(config,'StopTime',user_output_times(end));
    set(config.SolverOptions,'OutputTimes',user_output_times);

    % Set New ICs for Species
    % Map by name AND compartment since species names are not unique across compartments
    t_mapping_start = tic;

    % SIMPLE INDEX-BASED MAPPING
    % Set model.Species(i) from simData column i
    % This assumes species are in the same order in both model and simData
    for i = 1:length(model.Species)
        % Boundary check
        if i > size(simData.Data, 2)
            continue; % Skip if simData doesn't have this many columns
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
    t_mapping = toc(t_mapping_start);

    % Set New ICs for varying Parameters
    for i = 1:length(model.Parameters)
        if ~(isempty(find(strcmp(simData.DataNames,model.Parameters(i).Name ))))
            k = find(strcmp(simData.DataNames, model.Parameters(i).Name));
            model.Parameters(i).Value =  simData.Data(idx,k);
        end
    end
    % Set New ICs for size-changing Compartment
    for i = 1:length(model.Compartments)
        if ~(isempty(find(strcmp(simData.DataNames,model.Compartments(i).Name ))))
            k = find(strcmp(simData.DataNames, model.Compartments(i).Name));
            model.Compartments(i).Capacity =  simData.Data(idx,k);
        end
    end
    % Reset Initial Assignment Rules
    for k = 1:length(model.Rules)
        if strcmp(model.Rules(k).RuleType,'initialAssignment')
            model.Rules(k).Active = false;
        end
    end
end

% Log timing
fprintf('         IC timing: simulation=%.2fs, mapping=%.2fs, total=%.2fs\n', ...
    t_ic_sim, t_mapping, t_ic_sim + t_mapping);

model_out = copyobj(model);
delete(model)

end
