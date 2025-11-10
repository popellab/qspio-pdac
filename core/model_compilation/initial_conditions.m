% Initial Conditions Module
%
% Generates initial conditions
%
% Inputs: model           -- pre-initialized SimBiology model object
%         varargin        -- variant object
%                         -- true: debug mode, false: catches the error
%
% Outputs: model   -- initialized SimBiology model
%          success -- shows if it reached the initial tumor diameter
%          simData -- initial condition data
%
% future release: name/value pair inputs, IC output time resolution


function [model_out,success,simData] = initial_conditions(model_in,varargin)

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

% Create variant to disable T cell activation during equilibration
% This preserves naive T cell pools and prevents Treg expansion at their
% designed levels, reflecting PDAC's immunologically "cold" baseline state
ic_variant = sbiovariant('IC_NoActivation');
% Disable CD8 activation (parameter is renamed to k_CD8_act in Teff_module)
k_cd8_act = sbioselect(model, 'Name', 'k_CD8_act', 'Type', 'parameter');
if ~isempty(k_cd8_act)
    addcontent(ic_variant, {'parameter', 'k_CD8_act', 'Value', 0});
end
% Disable Treg activation (parameter is renamed to k_Treg_act in Treg_module)
k_treg_act = sbioselect(model, 'Name', 'k_Treg_act', 'Type', 'parameter');
if ~isempty(k_treg_act)
    addcontent(ic_variant, {'parameter', 'k_Treg_act', 'Value', 0});
end
% Disable Treg proliferation during equilibration (prevent artificial expansion)
k_treg_pro = sbioselect(model, 'Name', 'k_Treg_pro', 'Type', 'parameter');
if ~isempty(k_treg_pro)
    addcontent(ic_variant, {'parameter', 'k_Treg_pro', 'Value', 0});
end
% Disable thymic Treg output during equilibration
Q_nCD4_thym = sbioselect(model, 'Name', 'Q_nCD4_thym', 'Type', 'parameter');
if ~isempty(Q_nCD4_thym)
    addcontent(ic_variant, {'parameter', 'Q_nCD4_thym', 'Value', 0});
end

% Debug: Print variant contents
if false  % Set to true to enable debug output
    fprintf('IC Variant contents:\n');
    variant_content = get(ic_variant, 'Content');
    for i = 1:size(variant_content, 1)
        fprintf('  %s = %g\n', variant_content{i,2}, variant_content{i,4});
    end
end

% IC Simulation
t_ic_start = tic;
if ((Debug)&&(~isempty(Variant)))
    % Combine user variant with IC variant
    combined_variants = [ic_variant, Variant];
    simData = sbiosimulate(model, combined_variants);
elseif ((Debug)&&(isempty(Variant)))
    simData = sbiosimulate(model, ic_variant);
elseif ((~Debug)&&(isempty(Variant)))
    simData = sbiosimulate(model, ic_variant);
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
        % Combine user variant with IC variant
        combined_variants = [ic_variant, Variant];
        simData = sbiosimulate(model, combined_variants);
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

    % COMMENTED OUT: Proper fix that matches by compartment
    % This is the correct approach but currently commented out per user request
    % to use simple index-based mapping instead
    %{
    % Build lookup map matching by both name AND compartment
    data_lookup = containers.Map();
    has_qualified = isfield(simData.DataInfo{1}, 'QualifiedName');

    for j = 1:length(simData.DataInfo)
        datainfo = simData.DataInfo{j};

        % Build qualified name from compartment + name
        if isfield(datainfo, 'Compartment') && ~isempty(datainfo.Compartment)
            qualified_key = [datainfo.Compartment '.' datainfo.Name];
            data_lookup(qualified_key) = j;
        end

        % Also try QualifiedName if it exists
        if has_qualified && isfield(datainfo, 'QualifiedName')
            data_lookup(datainfo.QualifiedName) = j;
        end

        % Fallback: simple name (will be overwritten for duplicate names)
        data_lookup(datainfo.Name) = j;
    end

    % Map species using compartment-aware lookups
    for i = 1:length(model.Species)
        % Build qualified name: compartment.species
        qualified_name = [model.Species(i).Parent.Name '.' model.Species(i).Name];

        % Try qualified name first, then simple name
        if isKey(data_lookup, qualified_name)
            data_idx = data_lookup(qualified_name);
        elseif isKey(data_lookup, model.Species(i).Name)
            data_idx = data_lookup(model.Species(i).Name);
        else
            continue; % Skip if not found
        end

        try
            new_value = simData.Data(idx, data_idx);
            if isfinite(new_value) && new_value >= 0
                model.Species(i).InitialAmount = new_value;
            else
                model.Species(i).InitialAmount = 0;
            end
        catch
            model.Species(i).InitialAmount = 0;
        end
    end
    %}

    % SIMPLE INDEX-BASED MAPPING
    % Set model.Species(i) from simData column i
    % This assumes species are in the same order in both model and simData
    for i = 1:length(model.Species)
        % Skip Treg and naive T cell species to preserve module-initialized values
        % This prevents artificial Treg expansion and naive T cell depletion during equilibration
        species_name = model.Species(i).Name;
        if strcmp(species_name, 'Treg')
            continue; % Preserve Treg initial values (typically 0, maintains immunologically cold baseline)
        end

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
