function params = load_parameters_hybrid(project_name)
% Load parameters using hybrid approach during YAML migration
%
% This function bridges the gap between the new YAML-based parameter system
% and the legacy MATLAB parameter structure during the transition period.
%
% Loading Priority:
% 1. YAML Base Parameters (parameters/base/)
% 2. YAML Cancer-specific Parameters (parameters/CANCER/) - overrides base
% 3. Legacy MATLAB Parameters (fallback for missing parameters)
%
% YAML File Selection Priority (within each parameter directory):
% 1. gpt_synthesis.yaml (preferred for consistency)
% 2. Highest reliability file (HIGH > MEDIUM > LOW) 
% 3. First file alphabetically (fallback)
%
% Input:
%   project_name - Project identifier (e.g., 'pdac_2025')
%
% Output:
%   params - Complete parameter structure for SimBiology model
%
% Example:
%   params = load_parameters_hybrid('pdac_2025');

if nargin < 1
    project_name = 'pdac_2025';
end

fprintf('Loading parameters using hybrid YAML+Legacy approach...\n');

% Initialize parameter structure
params = struct();
yaml_loaded_params = {};

% Get project root directory (assuming this function is in core/parameter_management/)
current_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(fileparts(current_dir));
yaml_base_dir = fullfile(project_root, 'parameters');

%% Phase 1: Load YAML Base Parameters
fprintf('Phase 1: Loading YAML base parameters...\n');
base_dir = fullfile(yaml_base_dir, 'base');
if exist(base_dir, 'dir')
    [params, base_loaded_params] = load_yaml_parameters_from_dir(params, base_dir, 'base');
    yaml_loaded_params = [yaml_loaded_params, base_loaded_params];
else
    warning('YAML base parameters directory not found: %s', base_dir);
end

%% Phase 2: Load YAML Cancer-specific Parameters (overrides base)
cancer_type = extract_cancer_type(project_name);
fprintf('Phase 2: Loading YAML %s-specific parameters...\n', cancer_type);
cancer_dir = fullfile(yaml_base_dir, cancer_type);
if exist(cancer_dir, 'dir')
    [params, cancer_loaded_params] = load_yaml_parameters_from_dir(params, cancer_dir, cancer_type);
    yaml_loaded_params = [yaml_loaded_params, cancer_loaded_params];
else
    warning('YAML %s parameters directory not found: %s', cancer_type, cancer_dir);
end

%% Phase 3: Load Legacy Parameters (fallback)
fprintf('Phase 3: Loading legacy MATLAB parameters for missing parameters...\n');
try
    % Get legacy parameters - check if project path is already in MATLAB path
    project_dir = fullfile(project_root, 'projects', project_name);
    if exist(project_dir, 'dir')
        % Check if project directory is already in path
        current_path = path;
        path_already_added = contains(current_path, project_dir);

        if ~path_already_added
            addpath(project_dir);
            legacy_params = parameters_PDAC();
            rmpath(project_dir);
        else
            % Path already exists, don't modify it
            legacy_params = parameters_PDAC();
        end
    else
        error('Project directory not found: %s', project_dir);
    end

    % Add legacy parameters that weren't loaded from YAML
    legacy_field_names = fieldnames(legacy_params);
    legacy_added_count = 0;

    for i = 1:length(legacy_field_names)
        param_name = legacy_field_names{i};

        % Check if already loaded from YAML (override detection)
        if ismember(param_name, yaml_loaded_params)
            % Show override with values comparison
            if isfield(params.(param_name), 'Value') && isfield(legacy_params.(param_name), 'Value')
                yaml_val = params.(param_name).Value;
                legacy_val = legacy_params.(param_name).Value;
                if isnumeric(yaml_val) && isnumeric(legacy_val)
                    fprintf('  YAML overrides legacy %s: %.6g → %.6g\n', param_name, legacy_val, yaml_val);
                else
                    fprintf('  YAML overrides legacy %s: %s → %s\n', param_name, mat2str(legacy_val), mat2str(yaml_val));
                end
            else
                fprintf('  YAML parameter overrides legacy: %s\n', param_name);
            end
            continue;
        end

        % Add legacy parameter (preserve all fields for calculated parameters)
        params.(param_name) = legacy_params.(param_name);
        legacy_added_count = legacy_added_count + 1;
    end

    fprintf('  Added %d legacy parameters\n', legacy_added_count);

catch ME
    warning('Failed to load legacy parameters: %s', ME.message);
end

%% Phase 4: Parameter Summary
% fprintf('Phase 4: Parameter loading summary...\n');

%% Phase 5: Process calculated parameters
fprintf('Phase 5: Processing calculated parameters...\n');
params = process_calculated_parameters(params);

%% Summary
yaml_count = length(yaml_loaded_params);
total_count = length(fieldnames(params));
fprintf('Parameter loading complete:\n');
fprintf('  YAML parameters: %d\n', yaml_count);
fprintf('  Total parameters: %d\n', total_count);
fprintf('  Legacy fallback: %d\n', total_count - yaml_count);

end

function params_out = process_calculated_parameters(params_in)
    % Process parameters with calculated values (from legacy system)
    % This handles parameters that have Factors and Equation fields
    
    params_out = params_in;
    names = fieldnames(params_in);
    
    % Calculate parameters that have empty Values but have Factors/Equation
    for i = 1:length(names)
        param_name = names{i};
        param = params_in.(param_name);
        
        % Check if this is a calculated parameter
        if isstruct(param) && isfield(param, 'Value') && isempty(param.Value) && ...
           isfield(param, 'Factors') && isfield(param, 'Equation')
            
            try
                % Get factor values
                n = length(param.Factors);
                p = [];
                for j = 1:n
                    factor_name = param.Factors{j};
                    if isfield(params_out, factor_name) && isfield(params_out.(factor_name), 'Value')
                        p(j) = params_out.(factor_name);
                    else
                        error('Factor %s not found for calculated parameter %s', factor_name, param_name);
                    end
                end
                
                % Evaluate equation
                calculated_value = eval(param.Equation);
                params_out.(param_name).Value = calculated_value;
                
                fprintf('  Calculated %s = %g\n', param_name, calculated_value);
                
            catch ME
                warning('Failed to calculate parameter %s: %s', param_name, ME.message);
            end
        end
    end
end

function cancer_type = extract_cancer_type(project_name)
    % Extract cancer type from project name (e.g., 'pdac_2025' -> 'PDAC')
    
    if contains(project_name, 'pdac')
        cancer_type = 'PDAC';
    elseif contains(project_name, 'tnbc')
        cancer_type = 'TNBC';
    elseif contains(project_name, 'nsclc')
        cancer_type = 'NSCLC';
    elseif contains(project_name, 'hcc')
        cancer_type = 'HCC';
    else
        % Default fallback - try uppercase first part
        parts = split(project_name, '_');
        cancer_type = upper(parts{1});
    end
end

%% Helper Functions

function [params, loaded_param_names] = load_yaml_parameters_from_dir(params, dir_path, source_type)
% Load YAML parameters from a directory structure

param_dirs = dir(dir_path);
param_dirs = param_dirs([param_dirs.isdir] & ~ismember({param_dirs.name}, {'.', '..'}));
loaded_count = 0;
loaded_param_names = {};

for i = 1:length(param_dirs)
    param_name = param_dirs(i).name;
    param_dir = fullfile(dir_path, param_name);

    % Find YAML files in parameter directory
    yaml_files = dir(fullfile(param_dir, '*.yaml'));
    if isempty(yaml_files)
        continue;
    end

    % Select YAML file based on priority order
    yaml_file = select_yaml_file_by_priority(param_dir, yaml_files);

    try
        yaml_data = load_parameter_yaml(yaml_file);

        % Validate basic YAML structure
        if ~isstruct(yaml_data)
            warning('Invalid YAML structure in %s', yaml_file);
            continue;
        end

        % Extract parameter information
        if isfield(yaml_data, 'parameter_name') && isfield(yaml_data, 'results')
            actual_param_name = yaml_data.parameter_name;

            % Ensure valid MATLAB field name
            actual_param_name = make_valid_field_name(actual_param_name);

            % Check if we have a valid value
            has_value = false;
            if isfield(yaml_data.results, 'value') && ~isempty(yaml_data.results.value)
                value = yaml_data.results.value;
                if isnumeric(value)
                    has_value = true;
                elseif ischar(value) && ~strcmp(value, 'not available')
                    has_value = true;
                end
            end

            if has_value

                % Create parameter structure
                if isnumeric(value)
                    param_value = value;
                else
                    % Try to convert string to number
                    param_value = str2double(value);
                    if isnan(param_value)
                        warning('Could not convert parameter value to number: %s = %s', ...
                                actual_param_name, value);
                        continue;
                    end
                end

                params.(actual_param_name).Value = param_value;

                if isfield(yaml_data, 'parameter_units')
                    params.(actual_param_name).Units = yaml_data.parameter_units;
                end

                if isfield(yaml_data, 'parameter_definition')
                    params.(actual_param_name).Notes = yaml_data.parameter_definition;
                elseif isfield(yaml_data.sources, 'citation')
                    params.(actual_param_name).Notes = yaml_data.sources.citation;
                else
                    params.(actual_param_name).Notes = sprintf('Loaded from YAML (%s)', source_type);
                end

                loaded_count = loaded_count + 1;
                loaded_param_names{end+1} = actual_param_name;

            else
                % fprintf('  Skipping %s: no valid value available\n', actual_param_name);
            end
        end

    catch ME
        warning('Failed to load YAML parameter %s: %s', param_name, ME.message);
    end
end

fprintf('  Loaded %d parameters from %s\n', loaded_count, source_type);
end


function valid_name = make_valid_field_name(name)
% Convert a string to a valid MATLAB field name

% Replace spaces and special characters with underscores
valid_name = regexprep(name, '[^a-zA-Z0-9_]', '_');

% Ensure it starts with a letter
if ~isempty(valid_name) && ~isletter(valid_name(1))
    valid_name = ['param_' valid_name];
end

% Truncate if too long (MATLAB limit is 63 characters)
if length(valid_name) > 63
    valid_name = valid_name(1:63);
end

% Handle empty case
if isempty(valid_name)
    valid_name = 'unknown_param';
end
end

function selected_file = select_yaml_file_by_priority(param_dir, yaml_files)
%SELECT_YAML_FILE_BY_PRIORITY Select YAML file based on simplified priority
%
% Priority order (highest to lowest):
% 1. gpt_synthesis.yaml (preferred for consistency)
% 2. Highest reliability file (HIGH > MEDIUM > LOW)
% 3. First file alphabetically (fallback)
%
% Inputs:
%   param_dir   - Directory containing parameter YAML files
%   yaml_files  - Directory listing of YAML files
%
% Output:
%   selected_file - Full path to selected YAML file

yaml_names = {yaml_files.name};

% 1. Check for gpt_synthesis.yaml first
gpt_idx = strcmpi(yaml_names, 'gpt_synthesis.yaml');
if any(gpt_idx)
    selected_file = fullfile(param_dir, 'gpt_synthesis.yaml');
    return;
end

% 2. Select by reliability if available
try
    best_file = select_by_reliability(param_dir, yaml_files);
    if ~isempty(best_file)
        selected_file = best_file;
        return;
    end
catch
    % If reliability selection fails, continue to alphabetical
end

% 3. Fallback: select first file alphabetically
sorted_names = sort(yaml_names);
selected_name = sorted_names{1};
selected_file = fullfile(param_dir, selected_name);

end

function best_file = select_by_reliability(param_dir, yaml_files)
%SELECT_BY_RELIABILITY Select YAML file with highest reliability rating
%
% Reliability order (highest to lowest): HIGH > MEDIUM > LOW > unknown

best_file = '';
reliability_scores = containers.Map({'HIGH', 'MEDIUM', 'LOW'}, {3, 2, 1});
best_score = 0;

for i = 1:length(yaml_files)
    yaml_file = fullfile(param_dir, yaml_files(i).name);
    
    try
        yaml_data = load_parameter_yaml(yaml_file);
        
        if isfield(yaml_data, 'data_reliability')
            reliability = upper(yaml_data.data_reliability);
            
            if isKey(reliability_scores, reliability)
                score = reliability_scores(reliability);
                
                if score > best_score
                    best_score = score;
                    best_file = yaml_file;
                end
            end
        end
    catch
        % Skip files that can't be loaded
        continue;
    end
end

end
