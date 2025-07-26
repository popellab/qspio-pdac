function params = load_project_parameters(config_file, options)
    % Load parameters according to a project configuration file
    %
    % Inputs:
    %   config_file: path to YAML configuration file
    %   options: struct with fields:
    %     - validate_params: true/false (default true)
    %     - verbose: true/false (default false)
    %
    % Outputs:
    %   params: struct with parameter names as fields and values
    %
    % Configuration file format:
    %   cancer_type: "PDAC"
    %   parameter_preferences:
    %     param1: "source_file.yaml"
    %     param2: "highest_confidence"
    %     default_selection: "default"
    %   parameter_overrides:
    %     param3: 0.6
    %   exclude_list:
    %     - "deprecated_param"
    
    if nargin < 2
        options = struct();
    end
    
    % Set defaults
    if ~isfield(options, 'validate_params')
        options.validate_params = true;
    end
    if ~isfield(options, 'verbose')
        options.verbose = false;
    end
    
    % Load configuration
    if options.verbose
        fprintf('Loading project configuration from: %s\n', config_file);
    end
    
    config = load_yaml_config(config_file);
    
    % Set defaults
    if ~isfield(config, 'cancer_type')
        config.cancer_type = 'base';
    end
    if ~isfield(config, 'parameter_preferences')
        config.parameter_preferences = struct();
    end
    if ~isfield(config, 'parameter_overrides')
        config.parameter_overrides = struct();
    end
    if ~isfield(config, 'exclude_list')
        config.exclude_list = {};
    end
    
    % Get default selection method
    default_selection = 'default';
    if isfield(config.parameter_preferences, 'default_selection')
        default_selection = config.parameter_preferences.default_selection;
    end
    
    % Discover all available parameters for this cancer type
    available_params = discover_parameters(config.cancer_type);
    
    % Filter out excluded parameters
    if ~isempty(config.exclude_list)
        if options.verbose
            fprintf('Excluding %d parameters: %s\n', length(config.exclude_list), ...
                    strjoin(config.exclude_list, ', '));
        end
        available_params = setdiff(available_params, config.exclude_list);
    end
    
    % Initialize output structure
    params = struct();
    
    % Process each parameter
    for i = 1:length(available_params)
        param_name = available_params{i};
        
        try
            % Check for parameter override first
            if isfield(config.parameter_overrides, param_name)
                params.(param_name) = config.parameter_overrides.(param_name);
                if options.verbose
                    fprintf('  %s: overridden to %g\n', param_name, params.(param_name));
                end
                continue;
            end
            
            % Determine selection preference for this parameter
            if isfield(config.parameter_preferences, param_name)
                preference = config.parameter_preferences.(param_name);
            else
                preference = default_selection;
            end
            
            % Load parameter using preference
            param_options = struct();
            param_options.source_preference = preference;
            param_options.fallback_to_base = true;
            
            [value, ~, source_info] = get_parameter_value(param_name, config.cancer_type, param_options);
            params.(param_name) = value;
            
            if options.verbose
                fprintf('  %s: %g (from %s)\n', param_name, value, source_info.selected_source);
            end
            
        catch ME
            if options.validate_params
                warning('Failed to load parameter %s: %s', param_name, ME.message);
            end
        end
    end
    
    if options.verbose
        fprintf('Loaded %d parameters for cancer type %s\n', length(fieldnames(params)), config.cancer_type);
    end
end

function param_names = discover_parameters(cancer_type)
    % Discover all available parameter names for a given cancer type
    
    param_names = {};
    
    % Check cancer-specific directory
    cancer_dir = fullfile('parameters', cancer_type);
    if exist(cancer_dir, 'dir')
        cancer_params = get_params_from_dir(cancer_dir);
        param_names = [param_names, cancer_params];
    end
    
    % Check base directory (if not already base)
    if ~strcmp(cancer_type, 'base')
        base_dir = fullfile('parameters', 'base');
        if exist(base_dir, 'dir')
            base_params = get_params_from_dir(base_dir);
            % Add base parameters that aren't already covered
            param_names = [param_names, setdiff(base_params, param_names)];
        end
    end
    
    param_names = sort(param_names);
end

function param_names = get_params_from_dir(param_dir)
    % Get parameter names from directory structure
    
    param_names = {};
    dir_contents = dir(param_dir);
    
    for i = 1:length(dir_contents)
        if dir_contents(i).isdir && ~strcmp(dir_contents(i).name, '.') && ~strcmp(dir_contents(i).name, '..')
            % Check if this directory contains YAML files
            param_subdir = fullfile(param_dir, dir_contents(i).name);
            yaml_files = dir(fullfile(param_subdir, '*.yaml'));
            
            if ~isempty(yaml_files)
                param_names{end+1} = dir_contents(i).name;
            end
        end
    end
end