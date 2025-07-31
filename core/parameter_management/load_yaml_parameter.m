function [value, metadata, source_info] = load_yaml_parameter(param_name, cancer_type, options)
    % Get parameter value with metadata from hierarchical structure
    %
    % Inputs:
    %   param_name: string, e.g., 'IL2_EC50'
    %   cancer_type: string, e.g., 'PDAC' or 'base'
    %   options: struct (optional, for compatibility)
    %
    % Outputs:
    %   value: numerical parameter value
    %   metadata: full parameter metadata structure
    %   source_info: information about source selection

    if nargin < 3
        options = struct();
    end

    % Try cancer-specific first, then fall back to base
    search_paths = {cancer_type};
    if ~strcmp(cancer_type, 'base')
        search_paths{end+1} = 'base';
    end

    value = [];
    metadata = [];
    source_info = struct();

    for i = 1:length(search_paths)
        param_dir = fullfile('parameters', search_paths{i}, param_name);

        if exist(param_dir, 'dir')
            % Get all YAML files in this parameter directory
            yaml_files = dir(fullfile(param_dir, '*.yaml'));

            if ~isempty(yaml_files)
                [value, metadata, source_info] = select_best_parameter_source(param_dir, yaml_files);
                source_info.cancer_type_used = search_paths{i};
                source_info.param_name = param_name;
                return;
            end
        end
    end

    % If we get here, parameter not found
    error('Parameter %s not found for cancer type %s', param_name, cancer_type);
end

function [value, metadata, source_info] = select_best_parameter_source(param_dir, yaml_files)
    % Select best parameter source using simplified priority system
    % Priority: 1. gpt_synthesis.yaml, 2. highest reliability, 3. first alphabetically

    source_info = struct();
    source_info.available_sources = {yaml_files.name};
    source_info.selection_method = 'simplified_priority';

    yaml_names = {yaml_files.name};
    
    % Priority 1: Look for gpt_synthesis.yaml
    gpt_idx = strcmpi(yaml_names, 'gpt_synthesis.yaml');
    if any(gpt_idx)
        selected_file = yaml_names{gpt_idx};
    else
        % Priority 2: Find highest reliability source
        selected_file = find_highest_reliability_source(param_dir, yaml_files);
        if isempty(selected_file)
            % Priority 3: Use first alphabetically
            sorted_names = sort(yaml_names);
            selected_file = sorted_names{1};
        end
    end

    % Load selected file
    metadata = load_parameter_yaml(fullfile(param_dir, selected_file));
    value = metadata.results.value;
    source_info.selected_source = selected_file;
    source_info.source_count = length(yaml_files);
end

function selected_file = find_highest_reliability_source(param_dir, yaml_files)
    % Find source with highest reliability rating
    % Reliability order: HIGH > MEDIUM > LOW > unknown

    selected_file = '';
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
                        selected_file = yaml_files(i).name;
                    end
                end
            end
        catch
            % Skip files that can't be loaded
            continue;
        end
    end
end
