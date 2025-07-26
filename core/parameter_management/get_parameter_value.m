function [value, metadata, source_info] = get_parameter_value(param_name, cancer_type, options)
    % Get parameter value with metadata from hierarchical structure
    %
    % Inputs:
    %   param_name: string, e.g., 'IL2_EC50'
    %   cancer_type: string, e.g., 'PDAC' or 'base'
    %   options: struct with fields:
    %     - source_preference: 'default', 'latest', 'highest_confidence', 'average'
    %     - fallback_to_base: true/false (default true)
    %
    % Outputs:
    %   value: numerical parameter value
    %   metadata: full parameter metadata structure
    %   source_info: information about source selection
    
    if nargin < 3
        options = struct();
    end
    
    % Set defaults
    if ~isfield(options, 'source_preference')
        options.source_preference = 'default';
    end
    if ~isfield(options, 'fallback_to_base')
        options.fallback_to_base = true;
    end
    
    % Try cancer-specific first, then fall back to base
    search_paths = {cancer_type};
    if options.fallback_to_base && ~strcmp(cancer_type, 'base')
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
                [value, metadata, source_info] = select_parameter_source(...
                    param_dir, yaml_files, options.source_preference);
                source_info.cancer_type_used = search_paths{i};
                source_info.param_name = param_name;
                return;
            end
        end
    end
    
    % If we get here, parameter not found
    error('Parameter %s not found for cancer type %s', param_name, cancer_type);
end

function [value, metadata, source_info] = select_parameter_source(param_dir, yaml_files, preference)
    % Select which source to use when multiple are available
    
    source_info = struct();
    source_info.available_sources = {yaml_files.name};
    source_info.selection_method = preference;
    
    switch preference
        case 'default'
            % Look for default.yaml first
            default_idx = find(strcmp({yaml_files.name}, 'default.yaml'));
            if ~isempty(default_idx)
                selected_file = yaml_files(default_idx(1)).name;
            else
                % If no default, use first alphabetically
                selected_file = yaml_files(1).name;
            end
            
        case 'latest'
            % Use most recent extraction_date
            latest_date = '';
            selected_file = yaml_files(1).name;
            
            for i = 1:length(yaml_files)
                meta = load_yaml_config(fullfile(param_dir, yaml_files(i).name));
                if isfield(meta, 'extraction_date')
                    if strcmp(latest_date, '') || datenum(meta.extraction_date) > datenum(latest_date)
                        latest_date = meta.extraction_date;
                        selected_file = yaml_files(i).name;
                    end
                end
            end
            
        case 'highest_confidence'
            % Use highest data_reliability and extraction_confidence
            confidence_scores = zeros(length(yaml_files), 1);
            
            for i = 1:length(yaml_files)
                meta = load_yaml_config(fullfile(param_dir, yaml_files(i).name));
                score = calculate_confidence_score(meta);
                confidence_scores(i) = score;
            end
            
            [~, max_idx] = max(confidence_scores);
            selected_file = yaml_files(max_idx).name;
            
        case 'average'
            % Average all available values (weighted by confidence)
            [value, metadata, source_info] = average_parameter_sources(param_dir, yaml_files);
            return;
            
        otherwise
            % Treat as specific filename
            file_idx = find(strcmp({yaml_files.name}, preference));
            if ~isempty(file_idx)
                selected_file = preference;
            else
                error('Specified source file %s not found', preference);
            end
    end
    
    % Load selected file
    metadata = load_yaml_config(fullfile(param_dir, selected_file));
    value = metadata.results.value;
    source_info.selected_source = selected_file;
    source_info.source_count = length(yaml_files);
end

function score = calculate_confidence_score(metadata)
    % Calculate confidence score from metadata
    score = 0;
    
    if isfield(metadata, 'data_reliability')
        switch upper(metadata.data_reliability)
            case 'HIGH'
                score = score + 3;
            case 'MEDIUM'
                score = score + 2;
            case 'LOW'
                score = score + 1;
        end
    end
    
    if isfield(metadata, 'extraction_confidence')
        switch upper(metadata.extraction_confidence)
            case 'HIGH'
                score = score + 3;
            case 'MEDIUM'
                score = score + 2;
            case 'LOW'
                score = score + 1;
        end
    end
    
    % Bonus for recent data
    if isfield(metadata, 'extraction_date')
        years_old = year(datetime('now')) - year(datetime(metadata.extraction_date));
        score = score + max(0, 2 - years_old/5);  % Decay over time
    end
end

function [value, metadata, source_info] = average_parameter_sources(param_dir, yaml_files)
    % Average parameter values across all sources, weighted by confidence
    
    values = [];
    weights = [];
    all_metadata = {};
    
    for i = 1:length(yaml_files)
        meta = load_yaml_config(fullfile(param_dir, yaml_files(i).name));
        if isfield(meta, 'results') && isfield(meta.results, 'value')
            values(end+1) = meta.results.value;
            weights(end+1) = calculate_confidence_score(meta);
            all_metadata{end+1} = meta;
        end
    end
    
    if isempty(values)
        error('No valid parameter values found in any source');
    end
    
    % Calculate weighted average
    weights = weights / sum(weights); % Normalize weights
    value = sum(values .* weights);
    
    % Create combined metadata
    metadata = all_metadata{1}; % Start with first source
    metadata.results.value = value;
    metadata.results.averaging_method = 'confidence_weighted';
    metadata.results.source_count = length(values);
    metadata.results.individual_values = values;
    metadata.results.weights = weights;
    
    % Update reliability based on agreement
    cv = std(values) / mean(values); % Coefficient of variation
    if cv < 0.1
        metadata.data_reliability = 'HIGH'; % Good agreement
    elseif cv < 0.3
        metadata.data_reliability = 'MEDIUM'; % Moderate agreement
    else
        metadata.data_reliability = 'LOW'; % Poor agreement
    end
    
    source_info = struct();
    source_info.selected_source = 'averaged';
    source_info.source_count = length(yaml_files);
    source_info.coefficient_of_variation = cv;
    source_info.available_sources = {yaml_files.name};
end