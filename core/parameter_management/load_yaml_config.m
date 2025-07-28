function config = load_yaml_config(filepath)
    % Load YAML configuration file and parse into MATLAB structure
    %
    % Input:
    %   filepath: string, path to YAML file
    %
    % Output:
    %   config: struct, parsed YAML content
    
    if ~exist(filepath, 'file')
        error('YAML file not found: %s', filepath);
    end
    
    try
        % Read file content
        fid = fopen(filepath, 'r');
        if fid == -1
            error('Cannot open file: %s', filepath);
        end
        
        file_content = fread(fid, '*char')';
        fclose(fid);
        
        % Parse YAML using simple parser (for basic YAML structure)
        config = parse_yaml_content(file_content);
        
    catch ME
        error('Error loading YAML file %s: %s', filepath, ME.message);
    end
end

function config = parse_yaml_content(content)
    % Simple YAML parser for parameter files
    % Handles the specific structure of our parameter YAML files
    
    config = struct();
    lines = strsplit(content, '\n');
    
    current_section = '';
    current_subsection = '';
    i = 1;
    
    while i <= length(lines)
        line = strtrim(lines{i});
        
        % Skip empty lines and comments
        if isempty(line) || (~isempty(line) && line(1) == '#')
            i = i + 1;
            continue;
        end
        
        % Handle top-level fields
        if ~isempty(line) && line(1) ~= ' ' && contains(line, ':')
            [key, value] = parse_yaml_line(line);
            
            % Check if this is a section header (no value or complex value)
            if isempty(value) || strcmp(value, 'NESTED')
                current_section = key;
                if strcmp(key, 'results') || strcmp(key, 'sources')
                    config.(key) = struct();
                end
            else
                config.(key) = value;
            end
            
        % Handle nested fields (2 spaces)
        elseif length(line) >= 2 && strcmp(line(1:2), '  ') && (length(line) < 4 || ~strcmp(line(1:4), '    '))
            line = line(3:end); % Remove 2 spaces
            if contains(line, ':')
                [key, value] = parse_yaml_line(line);
                
                if isempty(value) || strcmp(value, 'NESTED')
                    current_subsection = key;
                    if ~isempty(current_section)
                        config.(current_section).(key) = struct();
                    end
                else
                    if ~isempty(current_section)
                        config.(current_section).(key) = value;
                    end
                end
            end
            
        % Handle double-nested fields (4 spaces)
        elseif length(line) >= 4 && strcmp(line(1:4), '    ')
            line = line(5:end); % Remove 4 spaces
            if contains(line, ':')
                [key, value] = parse_yaml_line(line);
                
                if ~isempty(current_section) && ~isempty(current_subsection)
                    config.(current_section).(current_subsection).(key) = value;
                end
            end
            
        % Handle list items (starting with -)
        elseif contains(line, '- ')
            if ~isempty(current_section)
                list_item = strtrim(line(3:end)); % Remove '- '
                if length(list_item) >= 2 && list_item(1) == '"' && list_item(end) == '"'
                    list_item = list_item(2:end-1); % Remove quotes
                end
                
                % Initialize list if doesn't exist
                if ~isfield(config.(current_section), 'list_items')
                    config.(current_section).list_items = {};
                end
                config.(current_section).list_items{end+1} = list_item;
            end
        end
        
        i = i + 1;
    end
end

function [key, value] = parse_yaml_line(line)
    % Parse a single YAML line into key-value pair
    
    colon_pos = find(line == ':', 1);
    if isempty(colon_pos)
        key = '';
        value = '';
        return;
    end
    
    key = strtrim(line(1:colon_pos-1));
    value_str = strtrim(line(colon_pos+1:end));
    
    % Handle empty values
    if isempty(value_str)
        value = 'NESTED';
        return;
    end
    
    % Handle quoted strings
    if length(value_str) >= 2 && value_str(1) == '"' && value_str(end) == '"'
        value = value_str(2:end-1);
        return;
    end
    
    % Handle numbers
    num_val = str2double(value_str);
    if ~isnan(num_val)
        value = num_val;
        return;
    end
    
    % Handle scientific notation
    if contains(value_str, 'e') || contains(value_str, 'E')
        num_val = str2double(value_str);
        if ~isnan(num_val)
            value = num_val;
            return;
        end
    end
    
    % Handle boolean values
    lower_val = lower(value_str);
    if strcmp(lower_val, 'true')
        value = true;
        return;
    elseif strcmp(lower_val, 'false')
        value = false;
        return;
    end
    
    % Handle arrays/lists (simple case)
    if length(value_str) >= 2 && value_str(1) == '[' && value_str(end) == ']'
        % Simple array parsing
        array_content = value_str(2:end-1);
        if contains(array_content, ',')
            items = strsplit(array_content, ',');
            value = cellfun(@strtrim, items, 'UniformOutput', false);
        else
            value = {strtrim(array_content)};
        end
        return;
    end
    
    % Default to string
    value = value_str;
end