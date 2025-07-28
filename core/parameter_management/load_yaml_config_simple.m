function config = load_yaml_config_simple(filepath)
    % Simple, robust YAML loader for parameter files
    % Designed specifically for our parameter YAML structure
    
    if ~exist(filepath, 'file')
        error('YAML file not found: %s', filepath);
    end
    
    config = struct();
    
    try
        % Read file
        fid = fopen(filepath, 'r');
        if fid == -1
            error('Cannot open file: %s', filepath);
        end
        
        current_section = '';
        
        % Read all content first
        file_content = fread(fid, '*char')';
        fclose(fid);
        
        lines = strsplit(file_content, '\n');
        
        % Process each line
        for i = 1:length(lines)
            original_line = lines{i};
            line = strtrim(original_line);
            
            % Skip empty lines and comments
            if isempty(line) || (~isempty(line) && line(1) == '#')
                continue;
            end
            
            % Find colon
            colon_idx = strfind(line, ':');
            if isempty(colon_idx)
                continue;
            end
            
            colon_idx = colon_idx(1);
            key = strtrim(line(1:colon_idx-1));
            value_str = strtrim(line(colon_idx+1:end));
            
            % Determine nesting level by counting leading spaces in original line
            leading_spaces = 0;
            for j = 1:length(original_line)
                if original_line(j) == ' '
                    leading_spaces = leading_spaces + 1;
                else
                    break;
                end
            end
            
            % Parse value
            value = parse_simple_value(value_str);
            
            % Store based on nesting level
            if leading_spaces == 0
                % Top level
                if isempty(value) || strcmp(value, 'NESTED')
                    current_section = key;
                    if strcmp(key, 'results') || strcmp(key, 'sources')
                        config.(key) = struct();
                    end
                else
                    config.(key) = value;
                end
            elseif leading_spaces == 2 && ~isempty(current_section)
                % Second level
                if ~isfield(config, current_section)
                    config.(current_section) = struct();
                end
                config.(current_section).(key) = value;
            end
        end
        
    catch ME
        error('Error loading YAML file %s: %s', filepath, ME.message);
    end
end

function value = parse_simple_value(value_str)
    % Simple value parser
    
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
    
    % Handle boolean
    if strcmp(lower(value_str), 'true')
        value = true;
        return;
    elseif strcmp(lower(value_str), 'false')
        value = false;
        return;
    end
    
    % Default to string
    value = value_str;
end