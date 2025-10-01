function export_model_definitions(model_script, temp_dir)
% Export model definitions for the metadata workflow
%
% Inputs:
%   model_script - path to the model script (without .m extension)
%   temp_dir - directory to save the exported CSV files
%
% Outputs:
%   Creates two CSV files:
%   - simbio_parameters.csv - parameter definitions table
%   - model_context.csv - parameter-reaction context table

    try
        % Load the model by running the model script
        fprintf('Loading model from: %s\n', model_script);

        % Check if param_file is set in base workspace, and use it
        if evalin('base', 'exist(''param_file'', ''var'')')
            param_file = evalin('base', 'param_file');
            fprintf('Using parameter file: %s.m\n', param_file);
        else
            fprintf('No param_file specified, using default (parameters_core)\n');
            param_file = 'parameters_core';
        end

        run(model_script);

        if ~exist('model', 'var')
            error('Model script did not create a variable named "model"');
        end

        % Export parameters
        fprintf('Exporting parameters...\n');
        parameters = sbioselect(model, 'Type', 'parameter');

        if isempty(parameters)
            warning('No parameters found in the model');
            parameterNames = {};
            parameterValues = {};
            parameterUnits = {};
            parameterNotes = {};
            parameterDerivedFrom = {};
        else
            % Get all repeated assignment rules to identify parameters to skip
            fprintf('Identifying parameters updated via repeatedAssignment rules...\n');
            repeatedAssignmentTargets = {};

            rules = sbioselect(model, 'Type', 'rule');
            if ~isempty(rules)
                for i = 1:length(rules)
                    if strcmp(rules(i).RuleType, 'repeatedAssignment')
                        % Extract target parameter name from the rule
                        ruleExpr = rules(i).Rule;
                        % Find the left side of the assignment (before '=')
                        equalPos = strfind(ruleExpr, '=');
                        if ~isempty(equalPos)
                            targetParam = strtrim(ruleExpr(1:equalPos(1)-1));
                            % Remove any compartment prefix (e.g., 'V_T.param' -> 'param')
                            dotPos = strfind(targetParam, '.');
                            if ~isempty(dotPos)
                                targetParam = targetParam(dotPos(end)+1:end);
                            end
                            repeatedAssignmentTargets{end+1} = targetParam;
                        end
                    end
                end
            end

            fprintf('Found %d parameters updated via repeatedAssignment: %s\n', ...
                length(repeatedAssignmentTargets), strjoin(repeatedAssignmentTargets, ', '));

            % Filter out parameters that are targets of repeated assignments
            parameterNames = {parameters.Name};
            parameterValues = {parameters.Value};
            parameterUnits = {parameters.Units};
            parameterNotes = {parameters.Notes};

            % Extract derivedFrom from UserData
            parameterDerivedFrom = strings(1, length(parameters));
            for i = 1:length(parameters)
                userData = parameters(i).UserData;
                if iscell(userData) && ~isempty(userData)
                    % Join cell array to comma-separated string
                    derivedStr = strjoin(userData, ',');
                    parameterDerivedFrom(i) = string(derivedStr);
                elseif ~isempty(userData)
                    % Convert to single string
                    if ischar(userData)
                        parameterDerivedFrom(i) = string(userData);
                    elseif isstring(userData)
                        % Join multiple strings if it's a string array
                        parameterDerivedFrom(i) = strjoin(userData, ',');
                    else
                        % Unknown type, convert to string
                        parameterDerivedFrom(i) = string(parameterNames{i});
                    end
                else
                    % Default to parameter name if UserData not set
                    parameterDerivedFrom(i) = string(parameterNames{i});
                end
            end

            % Create mask for parameters to keep (not in repeatedAssignmentTargets)
            keepMask = true(size(parameterNames));
            for i = 1:length(parameterNames)
                if ismember(parameterNames{i}, repeatedAssignmentTargets)
                    keepMask(i) = false;
                    fprintf('  Skipping parameter: %s (updated via repeatedAssignment)\n', parameterNames{i});
                end
            end

            % Apply filter
            parameterNames = parameterNames(keepMask);
            parameterValues = parameterValues(keepMask);
            parameterUnits = parameterUnits(keepMask);
            parameterNotes = parameterNotes(keepMask);
            parameterDerivedFrom = parameterDerivedFrom(keepMask);

            fprintf('Exported %d parameters (excluded %d repeatedAssignment targets)\n', ...
                length(parameterNames), sum(~keepMask));
        end

        T_params = table(parameterNames', parameterValues', parameterUnits', parameterNotes', parameterDerivedFrom', ...
            'VariableNames', {'Name', 'Value', 'Units', 'Notes', 'DerivedFrom'});

        param_file = fullfile(temp_dir, 'simbio_parameters.csv');
        writetable(T_params, param_file, 'QuoteStrings', true);
        fprintf('Parameters exported to: %s\n', param_file);

        % Export species
        fprintf('Exporting species...\n');
        species = sbioselect(model, 'Type', 'species');

        if isempty(species)
            warning('No species found in the model');
            speciesNames = {};
            speciesUnits = {};
            speciesNotes = {};
            speciesCompartments = {};
        else
            speciesNames = {species.Name};
            speciesUnits = {species.Units};
            speciesNotes = {species.Notes};
            % Get compartment names (Parent is the compartment object)
            speciesCompartments = cell(1, length(species));  % Row vector like the others
            for i = 1:length(species)
                if ~isempty(species(i).Parent)
                    speciesCompartments{i} = species(i).Parent.Name;
                else
                    speciesCompartments{i} = 'unknown';
                end
            end
        end

        % Create table (handle empty case)
        if isempty(speciesNames)
            T_species = table(cell(0,1), cell(0,1), cell(0,1), cell(0,1), ...
                'VariableNames', {'Name', 'Units', 'Notes', 'Compartment'});
        else
            T_species = table(speciesNames', speciesUnits', speciesNotes', speciesCompartments', ...
                'VariableNames', {'Name', 'Units', 'Notes', 'Compartment'});
        end

        species_file = fullfile(temp_dir, 'simbio_species.csv');
        writetable(T_species, species_file);
        fprintf('Species exported to: %s\n', species_file);

        % Export model context using parameterReactionTableExtended
        fprintf('Exporting model context...\n');
        T_context = parameterReactionTableExtended(model);

        context_file = fullfile(temp_dir, 'model_context.csv');
        writetable(T_context, context_file);
        fprintf('Model context exported to: %s\n', context_file);

        fprintf('Model export completed successfully\n');

    catch ME
        fprintf('Error in model export: %s\n', ME.message);
        fprintf('Stack trace:\n');
        for i = 1:length(ME.stack)
            fprintf('  %s (line %d)\n', ME.stack(i).name, ME.stack(i).line);
        end
        rethrow(ME);
    end
end