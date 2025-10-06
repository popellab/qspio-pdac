function export_species_to_model_context(model_script, output_file)
% Export all model species to model_context.txt
%
% Inputs:
%   model_script - path to the model script (e.g., 'projects/pdac_2025/immune_oncology_model_PDAC')
%   output_file - path to model_context.txt file (e.g., 'metadata/model_context.txt')
%
% This function extracts all species from the SimBiology model, groups them by compartment,
% and appends a formatted species list to the model_context.txt file.

    try
        % Load the model by running the model script
        fprintf('Loading model from: %s\n', model_script);

        % Check if param_file is set in base workspace
        if evalin('base', 'exist(''param_file'', ''var'')')
            param_file = evalin('base', 'param_file');
            fprintf('Using parameter file: %s.m\n', param_file);
        else
            fprintf('No param_file specified, using default\n');
        end

        run(model_script);

        if ~exist('model', 'var')
            error('Model script did not create a variable named "model"');
        end

        % Get all compartments
        fprintf('Extracting compartments and species...\n');
        compartments = sbioselect(model, 'Type', 'compartment');

        % Build species listing by compartment
        species_text = sprintf('\n\n## Model Species\n\n');

        % Group species by compartment
        for i = 1:length(compartments)
            comp = compartments(i);
            comp_name = comp.Name;

            % Get all species in this compartment
            species_in_comp = sbioselect(model, 'Type', 'species', 'Where', 'Parent', '==', comp);

            if isempty(species_in_comp)
                continue;
            end

            % Add compartment header
            species_text = sprintf('%s### %s Compartment\n', species_text, comp_name);

            % Sort species alphabetically
            species_names = {species_in_comp.Name};
            [~, sort_idx] = sort(species_names);
            species_in_comp = species_in_comp(sort_idx);

            % Add each species
            for j = 1:length(species_in_comp)
                sp = species_in_comp(j);
                sp_name = sp.Name;
                sp_units = sp.Units;
                sp_notes = sp.Notes;

                % Format species entry
                if ~isempty(sp_notes)
                    species_text = sprintf('%s- `%s.%s`: %s (units: %s)\n', ...
                        species_text, comp_name, sp_name, sp_notes, sp_units);
                else
                    species_text = sprintf('%s- `%s.%s` (units: %s)\n', ...
                        species_text, comp_name, sp_name, sp_units);
                end
            end

            species_text = sprintf('%s\n', species_text);
        end

        % Read existing model_context.txt
        fprintf('Reading existing model context from: %s\n', output_file);
        if exist(output_file, 'file')
            fid = fopen(output_file, 'r');
            existing_content = fread(fid, '*char')';
            fclose(fid);

            % Check if species section already exists
            if contains(existing_content, '## Model Species')
                fprintf('Species section already exists in model_context.txt\n');
                fprintf('Replacing existing species section...\n');

                % Remove old species section (everything after ## Model Species)
                species_start = strfind(existing_content, '## Model Species');
                if ~isempty(species_start)
                    existing_content = existing_content(1:species_start(1)-1);
                    % Trim trailing whitespace
                    existing_content = strtrim(existing_content);
                end
            end
        else
            existing_content = '';
        end

        % Combine existing content with species listing
        full_content = [existing_content, species_text];

        % Write to file
        fprintf('Writing updated model context to: %s\n', output_file);
        fid = fopen(output_file, 'w');
        fprintf(fid, '%s', full_content);
        fclose(fid);

        fprintf('✓ Successfully updated model_context.txt with %d compartments\n', length(compartments));

    catch ME
        fprintf('Error exporting species: %s\n', ME.message);
        fprintf('Stack trace:\n');
        for i = 1:length(ME.stack)
            fprintf('  %s (line %d)\n', ME.stack(i).name, ME.stack(i).line);
        end
        rethrow(ME);
    end
end
