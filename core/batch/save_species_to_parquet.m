function save_species_to_parquet(species_data, output_file, project_root)
%SAVE_SPECIES_TO_PARQUET Save extracted species data to Parquet format via Python
%
% This function converts MATLAB species data to JSON, then calls a Python
% script to write the data in Parquet format for efficient storage.
%
% Inputs:
%   species_data  - Struct from extract_all_species_arrays with fields:
%                   .n_sims, .n_species, .species_names, .time_arrays,
%                   .species_arrays, .status
%   output_file   - Path to output Parquet file
%   project_root  - Path to project root directory (for finding Python script)
%
% Example:
%   save_species_to_parquet(species_data, '/path/to/output.parquet', pwd);

fprintf('   Saving species data to Parquet: %s\n', output_file);

% Create temporary JSON file for data transfer
temp_json = tempname;
temp_json = [temp_json '.json'];

try
    % Convert MATLAB cell arrays to nested JSON structure
    json_data = struct();
    json_data.n_sims = species_data.n_sims;
    json_data.n_species = species_data.n_species;
    json_data.species_names = species_data.species_names;
    json_data.status = species_data.status;

    % Convert time arrays (cell array -> array of arrays)
    json_data.time_arrays = cell(species_data.n_sims, 1);
    for i = 1:species_data.n_sims
        if isempty(species_data.time_arrays{i})
            json_data.time_arrays{i} = [];
        else
            json_data.time_arrays{i} = species_data.time_arrays{i};
        end
    end

    % Convert species arrays (n_sims x n_species cell array -> nested arrays)
    json_data.species_arrays = cell(species_data.n_sims, 1);
    for i = 1:species_data.n_sims
        json_data.species_arrays{i} = cell(species_data.n_species, 1);
        for j = 1:species_data.n_species
            if isempty(species_data.species_arrays{i, j})
                json_data.species_arrays{i}{j} = [];
            else
                json_data.species_arrays{i}{j} = species_data.species_arrays{i, j};
            end
        end
    end

    % Write JSON file
    json_str = jsonencode(json_data);
    fid = fopen(temp_json, 'w');
    fprintf(fid, '%s', json_str);
    fclose(fid);

    % Call Python script to write Parquet
    python_script = fullfile(project_root, 'metadata', 'write_species_parquet.py');

    % Try to use HPC venv Python first, fall back to system Python
    home_dir = getenv('HOME');
    venv_python = fullfile(home_dir, 'qspio_venv', 'bin', 'python');

    if exist(venv_python, 'file')
        % Use venv Python (HPC)
        python_cmd = venv_python;
        fprintf('   Using HPC venv Python: %s\n', python_cmd);
    else
        % Fall back to system Python (local)
        python_cmd = 'python';
        fprintf('   Using system Python\n');
    end

    cmd = sprintf('"%s" "%s" "%s" "%s"', python_cmd, python_script, temp_json, output_file);
    [status, output] = system(cmd);

    if status ~= 0
        error('Python Parquet writer failed:\n%s', output);
    end

    fprintf('   Parquet file saved: %s\n', output_file);

catch ME
    fprintf('   ⚠️  Error saving Parquet: %s\n', ME.message);
    rethrow(ME);

finally
    % Clean up temporary JSON file
    if exist(temp_json, 'file')
        delete(temp_json);
    end
end

end
