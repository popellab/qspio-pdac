function batch_worker(project_name)
%BATCH_WORKER Execute PSA simulation for a chunk of patients (SLURM array job)
%
% This function runs on SLURM compute nodes to process a subset of patients.
% It regenerates parameters from seed and extracts its assigned chunk based on
% SLURM_ARRAY_TASK_ID.
%
% Inputs:
%   project_name   - Project name (e.g., 'pdac_2025') - optional, will detect if not provided
%
% The function expects to find:
%   - Model data in 'projects/{project_name}/batch_jobs/input/model_config.mat'
%   - PSA setup script in 'projects/{project_name}/batch_jobs/input/psa_params_setup.m'
%
% Outputs:
%   - Saves results to 'projects/{project_name}/batch_jobs/output/chunk_XXX_results.mat'

try
    fprintf('🚀 PSA Worker starting (SLURM array job)\n');
    fprintf('   Node: %s\n', getenv('SLURMD_NODENAME'));
    fprintf('   Job ID: %s\n', getenv('SLURM_JOB_ID'));
    fprintf('   Array Task ID: %s\n', getenv('SLURM_ARRAY_TASK_ID'));

    % Get array index
    array_idx = str2double(getenv('SLURM_ARRAY_TASK_ID'));
    if isnan(array_idx)
        error('Could not read SLURM_ARRAY_TASK_ID environment variable');
    end

    % Set up MATLAB environment
    startup; % Load project paths and settings

    % Handle optional project name parameter
    if nargin < 1 || isempty(project_name)
        project_name = get_current_project_name();
        fprintf('   Project name detected: %s\n', project_name);
    else
        fprintf('   Project name provided: %s\n', project_name);
    end
    
    % Determine file paths using absolute paths
    current_dir = pwd;
    base_dir = fullfile(current_dir, 'projects', project_name, 'batch_jobs');
    input_dir = fullfile(base_dir, 'input');
    output_dir = fullfile(base_dir, 'output');

    fprintf('   Working directory: %s\n', current_dir);
    fprintf('   Base directory: %s\n', base_dir);

    % Load PSA parameter setup script
    psa_setup_file = fullfile(input_dir, 'psa_params_setup.m');
    if ~exist(psa_setup_file, 'file')
        error('PSA setup file not found: %s', psa_setup_file);
    end
    run(psa_setup_file);  % Defines: seed, n_patients, jobs_per_chunk, param_csv_file (or params_in)

    fprintf('   PSA config: %d patients, seed=%d, chunk size=%d\n', ...
        n_patients, seed, jobs_per_chunk);

    % Load model data
    model_file = fullfile(input_dir, 'model_config.mat');
    if ~exist(model_file, 'file')
        error('Model data file not found: %s', model_file);
    end
    model_data = load(model_file);
    
    % Recreate model on remote worker instead of using serialized model
    fprintf('   Recreating model on remote worker...\n');
    
    % Run the model setup script
    eval(model_data.config.model_script);  % Creates 'model' variable

    % Use dose schedule from model_data (if provided), otherwise create default
    if isfield(model_data, 'dose_schedule') && ~isempty(model_data.dose_schedule)
        dose_schedule = model_data.dose_schedule;
        fprintf('   Using uploaded dose schedule:\n');
        % Log dose schedule details
        for i = 1:length(dose_schedule)
            fprintf('     Dose %d: Amount=%.2e, Time=%.1f, Rate=%.2e\n', ...
                i, dose_schedule(i).Amount, dose_schedule(i).Time, dose_schedule(i).Rate);
        end
    else
        % Fallback to default (for backward compatibility)
        dose_schedule = schedule_dosing({'nivolumab'}, 'nivolumab_dose', 3, 'nivolumab_schedule', [0,14,30]);
        fprintf('   Using default nivolumab dose schedule (no schedule uploaded)\n');
    end
    
    % Apply simulation configuration from model_data or use defaults
    if isfield(model_data, 'sim_config') && ~isempty(model_data.sim_config)
        sim_config = model_data.sim_config;
        fprintf('   Using passed simulation config:\n');
        fprintf('     Solver: %s\n', sim_config.solver);
        fprintf('     Time: %.0f-%.0f %s (daily intervals)\n', ...
            sim_config.start_time, sim_config.stop_time, sim_config.time_units);
        fprintf('     Tolerances: abs=%.2e, rel=%.2e\n', ...
            sim_config.abs_tolerance, sim_config.rel_tolerance);

        % Create time vector - assuming daily intervals
        time_vector = sim_config.start_time:1:sim_config.stop_time;

        model = simulation_config(model, ...
            'solver', sim_config.solver, ...
            'time', time_vector, ...
            'abs_tolerance', sim_config.abs_tolerance, ...
            'rel_tolerance', sim_config.rel_tolerance);
    else
        % Fallback to default configuration
        fprintf('   Using default simulation config (no config passed)\n');
        model = simulation_config(model, ...
            'solver', 'sundials', ...
            'time', 0:1:30, ...
            'abs_tolerance', 1e-12, ...
            'rel_tolerance', 1e-9);
    end
    
    % Update model_data with fresh objects
    model_data.model = model;
    model_data.dose_schedule = dose_schedule;

    fprintf('   Model recreated successfully\n');

    % Generate parameters (deterministic due to seed)
    fprintf('   Generating parameters...\n');
    if exist('param_csv_file', 'var') && ~isempty(param_csv_file)
        % CSV-based parameter generation
        fprintf('   Loading parameters from CSV: %s\n', param_csv_file);
        params_in = PSA_param_in_from_csv(param_csv_file);
    elseif exist('params_in', 'var')
        % Manual params_in already loaded from script
        fprintf('   Using manual params_in from setup script\n');
    else
        error('No parameter source found in psa_params_setup.m');
    end

    % Filter parameters to match model (same logic as PSA script)
    params_to_keep = {};
    for i = 1:length(params_in.names)
        param_name = params_in.names{i};
        param_obj = sbioselect(model, 'Type', 'parameter', 'Name', param_name);
        if ~isempty(param_obj)
            params_to_keep = [params_to_keep; param_name];
        end
    end
    params_in.names = params_to_keep;

    % Generate LHS samples (all workers generate same samples due to seed)
    params_in = PSA_generate_parameters(model, params_in, n_patients, 'seed', seed);

    % Calculate my patient range based on array index
    start_patient = array_idx * jobs_per_chunk + 1;
    end_patient = min((array_idx + 1) * jobs_per_chunk, n_patients);
    patient_range = start_patient:end_patient;

    fprintf('   Processing patients %d-%d (%d patients)\n', ...
        start_patient, end_patient, length(patient_range));
    fprintf('   Varying %d parameters\n', length(params_in.names));

    % Extract chunk parameters (keep only my patients)
    chunk_params = struct();
    chunk_params.names = params_in.names;
    for i = 1:length(params_in.names)
        param_name = params_in.names{i};
        if isfield(params_in, param_name) && isfield(params_in.(param_name), 'LHS')
            chunk_params.(param_name) = params_in.(param_name);
            % Subset to my patients
            chunk_params.(param_name).LHS = params_in.(param_name).LHS(patient_range);
        end
    end

    % Run simulations for this chunk
    t_start = tic;
    [chunk_results, chunk_metadata] = run_chunk_simulations(model_data, chunk_params, patient_range);
    t_elapsed = toc(t_start);

    % Extract metrics for fast download (project-specific)
    fprintf('   Extracting metrics...\n');
    try
        % Try project-specific extractor (e.g., PSA_extract_key_outputs for PDAC)
        extract_func = sprintf('PSA_extract_key_outputs');
        if exist(extract_func, 'file')
            [output_data, output_names] = feval(extract_func, chunk_results, model);
            fprintf('   Extracted %d metrics for %d patients\n', length(output_names), size(output_data, 1));
        else
            fprintf('   No project-specific extractor found, skipping metric extraction\n');
            output_data = [];
            output_names = {};
        end
    catch extract_err
        fprintf('   ⚠️  Metric extraction failed: %s\n', extract_err.message);
        output_data = [];
        output_names = {};
    end

    % Save metrics as CSV (for fast download and easy combining)
    if ~isempty(output_data)
        % Save data CSV
        metrics_csv = sprintf('chunk_%03d_metrics.csv', array_idx);
        metrics_csv_file = fullfile(output_dir, metrics_csv);
        writematrix(output_data, metrics_csv_file);

        % Save header (only for chunk 0)
        if array_idx == 0
            header_file = fullfile(output_dir, 'metrics_header.txt');
            fid = fopen(header_file, 'w');
            fprintf(fid, '%s\n', strjoin(output_names, ','));
            fclose(fid);
        end

        % Save status vector
        status_csv = sprintf('chunk_%03d_status.csv', array_idx);
        status_csv_file = fullfile(output_dir, status_csv);
        writematrix(chunk_metadata.status, status_csv_file);

        fprintf('   Metrics saved to: %s\n', metrics_csv);
    end

    % Save full results file (keep on HPC for later access)
    results_filename = sprintf('chunk_%03d_results.mat', array_idx);
    results_file = fullfile(output_dir, results_filename);
    save(results_file, 'chunk_results', 'chunk_metadata');

    % Summary
    n_success = sum(chunk_metadata.status == 1);
    n_failed_ic = sum(chunk_metadata.status == 0);
    n_failed_sim = sum(chunk_metadata.status == -1);

    fprintf('✅ Chunk processing complete in %.1f seconds (%.2f sec/patient)\n', ...
        t_elapsed, t_elapsed/length(patient_range));
    fprintf('   Success: %d/%d (%.1f%%)\n', n_success, length(patient_range), 100*n_success/length(patient_range));
    fprintf('   Failed IC: %d/%d (%.1f%%)\n', n_failed_ic, length(patient_range), 100*n_failed_ic/length(patient_range));
    fprintf('   Failed sim: %d/%d (%.1f%%)\n', n_failed_sim, length(patient_range), 100*n_failed_sim/length(patient_range));
    fprintf('   Full results: %s\n', results_filename);
    if ~isempty(output_data)
        fprintf('   Metrics: %s (for download)\n', metrics_filename);
    end
    
catch ME
    fprintf('❌ Worker failed with error: %s\n', ME.message);
    fprintf('   Stack trace:\n');
    for i = 1:length(ME.stack)
        fprintf('     %s (line %d)\n', ME.stack(i).name, ME.stack(i).line);
    end
    
    % Save error information for debugging
    error_file = fullfile(output_dir, sprintf('error_%s.mat', datestr(now, 'yyyymmdd_HHMMSS')));
    save(error_file, 'ME', 'chunk_filename');
    
    rethrow(ME);
end

end

function [chunk_results, chunk_metadata] = run_chunk_simulations(model_data, chunk_params, patient_range)
%RUN_CHUNK_SIMULATIONS Execute simulations for parameter chunk
%
% This function mirrors the core simulation loop from PSA_simulate.m
% but operates on a subset of patients.

% Extract model data
model = model_data.model;
dose_schedule = model_data.dose_schedule;
config = model_data.config;

n_patients = length(patient_range);
chunk_results = [];
chunk_metadata = struct();
chunk_metadata.status = zeros(n_patients, 1);  % 1=success, 0=failed_IC, -1=failed_sim
chunk_metadata.patient_range = patient_range;

fprintf('   Starting simulations...\n');
t_sim_start = tic;

for i = 1:n_patients
    patient_global_id = patient_range(i);
    t_patient_start = tic;

    % Progress indicator
    fprintf('     [%s] Patient %d/%d (global ID: %d) - ', ...
        datestr(now, 'HH:MM:SS'), i, n_patients, patient_global_id);

    % Clean up previous model copy
    if i > 1, delete(model_copy); end

    try
        % Create model copy and parameter variant
        model_copy = copyobj(model);
        variant = create_parameter_variant_worker(model_copy, chunk_params, i);

        % Set initial conditions
        try
            [model_copy, ic_success, ~] = initial_conditions(model_copy, 'Variant', variant);

            if ~ic_success
                fprintf('IC failed (no steady state)\n');
                chunk_metadata.status(i) = 0;  % Failed IC
                chunk_results(i).simData = [];
                continue;
            end

        catch ic_err
            fprintf('IC error: %s\n', ic_err.message);
            chunk_metadata.status(i) = 0;  % Failed IC
            chunk_results(i).simData = [];
            continue;
        end

        % Run simulation
        try
            sim_data = sbiosimulate(model_copy, [], variant, dose_schedule);
            t_patient = toc(t_patient_start);
            chunk_metadata.status(i) = 1;   % Success
            chunk_results(i).simData = sim_data;

            fprintf('Success (%.2f sec)\n', t_patient);

        catch sim_err
            fprintf('Simulation error: %s\n', sim_err.message);
            chunk_metadata.status(i) = -1;  % Failed simulation
            chunk_results(i).simData = [];
        end

    catch ME
        fprintf('Unexpected error: %s', ME.message);
        if ~isempty(ME.stack)
            fprintf(' at %s:%d', ME.stack(1).name, ME.stack(1).line);
        end
        fprintf('\n');
        chunk_metadata.status(i) = -1;  % Failed simulation
        chunk_results(i).simData = [];
    end
end

t_sim_elapsed = toc(t_sim_start);
fprintf('   Simulation loop complete in %.1f seconds\n', t_sim_elapsed);

% Clean up final model copy
if exist('model_copy', 'var')
    delete(model_copy);
end

end

function variant = create_parameter_variant_worker(model, chunk_params, patient_index)
%CREATE_PARAMETER_VARIANT_WORKER Create parameter variant for worker simulation
%
% This function mirrors create_parameter_variant from PSA_simulate.m
% but works with chunk parameters instead of full parameter set.

variant_name = sprintf('patient_%05d', patient_index);
variant = addvariant(model, variant_name);

for j = 1:length(chunk_params.names)
    param_name = chunk_params.names{j};
    
    % Check if parameter exists in chunk
    if isfield(chunk_params, param_name) && isfield(chunk_params.(param_name), 'LHS')
        param_value = chunk_params.(param_name).LHS(patient_index);
        
        % Check if parameter exists in model
        param_obj = sbioselect(model, 'Type', 'parameter', 'Name', param_name);
        compartment_obj = sbioselect(model, 'Type', 'compartment', 'Name', param_name);
        
        if ~isempty(param_obj)
            addcontent(variant, {'parameter', param_name, 'Value', param_value});
        elseif ~isempty(compartment_obj)
            addcontent(variant, {'compartment', param_name, 'Capacity', param_value});
        end
    end
end

end

function project_name = get_current_project_name()
%GET_CURRENT_PROJECT_NAME Determine current project name (worker version)
%
% This function mirrors the one in PSA_simulate.m but is optimized for
% worker execution where we expect to be in the project directory.

current_dir = pwd;

% Look for projects/[project_name] pattern in path
project_match = regexp(current_dir, '.*[/\\]projects[/\\]([^/\\]+)', 'tokens');

if ~isempty(project_match) && ~isempty(project_match{1})
    project_name = project_match{1}{1};
else
    % Fallback: check if we're in a subdirectory of a project
    [parent_dir, ~] = fileparts(current_dir);
    project_match = regexp(parent_dir, '.*[/\\]projects[/\\]([^/\\]+)', 'tokens');
    
    if ~isempty(project_match) && ~isempty(project_match{1})
        project_name = project_match{1}{1};
    else
        % Final fallback
        project_name = 'default';
        warning('Could not detect project name, using ''default''');
    end
end

end
