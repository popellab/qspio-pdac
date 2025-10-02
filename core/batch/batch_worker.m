function batch_worker(chunk_filename, project_name)
%BATCH_WORKER Execute PSA simulation for a chunk of patients
%
% This function runs on SLURM compute nodes to process a subset of patients.
% It loads the parameter chunk, runs simulations, and saves results.
%
% Inputs:
%   chunk_filename - Name of the parameter chunk file (e.g., 'chunk_001_params.mat')
%   project_name   - Project name (e.g., 'pdac_2025') - optional, will detect if not provided
%
% The function expects to find:
%   - Model data in 'projects/{project_name}/batch_jobs/input/model_config.mat'
%   - Parameter chunk in 'projects/{project_name}/batch_jobs/input/{chunk_filename}'
%
% Outputs:
%   - Saves results to 'projects/{project_name}/batch_jobs/output/chunk_XXX_results.mat'

try
    fprintf('🚀 PSA Worker starting for chunk: %s\n', chunk_filename);
    fprintf('   Node: %s\n', getenv('SLURMD_NODENAME'));
    fprintf('   Job ID: %s\n', getenv('SLURM_JOB_ID'));
    
    % Set up MATLAB environment
    startup; % Load project paths and settings
    
    % Handle optional project name parameter
    if nargin < 2 || isempty(project_name)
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
        fprintf('   Using passed simulation config: %s, %.0f-%.0f %s\n', ...
            sim_config.solver, sim_config.start_time, sim_config.stop_time, sim_config.time_units);
        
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
    
    % Load parameter chunk
    chunk_file = fullfile(input_dir, chunk_filename);
    if ~exist(chunk_file, 'file')
        error('Parameter chunk file not found: %s', chunk_file);
    end
    chunk_data = load(chunk_file);
    chunk_params = chunk_data.chunk_params;
    patient_range = chunk_data.patient_range;
    
    fprintf('   Processing patients %d-%d (%d patients)\n', ...
        min(patient_range), max(patient_range), length(patient_range));
    fprintf('   Varying %d parameters\n', length(chunk_params.names));

    % Run simulations for this chunk
    t_start = tic;
    [chunk_results, chunk_metadata] = run_chunk_simulations(model_data, chunk_params, patient_range);
    t_elapsed = toc(t_start);
    
    % Save results
    [~, chunk_name, ~] = fileparts(chunk_filename);
    output_filename = sprintf('%s_results.mat', strrep(chunk_name, '_params', ''));
    output_file = fullfile(output_dir, output_filename);
    
    save(output_file, 'chunk_results', 'chunk_metadata');
    
    % Summary
    n_success = sum(chunk_metadata.status == 1);
    n_failed_ic = sum(chunk_metadata.status == 0);
    n_failed_sim = sum(chunk_metadata.status == -1);

    fprintf('✅ Chunk processing complete in %.1f seconds (%.2f sec/patient)\n', ...
        t_elapsed, t_elapsed/length(patient_range));
    fprintf('   Success: %d/%d (%.1f%%)\n', n_success, length(patient_range), 100*n_success/length(patient_range));
    fprintf('   Failed IC: %d/%d (%.1f%%)\n', n_failed_ic, length(patient_range), 100*n_failed_ic/length(patient_range));
    fprintf('   Failed sim: %d/%d (%.1f%%)\n', n_failed_sim, length(patient_range), 100*n_failed_sim/length(patient_range));
    fprintf('   Results saved to: %s\n', output_file);
    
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
