%% Parameter Sensitivity Analysis Script - SSH + Async Example
%
% This script demonstrates remote SSH execution with async monitoring
% for maximum flexibility when running on university clusters from laptop.

clear; close all; sbioreset; startup;

seed = 2025;

%% Configuration
fprintf('=== PSA Configuration ===\n');
psa_config = PSA_config();
psa_config.n_patients = 30;  % Larger cohort for async demonstration

%% SLURM + SSH + Async Configuration
fprintf('\n=== SLURM + SSH + Async Configuration ===\n');
slurm_config = PSA_slurm_config();

% Basic SLURM settings
slurm_config.partition = 'shared';
slurm_config.time_limit = '20:00';
slurm_config.memory_per_job = '2G';
slurm_config.patients_per_job = 10;
slurm_config.max_concurrent_jobs = 10;

% SSH and cluster configuration loaded from slurm_credentials.yaml
% (SSH settings, account, matlab_module are loaded automatically)

% Async mode - jobs run in background
slurm_config.async_mode = true;

fprintf('Configuration:\n');
fprintf('  Remote host: %s\n', slurm_config.ssh_host);
fprintf('  Project path: %s\n', slurm_config.remote_project_path);
fprintf('  Jobs: %d (%d patients each)\n', ceil(psa_config.n_patients / slurm_config.patients_per_job), slurm_config.patients_per_job);
fprintf('  Async mode: %s\n', mat2str(slurm_config.async_mode));

%% Model Setup
fprintf('\n=== Model Setup ===\n');
eval(psa_config.model_script);  % Run immune_oncology_model_PDAC
dose_schedule = schedule_dosing({'nivolumab'}, 'nivolumab_dose', 3, 'nivolumab_schedule', [0,14,30]);

%% Simulation Configuration
fprintf('\n=== Simulation Configuration ===\n');
model = simulation_config(model, ...
    'solver', 'sundials', ...
    'time', 0:1:30, ...
    'abs_tolerance', 1e-12, ...
    'rel_tolerance', 1e-9);

%% Parameter Setup
fprintf('\n=== Parameter Setup ===\n');
params_in = PSA_param_in_PDAC_GVAX();
params_in = PSA_generate_parameters(model, params_in, psa_config.n_patients,'seed',seed);

%% Submit Jobs to Remote Cluster (Async)
fprintf('\n=== Submitting Jobs to Remote Cluster (Async Mode) ===\n');
% sbioaccelerate(model, dose_schedule);

% Submit jobs - this returns immediately in async mode
[~, sim_metadata] = PSA_simulate(model, params_in, dose_schedule, psa_config, ...
    'execution_mode', 'slurm', ...
    'slurm_config', slurm_config, ...
    'project_name', 'pdac_2025', ...
    'seed', seed);

fprintf('\n✅ Jobs submitted successfully!\n');
fprintf('Execution mode: %s\n', sim_metadata.execution_mode);
fprintf('State file: %s\n', sim_metadata.async_state_file);
fprintf('Submitted job IDs: %s\n', strjoin(cellfun(@num2str, num2cell(sim_metadata.submitted_job_ids), 'UniformOutput', false), ', '));

%% Demo: Check Initial Status (if run async)
fprintf('=== Demo: Initial Status Check ===\n');
state_file = sim_metadata.async_state_file;
initial_status = PSA_check_async_jobs(state_file);

if initial_status.n_completed == 0
    fprintf('\nJobs are queued/starting. Check back in a few minutes!\n');
else
    fprintf('\nSome jobs may have already started or completed.\n');
end


while true
    status = PSA_check_async_jobs(state_file, 'verbose', false);
    if status.is_complete, break; end
    pause(30);  % Check every 30 seconds
end

[results, metadata] = PSA_collect_async_results(state_file);

%% Postprocess Data
fprintf('\n=== Postprocessing ===\n');
postprocessed_data = PSA_postprocess(results, sim_metadata);

%% Filter Patients
fprintf('\n=== Filtering Patients ===\n');
[filtered_results, filter_metadata] = PSA_filter_patients(results, sim_metadata, psa_config, postprocessed_data);

%% Extract Outputs
fprintf('\n=== Extracting Outputs ===\n');
[output_data, output_names] = PSA_extract_outputs(results, filtered_results, psa_config, postprocessed_data);

%% Sensitivity Analysis
fprintf('\n=== Sensitivity Analysis ===\n');
plausible_indices = filtered_results.plausible_successful;

if ~isempty(plausible_indices) && length(plausible_indices) >= 10
    % Run PRCC analysis using existing function
    PSA_PRCC(params_in, output_data, output_names, filtered_results, psa_config);

    % Extract parameter and output matrices for visualization
    param_matrix = zeros(length(plausible_indices), length(params_in.names));
    for i = 1:length(params_in.names)
        param_name = params_in.names{i};
        if isfield(params_in, param_name) && isfield(params_in.(param_name), 'LHS')
            param_matrix(:, i) = params_in.(param_name).LHS(plausible_indices);
        end
    end
    output_matrix = output_data(plausible_indices, :);

    % Calculate PRCC for visualizations
    prcc_results = calculate_prcc(param_matrix, output_matrix, psa_config.significance_level);

    %% Create Visualizations
    fprintf('\n=== Creating Visualizations ===\n');

    % 1. PRCC Heatmap
    fig1 = PSA_plot_sensitivity_heatmap(prcc_results.prcc_values, prcc_results.p_values, ...
        params_in.names, output_names);

    % 2. Parameter ranking plots (first 2 outputs)
    n_ranking_plots = min(2, length(output_names));
    fig2 = gobjects(1, n_ranking_plots);
    for i = 1:n_ranking_plots
        fig2(i) = PSA_plot_parameter_ranking(prcc_results.prcc_values, prcc_results.p_values, ...
            params_in.names, output_names{i}, i);
    end

    % 3. Tornado plot (first output)
    fig3 = PSA_plot_tornado(param_matrix, output_matrix(:, 1), params_in.names, output_names{1});

    fig_handles = [fig1, fig2, fig3];

else
    fprintf('Insufficient plausible patients (%d) for sensitivity analysis\n', length(plausible_indices));
    prcc_results = [];
    fig_handles = [];
end

%% Clinical Endpoints
fprintf('\n=== Clinical Endpoints ===\n');
[endpoints, endpoint_metadata] = PSA_calculate_endpoints(results, filtered_results);

%% Save Results
fprintf('\n=== Saving Results ===\n');
save('PSA_results_slurm.mat', 'results', 'sim_metadata', 'filtered_results', ...
     'output_data', 'output_names', 'params_in', 'psa_config', 'slurm_config', ...
     'endpoints', 'endpoint_metadata', 'prcc_results', 'fig_handles');

fprintf('\n🎉 SLURM PSA Complete! Results saved to PSA_results_slurm.mat\n');
fprintf('Plausible patients: %d/%d\n', filter_metadata.n_plausible, psa_config.n_patients);

if ~isempty(prcc_results)
    fprintf('PRCC analysis completed with %d significant correlations\n', ...
        sum(prcc_results.p_values(:) < psa_config.significance_level));
end

