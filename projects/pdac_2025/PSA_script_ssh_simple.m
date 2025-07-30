%% Parameter Sensitivity Analysis Script - Ultra-Simple SSH Batch Processing
%
% This script demonstrates the ultra-simplified SSH-only async batch system.
% All complexity has been removed - assumes SSH cluster access and async execution.

clear; close all; sbioreset; startup;

seed = 2025;

%% Configuration
fprintf('=== PSA Configuration ===\n');
psa_config = PSA_config();
psa_config.n_patients = 50;

%% SSH Batch Configuration
fprintf('\n=== SSH Batch Configuration ===\n');
batch_config = batch_config();
batch_config.jobs_per_chunk = 10;
% batch_config automatically loads SSH settings from batch_credentials.yaml
% and sets up everything needed for remote cluster execution

%% Model Setup
fprintf('\n=== Model Setup ===\n');
eval(psa_config.model_script);
dose_schedule = schedule_dosing({'nivolumab'}, 'nivolumab_dose', 3, 'nivolumab_schedule', [0,14,30]);

%% Simulation Configuration
fprintf('\n=== Simulation Configuration ===\n');
model = simulation_config(model, ...
    'solver', 'sundials', ...
    'time', 0:1:1095, ... % 3 years
    'abs_tolerance', 1e-12, ...
    'rel_tolerance', 1e-9);

%% Parameter Setup
fprintf('\n=== Parameter Setup ===\n');
params_in = PSA_param_in_PDAC_GVAX();
params_in = PSA_generate_parameters(model, params_in, psa_config.n_patients, 'seed', seed);

%% Execute SSH Batch Jobs (Always Async)
fprintf('\n=== Executing SSH Batch Jobs ===\n');

% Submit jobs - always returns immediately with job metadata
[results, metadata] = batch_execute(model, params_in, dose_schedule, psa_config, batch_config, ...
    'project_name', 'pdac_2025', 'seed', seed);

%% Handle Results
if isempty(results)
    % Either jobs just submitted OR already submitted previously
    fprintf('\nMonitor jobs manually via SSH, then collect results with:\n');
    fprintf('  [results, metadata] = batch_execute(''collect_results'', ''%s'');\n\n', metadata.state_file);
    return; % Exit - user will collect results manually when ready
    
else
    % Cached results loaded from previous collection
    fprintf('\n✅ Previously collected results loaded!\n');
end

[results, metadata] = batch_execute('collect_results', metadata.state_file);
%% Standard PSA Analysis Pipeline
fprintf('\n=== PSA Analysis Pipeline ===\n');

%% Postprocess and Filter
postprocessed_data = PSA_postprocess(results, metadata);
[filtered_results, filter_metadata] = PSA_filter_patients(results, metadata, psa_config, postprocessed_data);
[output_data, output_names] = PSA_extract_outputs(results, filtered_results, psa_config, postprocessed_data);

%% Sensitivity Analysis and Visualization
plausible_indices = filtered_results.plausible_successful;

if length(plausible_indices) >= 10
    % Extract matrices
    param_matrix = zeros(length(plausible_indices), length(params_in.names));
    for i = 1:length(params_in.names)
        param_name = params_in.names{i};
        if isfield(params_in, param_name) && isfield(params_in.(param_name), 'LHS')
            param_matrix(:, i) = params_in.(param_name).LHS(plausible_indices);
        end
    end
    output_matrix = output_data(plausible_indices, :);
    
    % Calculate PRCC
    prcc_results = calculate_prcc(param_matrix, output_matrix, psa_config.significance_level);
    
    % Create key visualizations
    fig1 = PSA_plot_sensitivity_heatmap(prcc_results.prcc_values, prcc_results.p_values, ...
        params_in.names, output_names);
    
    fig2 = PSA_plot_waterfall_enhanced(results, filtered_results, params_in, psa_config, ...
        'Parameter', params_in.names{1}, 'ResponseSampling', 'clinical');
    
    fig3 = PSA_plot_patient_stratification(params_in, output_data, output_names, filtered_results, ...
        'Method', 'tsne', 'ColorBy', 'outcome', 'OutcomeIndex', 1);
    
    fig_handles = [fig1, fig2, fig3];
else
    fprintf('Insufficient plausible patients (%d) for analysis\n', length(plausible_indices));
    prcc_results = [];
    fig_handles = [];
end

%% Clinical Endpoints and Save
[endpoints, endpoint_metadata] = PSA_calculate_endpoints(results, filtered_results);

save('PSA_results_ssh_simple.mat', 'results', 'metadata', 'filtered_results', ...
    'output_data', 'output_names', 'params_in', 'psa_config', ...
    'endpoints', 'endpoint_metadata', 'prcc_results', 'fig_handles');

%% Summary
fprintf('\n=== Analysis Complete ===\n');
fprintf('Plausible patients: %d/%d\n', filter_metadata.n_plausible, psa_config.n_patients);
if ~isempty(prcc_results)
    fprintf('Significant correlations: %d\n', sum(prcc_results.p_values(:) < psa_config.significance_level));
end
fprintf('Results saved to: PSA_results_ssh_simple.mat\n');
