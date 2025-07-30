%% Parameter Sensitivity Analysis Script - Simplified Batch Processing
%
% This script demonstrates the simplified batch processing system with
% async SSH support and clean, maintainable code structure.

clear; close all; sbioreset; startup;

seed = 2025;

%% Configuration
fprintf('=== PSA Configuration ===\n');
psa_config = PSA_config();
psa_config.n_patients = 500;

%% Simplified Batch Configuration
fprintf('\n=== Batch Configuration ===\n');
batch_config = batch_config_simple();

% Customize for your needs
batch_config.jobs_per_chunk = 50;
batch_config.async_mode = true;  % Submit and return immediately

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

%% Execute Batch Jobs
fprintf('\n=== Executing Batch Jobs ===\n');

% Submit jobs using simplified batch system
[results, metadata] = batch_execute(model, params_in, dose_schedule, psa_config, batch_config, ...
    'project_name', 'pdac_2025', 'seed', seed);

%% Handle Results Based on Execution Mode
if batch_config.async_mode && isempty(results)
    % Async mode - jobs submitted, show monitoring commands
    fprintf('\n✅ Jobs submitted in async mode!\n');
    fprintf('State file: %s\n', metadata.state_file);
    fprintf('Job IDs: %s\n', strjoin(cellfun(@num2str, num2cell(metadata.job_ids), 'UniformOutput', false), ', '));
    
    %% Interactive Monitoring
    monitor_choice = input('\nMonitor jobs interactively? (y/n): ', 's');
    
    if strcmpi(monitor_choice, 'y')
        fprintf('\n🔄 Monitoring job progress...\n');
        
        % Simple monitoring loop
        while true
            status = batch_execute('check_status', metadata.state_file);
            
            fprintf('[%s] Progress: %d/%d completed', ...
                char(datetime('now', 'Format', 'HH:mm:ss')), status.n_completed, status.n_total);
            if status.n_failed > 0
                fprintf(' (%d failed)', status.n_failed);
            end
            fprintf('\n');
            
            if status.is_complete
                fprintf('🎉 All jobs completed!\n');
                break;
            end
            
            pause(30); % Check every 30 seconds
        end
        
        % Collect results
        fprintf('\n📥 Collecting results...\n');
        [results, metadata] = batch_execute('collect_results', metadata.state_file);
        
    else
        fprintf('\nJobs running on cluster. To check status and collect results later:\n');
        fprintf('  status = batch_execute(''check_status'', ''%s'');\n', metadata.state_file);
        fprintf('  [results, metadata] = batch_execute(''collect_results'', ''%s'');\n\n', metadata.state_file);
        return; % Exit without running analysis
    end
    
elseif ~isempty(results)
    % Either sync mode completed or cached results loaded
    fprintf('\n✅ Results available for analysis!\n');
    fprintf('Execution mode: %s\n', metadata.execution_mode);
    
else
    fprintf('\n❌ No results available\n');
    return;
end

%% Continue with Standard PSA Pipeline
fprintf('\n=== PSA Analysis Pipeline ===\n');

%% Postprocess Data
fprintf('Postprocessing...\n');
postprocessed_data = PSA_postprocess(results, metadata);

%% Filter Patients
fprintf('Filtering patients...\n');
[filtered_results, filter_metadata] = PSA_filter_patients(results, metadata, psa_config, postprocessed_data);

%% Extract Outputs
fprintf('Extracting outputs...\n');
[output_data, output_names] = PSA_extract_outputs(results, filtered_results, psa_config, postprocessed_data);

%% Sensitivity Analysis
fprintf('Running sensitivity analysis...\n');
plausible_indices = filtered_results.plausible_successful;

if ~isempty(plausible_indices) && length(plausible_indices) >= 10
    % Extract parameter and output matrices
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
    
    %% Create Visualizations
    fprintf('Creating visualizations...\n');
    
    % Core visualizations
    fig1 = PSA_plot_sensitivity_heatmap(prcc_results.prcc_values, prcc_results.p_values, ...
        params_in.names, output_names);
    
    fig2 = PSA_plot_tornado(param_matrix, output_matrix(:, 1), params_in.names, output_names{1});
    
    % Phase 2 visualizations
    fig3 = PSA_plot_waterfall_enhanced(results, filtered_results, params_in, psa_config, ...
        'Parameter', params_in.names{1}, 'ResponseSampling', 'clinical');
    
    fig4 = PSA_plot_response_correlation(output_data, output_names, filtered_results, ...
        'MaxOutputs', min(4, length(output_names)));
    
    fig5 = PSA_plot_patient_stratification(params_in, output_data, output_names, filtered_results, ...
        'Method', 'tsne', 'ColorBy', 'outcome', 'OutcomeIndex', 1);
    
    fig_handles = [fig1, fig2, fig3, fig4, fig5];
    
else
    fprintf('Insufficient plausible patients (%d) for sensitivity analysis\n', length(plausible_indices));
    prcc_results = [];
    fig_handles = [];
end

%% Clinical Endpoints
fprintf('Calculating clinical endpoints...\n');
[endpoints, endpoint_metadata] = PSA_calculate_endpoints(results, filtered_results);

%% Save Results
fprintf('Saving results...\n');
save('PSA_results_simple_batch.mat', 'results', 'metadata', 'filtered_results', ...
    'output_data', 'output_names', 'params_in', 'psa_config', 'batch_config', ...
    'endpoints', 'endpoint_metadata', 'prcc_results', 'fig_handles');

%% Summary
fprintf('\n=== Analysis Complete ===\n');
fprintf('Plausible patients: %d/%d\n', filter_metadata.n_plausible, psa_config.n_patients);

if ~isempty(prcc_results)
    fprintf('PRCC analysis: %d significant correlations\n', ...
        sum(prcc_results.p_values(:) < psa_config.significance_level));
end

fprintf('Results saved to: PSA_results_simple_batch.mat\n');