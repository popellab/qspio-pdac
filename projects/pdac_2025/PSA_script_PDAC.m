%% Parameter Sensitivity Analysis Script - PDAC 2025
%
% Main PSA script for PDAC immunotherapy modeling with SSH cluster batch processing.
% Supports both quick median parameter validation and full virtual clinical trials.

clear; close all; sbioreset; startup;

seed = 2025;

%% Quick Simulation Toggle
% Set to true to run a single simulation with median parameters before batch
RUN_QUICK_SIMULATION = false;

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
dose_schedule = schedule_dosing({'nivolumab'}, 'nivolumab_dose', 20, 'nivolumab_schedule', [0,14,30]);

%% Simulation Configuration
fprintf('\n=== Simulation Configuration ===\n');
model = simulation_config(model, ...
    'solver', 'sundials', ...
    'time', 0:1:365, ... % 1 year
    'abs_tolerance', 1e-12, ...
    'rel_tolerance', 1e-9);

%% Parameter Setup
fprintf('\n=== Parameter Setup ===\n');
params_in = PSA_param_in_PDAC_GVAX();
params_in = PSA_generate_parameters(model, params_in, psa_config.n_patients, 'seed', seed);

%% Quick Single Simulation (Optional)
if RUN_QUICK_SIMULATION
    fprintf('\n=== Quick Single Simulation ===\n');
    fprintf('Running single simulation with median parameters...\n');
    
    % Create a model copy for single simulation
    quick_model = copyobj(model);
    
    % Set median parameter values for quick test
    for i = 1:length(params_in.names)
        param_name = params_in.names{i};
        if isfield(params_in, param_name) && isfield(params_in.(param_name), 'LHS')
            median_value = median(params_in.(param_name).LHS);
            try
                set(quick_model.Parameters(param_name), 'Value', median_value);
            catch
                % Parameter might not exist in model, skip silently
            end
        end
    end
    
    % Run single simulation
    try
        quick_result = sbiosimulate(quick_model, dose_schedule);
        fprintf('✅ Quick simulation completed successfully\n');
        
        % Plot trajectory using existing function
        fprintf('📈 Plotting trajectory...\n');
        quick_results_cell = {quick_result};
        fig_quick = plot_patient_trajectory(quick_results_cell, 1, quick_model);
        if ~isempty(fig_quick)
            figure(fig_quick);
            sgtitle('Quick Simulation - Median Parameters', 'FontSize', 14, 'FontWeight', 'bold');
            fprintf('   ✅ Trajectory plot created\n');
        end
        
        % Brief summary
        time = quick_result.Time;
        tumor_data = quick_result.Data(:, strcmp(quick_result.DataNames, 'Tumor.T_C'));
        if ~isempty(tumor_data)
            initial_tumor = tumor_data(1);
            final_tumor = tumor_data(end);
            fprintf('   📊 Tumor size: %.2e → %.2e (%.1f%% change)\n', ...
                initial_tumor, final_tumor, ((final_tumor/initial_tumor)-1)*100);
        end
        
    catch ME
        fprintf('❌ Quick simulation failed: %s\n', ME.message);
        fprintf('   Proceeding with batch execution...\n');
    end
    
    fprintf('\n');
end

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
    [results, metadata] = batch_execute('collect_results', metadata.state_file);

    return; % Exit - user will collect results manually when ready
    
else
    % Cached results loaded from previous collection
    fprintf('\n✅ Previously collected results loaded!\n');
end

%% Standard PSA Analysis Pipeline
fprintf('\n=== PSA Analysis Pipeline ===\n');

%% Postprocess and Filter
postprocessed_data = PSA_postprocess(results, metadata);
[filtered_results, filter_metadata] = PSA_filter_patients(results, metadata, psa_config, postprocessed_data);
[output_data, output_names] = PSA_extract_outputs(results, filtered_results, psa_config, postprocessed_data);

% Basic analysis summary
plausible_indices = filtered_results.plausible_successful;
fprintf('Plausible patients: %d/%d (%.1f%%)\n', length(plausible_indices), psa_config.n_patients, ...
    length(plausible_indices)/psa_config.n_patients*100);

%% Clinical Endpoints and Save
[endpoints, endpoint_metadata] = PSA_calculate_endpoints(results, filtered_results);
