%% Parameter Sensitivity Analysis Script

clear; close all; sbioreset; startup;

%% Configuration
fprintf('=== PSA Configuration ===\n');
psa_config = PSA_config();
psa_config.n_patients = 30;  % Adjust as needed

%% Model Setup
fprintf('\n=== Model Setup ===\n');
eval(psa_config.model_script);  % Run immune_oncology_model_PDAC
dose_schedule = schedule_dosing({'nivolumab'}, 'nivolumab_dose', 3, 'nivolumab_schedule', [0,14,30]);

%% Simulation Configuration
fprintf('\n=== Simulation Configuration ===\n');
% Configure simulation settings independently for this PSA
model = simulation_config(model, ...
    'solver', 'sundials', ...
    'time', 0:1:30, ...
    'abs_tolerance', 1e-12, ...
    'rel_tolerance', 1e-9);

%% Parameter Setup
fprintf('\n=== Parameter Setup ===\n');
params_in = PSA_param_in_PDAC_GVAX();
params_in = PSA_generate_parameters(model, params_in, psa_config.n_patients);

%% Run Simulations
fprintf('\n=== Running Simulations ===\n');
sbioaccelerate(model, dose_schedule);
[results, sim_metadata] = PSA_simulate(model, params_in, dose_schedule, psa_config);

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
    try
        fig1 = PSA_plot_sensitivity_heatmap(prcc_results.prcc_values, prcc_results.p_values, ...
            params_in.names, output_names);
        fprintf('✓ PRCC heatmap created\n');
    catch ME
        fprintf('✗ PRCC heatmap failed: %s\n', ME.message);
        fig1 = [];
    end
    
    % 2. Parameter ranking plots (first 2 outputs)
    n_ranking_plots = min(2, length(output_names));
    fig2 = gobjects(1, n_ranking_plots);
    for i = 1:n_ranking_plots
        try
            fig2(i) = PSA_plot_parameter_ranking(prcc_results.prcc_values, prcc_results.p_values, ...
                params_in.names, output_names{i}, i);
            fprintf('✓ Parameter ranking plot created for: %s\n', output_names{i});
        catch ME
            fprintf('✗ Parameter ranking plot failed for %s: %s\n', output_names{i}, ME.message);
            fig2(i) = gobjects(1);
        end
    end
    
    % 3. Tornado plot (first output)
    try
        fig3 = PSA_plot_tornado(param_matrix, output_matrix(:, 1), params_in.names, output_names{1});
        fprintf('✓ Tornado plot created for: %s\n', output_names{1});
    catch ME
        fprintf('✗ Tornado plot failed: %s\n', ME.message);
        fig3 = [];
    end
    
    fig_handles = [fig1, fig2, fig3];
    fprintf('Visualization complete: %d figures created\n', length(fig_handles(~isempty(fig_handles))));
    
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
save('PSA_results.mat', 'results', 'sim_metadata', 'filtered_results', ...
     'output_data', 'output_names', 'params_in', 'psa_config', ...
     'endpoints', 'endpoint_metadata', 'prcc_results', 'fig_handles');

fprintf('\nPSA Complete! Results saved to PSA_results.mat\n');
fprintf('Plausible patients: %d/%d\n', filter_metadata.n_plausible, psa_config.n_patients);

if ~isempty(prcc_results)
    fprintf('PRCC analysis completed with %d significant correlations\n', ...
        sum(prcc_results.p_values(:) < psa_config.significance_level));
end
