%% Refactored Parameter Sensitivity Analysis Script (Version 2)
% This script demonstrates the improved PSA workflow with:
% 1. Modular configuration files
% 2. Fixed nomenclature (baseline, calculated, final vs pre/post)
% 3. Correct workflow order (filtering before output extraction)
% 4. Clear separation of concerns

clear
close all
sbioreset

%% 1. Configuration
% Load configuration from modular files
fprintf('=== PSA Configuration ===\n');
psa_config = PSA_config();

% Easy to modify specific settings
psa_config.simulation.n_patients = 10;      % Change number of patients
psa_config.simulation.end_time = 31;         % Change simulation duration
psa_config.analysis.run_biomarker_analysis = false;  % Disable biomarker analysis

fprintf('Configuration loaded successfully\n');

%% 2. Model Setup
% Create the base model
fprintf('\n=== Model Setup ===\n');
immune_oncology_model_PDAC

% Define dosing schedule
dose_schedule = schedule_dosing({'nivolumab'}, 'nivolumab_dose', 3, 'nivolumab_schedule', [0,14,30]);

fprintf('Model and dosing schedule configured\n');

%% 3. Parameter Setup
% Generate parameter distributions for virtual patients
fprintf('\n=== Parameter Setup ===\n');
params_in = PSA_param_in_PDAC_GVAX;
params_in = PSA_setup(model, params_in, psa_config.simulation.n_patients);

fprintf('Parameter distributions generated for %d parameters\n', length(params_in.names));

%% 4. Run Simulations
% Pure simulation execution
fprintf('\n=== Running Simulations ===\n');
sbioaccelerate(model, dose_schedule);

[results, simulation_metadata] = PSA_simulate(model, params_in, dose_schedule, psa_config);

%% 5. Postprocess Data
% Run postprocessing for calculated outputs (densities, ratios, etc.)
fprintf('\n=== Postprocessing ===\n');
postprocessed_data = PSA_post_wrapper(results, simulation_metadata);

fprintf('Postprocessing completed\n');

%% 6. Filter Patients
% Apply plausibility filters to identify valid patients
% This works on ANY model outputs, not just PSA outputs
fprintf('\n=== Filtering Patients ===\n');
[filtered_results, filter_metadata] = PSA_filter_patients_v2(results, simulation_metadata, psa_config, postprocessed_data);

%% 7. Extract Outputs
% Extract specified outputs for PSA from plausible patients only
fprintf('\n=== Extracting PSA Outputs ===\n');
[output_data, extraction_metadata] = PSA_extract_outputs_v2(results, simulation_metadata, filtered_results, psa_config, postprocessed_data);

%% 8. Calculate Clinical Endpoints
% Calculate clinically relevant endpoints
fprintf('\n=== Calculating Clinical Endpoints ===\n');
[endpoints, endpoint_metadata] = PSA_calculate_endpoints(results, simulation_metadata, filtered_results, psa_config);

%% 9. Sensitivity Analysis
% Perform sensitivity analysis on plausible patients
fprintf('\n=== Sensitivity Analysis ===\n');

% Create legacy-compatible structure for PSA_PRCC
params_out_legacy = create_legacy_params_out(filtered_results, output_data, extraction_metadata);

% Run sensitivity analysis
if psa_config.analysis.run_sensitivity_analysis
    try
        PSA_PRCC(params_in, params_out_legacy, 'plausible');
    catch ME
        warning('PSA_PRCC failed: %s', ME.message);
        fprintf('Running fallback correlation analysis...\n');
        run_simple_sensitivity_analysis(params_in, params_out_legacy, filtered_results);
    end
end

%% 10. Optional: Biomarker Analysis
if psa_config.analysis.run_biomarker_analysis
    fprintf('\n=== Biomarker Analysis ===\n');
    fprintf('Biomarker analysis not implemented in this example\n');
    % Could extract baseline values and correlate with outcomes
end

%% 11. Save Results
% Save all results for later analysis
fprintf('\n=== Saving Results ===\n');
save('PSA_results_refactored_v2.mat', 'results', 'simulation_metadata', 'filtered_results', ...
     'output_data', 'extraction_metadata', 'endpoints', 'filter_metadata', 'params_in', 'psa_config');

fprintf('Results saved to: PSA_results_refactored_v2.mat\n');

%% 12. Generate Example Plots
% Create visualization plots
fprintf('\n=== Generating Example Plots ===\n');

if ~isempty(filtered_results.plausible_successful)
    % Example 1: Parameter vs Output Correlation
    try
        create_parameter_output_plot(params_in, output_data, filtered_results, extraction_metadata);
    catch ME
        warning('Failed to create parameter-output plot: %s', ME.message);
    end
    
    % Example 2: Filter Performance Analysis
    try
        create_filter_performance_plot(filter_metadata, psa_config);
    catch ME
        warning('Failed to create filter performance plot: %s', ME.message);
    end
end

%% 13. Summary Report
fprintf('\n=== Summary Report ===\n');
print_summary_report(psa_config, simulation_metadata, filter_metadata, extraction_metadata, endpoint_metadata);

%% Helper Functions

function params_out_legacy = create_legacy_params_out(filtered_results, output_data, extraction_metadata)
%CREATE_LEGACY_PARAMS_OUT Create legacy-compatible structure for PSA_PRCC

params_out_legacy = struct();
params_out_legacy.names = extraction_metadata.output_names_array;
params_out_legacy.post = output_data;
params_out_legacy.iPatient = filtered_results.successful_indices;
params_out_legacy.iHealthy = filtered_results.plausible_healthy;
params_out_legacy.iPlaus = filtered_results.plausible_indices;
params_out_legacy.iPatientPlaus = filtered_results.plausible_successful;

end

function run_simple_sensitivity_analysis(params_in, params_out_legacy, filtered_results)
%RUN_SIMPLE_SENSITIVITY_ANALYSIS Simple fallback sensitivity analysis

indices = filtered_results.plausible_successful;
if isempty(indices)
    fprintf('No plausible patients for sensitivity analysis\n');
    return;
end

% Extract parameter values
n_params = length(params_in.names);
param_matrix = zeros(length(indices), n_params);

for i = 1:n_params
    param_name = params_in.names{i};
    if isfield(params_in, param_name) && isfield(params_in.(param_name), 'LHS')
        param_matrix(:, i) = params_in.(param_name).LHS(indices);
    end
end

% Extract output values
output_matrix = params_out_legacy.post(indices, :);

% Calculate correlations
[rho, pval] = corr(param_matrix, output_matrix, 'Type', 'Spearman', 'rows', 'complete');

% Display significant correlations
significance_threshold = 0.05;
fprintf('Significant correlations (p < %.3f):\n', significance_threshold);

for i = 1:n_params
    for j = 1:size(output_matrix, 2)
        if pval(i, j) < significance_threshold
            param_name = params_in.names{i};
            if j <= length(params_out_legacy.names)
                output_name = params_out_legacy.names{j};
            else
                output_name = sprintf('Output_%d', j);
            end
            
            fprintf('  %s -> %s: rho = %.3f, p = %.3f\n', ...
                param_name, output_name, rho(i, j), pval(i, j));
        end
    end
end

end

function create_parameter_output_plot(params_in, output_data, filtered_results, extraction_metadata)
%CREATE_PARAMETER_OUTPUT_PLOT Create example parameter vs output plot

% Find an example parameter and output
if isfield(params_in, 'k_T0_death') && length(extraction_metadata.output_names_array) > 0
    plausible_indices = filtered_results.plausible_successful;
    
    param_values = params_in.k_T0_death.LHS(plausible_indices);
    output_values = output_data(plausible_indices, 1);  % First output
    
    % Remove NaN values
    valid_idx = ~isnan(param_values) & ~isnan(output_values);
    param_values = param_values(valid_idx);
    output_values = output_values(valid_idx);
    
    if length(param_values) > 5  % Need some data points
        figure;
        scatter(param_values, output_values, 'filled');
        xlabel('T0 Death Rate (k\_T0\_death)');
        ylabel(extraction_metadata.output_names_array{1});
        title('Parameter vs Output Correlation');
        grid on;
        
        % Calculate correlation
        [rho, pval] = corr(param_values, output_values, 'Type', 'Spearman', 'rows', 'complete');
        text(0.05, 0.95, sprintf('ρ = %.3f, p = %.3f', rho, pval), ...
             'Units', 'normalized', 'VerticalAlignment', 'top');
        
        fprintf('Created parameter-output correlation plot\n');
    end
end

end

function create_filter_performance_plot(filter_metadata, config)
%CREATE_FILTER_PERFORMANCE_PLOT Create filter performance visualization

if isfield(filter_metadata, 'detailed_analysis')
    filter_names = fieldnames(filter_metadata.detailed_analysis.filter_impact);
    
    if ~isempty(filter_names)
        violation_rates = zeros(length(filter_names), 1);
        
        for i = 1:length(filter_names)
            filter_name = filter_names{i};
            if isfield(filter_metadata.detailed_analysis.filter_impact.(filter_name), 'violation_rate')
                violation_rates(i) = filter_metadata.detailed_analysis.filter_impact.(filter_name).violation_rate;
            end
        end
        
        figure;
        bar(violation_rates);
        set(gca, 'XTickLabel', filter_names);
        xtickangle(45);
        ylabel('Violation Rate');
        title('Filter Performance Analysis');
        grid on;
        
        fprintf('Created filter performance plot\n');
    end
end

end

function print_summary_report(config, simulation_metadata, filter_metadata, extraction_metadata, endpoint_metadata)
%PRINT_SUMMARY_REPORT Print comprehensive summary report

fprintf('PSA completed successfully!\n');
fprintf('\nConfiguration:\n');
fprintf('  Patients simulated: %d\n', config.simulation.n_patients);
fprintf('  Simulation duration: %.1f days\n', config.simulation.end_time);
fprintf('  Solver: %s\n', config.simulation.solver);

fprintf('\nSimulation Results:\n');
fprintf('  Successful simulations: %d (%.1f%%)\n', ...
    simulation_metadata.summary.n_success, 100*simulation_metadata.summary.success_rate);
fprintf('  Failed initial conditions: %d (%.1f%%)\n', ...
    simulation_metadata.summary.n_failed_ic, 100*simulation_metadata.summary.n_failed_ic/config.simulation.n_patients);
fprintf('  Failed simulations: %d (%.1f%%)\n', ...
    simulation_metadata.summary.n_failed_sim, 100*simulation_metadata.summary.n_failed_sim/config.simulation.n_patients);

fprintf('\nFiltering Results:\n');
fprintf('  Plausible patients: %d (%.1f%% of successful)\n', ...
    filter_metadata.summary.n_plausible_successful, 100*filter_metadata.summary.plausible_rate);

fprintf('\nOutput Extraction:\n');
fprintf('  Outputs extracted: %d\n', length(extraction_metadata.output_names));
fprintf('  Average extraction success: %.1f%%\n', 100*mean(extraction_metadata.summary.extraction_success_rate));

if isfield(endpoint_metadata, 'summary')
    fprintf('\nClinical Endpoints:\n');
    fprintf('  Response rate: %.1f%%\n', 100*endpoint_metadata.summary.response_rate);
    fprintf('  Disease control rate: %.1f%%\n', 100*endpoint_metadata.summary.disease_control_rate);
    fprintf('  Median PFS: %.1f days\n', endpoint_metadata.summary.median_pfs);
end

fprintf('\nFiles saved:\n');
fprintf('  Main results: PSA_results_refactored_v2.mat\n');

end

%% Benefits of this refactored approach:
%
% 1. **Modular Configuration**: Separate files for simulation, outputs, and filters
% 2. **Clear Nomenclature**: baseline, calculated, final instead of confusing pre/post
% 3. **Correct Workflow Order**: Filtering before output extraction
% 4. **Flexible Filtering**: Filter on ANY model outputs, not just PSA outputs
% 5. **Better Error Handling**: Robust error handling throughout
% 6. **Comprehensive Reporting**: Detailed summary statistics
% 7. **Easier Customization**: Modify configs without touching core functions
% 8. **Better Documentation**: Clear function purposes and examples
% 9. **Debugging Support**: Easy to identify problematic steps
% 10. **Extensibility**: Easy to add new output types or filters