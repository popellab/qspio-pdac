%% Parameter Sensitivity Analysis Script

clear; close all; sbioreset

%% Configuration
fprintf('=== PSA Configuration ===\n');
addpath('postprocessing/PSA');  % Add PSA subfolder to path
psa_config = PSA_config();
psa_config.n_patients = 25;  % Adjust as needed

%% Model Setup
fprintf('\n=== Model Setup ===\n');
eval(psa_config.model_script);  % Run immune_oncology_model_PDAC
dose_schedule = schedule_dosing({'nivolumab'}, 'nivolumab_dose', 3, 'nivolumab_schedule', [0,14,30]);

%% Simulation Configuration
fprintf('\n=== Simulation Configuration ===\n');
% Configure simulation settings independently for this PSA
model = simulation_config(model, ...
    'solver', 'sundials', ...
    'time', 0:1:365, ...
    'abs_tolerance', 1e-12, ...
    'rel_tolerance', 1e-9);

%% Parameter Setup
fprintf('\n=== Parameter Setup ===\n');
params_in = PSA_param_in_PDAC_GVAX;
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
PSA_PRCC(params_in, output_data, output_names, filtered_results, psa_config);

%% Clinical Endpoints
fprintf('\n=== Clinical Endpoints ===\n');
[endpoints, endpoint_metadata] = PSA_calculate_endpoints(results, filtered_results);

%% Save Results
fprintf('\n=== Saving Results ===\n');
save('PSA_results.mat', 'results', 'sim_metadata', 'filtered_results', ...
     'output_data', 'output_names', 'params_in', 'psa_config', ...
     'endpoints', 'endpoint_metadata');

fprintf('\nPSA Complete! Results saved to PSA_results.mat\n');
fprintf('Plausible patients: %d/%d\n', filter_metadata.n_plausible, psa_config.n_patients);
