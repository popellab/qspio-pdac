%% PSA Test Statistic Validation Script
%
% Performs parameter sensitivity analysis using parameter estimates with
% uncertainty, then computes test statistics for model validation.
%
% Workflow:
% 1. Check local cache for results → load and return if found
% 2. Load scenario from test statistics CSV (baseline, treatment, etc.)
% 3. Configure postprocessing (test statistics extraction)
% 4. Run batch execution (local debug mode or HPC)
% 5. Load extracted test statistics from batch output
% 6. Save to cache and display validation summary
%
% Key Features:
% - Uses CSV-defined parameter ranges with uncertainty
% - Extracts test statistics using embedded model output code from CSV
% - Generic postprocessing architecture (no hardcoded application logic)
% - Intelligent caching for fast re-runs
%
% Inputs (configured below):
% - param_csv: Path to parameter estimates CSV
% - test_stats_csv: Path to test statistics CSV with embedded functions
% - n_patients: Number of virtual patients for PSA
% - seed: Random seed for reproducibility
%
% Outputs:
% - params_matrix: NxM matrix of input parameters
% - test_stats_matrix: NxK matrix of test statistics
% - metadata: Parameter names, test stat IDs, units, expected values

clear; close all; sbioreset; startup;

%% Configuration
fprintf('=== Test Statistic Validation PSA Configuration ===\n');

% Random seed for reproducibility
seed = 2025;

% Number of virtual patients
n_patients = 5;

% Parameter estimates CSV (from qsp-metadata-storage aggregation)
param_csv = 'projects/pdac_2025/cache/pdac_quick_estimates_cda00473.csv';

% Test statistics CSV (from qsp-metadata-storage aggregation)
test_stats_csv = 'projects/pdac_2025/cache/PDAC_baseline_no_treatment_test_statistics_24664d08.csv';

fprintf('  Parameter CSV: %s\n', param_csv);
fprintf('  Test statistics CSV: %s\n', test_stats_csv);
fprintf('  Number of patients: %d\n', n_patients);
fprintf('  Random seed: %d\n', seed);

%% Check for cached results
fprintf('\n=== Checking for cached results ===\n');

% Generate cache key from inputs
cache_key = validation_utils('cache_key', param_csv, test_stats_csv, n_patients, seed);
cache_dir = 'projects/pdac_2025/cache/test_stat_validation';
cache_file = fullfile(cache_dir, sprintf('params_and_stats_%s.mat', cache_key));

if exist(cache_file, 'file')
    fprintf('✅ Found cached test statistics, loading...\n');
    fprintf('   Cache file: %s\n', cache_file);
    cached_data = load(cache_file);
    params_matrix = cached_data.params_matrix;
    test_stats_matrix = cached_data.test_stats_matrix;
    metadata = cached_data.metadata;

    fprintf('✅ Loaded cached results\n');
    fprintf('   Parameters: %dx%d\n', size(params_matrix, 1), size(params_matrix, 2));
    fprintf('   Test statistics: %dx%d\n', size(test_stats_matrix, 1), size(test_stats_matrix, 2));

    % Display summary
    validation_utils('display_summary', params_matrix, test_stats_matrix, metadata);
    return;
end

fprintf('No cached results found, proceeding with simulation\n');

%% Model Setup
fprintf('\n=== Model Setup ===\n');
psa_config = PSA_config();
psa_config.n_patients = n_patients;

eval(psa_config.model_script);

%% Load Scenario from Test Statistics CSV
fprintf('\n=== Loading Scenario ===\n');
[scenario, dose_schedule] = scenario_utils(test_stats_csv, model);

fprintf('Scenario: %s\n', scenario.scenario_id);
if ~isempty(scenario.drugs)
    fprintf('  Drugs: %s\n', strjoin(scenario.drugs, ', '));
else
    fprintf('  Treatment: None (baseline)\n');
end

%% Simulation Configuration
fprintf('\n=== Simulation Configuration ===\n');
model = simulation_config(model, ...
    'solver', 'sundials', ...
    'time', scenario.time, ...
    'abs_tolerance', 1e-6, ...
    'rel_tolerance', 1e-9);

%% Parameter Setup from CSV
fprintf('\n=== Parameter Setup from CSV ===\n');
params_in = PSA_param_in_from_csv(param_csv);

% Filter out parameters not in model
fprintf('Filtering parameters to match model...\n');
n_params = length(params_in.names);
keep_mask = false(n_params, 1);

for i = 1:n_params
    param_name = params_in.names{i};
    param_obj = sbioselect(model, 'Type', 'parameter', 'Name', param_name);
    keep_mask(i) = ~isempty(param_obj);

    if ~keep_mask(i)
        params_in = rmfield(params_in, param_name);
    end
end

params_to_keep = params_in.names(keep_mask);
params_removed = params_in.names(~keep_mask);
params_in.names = params_to_keep;

fprintf('  Parameters in model: %d\n', length(params_to_keep));
if ~isempty(params_removed)
    fprintf('  Parameters removed (not in model): %d\n', length(params_removed));
    for i = 1:length(params_removed)
        fprintf('    - %s\n', params_removed{i});
    end
end

% Generate LHS parameter matrix
params_in = PSA_generate_parameters(model, params_in, n_patients, 'seed', seed);
params_matrix = params_in.all;  % Store NxM parameter matrix

fprintf('Generated parameters for %d virtual patients\n', n_patients);
fprintf('  Parameters varied: %d\n', length(params_in.names));

%% Configure Postprocessing
fprintf('\n=== Configuring Postprocessing ===\n');

% Configure test statistics extraction (no metrics extraction)
postproc_config = struct();
postproc_config.test_stats = struct();
postproc_config.test_stats.csv_file = test_stats_csv;  % Path to test statistics CSV

fprintf('  Postprocessing steps: test_stats\n');
fprintf('  Test statistics CSV: %s\n', test_stats_csv);

%% Run Batch Execution
fprintf('\n=== Running Batch Execution ===\n');

% Configure batch processing
batch_config = batch_config();
batch_config.jobs_per_chunk = 20;

% Run batch execution in local debug mode
% dose_schedule created from scenario above
[results, hpc_metadata] = batch_execute(model, params_in, dose_schedule, psa_config, batch_config, ...
    'project_name', 'pdac_2025', 'seed', seed, ...
    'csv_file', param_csv, ...
    'postproc_config', postproc_config, ...
    'local_debug', true);

%% Load Test Statistics from Batch Output
% fprintf('\n=== Loading Test Statistics ===\n');

% % Test statistics were extracted during batch_worker postprocessing
% output_dir = 'projects/pdac_2025/batch_jobs/output';
% test_stats_csv_file = fullfile(output_dir, 'chunk_000_test_stats.csv');
% test_stats_header_file = fullfile(output_dir, 'test_stats_header.txt');

% if exist(test_stats_csv_file, 'file') && exist(test_stats_header_file, 'file')
%     % Load test statistics data
%     test_stats_matrix = readmatrix(test_stats_csv_file);

%     % Load test statistic IDs
%     fid = fopen(test_stats_header_file, 'r');
%     header_line = fgetl(fid);
%     fclose(fid);
%     test_stat_ids = strsplit(header_line, ',');

%     fprintf('✅ Loaded test statistics\n');
%     fprintf('   Test statistics: %dx%d\n', size(test_stats_matrix, 1), size(test_stats_matrix, 2));
%     fprintf('   Test stat IDs: %s\n', strjoin(test_stat_ids, ', '));
% else
%     error('Test statistics output files not found in: %s', output_dir);
% end

% % Load metadata from test_stats CSV
% test_stats_table = readtable(test_stats_csv, 'Delimiter', ',', 'ReadVariableNames', true);
% test_stats_metadata = struct();
% test_stats_metadata.units = cellstr(test_stats_table.units);
% test_stats_metadata.expected_mean = test_stats_table.mean;
% test_stats_metadata.expected_variance = test_stats_table.variance;

% %% Save Results to Cache
% fprintf('\n=== Saving Results to Cache ===\n');

% if ~exist(cache_dir, 'dir')
%     mkdir(cache_dir);
% end

% % Prepare metadata
% metadata = struct();
% metadata.param_names = params_in.names;
% metadata.test_stat_ids = test_stat_ids;
% metadata.test_stat_units = test_stats_metadata.units;
% metadata.test_stat_expected_mean = test_stats_metadata.expected_mean;
% metadata.test_stat_expected_variance = test_stats_metadata.expected_variance;
% metadata.param_csv = param_csv;
% metadata.test_stats_csv = test_stats_csv;
% metadata.n_patients = n_patients;
% metadata.seed = seed;
% metadata.cache_key = cache_key;

% save(cache_file, 'params_matrix', 'test_stats_matrix', 'metadata');
% fprintf('✅ Results saved to: %s\n', cache_file);

% %% Display Validation Summary
% fprintf('\n=== Validation Summary ===\n');
% validation_utils('display_summary', params_matrix, test_stats_matrix, metadata);
