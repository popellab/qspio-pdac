function [params_matrix, observables_matrix, metadata] = run_sbi_prior_simulations(sbi_priors_csv, test_stats_csv, n_simulations, varargin)
%RUN_SBI_PRIOR_SIMULATIONS Generate simulations from SBI prior distributions
%
%   [params_matrix, observables_matrix, metadata] = run_sbi_prior_simulations(
%       sbi_priors_csv, test_stats_csv, n_simulations, ...)
%
%   Generates simulations from SBI prior distributions for simulation-based
%   inference workflows. This function samples parameters from wide prior
%   distributions and runs the model to generate a dataset of (parameter, observation)
%   pairs for training neural density estimators.
%
%   Inputs:
%       sbi_priors_csv: Path to SBI priors CSV (from generate_sbi_priors.py or samples CSV)
%       test_stats_csv: Path to test statistics CSV with embedded functions
%       n_simulations: Number of simulations to generate from prior
%
%   Optional Parameters (Name-Value pairs):
%       'seed' - Random seed for reproducibility (default: 2025)
%       'model_script' - Model script name (default: from ensemble_config)
%       'local_debug' - Run locally vs HPC (default: true)
%       'cache_dir' - Cache directory (default: 'projects/pdac_2025/cache/sbi_prior_simulations')
%       'use_cache' - Whether to use cached results (default: true)
%       'jobs_per_chunk' - Number of jobs per HPC array task (default: 20)
%
%   Outputs:
%       params_matrix: NxM matrix of input parameters sampled from priors
%       observables_matrix: NxK matrix of model outputs (test statistics, etc.)
%       metadata: Struct with parameter names, observable IDs, units, prior distributions
%
%   Workflow:
%       1. Check local cache for results → load and return if found
%       2. Load SBI prior distributions from CSV
%       3. Load scenario from test statistics CSV (baseline, treatment, etc.)
%       4. Configure postprocessing (test statistics or other observables extraction)
%       5. Run batch execution (local debug mode or HPC)
%       6. Load extracted observables from batch output
%       7. Save to cache for SBI training
%
%   Example:
%       [theta, x, meta] = run_sbi_prior_simulations(...
%           'cache/pdac_sbi_samples.csv', ...
%           'cache/test_stats.csv', ...
%           100, ...
%           'seed', 42, ...
%           'local_debug', true);

% Parse optional inputs
p = inputParser;
addParameter(p, 'seed', 2025, @isnumeric);
addParameter(p, 'model_script', '', @ischar);
addParameter(p, 'local_debug', true, @islogical);
addParameter(p, 'cache_dir', 'projects/pdac_2025/cache/sbi_prior_simulations', @ischar);
addParameter(p, 'use_cache', true, @islogical);
addParameter(p, 'jobs_per_chunk', 20, @isnumeric);
parse(p, varargin{:});

seed = p.Results.seed;
model_script = p.Results.model_script;
local_debug = p.Results.local_debug;
cache_dir = p.Results.cache_dir;
use_cache = p.Results.use_cache;
jobs_per_chunk = p.Results.jobs_per_chunk;

%% Configuration
fprintf('=== SBI Prior Simulation Configuration ===\n');
fprintf('  SBI priors CSV: %s\n', sbi_priors_csv);
fprintf('  Observables CSV: %s\n', test_stats_csv);
fprintf('  Number of simulations: %d\n', n_simulations);
fprintf('  Random seed: %d\n', seed);
fprintf('  Local debug mode: %s\n', string(local_debug));

%% Check for cached results
if use_cache
    fprintf('\n=== Checking for cached results ===\n');

    % Generate cache key from inputs
    cache_key = validation_utils('cache_key', sbi_priors_csv, test_stats_csv, n_simulations, seed);
    cache_file = fullfile(cache_dir, sprintf('sbi_prior_sims_%s.mat', cache_key));

    if exist(cache_file, 'file')
        fprintf('✅ Found cached simulations, loading...\n');
        fprintf('   Cache file: %s\n', cache_file);
        cached_data = load(cache_file);
        params_matrix = cached_data.params_matrix;
        observables_matrix = cached_data.observables_matrix;
        metadata = cached_data.metadata;

        fprintf('✅ Loaded cached results\n');
        fprintf('   Parameters: %dx%d\n', size(params_matrix, 1), size(params_matrix, 2));
        fprintf('   Observables: %dx%d\n', size(observables_matrix, 1), size(observables_matrix, 2));
        return;
    end

    fprintf('No cached results found, proceeding with simulation\n');
end

%% Model Setup
fprintf('\n=== Model Setup ===\n');
ens_config = ensemble_config();
ens_config.n_patients = n_simulations;

% Use provided model script or default from config
if ~isempty(model_script)
    ens_config.model_script = model_script;
end

eval(ens_config.model_script);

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

%% Parameter Setup from SBI Priors CSV
fprintf('\n=== Parameter Setup from SBI Priors CSV ===\n');

% Detect CSV type: parameter samples vs distributions
% Check if it looks like a samples CSV by peeking at the header
fid = fopen(sbi_priors_csv, 'r');
header_line = fgetl(fid);
fclose(fid);

is_samples_csv = ~contains(header_line, 'distribution') && ...
                 ~contains(header_line, 'dist_param1') && ...
                 ~contains(header_line, 'expected_value');

if is_samples_csv
    fprintf('Detected parameter samples CSV (from Python)\n');
    params_in = load_parameter_samples_csv(sbi_priors_csv);
    params_matrix = params_in.all;
else
    fprintf('Detected prior distributions CSV\n');
    params_in = load_sbi_priors_csv(sbi_priors_csv);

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

    % Generate LHS parameter matrix from priors
    fprintf('Generating parameter samples from prior distributions\n');
    params_in = generate_parameter_samples(model, params_in, n_simulations, 'seed', seed);
    params_matrix = params_in.all;
    fprintf('  Generated %d parameter samples from SBI priors\n', n_simulations);
end

fprintf('  Parameters varied: %d\n', length(params_in.names));

% Store prior metadata for later
param_distributions = cell(length(params_in.names), 1);
param_dist_param1 = zeros(length(params_in.names), 1);
param_dist_param2 = zeros(length(params_in.names), 1);
for i = 1:length(params_in.names)
    pname = params_in.names{i};
    if isfield(params_in.(pname), 'Distribution')
        param_distributions{i} = params_in.(pname).Distribution;
        if strcmp(params_in.(pname).Sampling, 'lognormal') || strcmp(params_in.(pname).Sampling, 'normal')
            param_dist_param1(i) = params_in.(pname).Median;
            param_dist_param2(i) = params_in.(pname).Sigma;
        else
            param_dist_param1(i) = params_in.(pname).LowerBound;
            param_dist_param2(i) = params_in.(pname).UpperBound;
        end
    else
        % For pre-sampled parameters, we don't have distribution info
        param_distributions{i} = 'unknown';
        param_dist_param1(i) = NaN;
        param_dist_param2(i) = NaN;
    end
end

%% Configure Postprocessing
fprintf('\n=== Configuring Postprocessing ===\n');

% Configure observables extraction (test statistics in this case)
postproc_config = struct();
postproc_config.test_stats = struct();
postproc_config.test_stats.csv_file = test_stats_csv;  % Path to test statistics CSV

fprintf('  Postprocessing steps: test_stats (observables extraction)\n');
fprintf('  Observables CSV: %s\n', test_stats_csv);

%% Run Batch Execution
fprintf('\n=== Running Batch Execution ===\n');

% Configure batch processing
batch_config = batch_config();
batch_config.jobs_per_chunk = jobs_per_chunk;

fprintf('Batch configuration:\n');
fprintf('  Jobs per chunk: %d\n', jobs_per_chunk);

% Run batch execution
[results, hpc_metadata] = batch_execute(model, params_in, dose_schedule, ens_config, batch_config, ...
    'project_name', 'pdac_2025', 'seed', seed, ...
    'csv_file', sbi_priors_csv, ...
    'postproc_config', postproc_config, ...
    'local_debug', local_debug);

%% Load Observables from Batch Output
fprintf('\n=== Loading Observables ===\n');

% Observables were extracted during batch_worker postprocessing
output_dir = 'projects/pdac_2025/batch_jobs/output';
observables_csv_file = fullfile(output_dir, 'chunk_000_test_stats.csv');
observables_header_file = fullfile(output_dir, 'test_stats_header.txt');

if exist(observables_csv_file, 'file') && exist(observables_header_file, 'file')
    % Load observables data
    observables_matrix = readmatrix(observables_csv_file);

    % Load observable IDs
    fid = fopen(observables_header_file, 'r');
    header_line = fgetl(fid);
    fclose(fid);
    observable_ids = strsplit(header_line, ',');

    fprintf('✅ Loaded observables\n');
    fprintf('   Observables: %dx%d\n', size(observables_matrix, 1), size(observables_matrix, 2));
    fprintf('   Observable IDs: %s\n', strjoin(observable_ids, ', '));
else
    error('Observables output files not found in: %s', output_dir);
end

% Load metadata from observables CSV
observables_table = readtable(test_stats_csv, 'Delimiter', ',', 'ReadVariableNames', true);
observables_metadata = struct();
observables_metadata.units = cellstr(observables_table.units);

%% Save Results to Cache
if use_cache
    fprintf('\n=== Saving Results to Cache ===\n');

    if ~exist(cache_dir, 'dir')
        mkdir(cache_dir);
    end

    % Prepare metadata for SBI
    metadata = struct();
    metadata.param_names = params_in.names;
    metadata.param_distributions = param_distributions;
    metadata.param_dist_param1 = param_dist_param1;
    metadata.param_dist_param2 = param_dist_param2;
    metadata.observable_ids = observable_ids;
    metadata.observable_units = observables_metadata.units;
    metadata.sbi_priors_csv = sbi_priors_csv;
    metadata.test_stats_csv = test_stats_csv;
    metadata.n_simulations = n_simulations;
    metadata.seed = seed;
    metadata.cache_key = cache_key;

    save(cache_file, 'params_matrix', 'observables_matrix', 'metadata');
    fprintf('✅ Results saved to: %s\n', cache_file);
else
    % Still prepare metadata even if not caching
    metadata = struct();
    metadata.param_names = params_in.names;
    metadata.param_distributions = param_distributions;
    metadata.param_dist_param1 = param_dist_param1;
    metadata.param_dist_param2 = param_dist_param2;
    metadata.observable_ids = observable_ids;
    metadata.observable_units = observables_metadata.units;
    metadata.sbi_priors_csv = sbi_priors_csv;
    metadata.test_stats_csv = test_stats_csv;
    metadata.n_simulations = n_simulations;
    metadata.seed = seed;
end

%% Display Summary
fprintf('\n=== SBI Prior Simulation Summary ===\n');
fprintf('Parameters sampled: %d\n', size(params_matrix, 2));
fprintf('Simulations: %d\n', size(params_matrix, 1));
fprintf('Observables extracted: %d\n', size(observables_matrix, 2));

fprintf('\nParameter priors:\n');
for i = 1:length(metadata.param_names)
    if ~isnan(metadata.param_dist_param1(i))
        fprintf('  %s: %s(μ=%.2f, σ=%.2f)\n', ...
            metadata.param_names{i}, ...
            metadata.param_distributions{i}, ...
            metadata.param_dist_param1(i), ...
            metadata.param_dist_param2(i));
    else
        fprintf('  %s: sampled\n', metadata.param_names{i});
    end
end

fprintf('\nObservables:\n');
for i = 1:length(observable_ids)
    fprintf('  %s [%s]\n', observable_ids{i}, observables_metadata.units{i});
end

fprintf('\n✅ SBI prior simulation complete!\n');

end
