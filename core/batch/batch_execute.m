function [results, metadata] = batch_execute(model, params_in, dose_schedule, config, varargin)
%BATCH_EXECUTE Local debug mode for batch_worker testing
%
% IMPORTANT: For HPC job submission, use Python's qsp_simulator with local_debug=False.
%            Python's HPCJobManager is 5-10 seconds faster (no MATLAB startup).
%            This MATLAB function is for local testing only.
%
% Usage:
%   [results, metadata] = batch_execute(model, params_in, dose_schedule, config, batch_config, ...
%                                       'project_name', 'pdac_2025', ...
%                                       'seed', 2025, ...
%                                       'csv_file', 'path/to/params.csv', ...
%                                       'postproc_config', postproc_config, ...
%                                       'local_debug', true)
%
% Inputs:
%   model              - SimBiology model object
%   params_in          - Parameter structure (not used in local_debug, but kept for compatibility)
%   dose_schedule      - Dose schedule array
%   config             - Configuration structure with fields:
%                        - n_patients: Number of simulations
%                        - model_script: Name of model script
%   batch_config       - Batch configuration structure (jobs_per_chunk)
%
% Optional Name-Value Parameters:
%   'project_name'     - Project name (default: 'default')
%   'seed'             - Random seed for reproducibility
%   'csv_file'         - Path to parameter CSV file (REQUIRED for local_debug)
%   'postproc_config'  - Postprocessing configuration (test_stats extraction)
%   'local_debug'      - true to run locally (default: false)
%
% Outputs:
%   results   - Array of simulation results (simData for each patient)
%   metadata  - Metadata structure with execution info

% Parse optional parameters
p = inputParser;
addParameter(p, 'project_name', 'default', @ischar);
addParameter(p, 'seed', [], @isnumeric);
addParameter(p, 'csv_file', '', @ischar);  % CSV file for parameter regeneration
addParameter(p, 'postproc_config', struct(), @isstruct);  % Postprocessing configuration
addParameter(p, 'local_debug', false, @islogical);  % Run single worker locally for debugging
parse(p, varargin{2:end});

project_name = p.Results.project_name;
batch_config = varargin{1};

% Only local_debug mode is supported
if ~p.Results.local_debug
    error(['batch_execute:hpc_deprecated', ...
           'HPC job submission via MATLAB batch_execute is DEPRECATED.\n', ...
           'For HPC workflows, use Python''s qsp_simulator with local_debug=False.\n', ...
           'For local testing, use local_debug=true.']);
end

fprintf('🐛 Running in LOCAL DEBUG mode\n');
fprintf('   Running single batch_worker instance (array_idx=0)\n\n');
[results, metadata] = run_local_debug(model, params_in, dose_schedule, config, batch_config, ...
    project_name, p.Results.seed, p.Results.csv_file, p.Results.postproc_config);

end

%% Local Debug Mode
function [results, metadata] = run_local_debug(model, params_in, dose_schedule, config, batch_config, project_name, seed, csv_file, postproc_config)
% Run a single batch_worker instance locally for debugging
fprintf('Setting up local debug environment...\n');

% Find repository root (look for startup.m)
current_dir = pwd;
repo_root = current_dir;
while ~exist(fullfile(repo_root, 'startup.m'), 'file') && ~strcmp(repo_root, filesep)
    repo_root = fileparts(repo_root);
end
if ~exist(fullfile(repo_root, 'startup.m'), 'file')
    error('Could not find repository root (startup.m not found). Ensure startup.m is in repo root.');
end

% Create local batch_jobs directory structure (same as HPC expects)
local_base = fullfile(repo_root, 'projects', project_name, 'batch_jobs');
input_dir = fullfile(local_base, 'input');
output_dir = fullfile(local_base, 'output');
scripts_dir = fullfile(local_base, 'scripts');

fprintf('⚠️  WARNING: Using batch_jobs directory (not batch_jobs_local_debug)\n');
fprintf('   This will create/overwrite files in: %s\n', local_base);

% Clean and create directories
if exist(local_base, 'dir')
    try
        rmdir(local_base, 's');
    catch ME
        warning('batch_execute:rmdirFailed', 'Failed to remove existing batch_jobs directory: %s\nAttempting to clean individual subdirectories...', ME.message);
        % Try to clean subdirectories individually
        if exist(input_dir, 'dir'), rmdir(input_dir, 's'); end
        if exist(output_dir, 'dir'), rmdir(output_dir, 's'); end
        if exist(scripts_dir, 'dir'), rmdir(scripts_dir, 's'); end
    end
end
mkdir(input_dir);
mkdir(output_dir);
mkdir(scripts_dir);

fprintf('  Input dir: %s\n', input_dir);
fprintf('  Output dir: %s\n', output_dir);

% Convert csv_file to absolute path if it's relative
if ~isempty(csv_file)
    is_absolute = (csv_file(1) == '/' || csv_file(1) == '\' || ...
                   (length(csv_file) > 1 && csv_file(2) == ':'));
    if ~is_absolute
        csv_file = fullfile(repo_root, csv_file);
    end
end

% Convert test_stats CSV to absolute path if it exists and is relative
if isfield(postproc_config, 'test_stats') && isfield(postproc_config.test_stats, 'csv_file')
    test_csv = postproc_config.test_stats.csv_file;
    is_absolute = (test_csv(1) == '/' || test_csv(1) == '\' || ...
                   (length(test_csv) > 1 && test_csv(2) == ':'));
    if ~is_absolute
        postproc_config.test_stats.csv_file = fullfile(repo_root, test_csv);
    end
end

% Copy parameter CSV
if ~isempty(csv_file)
    fprintf('📤 Copying parameter CSV...\n');
    copyfile(csv_file, fullfile(input_dir, 'params.csv'));
    fprintf('  ✓ Parameter CSV ready\n');
else
    error('CSV file required for local debug mode');
end

% Get model script name from config
model_script = config.model_script;
if isempty(model_script)
    model_script = 'immune_oncology_model_PDAC';  % Default
end

% Handle test statistics
if isfield(postproc_config, 'test_stats') && isfield(postproc_config.test_stats, 'csv_file')
    test_stats_csv = postproc_config.test_stats.csv_file;
    fprintf('📤 Preparing test statistics...\n');

    % Copy test stats CSV
    copyfile(test_stats_csv, fullfile(input_dir, 'test_stats.csv'));

    % Extract test statistic functions from CSV
    test_stats_table = readtable(test_stats_csv);
    n_functions = 0;

    if ~ismember('model_output_code', test_stats_table.Properties.VariableNames)
        error('Test statistics CSV missing required column: model_output_code');
    end

    for i = 1:height(test_stats_table)
        test_stat_id = test_stats_table.test_statistic_id{i};
        func_code = test_stats_table.model_output_code{i};

        % Write function to file
        func_file = fullfile(input_dir, sprintf('test_stat_%s.m', test_stat_id));
        fid = fopen(func_file, 'w');
        fprintf(fid, '%s', func_code);
        fclose(fid);
        n_functions = n_functions + 1;
    end

    fprintf('  ✓ Test statistics ready: CSV + %d function files\n', n_functions);
else
    error('Test statistics CSV required in postproc_config');
end

% Create JSON job configuration (for batch_worker.m)
fprintf('📝 Creating job configuration (JSON)...\n');
job_config = struct();
job_config.project_name = project_name;
job_config.n_simulations = config.n_patients;
job_config.seed = seed;
job_config.jobs_per_chunk = batch_config.jobs_per_chunk;
job_config.model_script = model_script;
job_config.test_stats_csv = fullfile('projects', project_name, 'batch_jobs', 'input', 'test_stats.csv');
job_config.param_csv = fullfile('projects', project_name, 'batch_jobs', 'input', 'params.csv');

% Write JSON config
job_config_file = fullfile(input_dir, 'job_config.json');
fid = fopen(job_config_file, 'w');
fprintf(fid, '%s', jsonencode(job_config));
fclose(fid);
fprintf('  ✓ Job configuration ready\n');

% Also extract model config for compatibility (dose schedule, sim config)
fprintf('📝 Extracting model configuration...\n');
model_config = extract_model_config(model, config, project_name, dose_schedule, postproc_config);
model_file = fullfile(input_dir, 'model_config.mat');
save(model_file, '-struct', 'model_config');
fprintf('  ✓ Model config saved (for dose schedule and sim settings)\n');

% Generate minimal debug launcher
fprintf('Generating debug launcher...\n');
debug_script_file = fullfile(scripts_dir, 'debug_worker.m');
fid = fopen(debug_script_file, 'w');
fprintf(fid, '%% Debug script for batch_worker\n');
fprintf(fid, '%% Sets up local environment and calls batch_worker directly\n');
fprintf(fid, '%%\n');
fprintf(fid, '%% This ensures debug mode uses EXACTLY the same code path as production.\n');
fprintf(fid, '%% To debug: run this script, which will call batch_worker(''%s'')\n', project_name);
fprintf(fid, '%%\n');
fprintf(fid, '%% NOTE: batch_worker calls startup internally, so we don''t need to call it here\n\n');
fprintf(fid, 'batch_worker(''%s'');\n', project_name);
fprintf(fid, '\n%% After successful run, results are in:\n');
fprintf(fid, 'fprintf(''   projects/%s/batch_jobs/output/chunk_000_results.mat\\n'');\n', project_name);
fprintf(fid, 'fprintf(''   projects/%s/batch_jobs/output/chunk_000_test_stats.csv\\n'');\n', project_name);
fclose(fid);
fprintf('  ✓ Debug launcher saved: %s\n', debug_script_file);

% Run batch_worker with array_idx = 0
fprintf('🔧 Running batch_worker (array_idx=0)...\n\n');
old_dir = pwd;
try
    % Set SLURM environment variables for batch_worker
    setenv('SLURM_ARRAY_TASK_ID', '0');
    setenv('SLURM_JOB_ID', 'local_debug');
    setenv('SLURMD_NODENAME', 'localhost');

    % Run worker
    batch_worker(project_name);

    % Load results
    fprintf('\n📊 Loading results...\n');
    results_file = fullfile(output_dir, 'chunk_000_results.mat');

    if exist(results_file, 'file')
        loaded = load(results_file);
        results = loaded.chunk_results;
        metadata = struct();
        metadata.execution_mode = 'local_debug';
        metadata.n_patients = length(results);
        fprintf('✅ Successfully loaded %d patient results\n', metadata.n_patients);
    else
        error('Results file not found: %s', results_file);
    end

catch ME
    cd(old_dir);
    rethrow(ME);
end

cd(old_dir);
end

%% Helper Functions
function model_config = extract_model_config(model, config, project_name, dose_schedule, postproc_config)
% Extract model configuration for batch_worker
model_config = struct();
model_config.config = config;
model_config.project_name = project_name;

% Save dose schedule
if nargin >= 4 && ~isempty(dose_schedule)
    model_config.dose_schedule = dose_schedule;
else
    model_config.dose_schedule = [];
end

% Save postprocessing configuration
if nargin >= 5 && ~isempty(postproc_config)
    model_config.postproc_config = postproc_config;
else
    model_config.postproc_config = struct();
end

% Extract simulation settings
try
    cs = getconfigset(model);
    if ~isempty(cs)
        model_config.sim_config = struct();
        model_config.sim_config.solver = char(cs.SolverType);
        model_config.sim_config.abs_tolerance = cs.SolverOptions.AbsoluteTolerance;
        model_config.sim_config.rel_tolerance = cs.SolverOptions.RelativeTolerance;
        model_config.sim_config.start_time = cs.StartTime;
        model_config.sim_config.stop_time = cs.StopTime;
        model_config.sim_config.time_units = char(cs.TimeUnits);
    end
catch
    model_config.sim_config = [];
end
end
