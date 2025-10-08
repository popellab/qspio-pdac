function [results, metadata] = batch_execute(model_or_command, params_in, dose_schedule_or_state, config, varargin)
%BATCH_EXECUTE Simplified SSH-only async SLURM batch processing
%
% Main execution modes:
%   [results, metadata] = batch_execute(model, params_in, dose_schedule, config, batch_config)
%   [results, metadata] = batch_execute('collect_results', state_file)
%
% Assumptions:
%   - Always uses SSH for remote cluster access
%   - Always runs in async mode (submit jobs and return immediately)
%   - Simplified error handling and configuration

% Handle command mode (result collection only)
if ischar(model_or_command)
    if strcmp(model_or_command, 'collect_results')
        % Default: download metrics only (fast)
        download_full = false;
        if nargin >= 3 && ~isempty(dose_schedule_or_state)
            download_full = dose_schedule_or_state; % dose_schedule_or_state is download_full flag
        end
        [results, metadata] = collect_job_results(params_in, download_full); % params_in is state_file
        return;
    elseif strcmp(model_or_command, 'download_full')
        % Helper: download full results
        [results, metadata] = collect_job_results(params_in, true); % params_in is state_file
        return;
    else
        error('Unknown command: %s. Use ''collect_results'' or ''download_full''.', model_or_command);
    end
end

% Parse execution inputs
model = model_or_command;
dose_schedule = dose_schedule_or_state;
batch_config = varargin{1};

% Parse optional parameters
p = inputParser;
addParameter(p, 'project_name', 'default', @ischar);
addParameter(p, 'seed', [], @isnumeric);
addParameter(p, 'csv_file', '', @ischar);  % CSV file for parameter regeneration
addParameter(p, 'postproc_config', struct(), @isstruct);  % Postprocessing configuration
addParameter(p, 'local_debug', false, @islogical);  % Run single worker locally for debugging
parse(p, varargin{2:end});

project_name = p.Results.project_name;
cache_key = generate_cache_key(params_in, config, p.Results.seed, dose_schedule, model);

% Handle local debug mode
if p.Results.local_debug
    fprintf('🐛 Running in LOCAL DEBUG mode\n');
    fprintf('   Running single batch_worker instance (array_idx=0)\n\n');
    [results, metadata] = run_local_debug(model, params_in, dose_schedule, config, batch_config, ...
        project_name, p.Results.seed, p.Results.csv_file, p.Results.postproc_config);
    return;
end

% Check cache first - both results and metadata
cache_file = get_cache_file(project_name, cache_key);
cache_metadata_file = strrep(cache_file, '.mat', '_metadata.mat');

if exist(cache_file, 'file')
    % Results already collected
    fprintf('🔄 Loading cached results...\n');
    cached_data = load(cache_file);
    results = cached_data.results;
    metadata = cached_data.metadata;
    metadata.cache_loaded = true;
    return;
elseif exist(cache_metadata_file, 'file')
    % Jobs already submitted but not yet collected
    fprintf('🔄 Jobs already submitted for this configuration...\n');
    cached_metadata = load(cache_metadata_file);
    results = [];
    metadata = cached_metadata.metadata;
    metadata.cache_loaded = false;
    
    fprintf('✅ Using existing job submission\n');
    fprintf('   State file: %s\n', metadata.state_file);
    fprintf('   Job IDs: %s\n', strjoin(metadata.job_ids, ', '));
    fprintf('   Collect results when ready: batch_execute(''collect_results'', ''%s'')\n', metadata.state_file);
    return;
end

% Test SSH connection
if ~test_ssh_connection(batch_config)
    error('SSH connection failed');
end

% Set up directories and submit jobs
fprintf('🚀 Submitting %d patients in %d jobs...\n', config.n_patients, ...
    ceil(config.n_patients / batch_config.jobs_per_chunk));

job_metadata = submit_batch_jobs(model, params_in, dose_schedule, config, batch_config, project_name, p.Results.seed, p.Results.csv_file, p.Results.postproc_config);
state_file = save_job_state(job_metadata, batch_config, config, params_in, cache_file, project_name, p.Results.seed, dose_schedule, model);

% Return async metadata
results = [];
metadata = struct();
metadata.execution_mode = 'ssh_async';
metadata.state_file = state_file;
metadata.job_ids = job_metadata.job_ids;  % Keep as cell array

% Cache metadata immediately so it survives MATLAB session restarts
cache_metadata_file = strrep(cache_file, '.mat', '_metadata.mat');
save(cache_metadata_file, 'metadata', 'state_file');

fprintf('✅ Jobs submitted in async mode\n');
fprintf('   Metadata cached for session recovery\n');
fprintf('   State file: %s\n', state_file);
fprintf('   Job IDs: %s\n', strjoin(metadata.job_ids, ', '));
fprintf('   Collect results when ready: batch_execute(''collect_results'', ''%s'')\n', state_file);

end

%% Job Submission
function job_metadata = submit_batch_jobs(model, params_in, dose_schedule, config, batch_config, project_name, seed, csv_file, postproc_config)

n_patients = config.n_patients;
jobs_per_chunk = batch_config.jobs_per_chunk;
n_jobs = ceil(n_patients / jobs_per_chunk);

% Sync entire codebase to HPC (respecting .gitignore)
% Set batch_config.skip_sync = true to skip for testing
if ~isfield(batch_config, 'skip_sync') || ~batch_config.skip_sync
    sync_codebase_to_hpc(batch_config);
else
    fprintf('⚠️  Skipping codebase sync (skip_sync = true)\n');
end

% Set up remote directories
setup_remote_directories(batch_config, project_name);

% Prepare and upload model configuration (including dose schedule and postproc_config)
model_config = extract_model_config(model, config, project_name, dose_schedule, postproc_config);
local_model_file = fullfile(tempdir, 'model_config.mat');
save(local_model_file, '-struct', 'model_config');
ssh_upload_file(batch_config, local_model_file, get_remote_input_dir(batch_config, project_name));
delete(local_model_file);

% Generate and upload PSA parameter setup script
if ~isempty(csv_file)
    fprintf('📝 Generating PSA parameter setup script (CSV-based)...\n');
    psa_setup_script = generate_psa_setup_script_csv(csv_file, seed, n_patients, jobs_per_chunk);
else
    fprintf('📝 Generating PSA parameter setup script (params_in-based)...\n');
    psa_setup_script = generate_psa_setup_script_manual(params_in, seed, n_patients, jobs_per_chunk);
end
upload_psa_setup_script(psa_setup_script, batch_config, project_name);

% Submit single SLURM array job (replaces loop of individual jobs)
fprintf('📤 Submitting SLURM array job with %d tasks...\n', n_jobs);
job_id = submit_slurm_array_job(n_jobs, batch_config, project_name);

% Initialize job metadata (single array job instead of multiple jobs)
job_metadata = struct();
job_metadata.n_jobs = n_jobs;
job_metadata.array_job_id = job_id;
job_metadata.job_ids = {job_id};  % Keep as cell for compatibility

fprintf('  ✓ Array job submitted (ID: %s, %d tasks, %d patients)\n', ...
    job_id, n_jobs, n_patients);

end

function setup_remote_directories(batch_config, project_name)
% Create necessary directories on remote cluster
remote_base = fullfile(batch_config.remote_project_path, 'projects', project_name, 'batch_jobs');
dirs = {'input', 'output', 'scripts', 'logs'};

for i = 1:length(dirs)
    remote_dir = fullfile(remote_base, dirs{i});
    ssh_exec(batch_config, sprintf('mkdir -p "%s"', remote_dir));
end
end

function upload_worker_file(batch_config)
% Upload updated batch_worker.m to remote cluster
worker_file = fullfile('core', 'batch', 'batch_worker.m');
if exist(worker_file, 'file')
    remote_core_batch = fullfile(batch_config.remote_project_path, 'core', 'batch');
    ssh_exec(batch_config, sprintf('mkdir -p "%s"', remote_core_batch));
    ssh_upload_file(batch_config, worker_file, remote_core_batch);
    fprintf('✅ Updated batch_worker.m uploaded to cluster\n');
else
    warning('batch_worker.m not found locally - cluster may have outdated version');
end
end

function script_content = generate_psa_setup_script_csv(csv_file, seed, n_patients, jobs_per_chunk)
% Generate PSA parameter setup script for CSV-based parameters
script_content = sprintf(['%%%% PSA Parameter Setup Script\n' ...
    '%%%% Auto-generated by batch_execute.m\n\n' ...
    'seed = %d;\n' ...
    'n_patients = %d;\n' ...
    'jobs_per_chunk = %d;\n' ...
    'param_csv_file = ''%s'';\n'], ...
    seed, n_patients, jobs_per_chunk, csv_file);
end

function script_content = generate_psa_setup_script_manual(params_in, seed, n_patients, jobs_per_chunk)
% Generate PSA parameter setup script for manual params_in structure
% Serialize params_in metadata for regeneration
script_content = sprintf(['%%%% PSA Parameter Setup Script\n' ...
    '%%%% Auto-generated by batch_execute.m\n\n' ...
    'seed = %d;\n' ...
    'n_patients = %d;\n' ...
    'jobs_per_chunk = %d;\n' ...
    'param_source_type = ''manual'';\n\n' ...
    '%%%% Parameter metadata\n' ...
    'param_names = {'], seed, n_patients, jobs_per_chunk);

% Add parameter names
for i = 1:length(params_in.names)
    if i > 1
        script_content = [script_content ', '];
    end
    script_content = [script_content sprintf('''%s''', params_in.names{i})];
end
script_content = [script_content '};\n\n'];

% Add parameter bounds and sampling type
script_content = [script_content 'params_in = struct();\n'];
script_content = [script_content 'params_in.names = param_names;\n\n'];

for i = 1:length(params_in.names)
    param_name = params_in.names{i};
    param_data = params_in.(param_name);
    script_content = [script_content sprintf(['params_in.%s.LowerBound = %.15g;\n' ...
        'params_in.%s.UpperBound = %.15g;\n' ...
        'params_in.%s.Sampling = ''%s'';\n\n'], ...
        param_name, param_data.LowerBound, ...
        param_name, param_data.UpperBound, ...
        param_name, param_data.Sampling)];
end
end

function upload_psa_setup_script(script_content, batch_config, project_name)
% Upload PSA parameter setup script to remote cluster
local_file = fullfile(tempdir, 'psa_params_setup.m');
fid = fopen(local_file, 'w');
fprintf(fid, '%s', script_content);
fclose(fid);

remote_input_dir = get_remote_input_dir(batch_config, project_name);
ssh_upload_file(batch_config, local_file, remote_input_dir);
delete(local_file);
fprintf('✅ PSA parameter setup script uploaded\n');
end

function job_id = submit_slurm_array_job(n_jobs, batch_config, project_name)
% Submit SLURM array job
script_content = generate_slurm_array_script(n_jobs, batch_config, project_name);

% Create script locally and upload
local_script = fullfile(tempdir, 'psa_array_job.sh');
fid = fopen(local_script, 'w');
fprintf(fid, '%s', script_content);
fclose(fid);

% Upload and submit
remote_script_dir = get_remote_script_dir(batch_config, project_name);
ssh_upload_file(batch_config, local_script, remote_script_dir);
delete(local_script);

remote_script = fullfile(remote_script_dir, 'psa_array_job.sh');
[status, output] = ssh_exec(batch_config, sprintf('sbatch "%s"', remote_script));

% Extract job ID
if status == 0
    job_id_match = regexp(output, 'Submitted batch job (\d+)', 'tokens');
    if ~isempty(job_id_match)
        job_id = job_id_match{1}{1};
    else
        job_id = '';
    end
else
    fprintf('⚠️  Array job submission failed: %s\n', output);
    job_id = '';
end
end

function script_content = generate_slurm_array_script(n_jobs, batch_config, project_name)
% Generate SLURM array job script
project_path = batch_config.remote_project_path;
log_dir = get_remote_log_dir(batch_config, project_name);

script_content = sprintf(['#!/bin/bash\n' ...
    '#SBATCH --job-name=psa_array\n' ...
    '#SBATCH --partition=%s\n' ...
    '#SBATCH --time=%s\n' ...
    '#SBATCH --mem=%s\n' ...
    '#SBATCH --array=0-%d\n' ...
    '#SBATCH --output=%s\n' ...
    '#SBATCH --error=%s\n' ...
    '\n' ...
    'echo "Starting PSA array job at $(date)"\n' ...
    'echo "Array task ID: $SLURM_ARRAY_TASK_ID"\n' ...
    'echo "Job ID: $SLURM_JOB_ID"\n' ...
    'module load %s\n' ...
    'cd "%s"\n' ...
    'matlab -nodisplay -nodesktop -nosplash -r "batch_worker(''%s''); exit"\n' ...
    'echo "Job completed at $(date)"\n'], ...
    batch_config.partition, batch_config.time_limit, batch_config.memory_per_job, ...
    n_jobs - 1, ...  % array indices are 0-based
    fullfile(log_dir, 'psa_array_%A_%a.out'), ...
    fullfile(log_dir, 'psa_array_%A_%a.err'), ...
    batch_config.matlab_module, project_path, project_name);
end

function job_id = submit_slurm_job(job_idx, batch_config, project_name)
% Generate and submit SLURM script
job_name = sprintf('psa_%03d', job_idx);
script_content = generate_slurm_script(job_name, job_idx, batch_config, project_name);

% Create script locally and upload
local_script = fullfile(tempdir, sprintf('%s.sh', job_name));
fid = fopen(local_script, 'w');
fprintf(fid, '%s', script_content);
fclose(fid);

% Upload and submit
remote_script_dir = get_remote_script_dir(batch_config, project_name);
ssh_upload_file(batch_config, local_script, remote_script_dir);
delete(local_script);

remote_script = fullfile(remote_script_dir, sprintf('%s.sh', job_name));
[status, output] = ssh_exec(batch_config, sprintf('sbatch "%s"', remote_script));

% Extract job ID
if status == 0
    job_id_match = regexp(output, 'Submitted batch job (\d+)', 'tokens');
    if ~isempty(job_id_match)
        job_id = job_id_match{1}{1};
    else
        job_id = '';
    end
else
    fprintf('⚠️  Job submission failed: %s\n', output);
    job_id = '';
end
end

function script_content = generate_slurm_script(job_name, job_idx, batch_config, project_name)
% Generate SLURM script content
project_path = batch_config.remote_project_path;
log_dir = get_remote_log_dir(batch_config, project_name);

script_content = sprintf(['#!/bin/bash\n' ...
    '#SBATCH --job-name=%s\n' ...
    '#SBATCH --partition=%s\n' ...
    '#SBATCH --time=%s\n' ...
    '#SBATCH --mem=%s\n' ...
    '#SBATCH --output=%s\n' ...
    '#SBATCH --error=%s\n' ...
    '\n' ...
    'echo "Starting PSA job at $(date)"\n' ...
    'echo "Job ID: $SLURM_JOB_ID"\n' ...
    'module load %s\n' ...
    'cd "%s"\n' ...
    'matlab -nodisplay -nodesktop -nosplash -r "batch_worker(''chunk_%03d.mat'', ''%s''); exit"\n' ...
    'echo "Job completed at $(date)"\n'], ...
    job_name, batch_config.partition, batch_config.time_limit, batch_config.memory_per_job, ...
    fullfile(log_dir, sprintf('%s_%%j.out', job_name)), ...
    fullfile(log_dir, sprintf('%s_%%j.err', job_name)), ...
    batch_config.matlab_module, project_path, job_idx, project_name);
end

%% Result Collection
function [results, metadata] = collect_job_results(state_file, download_full)
if ~exist(state_file, 'file')
    error('State file not found: %s', state_file);
end

if nargin < 2
    download_full = false; % Default: download metrics only
end

job_state = load(state_file);
job_state = job_state.job_state;

% Combine chunks remotely on HPC before downloading
fprintf('🔗 Combining chunks on HPC...\n');
combine_chunks_remotely(job_state, download_full);

% Download combined results
if download_full
    fprintf('📥 Downloading combined full results (SimData)...\n');
else
    fprintf('📥 Downloading combined metrics (fast)...\n');
end
[results, metadata] = download_combined_file(job_state, download_full);

% Save to cache
if ~isempty(results)
    save_results_cache(job_state.cache_file, results, metadata, job_state.params_in, job_state.config);
end

% Clean up state file
delete(state_file);
fprintf('🧹 Job state cleaned up\n');
end

function combine_chunks_remotely(job_state, download_full)
% Combine chunk files on HPC using simple shell commands
if nargin < 2
    download_full = false;
end

remote_output_dir = get_remote_output_dir(job_state.batch_config, job_state.project_name);

if download_full
    % For full results, use MATLAB (no choice)
    error('Full results download not yet supported with CSV combining. Use metrics only.');
else
    % For metrics, combine CSV files with shell commands (fast!)
    fprintf('   Combining CSV chunks on HPC...\n');

    % Combine all metric CSV files
    combine_cmd = sprintf('cd "%s" && cat chunk_*_metrics.csv > combined_metrics.csv', remote_output_dir);
    [status, ~] = ssh_exec(job_state.batch_config, combine_cmd);

    if status ~= 0
        error('Failed to combine metric CSV files');
    end

    % Combine all status CSV files
    status_cmd = sprintf('cd "%s" && cat chunk_*_status.csv > combined_status.csv', remote_output_dir);
    [status2, ~] = ssh_exec(job_state.batch_config, status_cmd);

    if status2 ~= 0
        error('Failed to combine status CSV files');
    end

    fprintf('   ✅ CSV chunks combined successfully\n');
end
end

function [results, metadata] = download_combined_file(job_state, download_full)
% Download single combined file from HPC
if nargin < 2
    download_full = false;
end

remote_output_dir = get_remote_output_dir(job_state.batch_config, job_state.project_name);

if download_full
    error('Full results download not yet supported with CSV format. Use metrics only.');
end

% Download CSV files
temp_dir = fullfile(tempdir, 'batch_results');
if exist(temp_dir, 'dir'), rmdir(temp_dir, 's'); end
mkdir(temp_dir);

fprintf('   Downloading combined CSV files...\n');

% Download metrics CSV
metrics_file = fullfile(remote_output_dir, 'combined_metrics.csv');
ssh_download_file(job_state.batch_config, metrics_file, temp_dir);

% Download status CSV
status_file = fullfile(remote_output_dir, 'combined_status.csv');
ssh_download_file(job_state.batch_config, status_file, temp_dir);

% Download header
header_file = fullfile(remote_output_dir, 'metrics_header.txt');
ssh_download_file(job_state.batch_config, header_file, temp_dir);

% Load data
fprintf('   Loading CSV data...\n');
results = readmatrix(fullfile(temp_dir, 'combined_metrics.csv'));
status_vec = readmatrix(fullfile(temp_dir, 'combined_status.csv'));

% Read header
fid = fopen(fullfile(temp_dir, 'metrics_header.txt'), 'r');
header_line = fgetl(fid);
fclose(fid);
output_names = strsplit(header_line, ',');

% Build metadata
metadata = struct();
metadata.status = status_vec;
metadata.n_patients = size(results, 1);
metadata.download_type = 'metrics';
metadata.output_names = output_names;

% Summary statistics
metadata.summary = struct();
metadata.summary.n_success = sum(status_vec == 1);
metadata.summary.n_failed_ic = sum(status_vec == 0);
metadata.summary.n_failed_sim = sum(status_vec == -1);

% Clean up
rmdir(temp_dir, 's');

fprintf('   ✅ Downloaded %d patient results × %d metrics\n', metadata.n_patients, length(output_names));
end

%% Utility Functions
function cache_key = generate_cache_key(params_in, config, seed, dose_schedule, model)
key_parts = {sprintf('n%d', config.n_patients)};
if ~isempty(seed)
    key_parts{end+1} = sprintf('s%d', seed);
end
if isfield(params_in, 'all') && ~isempty(params_in.all)
    checksum = round(1000 * sum(params_in.all(:)));
    key_parts{end+1} = sprintf('p%d', checksum);
end

% Add dose schedule checksum
if ~isempty(dose_schedule)
    dose_checksum = calculate_dose_checksum(dose_schedule);
    key_parts{end+1} = sprintf('d%d', dose_checksum);
end

% Add model configuration checksum
if ~isempty(model)
    model_checksum = calculate_model_checksum(model);
    key_parts{end+1} = sprintf('m%d', model_checksum);
end

% Add simulation config checksum
if ~isempty(model)
    sim_checksum = calculate_sim_config_checksum(model);
    key_parts{end+1} = sprintf('c%d', sim_checksum);
end

key_string = strjoin(key_parts, '_');
cache_key = sprintf('%08x', abs(java.lang.String(key_string).hashCode()));
end

function cache_file = get_cache_file(project_name, cache_key)
cache_dir = fullfile('projects', project_name, 'cache', 'PSA_simulations');
cache_file = fullfile(cache_dir, sprintf('psa_cache_%s.mat', cache_key));
end

function model_config = extract_model_config(model, config, project_name, dose_schedule, postproc_config)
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

function chunk_params = create_parameter_chunk(params_in, patient_range)
chunk_params = struct();
chunk_params.names = params_in.names;

for i = 1:length(params_in.names)
    param_name = params_in.names{i};
    if isfield(params_in, param_name) && isfield(params_in.(param_name), 'LHS')
        chunk_params.(param_name) = params_in.(param_name);
        chunk_params.(param_name).LHS = params_in.(param_name).LHS(patient_range);
    end
end
end

function state_file = save_job_state(job_metadata, batch_config, config, params_in, cache_file, project_name, seed, dose_schedule, model)
% Save job state for async monitoring
state_dir = fullfile('projects', project_name, 'batch_jobs');
if ~exist(state_dir, 'dir'), mkdir(state_dir); end

cache_key = generate_cache_key(params_in, config, seed, dose_schedule, model);
state_file = fullfile(state_dir, sprintf('job_state_%s.mat', cache_key));

job_state = struct();
job_state.job_metadata = job_metadata;
job_state.batch_config = batch_config;
job_state.config = config;
job_state.params_in = params_in;
job_state.cache_file = cache_file;
job_state.project_name = project_name;
job_state.submission_time = datetime('now');

save(state_file, 'job_state');
end

function save_results_cache(cache_file, results, metadata, params_in, config)
cache_dir = fileparts(cache_file);
if ~exist(cache_dir, 'dir'), mkdir(cache_dir); end
save(cache_file, 'results', 'metadata', 'params_in', 'config');
fprintf('💾 Results cached to: %s\n', cache_file);
end

%% SSH Helper Functions
function success = test_ssh_connection(batch_config)
fprintf('🔐 Testing SSH connection...\n');
[status, output] = ssh_exec(batch_config, 'echo "SSH OK"');
success = (status == 0 && contains(output, 'SSH OK'));

if success
    fprintf('✅ SSH connection successful\n');
else
    fprintf('❌ SSH connection failed: %s\n', output);
end
end

function [status, output] = ssh_exec(batch_config, command)
ssh_cmd = sprintf('ssh %s@%s "%s"', batch_config.ssh_user, batch_config.ssh_host, command);
if ~isempty(batch_config.ssh_key)
    ssh_cmd = sprintf('ssh -i "%s" %s@%s "%s"', batch_config.ssh_key, batch_config.ssh_user, batch_config.ssh_host, command);
end
[status, output] = system(ssh_cmd);
end

function ssh_upload_file(batch_config, local_file, remote_dir)
scp_cmd = sprintf('scp "%s" %s@%s:%s/', local_file, batch_config.ssh_user, batch_config.ssh_host, remote_dir);
if ~isempty(batch_config.ssh_key)
    scp_cmd = sprintf('scp -i "%s" "%s" %s@%s:%s/', batch_config.ssh_key, local_file, batch_config.ssh_user, batch_config.ssh_host, remote_dir);
end
system(scp_cmd);
end

function ssh_download_file(batch_config, remote_file, local_dir)
scp_cmd = sprintf('scp %s@%s:%s "%s/"', batch_config.ssh_user, batch_config.ssh_host, remote_file, local_dir);
if ~isempty(batch_config.ssh_key)
    scp_cmd = sprintf('scp -i "%s" %s@%s:%s "%s/"', batch_config.ssh_key, batch_config.ssh_user, batch_config.ssh_host, remote_file, local_dir);
end
system(scp_cmd);
end

function sync_codebase_to_hpc(batch_config)
% Sync entire codebase to HPC using rsync, respecting .gitignore
fprintf('📦 Syncing codebase to HPC...\n');

% Get local project root (current working directory, assumed to be repo root)
local_project_root = pwd;
remote_project_path = batch_config.remote_project_path;

% Ensure remote directory exists
fprintf('   Ensuring remote directory exists...\n');
mkdir_cmd = sprintf('mkdir -p %s', remote_project_path);
[status, ~] = ssh_exec(batch_config, mkdir_cmd);
if status ~= 0
    warning('Could not create remote directory (may already exist)');
end

% Define explicit exclusion patterns (simpler than parsing .gitignore)
exclude_patterns = {
    '.git',
    '*.mat',
    '*.asv',
    '*.m~',
    '*.pdf',
    '*.xlsx',
    'venv/',
    'env/',
    'scratch/',
    'projects/*/batch_jobs/',
    'projects/*/cache/',
    '.DS_Store',
    '.vscode/',
    '.idea/',
    '*.swp',
    '*.swo',
    '__pycache__/',
    'node_modules/',
    'batch_credentials.yaml',
    'slurm_config.yaml'
};

fprintf('   Using %d exclusion patterns\n', length(exclude_patterns));

% Build rsync command with progress and SSH options
rsync_cmd = 'rsync -avz --delete --progress';

% Configure SSH with keepalive options to prevent connection timeout
ssh_opts = 'ssh -o ServerAliveInterval=30 -o ServerAliveCountMax=5';
if ~isempty(batch_config.ssh_key)
    % Use provided SSH key
    ssh_opts = sprintf('ssh -i %s -o ServerAliveInterval=30 -o ServerAliveCountMax=5', batch_config.ssh_key);
end

% Add compression and connection reuse
rsync_cmd = sprintf('%s -e "%s"', rsync_cmd, ssh_opts);

% Add exclude patterns
for i = 1:length(exclude_patterns)
    rsync_cmd = sprintf('%s --exclude=''%s''', rsync_cmd, exclude_patterns{i});
end

% Add source and destination (trailing slash important for rsync!)
rsync_cmd = sprintf('%s "%s/" %s@%s:%s/', ...
    rsync_cmd, local_project_root, batch_config.ssh_user, batch_config.ssh_host, remote_project_path);

fprintf('   Source: %s\n', local_project_root);
fprintf('   Destination: %s@%s:%s\n', batch_config.ssh_user, batch_config.ssh_host, remote_project_path);
fprintf('   Rsync command: %s\n', rsync_cmd);

% Execute rsync
[status, output] = system(rsync_cmd);

% Show output for debugging
if ~isempty(output)
    fprintf('\nRsync output:\n%s\n', output);
end

if status == 0
    fprintf('✅ Codebase synced successfully\n');
else
    warning('Rsync encountered issues:\n%s', output);
end
end

%% Remote Path Helpers
function remote_dir = get_remote_input_dir(batch_config, project_name)
remote_dir = fullfile(batch_config.remote_project_path, 'projects', project_name, 'batch_jobs', 'input');
end

function remote_dir = get_remote_script_dir(batch_config, project_name)
remote_dir = fullfile(batch_config.remote_project_path, 'projects', project_name, 'batch_jobs', 'scripts');
end

function remote_dir = get_remote_log_dir(batch_config, project_name)
remote_dir = fullfile(batch_config.remote_project_path, 'projects', project_name, 'batch_jobs', 'logs');
end

function remote_dir = get_remote_output_dir(batch_config, project_name)
remote_dir = fullfile(batch_config.remote_project_path, 'projects', project_name, 'batch_jobs', 'output');
end

function output_file = get_remote_output_file(job_idx, batch_config, project_name)
filename = sprintf('chunk_%03d_results.mat', job_idx);
output_file = fullfile(batch_config.remote_project_path, 'projects', project_name, 'batch_jobs', 'output', filename);
end

%% Cache Key Helper Functions
function checksum = calculate_dose_checksum(dose_schedule)
% Calculate checksum from dose schedule structure
try
    if isempty(dose_schedule)
        checksum = 0;
        return;
    end
    
    % Convert dose schedule to a consistent string representation
    if isstruct(dose_schedule)
        fields = fieldnames(dose_schedule);
        field_values = {};
        for i = 1:length(fields)
            val = dose_schedule.(fields{i});
            if isnumeric(val)
                field_values{end+1} = sprintf('%s:%.6g', fields{i}, sum(val(:)));
            elseif ischar(val) || isstring(val)
                field_values{end+1} = sprintf('%s:%s', fields{i}, char(val));
            elseif iscell(val)
                field_values{end+1} = sprintf('%s:%s', fields{i}, strjoin(cellfun(@char, val, 'UniformOutput', false), ','));
            end
        end
        dose_string = strjoin(sort(field_values), '|');
    else
        dose_string = mat2str(dose_schedule);
    end
    
    checksum = abs(java.lang.String(dose_string).hashCode());
    checksum = mod(checksum, 1000000); % Keep it manageable
catch
    checksum = 0;
end
end

function checksum = calculate_model_checksum(model)
% Calculate checksum from model structure (parameters, species, reactions)
try
    if isempty(model)
        checksum = 0;
        return;
    end
    
    model_parts = {};
    
    % Include parameter values
    params = get(model, 'Parameters');
    if ~isempty(params)
        param_values = arrayfun(@(p) p.Value, params);
        if ~isempty(param_values)
            model_parts{end+1} = sprintf('params:%.6g', sum(param_values));
        end
    end
    
    % Include species initial amounts
    species = get(model, 'Species');
    if ~isempty(species)
        init_amounts = arrayfun(@(s) s.InitialAmount, species);
        if ~isempty(init_amounts)
            model_parts{end+1} = sprintf('species:%.6g', sum(init_amounts));
        end
    end
    
    % Include reaction count and basic structure
    reactions = get(model, 'Reactions');
    if ~isempty(reactions)
        model_parts{end+1} = sprintf('reactions:%d', length(reactions));
    end
    
    model_string = strjoin(model_parts, '|');
    checksum = abs(java.lang.String(model_string).hashCode());
    checksum = mod(checksum, 1000000); % Keep it manageable
catch
    checksum = 0;
end
end

function checksum = calculate_sim_config_checksum(model)
% Calculate checksum from simulation configuration
try
    if isempty(model)
        checksum = 0;
        return;
    end
    
    cs = getconfigset(model);
    if isempty(cs)
        checksum = 0;
        return;
    end
    
    config_parts = {};
    
    % Include key simulation settings
    config_parts{end+1} = sprintf('solver:%s', char(cs.SolverType));
    config_parts{end+1} = sprintf('start:%.6g', cs.StartTime);
    config_parts{end+1} = sprintf('stop:%.6g', cs.StopTime);
    config_parts{end+1} = sprintf('abstol:%.2e', cs.SolverOptions.AbsoluteTolerance);
    config_parts{end+1} = sprintf('reltol:%.2e', cs.SolverOptions.RelativeTolerance);
    
    config_string = strjoin(config_parts, '|');
    checksum = abs(java.lang.String(config_string).hashCode());
    checksum = mod(checksum, 1000000); % Keep it manageable
catch
    checksum = 0;
end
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

% Save model config
fprintf('Preparing model configuration...\n');
model_config = extract_model_config(model, config, project_name, dose_schedule, postproc_config);
model_file = fullfile(input_dir, 'model_config.mat');
save(model_file, '-struct', 'model_config');

% Copy parameter CSV
if ~isempty(csv_file)
    fprintf('📤 Copying parameter CSV...\n');
    copyfile(csv_file, fullfile(input_dir, 'params.csv'));
    fprintf('  ✓ Parameter CSV ready\n');
end

% Generate PSA parameter setup script
fprintf('📝 Generating PSA parameter setup script...\n');
if ~isempty(csv_file)
    remote_csv_path = fullfile('projects', project_name, 'batch_jobs', 'input', 'params.csv');
    psa_setup_script = generate_psa_setup_script_csv(remote_csv_path, seed, config.n_patients, batch_config.jobs_per_chunk);
else
    error('Manual params_in not supported. Use CSV file.');
end

psa_file = fullfile(input_dir, 'psa_params_setup.m');
fid = fopen(psa_file, 'w');
fprintf(fid, '%s', psa_setup_script);
fclose(fid);
fprintf('  ✓ PSA setup script ready\n');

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
end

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