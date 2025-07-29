function [results, metadata] = batch_simulate(model, params_in, dose_schedule, config, batch_config, varargin)
%PSA_SIMULATE_SLURM Run PSA simulations on SLURM cluster
%
% This function orchestrates PSA simulations across a SLURM cluster by:
% 1. Splitting patient cohort into chunks
% 2. Submitting SLURM jobs for each chunk
% 3. Monitoring job completion
% 4. Collecting and combining results
%
% Inputs:
%   model         - SimBiology model object
%   params_in     - Parameter structure from PSA_setup
%   dose_schedule - Dosing schedule object
%   config        - PSA configuration from PSA_config
%   batch_config  - SLURM configuration from PSA_batch_config
%   varargin      - Optional parameters (same as PSA_simulate)
%
% Outputs:
%   results   - Combined array of simulation results
%   metadata  - Simulation metadata with SLURM job information

% Parse optional inputs (inherit from PSA_simulate)
p = inputParser;
addParameter(p, 'overwrite', false, @islogical);
addParameter(p, 'project_name', '', @ischar);
addParameter(p, 'seed', [], @isnumeric);
addParameter(p, 'execution_mode', 'slurm', @(x) ismember(x, {'local', 'slurm'})); % Accept but ignore
addParameter(p, 'batch_config', [], @isstruct); % Accept but ignore (already passed as parameter)
parse(p, varargin{:});

% Set up project directories
if ~isempty(p.Results.project_name)
    project_name = p.Results.project_name;
else
    project_name = get_current_project_name();
end

% Check for existing cache FIRST (before any expensive operations)
cache_key = generate_slurm_cache_key(params_in, config, p.Results.seed);
cache_dir = fullfile('projects', project_name, 'cache', 'PSA_simulations');
cache_file = fullfile(cache_dir, sprintf('psa_cache_%s.mat', cache_key));

if ~p.Results.overwrite && exist(cache_file, 'file')
    fprintf('🔄 Found existing cache, loading results...\n');
    fprintf('   Cache key: %s\n', cache_key);
    fprintf('   n_patients: %d\n', config.n_patients);
    if isfield(params_in, 'all') && ~isempty(params_in.all)
        fprintf('   params matrix size: %dx%d\n', size(params_in.all, 1), size(params_in.all, 2));
    end
    try
        cached_data = load(cache_file);
        results = cached_data.results;
        metadata = cached_data.metadata;
        metadata.cache_loaded = true;
        metadata.execution_mode = 'slurm_cached';
        return;
    catch
        fprintf('⚠️  Cache loading failed, proceeding with SLURM simulation\n');
    end
end

% Set up SSH and async configurations (only after cache check)
if batch_config.use_ssh
    % Test SSH connection
    if ~batch_ssh_utils('test_connection', batch_config)
        error('SSH connection failed. Please check your SSH configuration.');
    end
    
    % Sync project to remote cluster
    if ~isempty(batch_config.remote_project_path)
        batch_ssh_utils('sync_project', batch_config, pwd);
    end
end

% Set up SLURM job directories
slurm_base_dir = fullfile('projects', project_name, 'batch_jobs');
job_dirs = setup_slurm_directories(slurm_base_dir);

% Set up remote directories if using SSH
if batch_config.use_ssh
    setup_remote_slurm_directories(batch_config, project_name);
end

fprintf('🚀 Running PSA simulations on SLURM cluster (%d patients)...\n', config.n_patients);
fprintf('   Cache key: %s\n', cache_key);
fprintf('   Job directory: %s\n', slurm_base_dir);

% Split patients into chunks
n_patients = config.n_patients;
jobs_per_chunk = batch_config.jobs_per_chunk;
n_jobs = ceil(n_patients / jobs_per_chunk);

fprintf('   Splitting into %d jobs (%d patients/job)...\n', n_jobs, jobs_per_chunk);

% Create job metadata
job_metadata = struct();
job_metadata.n_jobs = n_jobs;
job_metadata.jobs_per_chunk = jobs_per_chunk;
job_metadata.job_ids = cell(n_jobs, 1);
job_metadata.chunk_files = cell(n_jobs, 1);
job_metadata.output_files = cell(n_jobs, 1);

% Prepare configuration data for workers (no model serialization)
model_data = prepare_config_for_workers(config, project_name, p.Results.seed);
model_file = fullfile(job_dirs.input_chunks, 'model_data.mat');
save(model_file, '-struct', 'model_data');

% Upload model data to remote cluster if using SSH
if batch_config.use_ssh
    remote_input_dir = fullfile(batch_config.remote_project_path, 'projects', project_name, 'batch_jobs', 'input_chunks');
    fprintf('   Uploading model data to: %s\n', remote_input_dir);
    batch_ssh_utils('upload_files', batch_config, {model_file}, remote_input_dir);
end

% Handle async mode
if batch_config.async_mode
    % Set up job state file for persistence
    if isempty(batch_config.job_state_file)
        state_filename = sprintf('psa_job_state_%s.mat', cache_key);
        batch_config.job_state_file = fullfile(slurm_base_dir, state_filename);
    end
    
    fprintf('🔄 Async mode enabled - jobs will run in background\n');
    fprintf('   State file: %s\n', batch_config.job_state_file);
    fprintf('   Use batch_check_async_jobs() to monitor progress\n');
end

% Create parameter chunks and submit jobs
submitted_jobs = [];
for job_idx = 1:n_jobs
    % Determine patient range for this job
    start_patient = (job_idx - 1) * jobs_per_chunk + 1;
    end_patient = min(job_idx * jobs_per_chunk, n_patients);
    patient_range = start_patient:end_patient;
    
    % Create parameter chunk for this job
    chunk_params = create_parameter_chunk(params_in, patient_range);
    
    % Save chunk data
    chunk_filename = sprintf('chunk_%03d_params.mat', job_idx);
    chunk_filepath = fullfile(job_dirs.input_chunks, chunk_filename);
    save(chunk_filepath, 'chunk_params', 'patient_range');
    
    job_metadata.chunk_files{job_idx} = chunk_filepath;
    
    % Upload parameter chunk to remote cluster if using SSH
    if batch_config.use_ssh
        remote_input_dir = fullfile(batch_config.remote_project_path, 'projects', project_name, 'batch_jobs', 'input_chunks');
        batch_ssh_utils('upload_files', batch_config, {chunk_filepath}, remote_input_dir);
    end
    
    % Submit SLURM job
    job_id = submit_slurm_job(job_idx, chunk_filename, batch_config, job_dirs, project_name);
    
    if ~isempty(job_id)
        job_metadata.job_ids{job_idx} = job_id;
        submitted_jobs(end+1) = str2double(job_id);
        
        % Expected output file (use absolute paths)
        output_filename = sprintf('chunk_%03d_results.mat', job_idx);
        if batch_config.use_ssh
            job_metadata.output_files{job_idx} = fullfile(batch_config.remote_project_path, ...
                'projects', project_name, 'batch_jobs', 'output_chunks', output_filename);
        else
            job_metadata.output_files{job_idx} = fullfile(job_dirs.output_chunks, output_filename);
        end
        
        fprintf('  ✓ Job %d/%d submitted (ID: %s, patients: %d-%d)\n', ...
            job_idx, n_jobs, job_id, start_patient, end_patient);
    else
        error('Failed to submit SLURM job %d', job_idx);
    end
    
    % Throttle submission to avoid overwhelming scheduler
    if mod(job_idx, batch_config.max_concurrent_jobs) == 0 && job_idx < n_jobs
        fprintf('  ⏸️  Pausing submission (throttling at %d concurrent jobs)...\n', batch_config.max_concurrent_jobs);
        pause(5);
    end
end

% Handle async vs sync execution modes
if batch_config.async_mode
    % Save job state for async monitoring
    job_state = struct();
    job_state.job_metadata = job_metadata;
    job_state.batch_config = batch_config;
    job_state.config = config;
    job_state.params_in = params_in;
    job_state.cache_info = struct('cache_file', cache_file, 'cache_key', cache_key);
    job_state.project_name = project_name;
    job_state.submission_time = now;
    
    batch_async_utils('save_job_state', job_state, batch_config.job_state_file);
    
    % Return immediately with async metadata
    results = [];
    metadata = struct();
    metadata.execution_mode = 'slurm_async';
    metadata.cache_loaded = false;
    metadata.async_state_file = batch_config.job_state_file;
    metadata.submitted_job_ids = submitted_jobs;
    metadata.submission_time = now;
    
    fprintf('\n🚀 Jobs submitted in async mode!\n');
    fprintf('   Monitor progress: batch_check_async_jobs(''%s'')\n', batch_config.job_state_file);
    fprintf('   Collect results: batch_collect_async_results(''%s'')\n', batch_config.job_state_file);
    
else
    % Synchronous execution - wait for completion
    fprintf('\n📊 Monitoring job completion...\n');
    [results, metadata] = monitor_and_collect_results(job_metadata, batch_config, config);
    
    % Add SLURM-specific metadata
    metadata.execution_mode = 'slurm';
    metadata.cache_loaded = false;
    metadata.batch_jobs = job_metadata;
    metadata.submitted_job_ids = submitted_jobs;
    
    % Save results to cache (same as PSA_simulate)
    if metadata.summary.n_success > 0
        if ~exist(cache_dir, 'dir')
            mkdir(cache_dir);
        end
        save(cache_file, 'results', 'metadata', 'params_in', 'config');
        fprintf('💾 Results cached to: %s\n', cache_file);
    end
    
    % Clean up temporary files if requested
    if batch_config.scratch_cleanup
        cleanup_slurm_files(job_dirs, job_metadata, batch_config, project_name);
    end
    
    fprintf('\n🎉 SLURM PSA simulation complete!\n');
end

end

function cache_key = generate_slurm_cache_key(params_in, config, seed_value)
%GENERATE_SLURM_CACHE_KEY Generate a simple cache key from simulation inputs
% (Same as generate_simple_cache_key from PSA_simulate.m)

% Create a hash from the key simulation parameters
key_parts = {};
key_parts{end+1} = sprintf('n%d', config.n_patients);

% Add sorted parameter names
param_names = sort(params_in.names);
key_parts{end+1} = strjoin(param_names, '-');

% Add seed if provided (this makes the cache key depend on the exact parameter values)
if ~isempty(seed_value)
    key_parts{end+1} = sprintf('s%d', seed_value);
end

% Add parameter checksums from actual LHS values (if available)
if isfield(params_in, 'all') && ~isempty(params_in.all)
    % Use a checksum of the parameter matrix
    param_checksum = round(1000 * sum(params_in.all(:)));
    key_parts{end+1} = sprintf('p%d', param_checksum);
end

% Create readable cache key
key_string = strjoin(key_parts, '_');
hash_val = abs(java.lang.String(key_string).hashCode());
cache_key = sprintf('%08x', hash_val);

end

function setup_remote_slurm_directories(batch_config, project_name)
%SETUP_REMOTE_SLURM_DIRECTORIES Create SLURM job directories on remote cluster

fprintf('📁 Setting up remote SLURM directories...\n');

% Define remote directory structure (projects dir should be inside QSPIO-PDAC)
remote_base_dir = fullfile(batch_config.remote_project_path, 'projects', project_name, 'batch_jobs');
fprintf('   Remote base directory: %s\n', remote_base_dir);
remote_dirs = {
    fullfile(remote_base_dir, 'job_scripts');
    fullfile(remote_base_dir, 'input_chunks');
    fullfile(remote_base_dir, 'output_chunks');
    fullfile(remote_base_dir, 'logs');
};

% Create directories via SSH
for i = 1:length(remote_dirs)
    mkdir_cmd = sprintf('mkdir -p "%s"', remote_dirs{i});
    [status, output] = batch_ssh_utils('exec', batch_config, mkdir_cmd);
    
    if status ~= 0
        error('Failed to create remote directory %s: %s', remote_dirs{i}, output);
    end
end

fprintf('✅ Remote directories created successfully\n');

end

function job_dirs = setup_slurm_directories(base_dir)
%SETUP_SLURM_DIRECTORIES Create directory structure for SLURM jobs

job_dirs = struct();
job_dirs.base = base_dir;
job_dirs.job_scripts = fullfile(base_dir, 'job_scripts');
job_dirs.input_chunks = fullfile(base_dir, 'input_chunks');
job_dirs.output_chunks = fullfile(base_dir, 'output_chunks');
job_dirs.logs = fullfile(base_dir, 'logs');

% Create directories
dirs_to_create = {job_dirs.job_scripts, job_dirs.input_chunks, ...
                 job_dirs.output_chunks, job_dirs.logs};
for i = 1:length(dirs_to_create)
    if ~exist(dirs_to_create{i}, 'dir')
        mkdir(dirs_to_create{i});
    end
end

end

function model_data = prepare_config_for_workers(config, project_name, seed_value)
%PREPARE_CONFIG_FOR_WORKERS Package configuration data for worker jobs
% Workers will recreate model and dose_schedule on remote side

model_data = struct();
model_data.config = config;
model_data.project_name = project_name;
model_data.seed_value = seed_value;

end

function chunk_params = create_parameter_chunk(params_in, patient_range)
%CREATE_PARAMETER_CHUNK Extract parameter subset for specific patients

chunk_params = struct();
chunk_params.names = params_in.names;

% Copy parameter distributions for this chunk
for i = 1:length(params_in.names)
    param_name = params_in.names{i};
    if isfield(params_in, param_name) && isfield(params_in.(param_name), 'LHS')
        chunk_params.(param_name) = params_in.(param_name);
        chunk_params.(param_name).LHS = params_in.(param_name).LHS(patient_range);
    end
end

end

function job_id = submit_slurm_job(job_idx, chunk_filename, batch_config, job_dirs, project_name)
%SUBMIT_SLURM_JOB Submit individual SLURM job for parameter chunk

% Generate job script
job_name = sprintf('%s_chunk_%03d', batch_config.job_name_prefix, job_idx);
script_filename = sprintf('%s.sh', job_name);
script_filepath = fullfile(job_dirs.job_scripts, script_filename);

% Create SLURM script content
script_content = generate_slurm_script(job_name, chunk_filename, batch_config, job_dirs, project_name);

% Write script file
fid = fopen(script_filepath, 'w');
if fid == -1
    error('Could not create job script: %s', script_filepath);
end
fprintf(fid, '%s', script_content);
fclose(fid);

% Make script executable
system(sprintf('chmod +x "%s"', script_filepath));

% Submit job (via SSH if remote)
if batch_config.use_ssh
    % Upload script to remote cluster (match the directory structure we created)
    remote_script_dir = fullfile(batch_config.remote_project_path, 'projects', project_name, 'batch_jobs', 'job_scripts');
    fprintf('   Uploading script to: %s\n', remote_script_dir);
    batch_ssh_utils('upload_files', batch_config, {script_filepath}, remote_script_dir);
    
    % Submit via SSH
    remote_script_path = fullfile(remote_script_dir, script_filename);
    submit_cmd = sprintf('sbatch "%s"', remote_script_path);
    [status, output] = batch_ssh_utils('exec', batch_config, submit_cmd);
else
    % Local submission
    [status, output] = system(sprintf('sbatch "%s"', script_filepath));
end

if status == 0
    % Extract job ID from sbatch output
    job_id_match = regexp(output, 'Submitted batch job (\d+)', 'tokens');
    if ~isempty(job_id_match)
        job_id = job_id_match{1}{1};
    else
        job_id = '';
    end
else
    fprintf('⚠️  sbatch failed: %s\n', output);
    job_id = '';
end

end

function script_content = generate_slurm_script(job_name, chunk_filename, batch_config, job_dirs, project_name)
%GENERATE_SLURM_SCRIPT Create SLURM batch script content

% Determine project path (local vs remote)
if batch_config.use_ssh && ~isempty(batch_config.remote_project_path)
    project_path = batch_config.remote_project_path;
    log_dir = fullfile(batch_config.remote_project_path, 'projects', project_name, 'batch_jobs', 'logs');
else
    project_path = pwd;
    log_dir = job_dirs.logs;
end

script_content = sprintf(['#!/bin/bash\n' ...
    '#SBATCH --job-name=%s\n' ...
    '#SBATCH --partition=%s\n' ...
    '#SBATCH --time=%s\n' ...
    '#SBATCH --mem=%s\n' ...
    '#SBATCH --output=%s\n' ...
    '#SBATCH --error=%s\n'], ...
    job_name, ...
    batch_config.partition, ...
    batch_config.time_limit, ...
    batch_config.memory_per_job, ...
    fullfile(log_dir, sprintf('%s_%%j.out', job_name)), ...
    fullfile(log_dir, sprintf('%s_%%j.err', job_name)));

% Add optional SLURM directives
if ~isempty(batch_config.qos)
    script_content = [script_content sprintf('#SBATCH --qos=%s\n', batch_config.qos)];
end
if ~isempty(batch_config.account)
    script_content = [script_content sprintf('#SBATCH --account=%s\n', batch_config.account)];
end
if ~isempty(batch_config.sbatch_extra_args)
    script_content = [script_content sprintf('%s\n', batch_config.sbatch_extra_args)];
end

% Add module loading and execution
script_content = [script_content sprintf(['\n' ...
    'echo "Starting PSA worker job at $(date)"\n' ...
    'echo "Job ID: $SLURM_JOB_ID"\n' ...
    'echo "Node: $SLURMD_NODENAME"\n\n' ...
    'module load %s\n\n' ...
    'cd "%s"\n\n' ...
    'matlab -nodisplay -nodesktop -nosplash %s -r "batch_worker(''%s'', ''%s''); exit"\n\n' ...
    'echo "Job completed at $(date)"\n'], ...
    batch_config.matlab_module, ...
    project_path, ...
    batch_config.matlab_extra_args, ...
    chunk_filename, ...
    project_name)];

end

function [results, metadata] = monitor_and_collect_results(job_metadata, batch_config, config)
%MONITOR_AND_COLLECT_RESULTS Monitor jobs and collect results when complete

n_jobs = job_metadata.n_jobs;
results = [];
metadata = struct();
metadata.status = [];

% Wait for all jobs to complete
fprintf('  Waiting for jobs to complete...\n');
completed_jobs = false(n_jobs, 1);
max_wait_time = 3600; % 1 hour maximum wait
check_interval = 30;   % Check every 30 seconds
elapsed_time = 0;

while sum(completed_jobs) < n_jobs && elapsed_time < max_wait_time
    % Check job status
    for job_idx = 1:n_jobs
        if ~completed_jobs(job_idx)
            output_file = job_metadata.output_files{job_idx};
            
            % Check if output file exists (local vs remote)
            file_exists = false;
            if batch_config.use_ssh
                % Check remote file via SSH
                check_cmd = sprintf('test -f "%s" && echo "EXISTS" || echo "MISSING"', output_file);
                [status, ssh_output] = batch_ssh_utils('exec', batch_config, check_cmd);
                file_exists = (status == 0 && contains(ssh_output, 'EXISTS'));
            else
                % Check local file
                file_exists = exist(output_file, 'file');
            end
            
            if file_exists
                completed_jobs(job_idx) = true;
                fprintf('  ✓ Job %d/%d completed\n', job_idx, n_jobs);
            end
        end
    end
    
    if sum(completed_jobs) < n_jobs
        remaining = n_jobs - sum(completed_jobs);
        fprintf('  ⏳ %d jobs remaining, checking again in %d seconds...\n', remaining, check_interval);
        pause(check_interval);
        elapsed_time = elapsed_time + check_interval;
    end
end

% Check for timeout
if elapsed_time >= max_wait_time
    warning('Timeout waiting for SLURM jobs to complete (%d jobs still running)', n_jobs - sum(completed_jobs));
end

% Collect results from completed jobs
fprintf('  📥 Collecting results from %d completed jobs...\n', sum(completed_jobs));
all_results = [];
all_status = [];

% Set up temporary directory for downloaded results if using SSH
if batch_config.use_ssh
    temp_download_dir = fullfile(tempdir, sprintf('psa_results_%s', datestr(now, 'yyyymmdd_HHMMSS')));
    if ~exist(temp_download_dir, 'dir')
        mkdir(temp_download_dir);
    end
    fprintf('  📥 Downloading results to temporary directory: %s\n', temp_download_dir);
end

for job_idx = 1:n_jobs
    if completed_jobs(job_idx)
        try
            output_file = job_metadata.output_files{job_idx};
            
            if batch_config.use_ssh
                % Download remote file to temporary location
                [~, filename, ext] = fileparts(output_file);
                local_output_file = fullfile(temp_download_dir, [filename, ext]);
                
                success = batch_ssh_utils('download_files', batch_config, {output_file}, temp_download_dir);
                if ~success
                    warning('Failed to download results from job %d', job_idx);
                    continue;
                end
                
                % Load from local temporary file
                output_data = load(local_output_file);
            else
                % Load directly from local file
                output_data = load(output_file);
            end
            
            % Append results
            if isempty(all_results)
                all_results = output_data.chunk_results;
                all_status = output_data.chunk_metadata.status;
            else
                all_results = [all_results; output_data.chunk_results];
                all_status = [all_status; output_data.chunk_metadata.status];
            end
            
        catch ME
            warning('Failed to load results from job %d: %s', job_idx, ME.message);
        end
    end
end

% Clean up temporary directory if used
if batch_config.use_ssh && exist('temp_download_dir', 'var') && exist(temp_download_dir, 'dir')
    rmdir(temp_download_dir, 's');
    fprintf('  🧹 Cleaned up temporary download directory\n');
end

% Format results (same structure as PSA_simulate)
results = all_results;
metadata.status = all_status;

% Summary statistics
if ~isempty(all_status)
    n_success = sum(all_status == 1);
    n_failed_ic = sum(all_status == 0);
    n_failed_sim = sum(all_status == -1);
else
    n_success = 0;
    n_failed_ic = 0;
    n_failed_sim = 0;
end

fprintf('SLURM simulation complete: %d success, %d failed IC, %d failed sim\n', ...
    n_success, n_failed_ic, n_failed_sim);

metadata.summary = struct('n_success', n_success, 'n_failed_ic', n_failed_ic, 'n_failed_sim', n_failed_sim);

end

function cleanup_slurm_files(job_dirs, job_metadata, batch_config, project_name)
%CLEANUP_SLURM_FILES Remove temporary SLURM job files (local and remote)

fprintf('🧹 Cleaning up temporary SLURM files...\n');

% Clean up local files
fprintf('  🗑️  Cleaning up local temporary files...\n');
if exist(job_dirs.input_chunks, 'dir')
    rmdir(job_dirs.input_chunks, 's');
    fprintf('    ✓ Removed local input chunks\n');
end

if exist(job_dirs.output_chunks, 'dir')
    rmdir(job_dirs.output_chunks, 's');
    fprintf('    ✓ Removed local output chunks\n');
end

% Clean up remote files if using SSH
if batch_config.use_ssh
    fprintf('  🌐 Cleaning up remote SLURM files...\n');
    cleanup_remote_slurm_files(batch_config, project_name);
end

% Keep job scripts and logs for debugging (both local and remote)
fprintf('  ✓ Cleanup complete (kept logs and scripts for debugging)\n');

end

function cleanup_remote_slurm_files(batch_config, project_name)
%CLEANUP_REMOTE_SLURM_FILES Remove temporary files from remote cluster

try
    % Define remote directories to clean up
    remote_base_dir = fullfile(batch_config.remote_project_path, 'projects', project_name, 'batch_jobs');
    
    % Determine cleanup level
    cleanup_level = 'partial'; % default
    if isfield(batch_config, 'remote_cleanup_level')
        cleanup_level = batch_config.remote_cleanup_level;
    end
    
    switch lower(cleanup_level)
        case 'none'
            fprintf('    ℹ️  Remote cleanup disabled (remote_cleanup_level = ''none'')\n');
            return;
            
        case 'partial'
            fprintf('    🧹 Partial cleanup: removing input/output chunks, keeping logs/scripts\n');
            
            % Remove input chunks (contains model data and parameter chunks)
            input_chunks_dir = fullfile(remote_base_dir, 'input_chunks');
            cleanup_cmd = sprintf('rm -rf "%s"', input_chunks_dir);
            [status, output] = batch_ssh_utils('exec', batch_config, cleanup_cmd);
            
            if status == 0
                fprintf('    ✓ Removed remote input chunks\n');
            else
                fprintf('    ⚠️  Failed to remove remote input chunks: %s\n', output);
            end
            
            % Remove output chunks (results are cached locally)
            output_chunks_dir = fullfile(remote_base_dir, 'output_chunks');
            cleanup_cmd = sprintf('rm -rf "%s"', output_chunks_dir);
            [status, output] = batch_ssh_utils('exec', batch_config, cleanup_cmd);
            
            if status == 0
                fprintf('    ✓ Removed remote output chunks\n');
            else
                fprintf('    ⚠️  Failed to remove remote output chunks: %s\n', output);
            end
            
        case 'complete'
            fprintf('    🗑️  Complete cleanup: removing entire remote batch_jobs directory\n');
            cleanup_cmd = sprintf('rm -rf "%s"', remote_base_dir);
            [status, output] = batch_ssh_utils('exec', batch_config, cleanup_cmd);
            
            if status == 0
                fprintf('    ✓ Removed entire remote batch_jobs directory\n');
            else
                fprintf('    ⚠️  Failed to remove remote batch_jobs directory: %s\n', output);
            end
            
        otherwise
            fprintf('    ⚠️  Unknown cleanup level ''%s'', using partial cleanup\n', cleanup_level);
            % Fall back to partial cleanup
            cleanup_remote_slurm_files(struct(batch_config, 'remote_cleanup_level', 'partial'), project_name);
    end
    
catch ME
    fprintf('    ❌ Error during remote cleanup: %s\n', ME.message);
end

end
