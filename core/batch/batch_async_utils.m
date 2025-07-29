function varargout = batch_async_utils(command, varargin)
%PSA_ASYNC_UTILS Utility functions for asynchronous SLURM job management
%
% This function provides persistent job state management and asynchronous
% monitoring capabilities for SLURM PSA jobs.
%
% Usage:
%   batch_async_utils('save_job_state', job_state, state_file)
%   job_state = batch_async_utils('load_job_state', state_file)
%   status = batch_async_utils('check_completion', state_file)
%   [results, metadata] = batch_async_utils('collect_results', state_file)
%   batch_async_utils('cleanup_job_state', state_file)
%
% Commands:
%   'save_job_state'   - Save job state to persistent file
%   'load_job_state'   - Load job state from persistent file
%   'check_completion' - Check if all jobs have completed
%   'collect_results'  - Collect results from completed jobs
%   'cleanup_job_state'- Clean up job state file and temporary data

switch command
    case 'save_job_state'
        save_job_state(varargin{:});
        
    case 'load_job_state'
        varargout{1} = load_job_state(varargin{:});
        
    case 'check_completion'
        varargout{1} = check_job_completion(varargin{:});
        
    case 'collect_results'
        [varargout{1}, varargout{2}] = collect_async_results(varargin{:});
        
    case 'cleanup_job_state'
        cleanup_job_state(varargin{:});
        
    otherwise
        error('Unknown command: %s', command);
end

end

function save_job_state(job_state, state_file)
%SAVE_JOB_STATE Save complete job state for async monitoring

% Ensure directory exists
state_dir = fileparts(state_file);
if ~exist(state_dir, 'dir')
    mkdir(state_dir);
end

% Add timestamp
job_state.last_updated = now;
job_state.async_mode = true;

% Save state
save(state_file, 'job_state');

fprintf('💾 Job state saved to: %s\n', state_file);

end

function job_state = load_job_state(state_file)
%LOAD_JOB_STATE Load job state from persistent file

if ~exist(state_file, 'file')
    error('Job state file not found: %s', state_file);
end

try
    data = load(state_file);
    job_state = data.job_state;
    
    % Validate loaded state
    required_fields = {'job_metadata', 'batch_config', 'config', 'cache_info'};
    for i = 1:length(required_fields)
        if ~isfield(job_state, required_fields{i})
            error('Invalid job state file - missing field: %s', required_fields{i});
        end
    end
    
    fprintf('📂 Job state loaded from: %s\n', state_file);
    
catch ME
    error('Failed to load job state: %s', ME.message);
end

end

function status = check_job_completion(state_file)
%CHECK_JOB_COMPLETION Check completion status without blocking

job_state = load_job_state(state_file);

% Use SSH utils if remote execution
if job_state.batch_config.use_ssh
    [job_status, ~] = check_remote_job_status(job_state);
else
    [job_status, ~] = check_local_job_status(job_state);
end

% Update job state with current status
job_state.current_status = job_status;
job_state.last_checked = now;

% Save updated state
save_job_state(job_state, state_file);

% Return completion status
status = struct();
status.n_completed = job_status.n_completed;
status.n_total = job_status.n_jobs;
status.is_complete = (job_status.n_completed == job_status.n_jobs);
status.n_failed = job_status.n_failed;
status.last_updated = job_state.last_updated;

% Display summary
fprintf('📊 Job Status: %d/%d completed', status.n_completed, status.n_total);
if status.n_failed > 0
    fprintf(' (%d failed)', status.n_failed);
end
fprintf('\n');

end

function [results, metadata] = collect_async_results(state_file)
%COLLECT_ASYNC_RESULTS Collect results from completed async jobs

job_state = load_job_state(state_file);

% Check if jobs are complete
completion_status = check_job_completion(state_file);
if ~completion_status.is_complete
    warning('Not all jobs are complete (%d/%d). Collecting partial results.', ...
        completion_status.n_completed, completion_status.n_total);
end

% Collect results using appropriate method
if job_state.batch_config.use_ssh
    [results, metadata] = collect_remote_results(job_state);
else
    [results, metadata] = collect_local_results(job_state);
end

% Update metadata with async information
metadata.execution_mode = 'slurm_async';
metadata.async_completion_time = now;
metadata.total_async_duration = (now - job_state.last_updated) * 24 * 60 * 60; % seconds

% Save final results to cache
if metadata.summary.n_success > 0
    cache_file = job_state.cache_info.cache_file;
    cache_dir = fileparts(cache_file);
    if ~exist(cache_dir, 'dir')
        mkdir(cache_dir);
    end
    
    % Include original parameters for cache compatibility
    params_in = job_state.params_in;
    config = job_state.config;
    
    save(cache_file, 'results', 'metadata', 'params_in', 'config');
    fprintf('💾 Final results cached to: %s\n', cache_file);
end

% Clean up temporary local directories now that results are cached
fprintf('🧹 Cleaning up temporary local files...\n');
cleanup_local_temp_dirs(job_state);

fprintf('✅ Async result collection complete!\n');

end

function cleanup_job_state(state_file)
%CLEANUP_JOB_STATE Clean up job state file and temporary data

if ~exist(state_file, 'file')
    fprintf('ℹ️  Job state file not found (already cleaned?): %s\n', state_file);
    return;
end

try
    % Load state to get cleanup information
    job_state = load_job_state(state_file);
    
    % Clean up temporary files if enabled
    if job_state.batch_config.scratch_cleanup
        cleanup_temp_files(job_state);
    end
    
    % Remove state file
    delete(state_file);
    
    fprintf('🧹 Job state cleanup complete\n');
    
catch ME
    warning('Error during cleanup: %s', ME.message);
end

end

function [job_status, success] = check_remote_job_status(job_state)
%CHECK_REMOTE_JOB_STATUS Check job status on remote cluster via SSH

job_metadata = job_state.job_metadata;
batch_config = job_state.batch_config;

n_jobs = job_metadata.n_jobs;
job_status = struct();
job_status.n_jobs = n_jobs;
job_status.n_pending = 0;
job_status.n_running = 0;
job_status.n_completed = 0;
job_status.n_failed = 0;
job_status.job_states = cell(n_jobs, 1);

try
    % Check SLURM queue status via SSH
    job_ids = job_metadata.job_ids;
    valid_job_ids = job_ids(~cellfun(@isempty, job_ids));
    
    if ~isempty(valid_job_ids)
        job_id_list = strjoin(valid_job_ids, ',');
        squeue_cmd = sprintf('squeue -j %s --format="%%i %%T" --noheader 2>/dev/null', job_id_list);
        
        [status, output] = batch_ssh_utils('exec', batch_config, squeue_cmd);
        
        % Parse squeue output - use containers.Map instead of struct for numeric job IDs
        queue_status = containers.Map();
        if status == 0 && ~isempty(strtrim(output))
            lines = strsplit(strtrim(output), '\n');
            for i = 1:length(lines)
                if ~isempty(lines{i})
                    parts = strsplit(strtrim(lines{i}));
                    if length(parts) >= 2
                        job_id = parts{1};
                        state = parts{2};
                        queue_status(job_id) = state;
                    end
                end
            end
        end
        
        % Check output files for completed jobs
        for i = 1:n_jobs
            job_id = job_ids{i};
            
            if isempty(job_id)
                job_status.job_states{i} = 'SUBMIT_FAILED';
                job_status.n_failed = job_status.n_failed + 1;
                continue;
            end
            
            % Check remote output file
            remote_output_file = strrep(job_metadata.output_files{i}, pwd, batch_config.remote_project_path);
            check_cmd = sprintf('test -f "%s" && echo "EXISTS" || echo "MISSING"', remote_output_file);
            
            [~, file_output] = batch_ssh_utils('exec', batch_config, check_cmd);
            
            if contains(file_output, 'EXISTS')
                job_status.job_states{i} = 'COMPLETED';
                job_status.n_completed = job_status.n_completed + 1;
            elseif queue_status.isKey(job_id)
                state = queue_status(job_id);
                job_status.job_states{i} = state;
                
                switch state
                    case {'PENDING', 'CONFIGURING'}
                        job_status.n_pending = job_status.n_pending + 1;
                    case {'RUNNING', 'COMPLETING'}
                        job_status.n_running = job_status.n_running + 1;
                    case {'FAILED', 'CANCELLED', 'TIMEOUT', 'NODE_FAIL'}
                        job_status.n_failed = job_status.n_failed + 1;
                    otherwise
                        job_status.job_states{i} = 'UNKNOWN';
                end
            else
                job_status.job_states{i} = 'UNKNOWN';
            end
        end
    end
    
    success = true;
    
catch ME
    warning('Error checking remote job status: %s', ME.message);
    success = false;
end

end

function [job_status, success] = check_local_job_status(job_state)
%CHECK_LOCAL_JOB_STATUS Check job status on local cluster

% Use existing monitoring logic from PSA_monitor_batch_jobs
job_metadata = job_state.job_metadata;
job_ids = job_metadata.job_ids;
output_files = job_metadata.output_files;

n_jobs = job_metadata.n_jobs;
job_status = struct();
job_status.n_jobs = n_jobs;
job_status.n_pending = 0;
job_status.n_running = 0;
job_status.n_completed = 0;
job_status.n_failed = 0;
job_status.job_states = cell(n_jobs, 1);

try
    % Check local SLURM queue
    [queue_status, queue_success] = get_local_slurm_queue_status(job_ids);
    
    for i = 1:n_jobs
        job_id = job_ids{i};
        output_file = output_files{i};
        
        if isempty(job_id)
            job_status.job_states{i} = 'SUBMIT_FAILED';
            job_status.n_failed = job_status.n_failed + 1;
            continue;
        end
        
        % Check if output file exists (completed)
        if exist(output_file, 'file')
            job_status.job_states{i} = 'COMPLETED';
            job_status.n_completed = job_status.n_completed + 1;
        elseif queue_success && queue_status.isKey(job_id)
            state = queue_status(job_id);
            job_status.job_states{i} = state;
            
            switch state
                case {'PENDING', 'CONFIGURING'}
                    job_status.n_pending = job_status.n_pending + 1;
                case {'RUNNING', 'COMPLETING'}
                    job_status.n_running = job_status.n_running + 1;
                case {'COMPLETED', 'COMPLETING'}
                    job_status.n_completed = job_status.n_completed + 1;
                case {'FAILED', 'CANCELLED', 'TIMEOUT', 'NODE_FAIL'}
                    job_status.n_failed = job_status.n_failed + 1;
                otherwise
                    job_status.job_states{i} = 'UNKNOWN';
            end
        else
            job_status.job_states{i} = 'UNKNOWN';
        end
    end
    
    success = true;
    
catch ME
    warning('Error checking local job status: %s', ME.message);
    success = false;
end

end

function [results, metadata] = collect_remote_results(job_state)
%COLLECT_REMOTE_RESULTS Collect results from remote cluster

job_metadata = job_state.job_metadata;
batch_config = job_state.batch_config;

% Download output files from remote cluster
local_output_dir = fullfile(fileparts(job_state.cache_info.cache_file), 'remote_outputs');
if ~exist(local_output_dir, 'dir')
    mkdir(local_output_dir);
end

fprintf('📥 Downloading results from remote cluster...\n');

% Get list of remote output files
remote_output_files = {};
for i = 1:job_metadata.n_jobs
    remote_file = strrep(job_metadata.output_files{i}, pwd, batch_config.remote_project_path);
    
    % Check if file exists on remote
    check_cmd = sprintf('test -f "%s" && echo "EXISTS" || echo "MISSING"', remote_file);
    [~, file_output] = batch_ssh_utils('exec', batch_config, check_cmd);
    
    if contains(file_output, 'EXISTS')
        remote_output_files{end+1} = remote_file;
    end
end

% Download files
if ~isempty(remote_output_files)
    success = batch_ssh_utils('download_files', batch_config, remote_output_files, local_output_dir);
    if ~success
        error('Failed to download some result files from remote cluster');
    end
end

% Load and combine results from downloaded files
[results, metadata] = combine_downloaded_results(local_output_dir, job_state);

end

function [results, metadata] = collect_local_results(job_state)
%COLLECT_LOCAL_RESULTS Collect results from local files

% Use existing result collection logic
job_metadata = job_state.job_metadata;
n_jobs = job_metadata.n_jobs;

all_results = [];
all_status = [];

for job_idx = 1:n_jobs
    output_file = job_metadata.output_files{job_idx};
    
    if exist(output_file, 'file')
        try
            output_data = load(output_file);
            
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

% Format results
results = all_results;
metadata = struct();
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

metadata.summary = struct('n_success', n_success, 'n_failed_ic', n_failed_ic, 'n_failed_sim', n_failed_sim);

end

function [results, metadata] = combine_downloaded_results(download_dir, job_state)
%COMBINE_DOWNLOADED_RESULTS Combine results from downloaded files

% Find all downloaded result files
result_files = dir(fullfile(download_dir, 'chunk_*_results.mat'));

all_results = [];
all_status = [];

for i = 1:length(result_files)
    result_file = fullfile(download_dir, result_files(i).name);
    
    try
        output_data = load(result_file);
        
        if isempty(all_results)
            all_results = output_data.chunk_results;
            all_status = output_data.chunk_metadata.status;
        else
            all_results = [all_results; output_data.chunk_results];
            all_status = [all_status; output_data.chunk_metadata.status];
        end
        
    catch ME
        warning('Failed to load downloaded result file %s: %s', result_file, ME.message);
    end
end

% Format results (same as local collection)
results = all_results;
metadata = struct();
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

metadata.summary = struct('n_success', n_success, 'n_failed_ic', n_failed_ic, 'n_failed_sim', n_failed_sim);

end

function cleanup_temp_files(job_state)
%CLEANUP_TEMP_FILES Clean up temporary files (async version)

job_metadata = job_state.job_metadata;
batch_config = job_state.batch_config;
project_name = job_state.project_name;

fprintf('🧹 Cleaning up async temporary files...\n');

% Clean up remote temporary files if using SSH
if batch_config.use_ssh
    % Use the same cleanup logic as synchronous mode
    cleanup_remote_slurm_files_async(batch_config, project_name);
else
    % Clean up local files (if any temporary files exist)
    fprintf('  🗑️  Local async cleanup (minimal files to clean)\n');
end

end

function cleanup_remote_slurm_files_async(batch_config, project_name)
%CLEANUP_REMOTE_SLURM_FILES_ASYNC Remote cleanup for async mode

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
            fprintf('  ℹ️  Remote cleanup disabled (remote_cleanup_level = ''none'')\n');
            return;
            
        case 'partial'
            fprintf('  🧹 Partial cleanup: removing input/output chunks, keeping logs/scripts\n');
            
            % Remove input chunks
            input_chunks_dir = fullfile(remote_base_dir, 'input_chunks');
            cleanup_cmd = sprintf('rm -rf "%s"', input_chunks_dir);
            [status, output] = batch_ssh_utils('exec', batch_config, cleanup_cmd);
            
            if status == 0
                fprintf('    ✓ Removed remote input chunks\n');
            else
                fprintf('    ⚠️  Failed to remove remote input chunks: %s\n', output);
            end
            
            % Remove output chunks
            output_chunks_dir = fullfile(remote_base_dir, 'output_chunks');
            cleanup_cmd = sprintf('rm -rf "%s"', output_chunks_dir);
            [status, output] = batch_ssh_utils('exec', batch_config, cleanup_cmd);
            
            if status == 0
                fprintf('    ✓ Removed remote output chunks\n');
            else
                fprintf('    ⚠️  Failed to remove remote output chunks: %s\n', output);
            end
            
        case 'complete'
            fprintf('  🗑️  Complete cleanup: removing entire remote batch_jobs directory\n');
            cleanup_cmd = sprintf('rm -rf "%s"', remote_base_dir);
            [status, output] = batch_ssh_utils('exec', batch_config, cleanup_cmd);
            
            if status == 0
                fprintf('    ✓ Removed entire remote batch_jobs directory\n');
            else
                fprintf('    ⚠️  Failed to remove remote batch_jobs directory: %s\n', output);
            end
            
        otherwise
            fprintf('  ⚠️  Unknown cleanup level ''%s'', using partial cleanup\n', cleanup_level);
            % Fall back to partial cleanup
            cleanup_remote_slurm_files_async(struct(batch_config, 'remote_cleanup_level', 'partial'), project_name);
    end
    
catch ME
    fprintf('  ❌ Error during async remote cleanup: %s\n', ME.message);
end

end

function cleanup_local_temp_dirs(job_state)
%CLEANUP_LOCAL_TEMP_DIRS Clean up local temporary directories
%
% This function cleans up the local temporary directories created during
% async result collection:
% - remote_outputs/ (downloaded result files)
% - projects/{name}/batch_jobs/input_chunks/ (parameter chunks)
% - projects/{name}/batch_jobs/output_chunks/ (local output files, if any)

project_name = job_state.project_name;

% Clean up remote_outputs directory (downloaded results)
cache_dir = fileparts(job_state.cache_info.cache_file);
remote_outputs_dir = fullfile(cache_dir, 'remote_outputs');
if exist(remote_outputs_dir, 'dir')
    rmdir(remote_outputs_dir, 's');
    fprintf('  ✓ Removed remote_outputs directory\n');
end

% Clean up local SLURM job directories
slurm_base_dir = fullfile('projects', project_name, 'batch_jobs');

% Clean up input_chunks (parameter files)
input_chunks_dir = fullfile(slurm_base_dir, 'input_chunks');
if exist(input_chunks_dir, 'dir')
    rmdir(input_chunks_dir, 's');
    fprintf('  ✓ Removed input_chunks directory\n');
end

% Clean up output_chunks (any local output files)
output_chunks_dir = fullfile(slurm_base_dir, 'output_chunks');
if exist(output_chunks_dir, 'dir')
    rmdir(output_chunks_dir, 's');
    fprintf('  ✓ Removed output_chunks directory\n');
end

% Note: Keep job_scripts and logs directories for debugging
fprintf('  ℹ️  Kept job_scripts and logs directories for debugging\n');

end

function [queue_status, success] = get_local_slurm_queue_status(job_ids)
%GET_LOCAL_SLURM_QUEUE_STATUS Query local SLURM for job status

queue_status = containers.Map();
success = false;

valid_job_ids = job_ids(~cellfun(@isempty, job_ids));
if isempty(valid_job_ids)
    return;
end

job_id_list = strjoin(valid_job_ids, ',');
cmd = sprintf('squeue -j %s --format="%%i %%T" --noheader 2>/dev/null', job_id_list);

[status, output] = system(cmd);

if status == 0
    success = true;
    lines = strsplit(strtrim(output), '\n');
    
    for i = 1:length(lines)
        if ~isempty(lines{i})
            parts = strsplit(strtrim(lines{i}));
            if length(parts) >= 2
                job_id = parts{1};
                state = parts{2};
                queue_status(job_id) = state;
            end
        end
    end
end

end