function job_status = PSA_monitor_slurm_jobs(job_metadata, varargin)
%PSA_MONITOR_SLURM_JOBS Monitor and display status of SLURM PSA jobs
%
% Provides real-time monitoring of SLURM job progress with detailed status
% information and estimated completion times.
%
% Inputs:
%   job_metadata - Job metadata structure from PSA_simulate_slurm
%   varargin     - Optional parameters:
%                  'refresh_interval', seconds - Refresh interval (default: 30)
%                  'show_details', true/false - Show detailed job info (default: false)
%                  'max_duration', seconds - Maximum monitoring time (default: 3600)
%
% Outputs:
%   job_status - Structure with current job status information
%
% Example:
%   % Basic monitoring
%   job_status = PSA_monitor_slurm_jobs(job_metadata);
%
%   % Continuous monitoring with details
%   PSA_monitor_slurm_jobs(job_metadata, 'refresh_interval', 15, 'show_details', true);

% Parse optional inputs
p = inputParser;
addParameter(p, 'refresh_interval', 30, @isnumeric);
addParameter(p, 'show_details', false, @islogical);
addParameter(p, 'max_duration', 3600, @isnumeric);
parse(p, varargin{:});

refresh_interval = p.Results.refresh_interval;
show_details = p.Results.show_details;
max_duration = p.Results.max_duration;

% Initialize monitoring
n_jobs = job_metadata.n_jobs;
job_ids = job_metadata.job_ids;
output_files = job_metadata.output_files;

fprintf('📊 Monitoring %d SLURM jobs...\n', n_jobs);
fprintf('   Refresh interval: %d seconds\n', refresh_interval);
fprintf('   Press Ctrl+C to stop monitoring\n\n');

start_time = tic;
last_status = [];

try
    while toc(start_time) < max_duration
        % Get current job status
        job_status = check_job_status(job_ids, output_files);
        
        % Display status if changed or first run
        if isempty(last_status) || ~isequal(job_status, last_status)
            display_job_summary(job_status, show_details);
            
            % Check if all jobs are complete
            if job_status.n_completed == n_jobs
                fprintf('🎉 All jobs completed!\n');
                break;
            end
        end
        
        last_status = job_status;
        
        % Wait before next check
        if job_status.n_completed < n_jobs
            pause(refresh_interval);
        end
    end
    
    % Final status check
    if toc(start_time) >= max_duration
        fprintf('⏰ Monitoring timeout reached (%d seconds)\n', max_duration);
        job_status = check_job_status(job_ids, output_files);
        display_job_summary(job_status, true);
    end
    
catch ME
    if strcmp(ME.identifier, 'MATLAB:UserCancellation')
        fprintf('\n🛑 Monitoring stopped by user\n');
        job_status = check_job_status(job_ids, output_files);
        display_job_summary(job_status, false);
    else
        rethrow(ME);
    end
end

end

function job_status = check_job_status(job_ids, output_files)
%CHECK_JOB_STATUS Check current status of all SLURM jobs

n_jobs = length(job_ids);
job_status = struct();
job_status.n_jobs = n_jobs;
job_status.n_pending = 0;
job_status.n_running = 0;
job_status.n_completed = 0;
job_status.n_failed = 0;
job_status.job_states = cell(n_jobs, 1);
job_status.completion_times = cell(n_jobs, 1);

% Check SLURM queue status
[queue_status, queue_success] = get_slurm_queue_status(job_ids);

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
        
        % Get completion time from file modification
        file_info = dir(output_file);
        if ~isempty(file_info)
            job_status.completion_times{i} = file_info.datenum;
        end
        
    elseif queue_success && isfield(queue_status, job_id)
        % Use SLURM queue information
        state = queue_status.(job_id);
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
        % Cannot determine status
        job_status.job_states{i} = 'UNKNOWN';
    end
end

% Calculate estimated completion time
if job_status.n_completed > 0 && job_status.n_running > 0
    completed_times = job_status.completion_times(~cellfun(@isempty, job_status.completion_times));
    if ~isempty(completed_times)
        avg_duration = mean(cellfun(@(x) now - x, completed_times));
        job_status.estimated_completion = now + avg_duration;
    end
end

end

function [queue_status, success] = get_slurm_queue_status(job_ids)
%GET_SLURM_QUEUE_STATUS Query SLURM for job status information

queue_status = struct();
success = false;

% Build squeue command for specific job IDs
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
                queue_status.(job_id) = state;
            end
        end
    end
else
    % squeue failed, try sacct for completed jobs
    cmd = sprintf('sacct -j %s --format="JobID,State" --noheader --parsable2 2>/dev/null', job_id_list);
    [status, output] = system(cmd);
    
    if status == 0
        success = true;
        lines = strsplit(strtrim(output), '\n');
        
        for i = 1:length(lines)
            if ~isempty(lines{i})
                parts = strsplit(lines{i}, '|');
                if length(parts) >= 2
                    job_id = parts{1};
                    state = parts{2};
                    % Only use base job ID (ignore .batch, .extern suffixes)
                    if ~contains(job_id, '.')
                        queue_status.(job_id) = state;
                    end
                end
            end
        end
    end
end

end

function display_job_summary(job_status, show_details)
%DISPLAY_JOB_SUMMARY Display formatted job status summary

timestamp = datestr(now, 'yyyy-mm-dd HH:MM:SS');
fprintf('\n[%s] Job Status Summary:\n', timestamp);
fprintf('  📋 Total Jobs: %d\n', job_status.n_jobs);
fprintf('  ⏳ Pending: %d\n', job_status.n_pending);
fprintf('  🔄 Running: %d\n', job_status.n_running);
fprintf('  ✅ Completed: %d\n', job_status.n_completed);
fprintf('  ❌ Failed: %d\n', job_status.n_failed);

% Progress bar
if job_status.n_jobs > 0
    progress = job_status.n_completed / job_status.n_jobs;
    bar_length = 30;
    filled = round(progress * bar_length);
    bar = [repmat('█', 1, filled), repmat('░', 1, bar_length - filled)];
    fprintf('  📊 Progress: [%s] %.1f%%\n', bar, progress * 100);
end

% Estimated completion time
if isfield(job_status, 'estimated_completion')
    eta_str = datestr(job_status.estimated_completion, 'HH:MM:SS');
    fprintf('  🕐 Estimated completion: %s\n', eta_str);
end

% Detailed job information
if show_details && job_status.n_jobs <= 20  % Only show details for reasonable number of jobs
    fprintf('\n  Detailed Job Status:\n');
    for i = 1:length(job_status.job_states)
        state = job_status.job_states{i};
        state_icon = get_state_icon(state);
        fprintf('    Job %02d: %s %s\n', i, state_icon, state);
    end
end

fprintf('\n');

end

function icon = get_state_icon(state)
%GET_STATE_ICON Get emoji icon for job state

switch state
    case {'PENDING', 'CONFIGURING'}
        icon = '⏳';
    case {'RUNNING', 'COMPLETING'}
        icon = '🔄';
    case {'COMPLETED'}
        icon = '✅';
    case {'FAILED', 'CANCELLED', 'TIMEOUT', 'NODE_FAIL'}
        icon = '❌';
    case 'SUBMIT_FAILED'
        icon = '🚫';
    otherwise
        icon = '❓';
end

end