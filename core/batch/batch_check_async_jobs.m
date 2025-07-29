function status = batch_check_async_jobs(state_file, varargin)
%PSA_CHECK_ASYNC_JOBS Check status of asynchronous SLURM PSA jobs
%
% Convenient wrapper function to check the completion status of async
% SLURM jobs without blocking execution.
%
% Inputs:
%   state_file - Path to job state file from async PSA execution
%   varargin   - Optional parameters:
%                'verbose', true/false - Show detailed output (default: true)
%
% Outputs:
%   status - Structure with job completion information
%
% Example:
%   % Check job status
%   status = batch_check_async_jobs('projects/pdac_2025/slurm_jobs/psa_job_state_abc123.mat');
%   
%   % Check status quietly
%   status = batch_check_async_jobs(state_file, 'verbose', false);

% Parse optional inputs
p = inputParser;
addParameter(p, 'verbose', true, @islogical);
parse(p, varargin{:});

verbose = p.Results.verbose;

if verbose
    fprintf('🔍 Checking async PSA job status...\n');
end

try
    % Use async utils to check completion
    status = batch_async_utils('check_completion', state_file);
    
    if verbose
        % Display detailed status
        if status.is_complete
            fprintf('🎉 All jobs completed! (%d/%d)\n', status.n_completed, status.n_total);
            if status.n_failed > 0
                fprintf('⚠️  %d jobs failed\n', status.n_failed);
            end
            fprintf('   Ready to collect results with PSA_collect_async_results()\n');
        else
            fprintf('⏳ Jobs still running: %d/%d completed', status.n_completed, status.n_total);
            if status.n_failed > 0
                fprintf(' (%d failed)', status.n_failed);
            end
            fprintf('\n');
            
            % Estimate remaining time if possible
            if status.n_completed > 0
                elapsed_hours = (now - status.last_updated) * 24;
                if elapsed_hours > 0
                    completion_rate = status.n_completed / elapsed_hours; % jobs per hour
                    remaining_jobs = status.n_total - status.n_completed;
                    if completion_rate > 0
                        eta_hours = remaining_jobs / completion_rate;
                        fprintf('   Estimated completion: %.1f hours\n', eta_hours);
                    end
                end
            end
        end
        
        fprintf('   Last updated: %s\n', datestr(status.last_updated, 'yyyy-mm-dd HH:MM:SS'));
    end
    
catch ME
    if verbose
        fprintf('❌ Error checking job status: %s\n', ME.message);
    end
    
    % Return error status
    status = struct();
    status.error = true;
    status.error_message = ME.message;
    status.is_complete = false;
    status.n_completed = 0;
    status.n_total = 0;
    status.n_failed = 0;
end

end