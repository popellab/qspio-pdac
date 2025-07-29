function [results, metadata] = batch_collect_async_results(state_file, varargin)
%PSA_COLLECT_ASYNC_RESULTS Collect results from completed async SLURM jobs
%
% Collects and combines results from asynchronous SLURM PSA jobs,
% with automatic handling of partial completion and remote file transfer.
%
% Inputs:
%   state_file - Path to job state file from async PSA execution
%   varargin   - Optional parameters:
%                'force_partial', true/false - Collect partial results (default: false)
%                'cleanup_state', true/false - Clean up state file after collection (default: true)
%
% Outputs:
%   results  - Combined array of simulation results
%   metadata - Simulation metadata with timing and completion information
%
% Example:
%   % Wait for completion and collect results
%   [results, metadata] = batch_collect_async_results(state_file);
%   
%   % Collect partial results from completed jobs
%   [results, metadata] = batch_collect_async_results(state_file, 'force_partial', true);

% Parse optional inputs
p = inputParser;
addParameter(p, 'force_partial', false, @islogical);
addParameter(p, 'cleanup_state', true, @islogical);
parse(p, varargin{:});

force_partial = p.Results.force_partial;
cleanup_state = p.Results.cleanup_state;

fprintf('📥 Collecting async PSA results...\n');

try
    % Check job completion status first
    status = batch_async_utils('check_completion', state_file);
    
    if ~status.is_complete && ~force_partial
        error(['Not all jobs are complete (%d/%d). Use ''force_partial'', true ' ...
               'to collect partial results, or wait for completion.'], ...
               status.n_completed, status.n_total);
    end
    
    if ~status.is_complete
        fprintf('⚠️  Collecting partial results (%d/%d jobs completed)\n', ...
            status.n_completed, status.n_total);
    end
    
    % Collect results using async utils
    [results, metadata] = batch_async_utils('collect_results', state_file);
    
    % Display collection summary
    fprintf('✅ Result collection complete!\n');
    fprintf('   Total patients: %d\n', length(results));
    fprintf('   Successful simulations: %d\n', metadata.summary.n_success);
    fprintf('   Failed IC: %d\n', metadata.summary.n_failed_ic);
    fprintf('   Failed simulations: %d\n', metadata.summary.n_failed_sim);
    
    if isfield(metadata, 'total_async_duration')
        fprintf('   Total async duration: %.1f minutes\n', metadata.total_async_duration / 60);
    end
    
    % Clean up state file if requested
    if cleanup_state
        batch_async_utils('cleanup_job_state', state_file);
        fprintf('🧹 Job state cleaned up\n');
    else
        fprintf('ℹ️  Job state preserved: %s\n', state_file);
    end
    
catch ME
    fprintf('❌ Error collecting results: %s\n', ME.message);
    
    % Return empty results on error
    results = [];
    metadata = struct();
    metadata.error = true;
    metadata.error_message = ME.message;
    
    rethrow(ME);
end

end