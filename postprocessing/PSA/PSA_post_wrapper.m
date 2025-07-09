function postprocessed_data = PSA_post_wrapper(results, metadata)
%PSA_POST_WRAPPER Wrapper for PSA_post to work with new workflow
%
% Inputs:
%   results   - Array of simulation results
%   metadata  - Simulation metadata
%
% Outputs:
%   postprocessed_data - Postprocessed data compatible with new workflow

% Create minimal legacy structure for compatibility
params_out_legacy = struct();
params_out_legacy.iPatient = find(metadata.status == 1);
params_out_legacy.iHealthy = [];

% Call original PSA_post function
try
    postprocessed_data = PSA_post(results, params_out_legacy);
catch ME
    warning('PSA_post failed: %s', ME.message);
    
    % Create minimal fallback structure
    n_patients = length(results);
    postprocessed_data = struct();
    
    for i = 1:n_patients
        postprocessed_data(i).simData = struct();
        postprocessed_data(i).simData.DataNames = {};
        postprocessed_data(i).simData.Data = [];
        
        if ~isempty(results(i).simData)
            postprocessed_data(i).simData.DataNames = results(i).simData.DataNames;
            postprocessed_data(i).simData.Data = results(i).simData.Data;
        end
    end
end

end