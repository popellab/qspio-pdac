function postprocessed_data = PSA_post_wrapper(results, simulation_metadata, params_out_legacy)
%PSA_POST_WRAPPER Wrapper for PSA_post to work with new workflow
%
% This function provides compatibility between the new PSA workflow and
% the existing PSA_post function. It handles the conversion between new
% and legacy data structures.
%
% Inputs:
%   results              - Array of simulation results from PSA_simulate
%   simulation_metadata  - Metadata from PSA_simulate
%   params_out_legacy    - Legacy params_out structure (optional)
%
% Outputs:
%   postprocessed_data   - Postprocessed data compatible with new workflow
%
% Example:
%   postprocessed_data = PSA_post_wrapper(results, simulation_metadata);

%% Create Legacy-Compatible Structure
if nargin < 3
    % Create minimal params_out structure for compatibility
    params_out_legacy = struct();
    params_out_legacy.iPatient = find(simulation_metadata.status == 1);
    params_out_legacy.iHealthy = [];  % No healthy patients in new workflow
end

%% Call Original PSA_post Function
try
    postprocessed_data = PSA_post(results, params_out_legacy);
catch ME
    warning('PSA_post failed: %s', ME.message);
    
    % Create minimal postprocessed data structure
    n_patients = length(results);
    postprocessed_data = struct();
    
    for i = 1:n_patients
        postprocessed_data(i).simData = struct();
        postprocessed_data(i).simData.DataNames = {};
        postprocessed_data(i).simData.Data = [];
        
        if ~isempty(results(i).simData)
            % Copy basic simulation data
            postprocessed_data(i).simData.DataNames = results(i).simData.DataNames;
            postprocessed_data(i).simData.Data = results(i).simData.Data;
        end
    end
end

end