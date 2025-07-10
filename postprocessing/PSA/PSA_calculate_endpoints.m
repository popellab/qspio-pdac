function [endpoints, endpoint_metadata] = PSA_calculate_endpoints(results, filtered_results)
%PSA_CALCULATE_ENDPOINTS Calculate clinical endpoints from simulation results
%
% This function calculates clinically relevant endpoints such as RECIST
% response, progression-free survival, and tumor response classifications.
%
% Inputs:
%   results              - Array of simulation results from PSA_simulate
%   simulation_metadata  - Metadata from PSA_simulate
%   filtered_results     - Filtered patient indices from PSA_filter_patients
%   config              - PSA configuration from PSA_config
%
% Outputs:
%   endpoints            - Structure containing calculated endpoints
%   endpoint_metadata    - Metadata about endpoint calculations
%
% Example:
%   [endpoints, metadata] = PSA_calculate_endpoints(results, sim_metadata, filtered_results, config);

%% Initialize
n_patients = length(results);
plausible_indices = filtered_results.plausible_successful;

endpoints = struct();
endpoint_metadata = struct();

fprintf('Calculating clinical endpoints for %d plausible patients...\n', length(plausible_indices));

%% Calculate Tumor Volume Endpoints
fprintf('  Calculating tumor volume endpoints...\n');

endpoints.tumor_volume = struct();
endpoints.tumor_volume.baseline = NaN(n_patients, 1);
endpoints.tumor_volume.minimum = NaN(n_patients, 1);
endpoints.tumor_volume.final = NaN(n_patients, 1);
endpoints.tumor_volume.percent_change = NaN(n_patients, 1);
endpoints.tumor_volume.best_response = NaN(n_patients, 1);

for i = 1:length(plausible_indices)
    patient_idx = plausible_indices(i);
    sim_data = results(patient_idx).simData;
    
    if isempty(sim_data)
        continue;
    end
    
    % Extract tumor volume (assuming it's stored as V_T)
    try
        [~, tumor_volume, ~] = selectbyname(sim_data, 'V_T');
        
        endpoints.tumor_volume.baseline(patient_idx) = tumor_volume(1);
        endpoints.tumor_volume.minimum(patient_idx) = min(tumor_volume);
        endpoints.tumor_volume.final(patient_idx) = tumor_volume(end);
        
        % Calculate percent change from baseline
        baseline_volume = tumor_volume(1);
        if baseline_volume > 0
            endpoints.tumor_volume.percent_change(patient_idx) = ...
                100 * (tumor_volume(end) - baseline_volume) / baseline_volume;
            
            % Best response (minimum percent change)
            min_volume = min(tumor_volume);
            endpoints.tumor_volume.best_response(patient_idx) = ...
                100 * (min_volume - baseline_volume) / baseline_volume;
        end
        
    catch ME
        warning('Failed to extract tumor volume for patient %d: %s', patient_idx, ME.message);
    end
end

%% Calculate RECIST Response
fprintf('  Calculating RECIST response...\n');

endpoints.recist = struct();
endpoints.recist.category = cell(n_patients, 1);
endpoints.recist.response_rate = NaN;
endpoints.recist.disease_control_rate = NaN;

% RECIST 1.1 criteria (based on percent change)
for i = 1:length(plausible_indices)
    patient_idx = plausible_indices(i);
    
    if isnan(endpoints.tumor_volume.best_response(patient_idx))
        endpoints.recist.category{patient_idx} = 'Unknown';
        continue;
    end
    
    best_response = endpoints.tumor_volume.best_response(patient_idx);
    
    if best_response <= -100
        endpoints.recist.category{patient_idx} = 'CR';  % Complete Response
    elseif best_response <= -30
        endpoints.recist.category{patient_idx} = 'PR';  % Partial Response
    elseif best_response >= 20
        endpoints.recist.category{patient_idx} = 'PD';  % Progressive Disease
    else
        endpoints.recist.category{patient_idx} = 'SD';  % Stable Disease
    end
end

% Calculate response rates
recist_categories = endpoints.recist.category(plausible_indices);
n_evaluable = sum(~strcmp(recist_categories, 'Unknown'));

if n_evaluable > 0
    n_cr = sum(strcmp(recist_categories, 'CR'));
    n_pr = sum(strcmp(recist_categories, 'PR'));
    n_sd = sum(strcmp(recist_categories, 'SD'));
    n_pd = sum(strcmp(recist_categories, 'PD'));
    
    endpoints.recist.response_rate = (n_cr + n_pr) / n_evaluable;
    endpoints.recist.disease_control_rate = (n_cr + n_pr + n_sd) / n_evaluable;
    
    fprintf('    CR: %d (%.1f%%), PR: %d (%.1f%%), SD: %d (%.1f%%), PD: %d (%.1f%%)\n', ...
        n_cr, 100*n_cr/n_evaluable, n_pr, 100*n_pr/n_evaluable, ...
        n_sd, 100*n_sd/n_evaluable, n_pd, 100*n_pd/n_evaluable);
    fprintf('    Response Rate: %.1f%%, Disease Control Rate: %.1f%%\n', ...
        100*endpoints.recist.response_rate, 100*endpoints.recist.disease_control_rate);
end

%% Calculate Progression-Free Survival
fprintf('  Calculating progression-free survival...\n');

endpoints.pfs = struct();
endpoints.pfs.time_to_progression = NaN(n_patients, 1);
endpoints.pfs.progression_free_at_end = false(n_patients, 1);

% Get simulation time from the simulation data time vector
sim_data_sample = results(plausible_indices(1)).simData;
simulation_time = sim_data_sample.Time(end);

for i = 1:length(plausible_indices)
    patient_idx = plausible_indices(i);
    
    if strcmp(endpoints.recist.category{patient_idx}, 'PD')
        % Find time to progression (when tumor volume increased by 20%)
        sim_data = results(patient_idx).simData;
        [time_points, tumor_volume, ~] = selectbyname(sim_data, 'V_T');
        
        baseline_volume = tumor_volume(1);
        progression_threshold = baseline_volume * 1.2;  % 20% increase
        
        progression_idx = find(tumor_volume >= progression_threshold, 1);
        
        if ~isempty(progression_idx)
            endpoints.pfs.time_to_progression(patient_idx) = time_points(progression_idx);
        else
            endpoints.pfs.time_to_progression(patient_idx) = simulation_time;
        end
    else
        % No progression observed
        endpoints.pfs.time_to_progression(patient_idx) = simulation_time;
        endpoints.pfs.progression_free_at_end(patient_idx) = true;
    end
end

% Calculate median PFS
valid_pfs = endpoints.pfs.time_to_progression(plausible_indices);
valid_pfs = valid_pfs(~isnan(valid_pfs));

if ~isempty(valid_pfs)
    endpoints.pfs.median_pfs = median(valid_pfs);
    fprintf('    Median PFS: %.1f days\n', endpoints.pfs.median_pfs);
else
    endpoints.pfs.median_pfs = NaN;
end

%% Calculate Responder/Non-responder Classification
fprintf('  Calculating responder classification...\n');

endpoints.responder = struct();
endpoints.responder.is_responder = false(n_patients, 1);
endpoints.responder.classification = cell(n_patients, 1);

for i = 1:length(plausible_indices)
    patient_idx = plausible_indices(i);
    recist_category = endpoints.recist.category{patient_idx};
    
    if strcmp(recist_category, 'CR') || strcmp(recist_category, 'PR')
        endpoints.responder.is_responder(patient_idx) = true;
        endpoints.responder.classification{patient_idx} = 'Responder';
    elseif strcmp(recist_category, 'SD') || strcmp(recist_category, 'PD')
        endpoints.responder.is_responder(patient_idx) = false;
        endpoints.responder.classification{patient_idx} = 'Non-responder';
    else
        endpoints.responder.classification{patient_idx} = 'Unknown';
    end
end

%% Summary Statistics
endpoint_metadata.summary = struct();
endpoint_metadata.summary.n_evaluable = length(plausible_indices);
endpoint_metadata.summary.response_rate = endpoints.recist.response_rate;
endpoint_metadata.summary.disease_control_rate = endpoints.recist.disease_control_rate;
endpoint_metadata.summary.median_pfs = endpoints.pfs.median_pfs;

% Distribution of responses
endpoint_metadata.summary.recist_distribution = struct();
for category = {'CR', 'PR', 'SD', 'PD'}
    count = sum(strcmp(endpoints.recist.category(plausible_indices), category{1}));
    endpoint_metadata.summary.recist_distribution.(category{1}) = count;
end

fprintf('\nEndpoint Summary:\n');
fprintf('  Evaluable patients: %d\n', endpoint_metadata.summary.n_evaluable);
fprintf('  Response rate: %.1f%%\n', 100*endpoint_metadata.summary.response_rate);
fprintf('  Disease control rate: %.1f%%\n', 100*endpoint_metadata.summary.disease_control_rate);
fprintf('  Median PFS: %.1f days\n', endpoint_metadata.summary.median_pfs);

end