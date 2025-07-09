function [filtered_results, filter_metadata] = PSA_filter_patients_v2(results, simulation_metadata, config, postprocessed_data)
%PSA_FILTER_PATIENTS_V2 Filter patients based on plausibility criteria
%
% This function filters virtual patients based on physiological plausibility
% criteria defined in the filter configuration. It works directly with 
% simulation results and can filter on any model outputs, not just PSA outputs.
%
% Inputs:
%   results              - Array of simulation results from PSA_simulate
%   simulation_metadata  - Metadata from PSA_simulate
%   config              - PSA configuration from PSA_config
%   postprocessed_data  - Optional postprocessed data (e.g., from PSA_post)
%
% Outputs:
%   filtered_results     - Structure containing filtered patient indices
%   filter_metadata      - Metadata about filtering process
%
% Example:
%   [filtered_results, metadata] = PSA_filter_patients_v2(results, sim_metadata, config, postprocessed_data);

%% Initialize
n_patients = length(results);
successful_indices = find(simulation_metadata.status == 1);

filter_metadata = struct();
filter_metadata.filter_names = fieldnames(config.filters);
filter_metadata.filter_descriptions = cell(length(filter_metadata.filter_names), 1);
filter_metadata.patients_failing_filter = cell(length(filter_metadata.filter_names), 1);
filter_metadata.filter_values = cell(length(filter_metadata.filter_names), 1);

% Initialize results structure
filtered_results = struct();
filtered_results.original_indices = 1:n_patients;
filtered_results.successful_indices = successful_indices;

fprintf('Filtering %d patients based on plausibility criteria...\n', n_patients);
fprintf('Applying %d filters to %d successful simulations...\n', ...
    length(filter_metadata.filter_names), length(successful_indices));

%% Extract Filter Values and Apply Filters
valid_patients = true(n_patients, 1);

for i = 1:length(filter_metadata.filter_names)
    filter_name = filter_metadata.filter_names{i};
    filter_config = config.filters.(filter_name);
    filter_metadata.filter_descriptions{i} = filter_config.description;
    
    fprintf('  Applying filter: %s\n', filter_name);
    
    % Extract values for this filter
    filter_values = NaN(n_patients, 1);
    
    for j = 1:length(successful_indices)
        patient_idx = successful_indices(j);
        
        try
            value = extract_filter_value(results(patient_idx).simData, filter_config, ...
                                       postprocessed_data, patient_idx);
            filter_values(patient_idx) = value;
            
        catch ME
            % Leave as NaN if extraction fails
            if contains(ME.message, 'not found')
                % This is expected for some filters - not all models have all outputs
                continue;
            else
                warning('Failed to extract filter value for patient %d: %s', patient_idx, ME.message);
            end
        end
    end
    
    % Store extracted values
    filter_metadata.filter_values{i} = filter_values;
    
    % Apply bounds filter
    lower_bound = filter_config.lower_bound;
    upper_bound = filter_config.upper_bound;
    
    % Find patients failing this filter
    failing_patients = (filter_values < lower_bound) | (filter_values > upper_bound) | isnan(filter_values);
    filter_metadata.patients_failing_filter{i} = find(failing_patients);
    
    % Update valid patients
    valid_patients = valid_patients & ~failing_patients;
    
    % Report filter results
    n_failing = sum(failing_patients);
    n_valid_before = sum(valid_patients) + n_failing;
    n_extracted = sum(~isnan(filter_values));
    
    fprintf('    Values extracted: %d/%d patients\n', n_extracted, length(successful_indices));
    
    if n_extracted > 0
        fprintf('    Range: [%.2e, %.2e], Bounds: [%.2e, %.2e]\n', ...
            min(filter_values(~isnan(filter_values))), max(filter_values(~isnan(filter_values))), ...
            lower_bound, upper_bound);
        fprintf('    Failed filter: %d/%d patients (%.1f%%)\n', ...
            n_failing, n_valid_before, 100*n_failing/n_valid_before);
    else
        fprintf('    No values extracted - filter not applicable\n');
    end
end

%% Generate Filtered Results
filtered_results.plausible_indices = find(valid_patients);
filtered_results.implausible_indices = find(~valid_patients);

% Intersection with successful simulations
filtered_results.plausible_successful = intersect(filtered_results.plausible_indices, ...
                                                 filtered_results.successful_indices);

% All plausible patients are considered "patients" (have disease)
filtered_results.plausible_patients = filtered_results.plausible_successful;
filtered_results.plausible_healthy = [];  % No healthy patients in this context

%% Summary Statistics
filter_metadata.summary = struct();
filter_metadata.summary.n_original = n_patients;
filter_metadata.summary.n_successful = length(filtered_results.successful_indices);
filter_metadata.summary.n_plausible = length(filtered_results.plausible_indices);
filter_metadata.summary.n_plausible_successful = length(filtered_results.plausible_successful);

if filter_metadata.summary.n_successful > 0
    filter_metadata.summary.plausible_rate = filter_metadata.summary.n_plausible_successful / filter_metadata.summary.n_successful;
else
    filter_metadata.summary.plausible_rate = 0;
end

fprintf('\nFiltering Summary:\n');
fprintf('  Original patients: %d\n', filter_metadata.summary.n_original);
fprintf('  Successful simulations: %d\n', filter_metadata.summary.n_successful);
fprintf('  Plausible patients: %d\n', filter_metadata.summary.n_plausible_successful);
fprintf('  Plausible success rate: %.1f%%\n', 100*filter_metadata.summary.plausible_rate);

%% Optional: Detailed Filter Analysis
if nargout > 1
    filter_metadata.detailed_analysis = analyze_filter_performance(filter_metadata, config);
end

end

function value = extract_filter_value(sim_data, filter_config, postprocessed_data, patient_idx)
%EXTRACT_FILTER_VALUE Extract a single filter value from simulation data
%
% Handles different filter types with clearer nomenclature:
% - 'species': Model species (e.g., cell counts)
% - 'parameter': Model parameters
% - 'compartment': Compartment volumes
% - 'calculated': Postprocessed values
% - 'baseline': Initial values
% - 'final': End-of-simulation values

switch lower(filter_config.type)
    case 'species'
        % Extract species value from specific compartment
        if ~isfield(filter_config, 'compartment')
            error('Species filter requires "compartment" field');
        end
        
        full_name = sprintf('%s.%s', filter_config.compartment, filter_config.name);
        [~, data, ~] = selectbyname(sim_data, full_name);
        
        if isempty(data)
            error('Species "%s" not found in simulation data', full_name);
        end
        
        value = get_value_at_timepoint(data, filter_config.timepoint);
        
    case 'parameter'
        % Extract parameter value (usually constant)
        [~, data, ~] = selectbyname(sim_data, filter_config.name);
        
        if isempty(data)
            error('Parameter "%s" not found in simulation data', filter_config.name);
        end
        
        value = data(end);  % Parameters are typically constant
        
    case 'compartment'
        % Extract compartment volume
        [~, data, ~] = selectbyname(sim_data, filter_config.name);
        
        if isempty(data)
            error('Compartment "%s" not found in simulation data', filter_config.name);
        end
        
        value = get_value_at_timepoint(data, filter_config.timepoint);
        
    case 'calculated'
        % Extract calculated/postprocessed value
        if isempty(postprocessed_data)
            error('Postprocessed data required for calculated filter type');
        end
        
        % Find the output in postprocessed data
        if ~isfield(postprocessed_data(patient_idx), 'simData') || ...
           ~isfield(postprocessed_data(patient_idx).simData, 'DataNames')
            error('Postprocessed data structure incomplete for patient %d', patient_idx);
        end
        
        data_names = postprocessed_data(patient_idx).simData.DataNames;
        data_idx = find(strcmp(data_names, filter_config.name));
        
        if isempty(data_idx)
            error('Calculated output "%s" not found in postprocessed data', filter_config.name);
        end
        
        data = postprocessed_data(patient_idx).simData.Data(:, data_idx);
        value = get_value_at_timepoint(data, filter_config.timepoint);
        
    case 'baseline'
        % Extract baseline value (first time point)
        if isempty(postprocessed_data)
            error('Postprocessed data required for baseline filter type');
        end
        
        data_names = postprocessed_data(patient_idx).simData.DataNames;
        data_idx = find(strcmp(data_names, filter_config.name));
        
        if isempty(data_idx)
            error('Baseline output "%s" not found in postprocessed data', filter_config.name);
        end
        
        data = postprocessed_data(patient_idx).simData.Data(:, data_idx);
        value = data(1);  % First time point
        
    case 'final'
        % Extract final value (last time point)
        if isempty(postprocessed_data)
            error('Postprocessed data required for final filter type');
        end
        
        data_names = postprocessed_data(patient_idx).simData.DataNames;
        data_idx = find(strcmp(data_names, filter_config.name));
        
        if isempty(data_idx)
            error('Final output "%s" not found in postprocessed data', filter_config.name);
        end
        
        data = postprocessed_data(patient_idx).simData.Data(:, data_idx);
        value = data(end);  % Last time point
        
    otherwise
        error('Unknown filter type: %s', filter_config.type);
end

% Validate output
if isempty(value) || ~isfinite(value)
    error('Invalid filter value extracted');
end

end

function value = get_value_at_timepoint(data, timepoint)
%GET_VALUE_AT_TIMEPOINT Extract value at specific timepoint
%
% Handles different timepoint specifications

if ischar(timepoint)
    switch lower(timepoint)
        case 'baseline'
            value = data(1);
        case 'final'
            value = data(end);
        otherwise
            error('Unknown timepoint specification: %s', timepoint);
    end
elseif isnumeric(timepoint)
    if timepoint <= length(data)
        value = data(timepoint);
    else
        error('Timepoint index %d exceeds data length %d', timepoint, length(data));
    end
else
    error('Invalid timepoint specification');
end

end

function analysis = analyze_filter_performance(filter_metadata, config)
%ANALYZE_FILTER_PERFORMANCE Analyze which filters are most restrictive
%
% Provides detailed analysis of filter performance

analysis = struct();
analysis.filter_impact = struct();

fprintf('\nDetailed Filter Analysis:\n');

for i = 1:length(filter_metadata.filter_names)
    filter_name = filter_metadata.filter_names{i};
    filter_config = config.filters.(filter_name);
    filter_values = filter_metadata.filter_values{i};
    
    % Calculate filter statistics
    valid_values = filter_values(~isnan(filter_values));
    n_valid = length(valid_values);
    
    if n_valid > 0
        analysis.filter_impact.(filter_name) = struct();
        analysis.filter_impact.(filter_name).n_valid_values = n_valid;
        analysis.filter_impact.(filter_name).min_value = min(valid_values);
        analysis.filter_impact.(filter_name).max_value = max(valid_values);
        analysis.filter_impact.(filter_name).median_value = median(valid_values);
        analysis.filter_impact.(filter_name).lower_bound = filter_config.lower_bound;
        analysis.filter_impact.(filter_name).upper_bound = filter_config.upper_bound;
        
        % Count violations
        n_below_lower = sum(valid_values < filter_config.lower_bound);
        n_above_upper = sum(valid_values > filter_config.upper_bound);
        n_violations = n_below_lower + n_above_upper;
        
        analysis.filter_impact.(filter_name).n_violations = n_violations;
        analysis.filter_impact.(filter_name).violation_rate = n_violations / n_valid;
        
        fprintf('  %s:\n', filter_name);
        fprintf('    Range: [%.2e, %.2e], Bounds: [%.2e, %.2e]\n', ...
            min(valid_values), max(valid_values), filter_config.lower_bound, filter_config.upper_bound);
        fprintf('    Violations: %d/%d (%.1f%%) - %d below, %d above\n', ...
            n_violations, n_valid, 100*n_violations/n_valid, n_below_lower, n_above_upper);
    end
end

end