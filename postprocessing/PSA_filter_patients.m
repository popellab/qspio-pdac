function [filtered_results, filter_metadata] = PSA_filter_patients(output_data, simulation_metadata, config)
%PSA_FILTER_PATIENTS Filter patients based on plausibility criteria
%
% This function filters virtual patients based on physiological plausibility
% criteria defined in the configuration. It identifies patients whose
% outputs fall within acceptable bounds.
%
% Inputs:
%   output_data          - Matrix of extracted outputs (patients x outputs)
%   simulation_metadata  - Metadata from PSA_simulate
%   config              - PSA configuration from PSA_config
%
% Outputs:
%   filtered_results     - Structure containing filtered patient indices
%   filter_metadata      - Metadata about filtering process
%
% Example:
%   [filtered_results, metadata] = PSA_filter_patients(output_data, sim_metadata, config);

%% Initialize
n_patients = size(output_data, 1);
n_outputs = size(output_data, 2);

filter_metadata = struct();
filter_metadata.filter_names = config.filters.names;
filter_metadata.filter_descriptions = cell(length(config.filters.names), 1);
filter_metadata.patients_failing_filter = cell(length(config.filters.names), 1);

% Initialize results structure
filtered_results = struct();
filtered_results.original_indices = 1:n_patients;
filtered_results.successful_indices = find(simulation_metadata.status == 1);

fprintf('Filtering %d patients based on plausibility criteria...\n', n_patients);

%% Apply Filters
valid_patients = true(n_patients, 1);

for i = 1:length(config.filters.names)
    filter_name = config.filters.names{i};
    
    % Check if this filter corresponds to an output
    output_idx = find(strcmp(config.outputs.names, filter_name));
    
    if isempty(output_idx)
        warning('Filter "%s" does not correspond to any output', filter_name);
        continue;
    end
    
    filter_config = config.filters.(filter_name);
    filter_metadata.filter_descriptions{i} = filter_config.description;
    
    % Apply bounds filter
    output_values = output_data(:, output_idx);
    lower_bound = filter_config.lower_bound;
    upper_bound = filter_config.upper_bound;
    
    % Find patients failing this filter
    failing_patients = (output_values < lower_bound) | (output_values > upper_bound) | isnan(output_values);
    filter_metadata.patients_failing_filter{i} = find(failing_patients);
    
    % Update valid patients
    valid_patients = valid_patients & ~failing_patients;
    
    n_failing = sum(failing_patients);
    n_valid_before = sum(valid_patients) + n_failing;
    
    fprintf('  %s: %d/%d patients failed filter (%.1f%%)\n', ...
        filter_name, n_failing, n_valid_before, 100*n_failing/n_valid_before);
end

%% Generate Filtered Results
filtered_results.plausible_indices = find(valid_patients);
filtered_results.implausible_indices = find(~valid_patients);

% Intersection with successful simulations
filtered_results.plausible_successful = intersect(filtered_results.plausible_indices, ...
                                                 filtered_results.successful_indices);

% Separate healthy vs patient classification if available
if isfield(simulation_metadata, 'patient_classification')
    % This assumes the original simbio_PSA classification is available
    patient_indices = find(simulation_metadata.patient_classification == 1);
    healthy_indices = find(simulation_metadata.patient_classification == 0);
    
    filtered_results.plausible_patients = intersect(filtered_results.plausible_indices, patient_indices);
    filtered_results.plausible_healthy = intersect(filtered_results.plausible_indices, healthy_indices);
else
    % All plausible patients are considered "patients" (have disease)
    filtered_results.plausible_patients = filtered_results.plausible_indices;
    filtered_results.plausible_healthy = [];
end

%% Summary Statistics
filter_metadata.summary = struct();
filter_metadata.summary.n_original = n_patients;
filter_metadata.summary.n_successful = length(filtered_results.successful_indices);
filter_metadata.summary.n_plausible = length(filtered_results.plausible_indices);
filter_metadata.summary.n_plausible_successful = length(filtered_results.plausible_successful);
filter_metadata.summary.plausible_rate = filter_metadata.summary.n_plausible / filter_metadata.summary.n_successful;

fprintf('\nFiltering Summary:\n');
fprintf('  Original patients: %d\n', filter_metadata.summary.n_original);
fprintf('  Successful simulations: %d\n', filter_metadata.summary.n_successful);
fprintf('  Plausible patients: %d\n', filter_metadata.summary.n_plausible);
fprintf('  Plausible success rate: %.1f%%\n', 100*filter_metadata.summary.plausible_rate);

%% Optional: Detailed Filter Analysis
if nargout > 1
    filter_metadata.detailed_analysis = analyze_filter_performance(output_data, config, filter_metadata);
end

end

function analysis = analyze_filter_performance(output_data, config, filter_metadata)
%ANALYZE_FILTER_PERFORMANCE Analyze which filters are most restrictive
%
% Provides detailed analysis of filter performance to help identify
% which filters are removing the most patients.

analysis = struct();
analysis.filter_impact = struct();

fprintf('\nDetailed Filter Analysis:\n');

for i = 1:length(config.filters.names)
    filter_name = config.filters.names{i};
    
    % Check if this filter corresponds to an output
    output_idx = find(strcmp(config.outputs.names, filter_name));
    
    if isempty(output_idx)
        continue;
    end
    
    filter_config = config.filters.(filter_name);
    output_values = output_data(:, output_idx);
    
    % Calculate filter statistics
    valid_values = output_values(~isnan(output_values));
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