function [output_data, extraction_metadata] = PSA_extract_outputs_v2(results, simulation_metadata, filtered_results, config, postprocessed_data)
%PSA_EXTRACT_OUTPUTS_V2 Extract specified outputs from filtered simulation results
%
% This function extracts the outputs of interest for sensitivity analysis
% from simulation results. It works with filtered results and uses clearer
% nomenclature for output types.
%
% Output Types:
%   'species'    - Model species (e.g., cell counts)
%   'parameter'  - Model parameters
%   'compartment'- Compartment volumes
%   'calculated' - Postprocessed values (ratios, densities, etc.)
%   'baseline'   - Initial/pretreatment values
%   'final'      - End-of-simulation values
%
% Inputs:
%   results              - Array of simulation results from PSA_simulate
%   simulation_metadata  - Metadata from PSA_simulate
%   filtered_results     - Filtered patient indices from PSA_filter_patients_v2
%   config              - PSA configuration from PSA_config
%   postprocessed_data  - Optional postprocessed data (e.g., from PSA_post)
%
% Outputs:
%   output_data          - Matrix of extracted outputs (patients x outputs)
%   extraction_metadata  - Metadata about extraction process
%
% Example:
%   [output_data, metadata] = PSA_extract_outputs_v2(results, sim_metadata, filtered_results, config, postprocessed_data);

%% Initialize
n_patients = length(results);
output_names = fieldnames(config.outputs);
n_outputs = length(output_names);

output_data = NaN(n_patients, n_outputs);
extraction_metadata = struct();
extraction_metadata.output_names = output_names;
extraction_metadata.output_descriptions = cell(n_outputs, 1);
extraction_metadata.extraction_errors = cell(n_patients, n_outputs);

% Use plausible patients for extraction
plausible_indices = filtered_results.plausible_successful;

fprintf('Extracting %d PSA outputs from %d plausible patients...\n', n_outputs, length(plausible_indices));

%% Extract Outputs
for i = 1:n_outputs
    output_name = output_names{i};
    output_config = config.outputs.(output_name);
    extraction_metadata.output_descriptions{i} = output_config.description;
    
    fprintf('  Extracting %s (%s)...\n', output_name, output_config.description);
    
    n_extracted = 0;
    
    for j = 1:length(plausible_indices)
        patient_idx = plausible_indices(j);
        
        try
            value = extract_single_output(results(patient_idx).simData, output_config, ...
                                        postprocessed_data, patient_idx);
            output_data(patient_idx, i) = value;
            n_extracted = n_extracted + 1;
            
        catch ME
            extraction_metadata.extraction_errors{patient_idx, i} = ME.message;
            % Leave as NaN
        end
    end
    
    fprintf('    Successfully extracted: %d/%d patients\n', n_extracted, length(plausible_indices));
end

%% Create Output Names Array for Compatibility
extraction_metadata.output_names_array = output_names;

%% Summary Statistics
extraction_metadata.summary = struct();
extraction_metadata.summary.n_plausible_patients = length(plausible_indices);
extraction_metadata.summary.n_successful_extractions = sum(~isnan(output_data), 1);
extraction_metadata.summary.extraction_success_rate = sum(~isnan(output_data), 1) / length(plausible_indices);

fprintf('\nExtraction Summary:\n');
fprintf('  Plausible patients: %d\n', extraction_metadata.summary.n_plausible_patients);
for i = 1:n_outputs
    success_rate = extraction_metadata.summary.extraction_success_rate(i);
    fprintf('  %s: %.1f%% success (%d/%d)\n', output_names{i}, 100*success_rate, ...
        extraction_metadata.summary.n_successful_extractions(i), length(plausible_indices));
end

end

function value = extract_single_output(sim_data, output_config, postprocessed_data, patient_idx)
%EXTRACT_SINGLE_OUTPUT Extract a single output value from simulation data
%
% Handles different output types with clearer nomenclature

switch lower(output_config.type)
    case 'species'
        % Extract species value from specific compartment
        if ~isfield(output_config, 'compartment')
            error('Species output requires "compartment" field');
        end
        
        full_name = sprintf('%s.%s', output_config.compartment, output_config.name);
        [~, data, ~] = selectbyname(sim_data, full_name);
        
        if isempty(data)
            error('Species "%s" not found in simulation data', full_name);
        end
        
        value = get_value_at_timepoint(data, output_config.timepoint);
        
    case 'parameter'
        % Extract parameter value (usually constant)
        [~, data, ~] = selectbyname(sim_data, output_config.name);
        
        if isempty(data)
            error('Parameter "%s" not found in simulation data', output_config.name);
        end
        
        value = data(end);  % Parameters are typically constant
        
    case 'compartment'
        % Extract compartment volume
        [~, data, ~] = selectbyname(sim_data, output_config.name);
        
        if isempty(data)
            error('Compartment "%s" not found in simulation data', output_config.name);
        end
        
        value = get_value_at_timepoint(data, output_config.timepoint);
        
    case 'calculated'
        % Extract calculated/postprocessed value
        if isempty(postprocessed_data)
            error('Postprocessed data required for calculated output type');
        end
        
        % Find the output in postprocessed data
        if ~isfield(postprocessed_data(patient_idx), 'simData') || ...
           ~isfield(postprocessed_data(patient_idx).simData, 'DataNames')
            error('Postprocessed data structure incomplete for patient %d', patient_idx);
        end
        
        data_names = postprocessed_data(patient_idx).simData.DataNames;
        data_idx = find(strcmp(data_names, output_config.name));
        
        if isempty(data_idx)
            error('Calculated output "%s" not found in postprocessed data', output_config.name);
        end
        
        data = postprocessed_data(patient_idx).simData.Data(:, data_idx);
        value = get_value_at_timepoint(data, output_config.timepoint);
        
    case 'baseline'
        % Extract baseline value (first time point)
        if isempty(postprocessed_data)
            error('Postprocessed data required for baseline output type');
        end
        
        data_names = postprocessed_data(patient_idx).simData.DataNames;
        data_idx = find(strcmp(data_names, output_config.name));
        
        if isempty(data_idx)
            error('Baseline output "%s" not found in postprocessed data', output_config.name);
        end
        
        data = postprocessed_data(patient_idx).simData.Data(:, data_idx);
        value = data(1);  % First time point
        
    case 'final'
        % Extract final value (last time point)
        if isempty(postprocessed_data)
            error('Postprocessed data required for final output type');
        end
        
        data_names = postprocessed_data(patient_idx).simData.DataNames;
        data_idx = find(strcmp(data_names, output_config.name));
        
        if isempty(data_idx)
            error('Final output "%s" not found in postprocessed data', output_config.name);
        end
        
        data = postprocessed_data(patient_idx).simData.Data(:, data_idx);
        value = data(end);  % Last time point
        
    otherwise
        error('Unknown output type: %s', output_config.type);
end

% Validate output
if isempty(value) || ~isfinite(value)
    error('Invalid output value extracted');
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