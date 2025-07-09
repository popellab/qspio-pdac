function [output_data, extraction_metadata] = PSA_extract_outputs(results, simulation_metadata, config, postprocessed_data)
%PSA_EXTRACT_OUTPUTS Extract specified outputs from simulation results
%
% This function extracts the outputs of interest from simulation results
% based on the configuration. It handles different output types (species,
% parameters, compartments, and postprocessed values).
%
% Inputs:
%   results              - Array of simulation results from PSA_simulate
%   simulation_metadata  - Metadata from PSA_simulate
%   config              - PSA configuration from PSA_config
%   postprocessed_data  - Optional postprocessed data (e.g., from PSA_post)
%
% Outputs:
%   output_data          - Matrix of extracted outputs (patients x outputs)
%   extraction_metadata  - Metadata about extraction process
%
% Example:
%   [output_data, metadata] = PSA_extract_outputs(results, sim_metadata, config);

%% Initialize
n_patients = length(results);
n_outputs = length(config.outputs.names);

output_data = NaN(n_patients, n_outputs);
extraction_metadata = struct();
extraction_metadata.output_names = config.outputs.names;
extraction_metadata.output_descriptions = cell(n_outputs, 1);
extraction_metadata.extraction_errors = cell(n_patients, n_outputs);

% Get successful simulation indices
successful_indices = find(simulation_metadata.status == 1);

fprintf('Extracting outputs from %d successful simulations...\n', length(successful_indices));

%% Extract Outputs
for i = 1:n_outputs
    output_name = config.outputs.names{i};
    output_config = config.outputs.(output_name);
    extraction_metadata.output_descriptions{i} = output_config.description;
    
    fprintf('  Extracting %s (%s)...\n', output_name, output_config.description);
    
    for j = 1:length(successful_indices)
        patient_idx = successful_indices(j);
        
        try
            value = extract_single_output(results(patient_idx).simData, output_config, ...
                                        output_name, postprocessed_data, patient_idx);
            output_data(patient_idx, i) = value;
            
        catch ME
            extraction_metadata.extraction_errors{patient_idx, i} = ME.message;
            % Leave as NaN
        end
    end
end

%% Summary Statistics
extraction_metadata.summary = struct();
extraction_metadata.summary.n_successful_extractions = sum(~isnan(output_data), 1);
extraction_metadata.summary.extraction_success_rate = mean(~isnan(output_data), 1);

fprintf('Extraction Summary:\n');
for i = 1:n_outputs
    success_rate = extraction_metadata.summary.extraction_success_rate(i);
    fprintf('  %s: %.1f%% success\n', config.outputs.names{i}, 100*success_rate);
end

end

function value = extract_single_output(sim_data, output_config, output_name, postprocessed_data, patient_idx)
%EXTRACT_SINGLE_OUTPUT Extract a single output value from simulation data
%
% Handles different output types: species, parameter, compartment, post

switch lower(output_config.type)
    case 'species'
        % Extract species value from specific compartment
        if ~isfield(output_config, 'compartment') || ~isfield(output_config, 'species_name')
            error('Species output requires "compartment" and "species_name" fields');
        end
        
        full_name = sprintf('%s.%s', output_config.compartment, output_config.species_name);
        [~, data, ~] = selectbyname(sim_data, full_name);
        
        if isfield(output_config, 'time_point')
            value = data(output_config.time_point);
        else
            value = data(end);  % Default to end time
        end
        
    case 'parameter'
        % Extract parameter value (usually constant)
        [~, data, ~] = selectbyname(sim_data, output_name);
        value = data(end);
        
    case 'compartment'
        % Extract compartment volume
        [~, data, ~] = selectbyname(sim_data, output_name);
        
        if isfield(output_config, 'time_point')
            value = data(output_config.time_point);
        else
            value = data(end);  % Default to end time
        end
        
    case 'post'
        % Extract postprocessed value
        if isempty(postprocessed_data)
            error('Postprocessed data required for output type "post"');
        end
        
        % Find the output in postprocessed data
        data_names = postprocessed_data(patient_idx).simData.DataNames;
        data_idx = find(strcmp(data_names, output_name));
        
        if isempty(data_idx)
            error('Postprocessed output "%s" not found in data', output_name);
        end
        
        data = postprocessed_data(patient_idx).simData.Data(:, data_idx);
        
        if isfield(output_config, 'time_point')
            value = data(output_config.time_point);
        else
            value = data(end);  % Default to end time
        end
        
    case 'pre'
        % Extract pre-treatment value (first time point)
        if isempty(postprocessed_data)
            error('Postprocessed data required for output type "pre"');
        end
        
        % Find the output in postprocessed data
        data_names = postprocessed_data(patient_idx).simData.DataNames;
        data_idx = find(strcmp(data_names, output_name));
        
        if isempty(data_idx)
            error('Postprocessed output "%s" not found in data', output_name);
        end
        
        data = postprocessed_data(patient_idx).simData.Data(:, data_idx);
        value = data(1);  % First time point
        
    otherwise
        error('Unknown output type: %s', output_config.type);
end

% Validate output
if isempty(value) || ~isfinite(value)
    error('Invalid output value extracted');
end

end