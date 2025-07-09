function PSA_PRCC_wrapper(params_in, filtered_results, output_data, mode)
%PSA_PRCC_WRAPPER Wrapper for PSA_PRCC to work with new workflow
%
% This function provides compatibility between the new PSA workflow and
% the existing PSA_PRCC function. It handles the conversion between new
% and legacy data structures.
%
% Inputs:
%   params_in        - Parameter structure from PSA_setup
%   filtered_results - Filtered results from PSA_filter_patients
%   output_data      - Output data matrix from PSA_extract_outputs
%   mode            - 'plausible' or 'all' (optional, default 'plausible')
%
% Example:
%   PSA_PRCC_wrapper(params_in, filtered_results, output_data, 'plausible');

if nargin < 4
    mode = 'plausible';
end

%% Create Legacy-Compatible params_out Structure
params_out_legacy = struct();

% Basic structure
params_out_legacy.names = {}; % Will be populated based on available data
params_out_legacy.post = output_data;

% Patient indices
params_out_legacy.iPatient = filtered_results.successful_indices;
params_out_legacy.iHealthy = filtered_results.plausible_healthy;
params_out_legacy.iPlaus = filtered_results.plausible_indices;
params_out_legacy.iPatientPlaus = filtered_results.plausible_successful;

% Try to populate output names if available
if isfield(filtered_results, 'output_names')
    params_out_legacy.names = filtered_results.output_names;
else
    % Create generic names
    for i = 1:size(output_data, 2)
        params_out_legacy.names{i} = sprintf('Output_%d', i);
    end
end

%% Call Original PSA_PRCC Function
try
    PSA_PRCC(params_in, params_out_legacy, mode);
catch ME
    warning('PSA_PRCC failed: %s', ME.message);
    
    % Fallback: Simple correlation analysis
    fprintf('Running fallback correlation analysis...\n');
    run_simple_correlation_analysis(params_in, params_out_legacy, mode);
end

end

function run_simple_correlation_analysis(params_in, params_out, mode)
%RUN_SIMPLE_CORRELATION_ANALYSIS Simple fallback correlation analysis
%
% Performs basic Spearman correlation analysis between parameters and outputs

% Select indices based on mode
switch lower(mode)
    case 'plausible'
        if isfield(params_out, 'iPatientPlaus')
            indices = params_out.iPatientPlaus;
        else
            indices = params_out.iPlaus;
        end
    case 'all'
        indices = params_out.iPatient;
    otherwise
        error('Unknown mode: %s', mode);
end

if isempty(indices)
    warning('No valid indices found for correlation analysis');
    return;
end

% Extract parameter values
n_params = length(params_in.names);
param_matrix = zeros(length(indices), n_params);

for i = 1:n_params
    param_name = params_in.names{i};
    if isfield(params_in, param_name) && isfield(params_in.(param_name), 'LHS')
        param_matrix(:, i) = params_in.(param_name).LHS(indices);
    end
end

% Extract output values
output_matrix = params_out.post(indices, :);

% Calculate correlations
[rho, pval] = corr(param_matrix, output_matrix, 'Type', 'Spearman', 'rows', 'complete');

% Display results
fprintf('\nCorrelation Analysis Results (%s patients):\n', mode);
fprintf('Number of patients: %d\n', length(indices));
fprintf('Number of parameters: %d\n', n_params);
fprintf('Number of outputs: %d\n', size(output_matrix, 2));

% Show significant correlations
significance_threshold = 0.05;
fprintf('\nSignificant correlations (p < %.3f):\n', significance_threshold);

for i = 1:n_params
    for j = 1:size(output_matrix, 2)
        if pval(i, j) < significance_threshold
            param_name = params_in.names{i};
            if j <= length(params_out.names)
                output_name = params_out.names{j};
            else
                output_name = sprintf('Output_%d', j);
            end
            
            fprintf('  %s -> %s: rho = %.3f, p = %.3f\n', ...
                param_name, output_name, rho(i, j), pval(i, j));
        end
    end
end

end