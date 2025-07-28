function prcc_results = run_prcc_analysis(params_in, output_data, output_names, filtered_results, config)
%RUN_PRCC_ANALYSIS Perform PRCC analysis and return structured results
%
% This function performs Partial Rank Correlation Coefficient analysis
% and returns results in a structured format suitable for visualization.
%
% Inputs:
%   params_in        - Parameter structure from PSA_generate_parameters
%   output_data      - Matrix of outputs (patients x outputs)
%   output_names     - Cell array of output names
%   filtered_results - Filtered patient indices
%   config          - PSA configuration
%
% Outputs:
%   prcc_results    - Structure containing PRCC analysis results:
%                     .prcc_values - Matrix of correlation coefficients
%                     .p_values    - Matrix of p-values
%                     .significant - Logical matrix of significant correlations
%                     .n_patients  - Number of patients used in analysis

plausible_indices = filtered_results.plausible_successful;
n_params = length(params_in.names);
n_outputs = length(output_names);

if isempty(plausible_indices)
    fprintf('No plausible patients for sensitivity analysis\n');
    prcc_results = struct();
    return;
end

fprintf('Running PRCC analysis on %d patients, %d parameters, %d outputs...\n', ...
    length(plausible_indices), n_params, n_outputs);

% Extract parameter matrix
param_matrix = zeros(length(plausible_indices), n_params);
for i = 1:n_params
    param_name = params_in.names{i};
    if isfield(params_in, param_name) && isfield(params_in.(param_name), 'LHS')
        param_matrix(:, i) = params_in.(param_name).LHS(plausible_indices);
    end
end

% Extract output matrix
output_matrix = output_data(plausible_indices, :);

% Remove NaN values
valid_rows = all(~isnan(param_matrix), 2) & all(~isnan(output_matrix), 2);
param_matrix = param_matrix(valid_rows, :);
output_matrix = output_matrix(valid_rows, :);

if size(param_matrix, 1) < 10
    fprintf('Warning: Only %d valid patients for correlation analysis\n', size(param_matrix, 1));
end

% Calculate PRCC using existing function
prcc_calc_results = calculate_prcc(param_matrix, output_matrix, config.significance_level);

% Structure results for output
prcc_results = struct();
prcc_results.prcc_values = prcc_calc_results.prcc_values;
prcc_results.p_values = prcc_calc_results.p_values;
prcc_results.significant = prcc_calc_results.significant;
prcc_results.n_patients = size(param_matrix, 1);

% Display significant correlations
fprintf('\nSignificant correlations (p < %.3f):\n', config.significance_level);

n_significant = 0;
for i = 1:n_params
    for j = 1:n_outputs
        if prcc_results.significant(i, j)
            param_name = params_in.names{i};
            output_name = output_names{j};
            
            fprintf('  %s -> %s: PRCC = %.3f, p = %.3f\n', ...
                param_name, output_name, prcc_results.prcc_values(i, j), prcc_results.p_values(i, j));
            n_significant = n_significant + 1;
        end
    end
end

if n_significant == 0
    fprintf('  No significant correlations found\n');
else
    fprintf('Total significant correlations: %d/%d (%.1f%%)\n', ...
        n_significant, n_params * n_outputs, n_significant/(n_params * n_outputs)*100);
end

end