function PSA_PRCC(params_in, output_data, output_names, filtered_results, config)
%PSA_PRCC Perform Partial Rank Correlation Coefficient analysis
%
% This is a simplified, direct implementation without legacy structures.
%
% Inputs:
%   params_in        - Parameter structure from PSA_setup
%   output_data      - Matrix of outputs (patients x outputs)
%   output_names     - Cell array of output names
%   filtered_results - Filtered patient indices
%   config          - PSA configuration

plausible_indices = filtered_results.plausible_successful;
n_params = length(params_in.names);
n_outputs = length(output_names);

if isempty(plausible_indices)
    fprintf('No plausible patients for sensitivity analysis\n');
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

% Calculate correlations
method = config.prcc_method;
[rho, pval] = corr(param_matrix, output_matrix, 'Type', method, 'rows', 'complete');

% Display significant correlations
significance_threshold = config.significance_level;
fprintf('\nSignificant correlations (p < %.3f, %s method):\n', significance_threshold, method);

n_significant = 0;
for i = 1:n_params
    for j = 1:n_outputs
        if pval(i, j) < significance_threshold
            param_name = params_in.names{i};
            output_name = output_names{j};
            
            fprintf('  %s -> %s: rho = %.3f, p = %.3f\n', ...
                param_name, output_name, rho(i, j), pval(i, j));
            n_significant = n_significant + 1;
        end
    end
end

if n_significant == 0
    fprintf('  No significant correlations found\n');
end

% Create simple correlation heatmap if requested
if n_significant > 0
    create_correlation_heatmap(rho, pval, params_in.names, output_names, significance_threshold);
end

end

function create_correlation_heatmap(rho, pval, param_names, output_names, significance_threshold)
%CREATE_CORRELATION_HEATMAP Create a simple correlation heatmap

% Only show significant correlations
rho_sig = rho;
rho_sig(pval >= significance_threshold) = 0;

% Create figure
figure;
imagesc(rho_sig);
colorbar;
colormap([-1 1]);
caxis([-1 1]);

% Labels
set(gca, 'XTick', 1:length(output_names), 'XTickLabel', output_names);
set(gca, 'YTick', 1:length(param_names), 'YTickLabel', param_names);
xtickangle(45);

title('Significant Parameter-Output Correlations');
xlabel('Outputs');
ylabel('Parameters');

end