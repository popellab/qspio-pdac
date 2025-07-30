%% PSA Results Visualization Script - PDAC 2025
%
% Creates visualizations from PSA results including sensitivity analysis,
% waterfall plots, and patient stratification.

%% Load PSA Results
% Default to using workspace results
if ~exist('results', 'var') || ~exist('metadata', 'var') || ~exist('filtered_results', 'var')
    fprintf('⚠️ PSA results not found in workspace or cache.\n');
    fprintf('Run the following commands in PSA_script_PDAC.m:\n');
    fprintf('  [results, metadata] = batch_execute(''collect_results'', state_file);\n');
    fprintf('Then run PSA postprocessing and filtering pipeline.\n');
    return;
end

%% Create Visualizations
plausible_indices = filtered_results.plausible_successful;

if length(plausible_indices) >= 10
    % Extract matrices for sensitivity analysis
    param_matrix = zeros(length(plausible_indices), length(params_in.names));
    for i = 1:length(params_in.names)
        param_name = params_in.names{i};
        if isfield(params_in, param_name) && isfield(params_in.(param_name), 'LHS')
            param_matrix(:, i) = params_in.(param_name).LHS(plausible_indices);
        end
    end
    output_matrix = output_data(plausible_indices, :);
    
    % Calculate PRCC and create visualizations
    prcc_results = calculate_prcc(param_matrix, output_matrix, psa_config.significance_level);
    
    fig1 = PSA_plot_sensitivity_heatmap(prcc_results.prcc_values, prcc_results.p_values, ...
        params_in.names, output_names);
    
    fig2 = PSA_plot_waterfall_enhanced(results, filtered_results, params_in, psa_config, ...
        'Parameter', params_in.names{1}, 'ResponseSampling', 'clinical');
    
    fig3 = PSA_plot_patient_stratification(params_in, output_data, output_names, filtered_results, ...
        'Method', 'tsne', 'ColorBy', 'outcome', 'OutcomeIndex', 1);
    
    % Create parameter ranking and tornado plots for top 3 outputs
    n_outputs_to_plot = min(3, length(output_names));
    fig_ranking = [];
    fig_tornado = [];
    for output_idx = 1:n_outputs_to_plot
        fig_ranking = [fig_ranking, PSA_plot_parameter_ranking(prcc_results.prcc_values, ...
            prcc_results.p_values, params_in.names, output_names{output_idx}, output_idx)];
        fig_tornado = [fig_tornado, PSA_plot_tornado(param_matrix, output_matrix(:, output_idx), ...
            params_in.names, output_names{output_idx})];
    end
    
    fprintf('Created %d visualization figures for %d plausible patients\n', ...
        3 + length(fig_ranking) + length(fig_tornado), length(plausible_indices));
    
else
    fprintf('Insufficient plausible patients (%d) for visualization\n', length(plausible_indices));
end
