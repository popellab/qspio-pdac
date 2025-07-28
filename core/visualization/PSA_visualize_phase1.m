function fig_handles = PSA_visualize_phase1(results, params_in, config, varargin)
%PSA_VISUALIZE_PHASE1 Generate all Phase 1 sensitivity analysis visualizations
%
% Creates a comprehensive set of Phase 1 visualizations for Parameter 
% Sensitivity Analysis including enhanced PRCC heatmaps, parameter ranking
% plots, and tornado plots. This is the main entry point for Phase 1 
% visualization workflow.
%
% Inputs:
%   results   - PSA results structure from PSA_extract_outputs
%   params_in - Parameter structure from PSA_generate_parameters  
%   config    - PSA configuration from PSA_config
%   varargin  - Optional name-value pairs:
%               'SavePath' - Directory for saving figures (default: './figures')
%               'Format' - Output format: 'png', 'svg', 'eps' (default: 'png')
%               'FontSize' - Text sizing (default: 12)
%               'PlotTypes' - Cell array of plots to generate (default: all)
%                           Options: 'heatmap', 'ranking', 'tornado'
%               'CreateSummary' - Generate summary report (default: true)
%
% Outputs:
%   fig_handles - Structure containing all figure handles organized by type

% Parse inputs
p = inputParser;
addParameter(p, 'SavePath', './figures', @ischar);
addParameter(p, 'Format', 'png', @ischar);
addParameter(p, 'FontSize', 12, @isnumeric);
addParameter(p, 'PlotTypes', {'heatmap', 'ranking', 'tornado'}, @iscell);
addParameter(p, 'CreateSummary', true, @islogical);
parse(p, varargin{:});
opts = p.Results;

% Ensure save directory exists
if ~exist(opts.SavePath, 'dir')
    mkdir(opts.SavePath);
    fprintf('Created figures directory: %s\n', opts.SavePath);
end

% Initialize output structure
fig_handles = struct();

fprintf('=== Starting Phase 1 PSA Visualization ===\n');

%% 1. Enhanced PRCC Heatmap
if ismember('heatmap', opts.PlotTypes)
    fprintf('\n1. Generating Enhanced PRCC Heatmap...\n');
    try
        fig_handles.heatmap = PSA_plot_sensitivity_heatmap(results, params_in, config, ...
            'SavePath', opts.SavePath, ...
            'Format', opts.Format, ...
            'FontSize', opts.FontSize, ...
            'ClusterParameters', true, ...
            'ShowValues', false);
        fprintf('   ✓ PRCC heatmap completed\n');
    catch ME
        fprintf('   ✗ PRCC heatmap failed: %s\n', ME.message);
        fig_handles.heatmap = [];
    end
end

%% 2. Parameter Ranking Plots
if ismember('ranking', opts.PlotTypes)
    fprintf('\n2. Generating Parameter Ranking Plots...\n');
    try
        fig_handles.ranking = PSA_plot_parameter_ranking(results, params_in, config, ...
            'SavePath', opts.SavePath, ...
            'Format', opts.Format, ...
            'FontSize', opts.FontSize, ...
            'TopN', 10, ...
            'ColorByCategory', true, ...
            'ShowSignificanceOnly', false);
        fprintf('   ✓ Parameter ranking plots completed (%d plots)\n', length(fig_handles.ranking));
    catch ME
        fprintf('   ✗ Parameter ranking plots failed: %s\n', ME.message);
        fig_handles.ranking = [];
    end
end

%% 3. Tornado Plots
if ismember('tornado', opts.PlotTypes)
    fprintf('\n3. Generating Tornado Plots...\n');
    try
        % Generate tornado plots for key outputs (first 3 by default)
        n_outputs = length(results.output_names);
        n_tornado_plots = min(3, n_outputs);
        
        fig_handles.tornado = [];
        for i = 1:n_tornado_plots
            output_name = results.output_names{i};
            fprintf('   Creating tornado plot for: %s\n', output_name);
            
            tornado_fig = PSA_plot_tornado(results, params_in, config, ...
                'SavePath', opts.SavePath, ...
                'Format', opts.Format, ...
                'FontSize', opts.FontSize, ...
                'OutputIndex', i, ...
                'TopN', 15, ...
                'ShowBaseline', true);
            
            fig_handles.tornado = [fig_handles.tornado, tornado_fig];
        end
        fprintf('   ✓ Tornado plots completed (%d plots)\n', length(fig_handles.tornado));
    catch ME
        fprintf('   ✗ Tornado plots failed: %s\n', ME.message);
        fig_handles.tornado = [];
    end
end

%% 4. Generate Summary Report
if opts.CreateSummary
    fprintf('\n4. Generating Summary Report...\n');
    try
        create_phase1_summary(results, params_in, config, opts);
        fprintf('   ✓ Summary report completed\n');
    catch ME
        fprintf('   ✗ Summary report failed: %s\n', ME.message);
    end
end

%% Summary
total_figures = count_total_figures(fig_handles);
fprintf('\n=== Phase 1 Visualization Complete ===\n');
fprintf('Total figures generated: %d\n', total_figures);
fprintf('Figures saved to: %s\n', opts.SavePath);

if total_figures > 0
    fprintf('\nGenerated visualizations:\n');
    if isfield(fig_handles, 'heatmap') && ~isempty(fig_handles.heatmap)
        fprintf('  - PRCC Heatmap (1 figure)\n');
    end
    if isfield(fig_handles, 'ranking') && ~isempty(fig_handles.ranking)
        fprintf('  - Parameter Rankings (%d figures)\n', length(fig_handles.ranking));
    end
    if isfield(fig_handles, 'tornado') && ~isempty(fig_handles.tornado)
        fprintf('  - Tornado Plots (%d figures)\n', length(fig_handles.tornado));
    end
end

end

%% Helper Functions

function total = count_total_figures(fig_handles)
%COUNT_TOTAL_FIGURES Count total number of figures generated

total = 0;
field_names = fieldnames(fig_handles);

for i = 1:length(field_names)
    field_data = fig_handles.(field_names{i});
    if ~isempty(field_data)
        total = total + length(field_data);
    end
end
end

function create_phase1_summary(results, params_in, config, opts)
%CREATE_PHASE1_SUMMARY Generate a text summary of the analysis

summary_file = fullfile(opts.SavePath, 'PSA_Phase1_Summary.txt');
fid = fopen(summary_file, 'w');

if fid == -1
    error('Could not create summary file: %s', summary_file);
end

try
    % Header
    fprintf(fid, '=====================================\n');
    fprintf(fid, 'PSA Phase 1 Visualization Summary\n');
    fprintf(fid, '=====================================\n');
    fprintf(fid, 'Generated: %s\n', datestr(now));
    fprintf(fid, '\n');
    
    % Analysis Overview
    fprintf(fid, 'ANALYSIS OVERVIEW\n');
    fprintf(fid, '-----------------\n');
    fprintf(fid, 'Number of parameters: %d\n', length(params_in.names));
    fprintf(fid, 'Number of outputs: %d\n', length(results.output_names));
    
    if isfield(results, 'filtered_results')
        n_total = results.filtered_results.n_total;
        n_plausible = results.filtered_results.n_plausible;
        fprintf(fid, 'Total patients simulated: %d\n', n_total);
        fprintf(fid, 'Plausible patients: %d (%.1f%%)\n', n_plausible, n_plausible/n_total*100);
    end
    fprintf(fid, '\n');
    
    % Parameters
    fprintf(fid, 'PARAMETERS ANALYZED\n');
    fprintf(fid, '-------------------\n');
    for i = 1:length(params_in.names)
        fprintf(fid, '%2d. %s\n', i, params_in.names{i});
    end
    fprintf(fid, '\n');
    
    % Outputs
    fprintf(fid, 'OUTPUTS ANALYZED\n');
    fprintf(fid, '----------------\n');
    for i = 1:length(results.output_names)
        fprintf(fid, '%2d. %s\n', i, results.output_names{i});
    end
    fprintf(fid, '\n');
    
    % Key Findings (if PRCC results available)
    if isfield(results, 'prcc_results')
        fprintf(fid, 'KEY SENSITIVITY FINDINGS\n');
        fprintf(fid, '------------------------\n');
        
        prcc_data = results.prcc_results;
        rho = prcc_data.prcc_values;
        pval = prcc_data.p_values;
        
        % Find strongest correlations
        [max_corr_val, max_idx] = max(abs(rho(:)));
        [param_idx, output_idx] = ind2sub(size(rho), max_idx);
        
        fprintf(fid, 'Strongest correlation: %.3f\n', rho(param_idx, output_idx));
        fprintf(fid, '  Parameter: %s\n', params_in.names{param_idx});
        fprintf(fid, '  Output: %s\n', results.output_names{output_idx});
        fprintf(fid, '  p-value: %.3e\n', pval(param_idx, output_idx));
        fprintf(fid, '\n');
        
        % Count significant correlations
        n_significant = sum(pval(:) < 0.05);
        total_correlations = numel(pval);
        fprintf(fid, 'Significant correlations (p < 0.05): %d/%d (%.1f%%)\n', ...
            n_significant, total_correlations, n_significant/total_correlations*100);
        fprintf(fid, '\n');
    end
    
    % Visualization Details
    fprintf(fid, 'VISUALIZATIONS GENERATED\n');
    fprintf(fid, '------------------------\n');
    fprintf(fid, 'Format: %s\n', upper(opts.Format));
    fprintf(fid, 'Font size: %d pt\n', opts.FontSize);
    fprintf(fid, 'Save path: %s\n', opts.SavePath);
    fprintf(fid, '\n');
    
    if ismember('heatmap', opts.PlotTypes)
        fprintf(fid, '1. Enhanced PRCC Heatmap\n');
        fprintf(fid, '   - Hierarchical clustering applied\n');
        fprintf(fid, '   - Statistical significance indicated\n');
        fprintf(fid, '   - Red-blue diverging color scheme\n');
        fprintf(fid, '\n');
    end
    
    if ismember('ranking', opts.PlotTypes)
        fprintf(fid, '2. Parameter Ranking Plots\n');
        fprintf(fid, '   - Separate plot for each output\n');
        fprintf(fid, '   - Parameters ranked by |PRCC| value\n');
        fprintf(fid, '   - Color coded by parameter category\n');
        fprintf(fid, '\n');
    end
    
    if ismember('tornado', opts.PlotTypes)
        fprintf(fid, '3. Tornado Plots\n');
        fprintf(fid, '   - Parameter impact ranges shown\n');
        fprintf(fid, '   - Sorted by impact magnitude\n');
        fprintf(fid, '   - Baseline reference line included\n');
        fprintf(fid, '\n');
    end
    
    % Footer
    fprintf(fid, '=====================================\n');
    fprintf(fid, 'End of Summary\n');
    fprintf(fid, '=====================================\n');
    
    fclose(fid);
    fprintf('Summary saved to: %s\n', summary_file);
    
catch ME
    fclose(fid);
    rethrow(ME);
end
end