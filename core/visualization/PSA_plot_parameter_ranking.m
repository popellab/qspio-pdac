function fig_handles = PSA_plot_parameter_ranking(results, params_in, config, varargin)
%PSA_PLOT_PARAMETER_RANKING Create parameter ranking plots by influence
%
% Creates horizontal bar charts showing parameters ranked by their influence
% (absolute PRCC values) on key outcomes. Separate plots are generated for
% different outputs with color coding by parameter category.
%
% Inputs:
%   results   - PSA results structure from PSA_extract_outputs
%   params_in - Parameter structure from PSA_generate_parameters  
%   config    - PSA configuration from PSA_config
%   varargin  - Optional name-value pairs:
%               'SavePath' - Directory for saving figures (default: pwd)
%               'Format' - Output format: 'png', 'svg', 'eps' (default: 'png')
%               'FontSize' - Text sizing (default: 12)
%               'FigureSize' - [width, height] in pixels (default: auto)
%               'TopN' - Number of top parameters to show (default: 10)
%               'MinPRCC' - Minimum |PRCC| to display (default: 0.1)
%               'ColorByCategory' - Color code by parameter type (default: true)
%               'ShowSignificanceOnly' - Only show significant correlations (default: false)
%
% Outputs:
%   fig_handles - Array of figure handles for saving/manipulation

% Parse inputs
p = inputParser;
addParameter(p, 'SavePath', pwd, @ischar);
addParameter(p, 'Format', 'png', @ischar);
addParameter(p, 'FontSize', 12, @isnumeric);
addParameter(p, 'FigureSize', [], @isnumeric);
addParameter(p, 'TopN', 10, @isnumeric);
addParameter(p, 'MinPRCC', 0.1, @isnumeric);
addParameter(p, 'ColorByCategory', true, @islogical);
addParameter(p, 'ShowSignificanceOnly', false, @islogical);
parse(p, varargin{:});
opts = p.Results;

% Extract data
if isfield(results, 'prcc_results')
    prcc_data = results.prcc_results;
    output_names = results.output_names;
    param_names = params_in.names;
else
    error('PRCC results not found in results structure. Run PSA_PRCC first.');
end

rho = prcc_data.prcc_values;
pval = prcc_data.p_values;
n_params = length(param_names);
n_outputs = length(output_names);

fprintf('Creating parameter ranking plots for %d outputs\n', n_outputs);

% Initialize figure handles array
fig_handles = [];

%% Define parameter categories for color coding
param_categories = categorize_parameters(param_names);
category_colors = get_category_colors();

%% Create ranking plot for each output
for output_idx = 1:n_outputs
    output_name = output_names{output_idx};
    
    % Extract correlations for this output
    correlations = rho(:, output_idx);
    p_values = pval(:, output_idx);
    
    % Filter based on significance if requested
    if opts.ShowSignificanceOnly
        significant_mask = p_values < 0.05;
    else
        significant_mask = true(n_params, 1);
    end
    
    % Filter based on minimum |PRCC|
    magnitude_mask = abs(correlations) >= opts.MinPRCC;
    
    % Combine filters
    valid_mask = significant_mask & magnitude_mask;
    
    if sum(valid_mask) == 0
        fprintf('No parameters meet criteria for output: %s\n', output_name);
        continue;
    end
    
    % Extract valid data
    valid_correlations = correlations(valid_mask);
    valid_params = param_names(valid_mask);
    valid_pvals = p_values(valid_mask);
    valid_categories = param_categories(valid_mask);
    
    % Sort by absolute correlation magnitude
    [~, sort_idx] = sort(abs(valid_correlations), 'descend');
    
    % Limit to top N parameters
    n_show = min(opts.TopN, length(sort_idx));
    show_idx = sort_idx(1:n_show);
    
    show_correlations = valid_correlations(show_idx);
    show_params = valid_params(show_idx);
    show_pvals = valid_pvals(show_idx);
    show_categories = valid_categories(show_idx);
    
    %% Create figure
    if isempty(opts.FigureSize)
        fig_width = 800;
        fig_height = max(400, 50 * n_show);
    else
        fig_width = opts.FigureSize(1);
        fig_height = opts.FigureSize(2);
    end
    
    fig = figure('Position', [100 + output_idx*50, 100 + output_idx*50, fig_width, fig_height]);
    fig_handles = [fig_handles, fig];
    
    %% Create horizontal bar chart
    ax = gca;
    
    % Determine colors
    if opts.ColorByCategory
        bar_colors = zeros(n_show, 3);
        for i = 1:n_show
            category = show_categories{i};
            if isfield(category_colors, category)
                bar_colors(i, :) = category_colors.(category);
            else
                bar_colors(i, :) = [0.6, 0.6, 0.6]; % Default gray
            end
        end
    else
        % Color by correlation direction
        bar_colors = zeros(n_show, 3);
        for i = 1:n_show
            if show_correlations(i) > 0
                bar_colors(i, :) = [0.2, 0.6, 0.8]; % Blue for positive
            else
                bar_colors(i, :) = [0.8, 0.3, 0.2]; % Red for negative
            end
        end
    end
    
    % Create horizontal bar plot
    barh_handles = barh(1:n_show, show_correlations);
    
    % Set individual colors
    for i = 1:n_show
        barh_handles.CData(i, :) = bar_colors(i, :);
    end
    
    %% Format plot
    ax.FontSize = opts.FontSize - 2;
    
    % Set y-axis
    set(ax, 'YTick', 1:n_show);
    set(ax, 'YTickLabels', format_parameter_labels(show_params));
    ax.YDir = 'reverse'; % Top parameter at top
    
    % Set x-axis
    x_max = max(abs(show_correlations)) * 1.1;
    xlim([-x_max, x_max]);
    xlabel('Partial Rank Correlation Coefficient', 'FontSize', opts.FontSize);
    
    % Add vertical line at zero
    line([0, 0], ylim, 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);
    
    %% Add significance indicators
    for i = 1:n_show
        p_val = show_pvals(i);
        corr_val = show_correlations(i);
        
        % Determine significance symbol
        if p_val < 0.001
            sig_symbol = '***';
        elseif p_val < 0.01
            sig_symbol = '**';
        elseif p_val < 0.05
            sig_symbol = '*';
        else
            sig_symbol = '';
        end
        
        % Add significance symbol next to bar
        if ~isempty(sig_symbol)
            x_pos = corr_val + sign(corr_val) * x_max * 0.05;
            text(x_pos, i, sig_symbol, 'FontSize', opts.FontSize, ...
                'FontWeight', 'bold', 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'middle');
        end
        
        % Add correlation value
        x_text = corr_val + sign(corr_val) * x_max * 0.15;
        text(x_text, i, sprintf('%.2f', corr_val), 'FontSize', opts.FontSize - 2, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    end
    
    %% Add title and formatting
    title_str = sprintf('Parameter Influence on %s', format_output_name(output_name));
    title(title_str, 'FontSize', opts.FontSize + 2, 'FontWeight', 'bold');
    
    % Add grid for readability
    grid on;
    ax.GridAlpha = 0.3;
    
    %% Add legend for significance levels
    legend_text = {'* p < 0.05', '** p < 0.01', '*** p < 0.001'};
    legend_pos = [0.7, 0.02, 0.25, 0.15];
    annotation('textbox', legend_pos, 'String', legend_text, ...
        'FontSize', opts.FontSize - 2, 'BackgroundColor', 'white', ...
        'EdgeColor', 'black', 'FitBoxToText', 'on');
    
    %% Add category legend if using color coding
    if opts.ColorByCategory
        unique_categories = unique(show_categories);
        if length(unique_categories) > 1
            legend_entries = {};
            legend_colors = [];
            
            for i = 1:length(unique_categories)
                category = unique_categories{i};
                legend_entries{end+1} = format_category_name(category);
                if isfield(category_colors, category)
                    legend_colors(end+1, :) = category_colors.(category);
                else
                    legend_colors(end+1, :) = [0.6, 0.6, 0.6];
                end
            end
            
            % Create dummy plots for legend
            hold on;
            legend_handles = [];
            for i = 1:length(unique_categories)
                h = plot(NaN, NaN, 's', 'MarkerFaceColor', legend_colors(i, :), ...
                    'MarkerEdgeColor', 'k', 'MarkerSize', 8);
                legend_handles(end+1) = h;
            end
            
            legend(legend_handles, legend_entries, 'Location', 'northeast', ...
                'FontSize', opts.FontSize - 2);
        end
    end
    
    %% Save figure if path provided
    if ~isempty(opts.SavePath)
        timestamp = datestr(now, 'yyyymmdd_HHMMSS');
        safe_output_name = regexprep(output_name, '[^a-zA-Z0-9]', '_');
        filename = sprintf('PSA_parameter_ranking_%s_%s', safe_output_name, timestamp);
        filepath = fullfile(opts.SavePath, filename);
        
        switch lower(opts.Format)
            case 'png'
                print(fig, filepath, '-dpng', '-r300');
            case 'svg'
                print(fig, filepath, '-dsvg');
            case 'eps'
                print(fig, filepath, '-depsc2');
        end
        
        fprintf('Parameter ranking plot saved: %s.%s\n', filepath, opts.Format);
    end
end

fprintf('Created %d parameter ranking plots\n', length(fig_handles));

end

%% Helper Functions

function categories = categorize_parameters(param_names)
%CATEGORIZE_PARAMETERS Assign categories to parameters based on naming conventions
%
% Categories: 'kinetic', 'initial', 'binding', 'transport', 'other'

categories = cell(size(param_names));

for i = 1:length(param_names)
    param = lower(param_names{i});
    
    if contains(param, {'k_', 'rate'})
        categories{i} = 'kinetic';
    elseif contains(param, {'n_', 'q_', 'initial', 'ic'})
        categories{i} = 'initial';
    elseif contains(param, {'k50', 'kd', 'bind', 'affinity'})
        categories{i} = 'binding';
    elseif contains(param, {'transport', 'diff', 'perm'})
        categories{i} = 'transport';
    else
        categories{i} = 'other';
    end
end
end

function colors = get_category_colors()
%GET_CATEGORY_COLORS Define colors for different parameter categories

colors.kinetic = [0.8, 0.2, 0.2];     % Red
colors.initial = [0.2, 0.6, 0.2];     % Green  
colors.binding = [0.2, 0.2, 0.8];     % Blue
colors.transport = [0.8, 0.6, 0.2];   % Orange
colors.other = [0.6, 0.6, 0.6];       % Gray
end

function formatted = format_parameter_labels(param_names)
%FORMAT_PARAMETER_LABELS Format parameter names for display

formatted = cell(size(param_names));
for i = 1:length(param_names)
    name = param_names{i};
    
    % Replace underscores with spaces
    name = strrep(name, '_', ' ');
    
    % Capitalize first letter
    if ~isempty(name)
        name(1) = upper(name(1));
    end
    
    % Truncate if too long
    if length(name) > 25
        name = [name(1:22) '...'];
    end
    
    formatted{i} = name;
end
end

function formatted = format_output_name(output_name)
%FORMAT_OUTPUT_NAME Format output name for title display

formatted = output_name;

% Replace underscores with spaces
formatted = strrep(formatted, '_', ' ');

% Capitalize words
words = strsplit(formatted, ' ');
for i = 1:length(words)
    if ~isempty(words{i})
        words{i}(1) = upper(words{i}(1));
    end
end
formatted = strjoin(words, ' ');
end

function formatted = format_category_name(category)
%FORMAT_CATEGORY_NAME Format category name for legend display

formatted = category;
if ~isempty(formatted)
    formatted(1) = upper(formatted(1));
end
end