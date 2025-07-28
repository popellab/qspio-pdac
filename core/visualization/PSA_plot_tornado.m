function fig_handles = PSA_plot_tornado(results, params_in, config, varargin)
%PSA_PLOT_TORNADO Create tornado plots showing parameter impact ranges
%
% Creates tornado plots (horizontal bar charts) showing the range of output
% values when each parameter varies from its minimum to maximum value,
% while other parameters are held at baseline. Parameters are sorted by
% their impact magnitude.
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
%               'TopN' - Number of top parameters to show (default: 15)
%               'BaselinePercentile' - Percentile for baseline (default: 50)
%               'OutputIndex' - Specific output to analyze (default: 1)
%               'ShowBaseline' - Show baseline value line (default: true)
%               'NormalizeBars' - Normalize bars to baseline (default: false)
%
% Outputs:
%   fig_handles - Array of figure handles for saving/manipulation

% Parse inputs
p = inputParser;
addParameter(p, 'SavePath', pwd, @ischar);
addParameter(p, 'Format', 'png', @ischar);
addParameter(p, 'FontSize', 12, @isnumeric);
addParameter(p, 'FigureSize', [], @isnumeric);
addParameter(p, 'TopN', 15, @isnumeric);
addParameter(p, 'BaselinePercentile', 50, @isnumeric);
addParameter(p, 'OutputIndex', 1, @isnumeric);
addParameter(p, 'ShowBaseline', true, @islogical);
addParameter(p, 'NormalizeBars', false, @islogical);
parse(p, varargin{:});
opts = p.Results;

% Validate inputs
if ~isfield(results, 'output_data') || ~isfield(results, 'output_names')
    error('Output data not found in results structure');
end

output_data = results.output_data;
output_names = results.output_names;
param_names = params_in.names;
n_params = length(param_names);
n_outputs = length(output_names);

if opts.OutputIndex > n_outputs
    error('OutputIndex (%d) exceeds number of outputs (%d)', opts.OutputIndex, n_outputs);
end

selected_output = opts.OutputIndex;
output_name = output_names{selected_output};
output_values = output_data(:, selected_output);

fprintf('Creating tornado plot for output: %s\n', output_name);

%% Calculate parameter impacts
param_impacts = zeros(n_params, 3); % [min_value, max_value, impact_range]
param_baseline_values = zeros(n_params, 1);

for i = 1:n_params
    param_name = param_names{i};
    
    if isfield(params_in, param_name) && isfield(params_in.(param_name), 'LHS')
        param_values = params_in.(param_name).LHS;
        
        % Calculate baseline parameter value
        param_baseline_values(i) = prctile(param_values, opts.BaselinePercentile);
        
        % Find parameter range impact
        [param_impacts(i, :)] = calculate_parameter_impact(param_values, output_values);
    else
        warning('Parameter %s not found in LHS data', param_name);
        param_impacts(i, :) = [NaN, NaN, 0];
    end
end

%% Calculate baseline output value
baseline_output = prctile(output_values, opts.BaselinePercentile);

%% Sort parameters by impact magnitude
impact_magnitudes = param_impacts(:, 3);
[~, sort_idx] = sort(impact_magnitudes, 'descend', 'MissingPlacement', 'last');

% Select top N parameters
n_show = min(opts.TopN, sum(~isnan(impact_magnitudes)));
show_idx = sort_idx(1:n_show);

show_impacts = param_impacts(show_idx, :);
show_params = param_names(show_idx);
show_baselines = param_baseline_values(show_idx);

%% Normalize if requested
if opts.NormalizeBars
    show_impacts(:, 1:2) = (show_impacts(:, 1:2) - baseline_output) / baseline_output * 100;
    baseline_output = 0;
    ylabel_str = 'Relative Change from Baseline (%)';
else
    ylabel_str = sprintf('%s Value', format_output_name(output_name));
end

%% Create figure
if isempty(opts.FigureSize)
    fig_width = 900;
    fig_height = max(500, 40 * n_show);
else
    fig_width = opts.FigureSize(1);
    fig_height = opts.FigureSize(2);
end

fig = figure('Position', [200, 100, fig_width, fig_height]);
fig_handles = fig;

%% Create tornado plot
ax = gca;
hold on;

% Calculate bar positions and widths
y_positions = 1:n_show;
bar_height = 0.6;

% Create horizontal bars for each parameter
for i = 1:n_show
    min_val = show_impacts(i, 1);
    max_val = show_impacts(i, 2);
    
    if ~isnan(min_val) && ~isnan(max_val)
        % Determine bar color based on impact direction
        if min_val < baseline_output && max_val > baseline_output
            % Parameter affects both sides of baseline - use gradient
            left_color = [0.8, 0.3, 0.3];  % Red for decrease
            right_color = [0.3, 0.3, 0.8]; % Blue for increase
            
            % Create two separate bars
            left_width = baseline_output - min_val;
            right_width = max_val - baseline_output;
            
            if left_width > 0
                rectangle('Position', [min_val, i - bar_height/2, left_width, bar_height], ...
                    'FaceColor', left_color, 'EdgeColor', 'black', 'LineWidth', 0.5);
            end
            
            if right_width > 0
                rectangle('Position', [baseline_output, i - bar_height/2, right_width, bar_height], ...
                    'FaceColor', right_color, 'EdgeColor', 'black', 'LineWidth', 0.5);
            end
        else
            % Parameter affects only one side - use single color
            if max_val < baseline_output
                bar_color = [0.8, 0.3, 0.3]; % Red for overall decrease
            else
                bar_color = [0.3, 0.3, 0.8]; % Blue for overall increase
            end
            
            bar_width = max_val - min_val;
            rectangle('Position', [min_val, i - bar_height/2, bar_width, bar_height], ...
                'FaceColor', bar_color, 'EdgeColor', 'black', 'LineWidth', 0.5);
        end
        
        % Add impact range text
        impact_text = sprintf('Δ=%.2f', show_impacts(i, 3));
        text_x = max_val + (max(show_impacts(:, 2)) - min(show_impacts(:, 1))) * 0.02;
        text(text_x, i, impact_text, 'FontSize', opts.FontSize - 2, ...
            'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
    end
end

%% Add baseline line
if opts.ShowBaseline && ~opts.NormalizeBars
    line([baseline_output, baseline_output], [0.5, n_show + 0.5], ...
        'Color', 'black', 'LineStyle', '--', 'LineWidth', 2);
    
    % Add baseline label
    text(baseline_output, n_show + 0.8, sprintf('Baseline\n(%.2f)', baseline_output), ...
        'FontSize', opts.FontSize - 1, 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'FontWeight', 'bold');
end

%% Format axes
ax.FontSize = opts.FontSize - 2;

% Y-axis: parameter names
set(ax, 'YTick', 1:n_show);
set(ax, 'YTickLabels', format_parameter_labels(show_params));
ax.YDir = 'reverse'; % Most impactful parameter at top
ylim([0.5, n_show + 0.5]);

% X-axis: output values
xlabel(ylabel_str, 'FontSize', opts.FontSize);

% Determine x-axis limits with some padding
x_min = min(show_impacts(:, 1));
x_max = max(show_impacts(:, 2));
x_range = x_max - x_min;
x_padding = x_range * 0.15;
xlim([x_min - x_padding, x_max + x_padding]);

%% Add grid for readability
grid on;
ax.GridAlpha = 0.3;
ax.Layer = 'bottom';

%% Add title
title_str = sprintf('Parameter Impact Analysis: %s', format_output_name(output_name));
title(title_str, 'FontSize', opts.FontSize + 2, 'FontWeight', 'bold');

%% Add legend
legend_x = 0.02;
legend_y = 0.02;
legend_width = 0.25;
legend_height = 0.12;

legend_text = {
    'Red: Parameter decrease from baseline'
    'Blue: Parameter increase from baseline'
    'Δ: Total impact range'
};

annotation('textbox', [legend_x, legend_y, legend_width, legend_height], ...
    'String', legend_text, 'FontSize', opts.FontSize - 2, ...
    'BackgroundColor', 'white', 'EdgeColor', 'black', ...
    'FitBoxToText', 'off', 'VerticalAlignment', 'top');

%% Add summary statistics
stats_text = {
    sprintf('Baseline: %.2f', baseline_output)
    sprintf('Top %d parameters shown', n_show)
    sprintf('Max impact: %.2f', max(show_impacts(:, 3)))
};

stats_x = 0.75;
stats_y = 0.02;
stats_width = 0.23;
stats_height = 0.1;

annotation('textbox', [stats_x, stats_y, stats_width, stats_height], ...
    'String', stats_text, 'FontSize', opts.FontSize - 2, ...
    'BackgroundColor', [0.95, 0.95, 0.95], 'EdgeColor', 'black', ...
    'FitBoxToText', 'off', 'VerticalAlignment', 'top');

%% Save figure if path provided
if ~isempty(opts.SavePath)
    timestamp = datestr(now, 'yyyymmdd_HHMMSS');
    safe_output_name = regexprep(output_name, '[^a-zA-Z0-9]', '_');
    filename = sprintf('PSA_tornado_%s_%s', safe_output_name, timestamp);
    filepath = fullfile(opts.SavePath, filename);
    
    switch lower(opts.Format)
        case 'png'
            print(fig, filepath, '-dpng', '-r300');
        case 'svg'
            print(fig, filepath, '-dsvg');
        case 'eps'
            print(fig, filepath, '-depsc2');
    end
    
    fprintf('Tornado plot saved: %s.%s\n', filepath, opts.Format);
end

fprintf('Tornado plot created successfully\n');

end

%% Helper Functions

function [min_val, max_val, impact_range] = calculate_parameter_impact(param_values, output_values)
%CALCULATE_PARAMETER_IMPACT Calculate the impact range of a parameter on output
%
% This is a simplified approach - in practice, you might want to use
% more sophisticated methods like partial correlation or regression

% Remove NaN values
valid_idx = ~isnan(param_values) & ~isnan(output_values);
param_vals = param_values(valid_idx);
output_vals = output_values(valid_idx);

if length(param_vals) < 10
    min_val = NaN;
    max_val = NaN;
    impact_range = 0;
    return;
end

% Find parameter range
param_min = prctile(param_vals, 10);
param_max = prctile(param_vals, 90);

% Find corresponding output ranges
% Simple approach: find outputs corresponding to parameter extremes
low_param_idx = param_vals <= prctile(param_vals, 25);
high_param_idx = param_vals >= prctile(param_vals, 75);

if sum(low_param_idx) > 0 && sum(high_param_idx) > 0
    min_val = mean(output_vals(low_param_idx));
    max_val = mean(output_vals(high_param_idx));
    
    % Ensure min_val is actually minimum
    if min_val > max_val
        temp = min_val;
        min_val = max_val;
        max_val = temp;
    end
    
    impact_range = max_val - min_val;
else
    % Fallback to overall output range
    min_val = min(output_vals);
    max_val = max(output_vals);
    impact_range = max_val - min_val;
end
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
    if length(name) > 20
        name = [name(1:17) '...'];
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