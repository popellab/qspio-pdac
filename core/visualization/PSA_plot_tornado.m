function fig = PSA_plot_tornado(param_values, output_values, param_names, output_name)
%PSA_PLOT_TORNADO Create tornado plot showing parameter impact ranges
%
% Creates a tornado plot showing the range of output values when each 
% parameter varies across its range, sorted by impact magnitude.
%
% Inputs:
%   param_values - Matrix of parameter values (patients x parameters)
%   output_values - Vector of output values (patients x 1)
%   param_names  - Cell array of parameter names
%   output_name  - Name of the output being analyzed
%
% Outputs:
%   fig - Figure handle

n_params = length(param_names);
param_impacts = zeros(n_params, 3); % [min_output, max_output, range]

% Calculate parameter impacts
for i = 1:n_params
    param_vals = param_values(:, i);
    
    % Remove NaN values
    valid_idx = ~isnan(param_vals) & ~isnan(output_values);
    if sum(valid_idx) < 10
        param_impacts(i, :) = [NaN, NaN, 0];
        continue;
    end
    
    param_vals = param_vals(valid_idx);
    output_vals = output_values(valid_idx);
    
    % Find parameter extremes (10th and 90th percentiles)
    low_threshold = prctile(param_vals, 25);
    high_threshold = prctile(param_vals, 75);
    
    low_idx = param_vals <= low_threshold;
    high_idx = param_vals >= high_threshold;
    
    if sum(low_idx) > 0 && sum(high_idx) > 0
        low_output = mean(output_vals(low_idx));
        high_output = mean(output_vals(high_idx));
        
        param_impacts(i, 1) = min(low_output, high_output);
        param_impacts(i, 2) = max(low_output, high_output);
        param_impacts(i, 3) = abs(high_output - low_output);
    end
end

% Sort by impact magnitude
[~, sort_idx] = sort(param_impacts(:, 3), 'descend', 'MissingPlacement', 'last');

% Show top 10 parameters
n_show = min(10, sum(~isnan(param_impacts(:, 3))));
show_idx = sort_idx(1:n_show);

show_impacts = param_impacts(show_idx, :);
show_params = param_names(show_idx);

% Calculate baseline
baseline = median(output_values, 'omitnan');

% Create figure
fig = figure('Position', [300, 100, 800, max(400, 35*n_show)]);

% Create tornado bars
hold on;
for i = 1:n_show
    min_val = show_impacts(i, 1);
    max_val = show_impacts(i, 2);
    
    if ~isnan(min_val) && ~isnan(max_val)
        % Color coding: red for decrease, blue for increase from baseline
        if min_val < baseline && max_val > baseline
            % Spans baseline - split into two colors
            left_width = baseline - min_val;
            right_width = max_val - baseline;
            
            if left_width > 0
                barh(i, -left_width, 'BaseValue', baseline, 'FaceColor', [0.8, 0.3, 0.3]);
            end
            if right_width > 0
                barh(i, right_width, 'BaseValue', baseline, 'FaceColor', [0.3, 0.3, 0.8]);
            end
        else
            % Single color
            if mean([min_val, max_val]) < baseline
                color = [0.8, 0.3, 0.3]; % Red
            else
                color = [0.3, 0.3, 0.8]; % Blue
            end
            barh(i, max_val - min_val, 'BaseValue', min_val, 'FaceColor', color);
        end
        
        % Add range text
        text(max_val + (max(show_impacts(:, 2)) - min(show_impacts(:, 1))) * 0.02, i, ...
            sprintf('%.2f', show_impacts(i, 3)), 'FontSize', 9, ...
            'VerticalAlignment', 'middle');
    end
end

% Add baseline line
line([baseline, baseline], [0.5, n_show + 0.5], 'Color', 'k', ...
    'LineStyle', '--', 'LineWidth', 2);

% Format axes
ax = gca;
ax.FontSize = 10;
set(ax, 'YTick', 1:n_show);
set(ax, 'YTickLabels', format_param_labels(show_params));
ax.YDir = 'reverse';
ylim([0.5, n_show + 0.5]);

% Labels and title
xlabel(format_output_name(output_name), 'FontSize', 12);
title('Parameter Impact Analysis (Tornado Plot)', 'FontSize', 14, 'FontWeight', 'bold');
grid on;
ax.GridAlpha = 0.3;

end

function labels = format_param_labels(param_names)
%FORMAT_PARAM_LABELS Format parameter names for display
labels = cell(size(param_names));
for i = 1:length(param_names)
    name = param_names{i};
    name = strrep(name, '_', ' ');
    if ~isempty(name)
        name(1) = upper(name(1));
    end
    if length(name) > 18
        name = [name(1:15) '...'];
    end
    labels{i} = name;
end
end

function formatted = format_output_name(output_name)
%FORMAT_OUTPUT_NAME Format output name for display
formatted = strrep(output_name, '_', ' ');
words = strsplit(formatted, ' ');
for i = 1:length(words)
    if ~isempty(words{i})
        words{i}(1) = upper(words{i}(1));
    end
end
formatted = strjoin(words, ' ');
end