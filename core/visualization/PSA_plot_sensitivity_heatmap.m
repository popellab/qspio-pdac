function fig_handles = PSA_plot_sensitivity_heatmap(results, params_in, config, varargin)
%PSA_PLOT_SENSITIVITY_HEATMAP Enhanced PRCC heatmap with clustering and significance
%
% Creates publication-quality heatmaps showing parameter sensitivity across
% multiple outputs with statistical significance indicators and optional
% hierarchical clustering.
%
% Inputs:
%   results   - PSA results structure from PSA_extract_outputs
%   params_in - Parameter structure from PSA_generate_parameters  
%   config    - PSA configuration from PSA_config
%   varargin  - Optional name-value pairs:
%               'SavePath' - Directory for saving figures (default: pwd)
%               'Format' - Output format: 'png', 'svg', 'eps' (default: 'png')
%               'ColorScheme' - 'RdBu', 'viridis', 'plasma' (default: 'RdBu')
%               'FontSize' - Text sizing (default: 12)
%               'FigureSize' - [width, height] in pixels (default: auto)
%               'ClusterParameters' - Enable hierarchical clustering (default: true)
%               'ShowValues' - Display correlation values in cells (default: false)
%               'SignificanceThreshold' - p-value threshold (default: 0.05)
%
% Outputs:
%   fig_handles - Array of figure handles for saving/manipulation

% Parse inputs
p = inputParser;
addParameter(p, 'SavePath', pwd, @ischar);
addParameter(p, 'Format', 'png', @ischar);
addParameter(p, 'ColorScheme', 'RdBu', @ischar);
addParameter(p, 'FontSize', 12, @isnumeric);
addParameter(p, 'FigureSize', [], @isnumeric);
addParameter(p, 'ClusterParameters', true, @islogical);
addParameter(p, 'ShowValues', false, @islogical);
addParameter(p, 'SignificanceThreshold', 0.05, @isnumeric);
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

fprintf('Creating enhanced PRCC heatmap: %d parameters × %d outputs\n', n_params, n_outputs);

%% Apply hierarchical clustering if requested
if opts.ClusterParameters && n_params > 2
    % Cluster parameters based on correlation patterns
    param_distances = pdist(rho, 'correlation');
    param_linkage = linkage(param_distances, 'average');
    param_order = optimalleaforder(param_linkage, param_distances);
    
    % Cluster outputs based on correlation patterns
    if n_outputs > 2
        output_distances = pdist(rho', 'correlation');
        output_linkage = linkage(output_distances, 'average');
        output_order = optimalleaforder(output_linkage, output_distances);
    else
        output_order = 1:n_outputs;
    end
    
    % Reorder matrices
    rho = rho(param_order, output_order);
    pval = pval(param_order, output_order);
    param_names = param_names(param_order);
    output_names = output_names(output_order);
else
    param_order = 1:n_params;
    output_order = 1:n_outputs;
end

%% Create figure with proper sizing
if isempty(opts.FigureSize)
    fig_width = max(800, 100 * n_outputs);
    fig_height = max(600, 50 * n_params);
else
    fig_width = opts.FigureSize(1);
    fig_height = opts.FigureSize(2);
end

fig = figure('Position', [100, 100, fig_width, fig_height]);
fig_handles = fig;

%% Create heatmap
imagesc(rho);
hold on;

%% Apply colormap
switch lower(opts.ColorScheme)
    case 'rdbu'
        cmap = create_rdbu_colormap(64);
    case 'viridis'
        cmap = viridis(64);
    case 'plasma'
        cmap = plasma(64);
    otherwise
        cmap = create_rdbu_colormap(64);
end
colormap(cmap);
caxis([-1 1]);

%% Add colorbar with proper labeling
cb = colorbar;
cb.Label.String = 'Partial Rank Correlation Coefficient';
cb.Label.FontSize = opts.FontSize;
cb.FontSize = opts.FontSize - 2;

%% Format axes
ax = gca;
ax.FontSize = opts.FontSize - 2;
ax.TickLabelInterpreter = 'none';

% Set ticks and labels
set(ax, 'XTick', 1:n_outputs);
set(ax, 'YTick', 1:n_params);
set(ax, 'XTickLabels', format_labels(output_names));
set(ax, 'YTickLabels', format_labels(param_names));

% Rotate labels for readability
ax.XTickLabelRotation = 45;
ax.YTickLabelRotation = 0;

%% Add grid for clarity
ax.GridColor = [0.8 0.8 0.8];
ax.GridLineStyle = '-';
ax.GridAlpha = 0.3;
grid on;

%% Add significance indicators
for i = 1:n_params
    for j = 1:n_outputs
        p_val = pval(i, j);
        
        % Determine significance level and symbol
        if p_val < 0.001
            sig_symbol = '***';
            color = 'white';
        elseif p_val < 0.01
            sig_symbol = '**';
            color = 'white';
        elseif p_val < opts.SignificanceThreshold
            sig_symbol = '*';
            color = 'white';
        else
            sig_symbol = '';
            color = 'black';
        end
        
        % Add significance symbol
        if ~isempty(sig_symbol)
            text(j, i, sig_symbol, 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'middle', 'FontSize', opts.FontSize, ...
                'FontWeight', 'bold', 'Color', color);
        end
        
        % Add correlation values if requested
        if opts.ShowValues
            val_text = sprintf('%.2f', rho(i, j));
            if isempty(sig_symbol)
                % Determine text color based on background
                if abs(rho(i, j)) > 0.5
                    text_color = 'white';
                else
                    text_color = 'black';
                end
                text(j, i, val_text, 'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'middle', 'FontSize', opts.FontSize - 4, ...
                    'Color', text_color);
            end
        end
    end
end

%% Add title and labels
title('Parameter Sensitivity Analysis (PRCC)', 'FontSize', opts.FontSize + 4, ...
    'FontWeight', 'bold');
xlabel('Model Outputs', 'FontSize', opts.FontSize + 2);
ylabel('Model Parameters', 'FontSize', opts.FontSize + 2);

%% Add legend for significance levels
legend_text = {'* p < 0.05', '** p < 0.01', '*** p < 0.001'};
annotation('textbox', [0.02, 0.02, 0.2, 0.1], 'String', legend_text, ...
    'FontSize', opts.FontSize - 2, 'BackgroundColor', 'white', ...
    'EdgeColor', 'black', 'FitBoxToText', 'on');

%% Adjust layout
axis tight;

%% Save figure if path provided
if ~isempty(opts.SavePath)
    timestamp = datestr(now, 'yyyymmdd_HHMMSS');
    filename = sprintf('PSA_sensitivity_heatmap_%s', timestamp);
    filepath = fullfile(opts.SavePath, filename);
    
    switch lower(opts.Format)
        case 'png'
            print(fig, filepath, '-dpng', '-r300');
        case 'svg'
            print(fig, filepath, '-dsvg');
        case 'eps'
            print(fig, filepath, '-depsc2');
    end
    
    fprintf('Heatmap saved: %s.%s\n', filepath, opts.Format);
end

end

%% Helper Functions

function cmap = create_rdbu_colormap(n)
%CREATE_RDBU_COLORMAP Create red-white-blue diverging colormap
%
% Red for negative correlations, white for zero, blue for positive

% Define key colors
red = [0.8, 0.1, 0.1];
white = [1, 1, 1];
blue = [0.1, 0.1, 0.8];

% Create gradients
n_half = floor(n/2);
red_to_white = interp1([0, 1], [red; white], linspace(0, 1, n_half));
white_to_blue = interp1([0, 1], [white; blue], linspace(0, 1, n - n_half));

cmap = [red_to_white; white_to_blue];
end

function labels = format_labels(raw_labels)
%FORMAT_LABELS Format parameter/output names for display
%
% Replaces underscores with spaces and capitalizes appropriately

labels = raw_labels;
for i = 1:length(labels)
    % Replace underscores with spaces
    labels{i} = strrep(labels{i}, '_', ' ');
    
    % Capitalize first letter
    if ~isempty(labels{i})
        labels{i}(1) = upper(labels{i}(1));
    end
    
    % Limit length for readability
    if length(labels{i}) > 20
        labels{i} = [labels{i}(1:17) '...'];
    end
end
end

function cmap = viridis(n)
%VIRIDIS Viridis colormap (approximation)
%
% Creates a perceptually uniform colormap similar to Python's viridis

if nargin < 1
    n = 256;
end

% Key colors in viridis
colors = [
    0.267004, 0.004874, 0.329415;
    0.282623, 0.140926, 0.457517;
    0.253935, 0.265254, 0.529983;
    0.206756, 0.371758, 0.553117;
    0.163625, 0.471133, 0.558148;
    0.127568, 0.566949, 0.550556;
    0.134692, 0.658636, 0.517649;
    0.266941, 0.748751, 0.440573;
    0.477504, 0.821444, 0.318195;
    0.741388, 0.873449, 0.149561;
    0.993248, 0.906157, 0.143936
];

% Interpolate to desired number of colors
x = linspace(1, size(colors, 1), size(colors, 1));
xi = linspace(1, size(colors, 1), n);
cmap = interp1(x, colors, xi);
end

function cmap = plasma(n)
%PLASMA Plasma colormap (approximation)
%
% Creates a perceptually uniform colormap similar to Python's plasma

if nargin < 1
    n = 256;
end

% Key colors in plasma
colors = [
    0.050383, 0.029803, 0.527975;
    0.186213, 0.018803, 0.587228;
    0.287076, 0.010855, 0.627295;
    0.381047, 0.001814, 0.653068;
    0.471457, 0.005678, 0.659897;
    0.558148, 0.046134, 0.641509;
    0.645450, 0.115750, 0.586862;
    0.728904, 0.213074, 0.505115;
    0.804568, 0.331246, 0.396474;
    0.871636, 0.465248, 0.267004;
    0.940015, 0.975158, 0.131326
];

% Interpolate to desired number of colors
x = linspace(1, size(colors, 1), size(colors, 1));
xi = linspace(1, size(colors, 1), n);
cmap = interp1(x, colors, xi);
end