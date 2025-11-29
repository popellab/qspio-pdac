function [figs, simBaseline, simScenario] = compare_scenario_to_baseline(scenario_yaml, varargin)
%COMPARE_SCENARIO_TO_BASELINE Compare treatment scenario to untreated baseline
%
% Runs both baseline (no treatment) and treatment scenario simulations with
% median parameters, then generates comparison plots showing treatment effects.
%
% Inputs:
%   scenario_yaml - Path to scenario YAML file
%   varargin      - Optional name-value pairs:
%                   'priors_csv'    - Path to priors CSV (default: 'scenarios/pdac_priors.csv')
%                   'sim_time'      - Simulation time vector (default: from scenario)
%                   'save_plots'    - Save plots to file (default: false)
%                   'output_dir'    - Directory for saved plots (default: 'figures')
%                   'time_units'    - 'days' or 'weeks' (default: 'days')
%                   'show_cascade'  - Also generate mechanism cascade plots (default: false)
%
% Outputs:
%   figs        - Array of figure handles
%   simBaseline - Baseline simulation results
%   simScenario - Treatment scenario simulation results
%
% Example:
%   % Compare GVAX + nivolumab to untreated
%   figs = compare_scenario_to_baseline('scenarios/gvax_nivo_neoadjuvant_zheng2022.yaml');
%
%   % Save comparison plots
%   figs = compare_scenario_to_baseline('scenarios/gvax_nivo_neoadjuvant_zheng2022.yaml', ...
%                                        'save_plots', true);
%
% See also: run_median_simulation, simulate_scenario_median

%% Parse inputs
p = inputParser;
addRequired(p, 'scenario_yaml', @ischar);
addParameter(p, 'priors_csv', 'scenarios/pdac_priors.csv', @ischar);
addParameter(p, 'sim_time', [], @isnumeric);
addParameter(p, 'save_plots', false, @islogical);
addParameter(p, 'output_dir', 'figures', @ischar);
addParameter(p, 'time_units', 'days', @(x) ismember(x, {'days', 'weeks'}));
addParameter(p, 'show_cascade', false, @islogical);
parse(p, scenario_yaml, varargin{:});

priors_csv = p.Results.priors_csv;
sim_time = p.Results.sim_time;
save_plots = p.Results.save_plots;
output_dir = p.Results.output_dir;
time_units = p.Results.time_units;
show_cascade = p.Results.show_cascade;

%% Run treatment scenario first to get time window
fprintf('=== Scenario vs Baseline Comparison ===\n\n');

fprintf('--- Running Treatment Scenario ---\n');
[simScenario, ~, scenario] = run_median_simulation(scenario_yaml, ...
    'priors_csv', priors_csv, ...
    'sim_time', sim_time, ...
    'verbose', true);

scenario_id = scenario.scenario_id;

% Use same time window for baseline
if isempty(sim_time)
    sim_time = simScenario.time;
end

%% Run baseline simulation
fprintf('\n--- Running Baseline (No Treatment) ---\n');
[simBaseline, ~, ~] = run_median_simulation('baseline', ...
    'priors_csv', priors_csv, ...
    'sim_time', sim_time, ...
    'verbose', true);

%% Generate comparison plots
fprintf('\n--- Generating Comparison Plots ---\n');
figs = plot_comparison(simBaseline, simScenario, scenario_id, ...
    'time_units', time_units);

%% Generate mechanism cascade plots if requested
if show_cascade
    fprintf('\n--- Generating Mechanism Cascade Plots ---\n');
    cascade_figs = plot_mechanism_cascade(simBaseline, simScenario, scenario_id, ...
        'time_units', time_units, ...
        'save_plots', save_plots, ...
        'output_dir', output_dir);
    figs = [figs, cascade_figs];
end

%% Save plots if requested
if save_plots
    if ~exist(output_dir, 'dir')
        mkdir(output_dir);
    end

    for i = 1:length(figs)
        filename = sprintf('%s/%s_vs_baseline_fig%d.png', output_dir, scenario_id, i);
        saveas(figs(i), filename, 'png');
        fprintf('Saved: %s\n', filename);

        filename_pdf = sprintf('%s/%s_vs_baseline_fig%d.pdf', output_dir, scenario_id, i);
        saveas(figs(i), filename_pdf, 'pdf');
    end
end

fprintf('\n=== Comparison Complete ===\n');
end


function figs = plot_comparison(simBaseline, simScenario, scenario_id, varargin)
%PLOT_COMPARISON Generate comparison plots between baseline and treatment

p = inputParser;
addParameter(p, 'time_units', 'days', @ischar);
parse(p, varargin{:});

time_units = p.Results.time_units;

% Setup time
time = simScenario.time;
if strcmp(time_units, 'weeks')
    time = time / 7;
    time_label = 'Time (weeks)';
else
    time_label = 'Time (days)';
end

% Publication styling
set(groot, 'defaultAxesFontSize', 11);
set(groot, 'defaultAxesFontName', 'Arial');
set(groot, 'defaultLineLineWidth', 1.5);
set(groot, 'defaultAxesLineWidth', 1);
set(groot, 'defaultAxesBox', 'off');

figs = [];

% Colors
colors = struct();
colors.baseline = [0.5, 0.5, 0.5];      % Gray
colors.treatment = [0.00, 0.45, 0.74];   % Blue
colors.tumor_base = [0.8, 0.6, 0.6];     % Light red
colors.tumor_tx = [0.85, 0.33, 0.10];    % Orange-red

%% Figure 1: Tumor and Key Immune Populations
fig1 = figure('Position', [100, 100, 1000, 800], 'Color', 'white');
figs(end+1) = fig1;

% Panel A: Tumor growth comparison
subplot(2, 2, 1);
try
    C1_base = select(simBaseline, {'Name', 'C1'});
    C1_tx = select(simScenario, {'Name', 'C1'});

    semilogy(time, C1_base.Data, 'Color', colors.tumor_base, 'LineWidth', 2, 'LineStyle', '--');
    hold on;
    semilogy(time, C1_tx.Data, 'Color', colors.tumor_tx, 'LineWidth', 2);
    hold off;

    xlabel(time_label);
    ylabel('Cancer cells');
    title('A. Tumor Growth', 'FontWeight', 'bold');
    legend({'Baseline', 'Treatment'}, 'Location', 'best');
    grid on; set(gca, 'GridAlpha', 0.3);
catch
    text(0.5, 0.5, 'Tumor data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

% Panel B: CD8+ T cells
subplot(2, 2, 2);
try
    CD8_base = select(simBaseline, {'Name', 'CD8', 'Compartment', 'V_T'});
    CD8_tx = select(simScenario, {'Name', 'CD8', 'Compartment', 'V_T'});

    semilogy(time, CD8_base.Data, 'Color', colors.baseline, 'LineWidth', 2, 'LineStyle', '--');
    hold on;
    semilogy(time, CD8_tx.Data, 'Color', colors.treatment, 'LineWidth', 2);
    hold off;

    xlabel(time_label);
    ylabel('CD8^+ T cells');
    title('B. Tumor-Infiltrating CD8^+ T Cells', 'FontWeight', 'bold');
    legend({'Baseline', 'Treatment'}, 'Location', 'best');
    grid on; set(gca, 'GridAlpha', 0.3);
catch
    text(0.5, 0.5, 'CD8 data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

% Panel C: Tregs
subplot(2, 2, 3);
try
    Treg_base = select(simBaseline, {'Name', 'Treg', 'Compartment', 'V_T'});
    Treg_tx = select(simScenario, {'Name', 'Treg', 'Compartment', 'V_T'});

    semilogy(time, Treg_base.Data, 'Color', colors.baseline, 'LineWidth', 2, 'LineStyle', '--');
    hold on;
    semilogy(time, Treg_tx.Data, 'Color', [0.47, 0.67, 0.19], 'LineWidth', 2);
    hold off;

    xlabel(time_label);
    ylabel('Treg cells');
    title('C. Tumor-Infiltrating Tregs', 'FontWeight', 'bold');
    legend({'Baseline', 'Treatment'}, 'Location', 'best');
    grid on; set(gca, 'GridAlpha', 0.3);
catch
    text(0.5, 0.5, 'Treg data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

% Panel D: CD8/Treg ratio
subplot(2, 2, 4);
try
    CD8_base = select(simBaseline, {'Name', 'CD8', 'Compartment', 'V_T'});
    Treg_base = select(simBaseline, {'Name', 'Treg', 'Compartment', 'V_T'});
    CD8_tx = select(simScenario, {'Name', 'CD8', 'Compartment', 'V_T'});
    Treg_tx = select(simScenario, {'Name', 'Treg', 'Compartment', 'V_T'});

    ratio_base = CD8_base.Data ./ max(Treg_base.Data, 1);
    ratio_tx = CD8_tx.Data ./ max(Treg_tx.Data, 1);

    semilogy(time, ratio_base, 'Color', colors.baseline, 'LineWidth', 2, 'LineStyle', '--');
    hold on;
    semilogy(time, ratio_tx, 'Color', colors.treatment, 'LineWidth', 2);
    yline(1, 'k:', 'LineWidth', 1);
    hold off;

    xlabel(time_label);
    ylabel('CD8/Treg ratio');
    title('D. CD8/Treg Ratio', 'FontWeight', 'bold');
    legend({'Baseline', 'Treatment', 'Unity'}, 'Location', 'best');
    grid on; set(gca, 'GridAlpha', 0.3);
catch
    text(0.5, 0.5, 'Ratio data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

sgtitle(sprintf('%s vs Baseline', strrep(scenario_id, '_', ' ')), ...
        'FontSize', 14, 'FontWeight', 'bold');

%% Figure 2: Myeloid and Stromal Comparison
fig2 = figure('Position', [150, 150, 1000, 500], 'Color', 'white');
figs(end+1) = fig2;

% Panel A: M1/M2 macrophages
subplot(1, 3, 1);
try
    M1_base = select(simBaseline, {'Name', 'Mac_M1', 'Compartment', 'V_T'});
    M2_base = select(simBaseline, {'Name', 'Mac_M2', 'Compartment', 'V_T'});
    M1_tx = select(simScenario, {'Name', 'Mac_M1', 'Compartment', 'V_T'});
    M2_tx = select(simScenario, {'Name', 'Mac_M2', 'Compartment', 'V_T'});

    ratio_base = M1_base.Data ./ max(M2_base.Data, 1);
    ratio_tx = M1_tx.Data ./ max(M2_tx.Data, 1);

    semilogy(time, ratio_base, 'Color', colors.baseline, 'LineWidth', 2, 'LineStyle', '--');
    hold on;
    semilogy(time, ratio_tx, 'Color', [0.49, 0.18, 0.56], 'LineWidth', 2);
    yline(1, 'k:', 'LineWidth', 1);
    hold off;

    xlabel(time_label);
    ylabel('M1/M2 ratio');
    title('A. Macrophage Polarization', 'FontWeight', 'bold');
    legend({'Baseline', 'Treatment', 'Unity'}, 'Location', 'best');
    grid on; set(gca, 'GridAlpha', 0.3);
catch
    text(0.5, 0.5, 'Macrophage data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

% Panel B: MDSCs
subplot(1, 3, 2);
try
    MDSC_base = select(simBaseline, {'Name', 'MDSC', 'Compartment', 'V_T'});
    MDSC_tx = select(simScenario, {'Name', 'MDSC', 'Compartment', 'V_T'});

    semilogy(time, MDSC_base.Data, 'Color', colors.baseline, 'LineWidth', 2, 'LineStyle', '--');
    hold on;
    semilogy(time, MDSC_tx.Data, 'Color', [0.64, 0.08, 0.18], 'LineWidth', 2);
    hold off;

    xlabel(time_label);
    ylabel('MDSC count');
    title('B. MDSCs', 'FontWeight', 'bold');
    legend({'Baseline', 'Treatment'}, 'Location', 'best');
    grid on; set(gca, 'GridAlpha', 0.3);
catch
    text(0.5, 0.5, 'MDSC data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

% Panel C: IFN-gamma
subplot(1, 3, 3);
try
    IFNg_base = select(simBaseline, {'Name', 'IFNg', 'Compartment', 'V_T'});
    IFNg_tx = select(simScenario, {'Name', 'IFNg', 'Compartment', 'V_T'});

    semilogy(time, IFNg_base.Data, 'Color', colors.baseline, 'LineWidth', 2, 'LineStyle', '--');
    hold on;
    semilogy(time, IFNg_tx.Data, 'Color', [0.9, 0.5, 0.1], 'LineWidth', 2);
    hold off;

    xlabel(time_label);
    ylabel('IFN-\gamma (nM)');
    title('C. IFN-\gamma', 'FontWeight', 'bold');
    legend({'Baseline', 'Treatment'}, 'Location', 'best');
    grid on; set(gca, 'GridAlpha', 0.3);
catch
    text(0.5, 0.5, 'IFN-gamma data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

sgtitle(sprintf('Immune Microenvironment: %s vs Baseline', strrep(scenario_id, '_', ' ')), ...
        'FontSize', 14, 'FontWeight', 'bold');

%% Figure 3: Fold-change summary at end of simulation
fig3 = figure('Position', [200, 200, 600, 500], 'Color', 'white');
figs(end+1) = fig3;

try
    % Calculate fold changes at final timepoint
    species_names = {'C1', 'CD8', 'Treg', 'Mac_M1', 'Mac_M2', 'MDSC', 'IFNg'};
    display_names = {'Cancer', 'CD8^+', 'Treg', 'M1', 'M2', 'MDSC', 'IFN-\gamma'};
    compartments = {'', 'V_T', 'V_T', 'V_T', 'V_T', 'V_T', 'V_T'};

    fold_changes = zeros(length(species_names), 1);

    for i = 1:length(species_names)
        try
            if isempty(compartments{i})
                base_data = select(simBaseline, {'Name', species_names{i}});
                tx_data = select(simScenario, {'Name', species_names{i}});
            else
                base_data = select(simBaseline, {'Name', species_names{i}, 'Compartment', compartments{i}});
                tx_data = select(simScenario, {'Name', species_names{i}, 'Compartment', compartments{i}});
            end

            base_final = base_data.Data(end);
            tx_final = tx_data.Data(end);

            if base_final > 0
                fold_changes(i) = tx_final / base_final;
            else
                fold_changes(i) = NaN;
            end
        catch
            fold_changes(i) = NaN;
        end
    end

    % Plot as bar chart
    log2_fc = log2(fold_changes);

    bar_colors = zeros(length(fold_changes), 3);
    for i = 1:length(fold_changes)
        if log2_fc(i) > 0
            bar_colors(i, :) = [0.2, 0.6, 0.2];  % Green for increase
        else
            bar_colors(i, :) = [0.8, 0.2, 0.2];  % Red for decrease
        end
    end

    b = bar(log2_fc);
    b.FaceColor = 'flat';
    b.CData = bar_colors;

    hold on;
    yline(0, 'k-', 'LineWidth', 1);
    yline(1, 'k--', 'LineWidth', 0.5);
    yline(-1, 'k--', 'LineWidth', 0.5);
    hold off;

    set(gca, 'XTick', 1:length(display_names), 'XTickLabel', display_names);
    xtickangle(45);
    ylabel('log_2(fold change)');
    title(sprintf('Treatment Effect at Day %.0f', simScenario.time(end)), 'FontWeight', 'bold');

    % Add text annotations
    for i = 1:length(fold_changes)
        if ~isnan(fold_changes(i))
            if fold_changes(i) >= 1
                txt = sprintf('%.1fx', fold_changes(i));
            else
                txt = sprintf('%.2fx', fold_changes(i));
            end
            text(i, log2_fc(i) + sign(log2_fc(i))*0.3, txt, ...
                'HorizontalAlignment', 'center', 'FontSize', 9);
        end
    end

    grid on; set(gca, 'GridAlpha', 0.3);

catch
    text(0.5, 0.5, 'Fold-change calculation failed', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

sgtitle(sprintf('Treatment Effect Summary: %s', strrep(scenario_id, '_', ' ')), ...
        'FontSize', 14, 'FontWeight', 'bold');

end
