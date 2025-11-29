function [simData, model, figs] = simulate_scenario_median(scenario_yaml, varargin)
%SIMULATE_SCENARIO_MEDIAN Simulate a scenario with median prior parameters and plot
%
% Simulates the QSP model under median parameters from pdac_priors.csv and
% generates publication-ready plots of key PDAC species.
%
% Inputs:
%   scenario_yaml - Path to scenario YAML file (e.g., 'scenarios/gvax_nivo_neoadjuvant_zheng2022.yaml')
%   varargin      - Optional name-value pairs:
%                   'priors_csv'    - Path to priors CSV (default: 'scenarios/pdac_priors.csv')
%                   'save_plots'    - Save plots to file (default: false)
%                   'output_dir'    - Directory for saved plots (default: 'figures')
%                   'time_units'    - 'days' or 'weeks' (default: 'days')
%                   'plot_style'    - 'publication' or 'diagnostic' (default: 'publication')
%
% Outputs:
%   simData - SimBiology simulation results
%   model   - Configured SimBiology model
%   figs    - Array of figure handles
%
% Example:
%   % Simulate GVAX + nivolumab neoadjuvant scenario
%   [simData, model, figs] = simulate_scenario_median('scenarios/gvax_nivo_neoadjuvant_zheng2022.yaml');
%
%   % Save plots
%   [simData, model, figs] = simulate_scenario_median('scenarios/gvax_nivo_neoadjuvant_zheng2022.yaml', ...
%                                                      'save_plots', true);
%
% See also: run_median_simulation, compare_scenario_to_baseline

%% Parse inputs
p = inputParser;
addRequired(p, 'scenario_yaml', @ischar);
addParameter(p, 'priors_csv', 'scenarios/pdac_priors.csv', @ischar);
addParameter(p, 'save_plots', false, @islogical);
addParameter(p, 'output_dir', 'figures', @ischar);
addParameter(p, 'time_units', 'days', @(x) ismember(x, {'days', 'weeks'}));
addParameter(p, 'plot_style', 'publication', @(x) ismember(x, {'publication', 'diagnostic'}));
parse(p, scenario_yaml, varargin{:});

priors_csv = p.Results.priors_csv;
save_plots = p.Results.save_plots;
output_dir = p.Results.output_dir;
time_units = p.Results.time_units;
plot_style = p.Results.plot_style;

%% Run simulation using core function
[simData, model, scenario] = run_median_simulation(scenario_yaml, ...
    'priors_csv', priors_csv, ...
    'verbose', true);

scenario_id = scenario.scenario_id;

%% Generate publication-ready plots
fprintf('\nGenerating plots...\n');
figs = plot_pdac_species(simData, scenario_id, ...
                         'time_units', time_units, ...
                         'plot_style', plot_style);

%% Save plots if requested
if save_plots
    if ~exist(output_dir, 'dir')
        mkdir(output_dir);
    end

    for i = 1:length(figs)
        filename = sprintf('%s/%s_fig%d.png', output_dir, scenario_id, i);
        saveas(figs(i), filename, 'png');
        fprintf('Saved: %s\n', filename);

        % Also save as PDF for publication
        filename_pdf = sprintf('%s/%s_fig%d.pdf', output_dir, scenario_id, i);
        saveas(figs(i), filename_pdf, 'pdf');
    end
end

fprintf('\n=== Simulation Complete ===\n');
end


function figs = plot_pdac_species(simData, scenario_id, varargin)
%PLOT_PDAC_SPECIES Generate publication-ready plots for PDAC simulation
%
% Creates clean, focused plots of key species relevant to PDAC immunotherapy

%% Parse inputs
p = inputParser;
addParameter(p, 'time_units', 'days', @ischar);
addParameter(p, 'plot_style', 'publication', @ischar);
parse(p, varargin{:});

time_units = p.Results.time_units;
plot_style = p.Results.plot_style;

%% Setup
time = simData.time;
if strcmp(time_units, 'weeks')
    time = time / 7;
    time_label = 'Time (weeks)';
else
    time_label = 'Time (days)';
end

% Publication styling
if strcmp(plot_style, 'publication')
    set(groot, 'defaultAxesFontSize', 11);
    set(groot, 'defaultAxesFontName', 'Arial');
    set(groot, 'defaultLineLineWidth', 1.5);
    set(groot, 'defaultAxesLineWidth', 1);
    set(groot, 'defaultAxesBox', 'off');
end

figs = [];

% Color palette (colorblind-friendly)
colors = struct();
colors.tumor = [0.85, 0.33, 0.10];
colors.cd8 = [0.00, 0.45, 0.74];
colors.treg = [0.47, 0.67, 0.19];
colors.m1 = [0.49, 0.18, 0.56];
colors.m2 = [0.93, 0.69, 0.13];
colors.mdsc = [0.64, 0.08, 0.18];

%% Figure 1: Tumor and Immune Dynamics
fig1 = figure('Position', [100, 100, 900, 700], 'Color', 'white');
figs(end+1) = fig1;

% Panel A: Tumor dynamics
subplot(2, 2, 1);
try
    C1 = select(simData, {'Name', 'C1'});
    V_T = select(simData, {'Name', 'V_T', 'Type', 'compartment'});

    yyaxis left
    semilogy(time, C1.Data, 'Color', colors.tumor, 'LineWidth', 2);
    ylabel('Cancer cells', 'Color', colors.tumor);
    set(gca, 'YColor', colors.tumor);

    yyaxis right
    D_T = 2 * (3/(4*pi)*V_T.Data).^(1/3) * 10;
    plot(time, D_T, '--', 'Color', [0.3, 0.3, 0.3], 'LineWidth', 1.5);
    ylabel('Tumor diameter (cm)', 'Color', [0.3, 0.3, 0.3]);
    set(gca, 'YColor', [0.3, 0.3, 0.3]);

    xlabel(time_label);
    title('A. Tumor Growth', 'FontWeight', 'bold');
    grid on; set(gca, 'GridAlpha', 0.3);
catch
    text(0.5, 0.5, 'Tumor data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

% Panel B: T cell dynamics
subplot(2, 2, 2);
try
    CD8 = select(simData, {'Name', 'CD8', 'Compartment', 'V_T'});
    Treg = select(simData, {'Name', 'Treg', 'Compartment', 'V_T'});
    Th = select(simData, {'Name', 'Th', 'Compartment', 'V_T'});

    semilogy(time, CD8.Data, 'Color', colors.cd8, 'LineWidth', 2);
    hold on;
    semilogy(time, Treg.Data, 'Color', colors.treg, 'LineWidth', 2);
    semilogy(time, Th.Data, '--', 'Color', [0.5, 0.5, 0.5], 'LineWidth', 1.5);
    hold off;

    xlabel(time_label);
    ylabel('Cell count');
    title('B. Tumor-Infiltrating Lymphocytes', 'FontWeight', 'bold');
    legend({'CD8^+ T cells', 'Tregs', 'Th cells'}, 'Location', 'best', 'FontSize', 9);
    grid on; set(gca, 'GridAlpha', 0.3);
catch
    text(0.5, 0.5, 'T cell data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

% Panel C: Macrophage dynamics
subplot(2, 2, 3);
try
    M1 = select(simData, {'Name', 'Mac_M1', 'Compartment', 'V_T'});
    M2 = select(simData, {'Name', 'Mac_M2', 'Compartment', 'V_T'});
    MDSC = select(simData, {'Name', 'MDSC', 'Compartment', 'V_T'});

    semilogy(time, M1.Data, 'Color', colors.m1, 'LineWidth', 2);
    hold on;
    semilogy(time, M2.Data, 'Color', colors.m2, 'LineWidth', 2);
    semilogy(time, MDSC.Data, '--', 'Color', colors.mdsc, 'LineWidth', 1.5);
    hold off;

    xlabel(time_label);
    ylabel('Cell count');
    title('C. Myeloid Populations', 'FontWeight', 'bold');
    legend({'M1 TAMs', 'M2 TAMs', 'MDSCs'}, 'Location', 'best', 'FontSize', 9);
    grid on; set(gca, 'GridAlpha', 0.3);
catch
    text(0.5, 0.5, 'Myeloid data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

% Panel D: Key ratios
subplot(2, 2, 4);
try
    CD8 = select(simData, {'Name', 'CD8', 'Compartment', 'V_T'});
    Treg = select(simData, {'Name', 'Treg', 'Compartment', 'V_T'});
    M1 = select(simData, {'Name', 'Mac_M1', 'Compartment', 'V_T'});
    M2 = select(simData, {'Name', 'Mac_M2', 'Compartment', 'V_T'});

    cd8_treg = CD8.Data ./ max(Treg.Data, 1);
    m1_m2 = M1.Data ./ max(M2.Data, 1);

    semilogy(time, cd8_treg, 'Color', colors.cd8, 'LineWidth', 2);
    hold on;
    semilogy(time, m1_m2, 'Color', colors.m1, 'LineWidth', 2);
    yline(1, 'k--', 'LineWidth', 1);
    hold off;

    xlabel(time_label);
    ylabel('Ratio');
    title('D. Immune Ratios', 'FontWeight', 'bold');
    legend({'CD8/Treg', 'M1/M2', 'Unity'}, 'Location', 'best', 'FontSize', 9);
    grid on; set(gca, 'GridAlpha', 0.3);
catch
    text(0.5, 0.5, 'Ratio data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

sgtitle(sprintf('PDAC Simulation: %s', strrep(scenario_id, '_', ' ')), ...
        'FontSize', 14, 'FontWeight', 'bold');

%% Figure 2: Tumor Microenvironment
fig2 = figure('Position', [150, 150, 900, 500], 'Color', 'white');
figs(end+1) = fig2;

% Panel A: Stromal compartment
subplot(1, 3, 1);
try
    aPSC = select(simData, {'Name', 'aPSC', 'Compartment', 'V_T'});
    qPSC = select(simData, {'Name', 'qPSC', 'Compartment', 'V_T'});
    ECM = select(simData, {'Name', 'ECM', 'Compartment', 'V_T'});

    yyaxis left
    semilogy(time, aPSC.Data, 'Color', [0.8, 0.4, 0.0], 'LineWidth', 2);
    hold on;
    semilogy(time, qPSC.Data, '--', 'Color', [0.6, 0.6, 0.6], 'LineWidth', 1.5);
    hold off;
    ylabel('Stellate cells');

    yyaxis right
    plot(time, ECM.Data, 'Color', [0.5, 0.3, 0.1], 'LineWidth', 2);
    ylabel('ECM (mg)');

    xlabel(time_label);
    title('A. Stromal Activation', 'FontWeight', 'bold');
    legend({'aPSC', 'qPSC', 'ECM'}, 'Location', 'best', 'FontSize', 9);
    grid on; set(gca, 'GridAlpha', 0.3);
catch
    text(0.5, 0.5, 'Stromal data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

% Panel B: Key cytokines
subplot(1, 3, 2);
try
    TGFb = select(simData, {'Name', 'TGFb', 'Compartment', 'V_T'});
    IL10 = select(simData, {'Name', 'IL10', 'Compartment', 'V_T'});
    IFNg = select(simData, {'Name', 'IFNg', 'Compartment', 'V_T'});

    semilogy(time, TGFb.Data, 'Color', [0.6, 0.3, 0.6], 'LineWidth', 2);
    hold on;
    semilogy(time, IL10.Data, 'Color', [0.3, 0.6, 0.3], 'LineWidth', 2);
    semilogy(time, IFNg.Data, 'Color', [0.9, 0.5, 0.1], 'LineWidth', 2);
    hold off;

    xlabel(time_label);
    ylabel('Concentration (nM)');
    title('B. Cytokine Milieu', 'FontWeight', 'bold');
    legend({'TGF-\beta', 'IL-10', 'IFN-\gamma'}, 'Location', 'best', 'FontSize', 9);
    grid on; set(gca, 'GridAlpha', 0.3);
catch
    text(0.5, 0.5, 'Cytokine data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

% Panel C: T cell exhaustion
subplot(1, 3, 3);
try
    CD8 = select(simData, {'Name', 'CD8', 'Compartment', 'V_T'});
    CD8_exh = select(simData, {'Name', 'CD8_exh', 'Compartment', 'V_T'});

    total_cd8 = CD8.Data + CD8_exh.Data;
    exh_frac = CD8_exh.Data ./ max(total_cd8, 1) * 100;

    yyaxis left
    semilogy(time, CD8.Data, 'Color', colors.cd8, 'LineWidth', 2);
    hold on;
    semilogy(time, CD8_exh.Data, '--', 'Color', [0.7, 0.7, 0.7], 'LineWidth', 1.5);
    hold off;
    ylabel('CD8^+ T cells');

    yyaxis right
    plot(time, exh_frac, 'Color', [0.8, 0.2, 0.2], 'LineWidth', 2);
    ylabel('Exhaustion (%)');
    ylim([0, 100]);

    xlabel(time_label);
    title('C. T Cell Exhaustion', 'FontWeight', 'bold');
    legend({'Active CD8', 'Exhausted', '% Exhausted'}, 'Location', 'best', 'FontSize', 9);
    grid on; set(gca, 'GridAlpha', 0.3);
catch
    text(0.5, 0.5, 'Exhaustion data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

sgtitle(sprintf('Tumor Microenvironment: %s', strrep(scenario_id, '_', ' ')), ...
        'FontSize', 14, 'FontWeight', 'bold');

%% Figure 3: Drug PK
fig3 = figure('Position', [200, 200, 600, 400], 'Color', 'white');
figs(end+1) = fig3;

has_drug_data = false;

try
    drugs_to_check = {'aPD1', 'Cy', 'GVAX_cells'};
    drug_names = {'Anti-PD1', 'Cyclophosphamide', 'GVAX cells'};
    drug_colors = {[0.2, 0.4, 0.8], [0.8, 0.4, 0.2], [0.2, 0.7, 0.3]};

    hold on;
    legend_entries = {};

    for i = 1:length(drugs_to_check)
        try
            if strcmp(drugs_to_check{i}, 'GVAX_cells')
                drug_data = select(simData, {'Name', 'GVAX_cells', 'Compartment', 'V_ID'});
            elseif strcmp(drugs_to_check{i}, 'Cy')
                drug_data = select(simData, {'Name', 'Cy', 'Compartment', 'V_C'});
            else
                drug_data = select(simData, {'Name', drugs_to_check{i}, 'Compartment', 'V_C'});
            end

            if ~isempty(drug_data) && any(drug_data.Data > 0)
                semilogy(time, drug_data.Data, 'Color', drug_colors{i}, 'LineWidth', 2);
                legend_entries{end+1} = drug_names{i}; %#ok<AGROW>
                has_drug_data = true;
            end
        catch
            % Drug not in model
        end
    end
    hold off;

    if has_drug_data
        xlabel(time_label);
        ylabel('Concentration / Amount');
        title('Drug Pharmacokinetics', 'FontWeight', 'bold');
        legend(legend_entries, 'Location', 'best');
        grid on; set(gca, 'GridAlpha', 0.3);
    else
        text(0.5, 0.5, 'No drug administered', 'Units', 'normalized', 'HorizontalAlignment', 'center');
        title('Drug Pharmacokinetics', 'FontWeight', 'bold');
    end
catch
    text(0.5, 0.5, 'PK data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    title('Drug Pharmacokinetics', 'FontWeight', 'bold');
end

end
