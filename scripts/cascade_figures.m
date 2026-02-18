% Generate cascade figures for presentation
%
% This script generates:
%   1. cascade_summary_gvax_nivo.png - 6-panel summary for main presentation
%   2. 8 detailed cascade figures for backup slides

%% Run simulations (both 90 days for full treatment effect trajectory)
sim_time = 0:0.5:90;
fprintf('Running simulations (0-90 days)...\n');
[simBase, ~, ~] = run_median_simulation('scenarios/clinical_progression.yaml', 'sim_time', sim_time);
[simTx, ~, scenario] = run_median_simulation('scenarios/gvax_nivo_neoadjuvant_zheng2022.yaml', 'sim_time', sim_time);

%% Generate cascade summary (6-panel)
fprintf('Generating cascade summary...\n');
fig = plot_cascade_summary(simBase, simTx, scenario.scenario_id);
saveas(fig, 'figures/cascade_summary_gvax_nivo.png');
fprintf('  Saved: figures/cascade_summary_gvax_nivo.png\n');

%% Generate full mechanism cascade (8 figures)
fprintf('Generating full mechanism cascade...\n');
figs = plot_mechanism_cascade(simBase, simTx, scenario.scenario_id);

% Save with names expected by LaTeX presentation
fig_names = {'cascade_input_apc', 'cascade_tcell_activation', ...
             'cascade_tcell_killing', 'cascade_checkpoint', ...
             'cascade_caf_subtypes', 'cascade_hypoxia_metabolism', ...
             'cascade_nk_innate', 'cascade_chemokine_trafficking'};

for i = 1:length(figs)
    filename = sprintf('figures/%s.png', fig_names{i});
    saveas(figs(i), filename);
    fprintf('  Saved: %s\n', filename);
end

fprintf('\nAll cascade figures generated successfully.\n');
fprintf('Main slide: figures/cascade_summary_gvax_nivo.png\n');
fprintf('Backup slides: figures/cascade_*.png\n');
