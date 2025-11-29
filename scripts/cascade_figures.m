  % Standalone
  [simBase, ~, ~] = run_median_simulation('baseline');
  [simTx, ~, scenario] = run_median_simulation('scenarios/gvax_nivo_neoadjuvant_zheng2022.yaml');
  figs = plot_mechanism_cascade(simBase, simTx, scenario.scenario_id);
