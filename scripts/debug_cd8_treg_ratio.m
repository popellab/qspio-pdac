% Debug script to diagnose CD8/Treg ratio issues
% Run this to see actual species values at diagnosis timepoint

clear; clc;
fprintf('=== CD8/Treg Ratio Diagnostic ===\n\n');

% Build model
[model, params, ~] = immune_oncology_model_PDAC();

% Check if CCL5 module is loaded
ccl5_params = {'k_CCL5_sec', 'k_CCL5_deg', 'CCL5_50_Treg', 'k_CCR5_Treg_rec'};
fprintf('Checking CCL5 module parameters:\n');
for i = 1:length(ccl5_params)
    try
        p = sbioselect(model, 'Name', ccl5_params{i});
        if ~isempty(p)
            fprintf('  %s = %g %s ✓\n', ccl5_params{i}, p.Value, p.ValueUnits);
        else
            fprintf('  %s NOT FOUND ✗\n', ccl5_params{i});
        end
    catch
        fprintf('  %s NOT FOUND ✗\n', ccl5_params{i});
    end
end

% Check CCL5 species
try
    ccl5_species = sbioselect(model, 'Name', 'CCL5', 'Type', 'species');
    if ~isempty(ccl5_species)
        fprintf('  V_T.CCL5 species exists ✓\n');
    else
        fprintf('  V_T.CCL5 species NOT FOUND ✗\n');
    end
catch
    fprintf('  V_T.CCL5 species NOT FOUND ✗\n');
end

fprintf('\n');

% Set up initial conditions
configset = getconfigset(model, 'active');
set(configset, 'StopTime', 365*5);  % 5 years
set(configset.SolverOptions, 'AbsoluteTolerance', 1e-9);
set(configset.SolverOptions, 'RelativeTolerance', 1e-6);

% Apply initial conditions
model = initial_conditions(model, params);

% Run simulation
fprintf('Running simulation...\n');
try
    simData = sbiosimulate(model);
    fprintf('Simulation completed successfully.\n\n');
catch ME
    fprintf('Simulation FAILED: %s\n', ME.message);
    return;
end

% Extract time
time = simData.Time;

% Find species indices
species_names = {'V_T.CD8', 'V_T.CD8_exh', 'V_T.Treg', 'V_T.Th', 'V_T.C1', 'V_T', 'V_T.CCL5'};
fprintf('Species values at key timepoints:\n');
fprintf('%-15s', 'Time (days)');
for i = 1:length(species_names)
    fprintf('%15s', species_names{i});
end
fprintf('%15s\n', 'CD8/Treg');
fprintf('%s\n', repmat('-', 1, 15 + 15*length(species_names) + 15));

% Check at multiple timepoints
timepoints = [0, 30, 90, 180, 365, 730, 1825];  % days
for t = timepoints
    [~, idx] = min(abs(time - t));
    fprintf('%-15.0f', time(idx));

    cd8_total = 0;
    treg_val = 0;

    for i = 1:length(species_names)
        try
            col_idx = find(strcmp(simData.DataNames, species_names{i}));
            if ~isempty(col_idx)
                val = simData.Data(idx, col_idx);
                fprintf('%15.4g', val);

                if strcmp(species_names{i}, 'V_T.CD8')
                    cd8_total = cd8_total + val;
                elseif strcmp(species_names{i}, 'V_T.CD8_exh')
                    cd8_total = cd8_total + val;
                elseif strcmp(species_names{i}, 'V_T.Treg')
                    treg_val = val;
                end
            else
                fprintf('%15s', 'N/A');
            end
        catch
            fprintf('%15s', 'ERR');
        end
    end

    % Print CD8/Treg ratio
    if treg_val > 0
        fprintf('%15.4g', cd8_total / treg_val);
    else
        fprintf('%15s', 'INF');
    end
    fprintf('\n');
end

fprintf('\n=== Analysis ===\n');

% Get final values
[~, final_idx] = min(abs(time - 0));  % t=0 is diagnosis
cd8_idx = find(strcmp(simData.DataNames, 'V_T.CD8'));
cd8_exh_idx = find(strcmp(simData.DataNames, 'V_T.CD8_exh'));
treg_idx = find(strcmp(simData.DataNames, 'V_T.Treg'));

if ~isempty(cd8_idx) && ~isempty(cd8_exh_idx) && ~isempty(treg_idx)
    cd8_val = simData.Data(final_idx, cd8_idx);
    cd8_exh_val = simData.Data(final_idx, cd8_exh_idx);
    treg_val = simData.Data(final_idx, treg_idx);

    cd8_total = cd8_val + cd8_exh_val;
    ratio = cd8_total / treg_val;

    fprintf('\nAt diagnosis (t=0):\n');
    fprintf('  V_T.CD8 (non-exhausted): %.4g cells\n', cd8_val);
    fprintf('  V_T.CD8_exh (exhausted): %.4g cells\n', cd8_exh_val);
    fprintf('  V_T.CD8 total: %.4g cells\n', cd8_total);
    fprintf('  V_T.Treg: %.4g cells\n', treg_val);
    fprintf('  CD8/Treg ratio: %.4g\n', ratio);
    fprintf('  Observed ratio: 1.656\n');
    fprintf('  Factor off: %.1fx\n', ratio / 1.656);

    fprintf('\nExhaustion fraction: %.2f%% (observed: 1.89%%)\n', 100 * cd8_exh_val / cd8_total);
end

% Check trafficking parameters
fprintf('\n=== Trafficking Parameters ===\n');
trafficking_params = {'q_CD8_T_in', 'q_Treg_T_in', 'k_CCR5_Treg_rec'};
for i = 1:length(trafficking_params)
    try
        p = sbioselect(model, 'Name', trafficking_params{i});
        if ~isempty(p)
            fprintf('  %s = %g %s\n', trafficking_params{i}, p.Value, p.ValueUnits);
        end
    catch
    end
end

fprintf('\nDone.\n');
