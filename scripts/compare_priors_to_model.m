%% Compare Priors CSV Expected Values to Model Parameters
% This script compares the expected values defined in the priors CSV file
% with the actual parameter values after initializing the PDAC model.

%% Setup
clear; clc;

% Get project root directory (parent of scripts/)
[script_dir, ~, ~] = fileparts(mfilename('fullpath'));
project_root = fileparts(script_dir);
cd(project_root);

% Run startup to add paths
run('startup.m');

%% Initialize the model by running immune_oncology_model_PDAC
fprintf('Initializing PDAC model...\n');
immune_oncology_model_PDAC;
fprintf('Model initialized with %d parameters\n\n', length(model.Parameters));

%% Load priors from CSV
priors_file = fullfile(project_root, 'scenarios', 'pdac_priors.csv');
priors_table = readtable(priors_file, 'VariableNamingRule', 'preserve');
fprintf('Loaded %d priors from %s\n\n', height(priors_table), priors_file);

%% Compare priors with model parameters
fprintf('%s\n', repmat('=', 1, 100));
fprintf('COMPARISON: Priors CSV Median Values vs Model Parameter Values\n');
fprintf('%s\n', repmat('=', 1, 100));

% Results storage
results = table('Size', [height(priors_table), 6], ...
    'VariableTypes', {'string', 'double', 'double', 'double', 'string', 'string'}, ...
    'VariableNames', {'Parameter', 'Median', 'Actual', 'RelDiff_Pct', 'Units_CSV', 'Units_Model'});

n_match = 0;
n_mismatch = 0;
n_missing = 0;

fprintf('\n%-35s %15s %15s %12s %s\n', 'Parameter', 'Median', 'Actual', 'Rel Diff %', 'Status');
fprintf('%s\n', repmat('-', 1, 100));

for i = 1:height(priors_table)
    param_name = priors_table.name{i};
    median_value = priors_table.median(i);
    csv_units = priors_table.units{i};

    % Try to find parameter in model (check parameters first, then species)
    param_obj = sbioselect(model, 'Name', param_name, 'Type', 'parameter');
    is_species = false;

    if isempty(param_obj)
        % Not found as parameter, try species (for things like nCD8, nTreg)
        param_obj = sbioselect(model, 'Name', param_name, 'Type', 'species');
        is_species = true;
    end

    if isempty(param_obj)
        % Parameter/species not found in model
        n_missing = n_missing + 1;
        results.Parameter(i) = param_name;
        results.Median(i) = median_value;
        results.Actual(i) = NaN;
        results.RelDiff_Pct(i) = NaN;
        results.Units_CSV(i) = csv_units;
        results.Units_Model(i) = "N/A";

        fprintf('%-35s %15.4e %15s %12s %s\n', param_name, median_value, 'NOT FOUND', '-', '** MISSING **');
    else
        % Species use InitialAmount/InitialAmountUnits, parameters use Value/ValueUnits
        % Handle case where multiple objects are returned (take first one)
        if length(param_obj) > 1
            param_obj = param_obj(1);
        end

        if is_species
            actual_value = get(param_obj, 'InitialAmount');
            model_units = get(param_obj, 'InitialAmountUnits');
        else
            actual_value = get(param_obj, 'Value');
            model_units = get(param_obj, 'ValueUnits');
        end

        % Calculate relative difference
        if median_value ~= 0
            rel_diff = abs((actual_value - median_value) / median_value) * 100;
        else
            rel_diff = abs(actual_value) * 100;
        end

        results.Parameter(i) = param_name;
        results.Median(i) = median_value;
        results.Actual(i) = actual_value;
        results.RelDiff_Pct(i) = rel_diff;
        results.Units_CSV(i) = csv_units;
        results.Units_Model(i) = model_units;

        % Check if values match (within tolerance)
        tol = 1e-6;
        if rel_diff < tol || (median_value == 0 && actual_value == 0)
            n_match = n_match + 1;
            status = 'OK';
        else
            n_mismatch = n_mismatch + 1;
            status = '** MISMATCH **';
        end

        % Add species indicator if applicable
        if is_species
            status = [status ' (species)'];
        end

        fprintf('%-35s %15.4e %15.4e %12.2f %s\n', param_name, median_value, actual_value, rel_diff, status);
    end
end

%% Summary
fprintf('\n%s\n', repmat('=', 1, 100));
fprintf('SUMMARY\n');
fprintf('%s\n', repmat('=', 1, 100));
fprintf('Total parameters in priors CSV: %d\n', height(priors_table));
fprintf('Parameters matching:            %d (%.1f%%)\n', n_match, 100*n_match/height(priors_table));
fprintf('Parameters mismatching:         %d (%.1f%%)\n', n_mismatch, 100*n_mismatch/height(priors_table));
fprintf('Parameters missing from model:  %d (%.1f%%)\n', n_missing, 100*n_missing/height(priors_table));

%% Show mismatches in detail
if n_mismatch > 0
    fprintf('\n%s\n', repmat('=', 1, 100));
    fprintf('MISMATCHED PARAMETERS (Detail)\n');
    fprintf('%s\n', repmat('=', 1, 100));

    mismatch_idx = results.RelDiff_Pct > 1e-6 & ~isnan(results.RelDiff_Pct);
    mismatch_table = results(mismatch_idx, :);
    mismatch_table = sortrows(mismatch_table, 'RelDiff_Pct', 'descend');

    disp(mismatch_table);
end

%% Show missing parameters
if n_missing > 0
    fprintf('\n%s\n', repmat('=', 1, 100));
    fprintf('MISSING PARAMETERS (not found in model)\n');
    fprintf('%s\n', repmat('=', 1, 100));

    missing_idx = isnan(results.Actual);
    missing_params = results.Parameter(missing_idx);

    for j = 1:length(missing_params)
        fprintf('  - %s\n', missing_params(j));
    end
end

%% Save results to file
output_file = fullfile(project_root, 'outputs', 'priors_comparison_results.csv');
writetable(results, output_file);
fprintf('\nResults saved to: %s\n', output_file);
