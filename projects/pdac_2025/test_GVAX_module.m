%% GVAX Module Testing Script
%
% Comprehensive testing script for GVAX module functionality including:
% - GVAX pulse dosing with varying schedules and strengths
% - Parameter sensitivity (Emax, EC50) analysis
% - Immune cascade visualization from APC → T cell → tumor killing
% - Combination with nivolumab testing

clear; close all; sbioreset; startup;

% Add parameter management path
addpath(fullfile(pwd, 'core'));

%% Configuration
fprintf('=== GVAX Module Testing ===\n');

%% Setup Base Model
fprintf('\n=== Setting up base model ===\n');

% Setup base model
immune_oncology_model_PDAC;

% Load parameters for GVAX module (using simple parameters_PDAC format)
gvax_params = parameters_PDAC_v2();

% Add GVAX module (now requires params)
model = gvax_module(model, gvax_params);

% Verify GVAX components were added
% Search for GVAX_cells species (use the general search that worked)
gvax_cells = sbioselect(model, 'Name', 'GVAX_cells', 'Type', 'species');
gvax_h_recruit = sbioselect(model, 'Name', 'H_GVAX_recruit', 'Type', 'parameter');
gvax_h_mature = sbioselect(model, 'Name', 'H_GVAX_mature', 'Type', 'parameter');

% Verify it's in the correct compartment
if ~isempty(gvax_cells)
    compartment_name = get(gvax_cells.Parent, 'Name');
    if ~strcmp(compartment_name, 'V_T')
        warning('⚠️ GVAX_cells found in %s instead of V_T', compartment_name);
    end
end

if ~isempty(gvax_cells) && ~isempty(gvax_h_recruit) && ~isempty(gvax_h_mature)
    fprintf('✅ GVAX module components successfully added\n');
    fprintf('   GVAX_cells species: %.0f cells (in %s)\n', get(gvax_cells, 'InitialAmount'), get(gvax_cells.Parent, 'Name'));
    fprintf('   H_GVAX_recruit Hill function: %.3f\n', get(gvax_h_recruit, 'Value'));
    fprintf('   H_GVAX_mature Hill function: %.3f\n', get(gvax_h_mature, 'Value'));
else
    fprintf('❌ GVAX module components not all found:\n');
    fprintf('   GVAX_cells: %s\n', mat2str(~isempty(gvax_cells)));
    fprintf('   H_GVAX_recruit: %s\n', mat2str(~isempty(gvax_h_recruit)));
    fprintf('   H_GVAX_mature: %s\n', mat2str(~isempty(gvax_h_mature)));
end

% Check if GVAX antigen release reaction was added
gvax_antigen_rxn = sbioselect(model, 'Type', 'reaction', 'Name', 'GVAX_antigen_release');
if ~isempty(gvax_antigen_rxn)
    fprintf('✅ GVAX antigen release reaction successfully added\n');
    fprintf('   Reaction: %s\n', get(gvax_antigen_rxn, 'Reaction'));
    fprintf('   Rate: %s\n', get(gvax_antigen_rxn, 'ReactionRate'));
else
    fprintf('❌ GVAX antigen release reaction was NOT added\n');
    
    % Check if P1 exists to help debug
    P1_species = sbioselect(model, 'Name', 'P1', 'Type', 'species');
    if ~isempty(P1_species)
        fprintf('   P1 species found in: ');
        for i = 1:length(P1_species)
            fprintf('%s ', P1_species(i).Parent.Name);
        end
        fprintf('\n');
    else
        fprintf('   P1 species not found in model\n');
    end
end

% Print current parameter value and show how to manually set it
k_APC_mig_param = sbioselect(model, 'Name', 'k_APC_mig', 'Type', 'parameter');
if ~isempty(k_APC_mig_param)
    fprintf('Current k_APC_mig value: %.2f %s\n', get(k_APC_mig_param, 'Value'), get(k_APC_mig_param, 'ValueUnits'));
else
    fprintf('⚠️ k_APC_mig parameter not found in model\n');
end

% Example: How to manually set a parameter value by hand
% k_APC_mig_param = sbioselect(model, 'Name', 'k_APC_mig', 'Type', 'parameter');
% if ~isempty(k_APC_mig_param)
%     set(k_APC_mig_param, 'Value', 2.0);  % Set to 2.0 instead of default 4.0
%     fprintf('Manually set k_APC_mig to: %.2f %s\n', get(k_APC_mig_param, 'Value'), get(k_APC_mig_param, 'ValueUnits'));
% end

% Set initial conditions once for the base model
fprintf('⏳ Establishing initial conditions...\n');

% Add output function for debugging
% config = getconfigset(model);
% set(config, 'OutputFcn', @debugOutputFcn);

try
    [model, ic_success, ~] = initial_conditions(model);

    if ~ic_success
        error('❌ Initial conditions could not be established');
    end
    fprintf('✅ Initial conditions established successfully\n');

    % Debug: Print key parameter values
    try
        fprintf('DEBUG - Key parameters:\n');
        fprintf('  k_CD8_act: %g\n', get(sbioselect(model, 'Name', 'k_CD8_act'), 'Value'));
        fprintf('  n_CD8_clones: %g\n', get(sbioselect(model, 'Name', 'n_CD8_clones'), 'Value'));
        fprintf('  IL2_50: %g\n', get(sbioselect(model, 'Name', 'IL2_50'), 'Value'));
        fprintf('  nCD8 (LN): %g\n', get(sbioselect(model, 'Name', 'nCD8', 'Location', 'V_LN'), 'InitialAmount'));
        fprintf('  IL2 (LN): %g\n', get(sbioselect(model, 'Name', 'IL2', 'Location', 'V_LN'), 'InitialAmount'));
    catch
        fprintf('Could not print all debug parameters\n');
    end

catch ME
    error('❌ Initial conditions setup failed: %s', ME.message);
end

% Custom debug output function
function status = debugOutputFcn(t, y, flag, varargin)
    status = 0;
    if strcmp(flag, '')  % Called during integration
        if ~isempty(t) && length(t) > 0
            fprintf('DEBUG: t=%.3f, max(y)=%.2e, any_inf=%d, any_nan=%d\n', ...
                t(end), max(abs(y(:))), any(isinf(y(:))), any(isnan(y(:))));

            % Stop if values get too large
            if max(abs(y(:))) > 1e12
                fprintf('❌ STOPPING: Values exceeded 1e12\n');
                status = 1;  % Stop integration
            end
        end
    end
end



%% Section 1: GVAX Dosing Framework
fprintf('\n=== Section 1: GVAX Dosing Framework ===\n');

% Define GVAX pulse schedules
gvax_schedules = {
    struct('name', 'Control (No GVAX)', 'times', [], 'strengths', []), ...
    % struct('name', 'Single Pulse (Day 0)', 'times', 0, 'strengths', 5e8), ...
    % struct('name', 'Double Pulse (Days 0+21)', 'times', [0, 21], 'strengths', [5e8, 5e8]), ...
    struct('name', 'Triple Pulse (Days 21+42+63)', 'times', [21, 42], 'strengths', [5e8, 5e8])
};

% Simulation settings
sim_time = 0:1:365;  % 100 days for faster initial testing
results_schedules = cell(length(gvax_schedules), 1);

% Test each schedule
for i = 1:length(gvax_schedules)
    schedule = gvax_schedules{i};
    fprintf('Testing: %s\n', schedule.name);
    
    % Create model copy
    test_model = copyobj(model);
    
    % Setup GVAX dosing schedule using schedule_dosing
    dose_schedule = [];
    if ~isempty(schedule.times)
        % Convert schedule to the format expected by schedule_dosing
        gvax_dose = schedule.strengths(1); % Direct cell count
        gvax_schedule = [schedule.times(1), 21, length(schedule.times)-1]; % [start, interval, repeat]
        
        % Use existing schedule_dosing function
        dose_schedule = schedule_dosing('GVAX', 'GVAX_dose', gvax_dose, 'GVAX_schedule', gvax_schedule);
    end
    
    % Configure simulation
    test_model = simulation_config(test_model, 'solver', 'sundials', 'time', sim_time, ...
                                   'abs_tolerance', 1e-6, 'rel_tolerance', 1e-9);
    
    % Run simulation
    try
        tic;
        results_schedules{i} = sbiosimulate(test_model, dose_schedule);
        fprintf('  ✅ Completed in %.2f seconds\n', toc);
        
        % Quick check of GVAX cells
        try
            gvax_data = select(results_schedules{i}, {'Name', 'GVAX_cells'});
            max_cells = max(gvax_data.Data);
            fprintf('  📊 Max GVAX cells: %.1e\n', max_cells);
        catch
            fprintf('  ⚠️ Could not extract GVAX cells data\n');
        end
    catch ME
        fprintf('  ❌ Failed: %s\n', ME.message);
        results_schedules{i} = [];
        continue;
    end
end

%% Section 2: Parameter Sweep Design
% fprintf('\n=== Section 2: Parameter Sweep Design ===\n');

% % Define parameter variations for new GVAX implementation
% k_recruit_values = [5e5, 1e6, 2e6, 5e6]; % cell/(mL·day)
% k_mature_values = [0.05, 0.1, 0.2, 0.5]; % 1/day
% ec50_values = [0.25, 0.5, 1.0, 2.0]; % dimensionless

% % Create parameter sweep matrix (simplified for initial testing)
% param_combinations = cell(length(k_recruit_values) * length(ec50_values), 1);
% idx = 1;
% for k = 1:length(k_recruit_values)
%     for e = 1:length(ec50_values)
%         param_combinations{idx} = struct('k_recruit', k_recruit_values(k), ...
%                                         'k_mature', k_mature_values(min(k, length(k_mature_values))), ...
%                                         'ec50', ec50_values(e));
%         idx = idx + 1;
%     end
% end

% fprintf('Testing %d parameter combinations\n', length(param_combinations));

% % Test parameter sweep with single pulse schedule
% results_params = cell(length(param_combinations), 1);
% base_schedule = gvax_schedules{2}; % Single pulse

% for i = 1:length(param_combinations)
%     params_test = param_combinations{i};
%     fprintf('Testing k_recruit=%.1e, k_mature=%.2f, EC50=%.2f\n', ...
%             params_test.k_recruit, params_test.k_mature, params_test.ec50);
    
%     % Create model copy
%     test_model = copyobj(model);
    
%     % Set parameter values for new GVAX implementation
%     set(sbioselect(test_model, 'Name', 'k_GVAX_recruit'), 'Value', params_test.k_recruit);
%     set(sbioselect(test_model, 'Name', 'k_GVAX_mature'), 'Value', params_test.k_mature);
%     set(sbioselect(test_model, 'Name', 'EC50_GVAX_recruit'), 'Value', params_test.ec50);
%     set(sbioselect(test_model, 'Name', 'EC50_GVAX_mature'), 'Value', params_test.ec50);
    
%     % Setup dosing (single pulse) using schedule_dosing
%     gvax_dose = 2.0 * 1e8; % Scale dimensionless signal to cell count
%     dose_schedule = schedule_dosing('GVAX', 'GVAX_dose', gvax_dose, 'GVAX_schedule', [0, 21, 0]);
    
%     % Configure simulation
%     test_model = simulation_config(test_model, 'solver', 'sundials', 'time', sim_time, ...
%                                    'abs_tolerance', 1e-6, 'rel_tolerance', 1e-9);
    
%     % Run simulation
%     try
%         results_params{i} = sbiosimulate(test_model, dose_schedule);
%         fprintf('  ✅ Completed\n');
%     catch ME
%         fprintf('  ❌ Failed: %s\n', ME.message);
%         results_params{i} = [];
%     end
% end

%% Summary Analysis
fprintf('\n=== Summary Analysis ===\n');

% Schedule comparison
if any(~cellfun(@isempty, results_schedules))
    fprintf('\n📊 Schedule Effect Summary:\n');
    for i = 1:length(results_schedules)
        if isempty(results_schedules{i}), continue; end
        schedule_name = gvax_schedules{i}.name;
        try
            tumor = select(results_schedules{i}, {'Name','C_total'});
            if isempty(tumor), continue; end
            initial_tumor = tumor.Data(1);
            final_tumor = tumor.Data(end);
            best_response = ((min(tumor.Data)/initial_tumor)-1)*100;
            
            fprintf('  %s:\n', schedule_name);
            fprintf('    Final tumor: %.2e cells (%.1f%% vs initial)\n', ...
                    final_tumor, (final_tumor/initial_tumor-1)*100);
            fprintf('    Best response: %.1f%%\n', best_response);
            
            % Check for APC enhancement
            if ~strcmp(schedule_name, 'Control (No GVAX)')
                mapc_data = select(results_schedules{i}, {'Name', 'mAPC', 'Type', 'species', 'Compartment', 'V_T'});
                if ~isempty(mapc_data)
                    peak_mapc = max(mapc_data.Data);
                    fprintf('    Peak mature APCs: %.1e cells\n', peak_mapc);
                end
            end
        catch
            fprintf('  %s: Analysis failed\n', schedule_name);
        end
    end
end

fprintf('\n=== GVAX Testing Complete ===\n');
