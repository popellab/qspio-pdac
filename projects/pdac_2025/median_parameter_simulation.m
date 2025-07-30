%% Median Parameter Simulation - Single Representative Patient
%
% This script runs a single simulation using median parameter values to
% create a representative baseline patient for model validation and
% dose/schedule optimization. Useful for quick model testing before
% running full PSA batches.

clear; close all; sbioreset; startup;

seed = 2025;

%% Configuration
fprintf('=== Median Parameter Simulation ===\n');
psa_config = PSA_config();

%% Model Setup
fprintf('\n=== Model Setup ===\n');
eval(psa_config.model_script);

% Define dose schedule - easily modifiable
dose_schedule = schedule_dosing({'nivolumab'}, 'nivolumab_dose', 20, 'nivolumab_schedule', [0,14,30]);
fprintf('   Dose: 20mg nivolumab at days [0,14,30]\n');

%% Simulation Configuration
fprintf('\n=== Simulation Configuration ===\n');
model = simulation_config(model, ...
    'solver', 'sundials', ...
    'time', 0:1:365, ... % 1 year
    'abs_tolerance', 1e-12, ...
    'rel_tolerance', 1e-9);

%% Parameter Setup with Median Values
fprintf('\n=== Parameter Setup ===\n');
params_in = PSA_param_in_PDAC_GVAX();
params_in = PSA_generate_parameters(model, params_in, 100, 'seed', seed); % Generate 100 for good median

% Create model copy for median simulation
median_model = copyobj(model);

% Set median parameter values
fprintf('Setting median parameter values:\n');
param_count = 0;
for i = 1:length(params_in.names)
    param_name = params_in.names{i};
    if isfield(params_in, param_name) && isfield(params_in.(param_name), 'LHS')
        median_value = median(params_in.(param_name).LHS);
        try
            set(median_model.Parameters(param_name), 'Value', median_value);
            param_count = param_count + 1;
            if param_count <= 5  % Show first 5 for brevity
                fprintf('   %s: %.3e\n', param_name, median_value);
            elseif param_count == 6
                fprintf('   ... and %d more parameters\n', length(params_in.names) - 5);
            end
        catch
            % Parameter might not exist in model, skip silently
        end
    end
end

%% Run Median Simulation
fprintf('\n=== Running Median Simulation ===\n');
try
    tic;
    median_result = sbiosimulate(median_model, dose_schedule);
    sim_time = toc;
    fprintf('✅ Simulation completed in %.2f seconds\n', sim_time);
    
    % Basic summary statistics
    time_days = median_result.Time;
    tumor_data = median_result.Data(:, strcmp(median_result.DataNames, 'Tumor.T_C'));
    
    if ~isempty(tumor_data)
        initial_tumor = tumor_data(1);
        final_tumor = tumor_data(end);
        min_tumor = min(tumor_data);
        [min_val, min_idx] = min(tumor_data);
        time_to_min = time_days(min_idx);
        
        fprintf('\n📊 Tumor Dynamics Summary:\n');
        fprintf('   Initial size: %.2e cells\n', initial_tumor);
        fprintf('   Minimum size: %.2e cells (day %.0f)\n', min_tumor, time_to_min);
        fprintf('   Final size: %.2e cells\n', final_tumor);
        fprintf('   Overall change: %.1f%%\n', ((final_tumor/initial_tumor)-1)*100);
        fprintf('   Best response: %.1f%%\n', ((min_tumor/initial_tumor)-1)*100);
        
        % RECIST classification
        best_response_pct = ((min_tumor/initial_tumor)-1)*100;
        if best_response_pct < -30
            response = 'Partial Response (PR)';
        elseif best_response_pct < 20
            response = 'Stable Disease (SD)';
        else
            response = 'Progressive Disease (PD)';
        end
        fprintf('   RECIST classification: %s\n', response);
    end
    
catch ME
    fprintf('❌ Simulation failed: %s\n', ME.message);
    return;
end

%% Generate Comprehensive Plots
fprintf('\n=== Generating Diagnostic Plots ===\n');

% Plot 1: Patient trajectory using existing function
fprintf('Creating patient trajectory plot...\n');
try
    median_results_cell = {median_result};
    fig_trajectory = plot_patient_trajectory(median_results_cell, 1, median_model);
    if ~isempty(fig_trajectory)
        figure(fig_trajectory);
        sgtitle('Median Parameter Simulation - Patient Trajectory', 'FontSize', 14, 'FontWeight', 'bold');
        fprintf('   ✅ Patient trajectory plot created\n');
    end
catch ME
    fprintf('   ⚠️ Patient trajectory plot failed: %s\n', ME.message);
end

% Skip comprehensive QSP plots - too detailed for median simulation
fig_handles = [];


