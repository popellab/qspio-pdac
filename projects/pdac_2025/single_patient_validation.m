%% Single Patient Validation - Median Parameter Simulation
%
% Runs a single simulation using median parameter values for model validation
% and dose/schedule optimization. Creates comprehensive visualizations to
% validate model behavior before running full PSA batches.

clear; close all; sbioreset; startup;

seed = 2025;

%% Configuration
fprintf('=== Single Patient Validation ===\n');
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

% Enhanced comprehensive QSP plots for validation
fprintf('Creating comprehensive QSP plots...\n');
try
    fig_handles = plot_qsp_comprehensive(median_result, median_model, ...
        'patient_id', 'Validation_Patient', ...
        'save_plots', false, ...
        'time_units', 'days');
    fprintf('   ✅ Comprehensive QSP plots created (%d figures)\n', length(fig_handles));
catch ME
    fprintf('   ⚠️ Comprehensive QSP plots failed: %s\n', ME.message);
    fig_handles = [];
end

% Plot 3: Custom summary plot
fprintf('Creating simulation summary plot...\n');
try
    fig_summary = create_median_summary_plot(median_result, median_model);
    fprintf('   ✅ Summary plot created\n');
catch ME
    fprintf('   ⚠️ Summary plot failed: %s\n', ME.message);
    fig_summary = [];
end

%% Save Results
fprintf('\n=== Saving Results ===\n');
timestamp = datestr(now, 'yyyymmdd_HHMMSS');
results_file = sprintf('single_patient_validation_%s.mat', timestamp);

% Collect all figure handles
all_figs = [];
if exist('fig_trajectory', 'var') && ~isempty(fig_trajectory)
    all_figs(end+1) = fig_trajectory;
end
if exist('fig_handles', 'var') && ~isempty(fig_handles)
    all_figs = [all_figs, fig_handles];
end
if exist('fig_summary', 'var') && ~isempty(fig_summary)
    all_figs(end+1) = fig_summary;
end

save(results_file, 'median_result', 'median_model', 'params_in', 'psa_config', ...
     'dose_schedule', 'all_figs', 'timestamp');

fprintf('Results saved to: %s\n', results_file);
fprintf('Total figures created: %d\n', length(all_figs));

%% Display Final Summary
fprintf('\n📋 VALIDATION SUMMARY\n');
fprintf('=====================\n');
fprintf('Model: %s\n', psa_config.model_script);
fprintf('Dose: 20mg nivolumab at days [0,14,30]\n');
fprintf('Simulation time: 365 days\n');
fprintf('Parameters: %d median values applied\n', param_count);
if exist('response', 'var')
    fprintf('RECIST response: %s\n', response);
end
fprintf('Execution time: %.2f seconds\n', sim_time);
fprintf('Results file: %s\n', results_file);

fprintf('\n🎯 Next Steps:\n');
fprintf('   • Modify dose_schedule above to test different regimens\n');
fprintf('   • Adjust simulation time for longer follow-up\n');
fprintf('   • Compare with PSA results using the same dose\n');
fprintf('   • Use as baseline for parameter sensitivity studies\n');

%% Helper Function for Summary Plot
function fig = create_median_summary_plot(simData, model)
    fig = figure('Position', [100, 100, 1400, 900]);
    
    time_days = simData.Time;
    time_weeks = time_days / 7;
    data_names = simData.DataNames;
    data = simData.Data;
    
    % Subplot 1: Tumor growth with RECIST lines
    subplot(2,3,1);
    tumor_idx = find(contains(data_names, 'Tumor.T_C'));
    if ~isempty(tumor_idx)
        tumor_data = data(:,tumor_idx);
        baseline = tumor_data(1);
        percent_change = ((tumor_data - baseline) / baseline) * 100;
        
        plot(time_weeks, percent_change, 'b-', 'LineWidth', 2);
        hold on;
        yline(20, 'r--', 'PD', 'LineWidth', 1.5);
        yline(-30, 'g--', 'PR', 'LineWidth', 1.5);
        yline(0, 'k:', 'Baseline', 'LineWidth', 1);
        
        xlabel('Time (weeks)');
        ylabel('Tumor Change (%)');
        title('RECIST Response');
        grid on; grid alpha 0.3;
        ylim([-100, 200]);
    end
    
    % Subplot 2: Absolute tumor size
    subplot(2,3,2);
    if ~isempty(tumor_idx)
        semilogy(time_weeks, data(:,tumor_idx), 'b-', 'LineWidth', 2);
        xlabel('Time (weeks)');
        ylabel('Tumor Cells');
        title('Tumor Growth');
        grid on; grid alpha 0.3;
    end
    
    % Subplot 3: T effector cells
    subplot(2,3,3);
    teff_idx = find(contains(data_names, 'Tumor.T_eff'));
    if ~isempty(teff_idx)
        plot(time_weeks, data(:,teff_idx), 'r-', 'LineWidth', 2);
        xlabel('Time (weeks)');
        ylabel('CD8+ T Cells');
        title('Effector T Cells');
        grid on; grid alpha 0.3;
    end
    
    % Subplot 4: Drug concentration
    subplot(2,3,4);
    drug_idx = find(contains(data_names, 'nivolumab'));
    if ~isempty(drug_idx)
        semilogy(time_weeks, data(:,drug_idx(1)), 'm-', 'LineWidth', 2);
        xlabel('Time (weeks)');
        ylabel('Concentration');
        title('Nivolumab (Central)');
        grid on; grid alpha 0.3;
    end
    
    % Subplot 5: T cell ratio
    subplot(2,3,5);
    treg_idx = find(contains(data_names, 'Tumor.T_reg'));
    if ~isempty(teff_idx) && ~isempty(treg_idx)
        ratio = data(:,teff_idx) ./ max(data(:,treg_idx), 1e-10);
        semilogy(time_weeks, ratio, 'g-', 'LineWidth', 2);
        xlabel('Time (weeks)');
        ylabel('Teff:Treg Ratio');
        title('T Cell Balance');
        grid on; grid alpha 0.3;
    end
    
    % Subplot 6: Key biomarkers summary
    subplot(2,3,6);
    if ~isempty(tumor_idx) && ~isempty(teff_idx)
        % Calculate key metrics over time
        tumor_burden = data(:,tumor_idx) / data(1,tumor_idx); % Normalized
        immune_activation = data(:,teff_idx) / max(data(:,teff_idx)); % Normalized
        
        plot(time_weeks, tumor_burden, 'b-', 'LineWidth', 2, 'DisplayName', 'Tumor Burden');
        hold on;
        plot(time_weeks, immune_activation, 'r-', 'LineWidth', 2, 'DisplayName', 'Immune Activation');
        
        xlabel('Time (weeks)');
        ylabel('Normalized Level');
        title('Key Biomarkers');
        legend('Location', 'best');
        grid on; grid alpha 0.3;
    end
    
    sgtitle('Single Patient Validation - Comprehensive Summary', 'FontSize', 16, 'FontWeight', 'bold');
end
