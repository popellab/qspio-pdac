%% PSA Diagnostic Analysis - Individual Patient Trajectories
%
% This script demonstrates how to use the enhanced diagnostic plotting
% to examine individual patient simulation trajectories from PSA results.
% It loads PSA results and creates detailed diagnostic plots for specific
% patients to understand their response patterns.

clear; close all; sbioreset; startup;

%% Load PSA Results
% First, load your completed PSA results
try
    % Option 1: Load from saved results file
    results_file = 'PSA_results_ssh_simple.mat';
    if exist(results_file, 'file')
        fprintf('📂 Loading PSA results from %s...\n', results_file);
        load(results_file, 'results', 'metadata', 'filtered_results', 'params_in', 'psa_config');
    else
        error('PSA results file not found. Run PSA_script_ssh_simple.m first.');
    end
catch ME
    fprintf('❌ Error loading results: %s\n', ME.message);
    fprintf('Please run PSA_script_ssh_simple.m first to generate results.\n');
    return;
end

%% Setup Model for Diagnostic Plotting
% Recreate the model to get structure info for plotting
fprintf('🔧 Setting up model for diagnostic plotting...\n');
eval(psa_config.model_script);
dose_schedule = schedule_dosing({'nivolumab'}, 'nivolumab_dose', 3, 'nivolumab_schedule', [0,14,30]);

% Configure model
model = simulation_config(model, ...
    'solver', 'sundials', ...
    'time', 0:1:1095, ... % 3 years
    'abs_tolerance', 1e-12, ...
    'rel_tolerance', 1e-9);

%% Select Patients for Diagnostic Analysis
fprintf('\n📊 Analyzing patient response patterns...\n');

% Get response categories from filtered results
if exist('filtered_results', 'var') && isfield(filtered_results, 'plausible_successful')
    plausible_patients = filtered_results.plausible_successful;
    fprintf('   Plausible patients: %d\n', length(plausible_patients));
else
    % Use all successful patients
    plausible_patients = find([metadata.status] == 1);
    fprintf('   All successful patients: %d\n', length(plausible_patients));
end

if isempty(plausible_patients)
    error('No successful patients found for analysis');
end

% Calculate tumor volume changes for response classification
final_volumes = zeros(length(plausible_patients), 1);
baseline_volumes = zeros(length(plausible_patients), 1);

for i = 1:length(plausible_patients)
    patient_idx = plausible_patients(i);
    simData = results{patient_idx};
    
    [~, V_T, ~] = selectbyname(simData, 'V_T');
    baseline_volumes(i) = V_T(1);
    final_volumes(i) = V_T(end);
end

% Classify responses
percent_change = ((final_volumes - baseline_volumes) ./ baseline_volumes) * 100;
responders = plausible_patients(percent_change < -30);     % PR: >30% decrease
stable = plausible_patients(percent_change >= -30 & percent_change < 20);  % SD: -30% to +20%
progressors = plausible_patients(percent_change >= 20);    % PD: >20% increase

fprintf('   Response classification:\n');
fprintf('     Responders (PR): %d patients\n', length(responders));
fprintf('     Stable disease (SD): %d patients\n', length(stable));
fprintf('     Progressors (PD): %d patients\n', length(progressors));

%% Select Representative Patients
% Choose representative patients from each response category
selected_patients = [];
patient_labels = {};

if ~isempty(responders)
    % Best responder
    [~, best_idx] = min(percent_change(ismember(plausible_patients, responders)));
    best_responder = responders(best_idx);
    selected_patients(end+1) = best_responder;
    patient_labels{end+1} = sprintf('Best Responder (P%03d)', best_responder);
end

if ~isempty(stable)
    % Representative stable patient (middle of range)
    stable_changes = percent_change(ismember(plausible_patients, stable));
    [~, mid_idx] = min(abs(stable_changes - median(stable_changes)));
    stable_patient = stable(mid_idx);
    selected_patients(end+1) = stable_patient;
    patient_labels{end+1} = sprintf('Stable Disease (P%03d)', stable_patient);
end

if ~isempty(progressors)
    % Fastest progressor
    [~, worst_idx] = max(percent_change(ismember(plausible_patients, progressors)));
    worst_progressor = progressors(worst_idx);
    selected_patients(end+1) = worst_progressor;
    patient_labels{end+1} = sprintf('Fast Progressor (P%03d)', worst_progressor);
end

% Add a few random patients for comparison
if length(plausible_patients) > length(selected_patients)
    remaining_patients = setdiff(plausible_patients, selected_patients);
    n_random = min(2, length(remaining_patients));
    random_patients = remaining_patients(randperm(length(remaining_patients), n_random));
    
    for i = 1:length(random_patients)
        selected_patients(end+1) = random_patients(i);
        patient_labels{end+1} = sprintf('Random Patient (P%03d)', random_patients(i));
    end
end

fprintf('\n🎯 Selected %d patients for detailed diagnostic analysis:\n', length(selected_patients));
for i = 1:length(selected_patients)
    fprintf('   %d. %s\n', i, patient_labels{i});
end

%% Generate Diagnostic Plots for Selected Patients
fprintf('\n📈 Generating diagnostic plots...\n');

all_fig_handles = [];

for i = 1:length(selected_patients)
    patient_idx = selected_patients(i);
    patient_id = sprintf('P%03d', patient_idx);
    
    fprintf('   Creating plots for %s (%s)...\n', patient_id, patient_labels{i});
    
    % Get simulation data for this patient
    simData = results{patient_idx};
    
    % Create comprehensive diagnostic plots
    fig_handles = plot_qsp_comprehensive(simData, model, ...
        'patient_id', patient_id, ...
        'save_plots', true, ...
        'plot_selection', {'tumor', 'immune', 'checkpoints'}, ...
        'time_units', 'days');
    
    all_fig_handles = [all_fig_handles, fig_handles];
    
    % Add response information to tumor plot
    if ~isempty(fig_handles)
        figure(fig_handles(1));  % Tumor dynamics figure
        
        % Add text annotation with response info
        annotation('textbox', [0.02, 0.95, 0.3, 0.05], ...
            'String', sprintf('%s\nFinal change: %.1f%%', patient_labels{i}, ...
                     percent_change(plausible_patients == patient_idx)), ...
            'FontSize', 10, 'FontWeight', 'bold', ...
            'BackgroundColor', 'white', 'EdgeColor', 'black');
    end
end

%% Create Comparison Summary Plot
fprintf('   Creating comparison summary...\n');

fig_summary = figure('Position', [50, 50, 1400, 1000]);
all_fig_handles(end+1) = fig_summary;

sgtitle('PSA Diagnostic Summary - Selected Patients', 'FontSize', 16, 'FontWeight', 'bold');

% Plot 1: Tumor volume trajectories
subplot(2,3,1); hold on; box on;
colors = lines(length(selected_patients));

for i = 1:length(selected_patients)
    patient_idx = selected_patients(i);
    simData = results{patient_idx};
    
    [~, V_T, ~] = selectbyname(simData, 'V_T');
    time_weeks = simData.time / 7;
    
    plot(time_weeks, V_T, 'Color', colors(i,:), 'LineWidth', 2);
end

xlabel('Time (weeks)');
ylabel('Tumor Volume (L)');
title('Tumor Volume Trajectories');
legend(patient_labels, 'Location', 'best', 'FontSize', 8);
set(gca, 'YScale', 'log');
grid on; grid alpha 0.3;

% Plot 2: RECIST response over time
subplot(2,3,2); hold on; box on;

for i = 1:length(selected_patients)
    patient_idx = selected_patients(i);
    simData = results{patient_idx};
    
    [~, V_T, ~] = selectbyname(simData, 'V_T');
    time_weeks = simData.time / 7;
    baseline = V_T(1);
    percent_change_time = ((V_T - baseline) / baseline) * 100;
    
    plot(time_weeks, percent_change_time, 'Color', colors(i,:), 'LineWidth', 2);
end

% Add RECIST thresholds
yline(20, 'r--', 'PD', 'LineWidth', 1.5);
yline(-30, 'g--', 'PR', 'LineWidth', 1.5);
yline(0, 'k:', 'Baseline', 'LineWidth', 1);

xlabel('Time (weeks)');
ylabel('Tumor Change (%)');
title('RECIST Response Comparison');
legend(patient_labels, 'Location', 'best', 'FontSize', 8);
grid on; grid alpha 0.3;
ylim([-100, 200]);

% Plot 3: T effector cell density in tumor
subplot(2,3,3); hold on; box on;

for i = 1:length(selected_patients)
    patient_idx = selected_patients(i);
    simData = results{patient_idx};
    
    try
        [~, V_T, ~] = selectbyname(simData, 'V_T');
        [~, T1, ~] = selectbyname(simData, 'V_T.T1');
        time_weeks = simData.time / 7;
        
        T_density = T1 ./ V_T / 1e3; % cells/mm³
        plot(time_weeks, T_density, 'Color', colors(i,:), 'LineWidth', 2);
    catch
        fprintf('   Warning: T cell data not available for patient %d\n', patient_idx);
    end
end

xlabel('Time (weeks)');
ylabel('T Effector Density (cells/mm³)');
title('T Cell Infiltration');
legend(patient_labels, 'Location', 'best', 'FontSize', 8);
grid on; grid alpha 0.3;

% Plot 4: T effector:Treg ratio
subplot(2,3,4); hold on; box on;

for i = 1:length(selected_patients)
    patient_idx = selected_patients(i);
    simData = results{patient_idx};
    
    try
        [~, T1, ~] = selectbyname(simData, 'V_T.T1');
        [~, T0, ~] = selectbyname(simData, 'V_T.T0');
        time_weeks = simData.time / 7;
        
        ratio = T1 ./ (T0 + 1e-10);
        plot(time_weeks, ratio, 'Color', colors(i,:), 'LineWidth', 2);
    catch
        fprintf('   Warning: T cell ratio data not available for patient %d\n', patient_idx);
    end
end

xlabel('Time (weeks)');
ylabel('Teff:Treg Ratio');
title('T Cell Balance');
legend(patient_labels, 'Location', 'best', 'FontSize', 8);
set(gca, 'YScale', 'log');
grid on; grid alpha 0.3;

% Plot 5: Drug concentration
subplot(2,3,5); hold on; box on;

for i = 1:length(selected_patients)
    patient_idx = selected_patients(i);
    simData = results{patient_idx};
    
    try
        [~, aPD1, ~] = selectbyname(simData, 'V_C.aPD1');
        time_weeks = simData.time / 7;
        
        plot(time_weeks, aPD1, 'Color', colors(i,:), 'LineWidth', 2);
    catch
        fprintf('   Warning: Drug data not available for patient %d\n', patient_idx);
    end
end

xlabel('Time (weeks)');
ylabel('Anti-PD1 Concentration (M)');
title('Drug Pharmacokinetics');
legend(patient_labels, 'Location', 'best', 'FontSize', 8);
set(gca, 'YScale', 'log');
grid on; grid alpha 0.3;

% Plot 6: Patient parameter comparison
subplot(2,3,6); hold on; box on;

% Show key parameters for selected patients
try
    param_names = params_in.names(1:min(5, length(params_in.names))); % First 5 parameters
    param_matrix = zeros(length(selected_patients), length(param_names));
    
    for i = 1:length(selected_patients)
        patient_idx = selected_patients(i);
        for j = 1:length(param_names)
            param_name = param_names{j};
            if isfield(params_in, param_name) && isfield(params_in.(param_name), 'LHS')
                param_matrix(i,j) = params_in.(param_name).LHS(patient_idx);
            end
        end
    end
    
    % Normalize parameters for visualization
    param_matrix_norm = (param_matrix - min(param_matrix)) ./ (max(param_matrix) - min(param_matrix));
    
    imagesc(param_matrix_norm);
    colormap(gca, 'viridis');
    colorbar;
    
    set(gca, 'XTick', 1:length(param_names), 'XTickLabel', param_names, 'XTickLabelRotation', 45);
    set(gca, 'YTick', 1:length(selected_patients), 'YTickLabel', arrayfun(@(x) sprintf('P%03d', x), selected_patients, 'UniformOutput', false));
    
    title('Parameter Values (Normalized)');
    xlabel('Parameters');
    ylabel('Patients');
catch
    text(0.5, 0.5, 'Parameter data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

%% Save Summary
fprintf('\n💾 Saving analysis summary...\n');
timestamp = datestr(now, 'yyyymmdd_HHMMSS');
summary_file = sprintf('PSA_diagnostic_summary_%s.mat', timestamp);

save(summary_file, 'selected_patients', 'patient_labels', 'percent_change', ...
     'responders', 'stable', 'progressors', 'all_fig_handles');

fprintf('Analysis complete! Generated %d diagnostic plots.\n', length(all_fig_handles));
fprintf('Summary saved to: %s\n', summary_file);

%% Display Analysis Summary
fprintf('\n📋 ANALYSIS SUMMARY\n');
fprintf('==================\n');
fprintf('Total plausible patients: %d\n', length(plausible_patients));
fprintf('Response distribution:\n');
fprintf('  - Responders (>30%% decrease): %d (%.1f%%)\n', length(responders), length(responders)/length(plausible_patients)*100);
fprintf('  - Stable disease (-30%% to +20%%): %d (%.1f%%)\n', length(stable), length(stable)/length(plausible_patients)*100);
fprintf('  - Progressors (>20%% increase): %d (%.1f%%)\n', length(progressors), length(progressors)/length(plausible_patients)*100);
fprintf('\nSelected patients for detailed analysis: %d\n', length(selected_patients));
fprintf('Diagnostic plots generated: %d figures\n', length(all_fig_handles));
fprintf('\nPlot files saved with timestamp: %s\n', timestamp);