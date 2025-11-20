%% PSA Patient Analysis - Individual Patient Trajectories and Response Patterns
%
% Analyzes individual patient trajectories and creates diagnostic plots
% for representative patients from different response categories.

%% Load PSA Results
% Default to using workspace results
if ~exist('results', 'var') || ~exist('metadata', 'var') || ~exist('filtered_results', 'var')
    fprintf('⚠️ PSA results not found in workspace.\n');
    fprintf('Run PSA_script_PDAC.m to load results first.\n');
    return;
end

%% Setup Model for Plotting
if ~exist('model', 'var')
    eval(psa_config.model_script);
    model = simulation_config(model, 'solver', 'sundials', 'time', 0:1:365);
end

%% Classify Patient Responses
plausible_patients = filtered_results.plausible_successful;

if isempty(plausible_patients)
    fprintf('No plausible patients found for analysis\n');
    return;
end

% Calculate tumor volume changes for response classification
final_volumes = zeros(length(plausible_patients), 1);
baseline_volumes = zeros(length(plausible_patients), 1);

for i = 1:length(plausible_patients)
    patient_idx = plausible_patients(i);
    simData = results(patient_idx).simData;
    
    [~, V_T, ~] = selectbyname(simData, 'V_T');
    baseline_volumes(i) = V_T(1);
    final_volumes(i) = V_T(end);
end

% Classify responses using RECIST criteria
percent_change = ((final_volumes - baseline_volumes) ./ baseline_volumes) * 100;
responders = plausible_patients(percent_change < -30);
stable = plausible_patients(percent_change >= -30 & percent_change < 20);
progressors = plausible_patients(percent_change >= 20);

%% Select Representative Patients
selected_patients = [];
patient_labels = {};

% Select one from each category if available
if ~isempty(responders)
    [~, best_idx] = min(percent_change(ismember(plausible_patients, responders)));
    selected_patients(end+1) = responders(best_idx);
    patient_labels{end+1} = sprintf('Best Responder (P%03d)', responders(best_idx));
end

if ~isempty(stable)
    stable_changes = percent_change(ismember(plausible_patients, stable));
    [~, mid_idx] = min(abs(stable_changes - median(stable_changes)));
    selected_patients(end+1) = stable(mid_idx);
    patient_labels{end+1} = sprintf('Stable Disease (P%03d)', stable(mid_idx));
end

if ~isempty(progressors)
    [~, worst_idx] = max(percent_change(ismember(plausible_patients, progressors)));
    selected_patients(end+1) = progressors(worst_idx);
    patient_labels{end+1} = sprintf('Fast Progressor (P%03d)', progressors(worst_idx));
end

%% Generate Individual Patient Plots
for i = 1:length(selected_patients)
    patient_idx = selected_patients(i);
    simData = results(patient_idx).simData;
    
    % Create diagnostic plots
    fig_handles = plot_qsp_comprehensive(simData, model, ...
        'patient_id', sprintf('P%03d', patient_idx), ...
        'plot_selection', {'tumor', 'immune'});
    
    % Add response annotation to first plot
    if ~isempty(fig_handles)
        figure(fig_handles(1));
        title(sprintf('%s - Final change: %.1f%%', patient_labels{i}, ...
            percent_change(plausible_patients == patient_idx)));
    end
end

%% Create Summary Comparison Plot
fig_summary = figure('Position', [50, 50, 1200, 800]);
sgtitle('Patient Response Comparison', 'FontSize', 14, 'FontWeight', 'bold');
colors = lines(length(selected_patients));

% Tumor volume trajectories
subplot(2,2,1); hold on;
for i = 1:length(selected_patients)
    patient_idx = selected_patients(i);
    simData = results(patient_idx).simData;
    [~, V_T, ~] = selectbyname(simData, 'V_T');
    plot(simData.time/7, V_T, 'Color', colors(i,:), 'LineWidth', 2);
end
xlabel('Time (weeks)'); ylabel('Tumor Volume (L)'); title('Tumor Trajectories');
legend(patient_labels, 'Location', 'best', 'FontSize', 8);
set(gca, 'YScale', 'log'); grid on;

% RECIST response
subplot(2,2,2); hold on;
for i = 1:length(selected_patients)
    patient_idx = selected_patients(i);
    simData = results(patient_idx).simData;
    [~, V_T, ~] = selectbyname(simData, 'V_T');
    baseline = V_T(1);
    pct_change = ((V_T - baseline) / baseline) * 100;
    plot(simData.time/7, pct_change, 'Color', colors(i,:), 'LineWidth', 2);
end
yline(20, 'r--', 'PD'); yline(-30, 'g--', 'PR'); yline(0, 'k:');
xlabel('Time (weeks)'); ylabel('Tumor Change (%)'); title('RECIST Response');
ylim([-100, 200]); grid on;

% T cell infiltration
subplot(2,2,3); hold on;
for i = 1:length(selected_patients)
    patient_idx = selected_patients(i);
    simData = results(patient_idx).simData;
    try
        [~, V_T, ~] = selectbyname(simData, 'V_T');
        [~, T1, ~] = selectbyname(simData, 'V_T.T1');
        T_density = T1 ./ V_T / 1e3;
        plot(simData.time/7, T_density, 'Color', colors(i,:), 'LineWidth', 2);
    catch
        % Skip if data unavailable
    end
end
xlabel('Time (weeks)'); ylabel('T Cell Density (cells/mm³)'); title('T Cell Infiltration');
grid on;

% Response distribution
subplot(2,2,4);
response_counts = [length(responders), length(stable), length(progressors)];
bar(response_counts);
set(gca, 'XTickLabel', {'Responders', 'Stable', 'Progressors'});
ylabel('Number of Patients'); title('Response Distribution');
grid on;

fprintf('\nAnalysis complete for %d plausible patients:\n', length(plausible_patients));
fprintf('  Responders: %d, Stable: %d, Progressors: %d\n', length(responders), length(stable), length(progressors));
fprintf('  Selected %d representative patients for detailed analysis\n', length(selected_patients));