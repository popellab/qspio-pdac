function fig = plot_patient_trajectory(results, patient_idx, model)
%PLOT_PATIENT_TRAJECTORY Simple trajectory plotting for individual patients
%
% Creates a clean, comprehensive plot of key simulation trajectories for
% a single patient from PSA results.
%
% Inputs:
%   results     - PSA results cell array
%   patient_idx - Index of patient to plot
%   model       - SimBiology model (optional, for checkpoint data)
%
% Output:
%   fig - Figure handle
%
% Example:
%   load('PSA_results_ssh_simple.mat');
%   fig = plot_patient_trajectory(results, 15, model);

% Handle different result structures
if patient_idx < 1 || patient_idx > length(results)
    error('Patient index %d out of range (1-%d)', patient_idx, length(results));
end

if iscell(results)
    simData = results{patient_idx};
elseif isstruct(results) && isfield(results, 'simData')
    % Handle structure array with simData field
    simData = results(patient_idx).simData;
else
    % Handle array of simulation data directly
    simData = results(patient_idx);
end

if isempty(simData)
    error('No data for patient %d', patient_idx);
end

% Create figure
fig = figure('Position', [100, 100, 1200, 800]);
sgtitle(sprintf('Patient %d Trajectory', patient_idx), 'FontSize', 16, 'FontWeight', 'bold');

time_weeks = simData.time / 7;

%% Tumor Growth
subplot(2,3,1); hold on; box on;
try
    [~, chemo_sens, ~] = selectbyname(simData, 'chemo_sens');
    [~, chemo_res, ~] = selectbyname(simData, 'chemo_res');
    semilogy(time_weeks, chemo_sens, 'r-', 'LineWidth', 2);
    semilogy(time_weeks, chemo_res, 'g-', 'LineWidth', 2);
    xlabel('Time (weeks)');
    ylabel('Cancer Cells');
    title('Cancer Cell Growth');
    legend('Clone 1', 'Clone 2', 'Location', 'best');
    grid on;
catch
    text(0.5, 0.5, 'Cancer cell data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

%% Tumor Volume
subplot(2,3,2); hold on; box on;
try
    [~, V_T, ~] = selectbyname(simData, 'V_T');
    
    % Plot volume
    yyaxis left
    semilogy(time_weeks, V_T, 'b-', 'LineWidth', 2);
    ylabel('Tumor Volume (L)');
    
    % Plot diameter
    yyaxis right
    D_T = 2 * (3/(4*pi)*V_T).^(1/3) * 10; % cm
    plot(time_weeks, D_T, 'r--', 'LineWidth', 2);
    ylabel('Diameter (cm)');
    
    xlabel('Time (weeks)');
    title('Tumor Size');
    grid on;
catch
    text(0.5, 0.5, 'Tumor volume data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

%% RECIST Response
subplot(2,3,3); hold on; box on;
try
    [~, V_T, ~] = selectbyname(simData, 'V_T');
    baseline = V_T(1);
    percent_change = ((V_T - baseline) / baseline) * 100;
    
    plot(time_weeks, percent_change, 'b-', 'LineWidth', 2);
    yline(20, 'r--', 'PD', 'LineWidth', 1.5);
    yline(-30, 'g--', 'PR', 'LineWidth', 1.5);
    yline(0, 'k:', 'Baseline', 'LineWidth', 1);
    
    xlabel('Time (weeks)');
    ylabel('Change from Baseline (%)');
    title('RECIST Response');
    ylim([-100, 200]);
    grid on;
catch
    text(0.5, 0.5, 'RECIST data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

%% T Cells in Tumor
subplot(2,3,4); hold on; box on;
try
    [~, T1, ~] = selectbyname(simData, 'V_T.T1');
    [~, T0, ~] = selectbyname(simData, 'V_T.T0');
    
    semilogy(time_weeks, T1, 'r-', 'LineWidth', 2);
    semilogy(time_weeks, T0, 'b-', 'LineWidth', 2);
    
    xlabel('Time (weeks)');
    ylabel('Cell Count');
    title('T Cells in Tumor');
    legend('T effector', 'T regulatory', 'Location', 'best');
    grid on;
catch
    text(0.5, 0.5, 'T cell data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

%% T Cell Ratio
subplot(2,3,5); hold on; box on;
try
    [~, T1, ~] = selectbyname(simData, 'V_T.T1');
    [~, T0, ~] = selectbyname(simData, 'V_T.T0');
    
    ratio = T1 ./ (T0 + 1e-10);
    semilogy(time_weeks, ratio, 'g-', 'LineWidth', 2);
    
    xlabel('Time (weeks)');
    ylabel('Teff:Treg Ratio');
    title('T Cell Balance');
    grid on;
catch
    text(0.5, 0.5, 'T cell ratio unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

%% Drug Concentration
subplot(2,3,6); hold on; box on;
try
    [~, aPD1, ~] = selectbyname(simData, 'V_C.aPD1');
    
    if any(aPD1 > 0)
        semilogy(time_weeks, aPD1, 'm-', 'LineWidth', 2);
        xlabel('Time (weeks)');
        ylabel('Concentration (M)');
        title('Anti-PD1 Drug');
        grid on;
    else
        text(0.5, 0.5, 'No drug administered', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
catch
    text(0.5, 0.5, 'Drug data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end

end
