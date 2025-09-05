%% Nivolumab Module Testing Script
%
% Comprehensive testing script for nivolumab checkpoint inhibition including:
% - Nivolumab dosing and pharmacokinetics
% - PD-1/PD-L1 checkpoint blockade effects
% - Comparison with and without nivolumab
% - Specialized nivolumab-focused plotting

clear; close all; sbioreset; startup;

% Add parameter management path
addpath(fullfile(pwd, 'core', 'parameter_management'));

%% Configuration
fprintf('=== Nivolumab Module Testing ===\n');

%% Setup Base Model
fprintf('\n=== Setting up base model ===\n');

% Setup base model
immune_oncology_model_PDAC;

% Verify checkpoint species were added
pd1_species = sbioselect(model, 'Name', 'aPD1', 'Type', 'species');
if ~isempty(pd1_species)
    fprintf('✅ PD-1 checkpoint species (aPD1) successfully found\n');
else
    error('❌ PD-1 checkpoint species not found in model');
end

%% Test 1: Treatment Comparison
fprintf('\n=== Test 1: Treatment Comparison ===\n');

% Test conditions - focus on nivolumab monotherapy
test_conditions = {
    {'Control (No Dosing)', {}}, ...
    {'Nivolumab Monotherapy', {'nivolumab'}}
};

% Simulation settings
sim_time = 0:1:365;  % 1 year
results = cell(length(test_conditions), 1);

for i = 1:length(test_conditions)
    condition_name = test_conditions{i}{1};
    drugs = test_conditions{i}{2};
    
    fprintf('Running: %s\n', condition_name);
    
    % Create model copy
    test_model = copyobj(model);
    
    % Setup dosing
    if ~isempty(drugs)
        dose_schedule = schedule_dosing(drugs);
    else
        dose_schedule = [];
    end
    
    % Configure simulation
    test_model = simulation_config(test_model, 'solver', 'sundials', 'time', sim_time, ...
                                   'abs_tolerance', 1e-6, 'rel_tolerance', 1e-9);
    
    % Run simulation
    try
        tic;
        results{i} = sbiosimulate(test_model, dose_schedule);
        fprintf('  ✅ Completed in %.2f seconds\n', toc);
    catch ME
        fprintf('  ❌ Failed: %s\n', ME.message);
        results{i} = [];
        continue;
    end
    
    % Quick check of nivolumab exposure
    if any(contains(drugs, 'nivolumab'))
        try
            [~, nivo_data, ~] = selectbyname(results{i}, 'V_C.aPD1');
            max_exposure = max(nivo_data);
            fprintf('  📊 Max nivolumab exposure: %.1e mole\n', max_exposure);
        catch
            fprintf('  ⚠️ Could not extract nivolumab exposure data\n');
        end
    end
end

%% Test 2: Nivolumab Dose Response
fprintf('\n=== Test 2: Nivolumab Dose Response ===\n');

% Test different nivolumab doses (mg/kg) - reasonable range around default
nivo_doses = [1, 3, 10, 20, 30];  % 1 to 30 mg/kg
dose_results = cell(length(nivo_doses), 1);

for i = 1:length(nivo_doses)
    dose = nivo_doses(i);
    fprintf('Testing nivolumab dose: %.1f mg/kg\n', dose);
    
    % Create dose schedule with custom dose
    dose_schedule = schedule_dosing({'nivolumab'}, 'nivolumab_dose', dose);
    
    % Configure and run
    test_model = copyobj(model);
    test_model = simulation_config(test_model, 'solver', 'sundials', 'time', sim_time, ...
                                   'abs_tolerance', 1e-6, 'rel_tolerance', 1e-9);
    
    try
        dose_results{i} = sbiosimulate(test_model, dose_schedule);
        
        % Check peak exposure
        [~, nivo_data, ~] = selectbyname(dose_results{i}, 'V_C.aPD1');
        max_exposure = max(nivo_data);
        fprintf('  ✅ Completed - Peak nivolumab exposure: %.1e mole\n', max_exposure);
    catch ME
        fprintf('  ❌ Failed: %s\n', ME.message);
        dose_results{i} = [];
    end
end

%% Test 3: Nivolumab Schedule Comparison
fprintf('\n=== Test 3: Nivolumab Schedule Comparison ===\n');

% Different scheduling patterns
nivo_schedules = {
    [0, 14, 8],    % Q2W: start day 0, q2w, 8 doses
    [0, 21, 6],    % Q3W: start day 0, q3w, 6 doses  
    [0, 28, 4],    % Default Q4W: start day 0, q4w, 4 doses
    [0, 42, 3]     % Q6W: start day 0, q6w, 3 doses
};
schedule_names = {'Q2W (Intensive)', 'Q3W (Standard)', 'Q4W (Default)', 'Q6W (Sparse)'};
schedule_results = cell(length(nivo_schedules), 1);

for i = 1:length(nivo_schedules)
    sched = nivo_schedules{i};
    name = schedule_names{i};
    fprintf('Testing %s schedule: Start=%d, Interval=%d, Count=%d\n', ...
            name, sched(1), sched(2), sched(3));
    
    % Create custom schedule
    dose_schedule = schedule_dosing({'nivolumab'}, 'nivolumab_schedule', sched);
    
    test_model = copyobj(model);
    test_model = simulation_config(test_model, 'solver', 'sundials', 'time', sim_time, ...
                                   'abs_tolerance', 1e-6, 'rel_tolerance', 1e-9);
    
    try
        schedule_results{i} = sbiosimulate(test_model, dose_schedule);
        fprintf('  ✅ %s completed\n', name);
    catch ME
        fprintf('  ❌ %s failed: %s\n', name, ME.message);
        schedule_results{i} = [];
    end
end

%% Generate Plots
fprintf('\n=== Generating Plots ===\n');

% Figure 1: Core Treatment Comparison
if all(~cellfun(@isempty, results))
    figure('Position', [100, 100, 1600, 1000]);
    
    % Subplot 1: Tumor volume over time
    subplot(3,2,1); hold on; box on;
    colors = lines(length(test_conditions));
    
    for i = 1:length(results)
        if ~isempty(results{i})
            try
                tumor_data_obj = select(results{i}, {'Name', 'C_total'});
                if ~isempty(tumor_data_obj)
                    time_data = tumor_data_obj.Time;
                    tumor_data = tumor_data_obj.Data;
                    plot(time_data, tumor_data, 'Color', colors(i,:), 'LineWidth', 2);
                else
                    continue;
                end
            catch
                fprintf('Warning: Could not extract tumor data for condition %d\n', i);
            end
        end
    end
    
    xlabel('Time (days)'); ylabel('Tumor Cells');
    title('Tumor Growth by Treatment');
    legend(cellfun(@(x) x{1}, test_conditions, 'UniformOutput', false), ...
           'Location', 'northeast', 'FontSize', 9);
    set(gca, 'YScale', 'log');
    grid on;
    
    % Subplot 2: Nivolumab pharmacokinetics
    if ~isempty(results{2}) % Nivolumab only condition
        subplot(3,2,2); hold on; box on;
        try
            [time_data, nivo_data, ~] = selectbyname(results{2}, 'V_C.aPD1');
            
            plot(time_data, nivo_data, 'b-', 'LineWidth', 2);
            
            % Add dose markers based on default schedule
            dose_times = [0, 28, 56, 84, 112];  % Based on Q4W schedule
            for dt = dose_times
                if dt <= max(time_data)
                    xline(dt, 'k--', 'Alpha', 0.3, 'LineWidth', 1);
                end
            end
            
            xlabel('Time (days)'); ylabel('Nivolumab Concentration (mole)');
            title('Nivolumab Pharmacokinetics');
            legend('aPD1 (Nivolumab)', 'Location', 'northeast');
            grid on;
        catch
            text(0.5, 0.5, 'Nivolumab PK data unavailable', 'Units', 'normalized', ...
                 'HorizontalAlignment', 'center');
        end
    end
    
    % Subplot 3: Checkpoint blockade effects
    subplot(3,2,3); hold on; box on;
    if ~isempty(results{2})
        try
            % Look for checkpoint complex species using proper select syntax
            pd1_pdl1_ctrl = select(results{1}, {'Name', 'PD1_PDL1', 'Type', 'species', 'Compartment','syn_CD8_C1'});
            pd1_pdl1_nivo = select(results{2}, {'Name', 'PD1_PDL1', 'Type', 'species', 'Compartment', 'syn_CD8_C1'});
            pd1_apd1_nivo = select(results{2}, {'Name', 'PD1_aPD1', 'Type', 'species', 'Compartment', 'syn_CD8_C1'});
            
            if ~isempty(pd1_pdl1_ctrl) && ~isempty(pd1_pdl1_nivo)
                plot(pd1_pdl1_ctrl.Time, pd1_pdl1_ctrl.Data, 'k--', 'LineWidth', 2);
                plot(pd1_pdl1_nivo.Time, pd1_pdl1_nivo.Data, 'r-', 'LineWidth', 2);
                legend_entries = {'PD1-PDL1 (Control)', 'PD1-PDL1 (Nivolumab)'};
                
                if ~isempty(pd1_apd1_nivo)
                    plot(pd1_apd1_nivo.Time, pd1_apd1_nivo.Data, 'b-', 'LineWidth', 2);
                    legend_entries{end+1} = 'PD1-aPD1 (Drug-Target)';
                end
                
                xlabel('Time (days)'); ylabel('Complex Concentration');
                title('Checkpoint Complex Formation');
                legend(legend_entries, 'Location', 'northeast');
                set(gca, 'YScale', 'log');
                grid on;
            else
                % Fallback to Hill functions
                h_pd1_ctrl = select(results{1}, {'Name', 'H_PD1_C1', 'Type', 'parameter'});
                h_pd1_nivo = select(results{2}, {'Name', 'H_PD1_C1', 'Type', 'parameter'});
                
                if ~isempty(h_pd1_ctrl) && ~isempty(h_pd1_nivo)
                    plot(h_pd1_ctrl.Time, h_pd1_ctrl.Data, 'k--', 'LineWidth', 2);
                    plot(h_pd1_nivo.Time, h_pd1_nivo.Data, 'r-', 'LineWidth', 2);
                    
                    xlabel('Time (days)'); ylabel('Hill Function Value (0-1)');
                    title('PD-1 Checkpoint Relief');
                    legend('Control', 'Nivolumab', 'Location', 'southeast');
                    ylim([0, 1]);
                    grid on;
                else
                    text(0.5, 0.5, 'Checkpoint data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
                end
            end
        catch
            text(0.5, 0.5, 'Checkpoint blockade data unavailable', 'Units', 'normalized', ...
                 'HorizontalAlignment', 'center');
        end
    end
    
    % Subplot 4: CD8+ T Cell Response (nivolumab should enhance these)
    subplot(3,2,4); hold on; box on;
    
    % T cell species using proper select syntax
    cd8_tumor_ctrl = select(results{1}, {'Name', 'CD8', 'Type', 'species', 'Compartment', 'V_T'});
    cd8_tumor_nivo = select(results{2}, {'Name', 'CD8', 'Type', 'species', 'Compartment', 'V_T'});
    at_ln_ctrl = select(results{1}, {'Name', 'aCD8', 'Type', 'species', 'Compartment', 'V_LN'});
    at_ln_nivo = select(results{2}, {'Name', 'aCD8', 'Type', 'species', 'Compartment', 'V_LN'});
    
    legend_entries = {};
    
    if ~isempty(cd8_tumor_ctrl) && ~isempty(cd8_tumor_nivo)
        plot(cd8_tumor_ctrl.Time, cd8_tumor_ctrl.Data, '--', 'Color', [0.8, 0.2, 0.2], 'LineWidth', 2);
        plot(cd8_tumor_nivo.Time, cd8_tumor_nivo.Data, '-', 'Color', [0.8, 0.2, 0.2], 'LineWidth', 2);
        legend_entries = [legend_entries, {'CD8+ Tumor (Control)', 'CD8+ Tumor (Nivolumab)'}];
    end
    
    if ~isempty(at_ln_ctrl) && ~isempty(at_ln_nivo)
        plot(at_ln_ctrl.Time, at_ln_ctrl.Data, '--', 'Color', [0.2, 0.7, 0.2], 'LineWidth', 2);
        plot(at_ln_nivo.Time, at_ln_nivo.Data, '-', 'Color', [0.2, 0.7, 0.2], 'LineWidth', 2);
        legend_entries = [legend_entries, {'Activated T LN (Control)', 'Activated T LN (Nivolumab)'}];
    end
    
    if ~isempty(legend_entries)
        xlabel('Time (days)'); ylabel('Cell Count');
        title('CD8+ T Cells (Nivolumab Enhancement)');
        legend(legend_entries, 'Location', 'northwest', 'FontSize', 8);
        set(gca, 'YScale', 'log');
        grid on;
    else
        text(0.5, 0.5, 'T cell data unavailable', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center');
    end
    
    % Subplot 5: Treg Population (nivolumab should reduce suppression)
    subplot(3,2,5); hold on; box on;
    
    treg_ctrl = select(results{1}, {'Name', 'Treg', 'Type', 'species', 'Compartment', 'V_T'});
    treg_nivo = select(results{2}, {'Name', 'Treg', 'Type', 'species', 'Compartment', 'V_T'});
    
    if ~isempty(treg_ctrl) && ~isempty(treg_nivo)
        plot(treg_ctrl.Time, treg_ctrl.Data, 'k--', 'LineWidth', 1);
        plot(treg_nivo.Time, treg_nivo.Data, 'r-', 'LineWidth', 2);
        
        xlabel('Time (days)'); ylabel('Cell Count');
        title('Regulatory T Cells');
        legend('Control', 'Nivolumab', 'Location', 'northwest', 'FontSize', 8);
        set(gca, 'YScale', 'log');
        grid on;
    else
        text(0.5, 0.5, 'Treg data unavailable', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center');
    end
    
    % Subplot 6: Cytokines (IFNg should increase with checkpoint blockade)
    subplot(3,2,6); hold on; box on;
    
    % Try different possible cytokine species with proper select syntax
    cytokines_info = {
        {'IFNg', 'V_T'}, {'IL2', 'V_T'}, {'IL2', 'V_LN'}, {'IL12', 'V_T'}
    };
    cytokine_colors = [0.8, 0.2, 0.8; 0.2, 0.6, 0.8; 0.8, 0.6, 0.2; 0.2, 0.8, 0.4];
    
    legend_entries = {};
    color_idx = 1;
    
    for cyt_info = cytokines_info
        species_name = cyt_info{1}{1};
        compartment = cyt_info{1}{2};
        
        try
            % Get data for both conditions
            ctrl_data = select(results{1}, {'Name', species_name, 'Type', 'species', 'Compartment', compartment});
            nivo_data = select(results{2}, {'Name', species_name, 'Type', 'species', 'Compartment', compartment});
            
            if ~isempty(ctrl_data) && ~isempty(nivo_data)
                plot(ctrl_data.Time, ctrl_data.Data, '--', 'Color', cytokine_colors(color_idx,:), 'LineWidth', 2);
                plot(nivo_data.Time, nivo_data.Data, '-', 'Color', cytokine_colors(color_idx,:), 'LineWidth', 2);
                legend_entries = [legend_entries, {[compartment '.' species_name ' (Control)'], [compartment '.' species_name ' (Nivolumab)']}];
            end
            color_idx = color_idx + 1;
        catch
            % Skip species that don't exist
        end
    end
    
    if ~isempty(legend_entries)
        xlabel('Time (days)'); ylabel('Concentration');
        title('Pro-inflammatory Cytokines');
        legend(legend_entries, 'Location', 'northwest', 'FontSize', 7);
        set(gca, 'YScale', 'log');
        grid on;
    else
        text(0.5, 0.5, 'Cytokine data unavailable', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center');
    end
    
    sgtitle('Nivolumab Module Testing Results', 'FontSize', 16, 'FontWeight', 'bold');
    
    
    % Figure 3: Simplified Mechanistic Analysis (Key Parameters Only)
    if ~isempty(results{2})  % If nivolumab results available
        figure('Position', [100, 600, 1400, 800]);
        
        % Subplot 1: Drug Concentration (Central Compartment)
        subplot(2,3,1); hold on; box on;
        try
            nivo_central_data = select(results{2}, {'Name', 'aPD1', 'Type', 'species', 'Compartment', 'V_C'});
            if ~isempty(nivo_central_data)
                time_data = nivo_central_data.Time;
                nivo_central = nivo_central_data.Data;
                plot(time_data, nivo_central, 'b-', 'LineWidth', 2);
            else
                error('Nivolumab central data not found');
            end
            
            % Add dose markers
            dose_times = [0, 28, 56, 84, 112];
            for dt = dose_times
                if dt <= max(time_data)
                    xline(dt, 'k--', 'Alpha', 0.3, 'LineWidth', 1);
                end
            end
            
            xlabel('Time (days)'); ylabel('Nivolumab Concentration');
            title('Central Drug Exposure');
            set(gca, 'YScale', 'log');
            grid on;
        catch
            text(0.5, 0.5, 'Drug concentration data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
        end
        
        % Subplot 2: PD-1 Hill Function (Key Efficacy Marker)
        subplot(2,3,2); hold on; box on;
        try
            h_pd1_ctrl_data = select(results{1}, {'Name', 'H_PD1_C1'});
            h_pd1_nivo_data = select(results{2}, {'Name', 'H_PD1_C1'});
            
            if ~isempty(h_pd1_ctrl_data) && ~isempty(h_pd1_nivo_data)
                time_data_ctrl = h_pd1_ctrl_data.Time;
                h_pd1_ctrl = h_pd1_ctrl_data.Data;
                time_data_nivo = h_pd1_nivo_data.Time;
                h_pd1_nivo = h_pd1_nivo_data.Data;
                
                plot(time_data_ctrl, h_pd1_ctrl, 'k--', 'LineWidth', 2);
                plot(time_data_nivo, h_pd1_nivo, 'r-', 'LineWidth', 2);
            else
                error('Hill function data not found');
            end
            
            xlabel('Time (days)'); ylabel('Hill Function (0-1)');
            title('PD-1 Checkpoint Relief');
            legend('Control', 'Nivolumab', 'Location', 'southeast');
            ylim([0, 1]);
            grid on;
        catch
            text(0.5, 0.5, 'PD-1 Hill function unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
        end
        
        % Subplot 3: Tumor Response Comparison
        subplot(2,3,3); hold on; box on;
        try
            tumor_ctrl_data = select(results{1}, 'Name', 'C_total');
            tumor_nivo_data = select(results{2}, 'Name', 'C_total');
            
            if ~isempty(tumor_ctrl_data) && ~isempty(tumor_nivo_data)
                time_data_ctrl = tumor_ctrl_data.Time;
                tumor_ctrl = tumor_ctrl_data.Data;
                time_data_nivo = tumor_nivo_data.Time;
                tumor_nivo = tumor_nivo_data.Data;
                
                plot(time_data_ctrl, tumor_ctrl, 'k-', 'LineWidth', 2);
                plot(time_data_nivo, tumor_nivo, 'r-', 'LineWidth', 2);
            else
                error('Tumor data not found');
            end
            
            xlabel('Time (days)'); ylabel('Tumor Cells');
            title('Tumor Response');
            legend('Control', 'Nivolumab', 'Location', 'northeast');
            set(gca, 'YScale', 'log');
            grid on;
        catch
            text(0.5, 0.5, 'Tumor data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
        end
        
        % Subplot 4: T Cell Killing Rate
        subplot(2,3,4); hold on; box on;
        try
            kill_rate_ctrl_data = select(results{1}, {'Name', 'R_Tcell'});
            kill_rate_nivo_data = select(results{2}, {'Name', 'R_Tcell'});
            
            if ~isempty(kill_rate_ctrl_data) && ~isempty(kill_rate_nivo_data)
                time_data_ctrl = kill_rate_ctrl_data.Time;
                kill_rate_ctrl = kill_rate_ctrl_data.Data;
                time_data_nivo = kill_rate_nivo_data.Time;
                kill_rate_nivo = kill_rate_nivo_data.Data;
                
                plot(time_data_ctrl, kill_rate_ctrl, 'k-', 'LineWidth', 2);
                plot(time_data_nivo, kill_rate_nivo, 'r-', 'LineWidth', 2);
            else
                error('Killing rate data not found');
            end
            
            xlabel('Time (days)'); ylabel('Killing Rate (cells/day)');
            title('T Cell Killing Effectiveness');
            legend('Control', 'Nivolumab', 'Location', 'northeast');
            set(gca, 'YScale', 'log');
            grid on;
        catch
            text(0.5, 0.5, 'Killing rate data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
        end
        
        % Subplot 5: Available T Cells in Tumor
        subplot(2,3,5); hold on; box on;
        try
            % Try to find any T cell populations that exist
            tcell_found = false;
            possible_tcells = {'V_T.CD8', 'V_T.T'};
            
            for species = possible_tcells
                try
                    species_parts = split(species{1}, '.');
                    if length(species_parts) == 2
                        compartment = species_parts{1};
                        species_name = species_parts{2};
                    else
                        species_name = species_parts{1};
                        compartment = 'V_T';  % Default to tumor
                    end
                    
                    tcell_ctrl_data = select(results{1}, {'Name', species_name, 'Type', 'species', 'Compartment', compartment});
                    tcell_nivo_data = select(results{2}, {'Name', species_name, 'Type', 'species', 'Compartment', compartment});
                    
                    if ~isempty(tcell_ctrl_data) && ~isempty(tcell_nivo_data)
                        time_data_ctrl = tcell_ctrl_data.Time;
                        tcell_ctrl = tcell_ctrl_data.Data;
                        time_data_nivo = tcell_nivo_data.Time;
                        tcell_nivo = tcell_nivo_data.Data;
                        
                        plot(time_data_ctrl, tcell_ctrl, 'k-', 'LineWidth', 2);
                        plot(time_data_nivo, tcell_nivo, 'r-', 'LineWidth', 2);
                        
                        xlabel('Time (days)'); ylabel('Cell Count');
                        title(['Available ', species{1}]);
                        legend('Control', 'Nivolumab', 'Location', 'northeast');
                        set(gca, 'YScale', 'log');
                        grid on;
                        tcell_found = true;
                        break;
                    else
                        continue;
                    end
                catch
                end
            end
            
            if ~tcell_found
                text(0.5, 0.5, 'T cell data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
            end
        catch
            text(0.5, 0.5, 'T cell data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
        end
        
        % Subplot 6: Growth Inhibition Summary
        subplot(2,3,6); hold on; box on;
        try
            tumor_ctrl_data = select(results{1}, 'Name', 'C_total');
            tumor_nivo_data = select(results{2}, 'Name', 'C_total');
            
            if ~isempty(tumor_ctrl_data) && ~isempty(tumor_nivo_data)
                time_data_ctrl = tumor_ctrl_data.Time;
                tumor_ctrl = tumor_ctrl_data.Data;
                time_data_nivo = tumor_nivo_data.Time;
                tumor_nivo = tumor_nivo_data.Data;
            else
                error('Tumor data not found');
            end
            
            % Calculate tumor growth inhibition percentage
            growth_inhibition = ((tumor_ctrl - tumor_nivo) ./ tumor_ctrl) * 100;
            growth_inhibition = max(growth_inhibition, 0); % Don't show negative inhibition
            
            plot(time_data_nivo, growth_inhibition, 'b-', 'LineWidth', 2);
            
            xlabel('Time (days)'); ylabel('Growth Inhibition (%)');
            title('Nivolumab Efficacy');
            ylim([0, 100]);
            grid on;
        catch
            text(0.5, 0.5, 'Growth inhibition data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
        end
        
        sgtitle('Nivolumab Mechanistic Analysis: Key Parameters', 'FontSize', 14, 'FontWeight', 'bold');
    end
else
    fprintf('⚠️ Skipping plots - insufficient results data\n');
end

%% Summary Analysis (fixed + hardened, no local function defs)
% helper (anonymous) so it’s legal inside a script section
safe_ratio = @(a,b) a ./ max(b, eps);

fprintf('\n=== Summary Analysis ===\n');
if any(~cellfun(@isempty, results))
    fprintf('\n📊 Treatment Effect Summary:\n');
    for i = 1:length(results)
        if isempty(results{i}), continue; end
        condition_name = test_conditions{i}{1};
        try
            tumor = select(results{i}, {'Name','C_total'});
            if isempty(tumor), continue; end
            initial_tumor = tumor.Data(1);
            final_tumor   = tumor.Data(end);
            best_response = ((min(tumor.Data)/initial_tumor)-1)*100;
            fprintf('  %s:\n', condition_name);
            fprintf('    Final tumor: %.2e cells (%.1f%% vs initial)\n', final_tumor, (final_tumor/initial_tumor-1)*100);
            fprintf('    Best response: %.1f%%\n', best_response);

            if contains(condition_name,'Nivolumab')
                nivoC  = select(results{i}, {'Name','aPD1','Type','species','Compartment','V_C'});
                cd8T   = select(results{i}, {'Name','CD8','Type','species','Compartment','V_T'});
                if ~isempty(nivoC), fprintf('    Max nivolumab exposure: %.1e mole\n', max(nivoC.Data)); end
                if ~isempty(cd8T),  fprintf('    Final CD8+ cells: %.1e cells\n', cd8T.Data(end)); end
            end
        catch
            fprintf('  %s: Analysis failed\n', condition_name);
        end
    end

    fprintf('\n📋 Comprehensive Metrics Comparison:\n');
    fprintf('%-35s %15s %15s %15s\n', 'Metric', 'Control', 'Nivolumab', 'Fold Change');
    fprintf('%s\n', repmat('-',1,80));

    if numel(results)>=2 && ~isempty(results{1}) && ~isempty(results{2})
        try
            %% Tumor metrics
            ctrlTum = select(results{1}, {'Name','C_total'});
            nivoTum = select(results{2}, {'Name','C_total'});
            if ~isempty(ctrlTum) && ~isempty(nivoTum)
                ctrl_final = ctrlTum.Data(end);  nivo_final = nivoTum.Data(end);
                ctrl_nadir = min(ctrlTum.Data);  nivo_nadir = min(nivoTum.Data);
                fprintf('%-35s %15.2e %15.2e %15.2f\n','Final Tumor Burden (cells)', ctrl_final, nivo_final, safe_ratio(nivo_final, ctrl_final));
                fprintf('%-35s %15.2e %15.2e %15.2f\n','Nadir Tumor Burden (cells)', ctrl_nadir, nivo_nadir, safe_ratio(nivo_nadir, ctrl_nadir));
            end

            %% CD8 (tumor)
            ctrlCD8T = select(results{1}, {'Name','CD8','Type','species','Compartment','V_T'});
            nivoCD8T = select(results{2}, {'Name','CD8','Type','species','Compartment','V_T'});
            if ~isempty(ctrlCD8T) && ~isempty(nivoCD8T)
                fprintf('%-35s %15.2e %15.2e %15.2f\n','Final CD8+ T cells (V_T)', ctrlCD8T.Data(end), nivoCD8T.Data(end), safe_ratio(nivoCD8T.Data(end), ctrlCD8T.Data(end)));
                fprintf('%-35s %15.2e %15.2e %15.2f\n','Peak CD8+ T cells (V_T)',  max(ctrlCD8T.Data), max(nivoCD8T.Data), safe_ratio(max(nivoCD8T.Data), max(ctrlCD8T.Data)));
            end

            %% Activated CD8 (LN)
            ctrlActLN = select(results{1}, {'Name','aCD8','Type','species','Compartment','V_LN'});
            nivoActLN = select(results{2}, {'Name','aCD8','Type','species','Compartment','V_LN'});
            if ~isempty(ctrlActLN) && ~isempty(nivoActLN)
                fprintf('%-35s %15.2e %15.2e %15.2f\n','Peak Activated CD8+ (V_LN)', max(ctrlActLN.Data), max(nivoActLN.Data), safe_ratio(max(nivoActLN.Data), max(ctrlActLN.Data)));
            end

            %% Tregs (tumor)
            ctrlTregT = select(results{1}, {'Name','Treg','Type','species','Compartment','V_T'});
            nivoTregT = select(results{2}, {'Name','Treg','Type','species','Compartment','V_T'});
            if ~isempty(ctrlTregT) && ~isempty(nivoTregT)
                fprintf('%-35s %15.2e %15.2e %15.2f\n','Final Treg cells (V_T)', ctrlTregT.Data(end), nivoTregT.Data(end), safe_ratio(nivoTregT.Data(end), ctrlTregT.Data(end)));
            end

            %% Drug exposure (central)
            nivoC = select(results{2}, {'Name','aPD1','Type','species','Compartment','V_C'});
            if ~isempty(nivoC)
                fprintf('%-35s %15s %15.2e %15s\n','Nivolumab C_max (V_C)','-',max(nivoC.Data),'-');
                fprintf('%-35s %15s %15.2e %15s\n','Nivolumab AUC (V_C)','-',trapz(nivoC.Time, nivoC.Data),'-');
            end

            %% Checkpoint complexes
            ctrlPD1L = select(results{1}, {'Name','PD1_PDL1','Type','species','Compartment','syn_CD8_C1'});
            nivoPD1L = select(results{2}, {'Name','PD1_PDL1','Type','species','Compartment','syn_CD8_C1'});
            if ~isempty(ctrlPD1L) && ~isempty(nivoPD1L)
                fprintf('%-35s %15.2e %15.2e %15.2f\n','Avg PD1-PDL1 Complex', mean(ctrlPD1L.Data), mean(nivoPD1L.Data), safe_ratio(mean(nivoPD1L.Data), mean(ctrlPD1L.Data)));
            end
            nivoPD1D = select(results{2}, {'Name','PD1_aPD1','Type','species','Compartment','syn_CD8_C1'});
            if ~isempty(nivoPD1D)
                fprintf('%-35s %15s %15.2e %15s\n','Peak PD1-aPD1 Complex','-',max(nivoPD1D.Data),'-');
            end

            %% Cytokine peaks (tumor only)
            for nm = {'IFNg','IL2','IL12'}
                name = nm{1};
                ctrlC = select(results{1}, {'Name',name,'Type','species','Compartment','V_T'});
                nivoCk= select(results{2}, {'Name',name,'Type','species','Compartment','V_T'});
                if ~isempty(ctrlC) && ~isempty(nivoCk)
                    fprintf('%-35s %15.2e %15.2e %15.2f\n',sprintf('Peak %s (V_T)',name), max(ctrlC.Data), max(nivoCk.Data), safe_ratio(max(nivoCk.Data), max(ctrlC.Data)));
                end
            end

            %% PD-1 relief gate (computed as 1 - H_PD1_C1; higher = more activity)
            ctrlH = select(results{1}, {'Name','H_PD1_C1'});   % inhibition gate in [0,1]
            nivoH = select(results{2}, {'Name','H_PD1_C1'});
            if ~isempty(ctrlH) && ~isempty(nivoH) && ~isempty(ctrlCD8T) && ~isempty(nivoCD8T)
                Hrel_ctrl = 1 - ctrlH.Data;
                Hrel_nivo = 1 - nivoH.Data;
                wCtrl = ctrlCD8T.Data + eps;  
                wNivo = nivoCD8T.Data + eps;

                avgRel_ctrl = trapz(ctrlH.Time, Hrel_ctrl.*wCtrl) / trapz(ctrlH.Time, wCtrl);
                avgRel_nivo = trapz(nivoH.Time, Hrel_nivo.*wNivo) / trapz(nivoH.Time, wNivo);
                fprintf('%-35s %15.3f %15.3f %15.2f\n','Teff-wtd Avg (1−H_{PD1})', avgRel_ctrl, avgRel_nivo, safe_ratio(avgRel_nivo, avgRel_ctrl));

                % optional: unweighted AUCs for reference
                fprintf('%-35s %15.2e %15.2e %15.2f\n','AUC (1−H_{PD1}) (unweighted)', ...
                    trapz(ctrlH.Time, Hrel_ctrl), trapz(nivoH.Time, Hrel_nivo), ...
                    safe_ratio(trapz(nivoH.Time,Hrel_nivo), trapz(ctrlH.Time,Hrel_ctrl)));
            end

            %% ===== TARGET ENGAGEMENT & GATING =====
            fprintf('\n%s TARGET ENGAGEMENT & GATING %s\n',repmat('=',1,20), repmat('=',1,20));
            for comp = {'syn_CD8_C1','V_T','V_LN'} % try synapse, tumor, LN
                PD1D = select(results{2}, {'Name','PD1_aPD1','Type','species','Compartment',comp{1}});
                PD1F = select(results{2}, {'Name','PD1','Type','species','Compartment',comp{1}});
                PD1L = select(results{2}, {'Name','PD1_PDL1','Type','species','Compartment',comp{1}});
                if isempty(PD1D) || isempty(PD1F) || isempty(PD1L), continue; end
                total = PD1D.Data + PD1F.Data + PD1L.Data;
                occ   = PD1D.Data ./ (total + eps);
                dt    = mean(diff(PD1D.Time));
                T80   = sum(occ >= 0.80)*dt;
                occA  = trapz(PD1D.Time, occ);
                occMin= min(occ(occ>0));   occMax = max(occ);
                fprintf('%-35s %15s %15.1f %15s\n',sprintf('T_AT,80 days (%s)',comp{1}),'-',T80,'-');
                fprintf('%-35s %15s %15.1f %15s\n',sprintf('Max Occupancy %% (%s)',comp{1}),'-',occMax*100,'-');
                fprintf('%-35s %15s %15.1f %15s\n',sprintf('Min Occupancy %% (%s)',comp{1}),'-',occMin*100,'-');
                fprintf('%-35s %15s %15.2e %15s\n',sprintf('AUC Occupancy (%s)',comp{1}),'-',occA,'-');
                break % report first successful compartment
            end

            %% PD-L1 adaptive resistance (tumor)
            ctrlPDL1 = select(results{1}, {'Name','PDL1','Type','species','Compartment','syn_CD8_C1'});
            nivoPDL1 = select(results{2}, {'Name','PDL1','Type','species','Compartment','syn_CD8_C1'});
            if ~isempty(ctrlPDL1) && ~isempty(nivoPDL1)
                r_ctrl = ctrlPDL1.Data/max(ctrlPDL1.Data(1),eps);
                r_nivo = nivoPDL1.Data/max(nivoPDL1.Data(1),eps);
                fprintf('%-35s %15.2f %15.2f %15.2f\n','PD-L1 max/baseline ratio', max(r_ctrl), max(r_nivo), safe_ratio(max(r_nivo), max(r_ctrl)));
                fprintf('%-35s %15.2e %15.2e %15.2f\n','AUC PD-L1 (resistance)', trapz(ctrlPDL1.Time, ctrlPDL1.Data), trapz(nivoPDL1.Time, nivoPDL1.Data), safe_ratio(trapz(nivoPDL1.Time,nivoPDL1.Data), trapz(ctrlPDL1.Time,ctrlPDL1.Data)));
            end

            %% ===== EFFECTOR PRESSURE vs BURDEN =====
            fprintf('\n%s EFFECTOR PRESSURE vs BURDEN %s\n', repmat('=',1,15), repmat('=',1,15));
            if ~isempty(ctrlCD8T) && ~isempty(nivoCD8T) && ~isempty(ctrlTum) && ~isempty(nivoTum)
                epsTum = 1;
                % E:T at baseline / nadir (>=d7) / final
                base_ctrl = ctrlCD8T.Data(1)/(ctrlTum.Data(1)+epsTum);
                base_nivo = nivoCD8T.Data(1)/(nivoTum.Data(1)+epsTum);
                idx7c = find(ctrlTum.Time>=7,1,'first'); if isempty(idx7c), idx7c=1; end
                idx7n = find(nivoTum.Time>=7,1,'first'); if isempty(idx7n), idx7n=1; end
                [~,iNc] = min(ctrlTum.Data(idx7c:end)); iNc = iNc+idx7c-1;
                [~,iNn] = min(nivoTum.Data(idx7n:end)); iNn = iNn+idx7n-1;
                ETc_n = ctrlCD8T.Data(iNc)/(ctrlTum.Data(iNc)+epsTum);
                ETn_n = nivoCD8T.Data(iNn)/(nivoTum.Data(iNn)+epsTum);
                ETc_f = ctrlCD8T.Data(end)/(ctrlTum.Data(end)+epsTum);
                ETn_f = nivoCD8T.Data(end)/(nivoTum.Data(end)+epsTum);
                fprintf('%-35s %15.3e %15.3e %15.2f\n','E:T Ratio (baseline)', base_ctrl, base_nivo, safe_ratio(base_nivo, base_ctrl));
                fprintf('%-35s %15.3e %15.3e %15.2f\n','E:T Ratio (at nadir, ≥d7)', ETc_n, ETn_n, safe_ratio(ETn_n, ETc_n));
                fprintf('%-35s %15.3e %15.3e %15.2f\n','E:T Ratio (final)', ETc_f, ETn_f, safe_ratio(ETn_f, ETc_f));

                % Ψ uses RELIEF gate: Ψ(t) ∝ Teff_T * (1 - H_PD1_C1) * H_other
                ctrlH = select(results{1}, {'Name','H_PD1_C1'}); 
                nivoH = select(results{2}, {'Name','H_PD1_C1'});
                if ~isempty(ctrlH) && ~isempty(nivoH)
                    ctrlRel = 1 - ctrlH.Data;
                    nivoRel = 1 - nivoH.Data;

                    ctrl_pressure = ctrlCD8T.Data .* ctrlRel;
                    nivo_pressure = nivoCD8T.Data .* nivoRel;

                    fprintf('%-35s %15.2e %15.2e %15.2f\n','AUC Cytotoxic Pressure (Ψ)', ...
                        trapz(ctrlCD8T.Time, ctrl_pressure), trapz(nivoCD8T.Time, nivo_pressure), ...
                        safe_ratio(trapz(nivoCD8T.Time,nivo_pressure), trapz(ctrlCD8T.Time,ctrl_pressure)));
                    fprintf('%-35s %15.2e %15.2e %15.2f\n','Peak Cytotoxic Pressure (Ψ)', ...
                        max(ctrl_pressure), max(nivo_pressure), safe_ratio(max(nivo_pressure), max(ctrl_pressure)));

                    % --- inline trough detection (no local function calls) ---
                    if ~isempty(nivoC)
                        y = nivoC.Data(:); t = nivoC.Time(:);
                        if numel(y) >= 5
                            pk = find(y(2:end-1) > y(1:end-2) & y(2:end-1) >= y(3:end)) + 1;
                            tr_idx = [];
                            for k = 1:numel(pk)-1
                                [~,midx] = min(y(pk(k):pk(k+1)));
                                tr_idx(end+1) = pk(k)+midx-1; %#ok<AGROW>
                            end
                            if ~isempty(tr_idx)
                                fprintf('%-35s %15.2e %15.2e %15.2f\n','Avg Trough Pressure (Ψ)', ...
                                    mean(ctrl_pressure(tr_idx)), mean(nivo_pressure(tr_idx)), ...
                                    safe_ratio(mean(nivo_pressure(tr_idx)), mean(ctrl_pressure(tr_idx))));
                            end
                        end
                    end
                end
            end

            %% ===== TUMOR RESPONSE SUMMARIES =====
            fprintf('\n%s TUMOR RESPONSE SUMMARIES %s\n', repmat('=',1,18), repmat('=',1,18));
            if ~isempty(ctrlTum) && ~isempty(nivoTum)
                i30 = find(ctrlTum.Time>=30,1,'first');
                if ~isempty(i30)
                    tgi30 = (1 - nivoTum.Data(i30)/ctrlTum.Data(i30))*100;
                    fprintf('%-35s %15s %15.1f%% %15s\n','TGI at Day 30','-',tgi30,'-');
                end
                % Nadir day (≥7 d)
                [~,iNc] = min(ctrlTum.Data(idx7c:end)); iNc = iNc+idx7c-1;
                [~,iNn] = min(nivoTum.Data(idx7n:end)); iNn = iNn+idx7n-1;
                fprintf('%-35s %15.1f %15.1f %15.2f\n','Nadir Day (≥7d rule)', ctrlTum.Time(iNc), nivoTum.Time(iNn), safe_ratio(nivoTum.Time(iNn), ctrlTum.Time(iNc)));

                % BOR + RECIST-like call (inline, no helper)
                rC = min(ctrlTum.Data)/ctrlTum.Data(1);
                rN = min(nivoTum.Data)/nivoTum.Data(1);
                ctrl_recist = 'PD'; if rC < 1.2, ctrl_recist = 'SD'; end; if rC < 0.7, ctrl_recist = 'PR'; end; if rC < 0.01, ctrl_recist = 'CR'; end
                nivo_recist = 'PD'; if rN < 1.2, nivo_recist = 'SD'; end; if rN < 0.7, nivo_recist = 'PR'; end; if rN < 0.01, nivo_recist = 'CR'; end
                fprintf('%-35s %15.3f %15.3f %15.2f\n','Best Response Ratio', rC, rN, safe_ratio(rN, rC));
                fprintf('%-35s %15s %15s %15s\n','RECIST-like Category', ctrl_recist, nivo_recist, '-');
            end

            %% ===== PK BEYOND CENTRAL =====
            fprintf('\n%s PK BEYOND CENTRAL %s\n', repmat('=',1,22), repmat('=',1,22));
            nivoT = select(results{2}, {'Name','aPD1','Type','species','Compartment','V_T'});
            if ~isempty(nivoT) && ~isempty(nivoC)
                tCmax = max(nivoT.Data);
                tCmin = min(nivoT.Data(nivoT.Data>0));
                tAUC  = trapz(nivoT.Time, nivoT.Data);
                cAUC  = trapz(nivoC.Time, nivoC.Data);
                fprintf('%-35s %15s %15.2e %15s\n','Nivolumab C_max (tumor)','-',tCmax,'-');
                fprintf('%-35s %15s %15.2e %15s\n','Nivolumab C_min (tumor)','-',tCmin,'-');
                fprintf('%-35s %15s %15.2e %15s\n','Nivolumab AUC (tumor)','-',tAUC,'-');
                fprintf('%-35s %15s %15.3f %15s\n','Tumor:Blood AUC Ratio','-',tAUC/max(cAUC,eps),'-');
            end

            %% ===== CYTOKINE EXPOSURES (Tumor & LN) =====
            fprintf('\n%s CYTOKINE EXPOSURES %s\n', repmat('=',1,21), repmat('=',1,21));
            for nm = {'IFNg','IL2','IL12'}
                for comp = {'V_T','V_LN'}
                    Cc = select(results{1}, {'Name',nm{1},'Type','species','Compartment',comp{1}});
                    Nt = select(results{2}, {'Name',nm{1},'Type','species','Compartment',comp{1}});
                    if isempty(Cc) || isempty(Nt), continue; end
                    AUCc = trapz(Cc.Time, Cc.Data);
                    AUCn = trapz(Nt.Time, Nt.Data);
                    thresh = 0.5 * max([Cc.Data; Nt.Data]); % simple EC50 proxy
                    Tgt_c = sum(Cc.Data>=thresh)*mean(diff(Cc.Time));
                    Tgt_n = sum(Nt.Data>=thresh)*mean(diff(Nt.Time));
                    fprintf('%-35s %15.2e %15.2e %15.2f\n',sprintf('AUC %s (%s)',nm{1},comp{1}), AUCc, AUCn, safe_ratio(AUCn,AUCc));
                    if Tgt_c>0 || Tgt_n>0
                        fprintf('%-35s %15.1f %15.1f %15.2f\n',sprintf('T>thresh %s (%s)',nm{1},comp{1}), Tgt_c, Tgt_n, safe_ratio(Tgt_n,Tgt_c));
                    end
                end
            end

        catch ME
            fprintf('Error generating metrics table: %s\n', ME.message);
        end
    else
        fprintf('Insufficient data for metrics comparison\n');
    end

    fprintf('%s\n', repmat('-',1,80));
    fprintf('Note: Fold change >1 indicates increase with Nivolumab, <1 indicates decrease\n');
else
    fprintf('⚠️ No successful simulations for analysis\n');
end
fprintf('\n=== Nivolumab Testing Complete ===\n');

