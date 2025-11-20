%% Debug T Cell Efficacy - Top 4 Key Visualizations
%
% Focus on understanding why elevated T cells aren't killing tumor cells
% Assumes simulation results already exist in 'results_schedules' and 'gvax_schedules' variables

%% Create focused 9-panel figure
figure('Position', [50, 50, 2000, 1200]);

% Colors for conditions
colors = {[0.2, 0.2, 0.2], [0.8, 0.2, 0.2]};  % Dark gray, Red

%% Plot 1: CD8 T Cells - Active vs Exhausted
subplot(3, 3, 1);
hold on;
for i = 1:length(results_schedules)
    if ~isempty(results_schedules{i})
        % Active CD8 T cells
        cd8_data = select(results_schedules{i}, {'Type', 'species', 'Compartment', 'V_T', 'Name', 'CD8'});
        plot(results_schedules{i}.Time, cd8_data.Data, 'LineWidth', 2, 'Color', colors{i}, ...
            'DisplayName', [gvax_schedules{i}.name ' (Active)']);

        % Exhausted CD8 T cells
        cd8_exh_data = select(results_schedules{i}, {'Type', 'species', 'Compartment', 'V_T', 'Name', 'CD8_exh'});
        plot(results_schedules{i}.Time, cd8_exh_data.Data, '--', 'LineWidth', 2, 'Color', colors{i}, ...
            'DisplayName', [gvax_schedules{i}.name ' (Exhausted)']);
    end
end
xlabel('Time (days)');
ylabel('CD8 T Cells');
title('CD8 T Cells: Active vs Exhausted');
legend('Location', 'best');
grid on;
set(gca, 'YScale', 'log');

%% Plot 2: T Cell Exhaustion Fraction
subplot(3, 3, 2);
hold on;
for i = 1:length(results_schedules)
    if ~isempty(results_schedules{i})
        cd8_data = select(results_schedules{i}, {'Type', 'species', 'Compartment', 'V_T', 'Name', 'CD8'});
        cd8_exh_data = select(results_schedules{i}, {'Type', 'species', 'Compartment', 'V_T', 'Name', 'CD8_exh'});

        total_cd8 = cd8_data.Data + cd8_exh_data.Data;
        exhaustion_fraction = cd8_exh_data.Data ./ (total_cd8 + eps);  % Add eps to avoid division by zero

        plot(results_schedules{i}.Time, exhaustion_fraction * 100, 'LineWidth', 2, 'Color', colors{i}, ...
            'DisplayName', gvax_schedules{i}.name);
    end
end
xlabel('Time (days)');
ylabel('Exhaustion Fraction (%)');
title('T Cell Exhaustion Fraction');
legend('Location', 'best');
grid on;
ylim([0, 100]);

%% Plot 3: T Cell Killing Rate
subplot(3, 3, 3);
hold on;
for i = 1:length(results_schedules)
    if ~isempty(results_schedules{i})
        try
            % T cell killing rate parameter
            killing_rate_data = select(results_schedules{i}, {'Type', 'parameter', 'Name', 'Tcell_killing_rate'});
            plot(results_schedules{i}.Time, killing_rate_data.Data, 'LineWidth', 2, 'Color', colors{i}, ...
                'DisplayName', gvax_schedules{i}.name);
        catch
            fprintf('Warning: Could not find Tcell_killing_rate for condition %d\n', i);
        end
    end
end
xlabel('Time (days)');
ylabel('T Cell Killing Rate (1/day)');
title('T Cell Killing Rate (All Factors)');
legend('Location', 'best');
grid on;
set(gca, 'YScale', 'log');

%% Plot 4: Regulatory T Cells (Tregs)
subplot(3, 3, 4);
hold on;
for i = 1:length(results_schedules)
    if ~isempty(results_schedules{i})
        treg_data = select(results_schedules{i}, {'Type', 'species', 'Compartment', 'V_T', 'Name', 'Treg'});
        plot(results_schedules{i}.Time, treg_data.Data, 'LineWidth', 2, 'Color', colors{i}, ...
            'DisplayName', gvax_schedules{i}.name);
    end
end
xlabel('Time (days)');
ylabel('Treg Cells');
title('Regulatory T Cells in Tumor');
legend('Location', 'best');
grid on;
set(gca, 'YScale', 'log');

%% Plot 5: PD-1 Binding Complexes
subplot(3, 3, 5);
hold on;
for i = 1:length(results_schedules)
    if ~isempty(results_schedules{i})
        try
            % PD-1:PDL1 binding complex
            pd1_pdl1_data = select(results_schedules{i}, {'Type', 'species', 'Compartment', 'syn_CD8_C1', 'Name', 'PD1_PDL1'});
            plot(results_schedules{i}.Time, pd1_pdl1_data.Data, '-', 'LineWidth', 2, 'Color', colors{i}, ...
                'DisplayName', [gvax_schedules{i}.name ' (PD1:PDL1)']);

            % PD-1:PDL2 binding complex
            pd1_pdl2_data = select(results_schedules{i}, {'Type', 'species', 'Compartment', 'syn_CD8_C1', 'Name', 'PD1_PDL2'});
            plot(results_schedules{i}.Time, pd1_pdl2_data.Data, '--', 'LineWidth', 2, 'Color', colors{i}, ...
                'DisplayName', [gvax_schedules{i}.name ' (PD1:PDL2)']);
        catch
            fprintf('Warning: Could not find PD-1 binding complexes for condition %d\n', i);
        end
    end
end
xlabel('Time (days)');
ylabel('PD-1 Binding Complexes');
title('PD-1:PD-L1/L2 Binding Complexes');
legend('Location', 'best');
grid on;
set(gca, 'YScale', 'log');

%% Plot 6: PD-1 Checkpoint Inhibition
subplot(3, 3, 6);
hold on;
for i = 1:length(results_schedules)
    if ~isempty(results_schedules{i})
        try
            % PD-1 checkpoint inhibition (1 - H_PD1_C1 = T cell activity)
            pd1_data = select(results_schedules{i}, {'Type', 'parameter', 'Name', 'H_PD1_C1'});
            plot(results_schedules{i}.Time, (1 - pd1_data.Data) * 100, 'LineWidth', 2, 'Color', colors{i}, ...
                'DisplayName', gvax_schedules{i}.name);
        catch
            fprintf('Warning: Could not find H_PD1_C1 for condition %d\n', i);
        end
    end
end
xlabel('Time (days)');
ylabel('PD-1 Relief (%)');
title('PD-1 Checkpoint Relief (Higher = Better)');
legend('Location', 'best');
grid on;
ylim([0, 100]);

%% Plot 7: TGF-β Inhibition
subplot(3, 3, 7);
hold on;
for i = 1:length(results_schedules)
    if ~isempty(results_schedules{i})
        try
            % TGF-β inhibition (1 - H_TGFb_Teff = T cell activity)
            tgfb_data = select(results_schedules{i}, {'Type', 'parameter', 'Name', 'H_TGFb_Teff'});
            plot(results_schedules{i}.Time, (1 - tgfb_data.Data) * 100, 'LineWidth', 2, 'Color', colors{i}, ...
                'DisplayName', gvax_schedules{i}.name);
        catch
            fprintf('Warning: Could not find H_TGFb_Teff for condition %d\n', i);
        end
    end
end
xlabel('Time (days)');
ylabel('TGF-β Relief (%)');
title('TGF-β Suppression Relief (Higher = Better)');
legend('Location', 'best');
grid on;
ylim([0, 100]);

%% Plot 8: ECM Motility Inhibition
subplot(3, 3, 8);
hold on;
for i = 1:length(results_schedules)
    if ~isempty(results_schedules{i})
        try
            % ECM motility inhibition (1 - H_ECM_T_mot = T cell activity)
            ecm_data = select(results_schedules{i}, {'Type', 'parameter', 'Name', 'H_ECM_T_mot'});
            plot(results_schedules{i}.Time, (1 - ecm_data.Data) * 100, 'LineWidth', 2, 'Color', colors{i}, ...
                'DisplayName', gvax_schedules{i}.name);
        catch
            fprintf('Warning: Could not find H_ECM_T_mot for condition %d\n', i);
        end
    end
end
xlabel('Time (days)');
ylabel('ECM Relief (%)');
title('ECM Motility Relief (Higher = Better)');
legend('Location', 'best');
grid on;
ylim([0, 100]);

%% Plot 9: Total PD-1 Bound Fraction
subplot(3, 3, 9);
hold on;
for i = 1:length(results_schedules)
    if ~isempty(results_schedules{i})
        try
            % Get total PD-1 binding complexes
            pd1_pdl1_data = select(results_schedules{i}, {'Type', 'species', 'Compartment', 'syn_CD8_C1', 'Name', 'PD1_PDL1'});
            pd1_pdl2_data = select(results_schedules{i}, {'Type', 'species', 'Compartment', 'syn_CD8_C1', 'Name', 'PD1_PDL2'});

            % Calculate total bound PD-1
            total_bound_pd1 = pd1_pdl1_data.Data + pd1_pdl2_data.Data;

            plot(results_schedules{i}.Time, total_bound_pd1, 'LineWidth', 2, 'Color', colors{i}, ...
                'DisplayName', gvax_schedules{i}.name);
        catch
            fprintf('Warning: Could not calculate total PD-1 bound for condition %d\n', i);
        end
    end
end
xlabel('Time (days)');
ylabel('Total Bound PD-1');
title('Total PD-1:PD-L1/L2 Complexes');
legend('Location', 'best');
grid on;
set(gca, 'YScale', 'log');

% Add overall title
sgtitle('T Cell Efficacy Debug: Key Immunosuppression Metrics', 'FontSize', 14, 'FontWeight', 'bold');

%% Print Key Insights
fprintf('\n=== T CELL EFFICACY DEBUG SUMMARY ===\n');
for i = 1:length(results_schedules)
    if ~isempty(results_schedules{i})
        % Get final values
        final_idx = length(results_schedules{i}.Time);

        cd8_final = select(results_schedules{i}, {'Type', 'species', 'Compartment', 'V_T', 'Name', 'CD8'});
        cd8_exh_final = select(results_schedules{i}, {'Type', 'species', 'Compartment', 'V_T', 'Name', 'CD8_exh'});
        treg_final = select(results_schedules{i}, {'Type', 'species', 'Compartment', 'V_T', 'Name', 'Treg'});

        exhaustion_pct = cd8_exh_final.Data(final_idx) / (cd8_final.Data(final_idx) + cd8_exh_final.Data(final_idx)) * 100;

        % Get inhibitory factors
        try
            pd1_final = select(results_schedules{i}, {'Type', 'parameter', 'Name', 'H_PD1_C1'});
            tgfb_final = select(results_schedules{i}, {'Type', 'parameter', 'Name', 'H_TGFb_Teff'});
            ecm_final = select(results_schedules{i}, {'Type', 'parameter', 'Name', 'H_ECM_T_mot'});

            pd1_inhibition = pd1_final.Data(final_idx) * 100;
            tgfb_inhibition = tgfb_final.Data(final_idx) * 100;
            ecm_inhibition = ecm_final.Data(final_idx) * 100;
        catch
            pd1_inhibition = NaN; tgfb_inhibition = NaN; ecm_inhibition = NaN;
        end

        % Get PD-1 binding complex levels
        try
            pd1_pdl1_final = select(results_schedules{i}, {'Type', 'species', 'Compartment', 'syn_CD8_C1', 'Name', 'PD1_PDL1'});
            pd1_pdl2_final = select(results_schedules{i}, {'Type', 'species', 'Compartment', 'syn_CD8_C1', 'Name', 'PD1_PDL2'});

            pd1_pdl1_level = pd1_pdl1_final.Data(final_idx);
            pd1_pdl2_level = pd1_pdl2_final.Data(final_idx);
            total_pd1_bound = pd1_pdl1_level + pd1_pdl2_level;
        catch
            pd1_pdl1_level = NaN; pd1_pdl2_level = NaN; total_pd1_bound = NaN;
        end

        % Get T cell killing rate and density parameters
        try
            killing_rate_final = select(results_schedules{i}, {'Type', 'parameter', 'Name', 'Tcell_killing_rate'});
            killing_rate_value = killing_rate_final.Data(final_idx);

            t_density_final = select(results_schedules{i}, {'Type', 'parameter', 'Name', 'T_density'});
            t_density_value = t_density_final.Data(final_idx);

            c_density_final = select(results_schedules{i}, {'Type', 'parameter', 'Name', 'C_density'});
            c_density_value = c_density_final.Data(final_idx);

            treg_density_final = select(results_schedules{i}, {'Type', 'parameter', 'Name', 'Treg_density'});
            treg_density_value = treg_density_final.Data(final_idx);
        catch
            killing_rate_value = NaN; t_density_value = NaN;
            c_density_value = NaN; treg_density_value = NaN;
        end

        fprintf('\n%s (Final values):\n', gvax_schedules{i}.name);
        fprintf('  • T cell killing rate: %.2e 1/day\n', killing_rate_value);
        fprintf('  • T cell density: %.2e cells/mL\n', t_density_value);
        fprintf('  • Cancer density: %.2e cells/mL\n', c_density_value);
        fprintf('  • Treg density: %.2e cells/mL\n', treg_density_value);
        fprintf('  • T cell exhaustion: %.1f%%\n', exhaustion_pct);
        fprintf('  • Treg count: %.2e cells\n', treg_final.Data(final_idx));
        fprintf('  • PD-1 inhibition: %.1f%%\n', pd1_inhibition);
        fprintf('  • TGF-β inhibition: %.1f%%\n', tgfb_inhibition);
        fprintf('  • ECM inhibition: %.1f%%\n', ecm_inhibition);
        fprintf('  • PD-1:PD-L1 complexes: %.2e\n', pd1_pdl1_level);
        fprintf('  • PD-1:PD-L2 complexes: %.2e\n', pd1_pdl2_level);
        fprintf('  • Total bound PD-1: %.2e\n', total_pd1_bound);

        % Diagnostic insights
        if exhaustion_pct > 80
            fprintf('  ⚠️  HIGH exhaustion - major bottleneck\n');
        elseif exhaustion_pct > 50
            fprintf('  ⚠️  Moderate exhaustion - potential issue\n');
        end

        if pd1_inhibition > 50
            fprintf('  ⚠️  HIGH PD-1 checkpoint inhibition\n');
        end

        if tgfb_inhibition > 50
            fprintf('  ⚠️  HIGH TGF-β suppression\n');
        end
    end
end