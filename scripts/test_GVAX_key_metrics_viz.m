%% GVAX Key Metrics Visualization
%
% Comprehensive visualization showing the top 10 most relevant quantities
% for understanding GVAX immunotherapy effects on tumor microenvironment
%
% Displays the GVAX mechanism: Signal → APC effects → T cell response → Tumor control

close all;

%% Key Metrics Visualization
fprintf('\n=== GVAX Key Metrics Visualization ===\n');

% Check if we have results from control and GVAX conditions
if ~exist('results_schedules', 'var') || length(results_schedules) < 2
    error('❌ Need results_schedules with at least 2 conditions (including control and GVAX)');
end

if all(~cellfun(@isempty, results_schedules([1,2]))) % Control and GVAX treatment
    
    fprintf('Generating key metrics visualization...\n');
    
    % Create figure for key metrics
    figure('Position', [100, 100, 1600, 1000]);
    
    % Create 2x8 tiled layout (13 panels + final cytokines panel)
    tiledlayout(8,2, 'TileSpacing', 'compact', 'Padding', 'compact');
    
    control_result = results_schedules{1};  % Control (no treatment)
    gvax_result = results_schedules{2};     % GVAX treatment
    
    % Define colors
    ctrl_color = [0.3, 0.3, 0.3];   % Dark gray for control
    gvax_color = [0.8, 0.2, 0.2];   % Red for GVAX
    benefit_color = [0.2, 0.6, 0.8]; % Blue for beneficial effects
    
    %% Panel 1: GVAX_cells (Vaccine Input at Intradermal Site)
    nexttile; hold on; box on;
    try
        gvax_cells_ctrl = select(control_result, {'Name', 'GVAX_cells', 'Type', 'species', 'Compartment', 'V_ID'});
        gvax_cells_gvax = select(gvax_result, {'Name', 'GVAX_cells', 'Type', 'species', 'Compartment', 'V_ID'});
        
        if ~isempty(gvax_cells_ctrl) && ~isempty(gvax_cells_gvax)
            plot(gvax_cells_ctrl.Time, gvax_cells_ctrl.Data, '--', 'Color', ctrl_color, 'LineWidth', 2);
            plot(gvax_cells_gvax.Time, gvax_cells_gvax.Data, '-', 'Color', gvax_color, 'LineWidth', 2);
            
            xlabel('Time (days)'); ylabel('GVAX Cells');
            title('1. GVAX Vaccine Input', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;
            xlim([0, max(gvax_cells_gvax.Time)]);
            
            % Show peak cell count and clearance half-life
            peak_cells = max(gvax_cells_gvax.Data);
            text(0.02, 0.98, sprintf('Peak: %.1e cells', peak_cells), 'Units', 'normalized', ...
                 'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'FontWeight', 'bold');
        end
    catch
        text(0.5, 0.5, 'GVAX_cells data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
    
    %% Panel 2: Naive CD8 T cells in Lymph Node (T cell Priming Pool)
    nexttile; hold on; box on;
    try
        ncd8_ln_ctrl = select(control_result, {'Name', 'nCD8', 'Type', 'species', 'Compartment', 'V_LN'});
        ncd8_ln_gvax = select(gvax_result, {'Name', 'nCD8', 'Type', 'species', 'Compartment', 'V_LN'});
        
        if ~isempty(ncd8_ln_ctrl) && ~isempty(ncd8_ln_gvax)
            plot(ncd8_ln_ctrl.Time, ncd8_ln_ctrl.Data, '--', 'Color', ctrl_color, 'LineWidth', 2);
            plot(ncd8_ln_gvax.Time, ncd8_ln_gvax.Data, '-', 'Color', gvax_color, 'LineWidth', 2);
            
            xlabel('Time (days)'); ylabel('Naive CD8 (V_{LN})');
            title('2. Naive CD8 Pool (Lymph Node)', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;
            
            % Calculate AUC ratio
            auc_ctrl = trapz(ncd8_ln_ctrl.Time, ncd8_ln_ctrl.Data);
            auc_gvax = trapz(ncd8_ln_gvax.Time, ncd8_ln_gvax.Data);
            if auc_ctrl > 0
                auc_ratio = auc_gvax / auc_ctrl;
                text(0.02, 0.98, sprintf('AUC: %.2fx', auc_ratio), 'Units', 'normalized', ...
                     'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'FontWeight', 'bold');
            end
        end
    catch
        text(0.5, 0.5, 'nCD8 LN data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
    
    %% Panel 3: Naive CD8 Proliferation Rate (T cell Activation Signal)
    nexttile; hold on; box on;
    try
        ncd8_ln_ctrl = select(control_result, {'Name', 'nCD8', 'Type', 'species', 'Compartment', 'V_LN'});
        ncd8_ln_gvax = select(gvax_result, {'Name', 'nCD8', 'Type', 'species', 'Compartment', 'V_LN'});
        
        if ~isempty(ncd8_ln_ctrl) && ~isempty(ncd8_ln_gvax)
            % Extract parameter values from the model
            try
                
                % Extract parameters using sbioselect
                k_nCD8_pro_param = sbioselect(model, 'Name', 'k_nCD8_pro', 'Type', 'parameter');
                nCD8_div_param = sbioselect(model, 'Name', 'div_CD8', 'Type', 'parameter');
                K_nT_pro_param = sbioselect(model, 'Name', 'K_nCD8_pro', 'Type', 'parameter');
                
                k_nCD8_pro = k_nCD8_pro_param.Value;
                nCD8_div = nCD8_div_param.Value;
                K_nT_pro = K_nT_pro_param.Value;
                
                % Calculate proliferation rates
                nT_ctrl = ncd8_ln_ctrl.Data;  % V_LN.nT corresponds to V_LN.nCD8
                nT_gvax = ncd8_ln_gvax.Data;
                
                prolif_rate_ctrl = (k_nCD8_pro/nCD8_div) * nT_ctrl ./ (K_nT_pro/nCD8_div + nT_ctrl);
                prolif_rate_gvax = (k_nCD8_pro/nCD8_div) * nT_gvax ./ (K_nT_pro/nCD8_div + nT_gvax);
                
                plot(ncd8_ln_ctrl.Time, prolif_rate_ctrl, '--', 'Color', ctrl_color, 'LineWidth', 2);
                plot(ncd8_ln_gvax.Time, prolif_rate_gvax, '-', 'Color', gvax_color, 'LineWidth', 2);
                
                xlabel('Time (days)'); ylabel('Proliferation Rate (day^{-1})');
                title('3. nCD8 Proliferation Rate', 'FontWeight', 'bold');
                grid on;
                
                % Calculate AUC ratio
                auc_ctrl = trapz(ncd8_ln_ctrl.Time, prolif_rate_ctrl);
                auc_gvax = trapz(ncd8_ln_gvax.Time, prolif_rate_gvax);
                if auc_ctrl > 0
                    auc_ratio = auc_gvax / auc_ctrl;
                    text(0.02, 0.98, sprintf('AUC: %.2fx', auc_ratio), 'Units', 'normalized', ...
                         'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'FontWeight', 'bold');
                end
            catch param_err
                text(0.5, 0.5, 'Parameter values unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
            end
        end
    catch
        text(0.5, 0.5, 'nCD8 proliferation data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
    
    %% Panel 4: GM-CSF Levels (GVAX → Cytokine Production)
    nexttile; hold on; box on;
    try
        gmcsf_ctrl = select(control_result, {'Name', 'GMCSF', 'Type', 'species', 'Compartment', 'V_ID'});
        gmcsf_gvax = select(gvax_result, {'Name', 'GMCSF', 'Type', 'species', 'Compartment', 'V_ID'});
        
        if ~isempty(gmcsf_ctrl) && ~isempty(gmcsf_gvax)
            plot(gmcsf_ctrl.Time, gmcsf_ctrl.Data, '--', 'Color', ctrl_color, 'LineWidth', 2);
            plot(gmcsf_gvax.Time, gmcsf_gvax.Data, '-', 'Color', gvax_color, 'LineWidth', 2);
            
            xlabel('Time (days)'); ylabel('GM-CSF (nM)');
            title('4. GM-CSF Production', 'FontWeight', 'bold');
            grid on;
            
            % Show peak values
            peak_ctrl = max(gmcsf_ctrl.Data);
            peak_gvax = max(gmcsf_gvax.Data);
            fold_change = peak_gvax / max(peak_ctrl, 1e-12); % Avoid division by zero
            text(0.02, 0.98, sprintf('Peak: %.3f nM (%.1fx)', peak_gvax, fold_change), ...
                 'Units', 'normalized', 'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'FontWeight', 'bold');
        end
    catch
        text(0.5, 0.5, 'GM-CSF data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
    
    %% Panel 5: P1_GVAX Antigen (GVAX → Direct Antigen)
    nexttile; hold on; box on;
    try
        p1_gvax_ctrl = select(control_result, {'Name', 'P1_GVAX', 'Type', 'species', 'Compartment', 'V_ID'});
        p1_gvax_treated = select(gvax_result, {'Name', 'P1_GVAX', 'Type', 'species', 'Compartment', 'V_ID'});
        
        if ~isempty(p1_gvax_ctrl) && ~isempty(p1_gvax_treated)
            plot(p1_gvax_ctrl.Time, p1_gvax_ctrl.Data, '--', 'Color', ctrl_color, 'LineWidth', 2);
            plot(p1_gvax_treated.Time, p1_gvax_treated.Data, '-', 'Color', gvax_color, 'LineWidth', 2);
            
            xlabel('Time (days)'); ylabel('P1_{GVAX} (nM)');
            title('5. GVAX Antigen Release', 'FontWeight', 'bold');
            grid on;
            
            % Show peak values and timing
            peak_gvax = max(p1_gvax_treated.Data);
            [~, peak_idx] = max(p1_gvax_treated.Data);
            peak_time = p1_gvax_treated.Time(peak_idx);
            text(0.02, 0.98, sprintf('Peak: %.3f nM at day %.1f', peak_gvax, peak_time), ...
                 'Units', 'normalized', 'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'FontWeight', 'bold');
        end
    catch
        text(0.5, 0.5, 'P1_GVAX data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
    
    %% Panel 6: Total P1 Antigen Pool (All Antigen Sources)
    nexttile; hold on; box on;
    try
        p1_ctrl = select(control_result, {'Name', 'P1', 'Type', 'species', 'Compartment', 'V_T'});
        p1_gvax = select(gvax_result, {'Name', 'P1', 'Type', 'species', 'Compartment', 'V_T'});
        
        if ~isempty(p1_ctrl) && ~isempty(p1_gvax)
            plot(p1_ctrl.Time, p1_ctrl.Data * 1e9, '--', 'Color', ctrl_color, 'LineWidth', 2);
            plot(p1_gvax.Time, p1_gvax.Data * 1e9, '-', 'Color', gvax_color, 'LineWidth', 2);
            
            xlabel('Time (days)'); ylabel('Total P1 (nM)');
            title('6. Total Antigen Pool', 'FontWeight', 'bold');
            % set(gca, 'YScale', 'log');
            grid on;
            
            % Calculate AUC ratio
            auc_ctrl = trapz(p1_ctrl.Time, p1_ctrl.Data);
            auc_gvax = trapz(p1_gvax.Time, p1_gvax.Data);
            auc_ratio = auc_gvax / auc_ctrl;
            text(0.02, 0.98, sprintf('AUC: %.2fx', auc_ratio), 'Units', 'normalized', ...
                 'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'FontWeight', 'bold');
        end
    catch
        text(0.5, 0.5, 'Total P1 data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
    
    %% Panel 7: H_P1 Hill Function (Antigen → APC Activation)
    nexttile; hold on; box on;
    try
        h_p1_ctrl = select(control_result, {'Name', 'H_P1'});
        h_p1_gvax = select(gvax_result, {'Name', 'H_P1'});
        
        if ~isempty(h_p1_ctrl) && ~isempty(h_p1_gvax)
            plot(h_p1_ctrl.Time, h_p1_ctrl.Data, '--', 'Color', ctrl_color, 'LineWidth', 2);
            plot(h_p1_gvax.Time, h_p1_gvax.Data, '-', 'Color', gvax_color, 'LineWidth', 2);
            
            xlabel('Time (days)'); ylabel('H_{P1}');
            title('7. Antigen Availability', 'FontWeight', 'bold');
            grid on;
            
            % Calculate time-averaged values
            avg_ctrl = mean(h_p1_ctrl.Data);
            avg_gvax = mean(h_p1_gvax.Data);
            text(0.02, 0.98, sprintf('Avg: %.3f vs %.3f', avg_ctrl, avg_gvax), 'Units', 'normalized', ...
                 'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'FontWeight', 'bold');
        end
    catch
        text(0.5, 0.5, 'H_P1 data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
    
    %% Panel 8: H_APC Hill Function (Antigen-driven APC activation)
    nexttile; hold on; box on;
    try
        h_apc_ctrl = select(control_result, {'Name', 'H_APC'});
        h_apc_gvax = select(gvax_result, {'Name', 'H_APC'});
        
        if ~isempty(h_apc_ctrl) && ~isempty(h_apc_gvax)
            plot(h_apc_ctrl.Time, h_apc_ctrl.Data, '--', 'Color', ctrl_color, 'LineWidth', 2);
            plot(h_apc_gvax.Time, h_apc_gvax.Data, '-', 'Color', gvax_color, 'LineWidth', 2);
            
            xlabel('Time (days)'); ylabel('H_{APC} (0-1)');
            title('8. Antigen-driven APC Activation', 'FontWeight', 'bold');
            grid on;
            
            % Calculate AUC ratio
            auc_ctrl = trapz(h_apc_ctrl.Time, h_apc_ctrl.Data);
            auc_gvax = trapz(h_apc_gvax.Time, h_apc_gvax.Data);
            auc_ratio = auc_gvax / auc_ctrl;
            text(0.02, 0.98, sprintf('AUC: %.2fx', auc_ratio), 'Units', 'normalized', ...
                 'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'FontWeight', 'bold');
        end
    catch
        text(0.5, 0.5, 'H_APC data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
    
    %% Panel 9: APCs in Tumor (Shows Recruitment Effect)
    nexttile; hold on; box on;
    try
        apc_ctrl = select(control_result, {'Name', 'APC', 'Type', 'species', 'Compartment', 'V_ID'});
        apc_gvax = select(gvax_result, {'Name', 'APC', 'Type', 'species', 'Compartment', 'V_ID'});
        
        if ~isempty(apc_ctrl) && ~isempty(apc_gvax)
            plot(apc_ctrl.Time, apc_ctrl.Data, '--', 'Color', ctrl_color, 'LineWidth', 2);
            plot(apc_gvax.Time, apc_gvax.Data, '-', 'Color', gvax_color, 'LineWidth', 2);
            
            xlabel('Time (days)'); ylabel('APCs at Injection Site');
            title('9. APC Recruitment (Injection Site)', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;
            
            % Calculate AUC ratio
            auc_ctrl = trapz(apc_ctrl.Time, apc_ctrl.Data);
            auc_gvax = trapz(apc_gvax.Time, apc_gvax.Data);
            auc_ratio = auc_gvax / auc_ctrl;
            text(0.02, 0.98, sprintf('AUC: %.1fx', auc_ratio), 'Units', 'normalized', ...
                 'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'FontWeight', 'bold');
        end
    catch
        text(0.5, 0.5, 'APC data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
    
    %% Panel 10: Mature APCs in Tumor (Shows Maturation Effect)
    nexttile; hold on; box on;
    try
        mapc_ctrl = select(control_result, {'Name', 'mAPC', 'Type', 'species', 'Compartment', 'V_ID'});
        mapc_gvax = select(gvax_result, {'Name', 'mAPC', 'Type', 'species', 'Compartment', 'V_ID'});
        
        if ~isempty(mapc_ctrl) && ~isempty(mapc_gvax)
            plot(mapc_ctrl.Time, mapc_ctrl.Data, '--', 'Color', ctrl_color, 'LineWidth', 2);
            plot(mapc_gvax.Time, mapc_gvax.Data, '-', 'Color', gvax_color, 'LineWidth', 2);
            
            xlabel('Time (days)'); ylabel('Mature APCs at Injection Site');
            title('10. APC Maturation (Injection Site)', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;
            
            % Calculate AUC ratio
            auc_ctrl = trapz(mapc_ctrl.Time, mapc_ctrl.Data);
            auc_gvax = trapz(mapc_gvax.Time, mapc_gvax.Data);
            auc_ratio = auc_gvax / auc_ctrl;
            text(0.02, 0.98, sprintf('AUC: %.1fx', auc_ratio), 'Units', 'normalized', ...
                 'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'FontWeight', 'bold');
        end
    catch
        text(0.5, 0.5, 'mAPC data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
    
    %% Panel 11: Mature APCs in Lymph Node (Migration from Tumor)
    nexttile; hold on; box on;
    try
        mapc_ln_ctrl = select(control_result, {'Name', 'mAPC', 'Type', 'species', 'Compartment', 'V_LN'});
        mapc_ln_gvax = select(gvax_result, {'Name', 'mAPC', 'Type', 'species', 'Compartment', 'V_LN'});
        
        if ~isempty(mapc_ln_ctrl) && ~isempty(mapc_ln_gvax)
            plot(mapc_ln_ctrl.Time, mapc_ln_ctrl.Data, '--', 'Color', ctrl_color, 'LineWidth', 2);
            plot(mapc_ln_gvax.Time, mapc_ln_gvax.Data, '-', 'Color', gvax_color, 'LineWidth', 2);
            
            xlabel('Time (days)'); ylabel('Mature APCs (V_{LN})');
            title('11. mAPC Migration to LN', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;
            
            % Calculate AUC ratio
            auc_ctrl = trapz(mapc_ln_ctrl.Time, mapc_ln_ctrl.Data);
            auc_gvax = trapz(mapc_ln_gvax.Time, mapc_ln_gvax.Data);
            if auc_ctrl > 0
                auc_ratio = auc_gvax / auc_ctrl;
                text(0.02, 0.98, sprintf('AUC: %.1fx', auc_ratio), 'Units', 'normalized', ...
                     'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'FontWeight', 'bold');
            end
        end
    catch
        text(0.5, 0.5, 'mAPC LN data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
    
    %% Panel 12: Activated CD8 T cells in Lymph Node
    nexttile; hold on; box on;
    try
        acd8_ln_ctrl = select(control_result, {'Name', 'aCD8', 'Type', 'species', 'Compartment', 'V_LN'});
        acd8_ln_gvax = select(gvax_result, {'Name', 'aCD8', 'Type', 'species', 'Compartment', 'V_LN'});
        
        if ~isempty(acd8_ln_ctrl) && ~isempty(acd8_ln_gvax)
            plot(acd8_ln_ctrl.Time, acd8_ln_ctrl.Data, '--', 'Color', ctrl_color, 'LineWidth', 2);
            plot(acd8_ln_gvax.Time, acd8_ln_gvax.Data, '-', 'Color', gvax_color, 'LineWidth', 2);
            
            xlabel('Time (days)'); ylabel('Activated CD8 (V_{LN})');
            title('12. Activated CD8 (Lymph Node)', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;
            
            % Calculate AUC ratio
            auc_ctrl = trapz(acd8_ln_ctrl.Time, acd8_ln_ctrl.Data);
            auc_gvax = trapz(acd8_ln_gvax.Time, acd8_ln_gvax.Data);
            if auc_ctrl > 0
                auc_ratio = auc_gvax / auc_ctrl;
                text(0.02, 0.98, sprintf('AUC: %.1fx', auc_ratio), 'Units', 'normalized', ...
                     'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'FontWeight', 'bold');
            end
        end
    catch
        text(0.5, 0.5, 'aCD8 LN data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
    
    %% Panel 13: CD8 T cells in Lymph Node  
    nexttile; hold on; box on;
    try
        cd8_ln_ctrl = select(control_result, {'Name', 'CD8', 'Type', 'species', 'Compartment', 'V_LN'});
        cd8_ln_gvax = select(gvax_result, {'Name', 'CD8', 'Type', 'species', 'Compartment', 'V_LN'});
        
        if ~isempty(cd8_ln_ctrl) && ~isempty(cd8_ln_gvax)
            plot(cd8_ln_ctrl.Time, cd8_ln_ctrl.Data, '--', 'Color', ctrl_color, 'LineWidth', 2);
            plot(cd8_ln_gvax.Time, cd8_ln_gvax.Data, '-', 'Color', gvax_color, 'LineWidth', 2);
            
            xlabel('Time (days)'); ylabel('CD8 T Cells (V_{LN})');
            title('13. CD8 T Cells (Lymph Node)', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;
            
            % Calculate AUC ratio
            auc_ctrl = trapz(cd8_ln_ctrl.Time, cd8_ln_ctrl.Data);
            auc_gvax = trapz(cd8_ln_gvax.Time, cd8_ln_gvax.Data);
            if auc_ctrl > 0
                auc_ratio = auc_gvax / auc_ctrl;
                text(0.02, 0.98, sprintf('AUC: %.1fx', auc_ratio), 'Units', 'normalized', ...
                     'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'FontWeight', 'bold');
            end
        end
    catch
        text(0.5, 0.5, 'CD8 LN data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
    
    %% Panel 14: CD8 T cells in Central Compartment
    nexttile; hold on; box on;
    try
        cd8_c_ctrl = select(control_result, {'Name', 'CD8', 'Type', 'species', 'Compartment', 'V_C'});
        cd8_c_gvax = select(gvax_result, {'Name', 'CD8', 'Type', 'species', 'Compartment', 'V_C'});
        
        if ~isempty(cd8_c_ctrl) && ~isempty(cd8_c_gvax)
            plot(cd8_c_ctrl.Time, cd8_c_ctrl.Data, '--', 'Color', ctrl_color, 'LineWidth', 2);
            plot(cd8_c_gvax.Time, cd8_c_gvax.Data, '-', 'Color', gvax_color, 'LineWidth', 2);
            
            xlabel('Time (days)'); ylabel('CD8 T Cells (V_{C})');
            title('14. CD8 T Cells (Central)', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;
            
            % Calculate AUC ratio
            auc_ctrl = trapz(cd8_c_ctrl.Time, cd8_c_ctrl.Data);
            auc_gvax = trapz(cd8_c_gvax.Time, cd8_c_gvax.Data);
            if auc_ctrl > 0
                auc_ratio = auc_gvax / auc_ctrl;
                text(0.02, 0.98, sprintf('AUC: %.1fx', auc_ratio), 'Units', 'normalized', ...
                     'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'FontWeight', 'bold');
            end
        end
    catch
        text(0.5, 0.5, 'CD8 Central data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
    
    %% Panel 15: CD8 T cells in Tumor (Effector Response)
    nexttile; hold on; box on;
    try
        cd8_ctrl = select(control_result, {'Name', 'CD8', 'Type', 'species', 'Compartment', 'V_T'});
        cd8_gvax = select(gvax_result, {'Name', 'CD8', 'Type', 'species', 'Compartment', 'V_T'});
        
        if ~isempty(cd8_ctrl) && ~isempty(cd8_gvax)
            plot(cd8_ctrl.Time, cd8_ctrl.Data, '--', 'Color', ctrl_color, 'LineWidth', 2);
            plot(cd8_gvax.Time, cd8_gvax.Data, '-', 'Color', gvax_color, 'LineWidth', 2);
            
            xlabel('Time (days)'); ylabel('CD8 T Cells in Tumor');
            title('15. Effector T Cells (Tumor)', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;
            
            % Calculate AUC ratio
            auc_ctrl = trapz(cd8_ctrl.Time, cd8_ctrl.Data);
            auc_gvax = trapz(cd8_gvax.Time, cd8_gvax.Data);
            auc_ratio = auc_gvax / auc_ctrl;
            text(0.02, 0.98, sprintf('AUC: %.1fx', auc_ratio), 'Units', 'normalized', ...
                 'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'FontWeight', 'bold');
        end
    catch
        text(0.5, 0.5, 'CD8 data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
    
    % %% Panel 9: Exhausted CD8 T cells (T cell Dysfunction)
    % nexttile; hold on; box on;
    % try
    %     cd8_exh_ctrl = select(control_result, {'Name', 'CD8_exh', 'Type', 'species', 'Compartment', 'V_T'});
    %     cd8_exh_gvax = select(gvax_result, {'Name', 'CD8_exh', 'Type', 'species', 'Compartment', 'V_T'});
        
    %     if ~isempty(cd8_exh_ctrl) && ~isempty(cd8_exh_gvax)
    %         plot(cd8_exh_ctrl.Time, cd8_exh_ctrl.Data, '--', 'Color', ctrl_color, 'LineWidth', 2);
    %         plot(cd8_exh_gvax.Time, cd8_exh_gvax.Data, '-', 'Color', gvax_color, 'LineWidth', 2);
            
    %         xlabel('Time (days)'); ylabel('Exhausted CD8 T Cells');
    %         title('9. T Cell Exhaustion', 'FontWeight', 'bold');
    %         set(gca, 'YScale', 'log');
    %         grid on;
    %     end
    % catch
    %     text(0.5, 0.5, 'CD8_exh data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    % end
    
    % %% Panel 10: Tregs in Tumor (Immunosuppression)
    % nexttile; hold on; box on;
    % try
    %     treg_ctrl = select(control_result, {'Name', 'Treg', 'Type', 'species', 'Compartment', 'V_T'});
    %     treg_gvax = select(gvax_result, {'Name', 'Treg', 'Type', 'species', 'Compartment', 'V_T'});
        
    %     if ~isempty(treg_ctrl) && ~isempty(treg_gvax)
    %         plot(treg_ctrl.Time, treg_ctrl.Data, '--', 'Color', ctrl_color, 'LineWidth', 2);
    %         plot(treg_gvax.Time, treg_gvax.Data, '-', 'Color', gvax_color, 'LineWidth', 2);
            
    %         xlabel('Time (days)'); ylabel('Tregs in Tumor');
    %         title('10. Regulatory T Cells', 'FontWeight', 'bold');
    %         set(gca, 'YScale', 'log');
    %         grid on;
    %     end
    % catch
    %     text(0.5, 0.5, 'Treg data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    % end
    
    % %% Panel 11: CD8/Treg Ratio (Immune Balance)
    % nexttile; hold on; box on;
    % try
    %     cd8_ctrl = select(control_result, {'Name', 'CD8', 'Type', 'species', 'Compartment', 'V_T'});
    %     cd8_gvax = select(gvax_result, {'Name', 'CD8', 'Type', 'species', 'Compartment', 'V_T'});
    %     treg_ctrl = select(control_result, {'Name', 'Treg', 'Type', 'species', 'Compartment', 'V_T'});
    %     treg_gvax = select(gvax_result, {'Name', 'Treg', 'Type', 'species', 'Compartment', 'V_T'});
        
    %     if ~isempty(cd8_ctrl) && ~isempty(cd8_gvax) && ~isempty(treg_ctrl) && ~isempty(treg_gvax)
    %         ratio_ctrl = cd8_ctrl.Data ./ (treg_ctrl.Data + 1); % Add 1 to avoid division by zero
    %         ratio_gvax = cd8_gvax.Data ./ (treg_gvax.Data + 1);
            
    %         plot(cd8_ctrl.Time, ratio_ctrl, '--', 'Color', ctrl_color, 'LineWidth', 2);
    %         plot(cd8_gvax.Time, ratio_gvax, '-', 'Color', gvax_color, 'LineWidth', 2);
            
    %         xlabel('Time (days)'); ylabel('CD8/Treg Ratio');
    %         title('11. Immune Balance', 'FontWeight', 'bold');
    %         set(gca, 'YScale', 'log');
    %         grid on;
            
    %         % Calculate AUC ratio for CD8/Treg ratio
    %         auc_ctrl_ratio = trapz(cd8_ctrl.Time, ratio_ctrl);
    %         auc_gvax_ratio = trapz(cd8_gvax.Time, ratio_gvax);
    %         auc_ratio_improvement = auc_gvax_ratio / auc_ctrl_ratio;
    %         text(0.02, 0.98, sprintf('AUC: %.1fx', auc_ratio_improvement), 'Units', 'normalized', ...
    %              'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'FontWeight', 'bold');
    %     end
    % catch
    %     text(0.5, 0.5, 'CD8/Treg ratio unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    % end
    
    %% Panel 16: Tumor Burden (Treatment Outcome)
    nexttile; hold on; box on;
    try
        tumor_ctrl = select(control_result, {'Name', 'C_total'});
        tumor_gvax = select(gvax_result, {'Name', 'C_total'});
        
        if ~isempty(tumor_ctrl) && ~isempty(tumor_gvax)
            plot(tumor_ctrl.Time, tumor_ctrl.Data, '--', 'Color', ctrl_color, 'LineWidth', 2, 'DisplayName', 'Control');
            plot(tumor_gvax.Time, tumor_gvax.Data, '-', 'Color', gvax_color, 'LineWidth', 2, 'DisplayName', 'GVAX');
            
            xlabel('Time (days)'); ylabel('Total Tumor (cells)');
            title('16. Tumor Burden', 'FontWeight', 'bold');
            legend('Location', 'best', 'FontSize', 8);
            set(gca, 'YScale', 'log');
            grid on;
            
            % Calculate tumor reduction
            initial_tumor = tumor_ctrl.Data(1);
            final_ctrl = tumor_ctrl.Data(end);
            final_gvax = tumor_gvax.Data(end);
            reduction_pct = ((final_gvax - final_ctrl) / final_ctrl) * 100;
            
            % Add outcome text
            text(0.02, 0.02, sprintf('Reduction: %.1f%%', -reduction_pct), 'Units', 'normalized', ...
                 'VerticalAlignment', 'bottom', 'BackgroundColor', 'white', 'FontWeight', 'bold');
        end
    catch
        text(0.5, 0.5, 'Tumor data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
    
    %% Panel 13: Cytokines in Tumor (Final Immune State)
    % nexttile; hold on; box on;
    % try
    %     il12_ctrl = select(control_result, {'Name', 'IL12', 'Type', 'species', 'Compartment', 'V_T'});
    %     il12_gvax = select(gvax_result, {'Name', 'IL12', 'Type', 'species', 'Compartment', 'V_T'});
    %     il10_ctrl = select(control_result, {'Name', 'IL10', 'Type', 'species', 'Compartment', 'V_T'});
    %     il10_gvax = select(gvax_result, {'Name', 'IL10', 'Type', 'species', 'Compartment', 'V_T'});
        
    %     if ~isempty(il12_ctrl) && ~isempty(il12_gvax) && ~isempty(il10_ctrl) && ~isempty(il10_gvax)
    %         % Plot IL-12 (pro-inflammatory, beneficial)
    %         plot(il12_ctrl.Time, il12_ctrl.Data, '--', 'Color', ctrl_color, 'LineWidth', 2, 'DisplayName', 'IL-12 Control');
    %         plot(il12_gvax.Time, il12_gvax.Data, '-', 'Color', benefit_color, 'LineWidth', 2, 'DisplayName', 'IL-12 GVAX');
            
    %         % Plot IL-10 (anti-inflammatory, inhibitory)  
    %         plot(il10_ctrl.Time, il10_ctrl.Data, ':', 'Color', ctrl_color, 'LineWidth', 2, 'DisplayName', 'IL-10 Control');
    %         plot(il10_gvax.Time, il10_gvax.Data, '-.', 'Color', gvax_color, 'LineWidth', 2, 'DisplayName', 'IL-10 GVAX');
            
    %         xlabel('Time (days)'); ylabel('Cytokine Levels');
    %         title('13. Cytokines in Tumor', 'FontWeight', 'bold');
    %         legend('Location', 'best', 'FontSize', 8);
    %         set(gca, 'YScale', 'log');
    %         grid on;
    %     end
    % catch
    %     % If macrophage module not present, show alternative
    %     text(0.5, 0.5, 'Macrophage module not loaded\n(IL-12/IL-10 unavailable)', 'Units', 'normalized', ...
    %          'HorizontalAlignment', 'center', 'FontSize', 10);
    % end
    
    
    % Add overall title
    sgtitle('GVAX Key Metrics: Mechanism of Action Overview', 'FontSize', 16, 'FontWeight', 'bold');
    
    
else
    fprintf('⚠️ Skipping key metrics plots - insufficient results data\n');
end

fprintf('✅ Key metrics visualization completed\n');
