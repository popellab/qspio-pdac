close all;

%% Section 3: Immune Cascade Visualization
fprintf('\n=== Section 3: Immune Cascade Visualization ===\n');

% Generate comprehensive cascade plots
if all(~cellfun(@isempty, results_schedules(1:2))) % Control and single pulse
    
    fprintf('Generating immune cascade visualization...\n');
    
    % Create large figure for cascade visualization
    figure('Position', [50, 50, 1800, 1200]);
    
    % Create tiled layout (7 rows, 2 columns) - added one more panel for H_GVAX functions
    tiledlayout(7, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    
    control_result = results_schedules{1};
    gvax_result = results_schedules{4};
    
    % Panel 1: S_GVAX signal over time (input)
    nexttile; hold on; box on;
    try
        gvax_signal_data = select(gvax_result, {'Name', 'S_GVAX'});
        if ~isempty(gvax_signal_data)
            plot(gvax_signal_data.Time, gvax_signal_data.Data, 'r-', 'LineWidth', 2);
            xlabel('Time (days)'); ylabel('S_{GVAX} Signal');
            title('S_{GVAX}');
            grid on;
        end
    catch
        text(0.5, 0.5, 'S_GVAX data unavailable', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center');
    end
    
    % Panel 2a: H_GVAX_recruit Hill function
    nexttile; hold on; box on;
    try
        h_recruit_ctrl = select(control_result, {'Name', 'H_GVAX_recruit'});
        h_recruit_gvax = select(gvax_result, {'Name', 'H_GVAX_recruit'});
        if ~isempty(h_recruit_ctrl) && ~isempty(h_recruit_gvax)
            plot(h_recruit_ctrl.Time, h_recruit_ctrl.Data, 'k--', 'LineWidth', 2);
            plot(h_recruit_gvax.Time, h_recruit_gvax.Data, 'r-', 'LineWidth', 2);
            xlabel('Time (days)'); ylabel('H_{GVAX,recruit} (0-1)');
            title('H_{GVAX,recruit}');
            legend('Control', 'GVAX', 'Location', 'best');
            ylim([0, 1]);
            grid on;
        end
    catch
        text(0.5, 0.5, 'H_GVAX_recruit data unavailable', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center');
    end
    
    % Panel 2b: H_GVAX_mature Hill function
    nexttile; hold on; box on;
    try
        h_mature_ctrl = select(control_result, {'Name', 'H_GVAX_mature'});
        h_mature_gvax = select(gvax_result, {'Name', 'H_GVAX_mature'});
        if ~isempty(h_mature_ctrl) && ~isempty(h_mature_gvax)
            plot(h_mature_ctrl.Time, h_mature_ctrl.Data, 'k--', 'LineWidth', 2);
            plot(h_mature_gvax.Time, h_mature_gvax.Data, 'r-', 'LineWidth', 2);
            xlabel('Time (days)'); ylabel('H_{GVAX,mature} (0-1)');
            title('H_{GVAX,mature}');
            legend('Control', 'GVAX', 'Location', 'best');
            ylim([0, 1]);
            grid on;
        end
    catch
        text(0.5, 0.5, 'H_GVAX_mature data unavailable', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center');
    end
    
    % % % Panel 3: IL-12 Hill function (H_IL12 - promotes APC maturation)
    % % nexttile; hold on; box on;
    % % try
    % %     h_il12_ctrl = select(control_result, {'Name', 'H_IL12'});
    % %     h_il12_gvax = select(gvax_result, {'Name', 'H_IL12'});
        
    % %     if ~isempty(h_il12_ctrl) && ~isempty(h_il12_gvax)
    % %         plot(h_il12_ctrl.Time, h_il12_ctrl.Data, 'k--', 'LineWidth', 2);
    % %         plot(h_il12_gvax.Time, h_il12_gvax.Data, 'r-', 'LineWidth', 2);
    % %         xlabel('Time (days)'); ylabel('H_{IL12} (0-1)');
    % %         title('H_{IL12}');
    % %         legend('Control', 'GVAX', 'Location', 'best');
    % %         ylim([0, 1]);
    % %         grid on;
    % %     else
    % %         text(0.5, 0.5, 'H_IL12 data unavailable', 'Units', 'normalized', ...
    % %              'HorizontalAlignment', 'center');
    % %     end
    % % catch
    % %     text(0.5, 0.5, 'IL-12 Hill function unavailable', 'Units', 'normalized', ...
    % %          'HorizontalAlignment', 'center');
    % % end
    
    % % % Panel 4: IL-10 Hill function (1-H_IL10 - inhibits APC maturation)
    % % nexttile; hold on; box on;
    % % try
    % %     h_il10_ctrl = select(control_result, {'Name', 'H_IL10'});
    % %     h_il10_gvax = select(gvax_result, {'Name', 'H_IL10'});
        
    % %     if ~isempty(h_il10_ctrl) && ~isempty(h_il10_gvax)
    % %         % Plot 1-H_IL10 since the reaction uses (1-H_IL10)
    % %         plot(h_il10_ctrl.Time, 1-h_il10_ctrl.Data, 'k--', 'LineWidth', 2);
    % %         plot(h_il10_gvax.Time, 1-h_il10_gvax.Data, 'r-', 'LineWidth', 2);
    % %         xlabel('Time (days)'); ylabel('1-H_{IL10} (0-1)');
    % %         title('1-H_{IL10}');
    % %         legend('Control', 'GVAX', 'Location', 'best');
    % %         ylim([0, 1]);
    % %         grid on;
    % %     else
    % %         text(0.5, 0.5, 'H_IL10 data unavailable', 'Units', 'normalized', ...
    % %              'HorizontalAlignment', 'center');
    % %     end
    % % catch
    % %     text(0.5, 0.5, 'IL-10 Hill function unavailable', 'Units', 'normalized', ...
    % %          'HorizontalAlignment', 'center');
    % % end
    
    % Panel 5: Mature APCs in tumor
    % nexttile; hold on; box on;
    % try
    %     mapc_ctrl = select(control_result, {'Name', 'mAPC', 'Type', 'species', 'Compartment', 'V_T'});
    %     mapc_gvax = select(gvax_result, {'Name', 'mAPC', 'Type', 'species', 'Compartment', 'V_T'});
        
    %     if ~isempty(mapc_ctrl) && ~isempty(mapc_gvax)
    %         plot(mapc_ctrl.Time, mapc_ctrl.Data, 'k--', 'LineWidth', 2);
    %         plot(mapc_gvax.Time, mapc_gvax.Data, 'r-', 'LineWidth', 2);
    %         xlabel('Time (days)'); ylabel('Mature APCs (V_T)');
    %         title('mAPC (V_T)');
    %         legend('Control', 'GVAX', 'Location', 'best');
    %         set(gca, 'YScale', 'log');
    %         grid on;
    %     else
    %         text(0.5, 0.5, 'mAPC data unavailable', 'Units', 'normalized', ...
    %              'HorizontalAlignment', 'center');
    %     end
    % catch
    %     text(0.5, 0.5, 'APC data unavailable', 'Units', 'normalized', ...
    %          'HorizontalAlignment', 'center');
    % end
    
    % % Panel 6: mAPC in lymph node
    % nexttile; hold on; box on;
    % try
    %     mapc_ln_ctrl = select(control_result, {'Name', 'mAPC', 'Type', 'species', 'Compartment', 'V_LN'});
    %     mapc_ln_gvax = select(gvax_result, {'Name', 'mAPC', 'Type', 'species', 'Compartment', 'V_LN'});
        
    %     if ~isempty(mapc_ln_ctrl) && ~isempty(mapc_ln_gvax)
    %         plot(mapc_ln_ctrl.Time, mapc_ln_ctrl.Data, 'k--', 'LineWidth', 2);
    %         plot(mapc_ln_gvax.Time, mapc_ln_gvax.Data, 'r-', 'LineWidth', 2);
    %         xlabel('Time (days)'); ylabel('Mature APCs (V_LN)');
    %         title('mAPC (V_{LN})');
    %         legend('Control', 'GVAX', 'Location', 'best');
    %         set(gca, 'YScale', 'log');
    %         grid on;
    %     else
    %         text(0.5, 0.5, 'LN mAPC data unavailable', 'Units', 'normalized', ...
    %              'HorizontalAlignment', 'center');
    %     end
    % catch
    %     text(0.5, 0.5, 'LN APC data unavailable', 'Units', 'normalized', ...
    %          'HorizontalAlignment', 'center');
    % end
    
    % % Panel 7: T cell proliferation in LN
    nexttile; hold on; box on;
        tcell_ln_ctrl = select(control_result, {'Name', 'CD8', 'Type', 'species', 'Compartment', 'V_LN'});
        tcell_ln_gvax = select(gvax_result, {'Name', 'CD8', 'Type', 'species', 'Compartment', 'V_LN'});
        
        if ~isempty(tcell_ln_ctrl) && ~isempty(tcell_ln_gvax)
            plot(tcell_ln_ctrl.Time, tcell_ln_ctrl.Data, 'k--', 'LineWidth', 2);
            plot(tcell_ln_gvax.Time, tcell_ln_gvax.Data, 'r-', 'LineWidth', 2);
            xlabel('Time (days)'); ylabel(['CD8' ' Cells (V_LN)']);
            title('CD8 (V_{LN})');
            legend('Control', 'GVAX', 'Location', 'best');
            set(gca, 'YScale', 'log');
            grid on;

        end
    
    % Panel: H_APC Hill function
    nexttile; hold on; box on;
    try
        h_apc_ctrl = select(control_result, {'Name', 'H_APC'});
        h_apc_gvax = select(gvax_result, {'Name', 'H_APC'});
        
        if ~isempty(h_apc_ctrl) && ~isempty(h_apc_gvax)
            plot(h_apc_ctrl.Time, h_apc_ctrl.Data, 'k--', 'LineWidth', 2);
            plot(h_apc_gvax.Time, h_apc_gvax.Data, 'r-', 'LineWidth', 2);
            xlabel('Time (days)'); ylabel('H_{APC}');
            title('H_{APC}');
            legend('Control', 'GVAX', 'Location', 'best');
            grid on;
        else
            text(0.5, 0.5, 'H_APC data unavailable', 'Units', 'normalized', ...
                 'HorizontalAlignment', 'center');
        end
    catch
        text(0.5, 0.5, 'H_APC data unavailable', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center');
    end
    
    % Panel: H_P1 Hill function
    nexttile; hold on; box on;
    try
        h_p1_ctrl = select(control_result, {'Name', 'H_P1'});
        h_p1_gvax = select(gvax_result, {'Name', 'H_P1'});
        
        if ~isempty(h_p1_ctrl) && ~isempty(h_p1_gvax)
            plot(h_p1_ctrl.Time, h_p1_ctrl.Data, 'k--', 'LineWidth', 2);
            plot(h_p1_gvax.Time, h_p1_gvax.Data, 'r-', 'LineWidth', 2);
            xlabel('Time (days)'); ylabel('H_{P1}');
            title('H_{P1}');
            legend('Control', 'GVAX', 'Location', 'best');
            grid on;
        else
            text(0.5, 0.5, 'H_P1 data unavailable', 'Units', 'normalized', ...
                 'HorizontalAlignment', 'center');
        end
    catch
        text(0.5, 0.5, 'H_P1 data unavailable', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center');
    end
    
    % % Panel 8: CD8 T cells in central compartment
    % nexttile; hold on; box on;
    % try
    %     tcell_c_ctrl = select(control_result, {'Name', 'CD8', 'Type', 'species', 'Compartment', 'V_C'});
    %     tcell_c_gvax = select(gvax_result, {'Name', 'CD8', 'Type', 'species', 'Compartment', 'V_C'});
        
    %     if ~isempty(tcell_c_ctrl) && ~isempty(tcell_c_gvax)
    %         plot(tcell_c_ctrl.Time, tcell_c_ctrl.Data, 'k--', 'LineWidth', 2);
    %         plot(tcell_c_gvax.Time, tcell_c_gvax.Data, 'r-', 'LineWidth', 2);
    %         xlabel('Time (days)'); ylabel('CD8 Cells (V_C)');
    %         title('CD8 (V_C)');
    %         legend('Control', 'GVAX', 'Location', 'best');
    %         set(gca, 'YScale', 'log');
    %         grid on;
    %     else
    %         text(0.5, 0.5, 'T cell V_C data unavailable', 'Units', 'normalized', ...
    %              'HorizontalAlignment', 'center');
    %     end
    % catch
    %     text(0.5, 0.5, 'T cell V_C data unavailable', 'Units', 'normalized', ...
    %          'HorizontalAlignment', 'center');
    % end
    
    % Panel 9: CD8 T cells in tumor
    % nexttile; hold on; box on;
    % try
    %     tcell_t_ctrl = select(control_result, {'Name', 'CD8', 'Type', 'species', 'Compartment', 'V_T'});
    %     tcell_t_gvax = select(gvax_result, {'Name', 'CD8', 'Type', 'species', 'Compartment', 'V_T'});
        
    %     if ~isempty(tcell_t_ctrl) && ~isempty(tcell_t_gvax)
    %         plot(tcell_t_ctrl.Time, tcell_t_ctrl.Data, 'k--', 'LineWidth', 2);
    %         plot(tcell_t_gvax.Time, tcell_t_gvax.Data, 'r-', 'LineWidth', 2);
    %         xlabel('Time (days)'); ylabel('CD8 Cells (V_T)');
    %         title('CD8 (V_T}');
    %         legend('Control', 'GVAX', 'Location', 'best');
    %         set(gca, 'YScale', 'log');
    %         grid on;
    %     else
    %         text(0.5, 0.5, 'T cell V_T data unavailable', 'Units', 'normalized', ...
    %              'HorizontalAlignment', 'center');
    %     end
    % catch
    %     text(0.5, 0.5, 'T cell V_T data unavailable', 'Units', 'normalized', ...
    %          'HorizontalAlignment', 'center');
    % end
    
    % Panel 10: Exhausted CD8 T cells in tumor
    nexttile; hold on; box on;
    try
        texh_t_ctrl = select(control_result, {'Name', 'CD8_exh', 'Type', 'species', 'Compartment', 'V_T'});
        texh_t_gvax = select(gvax_result, {'Name', 'CD8_exh', 'Type', 'species', 'Compartment', 'V_T'});
        
        if ~isempty(texh_t_ctrl) && ~isempty(texh_t_gvax)
            plot(texh_t_ctrl.Time, texh_t_ctrl.Data, 'k--', 'LineWidth', 2);
            plot(texh_t_gvax.Time, texh_t_gvax.Data, 'r-', 'LineWidth', 2);
            xlabel('Time (days)'); ylabel('Exhausted CD8 (V_T)');
            title('CD8_{exh} (V_T)');
            legend('Control', 'GVAX', 'Location', 'best');
            set(gca, 'YScale', 'log');
            grid on;
        else
            text(0.5, 0.5, 'Exhausted T cell data unavailable', 'Units', 'normalized', ...
                 'HorizontalAlignment', 'center');
        end
    catch
        text(0.5, 0.5, 'Exhausted T cell data unavailable', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center');
    end
            
    % Panel 11: Tregs in tumor
    nexttile; hold on; box on;
    try
        treg_t_ctrl = select(control_result, {'Name', 'Treg', 'Type', 'species', 'Compartment', 'V_T'});
        treg_t_gvax = select(gvax_result, {'Name', 'Treg', 'Type', 'species', 'Compartment', 'V_T'});
        
        if ~isempty(treg_t_ctrl) && ~isempty(treg_t_gvax)
            plot(treg_t_ctrl.Time, treg_t_ctrl.Data, 'k--', 'LineWidth', 2);
            plot(treg_t_gvax.Time, treg_t_gvax.Data, 'r-', 'LineWidth', 2);
            xlabel('Time (days)'); ylabel('Tregs (V_T)');
            title('Treg (V_T)');
            legend('Control', 'GVAX', 'Location', 'best');
            set(gca, 'YScale', 'log');
            grid on;
        else
            text(0.5, 0.5, 'Treg data unavailable', 'Units', 'normalized', ...
                 'HorizontalAlignment', 'center');
        end
    catch
        text(0.5, 0.5, 'Treg data unavailable', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center');
    end
            
    % Panel 12: Th cells in tumor
    nexttile; hold on; box on;
    try
        th_t_ctrl = select(control_result, {'Name', 'Th', 'Type', 'species', 'Compartment', 'V_T'});
        th_t_gvax = select(gvax_result, {'Name', 'Th', 'Type', 'species', 'Compartment', 'V_T'});
        
        if ~isempty(th_t_ctrl) && ~isempty(th_t_gvax)
            plot(th_t_ctrl.Time, th_t_ctrl.Data, 'k--', 'LineWidth', 2);
            plot(th_t_gvax.Time, th_t_gvax.Data, 'r-', 'LineWidth', 2);
            xlabel('Time (days)'); ylabel('Th Cells (V_T)');
            title('Th (V_T)');
            legend('Control', 'GVAX', 'Location', 'best');
            set(gca, 'YScale', 'log');
            grid on;
        else
            text(0.5, 0.5, 'Th cell data unavailable', 'Units', 'normalized', ...
                 'HorizontalAlignment', 'center');
        end
    catch
        text(0.5, 0.5, 'Th cell data unavailable', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center');
    end
    
    % Panel 13: Total tumor burden
    % nexttile; hold on; box on;
    % try
    %     tumor_ctrl = select(control_result, {'Name', 'C_total'});
    %     tumor_gvax = select(gvax_result, {'Name', 'C_total'});
        
    %     if ~isempty(tumor_ctrl) && ~isempty(tumor_gvax)
    %         plot(tumor_ctrl.Time, tumor_ctrl.Data, 'k--', 'LineWidth', 2);
    %         plot(tumor_gvax.Time, tumor_gvax.Data, 'r-', 'LineWidth', 2);
    %         xlabel('Time (days)'); ylabel('Total Tumor Cells');
    %         title('C_{total}');
    %         legend('Control', 'GVAX', 'Location', 'best');
    %         set(gca, 'YScale', 'log');
    %         grid on;
    %     else
    %         text(0.5, 0.5, 'Tumor data unavailable', 'Units', 'normalized', ...
    %              'HorizontalAlignment', 'center');
    %     end
    % catch
    %     text(0.5, 0.5, 'Tumor data unavailable', 'Units', 'normalized', ...
    %          'HorizontalAlignment', 'center');
    % end
    
    % Panel 14: N_aT parameter (T cell proliferation generations)
    nexttile; hold on; box on;
    try
        nat_ctrl = select(control_result, {'Name', 'N_aT'});
        nat_gvax = select(gvax_result, {'Name', 'N_aT'});
        
        if ~isempty(nat_ctrl) && ~isempty(nat_gvax)
            plot(nat_ctrl.Time, nat_ctrl.Data, 'k--', 'LineWidth', 2);
            plot(nat_gvax.Time, nat_gvax.Data, 'r-', 'LineWidth', 2);
            xlabel('Time (days)'); ylabel('N_{aT} (generations)');
            title('N_{aT}');
            legend('Control', 'GVAX', 'Location', 'best');
            grid on;
        else
            text(0.5, 0.5, 'N_aT data unavailable', 'Units', 'normalized', ...
                 'HorizontalAlignment', 'center');
        end
    catch
        text(0.5, 0.5, 'N_aT data unavailable', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center');
    end
    
    % Panel 15: IL2 in lymph node
    nexttile; hold on; box on;
    try
        il2_ctrl = select(control_result, {'Name', 'IL2', 'Type', 'species', 'Compartment', 'V_LN'});
        il2_gvax = select(gvax_result, {'Name', 'IL2', 'Type', 'species', 'Compartment', 'V_LN'});
        
        if ~isempty(il2_ctrl) && ~isempty(il2_gvax)
            plot(il2_ctrl.Time, il2_ctrl.Data, 'k--', 'LineWidth', 2);
            plot(il2_gvax.Time, il2_gvax.Data, 'r-', 'LineWidth', 2);
            xlabel('Time (days)'); ylabel('IL-2 (V_LN)');
            title('IL2 (V_{LN})');
            legend('Control', 'GVAX', 'Location', 'best');
            set(gca, 'YScale', 'log');
            grid on;
        else
            text(0.5, 0.5, 'IL2 V_LN data unavailable', 'Units', 'normalized', ...
                 'HorizontalAlignment', 'center');
        end
    catch
        text(0.5, 0.5, 'IL2 V_LN data unavailable', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center');
    end
    
    % Panel: Activated CD8 T cells in lymph node
    nexttile; hold on; box on;
    try
        acd8_ln_ctrl = select(control_result, {'Name', 'aCD8', 'Type', 'species', 'Compartment', 'V_LN'});
        acd8_ln_gvax = select(gvax_result, {'Name', 'aCD8', 'Type', 'species', 'Compartment', 'V_LN'});
        
        if ~isempty(acd8_ln_ctrl) && ~isempty(acd8_ln_gvax)
            plot(acd8_ln_ctrl.Time, acd8_ln_ctrl.Data, 'k--', 'LineWidth', 2);
            plot(acd8_ln_gvax.Time, acd8_ln_gvax.Data, 'r-', 'LineWidth', 2);
            xlabel('Time (days)'); ylabel('Activated CD8 (V_LN)');
            title('aCD8 (V_{LN})');
            legend('Control', 'GVAX', 'Location', 'best');
            set(gca, 'YScale', 'log');
            grid on;
        else
            text(0.5, 0.5, 'Activated CD8 LN data unavailable', 'Units', 'normalized', ...
                 'HorizontalAlignment', 'center');
        end
    catch
        text(0.5, 0.5, 'Activated CD8 LN data unavailable', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center');
    end
    
    % Panel: T cell activation rate in LN
    nexttile; hold on; box on;
    try
        % Calculate T cell activation rate: k_nCD8_act * H_APC * H_antigen * V_LN.nCD8 * n_clones_tum
        
        k_nCD8_act = sbioselect(model, 'Name', 'k_CD8_act'); % Use first match
        n_clones_tum = sbioselect(model, 'Name', 'n_CD8_clones'); % Use first match
        
        if ~isempty(k_nCD8_act) && ~isempty(n_clones_tum)
            k_act_val = k_nCD8_act.Value;
            n_clones_val = n_clones_tum.Value;
            
            % Get required data for control
            h_apc_ctrl = select(control_result, {'Name', 'H_APC'});
            h_p1_ctrl = select(control_result, {'Name', 'H_P1'}); % H_antigen
            nt_ctrl = select(control_result, {'Name', 'nCD8', 'Type', 'species', 'Compartment', 'V_LN'});
            
            % Get required data for GVAX
            h_apc_gvax = select(gvax_result, {'Name', 'H_APC'});
            h_p1_gvax = select(gvax_result, {'Name', 'H_P1'}); % H_antigen
            nt_gvax = select(gvax_result, {'Name', 'nCD8', 'Type', 'species', 'Compartment', 'V_LN'});
            
            % Calculate and plot activation rates
            if ~isempty(h_apc_ctrl) && ~isempty(h_p1_ctrl) && ~isempty(nt_ctrl)
                activation_rate_ctrl = k_act_val * h_apc_ctrl.Data .* h_p1_ctrl.Data .* nt_ctrl.Data * n_clones_val;
                plot(h_apc_ctrl.Time, activation_rate_ctrl, 'k--', 'LineWidth', 2, 'DisplayName', 'Control');
            end
            
            if ~isempty(h_apc_gvax) && ~isempty(h_p1_gvax) && ~isempty(nt_gvax)
                activation_rate_gvax = k_act_val * h_apc_gvax.Data .* h_p1_gvax.Data .* nt_gvax.Data * n_clones_val;
                plot(h_apc_gvax.Time, activation_rate_gvax, 'r-', 'LineWidth', 2, 'DisplayName', 'GVAX');
            end
            
            xlabel('Time (days)'); ylabel('Activation Rate (cells/day)');
            title('nCD8 → aCD8: k_{CD8,act} × H_{APC} × H_{P1} × nCD8 × n_{clones}');
            legend('Location', 'best');
            set(gca, 'YScale', 'log');
            grid on;
        else
            text(0.5, 0.5, 'Rate parameters unavailable', 'Units', 'normalized', ...
                 'HorizontalAlignment', 'center');
        end
        
    catch
        text(0.5, 0.5, 'Activation rate data unavailable', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center');
    end
    
    % Panel: T cell proliferation rate in LN
    nexttile; hold on; box on;
    try
        % Calculate T cell proliferation rate: k_CD8_pro/N_aT * V_LN.aCD8
        % Get rate constant from model
        k_CD8_pro = sbioselect(model, 'Name', 'k_CD8_pro');
        
        if ~isempty(k_CD8_pro)
            k_pro_val = k_CD8_pro.Value;
            
            n_at_ctrl = select(control_result, {'Name', 'N_aT'});
            at_ctrl = select(control_result, {'Name', 'aCD8', 'Type', 'species', 'Compartment', 'V_LN'});
            
            n_at_gvax = select(gvax_result, {'Name', 'N_aT'});
            at_gvax = select(gvax_result, {'Name', 'aCD8', 'Type', 'species', 'Compartment', 'V_LN'});
            
            % Calculate and plot proliferation rates
            if ~isempty(n_at_ctrl) && ~isempty(at_ctrl)
                proliferation_rate_ctrl = k_pro_val * (1 ./ n_at_ctrl.Data) .* at_ctrl.Data;
                plot(n_at_ctrl.Time, proliferation_rate_ctrl, 'k--', 'LineWidth', 2, 'DisplayName', 'Control');
            end
            
            if ~isempty(n_at_gvax) && ~isempty(at_gvax)
                proliferation_rate_gvax = k_pro_val * (1 ./ n_at_gvax.Data) .* at_gvax.Data;
                plot(n_at_gvax.Time, proliferation_rate_gvax, 'r-', 'LineWidth', 2, 'DisplayName', 'GVAX');
            end
            
            xlabel('Time (days)'); ylabel('Proliferation Rate (cells/day)');
            title('aCD8 → 2×aCD8: k_{CD8,pro} / N_{aT} × aCD8');
            legend('Location', 'best');
            set(gca, 'YScale', 'log');
            grid on;
        else
            text(0.5, 0.5, 'Rate constant k_CD8_pro unavailable', 'Units', 'normalized', ...
                 'HorizontalAlignment', 'center');
        end
        
    catch
        text(0.5, 0.5, 'Reaction rate data unavailable', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center');
    end
    
    % Panel: Net T cell rate (activation - proliferation)
    nexttile; hold on; box on;
    try
        % Calculate net rate: activation rate - proliferation rate
        k_nCD8_act = sbioselect(model, 'Name', 'k_CD8_act');
        n_clones_tum = sbioselect(model, 'Name', 'n_CD8_clones');
        k_CD8_pro = sbioselect(model, 'Name', 'k_CD8_pro');
        
        if ~isempty(k_nCD8_act) && ~isempty(n_clones_tum) && ~isempty(k_CD8_pro)
            k_act_val = k_nCD8_act.Value;
            n_clones_val = n_clones_tum.Value;
            k_pro_val = k_CD8_pro.Value;
            
            % Get required data for control
            h_apc_ctrl = select(control_result, {'Name', 'H_APC'});
            h_p1_ctrl = select(control_result, {'Name', 'H_P1'});
            nt_ctrl = select(control_result, {'Name', 'nCD8', 'Type', 'species', 'Compartment', 'V_LN'});
            at_ctrl = select(control_result, {'Name', 'aCD8', 'Type', 'species', 'Compartment', 'V_LN'});
            n_at_ctrl = select(control_result, {'Name', 'N_aT'});
            
            % Get required data for GVAX
            h_apc_gvax = select(gvax_result, {'Name', 'H_APC'});
            h_p1_gvax = select(gvax_result, {'Name', 'H_P1'});
            nt_gvax = select(gvax_result, {'Name', 'nCD8', 'Type', 'species', 'Compartment', 'V_LN'});
            at_gvax = select(gvax_result, {'Name', 'aCD8', 'Type', 'species', 'Compartment', 'V_LN'});
            n_at_gvax = select(gvax_result, {'Name', 'N_aT'});
            
            % Calculate and plot net rates
            if ~isempty(h_apc_ctrl) && ~isempty(h_p1_ctrl) && ~isempty(nt_ctrl) && ~isempty(at_ctrl) && ~isempty(n_at_ctrl)
                activation_rate_ctrl = k_act_val * h_apc_ctrl.Data .* h_p1_ctrl.Data .* nt_ctrl.Data * n_clones_val;
                proliferation_rate_ctrl = k_pro_val * (1 ./ n_at_ctrl.Data) .* at_ctrl.Data;
                net_rate_ctrl = activation_rate_ctrl - proliferation_rate_ctrl;
                plot(h_apc_ctrl.Time, net_rate_ctrl, 'k--', 'LineWidth', 2, 'DisplayName', 'Control');
            end
            
            if ~isempty(h_apc_gvax) && ~isempty(h_p1_gvax) && ~isempty(nt_gvax) && ~isempty(at_gvax) && ~isempty(n_at_gvax)
                activation_rate_gvax = k_act_val * h_apc_gvax.Data .* h_p1_gvax.Data .* nt_gvax.Data * n_clones_val;
                proliferation_rate_gvax = k_pro_val * (1 ./ n_at_gvax.Data) .* at_gvax.Data;
                net_rate_gvax = activation_rate_gvax - proliferation_rate_gvax;
                plot(h_apc_gvax.Time, net_rate_gvax, 'r-', 'LineWidth', 2, 'DisplayName', 'GVAX');
            end
            
            xlabel('Time (days)'); ylabel('Net Rate (cells/day)');
            title('Net T Cell Rate (Activation - Proliferation)');
            legend('Location', 'best');
            grid on;
        else
            text(0.5, 0.5, 'Rate parameters unavailable', 'Units', 'normalized', ...
                 'HorizontalAlignment', 'center');
        end
        
    catch
        text(0.5, 0.5, 'Net rate calculation failed', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center');
    end
    
    sgtitle('GVAX Immune Cascade: APC → T Cell → Tumor Killing', 'FontSize', 16, 'FontWeight', 'bold');
    
else
    fprintf('⚠️ Skipping cascade plots - insufficient results data\n');
end

%% Generate Parameter Sweep Heatmap
% if all(~cellfun(@isempty, results_params))
%     fprintf('Generating parameter sensitivity heatmap...\n');
    
%     % Extract tumor growth inhibition at day 50
%     tgi_matrix = zeros(length(emax_values), length(ec50_values));
    
%     idx = 1;
%     for e = 1:length(emax_values)
%         for c = 1:length(ec50_values)
%             if ~isempty(results_params{idx})
%                 try
%                     tumor_data = select(results_params{idx}, {'Name', 'C_total'});
%                     if ~isempty(tumor_data)
%                         % Find closest time to day 50
%                         [~, day50_idx] = min(abs(tumor_data.Time - 50));
%                         tumor_day50 = tumor_data.Data(day50_idx);
%                         initial_tumor = tumor_data.Data(1);
                        
%                         % Calculate tumor growth inhibition percentage
%                         tgi = (1 - tumor_day50/initial_tumor) * 100;
%                         tgi_matrix(e, c) = tgi;
%                     end
%                 catch
%                     tgi_matrix(e, c) = NaN;
%                 end
%             else
%                 tgi_matrix(e, c) = NaN;
%             end
%             idx = idx + 1;
%         end
%     end
    
%     % Create heatmap
%     figure('Position', [100, 100, 800, 600]);
%     imagesc(ec50_values, emax_values, tgi_matrix);
%     colorbar;
%     xlabel('EC50 (GVAX Sensitivity)');
%     ylabel('Emax (Maximum APC Boost)');
%     title('GVAX Parameter Sensitivity: Tumor Growth Inhibition at Day 50 (%)');
    
%     % Add text annotations
%     for e = 1:length(emax_values)
%         for c = 1:length(ec50_values)
%             if ~isnan(tgi_matrix(e, c))
%                 text(ec50_values(c), emax_values(e), sprintf('%.1f%%', tgi_matrix(e, c)), ...
%                      'HorizontalAlignment', 'center', 'Color', 'white', 'FontWeight', 'bold');
%             end
%         end
%     end
    
%     colormap('hot');
%     set(gca, 'YDir', 'normal');
% end
