%% Enhanced Fibroblast Module Key Metrics Visualization
%
% Comprehensive visualization showing PSC biology and stromal effects:
% - PSC dynamics (qPSC, aPSC activation, proliferation)
% - Growth factors (PDGF driving PSC activation)
% - ECM accumulation and T cell impact
% - Chemokine secretion (CXCL12, IL-6)
% - T cell exclusion and immunosuppression
% - Stromal-tumor composition

close all;

%% Key Metrics Visualization
fprintf('\n=== Enhanced Fibroblast Module Key Metrics Visualization ===\n');

% Check if we have results from both scenarios
if ~exist('results_scenarios', 'var') || length(results_scenarios) < 2
    error('❌ Need results_scenarios with 2 conditions (zero PSCs vs realistic PSCs)');
end

if all(~cellfun(@isempty, results_scenarios([1,2])))

    fprintf('Generating key metrics visualization...\n');

    % Create figure for key metrics
    figure('Position', [100, 100, 1800, 1000]);

    % Create 4x4 tiled layout (16 panels)
    tiledlayout(4, 4, 'TileSpacing', 'compact', 'Padding', 'compact');

    result_zero = results_scenarios{1};     % Zero initial PSCs
    result_real = results_scenarios{2};     % Realistic PSC populations

    % Define colors
    zero_color = [0.7, 0.7, 0.7];   % Gray for zero PSCs
    real_color = [0.8, 0.2, 0.2];   % Red for realistic PSCs
    benefit_color = [0.2, 0.6, 0.8]; % Blue for beneficial effects

    %% Panel 1: qPSC (Quiescent PSCs)
    nexttile; hold on; box on;
    try
        qPSC_zero = select(result_zero, {'Name', 'qPSC', 'Type', 'species'});
        qPSC_real = select(result_real, {'Name', 'qPSC', 'Type', 'species'});

        if ~isempty(qPSC_zero) && ~isempty(qPSC_real)
            plot(qPSC_zero.Time, qPSC_zero.Data, '--', 'Color', zero_color, 'LineWidth', 2);
            plot(qPSC_real.Time, qPSC_real.Data, '-', 'Color', real_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('qPSC (cells)');
            title('1. Quiescent PSCs', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;

            % Show initial and final
            text(0.98, 0.98, sprintf('Initial: %.1e\nDay 90: %.1e', ...
                qPSC_real.Data(1), qPSC_real.Data(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'qPSC data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 2: aPSC (Activated PSCs / CAFs)
    nexttile; hold on; box on;
    try
        aPSC_zero = select(result_zero, {'Name', 'aPSC', 'Type', 'species'});
        aPSC_real = select(result_real, {'Name', 'aPSC', 'Type', 'species'});

        if ~isempty(aPSC_zero) && ~isempty(aPSC_real)
            plot(aPSC_zero.Time, aPSC_zero.Data, '--', 'Color', zero_color, 'LineWidth', 2);
            plot(aPSC_real.Time, aPSC_real.Data, '-', 'Color', real_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('aPSC (cells)');
            title('2. Activated PSCs (CAFs)', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;

            % Show fold change
            fold_change = aPSC_real.Data(end) / max(aPSC_zero.Data(end), 1);
            text(0.98, 0.98, sprintf('Day 90: %.1e\n%.1fx vs zero', ...
                aPSC_real.Data(end), fold_change), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'aPSC data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 3: aPSC/Cancer Ratio (PDAC Hallmark)
    nexttile; hold on; box on;
    try
        aPSC_zero = select(result_zero, {'Name', 'aPSC'});
        aPSC_real = select(result_real, {'Name', 'aPSC'});
        C1_zero = select(result_zero, {'Name', 'C1'});
        C1_real = select(result_real, {'Name', 'C1'});

        if ~isempty(aPSC_zero) && ~isempty(aPSC_real)
            ratio_zero = aPSC_zero.Data ./ C1_zero.Data;
            ratio_real = aPSC_real.Data ./ C1_real.Data;

            plot(aPSC_zero.Time, ratio_zero, '--', 'Color', zero_color, 'LineWidth', 2);
            plot(aPSC_real.Time, ratio_real, '-', 'Color', real_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('aPSC/Cancer');
            title('3. CAF Density (aPSC/Cancer)', 'FontWeight', 'bold');
            grid on;

            % Show day 90 value and clinical range
            text(0.98, 0.98, sprintf('Day 90: %.3f\nClinical: 0.1-3.0', ratio_real(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'Ratio data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 4: aPSC Activation Fraction
    nexttile; hold on; box on;
    try
        qPSC_zero = select(result_zero, {'Name', 'qPSC'});
        qPSC_real = select(result_real, {'Name', 'qPSC'});
        aPSC_zero = select(result_zero, {'Name', 'aPSC'});
        aPSC_real = select(result_real, {'Name', 'aPSC'});

        if ~isempty(qPSC_real) && ~isempty(aPSC_real)
            frac_zero = aPSC_zero.Data ./ (qPSC_zero.Data + aPSC_zero.Data + 1);
            frac_real = aPSC_real.Data ./ (qPSC_real.Data + aPSC_real.Data + 1);

            plot(qPSC_zero.Time, frac_zero*100, '--', 'Color', zero_color, 'LineWidth', 2);
            plot(qPSC_real.Time, frac_real*100, '-', 'Color', real_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('aPSC Fraction (%)');
            title('4. PSC Activation State', 'FontWeight', 'bold');
            grid on;

            text(0.98, 0.98, sprintf('Initial: %.1f%%\nDay 90: %.1f%%', ...
                frac_real(1)*100, frac_real(end)*100), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'Activation fraction unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 5: PDGF (PSC Activator)
    nexttile; hold on; box on;
    try
        PDGF_zero = select(result_zero, {'Name', 'PDGF'});
        PDGF_real = select(result_real, {'Name', 'PDGF'});

        if ~isempty(PDGF_zero) && ~isempty(PDGF_real)
            plot(PDGF_zero.Time, PDGF_zero.Data, '--', 'Color', zero_color, 'LineWidth', 2);
            plot(PDGF_real.Time, PDGF_real.Data, '-', 'Color', real_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('PDGF (nM)');
            title('5. PDGF (Cancer → PSC)', 'FontWeight', 'bold');
            grid on;

            text(0.98, 0.98, sprintf('Day 90: %.3f nM', PDGF_real.Data(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'PDGF data unavailable\n(Module not enhanced?)', 'Units', 'normalized', ...
            'HorizontalAlignment', 'center');
    end

    %% Panel 6: TGF-β (PSC Activator & ECM Driver)
    nexttile; hold on; box on;
    try
        TGFb_zero = select(result_zero, {'Name', 'TGFb', 'Compartment', 'V_T'});
        TGFb_real = select(result_real, {'Name', 'TGFb', 'Compartment', 'V_T'});

        if ~isempty(TGFb_zero) && ~isempty(TGFb_real)
            plot(TGFb_zero.Time, TGFb_zero.Data, '--', 'Color', zero_color, 'LineWidth', 2);
            plot(TGFb_real.Time, TGFb_real.Data, '-', 'Color', real_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('TGF-\beta (nM)');
            title('6. TGF-\beta (Multi-source)', 'FontWeight', 'bold');
            grid on;

            text(0.98, 0.98, sprintf('Day 90: %.3f nM', TGFb_real.Data(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'TGF-\beta data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 7: ECM Density
    nexttile; hold on; box on;
    try
        ECM_zero = select(result_zero, {'Name', 'ECM', 'Compartment', 'V_T'});
        ECM_real = select(result_real, {'Name', 'ECM', 'Compartment', 'V_T'});

        if ~isempty(ECM_zero) && ~isempty(ECM_real)
            plot(ECM_zero.Time, ECM_zero.Data, '--', 'Color', zero_color, 'LineWidth', 2);
            plot(ECM_real.Time, ECM_real.Data, '-', 'Color', real_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('ECM (nmol)');
            title('7. ECM Accumulation', 'FontWeight', 'bold');
            grid on;

            fold_change = ECM_real.Data(end) / max(ECM_zero.Data(end), 1e-12);
            text(0.98, 0.98, sprintf('Day 90: %.2e\n%.1fx vs zero', ...
                ECM_real.Data(end), fold_change), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'ECM data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 8: ECM_level (Concentration)
    nexttile; hold on; box on;
    try
        ECM_level_zero = select(result_zero, {'Name', 'ECM_level'});
        ECM_level_real = select(result_real, {'Name', 'ECM_level'});

        if ~isempty(ECM_level_zero) && ~isempty(ECM_level_real)
            plot(ECM_level_zero.Time, ECM_level_zero.Data, '--', 'Color', zero_color, 'LineWidth', 2);
            plot(ECM_level_real.Time, ECM_level_real.Data, '-', 'Color', real_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('ECM Concentration');
            title('8. ECM Level (normalized)', 'FontWeight', 'bold');
            grid on;

            text(0.98, 0.98, sprintf('Day 90: %.3f', ECM_level_real.Data(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'ECM_level data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 9: CXCL12 (T Cell Exclusion Chemokine)
    nexttile; hold on; box on;
    try
        CXCL12_zero = select(result_zero, {'Name', 'CXCL12'});
        CXCL12_real = select(result_real, {'Name', 'CXCL12'});

        if ~isempty(CXCL12_zero) && ~isempty(CXCL12_real)
            plot(CXCL12_zero.Time, CXCL12_zero.Data, '--', 'Color', zero_color, 'LineWidth', 2);
            plot(CXCL12_real.Time, CXCL12_real.Data, '-', 'Color', real_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('CXCL12 (nM)');
            title('9. CXCL12 (aPSC \rightarrow T exclusion)', 'FontWeight', 'bold');
            grid on;

            fold_change = CXCL12_real.Data(end) / max(CXCL12_zero.Data(end), 1e-12);
            text(0.98, 0.98, sprintf('Day 90: %.3f nM\n%.1fx vs zero', ...
                CXCL12_real.Data(end), fold_change), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8, 'Color', real_color);
        end
    catch
        text(0.5, 0.5, 'CXCL12 data unavailable\n(Module not enhanced?)', 'Units', 'normalized', ...
            'HorizontalAlignment', 'center');
    end

    %% Panel 10: IL-6 (Myeloid Recruitment)
    nexttile; hold on; box on;
    try
        IL6_zero = select(result_zero, {'Name', 'IL6'});
        IL6_real = select(result_real, {'Name', 'IL6'});

        if ~isempty(IL6_zero) && ~isempty(IL6_real)
            plot(IL6_zero.Time, IL6_zero.Data, '--', 'Color', zero_color, 'LineWidth', 2);
            plot(IL6_real.Time, IL6_real.Data, '-', 'Color', real_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('IL-6 (nM)');
            title('10. IL-6 (aPSC \rightarrow MDSC/M2)', 'FontWeight', 'bold');
            grid on;

            text(0.98, 0.98, sprintf('Day 90: %.3f nM', IL6_real.Data(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'IL-6 data unavailable\n(Module not enhanced?)', 'Units', 'normalized', ...
            'HorizontalAlignment', 'center');
    end

    %% Panel 11: CD8 T Cells in Tumor
    nexttile; hold on; box on;
    try
        CD8_zero = select(result_zero, {'Name', 'CD8', 'Compartment', 'V_T'});
        CD8_real = select(result_real, {'Name', 'CD8', 'Compartment', 'V_T'});

        if ~isempty(CD8_zero) && ~isempty(CD8_real)
            plot(CD8_zero.Time, CD8_zero.Data, '--', 'Color', zero_color, 'LineWidth', 2);
            plot(CD8_real.Time, CD8_real.Data, '-', 'Color', real_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('CD8 T Cells');
            title('11. CD8 T Cells (Tumor)', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;

            % Show impact of CXCL12
            if CD8_real.Data(end) < CD8_zero.Data(end)
                text(0.98, 0.02, '⬇ CXCL12 excludes T cells', ...
                    'Units', 'normalized', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right', ...
                    'BackgroundColor', 'white', 'FontSize', 8, 'Color', real_color);
            end
        end
    catch
        text(0.5, 0.5, 'CD8 data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 12: CD8/Cancer Ratio (T Cell Infiltration)
    nexttile; hold on; box on;
    try
        CD8_zero = select(result_zero, {'Name', 'CD8', 'Compartment', 'V_T'});
        CD8_real = select(result_real, {'Name', 'CD8', 'Compartment', 'V_T'});
        C1_zero = select(result_zero, {'Name', 'C1'});
        C1_real = select(result_real, {'Name', 'C1'});

        if ~isempty(CD8_zero) && ~isempty(CD8_real)
            ratio_zero = CD8_zero.Data ./ C1_zero.Data;
            ratio_real = CD8_real.Data ./ C1_real.Data;

            plot(CD8_zero.Time, ratio_zero, '--', 'Color', zero_color, 'LineWidth', 2);
            plot(CD8_real.Time, ratio_real, '-', 'Color', real_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('CD8/Cancer');
            title('12. T Cell Infiltration', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;

            fold_change = ratio_real(end) / max(ratio_zero(end), 1e-12);
            text(0.98, 0.98, sprintf('Day 90: %.4f\n%.2fx vs zero', ratio_real(end), fold_change), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'CD8/Cancer unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 13: MDSCs (IL-6 Effect)
    nexttile; hold on; box on;
    try
        MDSC_zero = select(result_zero, {'Name', 'MDSC', 'Compartment', 'V_T'});
        MDSC_real = select(result_real, {'Name', 'MDSC', 'Compartment', 'V_T'});

        if ~isempty(MDSC_zero) && ~isempty(MDSC_real)
            plot(MDSC_zero.Time, MDSC_zero.Data, '--', 'Color', zero_color, 'LineWidth', 2);
            plot(MDSC_real.Time, MDSC_real.Data, '-', 'Color', real_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('MDSCs');
            title('13. MDSCs (IL-6 enhanced)', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;

            fold_change = MDSC_real.Data(end) / max(MDSC_zero.Data(end), 1);
            text(0.98, 0.98, sprintf('Day 90: %.2e\n%.1fx vs zero', ...
                MDSC_real.Data(end), fold_change), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'MDSC data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 14: M2 Macrophages (IL-6 Polarization)
    nexttile; hold on; box on;
    try
        M2_zero = select(result_zero, {'Name', 'Mac_M2', 'Compartment', 'V_T'});
        M2_real = select(result_real, {'Name', 'Mac_M2', 'Compartment', 'V_T'});

        if ~isempty(M2_zero) && ~isempty(M2_real)
            plot(M2_zero.Time, M2_zero.Data, '--', 'Color', zero_color, 'LineWidth', 2);
            plot(M2_real.Time, M2_real.Data, '-', 'Color', real_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('M2 Macrophages');
            title('14. M2 Macs (IL-6 polarized)', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;

            fold_change = M2_real.Data(end) / max(M2_zero.Data(end), 1);
            text(0.98, 0.98, sprintf('Day 90: %.2e\n%.1fx vs zero', ...
                M2_real.Data(end), fold_change), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'M2 data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 15: Tumor Volume (Stromal Contribution)
    nexttile; hold on; box on;
    try
        VT_zero = select(result_zero, {'Name', 'V_T'});
        VT_real = select(result_real, {'Name', 'V_T'});

        if ~isempty(VT_zero) && ~isempty(VT_real)
            plot(VT_zero.Time, VT_zero.Data, '--', 'Color', zero_color, 'LineWidth', 2, 'DisplayName', 'Zero PSCs');
            plot(VT_real.Time, VT_real.Data, '-', 'Color', real_color, 'LineWidth', 2, 'DisplayName', 'Realistic PSCs');

            xlabel('Time (days)'); ylabel('Tumor Volume (mL)');
            title('15. Tumor Volume (includes stroma)', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;
            legend('Location', 'best', 'FontSize', 7);

            fold_change = VT_real.Data(end) / VT_zero.Data(end);
            text(0.98, 0.98, sprintf('Day 90: %.3f mL\n%.2fx vs zero', ...
                VT_real.Data(end), fold_change), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'V_T data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 16: Cancer Cells (C1)
    nexttile; hold on; box on;
    try
        C1_zero = select(result_zero, {'Name', 'C1'});
        C1_real = select(result_real, {'Name', 'C1'});

        if ~isempty(C1_zero) && ~isempty(C1_real)
            plot(C1_zero.Time, C1_zero.Data, '--', 'Color', zero_color, 'LineWidth', 2, 'DisplayName', 'Zero PSCs');
            plot(C1_real.Time, C1_real.Data, '-', 'Color', real_color, 'LineWidth', 2, 'DisplayName', 'Realistic PSCs');

            xlabel('Time (days)'); ylabel('Cancer Cells');
            title('16. Cancer Cell Burden', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;
            legend('Location', 'best', 'FontSize', 7);

            % Check if stromal effects impact tumor growth
            fold_change = C1_real.Data(end) / C1_zero.Data(end);
            if fold_change > 1.1
                effect_text = sprintf('⬆ %.1fx faster (stromal support?)', fold_change);
            elseif fold_change < 0.9
                effect_text = sprintf('⬇ %.1fx slower (immune control?)', fold_change);
            else
                effect_text = sprintf('≈ %.2fx (similar)', fold_change);
            end

            text(0.98, 0.02, effect_text, ...
                'Units', 'normalized', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'C1 data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    % Add overall title
    sgtitle('Enhanced Fibroblast Module: PSC Biology and Stromal Effects', 'FontSize', 16, 'FontWeight', 'bold');

else
    fprintf('⚠️ Skipping visualization - insufficient results data\n');
end

fprintf('✅ Key metrics visualization completed\n');
