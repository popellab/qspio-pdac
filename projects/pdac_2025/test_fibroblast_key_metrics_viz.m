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

% Check if we have results (support both 'results' and 'result' variable names)
if exist('results', 'var')
    result = results;  % Use results from test_fibroblast_module.m
elseif exist('result', 'var')
    % result already exists, use it
else
    error('❌ Need simulation result in variable "results" or "result"\n   Run test_fibroblast_module.m first');
end

if ~isempty(result)

    fprintf('Generating key metrics visualization...\n');

    % Create figure for key metrics
    figure('Position', [100, 100, 1800, 1000]);

    % Create 4x4 tiled layout (16 panels)
    tiledlayout(4, 4, 'TileSpacing', 'compact', 'Padding', 'compact');

    % Define color
    plot_color = [0.8, 0.2, 0.2];   % Red for realistic PSCs

    %% Panel 1: qPSC (Quiescent PSCs)
    nexttile; hold on; box on;
    try
        qPSC = select(result, {'Name', 'qPSC', 'Type', 'species'});

        if ~isempty(qPSC)
            plot(qPSC.Time, qPSC.Data, '-', 'Color', plot_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('qPSC (cells)');
            title('1. Quiescent PSCs', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;

            % Show initial and final
            text(0.98, 0.98, sprintf('Initial: %.1e\nDay 90: %.1e', ...
                qPSC.Data(1), qPSC.Data(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'qPSC data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 2: aPSC (Activated PSCs / CAFs)
    nexttile; hold on; box on;
    try
        aPSC = select(result, {'Name', 'aPSC', 'Type', 'species'});

        if ~isempty(aPSC)
            plot(aPSC.Time, aPSC.Data, '-', 'Color', plot_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('aPSC (cells)');
            title('2. Activated PSCs (CAFs)', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;

            % Show values
            text(0.98, 0.98, sprintf('Initial: %.1e\nDay 90: %.1e', ...
                aPSC.Data(1), aPSC.Data(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'aPSC data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 3: aPSC/Cancer Ratio (PDAC Hallmark)
    nexttile; hold on; box on;
    try
        aPSC = select(result, {'Name', 'aPSC'});
        C1 = select(result, {'Name', 'C1'});

        if ~isempty(aPSC) && ~isempty(C1)
            ratio = aPSC.Data ./ C1.Data;

            plot(aPSC.Time, ratio, '-', 'Color', plot_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('aPSC/Cancer');
            title('3. CAF Density (aPSC/Cancer)', 'FontWeight', 'bold');
            grid on;

            % Show day 90 value and clinical range
            text(0.98, 0.98, sprintf('Day 90: %.3f\nClinical: 0.1-3.0', ratio(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'Ratio data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 4: aPSC Activation Fraction
    nexttile; hold on; box on;
    try
        qPSC = select(result, {'Name', 'qPSC'});
        aPSC = select(result, {'Name', 'aPSC'});

        if ~isempty(qPSC) && ~isempty(aPSC)
            frac = aPSC.Data ./ (qPSC.Data + aPSC.Data + 1);

            plot(qPSC.Time, frac*100, '-', 'Color', plot_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('aPSC Fraction (%)');
            title('4. PSC Activation State', 'FontWeight', 'bold');
            grid on;

            text(0.98, 0.98, sprintf('Initial: %.1f%%\nDay 90: %.1f%%', ...
                frac(1)*100, frac(end)*100), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'Activation fraction unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 5: PDGF (PSC Activator)
    nexttile; hold on; box on;
    try
        PDGF = select(result, {'Name', 'PDGF'});

        if ~isempty(PDGF)
            plot(PDGF.Time, PDGF.Data, '-', 'Color', plot_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('PDGF (nM)');
            title('5. PDGF (Cancer → PSC)', 'FontWeight', 'bold');
            grid on;

            text(0.98, 0.98, sprintf('Day 90: %.3f nM', PDGF.Data(end)), ...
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
        TGFb = select(result, {'Name', 'TGFb', 'Compartment', 'V_T'});

        if ~isempty(TGFb)
            plot(TGFb.Time, TGFb.Data, '-', 'Color', plot_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('TGF-\beta (nM)');
            title('6. TGF-\beta (Multi-source)', 'FontWeight', 'bold');
            grid on;

            text(0.98, 0.98, sprintf('Day 90: %.3f nM', TGFb.Data(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'TGF-\beta data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 7: ECM Density
    nexttile; hold on; box on;
    try
        ECM = select(result, {'Name', 'ECM', 'Compartment', 'V_T'});

        if ~isempty(ECM)
            plot(ECM.Time, ECM.Data, '-', 'Color', plot_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('ECM (nmol)');
            title('7. ECM Accumulation', 'FontWeight', 'bold');
            grid on;

            text(0.98, 0.98, sprintf('Initial: %.2e\nDay 90: %.2e', ...
                ECM.Data(1), ECM.Data(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'ECM data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 8: ECM_level (Concentration)
    nexttile; hold on; box on;
    try
        ECM_level = select(result, {'Name', 'ECM_level'});

        if ~isempty(ECM_level)
            plot(ECM_level.Time, ECM_level.Data, '-', 'Color', plot_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('ECM Concentration');
            title('8. ECM Level (normalized)', 'FontWeight', 'bold');
            grid on;

            text(0.98, 0.98, sprintf('Day 90: %.3f', ECM_level.Data(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'ECM_level data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 9: CXCL12 (T Cell Exclusion Chemokine)
    nexttile; hold on; box on;
    try
        CXCL12 = select(result, {'Name', 'CXCL12'});

        if ~isempty(CXCL12)
            plot(CXCL12.Time, CXCL12.Data, '-', 'Color', plot_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('CXCL12 (nM)');
            title('9. CXCL12 (aPSC \rightarrow T exclusion)', 'FontWeight', 'bold');
            grid on;

            text(0.98, 0.98, sprintf('Initial: %.3f nM\nDay 90: %.3f nM', ...
                CXCL12.Data(1), CXCL12.Data(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'CXCL12 data unavailable\n(Module not enhanced?)', 'Units', 'normalized', ...
            'HorizontalAlignment', 'center');
    end

    %% Panel 10: IL-6 (Myeloid Recruitment)
    nexttile; hold on; box on;
    try
        IL6 = select(result, {'Name', 'IL6'});

        if ~isempty(IL6)
            plot(IL6.Time, IL6.Data, '-', 'Color', plot_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('IL-6 (nM)');
            title('10. IL-6 (aPSC \rightarrow MDSC/M2)', 'FontWeight', 'bold');
            grid on;

            text(0.98, 0.98, sprintf('Day 90: %.3f nM', IL6.Data(end)), ...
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
        CD8 = select(result, {'Name', 'CD8', 'Compartment', 'V_T'});

        if ~isempty(CD8)
            plot(CD8.Time, CD8.Data, '-', 'Color', plot_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('CD8 T Cells');
            title('11. CD8 T Cells (Tumor)', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;

            text(0.98, 0.98, sprintf('Initial: %.1e\nDay 90: %.1e', ...
                CD8.Data(1), CD8.Data(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'CD8 data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 12: CD8/Cancer Ratio (T Cell Infiltration)
    nexttile; hold on; box on;
    try
        CD8 = select(result, {'Name', 'CD8', 'Compartment', 'V_T'});
        C1 = select(result, {'Name', 'C1'});

        if ~isempty(CD8) && ~isempty(C1)
            ratio = CD8.Data ./ C1.Data;

            plot(CD8.Time, ratio, '-', 'Color', plot_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('CD8/Cancer');
            title('12. T Cell Infiltration', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;

            text(0.98, 0.98, sprintf('Initial: %.4f\nDay 90: %.4f', ratio(1), ratio(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'CD8/Cancer unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 13: MDSCs (IL-6 Effect)
    nexttile; hold on; box on;
    try
        MDSC = select(result, {'Name', 'MDSC', 'Compartment', 'V_T'});

        if ~isempty(MDSC)
            plot(MDSC.Time, MDSC.Data, '-', 'Color', plot_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('MDSCs');
            title('13. MDSCs (IL-6 enhanced)', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;

            text(0.98, 0.98, sprintf('Initial: %.2e\nDay 90: %.2e', ...
                MDSC.Data(1), MDSC.Data(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'MDSC data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 14: M2 Macrophages (IL-6 Polarization)
    nexttile; hold on; box on;
    try
        M2 = select(result, {'Name', 'Mac_M2', 'Compartment', 'V_T'});

        if ~isempty(M2)
            plot(M2.Time, M2.Data, '-', 'Color', plot_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('M2 Macrophages');
            title('14. M2 Macs (IL-6 polarized)', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;

            text(0.98, 0.98, sprintf('Initial: %.2e\nDay 90: %.2e', ...
                M2.Data(1), M2.Data(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'M2 data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 15: Tumor Volume (Stromal Contribution)
    nexttile; hold on; box on;
    try
        VT = select(result, {'Name', 'V_T'});

        if ~isempty(VT)
            plot(VT.Time, VT.Data, '-', 'Color', plot_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('Tumor Volume (mL)');
            title('15. Tumor Volume (includes stroma)', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;

            text(0.98, 0.98, sprintf('Initial: %.3f mL\nDay 90: %.3f mL', ...
                VT.Data(1), VT.Data(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'V_T data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    %% Panel 16: Cancer Cells (C1)
    nexttile; hold on; box on;
    try
        C1 = select(result, {'Name', 'C1'});

        if ~isempty(C1)
            plot(C1.Time, C1.Data, '-', 'Color', plot_color, 'LineWidth', 2);

            xlabel('Time (days)'); ylabel('Cancer Cells');
            title('16. Cancer Cell Burden', 'FontWeight', 'bold');
            set(gca, 'YScale', 'log');
            grid on;

            text(0.98, 0.98, sprintf('Initial: %.2e\nDay 90: %.2e', ...
                C1.Data(1), C1.Data(end)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
                'BackgroundColor', 'white', 'FontSize', 8);
        end
    catch
        text(0.5, 0.5, 'C1 data unavailable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    % Add overall title
    sgtitle('Enhanced Fibroblast Module: Key Metrics', 'FontSize', 16, 'FontWeight', 'bold');

else
    fprintf('⚠️ Skipping visualization - insufficient results data\n');
end

fprintf('✅ Key metrics visualization completed\n');
