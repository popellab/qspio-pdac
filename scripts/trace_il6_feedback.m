% Overlay trace: how do the new IL-6 sources change the evolve-to-diagnosis
% trajectory? Compare 4 configurations:
%   A. Original (no new sources)  — k_IL6_sec_C = k_IL6_sec_TAM = 0
%   B. Baseline (prior medians, current default)
%   C. +1σ on both new sources (e^1 = 2.72× medians)
%   D. +2σ on both new sources (e^2 = 7.39× medians)
%
% Reports time-to-diagnosis (3 cm) and trajectories of key species at
% diagnosis for each config.
function trace_il6_feedback()
    fprintf('=== IL-6 feedback overlay trace ===\n');
    startup;
    fprintf('Building model...\n');
    run('immune_oncology_model_PDAC');
    fprintf('  base model: n_species=%d n_params=%d\n', ...
        length(model.Species), length(model.Parameters));

    % Param values to sweep
    base_C   = 5e-12;     % prior median for k_IL6_sec_C
    base_TAM = 1e-11;     % prior median for k_IL6_sec_TAM
    sigma    = 1.0;       % prior sigma

    configs = {
        'A_original',  0.0,             0.0;              % no new sources
        'B_baseline',  base_C,          base_TAM;         % prior median
        'C_plus1sig',  base_C*exp(1),   base_TAM*exp(1);  % +1σ
        'D_plus2sig',  base_C*exp(2),   base_TAM*exp(2);  % +2σ
    };

    fprintf('\n%-12s %-12s %-12s %-8s %-10s %-10s %-12s %-12s %-10s %-10s\n', ...
        'config', 'k_IL6_C', 'k_IL6_TAM', 't_diag', 'V_T.C1', 'V_T.IL6', 'V_T.Mac_M1', 'V_T.Mac_M2', 'V_T.MDSC', 'V_T.iCAF');
    fprintf('%s\n', repmat('-', 1, 130));

    for i = 1:size(configs,1)
        label = configs{i,1};
        kC    = configs{i,2};
        kTAM  = configs{i,3};

        % Clone and tweak params
        m = copyobj(model);
        set(sbioselect(m, 'Type', 'parameter', 'Name', 'k_IL6_sec_C'),   'Value', kC);
        set(sbioselect(m, 'Type', 'parameter', 'Name', 'k_IL6_sec_TAM'), 'Value', kTAM);

        try
            [~, success, simData] = evolve_to_diagnosis(m, ...
                'TargetDiameter', 3.0, 'EvolutionDays', 1500, 'Debug', false);
        catch ME
            fprintf('%-12s FAILED: %s\n', label, ME.message);
            continue;
        end
        if ~success
            fprintf('%-12s evolve FAILED\n', label);
            continue;
        end

        % Diagnosis time
        t_diag = simData.Time(end);

        % Species at diagnosis
        get_val = @(name) get_last(simData, name);

        fprintf('%-12s %-12.3g %-12.3g %-8.1f %-10.3g %-10.4f %-12.3g %-12.3g %-10.3g %-10.3g\n', ...
            label, kC, kTAM, t_diag, ...
            get_val('V_T.C1'), get_val('V_T.IL6'), ...
            get_val('V_T.Mac_M1'), get_val('V_T.Mac_M2'), ...
            get_val('V_T.MDSC'), get_val('V_T.iCAF'));
    end

    fprintf('\nKey thresholds:\n');
    fprintf('  evolve_to_diagnosis rejects t_diag < 120 d (sims fail)\n');
    fprintf('  IL6_50_MDSC = IL6_50_M2 = 0.015 nM (Hill EC50)\n');
    fprintf('=== trace complete ===\n');
end

function val = get_last(simData, name)
    idx = find(strcmpi(simData.DataNames, name) | strcmpi(simData.DataNames, ['V_T.' name]) | strcmpi(simData.DataNames, strrep(name, 'V_T.', '')));
    if isempty(idx)
        val = NaN; return;
    end
    val = simData.Data(end, idx(1));
end
