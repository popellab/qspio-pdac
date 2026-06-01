% Smoke test for IL-10 source diversification (Phase 14).
function smoke_il10_sources()
    fprintf('=== IL-10 sources smoke test ===\n');
    startup;
    fprintf('Building model...\n');
    run('immune_oncology_model_PDAC');
    fprintf('Build OK. n_species=%d n_params=%d\n', ...
        length(model.Species), length(model.Parameters));

    for nm = {'k_IL10_sec', 'k_IL10_sec_Treg', 'k_IL10_sec_MDSC'}
        p = sbioselect(model, 'Type', 'parameter', 'Name', nm{1});
        if isempty(p); error('Missing param: %s', nm{1}); end
        fprintf('  %s = %.3g %s\n', nm{1}, p.Value, p.ValueUnits);
    end

    n_sources = 0;
    for i = 1:length(model.Reactions)
        rxn = model.Reactions(i);
        if strcmp(char(rxn.Reaction), 'null -> V_T.IL10')
            n_sources = n_sources + 1;
            fprintf('  IL10 source: %s\n', rxn.ReactionRate);
        end
    end
    if n_sources ~= 3
        error('Expected 3 IL-10 sources, found %d', n_sources);
    end

    fprintf('Evolving to diagnosis (3 cm)...\n');
    t0 = tic;
    [~, success, simData] = evolve_to_diagnosis(model, ...
        'TargetDiameter', 3.0, 'EvolutionDays', 730, 'Debug', false);
    fprintf('Elapsed: %.1fs success=%d\n', toc(t0), success);
    if ~success; error('evolve_to_diagnosis FAILED'); end

    il10_idx = find(strcmpi(simData.DataNames, 'V_T.IL10') | strcmpi(simData.DataNames, 'IL10'));
    if isempty(il10_idx); error('V_T.IL10 not found'); end
    il10_traj = simData.Data(:, il10_idx);
    fprintf('V_T.IL10 trajectory: t0=%.3g, t_end=%.4g\n', il10_traj(1), il10_traj(end));
    if any(isnan(il10_traj)) || any(il10_traj < 0)
        error('V_T.IL10 has NaN or negative values');
    end
    fprintf('=== Smoke test PASSED ===\n');
end
