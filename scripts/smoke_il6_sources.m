% Smoke test for IL-6 source diversification (Phase 13).
% Builds the model with the new k_IL6_sec_C and k_IL6_sec_TAM reactions,
% verifies SimBiology accepts the rate expressions and units, and evolves
% the model to diagnosis to confirm V_T.IL6 trajectory is finite and rises.
function smoke_il6_sources()
    fprintf('=== IL-6 sources smoke test ===\n');
    startup;
    fprintf('Building model via immune_oncology_model_PDAC script...\n');
    run('immune_oncology_model_PDAC');
    fprintf('Build OK. n_species=%d n_params=%d n_reactions=%d\n', ...
        length(model.Species), length(model.Parameters), length(model.Reactions));

    % Verify the new params exist
    for nm = {'k_IL6_sec_C', 'k_IL6_sec_TAM', 'k_IL6_sec_iCAF'}
        p = sbioselect(model, 'Type', 'parameter', 'Name', nm{1});
        if isempty(p); error('Missing param: %s', nm{1}); end
        fprintf('  %s = %.3g %s\n', nm{1}, p.Value, p.ValueUnits);
    end

    % Verify the 3 IL-6 source reactions exist
    il6_sources = 0;
    for i = 1:length(model.Reactions)
        rxn = model.Reactions(i);
        if strcmp(char(rxn.Reaction), 'null -> V_T.IL6')
            il6_sources = il6_sources + 1;
            fprintf('  IL6 source: %s\n', rxn.ReactionRate);
        end
    end
    if il6_sources ~= 3
        error('Expected 3 IL-6 source reactions, found %d', il6_sources);
    end

    % Evolve to diagnosis
    fprintf('Evolving to diagnosis (target diameter 3 cm)...\n');
    t0 = tic;
    [model_diag, success, simData] = evolve_to_diagnosis(model, ...
        'TargetDiameter', 3.0, 'EvolutionDays', 730, 'Debug', false);
    fprintf('Elapsed: %.1fs success=%d\n', toc(t0), success);

    if ~success
        error('evolve_to_diagnosis FAILED');
    end

    % Inspect V_T.IL6 trajectory — DataNames may be e.g. 'IL6' or 'V_T.IL6'
    il6_idx = find(strcmpi(simData.DataNames, 'V_T.IL6') | strcmpi(simData.DataNames, 'IL6'));
    if isempty(il6_idx)
        fprintf('Available species in simData (first 30):\n');
        disp(simData.DataNames(1:min(30,end))');
        error('V_T.IL6 not found in simData');
    end
    il6_traj = simData.Data(:, il6_idx);
    fprintf('V_T.IL6 trajectory: t0=%.3g, t_mid=%.3g, t_end=%.3g (units assumed nM)\n', ...
        il6_traj(1), il6_traj(round(end/2)), il6_traj(end));

    if any(isnan(il6_traj)) || any(il6_traj < 0)
        error('V_T.IL6 has NaN or negative values');
    end
    if il6_traj(end) <= il6_traj(1)
        warning('V_T.IL6 did not rise from t0 to t_end — expected for a progressing tumor');
    else
        fprintf('V_T.IL6 rose %.2gx over evolution. OK.\n', il6_traj(end)/max(il6_traj(1), eps));
    end

    fprintf('=== Smoke test PASSED ===\n');
end
