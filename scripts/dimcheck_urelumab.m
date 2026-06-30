% dimcheck_urelumab.m — SimBiology dim-check for the urelumab/CD137 + TLA module.
% Builds the model (exercises pk_module('aCD137'), the CD137_50 param, the new
% tla_module species/rules/reactions, and the simplified N_aT/N_aTh rules now
% that the N_div_CD137 division-destiny term is retired), verifies it, and runs
% evolve_to_diagnosis with median priors. Urelumab AND GVAX are undosed here, so
% all TLA species (CXCL13, TLA, CD8_TLA, CD8_TLA_act) and H_CD137_T must read 0
% and baseline behaviour must be unchanged. Confirms the new reactions/rules are
% dimensionally well-formed before C++ codegen.
cd('/Users/joeleliason/Projects/pdac-build');
startup;

fprintf('=== Building model (urelumab/CD137 + TLA wired) ===\n');
immune_oncology_model_PDAC;

%% Confirm the new objects exist (and the retired ones are gone)
for nm = {'aCD137','CD137_50','H_CD137_T','CXCL13','TLA','CD8_TLA','CD8_TLA_act', ...
          'CD8_vic','phi_vic_kill','k_vic_decay', ...
          'k_CD137_act','k_CD137_deact','f_act_base','k_TLA_egress','CXCL13_50_TLA'}
    obj = sbioselect(model, 'Name', nm{1});
    if isempty(obj)
        error('dimcheck:missing', 'Expected object %s not found in model', nm{1});
    end
    fprintf('  found %-14s (%s)\n', nm{1}, class(obj(1)));
end
for nm = {'N_div_CD137','H_CD137'}
    if ~isempty(sbioselect(model, 'Name', nm{1}))
        error('dimcheck:retired', 'Retired object %s is still in the model', nm{1});
    end
    fprintf('  retired %-12s OK (absent)\n', nm{1});
end

%% Show the relocated CD137 / TLA rules
fprintf('\nRules referencing CD137 / CXCL13 / TLA:\n');
for i = 1:numel(model.Rules)
    if contains(model.Rules(i).Rule, {'CD137','CXCL13','TLA'})
        fprintf('  %s\n', model.Rules(i).Rule);
    end
end

%% Confirm the throttle-bypassing vicinity killing rule + R_Tcell coupling landed
fprintf('\nk_C_vic_eff rule (throttle-bypassing vicinity killing):\n');
foundVic = false;
for i = 1:numel(model.Rules)
    if contains(strrep(model.Rules(i).Rule,' ',''), 'k_C_vic_eff=')
        fprintf('  %s\n', model.Rules(i).Rule);
        foundVic = true;
        if contains(model.Rules(i).Rule, 'H_pore_T')
            error('dimcheck:vicThrottle', 'k_C_vic_eff still contains H_pore_T — should bypass pore exclusion');
        end
    end
end
if ~foundVic; error('dimcheck:noVicRule', 'k_C_vic_eff rule not found'); end
fprintf('\nR_Tcell rule (must include +k_C_vic_eff*V_T.C1):\n');
for i = 1:numel(model.Rules)
    if contains(strrep(model.Rules(i).Rule,' ',''), 'R_Tcell=')
        fprintf('  %s\n', model.Rules(i).Rule);
        if ~contains(model.Rules(i).Rule, 'k_C_vic_eff')
            error('dimcheck:rtcell', 'k_C_vic_eff not appended to R_Tcell — antigen release miswired');
        end
    end
end

%% Verify (forces SimBiology unit/dimension resolution)
fprintf('\n=== verify(model) ===\n');
verify(model);
fprintf('verify passed.\n');

%% Apply median priors
fprintf('\n=== Applying median priors ===\n');
priors = readtable('parameters/pdac_priors.csv');
for i = 1:height(priors)
    pobj = sbioselect(model, 'Name', priors.name{i}, 'Type', 'parameter');
    if ~isempty(pobj); set(pobj, 'Value', priors.median(i)); end
end

%% evolve_to_diagnosis (undosed; all TLA state + H_CD137_T must be 0)
fprintf('\n=== evolve_to_diagnosis ===\n');
[model_out, success, simData] = evolve_to_diagnosis(model, 'TargetDiameter', 3.0, 'Debug', true);
fprintf('evolve_to_diagnosis success = %d\n', success);

if ~isempty(simData)
    names = simData.DataNames;
    report = @(nm) fprintf('%-14s (end, undosed) = %.3e  [expect 0]\n', nm, ...
        simData.Data(end, find(strcmp(names, nm), 1)));
    for nm = {'H_CD137_T','V_T.CXCL13','TLA','V_T.CD8_TLA','V_T.CD8_TLA_act'}
        idx = find(strcmp(names, nm{1}), 1);
        if ~isempty(idx); report(nm{1}); end
    end
    idx2 = find(strcmp(names, 'N_aT'), 1);
    if ~isempty(idx2)
        fprintf('N_aT           (end, undosed) = %.4f\n', simData.Data(end, idx2));
    end
end

fprintf('\n=== DIM-CHECK COMPLETE ===\n');
