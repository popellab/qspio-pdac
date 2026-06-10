% dimcheck_urelumab.m — SimBiology dim-check for the urelumab/CD137 addition.
% Builds the model (exercises the new pk_module('aCD137'), N_div_CD137/CD137_50
% params, H_CD137 rule, and the modified N_aT/N_aTh rules), verifies it, and
% runs evolve_to_diagnosis with median priors. Urelumab is undosed here, so
% H_CD137 must read 0 and baseline behaviour must be unchanged. Confirms the
% new reactions/rules are dimensionally well-formed before C++ codegen.
cd('/Users/joeleliason/Projects/pdac-build');
startup;

fprintf('=== Building model (urelumab/CD137 wired) ===\n');
immune_oncology_model_PDAC;

%% Confirm the new objects exist
for nm = {'aCD137','N_div_CD137','CD137_50','H_CD137'}
    obj = sbioselect(model, 'Name', nm{1});
    if isempty(obj)
        error('dimcheck:missing', 'Expected object %s not found in model', nm{1});
    end
    fprintf('  found %-14s (%s)\n', nm{1}, class(obj(1)));
end

% Show the modified division-destiny rules
for rn = {'N_aT','N_aTh','H_CD137'}
    r = sbioselect(model, 'Name', rn{1}, 'Type', 'parameter');
    rule = sbioselect(model.Rules, 'Rule', '');  %#ok<NASGU>
end
fprintf('\nRules referencing CD137:\n');
for i = 1:numel(model.Rules)
    if contains(model.Rules(i).Rule, 'CD137')
        fprintf('  %s\n', model.Rules(i).Rule);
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

%% evolve_to_diagnosis (undosed; H_CD137 must be 0)
fprintf('\n=== evolve_to_diagnosis ===\n');
[model_out, success, simData] = evolve_to_diagnosis(model, 'TargetDiameter', 3.0, 'Debug', true);
fprintf('evolve_to_diagnosis success = %d\n', success);

% Report H_CD137 at end (should be 0 — no urelumab)
if ~isempty(simData)
    names = simData.DataNames;
    idx = find(strcmp(names, 'H_CD137'), 1);
    if ~isempty(idx)
        fprintf('H_CD137 (end, undosed) = %.3e  [expect 0]\n', simData.Data(end, idx));
    end
    idx2 = find(strcmp(names, 'N_aT'), 1);
    if ~isempty(idx2)
        fprintf('N_aT   (end, undosed) = %.4f\n', simData.Data(end, idx2));
    end
end

fprintf('\n=== DIM-CHECK COMPLETE ===\n');
