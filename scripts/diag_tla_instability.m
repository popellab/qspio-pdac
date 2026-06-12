% diag_tla_instability.m — locate the Arm-C CVODE NaN under tuned TLA params.
% Applies the crashing tuning IN MEMORY (CD137_50=0.3, k_CXCL13_sec=1e-6) on top
% of the conservative CSV defaults, doses Arm C, and bisects the stop time to find
% the last time the solver completes — then dumps the tail of every suspect
% trajectory to see which variable diverges (CXCL13 stiff mode / CD8_TLA[_act]
% runaway / bulk CD8 driven negative / TLA out of [0,1]).
cd('/Users/joeleliason/Projects/pdac-build');
startup;

fprintf('=== Building model ===\n');
immune_oncology_model_PDAC;

priors = readtable('parameters/pdac_priors.csv');
for i = 1:height(priors)
    pobj = sbioselect(model, 'Name', priors.name{i}, 'Type', 'parameter');
    if ~isempty(pobj); set(pobj, 'Value', priors.median(i)); end
end

fprintf('=== evolve_to_diagnosis ===\n');
[model, ok, ~] = evolve_to_diagnosis(model, 'TargetDiameter', 3.0, 'Debug', false);
assert(ok, 'evolve_to_diagnosis failed');

common = {'patientWeight', 70, 'patientBSA', 1.9, ...
          'GVAX_dose', 5e8,  'GVAX_schedule', [7,0,1], ...
          'cyclophosphamide_dose', 380, 'cyclophosphamide_schedule', [6,0,1]};
nivo = {'nivolumab_dose', 3.43, 'nivolumab_schedule', [7,0,1]};
% The multi-dose crash is base-model (crashes with TLA inert). Now: urelumab-
% specific or general multi-dosing? Keep TLA INERT throughout; vary only dosing.
set(sbioselect(model,'Name','k_CXCL13_sec','Type','parameter'),'Value',1e-9);
set(sbioselect(model,'Name','CD137_50','Type','parameter'),    'Value',0.3);
set(sbioselect(model,'Name','k_CD137_act','Type','parameter'), 'Value',1e-6);

ds1 = schedule_dosing({'GVAX','nivolumab','urelumab','cyclophosphamide'}, common{:}, nivo{:}, ...
                      'urelumab_dose', 0.1143, 'urelumab_schedule', [7,0,1]);
ds2 = schedule_dosing({'GVAX','nivolumab','urelumab','cyclophosphamide'}, common{:}, nivo{:}, ...
                      'urelumab_dose', 0.1143, 'urelumab_schedule', [7,7,3]);
ds3 = schedule_dosing({'GVAX','nivolumab','cyclophosphamide'}, common{:}, ...
                      'nivolumab_dose', 3.43, 'nivolumab_schedule', [7,7,3]);
dose_variants = { 'urelumab x1 [7,0,1]',          ds1; ...
                  'urelumab x3 [7,7,3]',          ds2; ...
                  'nivolumab x3 [7,7,3] (no urel)', ds3 };

fprintf('\n=== TLA inert; base-model dosing stiffness (to day 30) ===\n');
for c = 1:size(dose_variants,1)
    m = simulation_config(model, 'solver', 'sundials', 'time', 0:0.5:30, ...
                          'abs_tolerance', 1e-9, 'rel_tolerance', 1e-6);
    try
        sd = sbiosimulate(m, dose_variants{c,2}); %#ok<NASGU>
        fprintf('  OK     %s\n', dose_variants{c,1});
    catch ME
        fprintf('  CRASH  %s  (%s)\n', dose_variants{c,1}, regexprep(ME.message,'\s+',' '));
    end
end

fprintf('\n=== DIAG COMPLETE ===\n');

function v = getsp(sd, comp, name)
for i = 1:numel(sd.DataInfo)
    di = sd.DataInfo{i};
    if strcmp(di.Type,'species') && strcmp(di.Name,name) && strcmp(di.Compartment,comp)
        v = sd.Data(:,i); return;
    end
end
error('diag:getsp', 'Species %s.%s not found', comp, name);
end

function v = getpar(sd, name)
for i = 1:numel(sd.DataInfo)
    di = sd.DataInfo{i};
    if strcmp(di.Type,'parameter') && strcmp(di.Name,name)
        v = sd.Data(:,i); return;
    end
end
error('diag:getpar', 'Parameter %s not found', name);
end
