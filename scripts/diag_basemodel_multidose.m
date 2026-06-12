% diag_basemodel_multidose.m — fix the pre-existing multi-dose stiffness.
% The base model crashes (CVODE step-size-zero/NaN) when ANY drug is dosed on a
% repeat schedule [7,7,3] (days 7/14/21); single doses are fine. This is NOT the
% TLA module (crashes with TLA inert) and NOT urelumab-specific (nivolumab x3
% crashes identically). First pass: can a solver setting rescue it (no model
% edit)? Isolated case = nivolumab x3, TLA inert.
cd('/Users/joeleliason/Projects/pdac-build');
startup;

fprintf('=== Building model ===\n');
immune_oncology_model_PDAC;
priors = readtable('parameters/pdac_priors.csv');
for i = 1:height(priors)
    pobj = sbioselect(model, 'Name', priors.name{i}, 'Type', 'parameter');
    if ~isempty(pobj); set(pobj, 'Value', priors.median(i)); end
end
% TLA inert (remove the niche/conversion from the picture entirely).
set(sbioselect(model,'Name','k_CXCL13_sec','Type','parameter'),'Value',1e-9);
set(sbioselect(model,'Name','k_CD137_act','Type','parameter'), 'Value',1e-6);

fprintf('=== evolve_to_diagnosis ===\n');
[model, ok, ~] = evolve_to_diagnosis(model, 'TargetDiameter', 3.0, 'Debug', false);
assert(ok, 'evolve_to_diagnosis failed');

common = {'patientWeight', 70, 'patientBSA', 1.9, ...
          'GVAX_dose', 5e8,  'GVAX_schedule', [7,0,1], ...
          'cyclophosphamide_dose', 380, 'cyclophosphamide_schedule', [6,0,1]};
% Nivolumab x3 (the isolated multi-dose case), no urelumab.
dsM = schedule_dosing({'GVAX','nivolumab','cyclophosphamide'}, common{:}, ...
                      'nivolumab_dose', 3.43, 'nivolumab_schedule', [7,7,3]);

% Refined sweep: find the least-invasive working setting + check ode15s at tight
% tolerance. For completing runs, print day-21 V_T.CD8 and V_T.TGFb to compare
% accuracy across settings.
settings = { 'sundials abstol 1e-8 / rel 1e-6';
             'sundials abstol 1e-7 / rel 1e-6';
             'sundials abstol 1e-6 / rel 1e-6';
             'sundials abstol 1e-6 / rel 1e-4';
             'ode15s   abstol 1e-9 / rel 1e-6 (tight)';
             'ode15s   abstol 1e-6 / rel 1e-4 (loose)' };
cfg = [ 1e-8 1e-6 0; 1e-7 1e-6 0; 1e-6 1e-6 0; 1e-6 1e-4 0; 1e-9 1e-6 1; 1e-6 1e-4 1 ];

getsp = @(sd,comp,name) local_getsp(sd,comp,name);
fprintf('\n=== nivolumab x3 [7,7,3], refined solver sweep ===\n');
for s = 1:numel(settings)
    m = simulation_config(model, 'solver', 'sundials', 'time', 0:0.5:30, ...
                          'abs_tolerance', 1e-9, 'rel_tolerance', 1e-6);
    cs = getconfigset(m);
    cs.SolverOptions.AbsoluteTolerance = cfg(s,1);
    cs.SolverOptions.RelativeTolerance = cfg(s,2);
    if cfg(s,3) == 1; cs.SolverType = 'ode15s'; end
    try
        sd = sbiosimulate(m, dsM);
        k = find(sd.Time>=21,1);
        cd8 = getsp(sd,'V_T','CD8'); tgfb = getsp(sd,'V_T','TGFb');
        fprintf('  OK     %-42s  V_T.CD8(d21)=%.4e  V_T.TGFb(d21)=%.4e\n', ...
            settings{s}, cd8(k), tgfb(k));
    catch ME
        fprintf('  CRASH  %-42s  (%s)\n', settings{s}, regexprep(ME.message,'\s+',' '));
    end
end

fprintf('\n=== DIAG COMPLETE ===\n');

function v = local_getsp(sd, comp, name)
for i = 1:numel(sd.DataInfo)
    di = sd.DataInfo{i};
    if strcmp(di.Type,'species') && strcmp(di.Name,name) && strcmp(di.Compartment,comp)
        v = sd.Data(:,i); return;
    end
end
v = nan(size(sd.Time));
end
