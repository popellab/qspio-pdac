% trace_urelumab_armC.m — engagement check for the urelumab/CD137 mechanism.
% Builds the model at median priors, evolves to diagnosis, then simulates two
% neoadjuvant arms over 0-30 days and compares the CD137 division-destiny costim:
%   Arm B: GVAX + nivolumab + Cy           (no urelumab -> H_CD137 = 0)
%   Arm C: GVAX + nivolumab + Cy + urelumab (urelumab 8 mg -> H_CD137 > 0)
% Confirms H_CD137 rises, N_aT lifts, and in-tumor CD8 expands in Arm C.
% NOTE: this is a qualitative mechanism check at the diagnosis tumor, NOT a fit to
% Heumann's within-TLA CD8+CD137+ percentage (model has no TLA compartment).
cd('/Users/joeleliason/Projects/pdac-build');
startup;

fprintf('=== Building model ===\n');
immune_oncology_model_PDAC;

% Apply median priors
priors = readtable('parameters/pdac_priors.csv');
for i = 1:height(priors)
    pobj = sbioselect(model, 'Name', priors.name{i}, 'Type', 'parameter');
    if ~isempty(pobj); set(pobj, 'Value', priors.median(i)); end
end

fprintf('=== evolve_to_diagnosis ===\n');
[model, ok, ~] = evolve_to_diagnosis(model, 'TargetDiameter', 3.0, 'Debug', false);
assert(ok, 'evolve_to_diagnosis failed');

sim_time = 0:0.5:30;
model = simulation_config(model, 'solver', 'sundials', 'time', sim_time, ...
                          'abs_tolerance', 1e-9, 'rel_tolerance', 1e-6);

common = {'patientWeight', 70, 'patientBSA', 1.9, ...
          'GVAX_dose', 5e8,  'GVAX_schedule', [7,0,1], ...
          'nivolumab_dose', 3.43, 'nivolumab_schedule', [7,0,1], ...
          'cyclophosphamide_dose', 380, 'cyclophosphamide_schedule', [6,0,1]};

% Arm B
dsB = schedule_dosing({'GVAX','nivolumab','cyclophosphamide'}, common{:});
simB = sbiosimulate(model, dsB);

% Arm C (+ urelumab 8 mg flat = 0.1143 mg/kg)
dsC = schedule_dosing({'GVAX','nivolumab','urelumab','cyclophosphamide'}, common{:}, ...
                      'urelumab_dose', 0.1143, 'urelumab_schedule', [7,0,1]);
simC = sbiosimulate(model, dsC);

getv = @(sd,nm) sd.Data(:, strcmp(sd.DataNames, nm));
d21  = @(t) find(t>=21, 1);

fprintf('\n=== Arm B vs Arm C @ day 21 ===\n');
for nm = {'H_CD137','N_aT','N_aTh'}
    vB = getv(simB, nm{1}); vC = getv(simC, nm{1});
    tB = simB.Time;        tC = simC.Time;
    fprintf('  %-9s  B=%.4f  C=%.4f  (peak C=%.4f)\n', nm{1}, ...
        vB(d21(tB)), vC(d21(tC)), max(vC));
end

% In-tumor CD8 — resolve the actual DataName (qualified across compartments)
cd8name = '';
for cand = {'V_T.CD8','[V_T].CD8','CD8'}
    if any(strcmp(simC.DataNames, cand{1})); cd8name = cand{1}; break; end
end
if isempty(cd8name)
    hits = simC.DataNames(contains(simC.DataNames, 'CD8'));
    fprintf('  CD8 DataNames available: %s\n', strjoin(hits, ', '));
else
    cd8B = getv(simB, cd8name); cd8C = getv(simC, cd8name);
    fprintf('  %s  B=%.3e  C=%.3e  (Arm C / Arm B = %.3fx)\n', cd8name, ...
        cd8B(d21(simB.Time)), cd8C(d21(simC.Time)), ...
        cd8C(d21(simC.Time)) / max(cd8B(d21(simB.Time)), eps));
end

% Urelumab LN concentration (drives H_CD137)
acd = getv(simC, 'V_LN.aCD137');
fprintf('  V_LN.aCD137 peak (Arm C) = %.3e nmol  (CD137_50 = %.3g nM)\n', ...
    max(acd), sbioselect(model,'Name','CD137_50','Type','parameter').Value);

fprintf('\n=== TRACE COMPLETE ===\n');
