% trace_urelumab_armC.m — engagement check for the urelumab/CD137 + TLA mechanism.
% Builds the model at median priors, evolves to diagnosis, then simulates the
% three Heumann 2023 neoadjuvant arms over 0-30 days (surgery/resection ~ day 21)
% and compares the within-TLA CD8 activation state:
%   Arm A: Cy + GVAX                          (no urelumab -> H_CD137_T = 0)
%   Arm B: Cy + GVAX + nivolumab              (no urelumab -> H_CD137_T = 0)
%   Arm C: Cy + GVAX + nivolumab + urelumab   (urelumab 8 mg -> H_CD137_T > 0)
%
% The new mechanism predicts the within-TLA CD137+ fraction
% CD8_TLA_act/(CD8_TLA+CD8_TLA_act) separates ~baseline (A,B) vs ~75% (C) — the
% Heumann Fig 5b observable (~10 / ~0 / ~75) — WHILE bulk V_T.CD8 stays ~flat
% across arms (Suppl Fig 9). The A>B nuance (10 vs 0) is a Phase-2 refinement;
% v1 sets a single no-urelumab baseline (~8%) via f_act_base.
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
          'cyclophosphamide_dose', 380, 'cyclophosphamide_schedule', [6,0,1]};
nivo = {'nivolumab_dose', 3.43, 'nivolumab_schedule', [7,0,1]};

% Arm A: Cy + GVAX
dsA = schedule_dosing({'GVAX','cyclophosphamide'}, common{:});
simA = sbiosimulate(model, dsA);

% Arm B: Cy + GVAX + nivolumab
dsB = schedule_dosing({'GVAX','nivolumab','cyclophosphamide'}, common{:}, nivo{:});
simB = sbiosimulate(model, dsB);

% Arm C: + urelumab 8 mg flat = 0.1143 mg/kg
dsC = schedule_dosing({'GVAX','nivolumab','urelumab','cyclophosphamide'}, common{:}, nivo{:}, ...
                      'urelumab_dose', 0.1143, 'urelumab_schedule', [7,0,1]);
simC = sbiosimulate(model, dsC);

d21  = @(sd) find(sd.Time>=21, 1);

fprintf('\n=== Within-TLA CD8 activation state @ day 21 (A / B / C) ===\n');
fprintf('  target (Fig 5b):  ~10%% / ~0%% / ~75%%\n');
for s = {simA,'A'; simB,'B'; simC,'C'}'
    sd = s{1}; lbl = s{2}; k = d21(sd);
    act = getsp(sd,'V_T','CD8_TLA_act'); res = getsp(sd,'V_T','CD8_TLA'); tot = act + res;
    frac = 100 * act(k) / max(tot(k), eps);
    fprintf('  Arm %s:  CD137+ within-TLA = %5.1f%%   (CD8_TLA_act=%.3e  CD8_TLA=%.3e)\n', ...
        lbl, frac, act(k), res(k));
end

fprintf('\n=== Niche + bulk CD8 @ day 21 (A / B / C) ===\n');
for s = {simA,'A'; simB,'B'; simC,'C'}'
    sd = s{1}; lbl = s{2}; k = d21(sd);
    tla = getpar(sd,'TLA'); cx = getsp(sd,'V_T','CXCL13'); cd8 = getsp(sd,'V_T','CD8');
    fprintf('  Arm %s:  TLA=%.3f  CXCL13=%.3e nM  bulk V_T.CD8=%.3e\n', ...
        lbl, tla(k), cx(k), cd8(k));
end

acd = getsp(simC,'V_T','aCD137');
fprintf('\n  V_T.aCD137 peak (Arm C) = %.3e nM  (CD137_50 = %.3g nM)\n', ...
    max(acd), sbioselect(model,'Name','CD137_50','Type','parameter').Value);

fprintf('\n=== TRACE COMPLETE ===\n');

function v = getsp(sd, comp, name)
% Column of a species disambiguated by compartment via DataInfo.
for i = 1:numel(sd.DataInfo)
    di = sd.DataInfo{i};
    if strcmp(di.Type,'species') && strcmp(di.Name,name) && strcmp(di.Compartment,comp)
        v = sd.Data(:,i); return;
    end
end
error('trace:getsp', 'Species %s.%s not found in DataInfo', comp, name);
end

function v = getpar(sd, name)
% Column of a (non-constant) parameter via DataInfo.
for i = 1:numel(sd.DataInfo)
    di = sd.DataInfo{i};
    if strcmp(di.Type,'parameter') && strcmp(di.Name,name)
        v = sd.Data(:,i); return;
    end
end
error('trace:getpar', 'Parameter %s not found in DataInfo', name);
end
