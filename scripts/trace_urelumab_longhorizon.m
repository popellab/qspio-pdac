% trace_urelumab_longhorizon.m — does the durable vicinity-effector pool give
% urelumab (Arm C) a LONG-HORIZON tumor/recurrence-control advantage over Arm B?
%
% Simulates Arm B (Cy/GVAX+nivo) vs Arm C (+urelumab) at median priors over
% 0-1095 days (matching the *_longterm scenarios) and reports the tumor-diameter
% trajectory, nadir, RECIST time-to-progression, and the bulk-CD8 vs CD8_vic
% dynamics that the mechanism relies on (bulk contracts post-treatment while the
% durable vicinity pool persists, so its relative killing weight grows).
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

sim_time = [0:1:120, 130:10:1095];
model = simulation_config(model, 'solver', 'sundials', 'time', sim_time, ...
                          'abs_tolerance', 1e-9, 'rel_tolerance', 1e-6);

common = {'patientWeight', 70, 'patientBSA', 1.9, ...
          'GVAX_dose', 5e8,  'GVAX_schedule', [7,0,1], ...
          'cyclophosphamide_dose', 380, 'cyclophosphamide_schedule', [6,0,1]};
nivo = {'nivolumab_dose', 3.43, 'nivolumab_schedule', [7,0,1]};

dsB = schedule_dosing({'GVAX','nivolumab','cyclophosphamide'}, common{:}, nivo{:});
simB = sbiosimulate(model, dsB);
dsC = schedule_dosing({'GVAX','nivolumab','urelumab','cyclophosphamide'}, common{:}, nivo{:}, ...
                      'urelumab_dose', 0.1143, 'urelumab_schedule', [7,0,1]);
simC = sbiosimulate(model, dsC);

diam = @(sd) 2*(3*getpar(sd,'V_T')/(4*pi)).^(1/3);   % V_T in mL = cm^3 -> diameter cm
tB = simB.Time; tC = simC.Time;
dB = diam(simB); dC = diam(simC);

fprintf('\n=== Tumor diameter (cm) at landmarks: Arm B vs Arm C ===\n');
for d = [21 90 180 365 730 1095]
    kB = find(tB>=d,1); kC = find(tC>=d,1);
    fprintf('  day %4d:  B = %.3f   C = %.3f   (C-B = %+.3f cm)\n', d, dB(kB), dC(kC), dC(kC)-dB(kB));
end

ttp = @(t,d) timeToProg(t,d);
[nadB, tnadB, tpB] = ttp(tB,dB);
[nadC, tnadC, tpC] = ttp(tC,dC);
fprintf('\n=== Response / progression (RECIST: +20%% from nadir) ===\n');
fprintf('  Arm B:  nadir = %.3f cm @ day %.0f   time-to-progression = %s\n', nadB, tnadB, fmtTTP(tpB));
fprintf('  Arm C:  nadir = %.3f cm @ day %.0f   time-to-progression = %s\n', nadC, tnadC, fmtTTP(tpC));

fprintf('\n=== Effector dynamics (bulk V_T.CD8 vs durable CD8_vic) ===\n');
fprintf('  %-8s %12s %12s %10s %12s\n','day','bulk_CD8(C)','CD8_vic(C)','vic/bulk','k_C_vic_eff');
for d = [21 90 365 730 1095]
    kC = find(tC>=d,1);
    bulk = getsp(simC,'V_T','CD8'); vic = getsp(simC,'V_T','CD8_vic'); kve = getpar(simC,'k_C_vic_eff');
    fprintf('  %-8d %12.3e %12.3e %9.2f%% %12.3e\n', d, bulk(kC), vic(kC), 100*vic(kC)/max(bulk(kC),eps), kve(kC));
end

fprintf('\n=== TRACE COMPLETE ===\n');

function [nadir, t_nadir, t_prog] = timeToProg(t, d)
% Nadir after treatment start (day 7) and first +20% rise from nadir.
mask = t >= 7;
ti = t(mask); di = d(mask);
nadir = di(1); t_nadir = ti(1); t_prog = NaN;
run_nadir = di(1);
for k = 2:numel(di)
    if di(k) < run_nadir; run_nadir = di(k); t_nadir = ti(k); nadir = run_nadir; end
    if di(k) >= run_nadir*1.2 && (di(k)-run_nadir) >= 0.0
        t_prog = ti(k); break;
    end
end
end

function s = fmtTTP(tp)
if isnan(tp); s = 'no progression (censored @1095d)'; else; s = sprintf('%.0f days (%.1f mo)', tp, tp/30.4); end
end

function v = getsp(sd, comp, name)
for i = 1:numel(sd.DataInfo)
    di = sd.DataInfo{i};
    if strcmp(di.Type,'species') && strcmp(di.Name,name) && strcmp(di.Compartment,comp)
        v = sd.Data(:,i); return;
    end
end
error('trace:getsp', 'Species %s.%s not found', comp, name);
end

function v = getpar(sd, name)
% Matches a parameter OR a compartment volume (e.g. V_T) by name.
for i = 1:numel(sd.DataInfo)
    di = sd.DataInfo{i};
    if any(strcmp(di.Type,{'parameter','compartment'})) && strcmp(di.Name,name)
        v = sd.Data(:,i); return;
    end
end
error('trace:getpar', 'Parameter/compartment %s not found', name);
end
