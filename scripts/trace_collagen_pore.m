% trace_collagen_pore.m — does collagen over-accumulate under treatment and
% collapse the T-cell pore exclusion (H_pore_T), throttling tumor killing?
%
% Base-killing-deficit investigation (notes/calibration/base_killing_deficit_
% investigation.md). Reports phi_collagen, collagen mass, d_pore, H_pore_T and the
% realized vs un-throttled killing rate over 0-30 d for Arm B (GVAX+nivo) and
% Arm C (+urelumab), plus the diagnosis baseline.
cd('/Users/joeleliason/Projects/pdac-build');
startup;

immune_oncology_model_PDAC;
priors = readtable('parameters/pdac_priors.csv');
for i = 1:height(priors)
    pobj = sbioselect(model, 'Name', priors.name{i}, 'Type', 'parameter');
    if ~isempty(pobj); set(pobj, 'Value', priors.median(i)); end
end
[model, ok, ~] = evolve_to_diagnosis(model, 'TargetDiameter', 3.0, 'Debug', false);
assert(ok, 'evolve_to_diagnosis failed');

sim_time = 0:0.5:30;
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

fprintf('\n=== Collagen / pore / killing-throttle trajectory (Arm C) ===\n');
fprintf('  %-6s %12s %12s %10s %10s %12s\n','day','phi_collagen','collagen_mg','d_pore_um','H_pore_T','k_C_Tcell_eff');
for d = [0 7 14 21 30]
    k = find(simC.Time>=d,1);
    phi = getq(simC,'phi_collagen'); col = getsp(simC,'V_T','collagen');
    dp = getq(simC,'d_pore'); hp = getq(simC,'H_pore_T'); kc = getq(simC,'k_C_Tcell_eff');
    fprintf('  %-6d %12.4f %12.3e %10.3f %10.4f %12.4e\n', d, phi(k), col(k), dp(k), hp(k), kc(k));
end

fprintf('\n=== Arm B vs C @ d21 (phi_collagen / H_pore_T) ===\n');
for s = {simB,'B'; simC,'C'}'
    sd = s{1}; lbl = s{2}; k = find(sd.Time>=21,1);
    phi = getq(sd,'phi_collagen'); hp = getq(sd,'H_pore_T');
    fprintf('  Arm %s: phi_collagen=%.4f  H_pore_T=%.4f  -> killing at %.1f%% of un-throttled\n', ...
        lbl, phi(k), hp(k), 100*(1-hp(k)));
end

fprintf('\n=== TRACE COMPLETE ===\n');

function v = getsp(sd, comp, name)
for i = 1:numel(sd.DataInfo)
    di = sd.DataInfo{i};
    if strcmp(di.Type,'species') && strcmp(di.Name,name) && strcmp(di.Compartment,comp)
        v = sd.Data(:,i); return;
    end
end
error('getsp:notfound','%s.%s', comp, name);
end

function v = getq(sd, name)
for i = 1:numel(sd.DataInfo)
    di = sd.DataInfo{i};
    if any(strcmp(di.Type,{'parameter','compartment'})) && strcmp(di.Name,name)
        v = sd.Data(:,i); return;
    end
end
error('getq:notfound','%s', name);
end
