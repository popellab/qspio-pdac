% trace_collagen_balance.m — is collagen over-produced / under-degraded?
%
% Base-killing-deficit investigation. The collagen pool keeps climbing during the
% treatment window (phi_collagen 0.235 -> 0.251 over 30 d), so the diagnosis tumor
% is NOT at collagen steady state. This trace decomposes the collagen balance to
% find out why: per-myCAF secretion rate (vs Illsley 2000 ~1.7-9.3 pg/cell/day
% BASAL), the secretion vs degradation fluxes, the myCAF pool driving it, and where
% phi_collagen equilibrates over a long (0-180 d) horizon.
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

% constants for flux reconstruction
gp = @(n) sbioselect(model,'Name',n,'Type','parameter').Value;
k_sec   = gp('k_col_myCAF_sec');     % mg/(cell*day), TGFb-saturated maximal
f_basal = gp('f_col_basal');
TGFb50  = gp('TGFb_50_col_sec');
phimax  = gp('phi_col_max');
k_deg   = gp('k_col_deg');
k_mmp   = gp('k_MMP_M2');            % mL/(cell*day)
fprintf('k_col_myCAF_sec=%.3e mg/cell/day  f_col_basal=%.3f  TGFb_50_col_sec=%.3f nM\n', k_sec, f_basal, TGFb50);
fprintf('phi_col_max=%.3f  k_col_deg=%.4f /day  k_MMP_M2=%.3e mL/cell/day\n\n', phimax, k_deg, k_mmp);

sim_time = 0:1:180;
model = simulation_config(model, 'solver', 'sundials', 'time', sim_time, ...
                          'abs_tolerance', 1e-9, 'rel_tolerance', 1e-6);
common = {'patientWeight', 70, 'patientBSA', 1.9, ...
          'GVAX_dose', 5e8,  'GVAX_schedule', [7,0,1], ...
          'cyclophosphamide_dose', 380, 'cyclophosphamide_schedule', [6,0,1]};
nivo = {'nivolumab_dose', 3.43, 'nivolumab_schedule', [7,0,1]};
dsB = schedule_dosing({'GVAX','nivolumab','cyclophosphamide'}, common{:}, nivo{:});
sim = sbiosimulate(model, dsB);

fprintf('=== Collagen balance (Arm B, GVAX+nivo) ===\n');
fprintf('  %-5s %8s %10s %9s %9s %10s %10s %9s %9s\n', ...
        'day','phi_col','col_mg','myCAF','TGFb_nM','sec_mg/d','deg_mg/d','net_mg/d','pg/cell/d');
for d = [0 7 14 21 30 60 90 120 180]
    k = find(sim.Time>=d,1);
    phi  = colv(getq(sim,'phi_collagen'),k);
    col  = colv(getsp(sim,'V_T','collagen'),k);
    myc  = colv(getsp(sim,'V_T','myCAF'),k);
    tgfb = colv(getsp(sim,'V_T','TGFb'),k);
    macm2= colv(getsp(sim,'V_T','Mac_M2'),k);
    vt   = colv(getq(sim,'V_T'),k);
    fnas = colv(getq(sim,'f_nascent'),k);
    sec  = k_sec*(1-phi/phimax)*myc*(f_basal+(1-f_basal)*tgfb/(TGFb50+tgfb));   % mg/day
    deg  = (k_deg + k_mmp*macm2/vt*fnas)*col;                                   % mg/day
    pgc  = 1e9 * sec / max(myc,eps);                                            % pg/cell/day (incl logistic damper)
    fprintf('  %-5d %8.4f %10.3e %9.3e %9.4f %10.4f %10.4f %9.4f %9.3f\n', ...
            d, phi, col, myc, tgfb, sec, deg, sec-deg, pgc);
end

% basal per-cell secretion (TGFb-independent floor) for the Illsley comparison
fprintf('\n  Illsley 2000 anchor: BASAL per-cell = k_col_myCAF_sec*f_col_basal = %.3f pg/cell/day (lit 1.7-9.3)\n', ...
        1e9*k_sec*f_basal);
fprintf('  (the pg/cell/d column above is the realized rate incl TGFb drive + logistic damper)\n');

fprintf('\n=== TRACE COMPLETE ===\n');

function v = colv(x,k); v = x(k); end
function v = getsp(sd, comp, name)
for i = 1:numel(sd.DataInfo)
    di = sd.DataInfo{i};
    if strcmp(di.Type,'species') && strcmp(di.Name,name) && strcmp(di.Compartment,comp)
        v = sd.Data(:,i); return; end
end
error('getsp:notfound','%s.%s', comp, name);
end
function v = getq(sd, name)
for i = 1:numel(sd.DataInfo)
    di = sd.DataInfo{i};
    if any(strcmp(di.Type,{'parameter','compartment'})) && strcmp(di.Name,name)
        v = sd.Data(:,i); return; end
end
error('getq:notfound','%s', name);
end
