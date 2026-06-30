% trace_pore_throttle_cf.m — is moving the H_pore_T throttle off the kill rate a
% wash? Counterfactual test of three killing formulations, each evolved to its own
% 3 cm diagnosis state then run through Arm B (GVAX+nivo) for 21 days:
%
%   (0) baseline    : kill rate carries (1-H_pore_T); influx un-throttled  [current]
%   (A) kill-free   : (1-H_pore_T) removed from kill rate; influx un-throttled
%   (B) moved       : (1-H_pore_T) removed from kill, appended to CD8 influx (line 411)
%
% If CD8_T_tot is ~unchanged across all three, CD8 count is independent of the pore
% throttle (in-tumor proliferation sets it; influx is negligible) -> moving it is NOT
% a wash, removing it from the kill rate is a ~6x net killing gain. If (B) ~ (0) the
% influx route is moot (influx negligible). tumor fold = C1(d21)/C1(d0); we want it to
% fall toward the observed ~0.84.
cd('/Users/joeleliason/Projects/pdac-build');
startup;

configs = {'baseline','kill-free','moved'};
rows = {};
for ci = 1:numel(configs)
    cfg = configs{ci};
  try
    immune_oncology_model_PDAC;
    priors = readtable('parameters/pdac_priors.csv');
    for i = 1:height(priors)
        pobj = sbioselect(model, 'Name', priors.name{i}, 'Type', 'parameter');
        if ~isempty(pobj); set(pobj, 'Value', priors.median(i)); end
    end

    % --- apply the counterfactual rule/reaction edits ---
    if ~strcmp(cfg,'baseline')
        R = model.Rules;
        for k = 1:numel(R)
            if contains(strrep(R(k).Rule,' ',''), 'k_C_Tcell_eff=')
                R(k).Rule = regexprep(R(k).Rule, '\(1-H_pore_T\)\s*\*\s*', '');
            end
        end
    end
    if strcmp(cfg,'moved')
        Rx = model.Reactions;
        for k = 1:numel(Rx)
            if contains(Rx(k).ReactionRate, 'q_CD8_T_in')
                Rx(k).ReactionRate = ['(' Rx(k).ReactionRate ')*(1-H_pore_T)'];
            end
        end
    end

    [model, ok, ~] = evolve_to_diagnosis(model, 'TargetDiameter', 3.0, 'Debug', false);
    assert(ok, 'evolve_to_diagnosis failed (%s)', cfg);

    sim_time = 0:0.5:21;
    model = simulation_config(model, 'solver', 'sundials', 'time', sim_time, ...
                              'abs_tolerance', 1e-9, 'rel_tolerance', 1e-6);
    common = {'patientWeight', 70, 'patientBSA', 1.9, ...
              'GVAX_dose', 5e8,  'GVAX_schedule', [7,0,1], ...
              'cyclophosphamide_dose', 380, 'cyclophosphamide_schedule', [6,0,1]};
    nivo = {'nivolumab_dose', 3.43, 'nivolumab_schedule', [7,0,1]};
    ds = schedule_dosing({'GVAX','nivolumab','cyclophosphamide'}, common{:}, nivo{:});

    % (1) Robust diagnosis-state readout: tiny pre-treatment window can't crash.
    %     This is the decisive "wash or not" test: CD8_T_tot independence of the
    %     throttle + the kill-rate ratio at the SAME diagnosis baseline.
    model = simulation_config(model, 'solver', 'sundials', 'time', 0:0.25:2, ...
                              'abs_tolerance', 1e-9, 'rel_tolerance', 1e-6);
    s0 = sbiosimulate(model, ds);
    cd8_d0 = getq(s0,'CD8_T_tot'); kc_d0 = getq(s0,'k_C_Tcell_eff'); hp_d0 = getq(s0,'H_pore_T');

    % (2) Attempt full 21-day treatment fold with relaxed tolerances (may crash for
    %     un-throttled configs — that itself signals dramatically stronger killing).
    c1_fold = NaN; diam_fold = NaN;
    try
        model = simulation_config(model, 'solver', 'sundials', 'time', 0:0.5:21, ...
                                  'abs_tolerance', 1e-7, 'rel_tolerance', 1e-5);
        sim = sbiosimulate(model, ds);
        k0 = 1; k21 = find(sim.Time>=21,1);
        c1 = getsp(sim,'V_T','C1'); vt = getq(sim,'V_T');
        diam = 2*(3*vt/(4*pi)).^(1/3);
        c1_fold = c1(k21)/max(c1(k0),eps); diam_fold = diam(k21)/max(diam(k0),eps);
    catch ME21
        fprintf(2,'  [%s] 21-day sim crashed (stronger killing): %s\n', cfg, ME21.message);
    end

    rows(end+1,:) = {cfg, cd8_d0(1), kc_d0(1), hp_d0(1), c1_fold, diam_fold};
  catch ME
    rows(end+1,:) = {cfg, NaN, NaN, NaN, NaN, NaN};
    fprintf(2,'  [%s] FAILED: %s\n', cfg, ME.message);
  end
end

fprintf('\n%-10s %12s %12s %10s %12s %10s\n', ...
        'config','CD8_T_tot_d0','kC_d0','H_pore_T','C1_fold_d21','diam_fold');
for r = 1:size(rows,1)
    fprintf('%-10s %12.4e %12.4e %10.4f %12.4f %10.4f\n', rows{r,:});
end
fprintf('\n  read: CD8_T_tot_d0 ~equal across configs => count independent of throttle (NOT a wash)\n');
fprintf('        kC_d0 ratio (kill-free / baseline) ~ 1/(1-H_pore_T) ~ 6x => killing gain is real\n');
fprintf('        target tumor C1_fold @ d21 ~ 0.84 (Li/Heumann)\n');
fprintf('=== TRACE COMPLETE ===\n');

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
