% trace_urelumab_pk.m — measure the model's urelumab serum (central) half-life
% and compare to the measured phase-1 value (~5.2-5.6 days at 0.1-0.3 mg/kg,
% CA186001/CA186011). Drug PK has no TMDD term, so it is independent of the TME
% state — no evolve_to_diagnosis needed; just dose into V_C and track decay.
% Sweeps a few k_cl values so we can pick the one matching the measured t_half.
cd('/Users/joeleliason/Projects/pdac-build');
startup;

fprintf('=== Building model ===\n');
immune_oncology_model_PDAC;

sim_time = 0:0.25:40;
model = simulation_config(model, 'solver', 'sundials', 'time', sim_time, ...
                          'abs_tolerance', 1e-12, 'rel_tolerance', 1e-8);

k_cl_obj = sbioselect(model, 'Name', 'k_cl_aCD137', 'Type', 'parameter');
fprintf('Default k_cl_aCD137 = %.3f L/day\n', k_cl_obj.Value);

kcl_list = [0.36, 0.8, 1.2, 1.71];   % candidate clearances (L/day)
fprintf('\n%-10s %-12s %-12s\n', 'k_cl', 't_half(C)[d]', 'Cmax[nM]');

for kcl = kcl_list
    set(k_cl_obj, 'Value', kcl);
    ds = schedule_dosing({'urelumab'}, 'patientWeight', 70, 'patientBSA', 1.9, ...
                         'urelumab_dose', 0.1143, 'urelumab_schedule', [0,0,1]);
    sd = sbiosimulate(model, ds);
    t  = sd.Time;
    % aCD137 exists in 4 compartments (all logged as 'aCD137'); pick V_C via DataInfo
    isC = cellfun(@(s) strcmp(s.Name,'aCD137') && strcmp(s.Compartment,'V_C'), sd.DataInfo);
    Cc = sd.Data(:, isC);
    if isempty(Cc) || all(Cc==0)
        fprintf('  could not isolate V_C.aCD137 (isC sum=%d)\n', sum(isC));
        break;
    end
    [Cmax, imax] = max(Cc);
    % terminal half-life from log-linear fit over the last 60% of the trace
    i0 = imax + round(0.2*(numel(t)-imax));
    tt = t(i0:end); cc = Cc(i0:end);
    good = cc > 0;
    p = polyfit(tt(good), log(cc(good)), 1);   % slope = -k_el
    t_half = log(2) / (-p(1));
    fprintf('%-10.3f %-12.2f %-12.4g\n', kcl, t_half, Cmax);
end

fprintf('\nTarget serum t_half (phase 1, 0.1-0.3 mg/kg): 5.2-5.6 days\n');
fprintf('=== PK TRACE COMPLETE ===\n');
