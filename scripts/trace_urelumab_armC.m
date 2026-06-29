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
    tla = getpar(sd,'TLA'); cx = getpar(sd,'CXCL13'); cd8 = getsp(sd,'V_T','CD8');
    fprintf('  Arm %s:  TLA=%.3f  CXCL13=%.3e nM  bulk V_T.CD8=%.3e\n', ...
        lbl, tla(k), cx(k), cd8(k));
end

acd = getsp(simC,'V_T','aCD137');
fprintf('\n  V_T.aCD137 peak (Arm C) = %.3e nM  (CD137_50 = %.3g nM)\n', ...
    max(acd), sbioselect(model,'Name','CD137_50','Type','parameter').Value);

% --- Within-TLA NUMBER invariance (Heumann Suppl Fig 9: C/B ratio ~1.0) -------
fprintf('\n=== Within-TLA CD8 NUMBER @ day 21 (invariance check; target C/B ~1.0) ===\n');
numTLA = containers.Map();
for s = {simA,'A'; simB,'B'; simC,'C'}'
    sd = s{1}; lbl = s{2}; k = d21(sd);
    res = getsp(sd,'V_T','CD8_TLA'); act = getsp(sd,'V_T','CD8_TLA_act');
    n = res(k) + act(k);
    numTLA(lbl) = n;
    fprintf('  Arm %s:  within-TLA #CD8 = %.4e\n', lbl, n);
end
fprintf('  --> C/B within-TLA number ratio = %.3f   (was ~2.35 pre-fix; target ~1.0)\n', ...
    numTLA('C')/max(numTLA('B'),eps));

% --- Vicinity effector pool CD8_vic (Heumann Fig 5d: 2-4% of vicinity cells) ---
fprintf('\n=== Egressed vicinity effector CD8_vic @ day 21 (target ~2-4%% of CD8) ===\n');
for s = {simA,'A'; simB,'B'; simC,'C'}'
    sd = s{1}; lbl = s{2}; k = d21(sd);
    vicv = getsp(sd,'V_T','CD8_vic'); totv = getpar(sd,'CD8_total_T');
    vic = vicv(k); cd8tot = totv(k);
    fprintf('  Arm %s:  CD8_vic = %.4e   (%.2f%% of CD8_total_T)\n', lbl, vic, 100*vic/max(cd8tot,eps));
end

% --- Tumor burden per arm (does urelumab now improve control vs Arm B?) --------
fprintf('\n=== Tumor burden @ day 21 (C1 cells; lower = better control) ===\n');
c1a = getsp(simA,'V_T','C1'); c1_0 = c1a(1);
for s = {simA,'A'; simB,'B'; simC,'C'}'
    sd = s{1}; lbl = s{2}; k = d21(sd);
    c1v = getsp(sd,'V_T','C1'); c1 = c1v(k);
    fprintf('  Arm %s:  V_T.C1 = %.4e   (fold vs d0 = %.4f)\n', lbl, c1, c1/max(c1_0,eps));
end

% --- Reinvigoration substrate audit: Tpex reservoir + urelumab window ----------
fprintf('\n=== Tpex reservoir (CD8_pex) + exhausted pool + urelumab gate (A/B/C @ d21) ===\n');
for s = {simA,'A'; simB,'B'; simC,'C'}'
    sd = s{1}; lbl = s{2}; k = d21(sd);
    pex = getsp(sd,'V_T','CD8_pex'); exh = getsp(sd,'V_T','CD8_exh'); cd8 = getsp(sd,'V_T','CD8');
    h = getpar(sd,'H_CD137_T');
    fprintf('  Arm %s:  CD8_pex=%.3e  CD8_exh=%.3e  bulk_CD8=%.3e  H_CD137_T=%.3f  (pex/bulk=%.1f%%)\n', ...
        lbl, pex(k), exh(k), cd8(k), h(k), 100*pex(k)/max(cd8(k),eps));
end
fprintf('  urelumab gate H_CD137_T(Arm C) over time: ');
hC = getpar(simC,'H_CD137_T');
for d = [7 10 14 21 30]
    kk = find(simC.Time>=d,1); fprintf('d%d=%.2f ', d, hC(kk));
end
fprintf('\n');

% --- Killing throttle audit (Arm C @ d21): how suppressed is bulk CD8 killing? --
fprintf('\n=== Killing throttle components (Arm C @ day 21) ===\n');
kC = d21(simC);
dump = @(nm) printThrottle(simC, nm, kC);
for nm = {'H_pore_T','H_PD1_C1','H_TGFb_Teff','H_MDSC','k_C_Tcell_eff'}
    dump(nm{1});
end

fprintf('\n=== TRACE COMPLETE ===\n');

function printThrottle(sd, nm, k)
for i = 1:numel(sd.DataInfo)
    di = sd.DataInfo{i};
    if strcmp(di.Type,'parameter') && strcmp(di.Name,nm)
        v = sd.Data(:,i);
        fprintf('  %-16s = %.4e\n', nm, v(k));
        return;
    end
end
fprintf('  %-16s = (not a logged parameter)\n', nm);
end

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
