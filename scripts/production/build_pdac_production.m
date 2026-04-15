function build_pdac_production()
%BUILD_PDAC_PRODUCTION  Build evolve + treat SimFunctions, accelerate, and
%mcc-package as pdac_sim_main. All in one MATLAB session because
%sf.DependentFiles points at session-scoped codegen dirs.
%
% Produces (in build/):
%   sf_evolve.mat, sf_treat.mat — accelerated SimFunction artifacts
%   pdac_sim_main               — compiled standalone exe
%   run_pdac_sim_main.sh        — auto-generated launcher (we ignore it and
%                                 set LD_LIBRARY_PATH ourselves)
%   manifest.json               — metadata for downstream consumers
%
% Run with (from pdac-build/): matlab -batch "startup; build_pdac_production"

t_total = tic;
fprintf('[build] start %s\n', datestr(now));

% ---- 1. Build the PDAC model once ----
immune_oncology_model_PDAC;        % creates `model`
% Fully-qualified species names (Compartment.Species). Bare names are
% ambiguous when the same species lives in multiple compartments
% (e.g., CD8 in V_C / V_P / V_T / V_LN), and SimFunction rejects ambiguity.
n_sp = numel(model.Species);
all_species = cell(n_sp, 1);
for sp_i = 1:n_sp
    all_species{sp_i} = sprintf('%s.%s', ...
        model.Species(sp_i).Parent.Name, model.Species(sp_i).Name);
end
fprintf('[build] model: %d species, %d params, %d compartments, %d rules\n', ...
    numel(model.Species), numel(model.Parameters), ...
    numel(model.Compartments), numel(model.Rules));

% ---- 2. Load prior names (inputs both SFs vary) ----
priors_table = readtable(fullfile(pwd, 'parameters', 'pdac_priors.csv'));
prior_names = priors_table.name;          % cellstr, e.g. 209 entries
fprintf('[build] %d priors from pdac_priors.csv\n', numel(prior_names));

% Filter priors to those actually present in the assembled model. Priors
% CSVs commonly carry entries for optional/future modules (NK, oxygen,
% glycolysis, etc.) that aren't in the current `immune_oncology_model_PDAC`
% assembly. Those entries are dead weight for simulation — passing them to
% createSimFunction would error. Warn, then drop.
resolvable = false(numel(prior_names), 1);
for i = 1:numel(prior_names)
    resolvable(i) = ~isempty(sbioselect(model, 'Type', 'parameter', 'Name', prior_names{i}));
end
missing = prior_names(~resolvable);
prior_names = prior_names(resolvable);
if ~isempty(missing)
    fprintf('[build] WARN: %d priors not in active model, dropping: %s\n', ...
        numel(missing), strjoin(missing, ', '));
end
fprintf('[build] %d priors after filter\n', numel(prior_names));

% ---- 3. SF_evolve: healthy → natural history ----
fprintf('[build] === SF_evolve ===\n');
model_evolve = copyobj(model);
model_evolve = set_healthy_populations(model_evolve, ...
    'TumorCells', 1e6, 'Verbose', false);
cfg_ev = getconfigset(model_evolve);
set(cfg_ev, 'StopTime', 7300);
set(cfg_ev.SolverOptions, 'OutputTimes', []);      % solver picks
set(cfg_ev.SolverOptions, 'MaxStep', 1.0);
set(cfg_ev.SolverOptions, 'AbsoluteTolerance', 1e-9);
set(cfg_ev.SolverOptions, 'RelativeTolerance', 1e-6);

% Observables: every species (for state handoff) + V_T compartment (for
% diameter crossing). Species first, V_T last — ordering assumed by the
% compiled main when slicing state at the diagnosis time index.
evolve_observables = [all_species; {'V_T'}];

t = tic;
sf_evolve = createSimFunction(model_evolve, prior_names, evolve_observables, []);
fprintf('[build] createSimFunction (evolve): %.2fs\n', toc(t));
t = tic;
accelerate(sf_evolve);
fprintf('[build] accelerate (evolve): %.2fs\n', toc(t));
deps_evolve = sf_evolve.DependentFiles(:);

% ---- 4. SF_treat: diagnosis state → treatment trajectory ----
fprintf('[build] === SF_treat ===\n');
model_treat = copyobj(model);

% Deactivate initialAssignment rules at build time so species ICs we pass
% as inputs aren't overwritten by rules that recompute them from other state.
n_deactivated = 0;
for k = 1:numel(model_treat.Rules)
    if strcmp(model_treat.Rules(k).RuleType, 'initialAssignment')
        model_treat.Rules(k).Active = false;
        n_deactivated = n_deactivated + 1;
    end
end
fprintf('[build] deactivated %d initialAssignment rules on SF_treat model\n', ...
    n_deactivated);

cfg_tr = getconfigset(model_treat);
set(cfg_tr, 'StopTime', 180);
set(cfg_tr.SolverOptions, 'AbsoluteTolerance', 1e-9);
set(cfg_tr.SolverOptions, 'RelativeTolerance', 1e-6);

% SF_treat inputs: all priors + every species (as IC override, qualified).
treat_inputs = [prior_names; all_species];

% Observables: every species (qualified) + V_T for downstream consistency
% with SF_evolve.
treat_observables = [all_species; {'V_T'}];
t = tic;
sf_treat = createSimFunction(model_treat, treat_inputs, treat_observables, []);
fprintf('[build] createSimFunction (treat): %.2fs\n', toc(t));
t = tic;
accelerate(sf_treat);
fprintf('[build] accelerate (treat): %.2fs\n', toc(t));
deps_treat = sf_treat.DependentFiles(:);

% ---- 5. Save artifacts ----
if ~exist('build', 'dir'); mkdir('build'); end
save('build/sf_evolve.mat', 'sf_evolve', '-v7.3');
save('build/sf_treat.mat', 'sf_treat',  '-v7.3');

% Save name lists so the compiled main can verify input orderings at runtime
% (defensive — SimFunction may reorder internally).
fid = fopen('build/prior_names.txt', 'w');
for i = 1:numel(prior_names); fprintf(fid, '%s\n', prior_names{i}); end
fclose(fid);

fid = fopen('build/species_names.txt', 'w');
for i = 1:numel(all_species); fprintf(fid, '%s\n', all_species{i}); end
fclose(fid);

% ---- 6. mcc package ----
fprintf('[build] === mcc ===\n');
all_deps = [deps_evolve; deps_treat];
fprintf('[build] bundling %d dependent files\n', numel(all_deps));

% -R flags baked into the CTF; -nojvm saves ~15-20s of warm-cache MCR init.
% SimFunction's numerical call path is Java-free, verified in POC.
mcc_args = {'-m', 'scripts/production/pdac_sim_main.m', ...
            '-d', 'build', ...
            '-v', ...
            '-R', '-nodisplay,-nosplash,-nojvm', ...
            '-a', 'build/sf_evolve.mat', ...
            '-a', 'build/sf_treat.mat', ...
            '-a', 'build/prior_names.txt', ...
            '-a', 'build/species_names.txt'};
for i = 1:numel(all_deps)
    mcc_args{end+1} = '-a';       %#ok<AGROW>
    mcc_args{end+1} = all_deps{i}; %#ok<AGROW>
end

t = tic;
mcc(mcc_args{:});
fprintf('[build] mcc: %.2fs\n', toc(t));

% ---- 7. Manifest ----
manifest = struct();
manifest.created = datestr(now, 'yyyy-mm-ddTHH:MM:SS');
manifest.matlab_version = version;
manifest.n_priors = numel(prior_names);
manifest.n_species = numel(all_species);
manifest.sf_evolve_stop_time = 7300;
manifest.sf_treat_stop_time = 180;
manifest.n_initial_assignment_rules_deactivated = n_deactivated;
manifest.prior_names = prior_names;
manifest.species_names = all_species;
manifest.build_time_seconds = toc(t_total);

fid = fopen('build/manifest.json', 'w');
fprintf(fid, '%s', jsonencode(manifest, 'PrettyPrint', true));
fclose(fid);

fprintf('[build] DONE total=%.1fs\n', toc(t_total));
end
