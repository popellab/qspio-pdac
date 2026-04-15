function test_exported_model()
%TEST_EXPORTED_MODEL Test export/accelerate/save/load pipeline for PDAC model.
%
% Goal: confirm we can eliminate the ~40s sbioaccelerate per SLURM task by
% pre-accelerating and persisting an ExportedModel to disk, then loading it
% in batch_worker instead of calling sbioaccelerate each time.
%
% Usage (from pdac-build root):
%   matlab -batch "addpath('scripts'); test_exported_model"

fprintf('\n=== test_exported_model ===\n\n');

startup;

mkdir_if_needed('build');

% --- (a) Build the model from scratch, time it
t = tic; params_in = parameters_PDAC; immune_oncology_model_PDAC;
fprintf('[build]              %.1fs\n', toc(t));

% --- (b) Load parameter names from priors CSV — the params we'll vary in SBI
tbl = readtable('parameters/pdac_priors.csv');
param_names = tbl.name;
n_params = numel(param_names);
fprintf('[priors]             %d param names loaded\n', n_params);

% Resolve string names to parameter objects (export wants handle vector)
param_handles = [];
keep = false(1, n_params);
for i = 1:n_params
    p = sbioselect(model, 'Type', 'parameter', 'Name', param_names{i});
    if ~isempty(p)
        param_handles = [param_handles; p(1)]; %#ok<AGROW>
        keep(i) = true;
    end
end
param_names = param_names(keep);
if any(~keep)
    fprintf('[priors]             dropped %d names not found in model\n', sum(~keep));
end
n_params = numel(param_names);
fprintf('[priors]             using %d params for export\n', n_params);

% --- (c) Export — creates SimFunction-like callable (no accel yet)
t = tic;
emodel = export(model, param_handles);
fprintf('[export]             %.1fs\n', toc(t));

% --- (d) Accelerate — first call compiles C
t = tic;
accelerate(emodel);
fprintf('[accelerate 1st]     %.1fs (compile MEX)\n', toc(t));

% --- (e) Persist to .mat
mat_path = 'build/pdac_emodel.mat';
t = tic;
save(mat_path, 'emodel', '-v7.3');
fprintf('[save .mat]          %.1fs  →  %s (%.1f MB)\n', toc(t), mat_path, ...
    dir(mat_path).bytes / 1e6);

% --- (f) Drop + reload — does accel state survive?
clear emodel e2
t = tic;
S = load(mat_path, 'emodel');
e2 = S.emodel;
fprintf('[load .mat]          %.1fs\n', toc(t));

% --- (g) Build a SimFunction for cleaner invocation: f(theta, stop_time) → SimData
t = tic;
simFn = createSimFunction(e2, param_names, [], {});  % all species, no doses
fprintf('[createSimFunction]  %.1fs\n', toc(t));

theta = exp(tbl.dist_param1(keep))';  % 1×P row vector (prior medians)
stop_time = 1;  % days, matches baseline_no_treatment scenario

% --- (h) First simulate — if JIT lost post-load, this is slow
t = tic;
sd1 = simFn(theta, stop_time);
fprintf('[sim 1 (post-load)]  %.1fs  (timesteps=%d)\n', toc(t), size(sd1.Data, 1));

% --- (i) Second sim — warm cache
t = tic;
sd2 = simFn(theta, stop_time);
fprintf('[sim 2 (warm)]       %.1fs\n', toc(t));

% --- (j) Re-accelerate the ExportedModel — ideally no-op
t = tic;
accelerate(e2);
fprintf('[accelerate 2nd]     %.1fs  (should be ~0 if cache survives save/load)\n', toc(t));

% --- (k) Third sim after re-accel
t = tic;
sd3 = simFn(theta, stop_time); %#ok<NASGU>
fprintf('[sim 3 (re-accel)]   %.1fs\n', toc(t));

% --- (l) Output consistency
data_diff = max(abs(sd1.Data(:) - sd2.Data(:)));
fprintf('[output diff]        max|sim1-sim2| = %.3e  (should be 0)\n', data_diff);

fprintf('\n=== DONE ===\n');

% --- Interpretation hints ---
fprintf('\nInterpretation:\n');
fprintf('  If [accelerate 2nd] << [accelerate 1st], save/load preserves accel.\n');
fprintf('  If [sim 1] ≈ [sim 2], there is no per-process JIT re-warm.\n');
fprintf('  Net savings per SLURM task ≈ [accelerate 1st] - [load .mat].\n');

end


function mkdir_if_needed(d)
    if ~exist(d, 'dir'), mkdir(d); end
end