function build_pdac_deployed()
%BUILD_PDAC_DEPLOYED  Port slice of the PDAC model to a deployed exe.
%
% Proof-of-concept for compiling the real immune_oncology_model_PDAC as
% an accelerated SimFunction and packaging with MATLAB Compiler. This
% skips evolve_to_diagnosis entirely — uses the out-of-the-box model
% initial conditions, varies a small parameter subset, observes C1 and
% V_T. If this builds and runs, the full port is viable; failures here
% pinpoint where deployment surface needs work.
%
% Run with (from pdac-build/): matlab -batch "startup; build_pdac_deployed"

t_total = tic;
fprintf('[build-pdac] start\n');

% Build the full PDAC model (calls the existing script).
t = tic;
immune_oncology_model_PDAC;   % creates `model` in workspace
fprintf('[build-pdac] model built: %.3fs\n', toc(t));

% Parameters to vary — a deliberately small slice. If the SimFunction
% chokes on any of these, that's a concrete signal about which parameter
% types (rate, volume, cell-count) port cleanly and which don't.
varying_params = {'k_Treg_pro', 'k_Treg_death', 'k_Treg_pro_tumor'};

% Observables — keep to two species so failures are obvious.
observables = {'C1', 'V_T'};

% Sanity-check they resolve in the model before handing to createSimFunction.
for i = 1:numel(varying_params)
    if isempty(sbioselect(model, 'Name', varying_params{i}, 'Type', 'parameter'))
        error('Parameter %s not found in model', varying_params{i});
    end
end
for i = 1:numel(observables)
    if isempty(sbioselect(model, 'Name', observables{i}))
        error('Observable %s not found in model', observables{i});
    end
end
fprintf('[build-pdac] %d params, %d observables resolved\n', ...
    numel(varying_params), numel(observables));

% SimFunction over the full PDAC model. No doses (baseline scenario).
t = tic;
sf = createSimFunction(model, varying_params, observables, []);
fprintf('[build-pdac] SimFunction created: %.3fs\n', toc(t));

% Accelerate (codegen + MEX). This is the big one — on a model this
% size, expect minutes, not seconds. Time it carefully.
t = tic;
accelerate(sf);
fprintf('[build-pdac] accelerate: %.3fs\n', toc(t));

% Save artifact.
if ~exist('build', 'dir'); mkdir build; end
save('build/sf_pdac.mat', 'sf');

deps = sf.DependentFiles(:);
fprintf('[build-pdac] bundling %d SimFunction dependent files\n', numel(deps));

mcc_args = {'-m', 'scripts/poc/pdac_poc_main.m', '-d', 'build', '-v', ...
            '-R', '-nodisplay,-nosplash', ...
            '-a', 'build/sf_pdac.mat'};
for i = 1:numel(deps)
    mcc_args{end+1} = '-a';     %#ok<AGROW>
    mcc_args{end+1} = deps{i};  %#ok<AGROW>
end

t = tic;
mcc(mcc_args{:});
fprintf('[build-pdac] mcc: %.3fs\n', toc(t));

fprintf('[build-pdac] DONE total=%.3fs\n', toc(t_total));
end