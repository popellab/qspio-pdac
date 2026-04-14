function pdac_poc_main(n_sims_str, stop_time_str, sf_path)
%PDAC_POC_MAIN  Compiled PDAC simulation — deployment POC entrypoint.
%
% Loads the pre-built accelerated SimFunction and runs n_sims parameter
% draws from the lognormal priors used in the real workflow, timing
% each phase. The point is to see how a full-sized PDAC model behaves
% in a compiled exe — per-sim cost, warm/cold spread, total wall.
%
% Run with: ./pdac_poc_main 50 180

t_total = tic;

if nargin < 1 || isempty(n_sims_str); n_sims = 10; else; n_sims = str2double(n_sims_str); end
if nargin < 2 || isempty(stop_time_str); stop_time = 180; else; stop_time = str2double(stop_time_str); end
if nargin < 3 || isempty(sf_path); sf_path = 'build/sf_pdac.mat'; end

fprintf('[POC-pdac] entry : %.3fs (n_sims=%d, stop_time=%g, sf=%s)\n', ...
    toc(t_total), n_sims, stop_time, sf_path);

t = tic;
S = load(sf_path, 'sf');
sf = S.sf;
fprintf('[POC-pdac] load  : %.3fs\n', toc(t));

% Parameter draws — hard-coded lognormal hyperparameters matching the
% priors we picked in build_pdac_deployed.m. Keeps the POC self-contained
% (no CSV parsing / random-state bookkeeping).
rng(2025);
mu    = [-2.995732, -2.302585, -1.609438];   % k_Treg_pro, k_Treg_death, k_Treg_pro_tumor
sigma = [ 1.2,       1.2,       0.7      ];
params = exp(mu + sigma .* randn(n_sims, numel(mu)));

% First sim (cold) — captures any per-process warm-up cost.
t = tic;
[~] = sf(params(1, :), stop_time);
fprintf('[POC-pdac] sim 1 : %.3fs\n', toc(t));

% Subsequent sims (warm).
warm_total = 0;
warm_count = 0;
for i = 2:n_sims
    t = tic;
    [~] = sf(params(i, :), stop_time);
    warm_total = warm_total + toc(t);
    warm_count = warm_count + 1;
end
if warm_count > 0
    fprintf('[POC-pdac] sim 2-%d: %.3fs (avg %.3fs/sim)\n', ...
        n_sims, warm_total, warm_total / warm_count);
end

fprintf('[POC-summary] total=%.3fs n_sims=%d stop_time=%g\n', ...
    toc(t_total), n_sims, stop_time);
end
