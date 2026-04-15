function pdac_sim_main(params_csv, stop_time_str, target_diameter_str, output_mat)
%PDAC_SIM_MAIN  Compiled entrypoint: evolve→treat pipeline for a param sweep.
%
% Args:
%   params_csv         CSV of parameter draws, one row per patient, column
%                      order matches build/prior_names.txt
%   stop_time_str      treatment-horizon in days (e.g. '180')
%   target_diameter_str  tumor-diameter threshold in cm to stop evolve
%                      and declare diagnosis (e.g. '3.0')
%   output_mat         where to save results
%
% Writes a MAT-file with:
%   results.time(i)    1×T_i vector of treatment-sim output times for patient i
%   results.data(i)    T_i × n_species matrix (all species trajectories)
%   results.status(i)  1=ok, 0=evolve_rejected, -1=evolve_failed, -2=treat_failed
%   results.reject_reason(i)  string tag for any non-ok status
%   results.species_names     cellstr (164)
%   results.prior_names       cellstr (209)
%   results.params            N × n_priors copy of inputs (for downstream join)
%
% Everything downstream (test-stats derivation) consumes the .mat via a
% Python reader.

t_total = tic;

% ---- Parse args ----
stop_time = str2double(stop_time_str);
target_diameter = str2double(target_diameter_str);
assert(~isnan(stop_time) && stop_time > 0, 'bad stop_time: %s', stop_time_str);
assert(~isnan(target_diameter) && target_diameter > 0, 'bad target_diameter: %s', target_diameter_str);

fprintf('[sim-main] params_csv=%s stop_time=%g target_diam=%g out=%s\n', ...
    params_csv, stop_time, target_diameter, output_mat);

% ---- Load artifacts ----
t = tic;
E = load('sf_evolve.mat', 'sf_evolve'); sf_evolve = E.sf_evolve;
T = load('sf_treat.mat',  'sf_treat');  sf_treat  = T.sf_treat;
prior_names   = strsplit(strtrim(fileread('prior_names.txt')),   newline);
species_names = strsplit(strtrim(fileread('species_names.txt')), newline);
fprintf('[sim-main] artifacts loaded: %.2fs\n', toc(t));

% ---- Read params ----
params = readmatrix(params_csv);   % N × n_priors
N = size(params, 1);
assert(size(params, 2) == numel(prior_names), ...
    'params_csv has %d cols, expected %d (prior count)', ...
    size(params, 2), numel(prior_names));
fprintf('[sim-main] %d patients × %d priors\n', N, numel(prior_names));

% ---- Observable layout ----
% The SimFunctions observe [all_species (qualified); V_T]. So res.Data has
% n_species + 1 columns: species first (in species_names.txt order), V_T
% last. Use this layout to slice the state handoff and read diameter.
n_species = numel(species_names);
V_T_col = n_species + 1;

% Evolve horizon: match build.  (Could lift to CLI arg later.)
EVOLVE_STOP = 7300;
MIN_EVOLUTION_DAYS = 120;

% Output time handling.
%   Both evolve and treat pass scalar stop_time and let the solver pick
%   output points adaptively. Passing OutputTimes vectors triggered
%   pathological behavior earlier (OOM on evolve, and a 1-time-point
%   truncation on treat — cause not fully understood yet, may be related
%   to how the accelerated SimFunction handles OutputTimes in the
%   compiled/deployed CTF). Post-hoc interpolation to a uniform grid is
%   trivial in Python downstream (interp1d), so there's no need to
%   burden SimFunction with it.

% ---- Preallocate results ----
time_cell     = cell(N, 1);
data_cell     = cell(N, 1);
status_arr    = zeros(N, 1);
reject_reason = cell(N, 1);

n_ok = 0; n_rej = 0; n_fail = 0;

% ---- Per-patient loop ----
for i = 1:N
    t_patient = tic;
    theta = params(i, :);

    % --- evolve ---
    % Two-output call form: [t, x] = sf(params, output_times). Docs call
    % this the canonical signature; single-output SimData access doesn't
    % work reliably in deployed MATLAB (property access fails with
    % "too many input arguments" in the CTF).
    try
        [t_ev, x_ev] = sf_evolve(theta, EVOLVE_STOP);
    catch ME
        status_arr(i) = -1;
        reject_reason{i} = sprintf('evolve_failed: %s', ME.message);
        n_fail = n_fail + 1;
        fprintf('[sim-main] patient %d/%d: evolve FAILED (%s)\n', i, N, ME.message);
        continue;
    end

    % sf(...) with ensemble inputs returns cells per simulation. We pass
    % a single param row, so unwrap.
    if iscell(t_ev); t_ev = t_ev{1}; end
    if iscell(x_ev); x_ev = x_ev{1}; end

    if isempty(t_ev) || isempty(x_ev)
        status_arr(i) = -1;
        reject_reason{i} = 'evolve_empty_results';
        n_fail = n_fail + 1;
        continue;
    end

    % --- diameter-crossing check ---
    V_T_trajectory = x_ev(:, V_T_col);
    diam = (6 .* V_T_trajectory ./ pi) .^ (1/3);  % cm, assuming V_T in mL
    idx = find(diam >= target_diameter, 1, 'first');

    if isempty(idx)
        status_arr(i) = 0;
        reject_reason{i} = sprintf('never_reached_diam_%.2f (max %.3f)', ...
            target_diameter, max(diam));
        n_rej = n_rej + 1;
        continue;
    end
    if t_ev(idx) < MIN_EVOLUTION_DAYS
        status_arr(i) = 0;
        reject_reason{i} = sprintf('too_fast (reached at day %.1f)', t_ev(idx));
        n_rej = n_rej + 1;
        continue;
    end

    % Slice off V_T (last col) — SF_treat's species inputs match
    % species_names exactly and don't take V_T as an IC override.
    % Clip numerical-noise negatives to zero: the 20-year evolve integration
    % can produce values like -1e-22 that SimBiology rejects as invalid IC.
    state_at_diagnosis = max(x_ev(idx, 1:n_species), 0);

    % --- treat ---
    try
        treat_input = [theta, state_at_diagnosis];
        [t_tx, x_tx] = sf_treat(treat_input, stop_time);
    catch ME
        status_arr(i) = -2;
        reject_reason{i} = sprintf('treat_failed: %s', ME.message);
        n_fail = n_fail + 1;
        fprintf('[sim-main] patient %d/%d: treat FAILED (%s)\n', i, N, ME.message);
        continue;
    end

    if iscell(t_tx); t_tx = t_tx{1}; end
    if iscell(x_tx); x_tx = x_tx{1}; end

    if isempty(t_tx) || isempty(x_tx)
        status_arr(i) = -2;
        reject_reason{i} = 'treat_empty_results';
        n_fail = n_fail + 1;
        continue;
    end

    time_cell{i}  = t_tx(:)';
    data_cell{i}  = x_tx;
    status_arr(i) = 1;
    reject_reason{i} = '';
    n_ok = n_ok + 1;
    if mod(i, 50) == 0 || i == N
        fprintf('[sim-main] patient %d/%d ok (%.2fs) [ok=%d rej=%d fail=%d]\n', ...
            i, N, toc(t_patient), n_ok, n_rej, n_fail);
    end
end

% ---- Save ----
results = struct();
results.time          = time_cell;
results.data          = data_cell;
results.status        = status_arr;
results.reject_reason = reject_reason;
results.species_names = species_names;
results.prior_names   = prior_names;
results.params        = params;
results.meta = struct( ...
    'stop_time', stop_time, ...
    'target_diameter', target_diameter, ...
    'evolve_stop', EVOLVE_STOP, ...
    'min_evolution_days', MIN_EVOLUTION_DAYS, ...
    'n_ok', n_ok, 'n_rejected', n_rej, 'n_failed', n_fail);

save(output_mat, 'results', '-v7.3');

fprintf('[sim-main] DONE n=%d ok=%d rej=%d fail=%d total=%.1fs\n', ...
    N, n_ok, n_rej, n_fail, toc(t_total));
end
