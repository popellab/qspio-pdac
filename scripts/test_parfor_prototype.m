function test_parfor_prototype(n_patients, n_workers, use_init)
%TEST_PARFOR_PROTOTYPE Validate parfor + SimBiology viability for PDAC model.
%
% Runs `n_patients` random draws through the PDAC model twice — once serial,
% once with `parfor` + a local parpool — and compares timing and basic output.
%
% Usage (from pdac-build root):
%   matlab -batch "addpath('scripts'); test_parfor_prototype(10, 4, true)"
%
% Args:
%   n_patients  - number of patient draws to simulate (default 10)
%   n_workers   - parfor worker count (default 4)
%   use_init    - if true, call evolve_to_diagnosis before each sim (production-like)
%
% Intent: run on one Rockfish node with --cpus-per-task=N before committing to
% rewriting batch_worker.m.

    if nargin < 1, n_patients = 10; end
    if nargin < 2, n_workers = 4; end
    if nargin < 3, use_init = false; end

    fprintf('\n=== test_parfor_prototype: n_patients=%d n_workers=%d use_init=%d ===\n', ...
        n_patients, n_workers, use_init);
    fprintf('Node: %s\n', getenv('SLURMD_NODENAME'));

    % --- Build model (same path as batch_worker.m uses) ---
    startup;  % PDAC setup

    fprintf('\n[setup] Building PDAC model...\n');
    t0 = tic;
    params_in = parameters_PDAC();      %#ok<NASGU> used by script below
    immune_oncology_model_PDAC;          % script that creates `model` using params_in
    fprintf('  Model built in %.1fs\n', toc(t0));

    % Accelerate once (SimBiology accelerated models don't serialize cleanly
    % in older MATLAB; we're testing R2024a here)
    fprintf('[setup] Accelerating model...\n');
    t0 = tic;
    try
        sbioaccelerate(model);
        fprintf('  Accelerated in %.1fs\n', toc(t0));
    catch accel_err
        fprintf('  accel failed: %s (continuing unaccelerated)\n', accel_err.message);
    end

    % --- Draw random parameter sets from priors CSV (lognormal marginals) ---
    priors_tbl = readtable('parameters/pdac_priors.csv');
    priors_tbl = priors_tbl(strcmp(priors_tbl.distribution, 'lognormal'), :);
    param_names_csv = priors_tbl.name;
    n_params = height(priors_tbl);
    rng(2025);
    patient_vals = zeros(n_patients, n_params);
    for j = 1:n_params
        mu_log = priors_tbl.dist_param1(j);
        sigma_log = priors_tbl.dist_param2(j);
        patient_vals(:, j) = exp(mu_log + sigma_log * randn(n_patients, 1));
    end
    fprintf('[setup] Sampled %d values for %d params from priors CSV\n', ...
        n_patients, n_params);

    % --- Configure model for baseline_no_treatment scenario ---
    if use_init
        fprintf('[setup] Configuring baseline_no_treatment sim (stop_time=1 day)\n');
        model = simulation_config(model, ...
            'solver', 'sundials', ...
            'time', 0:0.5:1, ...
            'abs_tolerance', 1e-9, ...
            'rel_tolerance', 1e-6);
    end

    % Suppress SimBiology complex-number warning (fires millions of times from
    % TCR quadratic / cancer_module ^(2/3) terms during ODE integration).
    warning('off', 'SimBiology:SimFunction:COMPLEX_DATA');

    % --- Serial loop ---
    fprintf('\n[serial] Running %d patients serially (use_init=%d)...\n', n_patients, use_init);
    t_serial_start = tic;
    serial_results = cell(n_patients, 1);
    serial_status = zeros(n_patients, 1);
    for i = 1:n_patients
        ti = tic;
        try
            m = copyobj(model);
            v = make_variant(m, param_names_csv, patient_vals(i, :), i);
            if use_init
                try
                    [m, ic_success, ~] = evolve_to_diagnosis(m, 'Variant', v);
                catch ic_err
                    fprintf('  [serial %d] IC err: %s\n', i, ic_err.message);
                    serial_status(i) = 0;
                    continue;
                end
                if ~ic_success
                    fprintf('  [serial %d] IC rejected (%.2fs)\n', i, toc(ti));
                    serial_status(i) = 0;
                    delete(m);
                    continue;
                end
            end
            sd = sbiosimulate(m, [], v);
            serial_results{i} = sd;
            serial_status(i) = 1;
            delete(m);
            fprintf('  [serial %d] ok (%.2fs)\n', i, toc(ti));
        catch err
            fprintf('  [serial %d] FAIL: %s\n', i, err.message);
        end
    end
    t_serial = toc(t_serial_start);
    fprintf('[serial] total=%.1fs per-patient=%.2fs success=%d/%d\n', ...
        t_serial, t_serial/n_patients, sum(serial_status==1), n_patients);

    % --- Parfor loop ---
    fprintf('\n[parfor] Opening parpool(%d)...\n', n_workers);
    p = gcp('nocreate');
    if ~isempty(p) && p.NumWorkers ~= n_workers
        delete(p);
        p = [];
    end
    if isempty(p)
        t0 = tic;
        parpool('local', n_workers);
        fprintf('  pool up in %.1fs\n', toc(t0));
    end

    fprintf('[parfor] Running %d patients with parfor...\n', n_patients);
    t_par_start = tic;
    par_results = cell(n_patients, 1);
    par_status = zeros(n_patients, 1);
    % Explicit broadcast: parfor's static analyzer can't see `model` when it's
    % assigned by a script side-effect (immune_oncology_model_PDAC). Aliasing
    % here forces the broadcast.
    model_bcast = model;
    names_bcast = param_names_csv;
    vals_bcast = patient_vals;
    use_init_bcast = use_init;
    parfor i = 1:n_patients
        ti = tic;
        % Suppress the same warning on each worker
        warning('off', 'SimBiology:SimFunction:COMPLEX_DATA'); %#ok<PFOUS>
        try
            m = copyobj(model_bcast);
            v = make_variant(m, names_bcast, vals_bcast(i, :), i);
            if use_init_bcast
                try
                    [m, ic_success, ~] = evolve_to_diagnosis(m, 'Variant', v);
                catch ic_err
                    fprintf('  [parfor %d] IC err: %s\n', i, ic_err.message);
                    par_status(i) = 0;
                    continue;
                end
                if ~ic_success
                    par_status(i) = 0;
                    delete(m);
                    continue;
                end
            end
            sd = sbiosimulate(m, [], v);
            par_results{i} = sd;
            par_status(i) = 1;
            delete(m);
            fprintf('  [parfor %d] ok (%.2fs)\n', i, toc(ti));
        catch err
            fprintf('  [parfor %d] FAIL: %s\n', i, err.message);
        end
    end
    t_par = toc(t_par_start);
    fprintf('[parfor] total=%.1fs per-patient=%.2fs success=%d/%d\n', ...
        t_par, t_par/n_patients, sum(par_status==1), n_patients);

    % --- Comparison ---
    fprintf('\n=== RESULTS ===\n');
    fprintf('Serial:   %6.1fs  %6.2fs/patient  %d/%d ok\n', ...
        t_serial, t_serial/n_patients, sum(serial_status==1), n_patients);
    fprintf('Parfor:   %6.1fs  %6.2fs/patient  %d/%d ok  (%.1fx speedup)\n', ...
        t_par, t_par/n_patients, sum(par_status==1), n_patients, t_serial/t_par);
    fprintf('Efficiency: %.0f%% of ideal (%.1fx on %d workers)\n', ...
        100 * (t_serial/t_par) / n_workers, t_serial/t_par, n_workers);

    % Basic output check
    match_count = 0;
    for i = 1:n_patients
        if serial_status(i)==1 && par_status(i)==1 ...
                && isequal(size(serial_results{i}.Data), size(par_results{i}.Data))
            match_count = match_count + 1;
        end
    end
    fprintf('Output size matches: %d/%d\n', match_count, n_patients);

    fprintf('\n=== test_parfor_prototype complete ===\n');
end


function v = make_variant(model, names, values, patient_idx)
    vname = sprintf('p%05d', patient_idx);
    v = addvariant(model, vname);
    for j = 1:length(names)
        p = sbioselect(model, 'Type', 'parameter', 'Name', names{j});
        if ~isempty(p)
            addcontent(v, {'parameter', names{j}, 'Value', values(j)});
        end
    end
end