function compare_prior_update(varargin)
%COMPARE_PRIOR_UPDATE Compare simulations before vs after submodel target updates
%
% Runs N samples from the old (last committed) and new (working copy) priors
% through clinical_progression, then plots spider + trajectory comparisons.
%
% Usage:
%   compare_prior_update()                    % defaults: 50 samples, auto-detect changed params
%   compare_prior_update('n_samples', 20)     % fewer samples for quick check
%   compare_prior_update('git_ref', 'HEAD~3') % compare against older commit
%
% Outputs:
%   Saves figures to figures/prior_comparison/

%% Parse inputs
p = inputParser;
addParameter(p, 'n_samples', 50, @isnumeric);
addParameter(p, 'scenario', 'scenarios/clinical_progression.yaml', @ischar);
addParameter(p, 'priors_csv', 'parameters/pdac_priors.csv', @ischar);
addParameter(p, 'git_ref', 'HEAD', @ischar);
addParameter(p, 'seed', 42, @isnumeric);
addParameter(p, 'save_figs', true, @islogical);
parse(p, varargin{:});

N = p.Results.n_samples;
scenario_yaml = p.Results.scenario;
priors_csv = p.Results.priors_csv;
git_ref = p.Results.git_ref;
seed = p.Results.seed;
save_figs = p.Results.save_figs;

out_dir = 'figures/prior_comparison';
if save_figs && ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

%% Load old and new priors
fprintf('=== Prior Update Comparison ===\n');
fprintf('Samples per condition: %d\n', N);

% New priors (working copy)
new_priors = readtable(priors_csv);
fprintf('Loaded new priors: %d parameters from %s\n', height(new_priors), priors_csv);

% Old priors (from git)
fprintf('Retrieving old priors from %s...\n', git_ref);
old_csv_text = git_show_file(git_ref, priors_csv);
if isempty(old_csv_text)
    error('Could not retrieve %s from git ref %s', priors_csv, git_ref);
end
fprintf('  Got %d bytes from git. Writing temp file...\n', length(old_csv_text));
tmp_file = [tempname, '.csv'];
fid = fopen(tmp_file, 'w');
fprintf(fid, '%s', old_csv_text);
fclose(fid);
fprintf('  Reading temp CSV...\n');
old_priors = readtable(tmp_file);
delete(tmp_file);
fprintf('Loaded old priors: %d parameters from %s:%s\n', height(old_priors), git_ref, priors_csv);

%% Identify changed parameters
[changed, change_summary] = find_changed_params(old_priors, new_priors);
fprintf('\nChanged parameters (%d):\n', length(changed));
for i = 1:length(changed)
    s = change_summary(i);
    fprintf('  %s: median %.4g -> %.4g (sigma %.3f -> %.3f)\n', ...
        s.name, s.old_median, s.new_median, s.old_sigma, s.new_sigma);
end

if isempty(changed)
    fprintf('\nNo parameter changes detected. Nothing to compare.\n');
    return;
end

%% Sample from old and new priors
% Use shared random draws for unchanged parameters so that only the
% changed parameters differ between conditions (controlled comparison).
rng(seed);
fprintf('\nSampling %d parameter sets from each prior...\n', N);

theta_new = sample_from_priors(new_priors, N);

% Start from the new-prior draws, then overwrite only changed columns
% with draws from the old prior.
theta_old = theta_new;
rng(seed + 1);  % different seed for the changed-param draws
for ci = 1:length(changed)
    old_idx = find(strcmp(old_priors.name, changed{ci}));
    new_idx = find(strcmp(new_priors.name, changed{ci}));
    if ~isempty(old_idx) && ~isempty(new_idx)
        theta_old(:, new_idx) = sample_single_param(old_priors, old_idx, N);
    end
end
fprintf('  Controlled comparison: %d params shared, %d params resampled\n', ...
    height(new_priors) - length(changed), length(changed));

%% Run simulations
fprintf('Running %d old-prior simulations...\n', N);
[time_old, species_old] = run_batch(theta_old, old_priors, scenario_yaml);

fprintf('Running %d new-prior simulations...\n', N);
[time_new, species_new] = run_batch(theta_new, new_priors, scenario_yaml);

%% Plot comparisons
fprintf('\nGenerating comparison plots...\n');

% Key observables for clinical progression
obs_config = struct( ...
    'name', {'Tumor Volume', 'CD8 (Tumor)', 'Treg (Tumor)', ...
             'CD8/Treg Ratio', 'ECM', 'mAPC (LN)'}, ...
    'species', {{'V_T'}, {'V_T.CD8'}, {'V_T.Treg'}, ...
                {'V_T.CD8', 'V_T.Treg'}, {'V_T.ECM'}, ...
                {'V_LN.mcDC1', 'V_LN.mcDC2'}}, ...
    'transform', {'identity', 'identity', 'identity', ...
                  'ratio', 'identity', 'sum'}, ...
    'log_scale', {true, true, true, true, true, true}, ...
    'units', {'mL', 'cell/mL', 'cell/mL', '', 'mg', 'cell/mL'} ...
);

% 1. Spider plots (individual patient trajectories, old vs new)
fig_spider = plot_spider(time_old, species_old, time_new, species_new, ...
    obs_config, changed);
if save_figs
    saveas(fig_spider, fullfile(out_dir, 'spider_comparison.png'));
    fprintf('Saved spider plot\n');
end

% 2. Prior shift plot for changed parameters
fig_prior = plot_prior_shifts(old_priors, new_priors, changed, change_summary);
if save_figs
    saveas(fig_prior, fullfile(out_dir, 'prior_shifts.png'));
    fprintf('Saved prior shift plot\n');
end

fprintf('\nDone. Figures saved to %s/\n', out_dir);
end


%% ========================================================================
% SIMULATION
% =========================================================================

function [time_out, species_out] = run_batch(theta, priors, scenario_yaml)
%RUN_BATCH Run N simulations with different parameter draws
    N = size(theta, 1);
    param_names = priors.name;

    % Run first to get time vector and species list
    batch_tic = tic;
    fprintf('  [1/%d] Building model...', N);
    sbioreset;
    immune_oncology_model_PDAC;
    apply_params(model, param_names, theta(1, :));
    scenario = yaml_read_simple(scenario_yaml);

    sim_time = 0:1:365;
    if isfield(scenario, 'sim_config') && isfield(scenario.sim_config, 'stop_time')
        sim_time = 0:1:scenario.sim_config.stop_time;
    end

    fprintf(' evolving to diagnosis...');
    [model, ~, ~] = evolve_to_diagnosis(model, 'Debug', false);
    model = simulation_config(model, 'solver', 'sundials', 'time', sim_time, ...
        'abs_tolerance', 1e-9, 'rel_tolerance', 1e-6);
    fprintf(' simulating...');
    simData = sbiosimulate(model);
    time_out = simData.time;
    fprintf(' done (%.1fs)\n', toc(batch_tic));

    % Get species names
    sp_names = cell(1, length(simData.DataNames));
    for j = 1:length(simData.DataNames)
        sp_names{j} = simData.DataNames{j};
    end

    % Preallocate: species_out{j} = [N x T] matrix for species j
    nT = length(time_out);
    nSp = length(sp_names);
    species_out = struct();
    species_out.names = sp_names;
    species_out.data = zeros(N, nT, nSp);

    % Store first sim
    for j = 1:nSp
        [~, col_idx] = ismember(sp_names{j}, simData.DataNames);
        if col_idx > 0
            species_out.data(1, :, j) = simData.Data(:, col_idx)';
        end
    end

    % Run remaining sims
    n_fail = 0;
    for i = 2:N
        sim_tic = tic;
        fprintf('  [%d/%d] ', i, N);
        try
            sbioreset;
            immune_oncology_model_PDAC;
            apply_params(model, param_names, theta(i, :));
            [model, ~, ~] = evolve_to_diagnosis(model, 'Debug', false);
            model = simulation_config(model, 'solver', 'sundials', 'time', sim_time, ...
                'abs_tolerance', 1e-9, 'rel_tolerance', 1e-6);
            simData = sbiosimulate(model);

            for j = 1:nSp
                [~, col_idx] = ismember(sp_names{j}, simData.DataNames);
                if col_idx > 0
                    species_out.data(i, :, j) = simData.Data(:, col_idx)';
                end
            end
            elapsed = toc(sim_tic);
            remaining = elapsed * (N - i);
            fprintf('OK (%.1fs, ~%.0fs remaining)\n', elapsed, remaining);
        catch ME
            n_fail = n_fail + 1;
            fprintf('FAILED: %s\n', ME.message);
            species_out.data(i, :, :) = NaN;
        end
    end
    fprintf('  Batch complete: %d/%d succeeded (%.1fs total)\n', ...
        N - n_fail, N, toc(batch_tic));
end


function apply_params(model, param_names, theta_row)
%APPLY_PARAMS Set parameter values from a theta row
    for i = 1:length(param_names)
        pname = param_names{i};
        pval = theta_row(i);

        param_obj = sbioselect(model, 'Name', pname, 'Type', 'parameter');
        if ~isempty(param_obj)
            set(param_obj, 'Value', pval);
        else
            species_obj = sbioselect(model, 'Name', pname, 'Type', 'species');
            if ~isempty(species_obj)
                for s = 1:length(species_obj)
                    species_obj(s).InitialAmount = pval;
                end
            end
        end
    end
end


function vals = sample_single_param(priors, idx, N)
%SAMPLE_SINGLE_PARAM Draw N samples for one parameter
    mu = priors.dist_param1(idx);
    sigma = priors.dist_param2(idx);
    vals = exp(mu + sigma * randn(N, 1));
    if ~isnan(priors.lower_bound(idx))
        vals = max(vals, priors.lower_bound(idx));
    end
    if ~isnan(priors.upper_bound(idx))
        vals = min(vals, priors.upper_bound(idx));
    end
end


function theta = sample_from_priors(priors, N)
%SAMPLE_FROM_PRIORS Draw N samples from lognormal priors
    nP = height(priors);
    theta = zeros(N, nP);
    for i = 1:nP
        mu = priors.dist_param1(i);
        sigma = priors.dist_param2(i);
        theta(:, i) = exp(mu + sigma * randn(N, 1));

        % Apply bounds if present
        if ~isnan(priors.lower_bound(i))
            theta(:, i) = max(theta(:, i), priors.lower_bound(i));
        end
        if ~isnan(priors.upper_bound(i))
            theta(:, i) = min(theta(:, i), priors.upper_bound(i));
        end
    end
end


%% ========================================================================
% CHANGE DETECTION
% =========================================================================

function [changed, summary] = find_changed_params(old_priors, new_priors)
%FIND_CHANGED_PARAMS Identify parameters whose priors differ
    changed = {};
    summary = struct('name', {}, 'old_median', {}, 'new_median', {}, ...
                     'old_sigma', {}, 'new_sigma', {});

    for i = 1:height(new_priors)
        pname = new_priors.name{i};
        old_idx = find(strcmp(old_priors.name, pname));

        if isempty(old_idx)
            % New parameter — count as changed
            changed{end+1} = pname; %#ok<AGROW>
            summary(end+1) = struct('name', pname, ...
                'old_median', NaN, 'new_median', exp(new_priors.dist_param1(i)), ...
                'old_sigma', NaN, 'new_sigma', new_priors.dist_param2(i)); %#ok<AGROW>
            continue;
        end

        old_mu = old_priors.dist_param1(old_idx);
        old_sig = old_priors.dist_param2(old_idx);
        new_mu = new_priors.dist_param1(i);
        new_sig = new_priors.dist_param2(i);

        % Flag if median shifted >5% or sigma changed >0.01
        if abs(new_mu - old_mu) > 0.05 || abs(new_sig - old_sig) > 0.01
            changed{end+1} = pname; %#ok<AGROW>
            summary(end+1) = struct('name', pname, ...
                'old_median', exp(old_mu), 'new_median', exp(new_mu), ...
                'old_sigma', old_sig, 'new_sigma', new_sig); %#ok<AGROW>
        end
    end
end


function text = git_show_file(ref, filepath)
%GIT_SHOW_FILE Retrieve file content from a git ref
    [status, text] = system(sprintf('git show %s:%s 2>/dev/null', ref, filepath));
    if status ~= 0
        text = '';
    end
end


%% ========================================================================
% PLOTTING
% =========================================================================

function fig = plot_spider(time_old, sp_old, time_new, sp_new, obs_config, changed)
%PLOT_SPIDER Individual patient trajectories (spider/spaghetti), old vs new
%
% Each virtual patient is a thin line; median is thick. Left column = old
% prior, right column = new prior, same y-axis limits for comparison.

    n_obs = length(obs_config);
    fig = figure('Position', [50, 50, 1000, 300 * n_obs], 'Color', 'white');
    tl = tiledlayout(n_obs, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    colors_old = [0.7, 0.3, 0.3];
    colors_new = [0.2, 0.5, 0.7];

    for k = 1:n_obs
        obs = obs_config(k);

        y_old = extract_observable(sp_old, obs);
        y_new = extract_observable(sp_new, obs);

        if isempty(y_old) || isempty(y_new)
            nexttile; title(sprintf('%s (not found)', obs.name));
            nexttile;
            continue;
        end

        % Shared y-axis limits across old/new panels
        all_vals = [y_old(:); y_new(:)];
        all_vals = all_vals(all_vals > 0 & isfinite(all_vals));
        if isempty(all_vals), all_vals = [1e-3; 1]; end
        if obs.log_scale
            y_lo = prctile(all_vals, 1);
            y_hi = prctile(all_vals, 99);
        else
            y_lo = 0;
            y_hi = prctile(all_vals, 99) * 1.1;
        end

        % --- Old prior (left) ---
        nexttile; hold on;
        N_old = size(y_old, 1);
        for i = 1:N_old
            plot(time_old, y_old(i, :), '-', 'Color', [colors_old, 0.15], 'LineWidth', 0.5);
        end
        plot(time_old, nanmedian(y_old, 1), '-', 'Color', colors_old, 'LineWidth', 2.5);

        if obs.log_scale, set(gca, 'YScale', 'log'); end
        ylim([y_lo, y_hi]);
        ylabel(sprintf('%s (%s)', obs.name, obs.units), 'FontSize', 10);
        xlabel('Day'); set(gca, 'FontSize', 10); grid on; box on;
        if k == 1, title('Old Prior', 'FontSize', 13, 'Color', colors_old); end

        % --- New prior (right) ---
        nexttile; hold on;
        N_new = size(y_new, 1);
        for i = 1:N_new
            plot(time_new, y_new(i, :), '-', 'Color', [colors_new, 0.15], 'LineWidth', 0.5);
        end
        plot(time_new, nanmedian(y_new, 1), '-', 'Color', colors_new, 'LineWidth', 2.5);

        if obs.log_scale, set(gca, 'YScale', 'log'); end
        ylim([y_lo, y_hi]);
        xlabel('Day'); set(gca, 'FontSize', 10); grid on; box on;
        if k == 1, title('New Prior', 'FontSize', 13, 'Color', colors_new); end
    end

    title(tl, sprintf('Spider Plot: Prior Update (%s)', strjoin(changed, ', ')), ...
        'FontSize', 15, 'FontWeight', 'bold');
end


function fig = plot_prior_shifts(old_priors, new_priors, changed, summary)
%PLOT_PRIOR_SHIFTS Show old vs new prior distributions for changed params
    n = length(changed);
    fig = figure('Position', [100, 100, 400 * min(n, 3), 300 * ceil(n/3)], 'Color', 'white');
    tl = tiledlayout(ceil(n/3), min(n, 3), 'TileSpacing', 'compact', 'Padding', 'compact');

    for i = 1:n
        nexttile;
        s = summary(i);

        % Old prior
        old_idx = find(strcmp(old_priors.name, s.name));
        if ~isempty(old_idx) && ~isnan(s.old_median)
            old_mu = old_priors.dist_param1(old_idx);
            old_sig = old_priors.dist_param2(old_idx);
            x_lo = exp(old_mu - 3*old_sig);
            x_hi = exp(old_mu + 3*old_sig);
        else
            x_lo = s.new_median / 10;
            x_hi = s.new_median * 10;
        end

        % New prior
        new_idx = find(strcmp(new_priors.name, s.name));
        new_mu = new_priors.dist_param1(new_idx);
        new_sig = new_priors.dist_param2(new_idx);
        x_lo = min(x_lo, exp(new_mu - 3*new_sig));
        x_hi = max(x_hi, exp(new_mu + 3*new_sig));

        x = linspace(x_lo, x_hi, 300);
        hold on;

        if ~isnan(s.old_median)
            y_old = lognpdf(x, old_mu, old_sig);
            fill([x, fliplr(x)], [y_old, zeros(size(y_old))], ...
                [0.7, 0.3, 0.3], 'FaceAlpha', 0.3, 'EdgeColor', [0.7, 0.3, 0.3], 'LineWidth', 1.5);
        end

        y_new = lognpdf(x, new_mu, new_sig);
        fill([x, fliplr(x)], [y_new, zeros(size(y_new))], ...
            [0.2, 0.5, 0.7], 'FaceAlpha', 0.3, 'EdgeColor', [0.2, 0.5, 0.7], 'LineWidth', 1.5);

        title(strrep(s.name, '_', '\_'), 'FontSize', 12);
        xlabel('Value');
        ylabel('Density');
        set(gca, 'FontSize', 10);

        % Annotate
        if ~isnan(s.old_median)
            text(0.02, 0.95, sprintf('Old: %.3g (\\sigma=%.2f)', s.old_median, s.old_sigma), ...
                'Units', 'normalized', 'Color', [0.7, 0.3, 0.3], 'FontSize', 9, ...
                'VerticalAlignment', 'top');
        end
        text(0.02, 0.82, sprintf('New: %.3g (\\sigma=%.2f)', s.new_median, s.new_sigma), ...
            'Units', 'normalized', 'Color', [0.2, 0.5, 0.7], 'FontSize', 9, ...
            'VerticalAlignment', 'top');
    end

    title(tl, 'Prior Distributions: Old vs New', 'FontSize', 14, 'FontWeight', 'bold');
end


%% ========================================================================
% OBSERVABLE EXTRACTION
% =========================================================================

function y = extract_observable(sp, obs)
%EXTRACT_OBSERVABLE Extract an observable from species data [N x T]
    switch obs.transform
        case 'identity'
            idx = find(strcmp(sp.names, obs.species{1}));
            if isempty(idx)
                y = [];
                return;
            end
            y = sp.data(:, :, idx);

        case 'ratio'
            idx1 = find(strcmp(sp.names, obs.species{1}));
            idx2 = find(strcmp(sp.names, obs.species{2}));
            if isempty(idx1) || isempty(idx2)
                y = [];
                return;
            end
            y = sp.data(:, :, idx1) ./ max(sp.data(:, :, idx2), 1e-30);

        case 'sum'
            y = zeros(size(sp.data, 1), size(sp.data, 2));
            for s = 1:length(obs.species)
                idx = find(strcmp(sp.names, obs.species{s}));
                if ~isempty(idx)
                    y = y + sp.data(:, :, idx);
                end
            end

        otherwise
            y = [];
    end
end


function scenario = yaml_read_simple(filepath)
%YAML_READ_SIMPLE Minimal YAML reader for scenario files
    fid = fopen(filepath, 'r');
    if fid == -1, error('Cannot open: %s', filepath); end

    scenario = struct();
    current_parent = '';

    while ~feof(fid)
        line = fgetl(fid);
        if isempty(line) || startsWith(strtrim(line), '#'), continue; end

        stripped = strtrim(line);
        indent = length(line) - length(stripped);

        if indent == 0, current_parent = ''; end

        if contains(stripped, ':')
            colon_idx = find(stripped == ':', 1, 'first');
            key = strtrim(stripped(1:colon_idx-1));
            rest = '';
            if colon_idx < length(stripped)
                rest = strtrim(stripped(colon_idx+1:end));
            end

            if ~isempty(rest) && ~startsWith(rest, '|')
                num = str2double(rest);
                if ~isnan(num), value = num;
                elseif startsWith(rest, '''') && endsWith(rest, '''')
                    value = rest(2:end-1);
                elseif startsWith(rest, '"') && endsWith(rest, '"')
                    value = rest(2:end-1);
                else
                    value = rest;
                end

                if indent == 0
                    scenario.(key) = value;
                elseif ~isempty(current_parent)
                    if ~isfield(scenario, current_parent) || ~isstruct(scenario.(current_parent))
                        scenario.(current_parent) = struct();
                    end
                    scenario.(current_parent).(key) = value;
                end
            else
                if indent == 0
                    scenario.(key) = struct();
                    current_parent = key;
                end
            end
        end
    end
    fclose(fid);
end