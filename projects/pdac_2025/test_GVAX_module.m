%% GVAX Module Testing Script
%
% Comprehensive testing script for GVAX module functionality including:
% - GVAX pulse dosing with varying schedules and strengths
% - Parameter sensitivity (Emax, EC50) analysis
% - Immune cascade visualization from APC → T cell → tumor killing
% - Combination with nivolumab testing

clear; close all; sbioreset;

% Run startup from base directory
% Get the directory of this script file
script_dir = fileparts(mfilename('fullpath'));
base_dir = fileparts(fileparts(script_dir));
startup_path = fullfile(base_dir, 'startup.m');

if exist(startup_path, 'file')
    run(startup_path);
else
    error('Could not find startup.m. Expected at: %s', startup_path);
end

%% Configuration
fprintf('=== GVAX Module Testing ===\n');

%% Setup Base Model
fprintf('\n=== Setting up base model ===\n');

% Setup base model
immune_oncology_model_PDAC;

% Verify GVAX + Cyclophosphamide components were added
% Search for GVAX_cells species in V_ID (intradermal injection site)
gvax_cells = sbioselect(model, 'Name', 'GVAX_cells', 'Type', 'species');
k_gvax_clearance = sbioselect(model, 'Name', 'k_GVAX_clearance', 'Type', 'parameter');
k_gmcsf_prod = sbioselect(model, 'Name', 'k_GMCSF_prod', 'Type', 'parameter');
k_apc_recruit_id = sbioselect(model, 'Name', 'k_APC_recruit_ID', 'Type', 'parameter');

% Check for cyclophosphamide components
cy_species = sbioselect(model, 'Name', 'Cy', 'Type', 'species');
k_cy_clear = sbioselect(model, 'Name', 'k_Cy_clear', 'Type', 'parameter');
k_cy_treg_deplete = sbioselect(model, 'Name', 'k_Cy_Treg_deplete', 'Type', 'parameter');

if ~isempty(cy_species) && ~isempty(k_cy_clear) && ~isempty(k_cy_treg_deplete)
    fprintf('✅ Cyclophosphamide module components successfully added\n');
    fprintf('   Cy species: %.0f mg (in %s)\n', get(cy_species, 'InitialAmount'), get(cy_species.Parent, 'Name'));
    fprintf('   k_Cy_clear: %.3f 1/day\n', get(k_cy_clear, 'Value'));
    fprintf('   k_Cy_Treg_deplete: %.3f 1/day\n', get(k_cy_treg_deplete, 'Value'));
else
    fprintf('❌ Cyclophosphamide module components not all found:\n');
    fprintf('   Cy species: %s\n', mat2str(~isempty(cy_species)));
    fprintf('   k_Cy_clear: %s\n', mat2str(~isempty(k_cy_clear)));
    fprintf('   k_Cy_Treg_deplete: %s\n', mat2str(~isempty(k_cy_treg_deplete)));
end

% Verify it's in the correct compartment (V_ID for intradermal injection)
if ~isempty(gvax_cells)
    compartment_name = get(gvax_cells.Parent, 'Name');
    if ~strcmp(compartment_name, 'V_ID')
        warning('⚠️ GVAX_cells found in %s instead of V_ID (intradermal injection site)', compartment_name);
    end
end

if ~isempty(gvax_cells) && ~isempty(k_gvax_clearance) && ~isempty(k_gmcsf_prod) && ~isempty(k_apc_recruit_id)
    fprintf('✅ GVAX module components successfully added\n');
    fprintf('   GVAX_cells species: %.0f cells (in %s)\n', get(gvax_cells, 'InitialAmount'), get(gvax_cells.Parent, 'Name'));
    fprintf('   k_GVAX_clearance: %.3f 1/day\n', get(k_gvax_clearance, 'Value'));
    fprintf('   k_GMCSF_prod: %.3f nmol/(cell*day)\n', get(k_gmcsf_prod, 'Value'));
    fprintf('   k_APC_recruit_ID: %.3f cell/day\n', get(k_apc_recruit_id, 'Value'));
else
    fprintf('❌ GVAX module components not all found:\n');
    fprintf('   GVAX_cells: %s\n', mat2str(~isempty(gvax_cells)));
    fprintf('   k_GVAX_clearance: %s\n', mat2str(~isempty(k_gvax_clearance)));
    fprintf('   k_GMCSF_prod: %s\n', mat2str(~isempty(k_gmcsf_prod)));
    fprintf('   k_APC_recruit_ID: %s\n', mat2str(~isempty(k_apc_recruit_id)));
end

% Check if GVAX antigen release reaction was added
gvax_antigen_rxn = sbioselect(model, 'Type', 'reaction', 'Name', 'GVAX_antigen_release');
if ~isempty(gvax_antigen_rxn)
    fprintf('✅ GVAX antigen release reaction successfully added\n');
    fprintf('   Reaction: %s\n', get(gvax_antigen_rxn, 'Reaction'));
    fprintf('   Rate: %s\n', get(gvax_antigen_rxn, 'ReactionRate'));
else
    fprintf('❌ GVAX antigen release reaction was NOT added\n');
    
    % Check if P1 exists to help debug
    P1_species = sbioselect(model, 'Name', 'P1', 'Type', 'species');
    if ~isempty(P1_species)
        fprintf('   P1 species found in: ');
        for i = 1:length(P1_species)
            fprintf('%s ', P1_species(i).Parent.Name);
        end
        fprintf('\n');
    else
        fprintf('   P1 species not found in model\n');
    end
end

% Print current parameter value and show how to manually set it
k_APC_mig_param = sbioselect(model, 'Name', 'k_APC_mig', 'Type', 'parameter');
if ~isempty(k_APC_mig_param)
    fprintf('Current k_APC_mig value: %.2f %s\n', get(k_APC_mig_param, 'Value'), get(k_APC_mig_param, 'ValueUnits'));
else
    fprintf('⚠️ k_APC_mig parameter not found in model\n');
end

% Example: How to manually set a parameter value by hand
% k_APC_mig_param = sbioselect(model, 'Name', 'k_APC_mig', 'Type', 'parameter');
% if ~isempty(k_APC_mig_param)
%     set(k_APC_mig_param, 'Value', 2.0);  % Set to 2.0 instead of default 4.0
%     fprintf('Manually set k_APC_mig to: %.2f %s\n', get(k_APC_mig_param, 'Value'), get(k_APC_mig_param, 'ValueUnits'));
% end

% Set initial conditions once for the base model
fprintf('⏳ Establishing initial conditions...\n');

% Add output function for debugging
% config = getconfigset(model);
% set(config, 'OutputFcn', @debugOutputFcn);

try
    [model, ic_success, ~] = initial_conditions(model);

    if ~ic_success
        error('❌ Initial conditions could not be established');
    end
    fprintf('✅ Initial conditions established successfully\n');

catch ME
    error('❌ Initial conditions setup failed: %s', ME.message);
end

% Custom debug output function
function status = debugOutputFcn(t, y, flag, varargin)
    status = 0;
    if strcmp(flag, '')  % Called during integration
        if ~isempty(t) && length(t) > 0
            fprintf('DEBUG: t=%.3f, max(y)=%.2e, any_inf=%d, any_nan=%d\n', ...
                t(end), max(abs(y(:))), any(isinf(y(:))), any(isnan(y(:))));

            % Stop if values get too large
            if max(abs(y(:))) > 1e12
                fprintf('❌ STOPPING: Values exceeded 1e12\n');
                status = 1;  % Stop integration
            end
        end
    end
end



%% Section 1: GVAX Dosing Framework
fprintf('\n=== Section 1: GVAX Dosing Framework ===\n');

% Define GVAX pulse schedules
gvax_schedules = {
    struct('name', 'Control (No GVAX)', 'times', [], 'strengths', []), ...
    % struct('name', 'Single Pulse (Day 0)', 'times', 0, 'strengths', 5e8), ...
    % struct('name', 'Double Pulse (Days 0+21)', 'times', [0, 21], 'strengths', [5e8, 5e8]), ...
    struct('name', 'Triple Pulse (Days 21+42+63)', 'times', [21, 42], 'strengths', [5e8, 5e8])
};

% Simulation settings
sim_time = 0:1:365;  % 100 days for faster initial testing
results_schedules = cell(length(gvax_schedules), 1);

% Test each schedule
for i = 1:length(gvax_schedules)
    schedule = gvax_schedules{i};
    fprintf('Testing: %s\n', schedule.name);
    
    % Create model copy
    test_model = copyobj(model);
    
    % Setup GVAX + Cy dosing schedule using schedule_dosing
    dose_schedule = [];
    if ~isempty(schedule.times)
        % Convert schedule to the format expected by schedule_dosing
        gvax_dose = schedule.strengths(1); % Direct cell count
        gvax_schedule = [schedule.times(1), 21, length(schedule.times)-1]; % [start, interval, repeat]
        cy_schedule = [schedule.times(1)-1, 21, length(schedule.times)-1]; % 1 day before GVAX

        % Use existing schedule_dosing function with both GVAX and Cy
        dose_schedule = schedule_dosing({'GVAX', 'Cy'}, ...
            'GVAX_dose', gvax_dose, 'GVAX_schedule', gvax_schedule, ...
            'Cy_dose', 200, 'Cy_schedule', cy_schedule, ...
            'patientBSA', 1.9);
    end
    
    % Configure simulation
    test_model = simulation_config(test_model, 'solver', 'sundials', 'time', sim_time, ...
                                   'abs_tolerance', 1e-6, 'rel_tolerance', 1e-9);
    
    % Run simulation
    try
        tic;
        results_schedules{i} = sbiosimulate(test_model, dose_schedule);
        fprintf('  ✅ Completed in %.2f seconds\n', toc);
        
        % Quick check of GVAX cells
        try
            gvax_data = select(results_schedules{i}, {'Name', 'GVAX_cells'});
            max_cells = max(gvax_data.Data);
            fprintf('  📊 Max GVAX cells: %.1e\n', max_cells);
        catch
            fprintf('  ⚠️ Could not extract GVAX cells data\n');
        end
    catch ME
        fprintf('  ❌ Failed: %s\n', ME.message);
        results_schedules{i} = [];
        continue;
    end
end

%% Section 2: Parameter Sweep Design
% fprintf('\n=== Section 2: Parameter Sweep Design ===\n');

% % Define parameter variations for new GVAX implementation
% k_recruit_values = [5e5, 1e6, 2e6, 5e6]; % cell/(mL·day)
% k_mature_values = [0.05, 0.1, 0.2, 0.5]; % 1/day
% ec50_values = [0.25, 0.5, 1.0, 2.0]; % dimensionless

% % Create parameter sweep matrix (simplified for initial testing)
% param_combinations = cell(length(k_recruit_values) * length(ec50_values), 1);
% idx = 1;
% for k = 1:length(k_recruit_values)
%     for e = 1:length(ec50_values)
%         param_combinations{idx} = struct('k_recruit', k_recruit_values(k), ...
%                                         'k_mature', k_mature_values(min(k, length(k_mature_values))), ...
%                                         'ec50', ec50_values(e));
%         idx = idx + 1;
%     end
% end

% fprintf('Testing %d parameter combinations\n', length(param_combinations));

% % Test parameter sweep with single pulse schedule
% results_params = cell(length(param_combinations), 1);
% base_schedule = gvax_schedules{2}; % Single pulse

% for i = 1:length(param_combinations)
%     params_test = param_combinations{i};
%     fprintf('Testing k_recruit=%.1e, k_mature=%.2f, EC50=%.2f\n', ...
%             params_test.k_recruit, params_test.k_mature, params_test.ec50);
    
%     % Create model copy
%     test_model = copyobj(model);
    
%     % Set parameter values for new GVAX implementation
%     set(sbioselect(test_model, 'Name', 'k_GVAX_recruit'), 'Value', params_test.k_recruit);
%     set(sbioselect(test_model, 'Name', 'k_GVAX_mature'), 'Value', params_test.k_mature);
%     set(sbioselect(test_model, 'Name', 'EC50_GVAX_recruit'), 'Value', params_test.ec50);
%     set(sbioselect(test_model, 'Name', 'EC50_GVAX_mature'), 'Value', params_test.ec50);
    
%     % Setup dosing (single pulse) using schedule_dosing
%     gvax_dose = 2.0 * 1e8; % Scale dimensionless signal to cell count
%     dose_schedule = schedule_dosing('GVAX', 'GVAX_dose', gvax_dose, 'GVAX_schedule', [0, 21, 0]);
    
%     % Configure simulation
%     test_model = simulation_config(test_model, 'solver', 'sundials', 'time', sim_time, ...
%                                    'abs_tolerance', 1e-6, 'rel_tolerance', 1e-9);
    
%     % Run simulation
%     try
%         results_params{i} = sbiosimulate(test_model, dose_schedule);
%         fprintf('  ✅ Completed\n');
%     catch ME
%         fprintf('  ❌ Failed: %s\n', ME.message);
%         results_params{i} = [];
%     end
% end

%% Summary Analysis
fprintf('\n=== Summary Analysis ===\n');

% Schedule comparison
if any(~cellfun(@isempty, results_schedules))
    fprintf('\n📊 Schedule Effect Summary:\n');
    for i = 1:length(results_schedules)
        if isempty(results_schedules{i}), continue; end
        schedule_name = gvax_schedules{i}.name;
        try
            tumor = select(results_schedules{i}, {'Name','C_total'});
            if isempty(tumor), continue; end
            initial_tumor = tumor.Data(1);
            final_tumor = tumor.Data(end);
            best_response = ((min(tumor.Data)/initial_tumor)-1)*100;
            
            fprintf('  %s:\n', schedule_name);
            fprintf('    Final tumor: %.2e cells (%.1f%% vs initial)\n', ...
                    final_tumor, (final_tumor/initial_tumor-1)*100);
            fprintf('    Best response: %.1f%%\n', best_response);
            
            % Check for APC enhancement at injection site and lymph node
            if ~strcmp(schedule_name, 'Control (No GVAX)')
                mapc_id_data = select(results_schedules{i}, {'Name', 'mAPC', 'Type', 'species', 'Compartment', 'V_ID'});
                mapc_ln_data = select(results_schedules{i}, {'Name', 'mAPC', 'Type', 'species', 'Compartment', 'V_LN'});
                if ~isempty(mapc_id_data)
                    peak_mapc_id = max(mapc_id_data.Data);
                    fprintf('    Peak mAPCs (V_ID): %.1e cells\n', peak_mapc_id);
                end
                if ~isempty(mapc_ln_data)
                    peak_mapc_ln = max(mapc_ln_data.Data);
                    fprintf('    Peak mAPCs (V_LN): %.1e cells\n', peak_mapc_ln);
                end
            end
        catch
            fprintf('  %s: Analysis failed\n', schedule_name);
        end
    end
end

%% Detailed Metrics for GVAX Treatment
if length(results_schedules) >= 2 && ~isempty(results_schedules{2})
    fprintf('\n=== Detailed GVAX Treatment Metrics ===\n');
    gvax_result = results_schedules{2};

    try
        % Extract intradermal injection site metrics
        fprintf('\n📍 Intradermal Injection Site (V_ID):\n');

        % GVAX cells
        gvax_cells_data = select(gvax_result, {'Name', 'GVAX_cells', 'Compartment', 'V_ID'});
        if ~isempty(gvax_cells_data)
            peak_gvax = max(gvax_cells_data.Data);
            fprintf('   Peak GVAX cells: %.2e (target: ~5e8 at dosing)\n', peak_gvax);
        end

        % GM-CSF (stored as amount in nanomole, convert to concentration)
        gmcsf_data = select(gvax_result, {'Name', 'GMCSF', 'Compartment', 'V_ID'});
        V_ID_vol = 1e-4;  % Injection site volume in liters
        if ~isempty(gmcsf_data)
            peak_gmcsf_amount = max(gmcsf_data.Data);  % nanomole
            peak_gmcsf_conc = peak_gmcsf_amount / V_ID_vol;  % nanomole/L = nM
            fprintf('   Peak GM-CSF: %.3f nM [%.2e nmol] (target: 1-10 nM for APC recruitment)\n', peak_gmcsf_conc, peak_gmcsf_amount);
        end

        % P1_GVAX antigen (stored as amount in nanomole, convert to concentration)
        p1_gvax_data = select(gvax_result, {'Name', 'P1_GVAX', 'Compartment', 'V_ID'});
        if ~isempty(p1_gvax_data)
            peak_p1_gvax_amount = max(p1_gvax_data.Data);  % nanomole
            peak_p1_gvax_conc = peak_p1_gvax_amount / V_ID_vol;  % nanomole/L = nM
            fprintf('   Peak P1_GVAX antigen: %.1f nM [%.2e nmol] (target: 10-100 nM at injection site)\n', peak_p1_gvax_conc, peak_p1_gvax_amount);
        end

        % APCs at injection site
        apc_id_data = select(gvax_result, {'Name', 'APC', 'Compartment', 'V_ID'});
        if ~isempty(apc_id_data)
            peak_apc = max(apc_id_data.Data);
            fprintf('   Peak APCs recruited: %.2e cells (target: >5e4 for effective priming)\n', peak_apc);
        end

        % Mature APCs at injection site
        mapc_id_data = select(gvax_result, {'Name', 'mAPC', 'Compartment', 'V_ID'});
        if ~isempty(mapc_id_data)
            peak_mapc = max(mapc_id_data.Data);
            fprintf('   Peak mAPCs: %.2e cells (target: >1e4 for T cell activation)\n', peak_mapc);
        end

    catch ME
        fprintf('   (Some injection site metrics unavailable: %s)\n', ME.message);
    end

    try
        % Extract lymph node metrics
        fprintf('\n📍 Lymph Node (V_LN):\n');

        % Mature APCs in lymph node
        mapc_ln_data = select(gvax_result, {'Name', 'mAPC', 'Compartment', 'V_LN'});
        if ~isempty(mapc_ln_data)
            peak_mapc_ln = max(mapc_ln_data.Data);
            auc_mapc_ln = trapz(mapc_ln_data.Time, mapc_ln_data.Data);
            fprintf('   Peak mAPCs: %.2e cells (target: >1e3 for T cell priming)\n', peak_mapc_ln);
            fprintf('   mAPC AUC: %.2e cell·days (sustained priming)\n', auc_mapc_ln);
        end

        % Activated CD8 T cells
        acd8_ln_data = select(gvax_result, {'Name', 'aCD8', 'Compartment', 'V_LN'});
        if ~isempty(acd8_ln_data)
            peak_acd8 = max(acd8_ln_data.Data);
            fprintf('   Peak activated CD8: %.2e cells (target: >1e5 for tumor infiltration)\n', peak_acd8);
        end

        % Naive CD8 depletion
        ncd8_ln_data = select(gvax_result, {'Name', 'nCD8', 'Compartment', 'V_LN'});
        if ~isempty(ncd8_ln_data)
            initial_ncd8 = ncd8_ln_data.Data(1);
            min_ncd8 = min(ncd8_ln_data.Data);
            depletion = (1 - min_ncd8/initial_ncd8) * 100;
            fprintf('   Naive CD8 depletion: %.1f%% (indicates T cell activation)\n', depletion);
        end

    catch ME
        fprintf('   (Some lymph node metrics unavailable: %s)\n', ME.message);
    end

    try
        % Extract tumor response metrics
        fprintf('\n🎯 Tumor Response:\n');

        % Tumor burden
        tumor_data = select(gvax_result, {'Name', 'C_total'});
        if ~isempty(tumor_data)
            initial_tumor = tumor_data.Data(1);
            final_tumor = tumor_data.Data(end);
            min_tumor = min(tumor_data.Data);
            best_response = ((min_tumor/initial_tumor) - 1) * 100;
            final_change = ((final_tumor/initial_tumor) - 1) * 100;

            [~, nadir_idx] = min(tumor_data.Data);
            time_to_nadir = tumor_data.Time(nadir_idx);

            fprintf('   Best response: %.1f%% (target: >30%% for clinical benefit)\n', best_response);
            fprintf('   Time to nadir: %.1f days\n', time_to_nadir);
            fprintf('   Final change: %.1f%%\n', final_change);
        end

        % CD8 T cells in tumor
        cd8_tumor_data = select(gvax_result, {'Name', 'CD8', 'Compartment', 'V_T'});
        if ~isempty(cd8_tumor_data)
            initial_cd8 = cd8_tumor_data.Data(1);
            peak_cd8 = max(cd8_tumor_data.Data);
            final_cd8 = cd8_tumor_data.Data(end);
            cd8_fold_change = peak_cd8 / max(initial_cd8, 1);
            fprintf('   Peak CD8 T cells: %.2e cells (%.1fx vs baseline)\n', peak_cd8, cd8_fold_change);
            fprintf('   CD8/Cancer (peak): %.5f (target: >0.001 for efficacy)\n', peak_cd8/min_tumor);
        end

    catch ME
        fprintf('   (Some tumor metrics unavailable: %s)\n', ME.message);
    end

    try
        % Extract detailed T cell and immunosuppression metrics
        fprintf('\n🔬 Detailed Tumor Microenvironment:\n');

        % T cell subsets in tumor
        cd8_total = select(gvax_result, {'Name', 'CD8', 'Compartment', 'V_T'});
        if ~isempty(cd8_total)
            peak_cd8_total = max(cd8_total.Data);
            final_cd8_total = cd8_total.Data(end);

            % Try to get effector subset
            try
                teff_data = select(gvax_result, {'Name', 'Teff', 'Compartment', 'V_T'});
                if ~isempty(teff_data)
                    peak_teff = max(teff_data.Data);
                    final_teff = teff_data.Data(end);
                    fprintf('   Effector CD8 (peak): %.2e cells (%.1f%% of total CD8)\n', peak_teff, 100*peak_teff/peak_cd8_total);
                    fprintf('   Effector CD8 (final): %.2e cells\n', final_teff);
                end
            catch
                fprintf('   Effector CD8: Not tracked separately (using total CD8)\n');
            end
        end

        % Regulatory T cells
        try
            treg_data = select(gvax_result, {'Name', 'Treg', 'Compartment', 'V_T'});
            if ~isempty(treg_data)
                peak_treg = max(treg_data.Data);
                final_treg = treg_data.Data(end);
                cd8_final = cd8_total.Data(end);
                treg_cd8_ratio = final_treg / cd8_final;
                fprintf('   Tregs (peak): %.2e cells\n', peak_treg);
                fprintf('   Tregs (final): %.2e cells\n', final_treg);
                fprintf('   Treg/CD8 ratio: %.3f (target: <0.5 for effective killing, <0.1 ideal)\n', treg_cd8_ratio);
                if treg_cd8_ratio > 1.0
                    fprintf('   ⚠️ Treg/CD8 ratio > 1.0 - CD8 killing severely suppressed!\n');
                end
            end
        catch
            fprintf('   Tregs: Data unavailable\n');
        end

        % MDSCs
        try
            mdsc_data = select(gvax_result, {'Name', 'MDSC', 'Compartment', 'V_T'});
            if ~isempty(mdsc_data)
                peak_mdsc = max(mdsc_data.Data);
                final_mdsc = mdsc_data.Data(end);
                tumor_final = tumor_data.Data(end);
                mdsc_cancer_ratio = final_mdsc / tumor_final;
                fprintf('   MDSCs (peak): %.2e cells\n', peak_mdsc);
                fprintf('   MDSCs (final): %.2e cells\n', final_mdsc);
                fprintf('   MDSC/Cancer ratio: %.3f (target: <0.1, PDAC baseline ~0.05-0.15)\n', mdsc_cancer_ratio);
            end
        catch
            fprintf('   MDSCs: Data unavailable\n');
        end

        % Tumor growth analysis
        tumor_data = select(gvax_result, {'Name', 'C_total'});
        if ~isempty(tumor_data)
            initial_tumor = tumor_data.Data(1);
            final_tumor = tumor_data.Data(end);

            % Calculate apparent growth rate
            time_days = tumor_data.Time(end) - tumor_data.Time(1);
            fold_change = final_tumor / initial_tumor;
            if fold_change > 1
                apparent_doubling_time = time_days * log(2) / log(fold_change);
                fprintf('   Apparent tumor doubling time: %.1f days (PDAC clinical: 50-150 days)\n', apparent_doubling_time);
            end

            % Estimate net killing rate
            % Find time point with peak CD8
            [peak_cd8, peak_idx] = max(cd8_total.Data);
            tumor_at_peak_cd8 = tumor_data.Data(peak_idx);

            % Calculate tumor change during peak CD8 period
            if peak_idx < length(tumor_data.Data) - 10
                post_peak_window = 10; % days after peak
                tumor_change_rate = (tumor_data.Data(peak_idx+post_peak_window) - tumor_at_peak_cd8) / post_peak_window;
                fprintf('   Tumor change rate at peak CD8: %.2e cells/day\n', tumor_change_rate);
                if tumor_change_rate > 0
                    fprintf('   ⚠️ Tumor growing despite peak CD8 infiltration!\n');
                end
            end
        end

        % Check for exhaustion markers or checkpoints
        try
            pdl1_data = select(gvax_result, {'Name', 'PD_L1', 'Compartment', 'V_T'});
            if ~isempty(pdl1_data)
                peak_pdl1 = max(pdl1_data.Data);
                fprintf('   PD-L1 (peak): %.2e (checkpoint inhibition)\n', peak_pdl1);
            end
        catch
            % PD-L1 may not be tracked
        end

        fprintf('\n🧬 Immune Cell Populations:\n');

        % CD4 helper T cells
        try
            cd4_data = select(gvax_result, {'Name', 'CD4', 'Compartment', 'V_T'});
            if ~isempty(cd4_data)
                peak_cd4 = max(cd4_data.Data);
                final_cd4 = cd4_data.Data(end);
                cd4_cd8_ratio = final_cd4 / cd8_total.Data(end);
                fprintf('   CD4 helper T cells (peak): %.2e cells\n', peak_cd4);
                fprintf('   CD4 helper T cells (final): %.2e cells\n', final_cd4);
                fprintf('   CD4/CD8 ratio: %.2f (healthy range: 1-2)\n', cd4_cd8_ratio);
            end
        catch
            fprintf('   CD4 helper T cells: Not tracked\n');
        end

        % Th1 cells (if tracked separately)
        try
            th1_data = select(gvax_result, {'Name', 'Th1', 'Compartment', 'V_T'});
            if ~isempty(th1_data)
                peak_th1 = max(th1_data.Data);
                final_th1 = th1_data.Data(end);
                fprintf('   Th1 cells (peak): %.2e cells (anti-tumor)\n', peak_th1);
                fprintf('   Th1 cells (final): %.2e cells\n', final_th1);
            end
        catch
            % Th1 may not be tracked
        end

        % CD8 exhaustion
        try
            cd8_exh_data = select(gvax_result, {'Name', 'CD8_exh', 'Compartment', 'V_T'});
            if ~isempty(cd8_exh_data)
                final_exh = cd8_exh_data.Data(end);
                total_cd8_with_exh = cd8_total.Data(end) + final_exh;
                exh_fraction = final_exh / total_cd8_with_exh;
                fprintf('   Exhausted CD8 (final): %.2e cells\n', final_exh);
                fprintf('   CD8 exhaustion fraction: %.1f%% (target: <50%%)\n', exh_fraction * 100);
                if exh_fraction > 0.5
                    fprintf('   ⚠️ >50%% CD8 exhausted - effector function compromised\n');
                end
            end
        catch
            % Exhaustion may not be tracked
        end

        fprintf('\n🏭 Tumor Microenvironment:\n');

        % Macrophages
        try
            m1_data = select(gvax_result, {'Name', 'Mac_M1', 'Compartment', 'V_T'});
            m2_data = select(gvax_result, {'Name', 'Mac_M2', 'Compartment', 'V_T'});
            if ~isempty(m1_data) && ~isempty(m2_data)
                peak_m1 = max(m1_data.Data);
                peak_m2 = max(m2_data.Data);
                final_m1 = m1_data.Data(end);
                final_m2 = m2_data.Data(end);
                m2_m1_ratio = final_m2 / max(final_m1, 1);
                fprintf('   M1 macrophages (peak): %.2e cells (anti-tumor)\n', peak_m1);
                fprintf('   M2 macrophages (peak): %.2e cells (pro-tumor)\n', peak_m2);
                fprintf('   M2/M1 ratio: %.2f (PDAC typical: >1, target: <1)\n', m2_m1_ratio);
                if m2_m1_ratio > 2
                    fprintf('   ⚠️ M2-dominant TME - immunosuppressive\n');
                end
            end
        catch
            fprintf('   Macrophages: Not tracked\n');
        end

        % Fibroblasts/CAFs
        try
            % Try enhanced fibroblast module first
            apsc_data = select(gvax_result, {'Name', 'aPSC', 'Compartment', 'V_T'});
            if ~isempty(apsc_data)
                peak_apsc = max(apsc_data.Data);
                final_apsc = apsc_data.Data(end);
                apsc_cancer_ratio = final_apsc / tumor_data.Data(end);
                fprintf('   Activated PSCs (peak): %.2e cells\n', peak_apsc);
                fprintf('   aPSC/Cancer ratio: %.2f (PDAC range: 0.1-3.0)\n', apsc_cancer_ratio);
            else
                % Try original CAF module
                caf_data = select(gvax_result, {'Name', 'CAF', 'Compartment', 'V_T'});
                if ~isempty(caf_data)
                    peak_caf = max(caf_data.Data);
                    final_caf = caf_data.Data(end);
                    caf_cancer_ratio = final_caf / tumor_data.Data(end);
                    fprintf('   CAFs (peak): %.2e cells\n', peak_caf);
                    fprintf('   CAF/Cancer ratio: %.2f (PDAC range: 0.1-3.0)\n', caf_cancer_ratio);
                end
            end
        catch
            fprintf('   Fibroblasts: Not tracked\n');
        end

        % ECM
        try
            ecm_data = select(gvax_result, {'Name', 'ECM', 'Compartment', 'V_T'});
            v_t_data = select(gvax_result, {'Name', 'V_T'});
            if ~isempty(ecm_data) && ~isempty(v_t_data)
                peak_ecm = max(ecm_data.Data);
                final_ecm = ecm_data.Data(end);
                final_vol_mL = v_t_data.Data(end) * 1000; % L to mL
                ecm_density = final_ecm / final_vol_mL; % mg/mL
                fprintf('   ECM (peak): %.2e mg\n', peak_ecm);
                fprintf('   ECM density: %.1f mg/mL (PDAC range: 60-1500 mg/mL)\n', ecm_density);
                if ecm_density > 500
                    fprintf('   ⚠️ Dense ECM - barrier to T cell infiltration\n');
                end
            end
        catch
            fprintf('   ECM: Not tracked\n');
        end

        fprintf('\n🧪 Cytokines & Chemokines:\n');

        % CXCL12 (T cell exclusion)
        try
            cxcl12_data = select(gvax_result, {'Name', 'CXCL12', 'Compartment', 'V_T'});
            if ~isempty(cxcl12_data)
                peak_cxcl12 = max(cxcl12_data.Data);
                final_cxcl12 = cxcl12_data.Data(end);
                fprintf('   CXCL12 (peak): %.2f nM (T cell exclusion factor)\n', peak_cxcl12);
                fprintf('   CXCL12 (final): %.2f nM (target: <5 nM for infiltration)\n', final_cxcl12);
                if final_cxcl12 > 5
                    fprintf('   ⚠️ High CXCL12 - T cell exclusion active\n');
                end
            end
        catch
            % CXCL12 may not be tracked
        end

        % IL-2 (T cell proliferation)
        try
            il2_data = select(gvax_result, {'Name', 'IL2', 'Compartment', 'V_LN'});
            if ~isempty(il2_data)
                peak_il2 = max(il2_data.Data);
                fprintf('   IL-2 in LN (peak): %.3f nM (T cell proliferation)\n', peak_il2);
                if peak_il2 > 0.1
                    fprintf('   ✅ Strong IL-2 signal for T cell expansion\n');
                end
            end
        catch
            % IL-2 may not be tracked
        end

        % TGF-β (immunosuppression)
        try
            tgfb_data = select(gvax_result, {'Name', 'TGFb', 'Compartment', 'V_T'});
            if ~isempty(tgfb_data)
                peak_tgfb = max(tgfb_data.Data);
                final_tgfb = tgfb_data.Data(end);
                fprintf('   TGF-β (peak): %.3f nM (immunosuppressive)\n', peak_tgfb);
                fprintf('   TGF-β (final): %.3f nM (target: <0.1 nM)\n', final_tgfb);
                if final_tgfb > 0.1
                    fprintf('   ⚠️ Elevated TGF-β - drives Treg expansion and CD8 suppression\n');
                end
            end
        catch
            % TGF-β may not be tracked
        end

        % IL-6 (pro-inflammatory, CAF/cancer signaling)
        try
            il6_data = select(gvax_result, {'Name', 'IL6', 'Compartment', 'V_T'});
            if ~isempty(il6_data)
                peak_il6 = max(il6_data.Data);
                final_il6 = il6_data.Data(end);
                fprintf('   IL-6 (peak): %.3f nM (inflammation/CAF signaling)\n', peak_il6);
                fprintf('   IL-6 (final): %.3f nM (PDAC typical: 0.01-1 nM)\n', final_il6);
            end
        catch
            % IL-6 may not be tracked
        end

        % Check naive CD8 in lymph node more carefully
        ncd8_ln_data = select(gvax_result, {'Name', 'nCD8', 'Compartment', 'V_LN'});
        if ~isempty(ncd8_ln_data)
            initial_ncd8 = ncd8_ln_data.Data(1);
            min_ncd8 = min(ncd8_ln_data.Data);
            final_ncd8 = ncd8_ln_data.Data(end);
            [~, min_idx] = min(ncd8_ln_data.Data);
            time_at_min = ncd8_ln_data.Time(min_idx);

            fprintf('\n📊 Naive CD8 Dynamics (V_LN):\n');
            fprintf('   Initial: %.2e cells/clone (tumor-specific)\n', initial_ncd8);
            fprintf('   Total tumor-specific naive CD8: %.2e cells (×120 clones)\n', initial_ncd8 * 120);
            fprintf('   Note: Model tracks per-clone populations, healthy LN has ~1e7-1e8 total T cells (all specificities)\n');
            fprintf('   Minimum: %.2e cells/clone at day %.1f\n', min_ncd8, time_at_min);
            fprintf('   Final: %.2e cells/clone\n', final_ncd8);
            fprintf('   Max depletion: %.2f%% (target: >20%% for strong activation)\n', (1 - min_ncd8/initial_ncd8)*100);

            if min_ncd8 == initial_ncd8
                fprintf('   ⚠️ No naive CD8 depletion - T cell activation NOT working!\n');
            elseif (1 - min_ncd8/initial_ncd8)*100 < 10
                fprintf('   ⚠️ Low naive CD8 depletion (<10%%) - weak T cell activation\n');
            elseif (1 - min_ncd8/initial_ncd8)*100 > 20
                fprintf('   ✅ Strong T cell activation (>20%% depletion)\n');
            end
        end

    catch ME
        fprintf('   (Detailed diagnostics failed: %s)\n', ME.message);
    end
end

%% Key Metrics Statistics
fprintf('\n=== Key Simulation Metrics ===\n');

% Tumor burden
try
    C1 = select(gvax_result, {'Name', 'C1'});
    VT = select(gvax_result, {'Name', 'V_T'});

    fprintf('\n📈 Tumor Burden:\n');
    if ~isempty(C1)
        pct_change_C1 = ((C1.Data(end) - C1.Data(1))/C1.Data(1))*100;
        fprintf('   Cancer cells (C1): %.2e → %.2e cells (%+.1f%%)\n', ...
            C1.Data(1), C1.Data(end), pct_change_C1);
        fprintf('      Target: Decrease\n');
    end
    if ~isempty(VT)
        pct_change_VT = ((VT.Data(end) - VT.Data(1))/VT.Data(1))*100;
        fprintf('   Tumor volume (V_T): %.3f → %.3f mL (%+.1f%%)\n', ...
            VT.Data(1), VT.Data(end), pct_change_VT);
    end
catch
    fprintf('   (Unable to extract tumor burden metrics)\n');
end

% GVAX products
try
    fprintf('\n💉 GVAX Products:\n');

    GMCSF = select(gvax_result, {'Name', 'GMCSF', 'Compartment', 'V_ID'});
    if ~isempty(GMCSF)
        fprintf('   GM-CSF (V_ID): Peak %.3f nM, Final %.3f nM\n', ...
            max(GMCSF.Data), GMCSF.Data(end));
        fprintf('      Target: >0.05 nM for APC recruitment\n');
    end

    P1 = select(gvax_result, {'Name', 'P1_GVAX', 'Compartment', 'V_ID'});
    if ~isempty(P1)
        fprintf('   P1_GVAX (V_ID): Peak %.1f nM, Final %.3f nM\n', ...
            max(P1.Data), P1.Data(end));
        fprintf('      Target: 1-10 nM for effective presentation\n');
        if max(P1.Data) < 1
            fprintf('      ⚠️ Peak P1_GVAX < 1 nM - may be insufficient\n');
        elseif max(P1.Data) > 10
            fprintf('      ⚠️ Peak P1_GVAX > 10 nM - may be excessive\n');
        else
            fprintf('      ✅ Peak P1_GVAX in target range\n');
        end
    end
catch
    fprintf('   (Unable to extract GVAX product metrics)\n');
end

% APC dynamics
try
    fprintf('\n🎯 APC Dynamics:\n');

    APC_ID = select(gvax_result, {'Name', 'APC', 'Compartment', 'V_ID'});
    if ~isempty(APC_ID)
        fprintf('   APCs (V_ID): %.2e → Peak %.2e → Final %.2e cells\n', ...
            APC_ID.Data(1), max(APC_ID.Data), APC_ID.Data(end));
        fprintf('      Target: >1e6 cells for vaccine response\n');
        if max(APC_ID.Data) > 1e6
            fprintf('      ✅ Strong APC recruitment to injection site\n');
        else
            fprintf('      ⚠️ Weak APC recruitment (<1e6)\n');
        end
    end

    mAPC_LN = select(gvax_result, {'Name', 'mAPC', 'Compartment', 'V_LN'});
    if ~isempty(mAPC_LN)
        fprintf('   mAPCs (V_LN): %.2e → Peak %.2e → Final %.2e cells\n', ...
            mAPC_LN.Data(1), max(mAPC_LN.Data), mAPC_LN.Data(end));
        fprintf('      Target: >1e5 cells for T cell priming\n');
        if max(mAPC_LN.Data) > 1e5
            fprintf('      ✅ Sufficient mAPC migration to LN\n');
        else
            fprintf('      ⚠️ Low mAPC migration (<1e5)\n');
        end
    end
catch
    fprintf('   (Unable to extract APC metrics)\n');
end

% T cell activation & infiltration
try
    fprintf('\n🦠 T Cell Activation & Infiltration:\n');

    nCD8 = select(gvax_result, {'Name', 'nCD8', 'Compartment', 'V_LN'});
    if ~isempty(nCD8)
        depletion_pct = (1 - min(nCD8.Data)/nCD8.Data(1))*100;
        fprintf('   Naive CD8 (V_LN): %.2e → Min %.2e cells/clone\n', ...
            nCD8.Data(1), min(nCD8.Data));
        fprintf('      Depletion: %.1f%% (Target: >20%% for strong activation)\n', depletion_pct);
        if depletion_pct > 20
            fprintf('      ✅ Strong T cell activation\n');
        else
            fprintf('      ⚠️ Weak T cell activation\n');
        end
    end

    CD8_T = select(gvax_result, {'Name', 'CD8', 'Compartment', 'V_T'});
    if ~isempty(CD8_T)
        fold_increase = CD8_T.Data(end)/max(CD8_T.Data(1), 1);
        fprintf('   CD8 T cells (V_T): %.2e → Peak %.2e → Final %.2e cells\n', ...
            CD8_T.Data(1), max(CD8_T.Data), CD8_T.Data(end));
        fprintf('      Fold change: %.1fx\n', fold_increase);
    end

    if ~isempty(CD8_T)
        C1 = select(gvax_result, {'Name', 'C1'});
        if ~isempty(C1)
            cd8_cancer_ratio = CD8_T.Data ./ C1.Data;
            fprintf('   CD8/Cancer ratio: %.4f → Peak %.4f → Final %.4f\n', ...
                cd8_cancer_ratio(1), max(cd8_cancer_ratio), cd8_cancer_ratio(end));
            fprintf('      Target: >0.01 for effective infiltration\n');
            if cd8_cancer_ratio(end) > 0.01
                fprintf('      ✅ Effective T cell infiltration\n');
            else
                fprintf('      ⚠️ Low T cell infiltration (<0.01)\n');
            end
        end
    end
catch
    fprintf('   (Unable to extract T cell metrics)\n');
end

% T cell dysfunction
try
    fprintf('\n⚠️  T Cell Dysfunction:\n');

    CD8_exh = select(gvax_result, {'Name', 'CD8_exh', 'Compartment', 'V_T'});
    CD8_T = select(gvax_result, {'Name', 'CD8', 'Compartment', 'V_T'});
    if ~isempty(CD8_exh) && ~isempty(CD8_T)
        exh_fraction_initial = CD8_exh.Data(1) ./ (CD8_T.Data(1) + CD8_exh.Data(1) + 1);
        exh_fraction_final = CD8_exh.Data(end) ./ (CD8_T.Data(end) + CD8_exh.Data(end) + 1);
        fprintf('   CD8 exhaustion: %.1f%% → %.1f%% (Target: <50%%)\n', ...
            exh_fraction_initial*100, exh_fraction_final*100);
        if exh_fraction_final > 0.5
            fprintf('      ⚠️ >50%% CD8 exhausted - effector function compromised\n');
        else
            fprintf('      ✅ Exhaustion within acceptable range\n');
        end
    end
catch
    fprintf('   (Unable to extract exhaustion metrics)\n');
end

% Immunosuppression
try
    fprintf('\n🛡️ Immunosuppressive Cells:\n');

    Treg = select(gvax_result, {'Name', 'Treg', 'Compartment', 'V_T'});
    if ~isempty(Treg)
        fprintf('   Tregs (V_T): %.2e → Peak %.2e → Final %.2e cells\n', ...
            Treg.Data(1), max(Treg.Data), Treg.Data(end));
    end

    if ~isempty(Treg)
        CD8_T = select(gvax_result, {'Name', 'CD8', 'Compartment', 'V_T'});
        if ~isempty(CD8_T)
            treg_cd8_ratio = Treg.Data ./ (CD8_T.Data + 1);
            fprintf('   Treg/CD8 ratio: %.2f → Peak %.2f → Final %.2f\n', ...
                treg_cd8_ratio(1), max(treg_cd8_ratio), treg_cd8_ratio(end));
            fprintf('      Target: <0.5 for effective immunity\n');
            if treg_cd8_ratio(end) > 0.5
                fprintf('      ⚠️ High Treg/CD8 ratio - strong suppression\n');
            else
                fprintf('      ✅ Treg/CD8 ratio acceptable\n');
            end
        end
    end

    MDSC = select(gvax_result, {'Name', 'MDSC', 'Compartment', 'V_T'});
    if ~isempty(MDSC)
        fprintf('   MDSCs (V_T): %.2e → %.2e cells (Target: Low)\n', ...
            MDSC.Data(1), MDSC.Data(end));
    end
catch
    fprintf('   (Unable to extract immunosuppressive cell metrics)\n');
end

% Myeloid cells
try
    fprintf('\n🔬 Myeloid Cell Polarization:\n');

    M1 = select(gvax_result, {'Name', 'Mac_M1', 'Compartment', 'V_T'});
    M2 = select(gvax_result, {'Name', 'Mac_M2', 'Compartment', 'V_T'});

    if ~isempty(M1)
        fprintf('   M1 macrophages: %.2e → %.2e cells (Target: High)\n', ...
            M1.Data(1), M1.Data(end));
    end
    if ~isempty(M2)
        fprintf('   M2 macrophages: %.2e → %.2e cells (Target: Low)\n', ...
            M2.Data(1), M2.Data(end));
    end

    if ~isempty(M1) && ~isempty(M2)
        m2_m1_ratio_initial = M2.Data(1) / max(M1.Data(1), 1);
        m2_m1_ratio_final = M2.Data(end) / max(M1.Data(end), 1);
        fprintf('   M2/M1 ratio: %.2f → %.2f (Target: <1.0)\n', ...
            m2_m1_ratio_initial, m2_m1_ratio_final);
        if m2_m1_ratio_final > 1
            fprintf('      ⚠️ M2-dominant (pro-tumor)\n');
        else
            fprintf('      ✅ M1-dominant (anti-tumor)\n');
        end
    end
catch
    fprintf('   (Unable to extract myeloid cell metrics)\n');
end

% TME factors
try
    fprintf('\n🌐 Tumor Microenvironment Factors:\n');

    CXCL12 = select(gvax_result, {'Name', 'CXCL12', 'Compartment', 'V_T'});
    if ~isempty(CXCL12)
        fprintf('   CXCL12: %.3f → %.3f nM (Target: <5 nM for infiltration)\n', ...
            CXCL12.Data(1), CXCL12.Data(end));
        if CXCL12.Data(end) > 5
            fprintf('      ⚠️ High CXCL12 - T cell exclusion active\n');
        else
            fprintf('      ✅ CXCL12 permissive for T cell infiltration\n');
        end
    end

    TGFb = select(gvax_result, {'Name', 'TGFb', 'Compartment', 'V_T'});
    if ~isempty(TGFb)
        fprintf('   TGF-β: %.3f → %.3f nM (Target: <0.1 nM)\n', ...
            TGFb.Data(1), TGFb.Data(end));
        if TGFb.Data(end) > 0.1
            fprintf('      ⚠️ Elevated TGF-β - drives Treg expansion and CD8 suppression\n');
        else
            fprintf('      ✅ TGF-β in acceptable range\n');
        end
    end

    IL2 = select(gvax_result, {'Name', 'IL2', 'Compartment', 'V_T'});
    if ~isempty(IL2)
        fprintf('   IL-2: Peak %.3f nM, Final %.3f nM (Target: >0.1 nM)\n', ...
            max(IL2.Data), IL2.Data(end));
        if max(IL2.Data) > 0.1
            fprintf('      ✅ Sufficient IL-2 for T cell expansion\n');
        else
            fprintf('      ⚠️ Low IL-2 - may limit T cell proliferation\n');
        end
    end

    ECM = select(gvax_result, {'Name', 'ECM', 'Compartment', 'V_T'});
    if ~isempty(ECM)
        ecm_pct_change = ((ECM.Data(end) - ECM.Data(1))/ECM.Data(1))*100;
        fprintf('   ECM: %.2e → %.2e nmol (%+.1f%%, Target: Low/Decrease)\n', ...
            ECM.Data(1), ECM.Data(end), ecm_pct_change);
    end
catch
    fprintf('   (Unable to extract TME factor metrics)\n');
end

fprintf('\n=== GVAX Testing Complete ===\n');
fprintf('\nNext steps:\n');
fprintf('  1. Review key metrics above\n');
fprintf('  2. Verify GM-CSF drives APC recruitment to injection site\n');
fprintf('  3. Check mAPC migration from V_ID to V_LN enables T cell priming\n');
fprintf('  4. Confirm CD8 T cell infiltration into tumor (V_T)\n');
fprintf('  5. Assess tumor response kinetics and durability\n');
