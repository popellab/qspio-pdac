%% Enhanced Fibroblast Module Testing Script
%
% Tests the enhanced PSC-based fibroblast module with:
% - Species verification (qPSC, aPSC, PDGF, CXCL12, IL6, ECM)
% - Initial condition scenarios (zero vs realistic PSC populations)
% - Baseline dynamics (0-90 days, no treatment)
% - Key stromal metrics extraction

clear; close all; sbioreset; startup;

% Add parameter management path
addpath(fullfile(pwd, 'core'));

%% Configuration
fprintf('=== Enhanced Fibroblast Module Testing ===\n');

%% Setup Base Model
fprintf('\n=== Setting up base model ===\n');

% Setup base model with ENHANCED fibroblast module
immune_oncology_model_PDAC;  % This should call fibroblast_module_enhanced

%% Verify Enhanced Module Components
fprintf('\n=== Verifying enhanced module components ===\n');

% Check for new PSC species
qPSC_sp = sbioselect(model, 'Name', 'qPSC', 'Type', 'species');
aPSC_sp = sbioselect(model, 'Name', 'aPSC', 'Type', 'species');
ECM_sp = sbioselect(model, 'Name', 'ECM', 'Type', 'species');

% Check for new growth factor/chemokine species
PDGF_sp = sbioselect(model, 'Name', 'PDGF', 'Type', 'species');
CXCL12_sp = sbioselect(model, 'Name', 'CXCL12', 'Type', 'species');
IL6_sp = sbioselect(model, 'Name', 'IL6', 'Type', 'species');

% Check for new parameters
k_apsc_prolif = sbioselect(model, 'Name', 'k_apsc_prolif', 'Type', 'parameter');
CXCL12_50_Texcl = sbioselect(model, 'Name', 'CXCL12_50_Texcl', 'Type', 'parameter');

% Report findings
fprintf('\n📊 Species Check:\n');
fprintf('  qPSC (quiescent PSCs): %s\n', mat2str(~isempty(qPSC_sp)));
fprintf('  aPSC (activated PSCs): %s\n', mat2str(~isempty(aPSC_sp)));
fprintf('  ECM: %s\n', mat2str(~isempty(ECM_sp)));
fprintf('  PDGF: %s\n', mat2str(~isempty(PDGF_sp)));
fprintf('  CXCL12: %s\n', mat2str(~isempty(CXCL12_sp)));
fprintf('  IL-6: %s\n', mat2str(~isempty(IL6_sp)));

fprintf('\n📊 Parameter Check:\n');
fprintf('  k_apsc_prolif: %s\n', mat2str(~isempty(k_apsc_prolif)));
fprintf('  CXCL12_50_Texcl: %s\n', mat2str(~isempty(CXCL12_50_Texcl)));

% Check if enhanced module is loaded
enhanced_loaded = ~isempty(qPSC_sp) && ~isempty(aPSC_sp) && ~isempty(CXCL12_sp);

if enhanced_loaded
    fprintf('\n✅ Enhanced fibroblast module successfully loaded\n');
else
    fprintf('\n⚠️ Enhanced module components not found - may be using original module\n');
    fprintf('   Check that immune_oncology_model_PDAC.m calls fibroblast_module_enhanced()\n');
end

%% Set Initial Conditions
fprintf('\n=== Establishing initial conditions ===\n');

try
    [model, ic_success, ~] = initial_conditions(model);

    if ~ic_success
        error('❌ Initial conditions could not be established');
    end
    fprintf('✅ Initial conditions established successfully\n');

catch ME
    error('❌ Initial conditions setup failed: %s', ME.message);
end

%% Define Test Scenario
fprintf('\n=== Defining test scenario ===\n');

% Realistic PSC populations: 4% of pancreatic tissue, 20% activated
qPSC_init = 0.04 * 0.80 * 4.7e6;  % ~150,000 cells
aPSC_init = 0.04 * 0.20 * 4.7e6;  % ~38,000 cells

fprintf('Testing with realistic PSC populations:\n');
fprintf('  qPSC initial: %.1e cells\n', qPSC_init);
fprintf('  aPSC initial: %.1e cells\n', aPSC_init);

% Simulation settings
sim_time = 0:0.5:90;  % 90 days baseline dynamics

%% Run Simulation
fprintf('\n=== Running simulation ===\n');

% Create model copy
test_model = copyobj(model);

% Set initial PSC populations if enhanced module present
if enhanced_loaded
    qPSC_test = sbioselect(test_model, 'Name', 'qPSC', 'Type', 'species');
    aPSC_test = sbioselect(test_model, 'Name', 'aPSC', 'Type', 'species');

    if ~isempty(qPSC_test)
        set(qPSC_test, 'InitialAmount', qPSC_init);
    end
    if ~isempty(aPSC_test)
        set(aPSC_test, 'InitialAmount', aPSC_init);
    end
end

% Configure simulation
test_model = simulation_config(test_model, 'solver', 'sundials', 'time', sim_time, ...
                               'abs_tolerance', 1e-9, 'rel_tolerance', 1e-6);

% Run simulation
try
    tic;
    results = sbiosimulate(test_model);
    fprintf('✅ Simulation completed in %.2f seconds\n', toc);

    % Extract key metrics
    try
        if enhanced_loaded
            qPSC_data = select(results, {'Name', 'qPSC'});
            aPSC_data = select(results, {'Name', 'aPSC'});
            ECM_data = select(results, {'Name', 'ECM', 'Compartment', 'V_T'});
            C1_data = select(results, {'Name', 'C1'});

            fprintf('\n📊 Day 90 Metrics:\n');
            fprintf('   qPSC: %.2e cells\n', qPSC_data.Data(end));
            fprintf('   aPSC: %.2e cells\n', aPSC_data.Data(end));
            fprintf('   aPSC/Cancer: %.3f (target: 0.1-3.0)\n', aPSC_data.Data(end)/C1_data.Data(end));

            % Check for new chemokines and growth factors
            % Get current tumor volume to calculate concentrations
            try
                V_T_data = select(results, {'Name', 'V_T'});
                V_T_mL = V_T_data.Data(end) * 1000;  % Convert L to mL
                V_T_L = V_T_data.Data(end);  % Keep in L for mg/L calculations

                CXCL12_data = select(results, {'Name', 'CXCL12'});
                IL6_data = select(results, {'Name', 'IL6'});
                PDGF_data = select(results, {'Name', 'PDGF'});
                TGFb_data = select(results, {'Name', 'TGFb'});

                % Calculate concentrations (pg/mL for cytokines, mg/L for ECM) from total amount and current V_T
                CXCL12_conc = CXCL12_data.Data(end) / V_T_mL;
                IL6_conc = IL6_data.Data(end) / V_T_mL;
                PDGF_conc = PDGF_data.Data(end) / V_T_mL;
                TGFb_conc = TGFb_data.Data(end) / V_T_mL;
                ECM_conc = ECM_data.Data(end) / V_T_L;  % mg/L

                fprintf('   V_T: %.2f mL\n', V_T_mL);
                fprintf('   CXCL12: %.1f pg/mL = %.2e pg total (target conc: 8-80 pg/mL)\n', CXCL12_conc, CXCL12_data.Data(end));
                fprintf('   IL-6: %.1f pg/mL = %.2e pg total (target conc: 0.2-20 pg/mL)\n', IL6_conc, IL6_data.Data(end));
                fprintf('   PDGF: %.1f pg/mL = %.2e pg total (target conc: 0.2-24 pg/mL)\n', PDGF_conc, PDGF_data.Data(end));
                fprintf('   TGF-β: %.1f pg/mL = %.2e pg total (target conc: 1.2-5 pg/mL)\n', TGFb_conc, TGFb_data.Data(end));
                fprintf('   ECM: %.1f mg/L = %.2e mg total (target conc: 60-1500 mg/L)\n', ECM_conc, ECM_data.Data(end));
            catch
                fprintf('   (Some chemokines/growth factors unavailable)\n');
            end

            % Check T cell infiltration
            try
                CD8_data = select(results, {'Name', 'CD8', 'Compartment', 'V_T'});
                fprintf('   CD8 T cells: %.2e cells\n', CD8_data.Data(end));
                fprintf('   CD8/Cancer: %.4f (target: 0.0001-0.001, PDAC immune desert)\n', CD8_data.Data(end)/C1_data.Data(end));
            catch
                fprintf('   (CD8 data unavailable)\n');
            end

            % Check myeloid cells (MDSCs and macrophages)
            try
                MDSC_data = select(results, {'Name', 'MDSC'});
                M1_data = select(results, {'Name', 'Mac_M1'});
                M2_data = select(results, {'Name', 'Mac_M2'});
                fprintf('   MDSCs: %.2e cells (MDSC/Cancer: %.4f, target: 0.01-0.1)\n', MDSC_data.Data(end), MDSC_data.Data(end)/C1_data.Data(end));
                fprintf('   M1 macrophages: %.2e cells\n', M1_data.Data(end));
                fprintf('   M2 macrophages: %.2e cells (M2/M1: %.2f, target: >1)\n', M2_data.Data(end), M2_data.Data(end)/max(M1_data.Data(end),1));
            catch
                fprintf('   (Myeloid data unavailable)\n');
            end
        else
            % Original module
            Fib_data = select(results, {'Name', 'Fib'});
            CAF_data = select(results, {'Name', 'CAF'});
            ECM_data = select(results, {'Name', 'ECM', 'Compartment', 'V_T'});
            C1_data = select(results, {'Name', 'C1'});

            fprintf('\n📊 Day 90 Metrics (Original Module):\n');
            fprintf('   Fib: %.2e cells\n', Fib_data.Data(end));
            fprintf('   CAF: %.2e cells\n', CAF_data.Data(end));
            fprintf('   CAF/Cancer: %.3f\n', CAF_data.Data(end)/C1_data.Data(end));
            fprintf('   ECM: %.2e nmol\n', ECM_data.Data(end));
        end
    catch
        fprintf('⚠️ Could not extract metrics\n');
    end

catch ME
    fprintf('❌ Simulation failed: %s\n', ME.message);
end

fprintf('\n=== Fibroblast Module Testing Complete ===\n');
fprintf('\nNext steps:\n');
fprintf('  1. Run test_fibroblast_key_metrics_viz.m for detailed visualizations\n');
fprintf('  2. Check that aPSC/Cancer ratios match PDAC clinical data (target: 0.1-3.0)\n');
fprintf('  3. Verify CXCL12 levels drive T cell exclusion (CD8/Cancer should be low)\n');
fprintf('  4. Calibrate parameters against baseline PDAC stromal data\n');
