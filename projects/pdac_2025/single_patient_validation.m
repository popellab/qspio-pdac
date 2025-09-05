%% Single Patient Validation - Simplified
%
% Simplified version for quick model validation with hierarchical parameter loading.
% Uses experimental priors (to-review) when available, falling back to validated 
% priors (parameters) then legacy values.

clear; close all; sbioreset; startup;

% Add parameter management path
addpath(fullfile(pwd, 'core', 'parameter_management'));

%% Configuration
fprintf('=== Single Patient Validation ===\n');

% Model Setup
immune_oncology_model_PDAC;
dose_schedule = schedule_dosing({'nivolumab','GVAX'}, 'nivolumab_dose', 3, 'nivolumab_schedule', [0,14,30]);

% Simulation Configuration  
model = simulation_config(model, 'solver', 'sundials', 'time', 0:1:365, 'abs_tolerance', 1e-12, 'rel_tolerance', 1e-9);
verify(model);

%% Parameter Setup
% Parameters are loaded by the model script using hierarchical approach
single_patient_model = copyobj(model);

% Override specific parameters for testing (example):
% param_obj = sbioselect(single_patient_model, 'Name', 'gamma_T_aPD1', 'Type', 'parameter');
% set(param_obj, 'Value', 1e-6);  % Set to desired value
% fprintf('Overrode gamma_T_aPD1 to %.3e\n', 1e-6);

%% Run Simulation
fprintf('\n=== Running Simulation ===\n');
try
    tic;
    result = sbiosimulate(single_patient_model, dose_schedule);
    sim_time = toc;
    fprintf('✅ Simulation completed in %.2f seconds\n', sim_time);
    
    % Basic tumor analysis
    [~, tumor_data, ~] = selectbyname(result, 'C_total');
    
    if ~isempty(tumor_data)
        initial_tumor = tumor_data(1);
        final_tumor = tumor_data(end);
        best_response = ((min(tumor_data)/initial_tumor)-1)*100;
        
        fprintf('\n📊 Tumor Response:\n');
        fprintf('   Initial: %.2e cells\n', initial_tumor);
        fprintf('   Final: %.2e cells\n', final_tumor);
        fprintf('   Best response: %.1f%%\n', best_response);
        
        if best_response < -30
            fprintf('   RECIST: Partial Response (PR)\n');
        elseif best_response < 20
            fprintf('   RECIST: Stable Disease (SD)\n');
        else
            fprintf('   RECIST: Progressive Disease (PD)\n');
        end
    end
    
catch ME
    fprintf('❌ Simulation failed: %s\n', ME.message);
    return;
end

%% Generate Plots
fprintf('\n=== Creating Plots ===\n');

fig_handles = plot_qsp_comprehensive(result, single_patient_model, ...
    'patient_id', 'Validation\_Patient', ...
    'save_plots', false, ...
    'time_units', 'days');


fprintf('\n=== Validation Complete ===\n');
