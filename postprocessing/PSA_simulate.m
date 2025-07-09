function [results, simulation_metadata] = PSA_simulate(model, params_in, dose_schedule, config)
%PSA_SIMULATE Run batch simulations for Parameter Sensitivity Analysis
%
% This function runs the core simulation loop for PSA, handling parameter
% variation and initial condition determination. It focuses purely on
% simulation execution without filtering or output processing.
%
% Inputs:
%   model         - SimBiology model object
%   params_in     - Structure containing parameter distributions from PSA_setup
%   dose_schedule - Dosing schedule object
%   config        - PSA configuration from PSA_config
%
% Outputs:
%   results           - Array of simulation results (one per patient)
%   simulation_metadata - Metadata about simulation success/failure
%
% Example:
%   config = PSA_config();
%   params_in = PSA_setup(model, PSA_param_in_PDAC, config.simulation.n_patients);
%   [results, metadata] = PSA_simulate(model, params_in, dose_schedule, config);

%% Initialize
n_patients = config.simulation.n_patients;
results = [];
simulation_metadata = struct();

% Initialize simulation status tracking
simulation_metadata.status = zeros(n_patients, 1);  % 1=success, 0=failed_IC, -1=failed_sim
simulation_metadata.initial_conditions = cell(n_patients, 1);
simulation_metadata.computation_time = zeros(n_patients, 1);

% Set up model configuration
model_config = getconfigset(model);
set(model_config, 'MaximumWallClock', config.simulation.max_wall_clock);

% Handle nab-paclitaxel dosing adjustment (if present)
nab_indices = find_nab_dosing_indices(dose_schedule);

%% Main Simulation Loop
fprintf('Starting PSA simulation with %d patients...\n', n_patients);

for i = 1:n_patients
    fprintf('Patient %d/%d: ', i, n_patients);
    tic;
    
    % Clean up previous model copy
    if i > 1
        delete(model_copy);
    end
    
    % Create model copy and parameter variant
    model_copy = copyobj(model);
    variant = create_parameter_variant(model_copy, params_in, i);
    
    % Set initial conditions
    try
        [model_copy, ic_success, ic_values] = initial_conditions(model_copy, 'Variant', variant);
        simulation_metadata.initial_conditions{i} = ic_values;
        
        if ~ic_success
            fprintf('Failed to reach initial conditions\n');
            simulation_metadata.status(i) = 0;  % Failed IC
            results(i).simData = [];
            simulation_metadata.computation_time(i) = toc;
            continue;
        end
        
    catch ME
        fprintf('Error in initial conditions: %s\n', ME.message);
        simulation_metadata.status(i) = 0;  % Failed IC
        results(i).simData = [];
        simulation_metadata.computation_time(i) = toc;
        continue;
    end
    
    % Adjust nab-paclitaxel dosing if present
    current_dose_schedule = dose_schedule;
    if ~isempty(nab_indices)
        current_dose_schedule = adjust_nab_dosing(dose_schedule, nab_indices, params_in, i);
    end
    
    % Run simulation
    try
        sim_data = sbiosimulate(model_copy, [], variant, current_dose_schedule);
        
        % Check if simulation completed (reached end time)
        expected_time_points = length(get(model_config.SolverOptions, 'OutputTimes'));
        if size(sim_data.Data, 1) < expected_time_points
            fprintf('Simulation timeout\n');
            simulation_metadata.status(i) = -1;  % Failed simulation
            results(i).simData = [];
        else
            fprintf('Success\n');
            simulation_metadata.status(i) = 1;   % Success
            results(i).simData = sim_data;
        end
        
    catch ME
        fprintf('Simulation error: %s\n', ME.message);
        simulation_metadata.status(i) = -1;  % Failed simulation
        results(i).simData = [];
    end
    
    simulation_metadata.computation_time(i) = toc;
end

%% Summary Statistics
n_success = sum(simulation_metadata.status == 1);
n_failed_ic = sum(simulation_metadata.status == 0);
n_failed_sim = sum(simulation_metadata.status == -1);

fprintf('\nSimulation Summary:\n');
fprintf('  Successful: %d/%d (%.1f%%)\n', n_success, n_patients, 100*n_success/n_patients);
fprintf('  Failed IC:  %d/%d (%.1f%%)\n', n_failed_ic, n_patients, 100*n_failed_ic/n_patients);
fprintf('  Failed Sim: %d/%d (%.1f%%)\n', n_failed_sim, n_patients, 100*n_failed_sim/n_patients);
fprintf('  Total time: %.1f seconds\n', sum(simulation_metadata.computation_time));

% Add summary to metadata
simulation_metadata.summary = struct();
simulation_metadata.summary.n_success = n_success;
simulation_metadata.summary.n_failed_ic = n_failed_ic;
simulation_metadata.summary.n_failed_sim = n_failed_sim;
simulation_metadata.summary.success_rate = n_success / n_patients;

end

function variant = create_parameter_variant(model, params_in, patient_index)
%CREATE_PARAMETER_VARIANT Create parameter variant for a specific patient
%
% Creates a SimBiology variant object with parameter values for the
% specified patient from the LHS parameter distributions.

variant_name = sprintf('patient_%05d', patient_index);
variant = addvariant(model, variant_name);

for j = 1:length(params_in.names)
    param_name = params_in.names{j};
    param_value = params_in.(param_name).LHS(patient_index);
    
    % Check if parameter exists in model
    param_obj = sbioselect(model, 'Type', 'parameter', 'Name', param_name);
    compartment_obj = sbioselect(model, 'Type', 'compartment', 'Name', param_name);
    
    if ~isempty(param_obj)
        addcontent(variant, {'parameter', param_name, 'Value', param_value});
    elseif ~isempty(compartment_obj)
        addcontent(variant, {'compartment', param_name, 'Capacity', param_value});
    else
        warning('Parameter/compartment "%s" not found in model', param_name);
    end
end

end

function nab_indices = find_nab_dosing_indices(dose_schedule)
%FIND_NAB_DOSING_INDICES Find indices of nab-paclitaxel dosing
%
% Identifies which elements in the dose schedule correspond to
% nab-paclitaxel (for body surface area adjustment).

nab_indices = [];
for k = 1:length(dose_schedule)
    if contains(dose_schedule(k).Name, 'nabp', 'IgnoreCase', true)
        nab_indices(end+1) = k;
    end
end

end

function adjusted_schedule = adjust_nab_dosing(dose_schedule, nab_indices, params_in, patient_index)
%ADJUST_NAB_DOSING Adjust nab-paclitaxel dosing for patient body surface area
%
% Adjusts nab-paclitaxel doses based on individual patient body surface area
% if BSA parameter is available in params_in.

adjusted_schedule = dose_schedule;

if isfield(params_in, 'BSA') && ~isempty(nab_indices)
    patient_bsa = params_in.BSA.LHS(patient_index);
    
    for k = 1:length(nab_indices)
        idx = nab_indices(k);
        % Adjust dose based on BSA (assuming original dose was per m²)
        adjusted_schedule(idx).Amount = dose_schedule(idx).Amount * patient_bsa;
    end
end

end