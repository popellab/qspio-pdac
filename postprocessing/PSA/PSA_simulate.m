function [results, metadata] = PSA_simulate(model, params_in, dose_schedule, config)
%PSA_SIMULATE Run batch simulations for Parameter Sensitivity Analysis
%
% Inputs:
%   model         - SimBiology model object
%   params_in     - Parameter structure from PSA_setup
%   dose_schedule - Dosing schedule object
%   config        - PSA configuration from PSA_config
%
% Outputs:
%   results   - Array of simulation results
%   metadata  - Simulation metadata

n_patients = config.n_patients;
results = [];
metadata = struct();
metadata.status = zeros(n_patients, 1);  % 1=success, 0=failed_IC, -1=failed_sim

fprintf('Running PSA simulations for %d patients...\n', n_patients);

for i = 1:n_patients
    if mod(i, 50) == 0
        fprintf('  Patient %d/%d\n', i, n_patients);
    end
    
    % Clean up previous model copy
    if i > 1, delete(model_copy); end
    
    % Create model copy and parameter variant
    model_copy = copyobj(model);
    variant = create_parameter_variant(model_copy, params_in, i);
    
    % Set initial conditions
    try
        [model_copy, ic_success, ~] = initial_conditions(model_copy, 'Variant', variant);
        
        if ~ic_success
            metadata.status(i) = 0;  % Failed IC
            results(i).simData = [];
            continue;
        end
        
    catch
        metadata.status(i) = 0;  % Failed IC
        results(i).simData = [];
        continue;
    end
    
    % Run simulation
    try
        sim_data = sbiosimulate(model_copy, [], variant, dose_schedule);
        metadata.status(i) = 1;   % Success
        results(i).simData = sim_data;
        
    catch
        metadata.status(i) = -1;  % Failed simulation
        results(i).simData = [];
    end
end

% Summary
n_success = sum(metadata.status == 1);
n_failed_ic = sum(metadata.status == 0);
n_failed_sim = sum(metadata.status == -1);

fprintf('Simulation complete: %d success, %d failed IC, %d failed sim\n', ...
    n_success, n_failed_ic, n_failed_sim);

metadata.summary = struct('n_success', n_success, 'n_failed_ic', n_failed_ic, 'n_failed_sim', n_failed_sim);

end

function variant = create_parameter_variant(model, params_in, patient_index)
%CREATE_PARAMETER_VARIANT Create parameter variant for a specific patient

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
    end
end

end