function params = load_parameters_hybrid(use_experimental_priors,cancer_type)
% Load parameters using hierarchical approach (experimental → validated → legacy)
%
% Simple hierarchical parameter loading that uses prior medians when available,
% falling back to legacy parameter values. Much simpler than the old YAML approach.
%
% Loading Priority:
% 1. Experimental priors (llm-workflows/to-review/)
% 2. Validated priors (parameters/)
% 3. Legacy MATLAB parameters (parameters_PDAC.m)
%
% Input:
%   project_name - Project identifier (e.g., 'pdac_2025')
%
% Output:
%   params - Complete parameter structure for SimBiology model
%
% Example:
%   params = load_parameters_hybrid('pdac_2025');

fprintf('=== Loading Parameters ===\n');

% Configuration
if use_experimental_priors
    sources = {'to-review', 'parameters', 'legacy'};
else
    sources = {'parameters', 'legacy'};
end

% Load legacy parameters for fallback
legacy_params = parameters_PDAC();

% Load base parameters structure (for parameter definitions and calculated parameters)
params = parameters_PDAC();

% Apply hierarchical parameter loading to override default values
param_names = fieldnames(params);
override_count = 0;

for i = 1:length(param_names)
    param_name = param_names{i};
    
    % Skip calculated parameters (those with empty Value)
    if isempty(params.(param_name).Value)
        continue;
    end
    
    % Try hierarchical loading for fixed value
    override_value = load_parameter_value(param_name, cancer_type, 'sources', sources, 'legacy_params', legacy_params);
    
    % Only override if we got a different value
    if override_value ~= params.(param_name).Value
        params.(param_name).Value = override_value;
        override_count = override_count + 1;
        
        if override_count <= 3
            fprintf('   %s: %.3e (overridden)\n', param_name, override_value);
        elseif override_count == 4
            fprintf('   ... overriding additional parameters\n');
        end
    end
end

fprintf('Parameters: %d overridden with priors, %d total\n', override_count, length(param_names));

% Process calculated parameters (those with empty Value that need computation)
fprintf('Processing calculated parameters...\n');
params = process_calculated_parameters(params);

end

function params_out = process_calculated_parameters(params_in)
% Process calculated parameters with empty Values using their equations
% This is the exact logic from the original load_parameters function

% Initialize params_out object  
names = fieldnames(params_in);
for i = 1:numel(names)
    params_out.(names{i}).Value = params_in.(names{i}).Value;
    params_out.(names{i}).Units = params_in.(names{i}).Units;
    params_out.(names{i}).Notes = params_in.(names{i}).Notes;
end

% Calculate parameters with empty Values
for i = 1:numel(names)
    if isempty(params_in.(names{i}).Value)
        n = numel(params_in.(names{i}).Factors);
        for j = 1:n
            p(j) = params_out.(params_in.(names{i}).Factors{j});
        end
        params_out.(names{i}) = eval(params_in.(names{i}).Equation);
        params_out.(names{i}).Notes = params_in.(names{i}).Notes;
    end
end
end
