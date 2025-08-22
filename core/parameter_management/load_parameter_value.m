function value = load_parameter_value(param_name, cancer_type, varargin)
%LOAD_PARAMETER_VALUE Load parameter value with hierarchical fallback
%
% Loads parameter values using a configurable hierarchy of sources:
% prior medians from different directories, then legacy parameter structures.
% Ideal for fixed parameters that should use empirical values when available.
%
% Inputs:
%   param_name  - Parameter name (e.g., 'gamma_T_aCTLA4')
%   cancer_type - Cancer type (e.g., 'PDAC', 'HCC', 'NSCLC')
%   varargin    - Optional parameters:
%                 'sources', cell_array - Search order (default: {'to-review', 'parameters', 'legacy'})
%                 'legacy_params', struct - Legacy parameter structure (required for 'legacy' source)
%
% Output:
%   value - Parameter value from first available source
%
% Examples:
%   % Default hierarchy: experimental -> validated -> legacy
%   value = load_parameter_value('gamma_T_aCTLA4', 'PDAC', 'legacy_params', params_PDAC);
%
%   % Custom hierarchy: validated first
%   value = load_parameter_value('gamma_T_aCTLA4', 'PDAC', ...
%       'sources', {'parameters', 'to-review', 'legacy'}, 'legacy_params', params_PDAC);
%
%   % Only experimental priors
%   value = load_parameter_value('gamma_T_aCTLA4', 'PDAC', 'sources', {'to-review'});

% Parse optional inputs
p = inputParser;
addParameter(p, 'sources', {'to-review', 'parameters', 'legacy'}, @iscell);
addParameter(p, 'legacy_params', [], @(x) isempty(x) || isstruct(x));
parse(p, varargin{:});

sources = p.Results.sources;
legacy_params = p.Results.legacy_params;

% Validate that legacy_params is provided if 'legacy' is in sources
if any(strcmp(sources, 'legacy')) && isempty(legacy_params)
    error('legacy_params must be provided when ''legacy'' is included in sources');
end

% Try each source in order
for i = 1:length(sources)
    source = sources{i};
    
    if strcmp(source, 'legacy')
        % Load from legacy parameter structure
        if isfield(legacy_params, param_name) && isfield(legacy_params.(param_name), 'Value')
            value = legacy_params.(param_name).Value;
            return;
        end
        
    elseif ismember(source, {'to-review', 'parameters'})
        % Try prior median from specified source directory
        value = load_prior_median(param_name, cancer_type, 'source', source);
        if ~isnan(value)
            return;
        end
    end
end

% If we get here, parameter wasn't found in any source
error('Parameter %s not found in any source for %s', param_name, cancer_type);

end