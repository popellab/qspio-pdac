function params_in = PSA_generate_parameters(model, params_in, n_patients, varargin)
%PSA_GENERATE_PARAMETERS Generate parameter sets for PSA using Latin Hypercube Sampling
%
% This function generates parameter sets for virtual patients using Latin
% Hypercube Sampling (LHS) from the parameter distributions defined in params_in.
%
% Inputs:
%   model      - SimBiology model object
%   params_in  - Parameter structure with distributions
%   n_patients - Number of virtual patients to generate
%   varargin   - Optional parameters:
%                'seed', value - Set random seed for reproducible sampling
%
% Outputs:
%   params_in  - Updated parameter structure with LHS samples

% Parse optional inputs
p = inputParser;
addParameter(p, 'seed', [], @isnumeric);
parse(p, varargin{:});
seed_value = p.Results.seed;

% Set random seed if provided
if ~isempty(seed_value)
    rng(seed_value);
    fprintf('Setting random seed to %d for reproducible parameter generation\n', seed_value);
end

fprintf('Generating parameter sets for %d virtual patients...\n', n_patients);

% Create LHS fit samples between 0 and 1
lhs = lhsdesign(n_patients, length(params_in.names));

for i = 1:length(params_in.names)
    param_name = params_in.names{i};

    if strcmp(params_in.(param_name).Sampling, 'uniform')
        LB = params_in.(param_name).LowerBound;
        UB = params_in.(param_name).UpperBound;
        params_in.(param_name).LHS = LB + (UB-LB) * lhs(:,i);
        params_in.all(:,i) = params_in.(param_name).LHS;

    elseif strcmp(params_in.(param_name).Sampling, 'loguniform')
        LB = params_in.(param_name).LowerBound;
        UB = params_in.(param_name).UpperBound;
        params_in.(param_name).LHS = 10.^( log10(LB) + (log10(UB)-log10(LB)) * lhs(:,i) );
        params_in.all(:,i) = params_in.(param_name).LHS;

    elseif strcmp(params_in.(param_name).Sampling, 'normal')
        Median = params_in.(param_name).Median;
        Sigma  = params_in.(param_name).Sigma;
        params_in.(param_name).LHS = icdf('Normal',lhs(:,i),Median,Sigma);
        params_in.all(:,i) = params_in.(param_name).LHS;

    elseif strcmp(params_in.(param_name).Sampling, 'lognormal')
        Median = params_in.(param_name).Median;
        Sigma  = params_in.(param_name).Sigma;
        params_in.(param_name).LHS = icdf('Lognormal',lhs(:,i),Median,Sigma);
        params_in.all(:,i) = params_in.(param_name).LHS;

    elseif strcmp(params_in.(param_name).Sampling, 'binary')
        Prob = params_in.(param_name).Prob;
        Scale = params_in.(param_name).Scale;
        params_in.(param_name).LHS = zeros(n_patients,1);
        idx = find(lhs(:,i) <= Prob);
        params_in.(param_name).LHS(idx) = Scale;
        params_in.all(:,i) = params_in.(param_name).LHS;
    end
end

fprintf('Parameter generation completed\n');

end
