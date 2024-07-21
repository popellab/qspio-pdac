% Function to run the model with parameter snesitivity analysis cases
%
% Inputs: model        -- simbio data from PSA
%         params       -- object containing LHS values of model parameters
%         varargin     -- flag that indicates if this analysis is done on
%                         plausible patients or all the patients
%
% Outputs: simDataPSA  -- results from the LHS simulations


function PSA_PRCC_bar(params_in,params_out, variable_name, varargin)

% find if all the simulations are used or just the plausible ones
if (nargin == 4)
    if strcmp(varargin{1},'plausible')
        n_PSA = length(params_out.iPatientPlaus);
        index = params_out.iPatientPlaus;
    elseif strcmp(varargin{1},'patient')
        n_PSA = length(params_out.iPatient);
        index = params_out.iPatient;
    else
        n_PSA = length(params_out.iPatient);
        index = params_out.iPatient;
    end
else
    n_PSA = length(params_out.iPatient);
    index = params_out.iPatient;
end

% load parameter labels
for i = 1:length(params_in.names)
    namesIn{i} = params_in.(params_in.names{i}).ScreenName;
end

for i = 1:length(params_out.names)
    namesOut{i} = params_out.(params_out.names{i}).ScreenName;
end

% calculate PRCCs
alpha = 0.05/size(params_in.all(index,:), 2);
[rho,pval,~] = PRCC(params_in.all(index,:), params_out.post(index,:), 1, namesIn, alpha);

% replace NaNs to zero to be able to heatmap
k = find(isnan(rho))';
rho(k) = 0;

var_name = variable_name;

% Find indices where the cell array matches
variable_index = find(cellfun(@(x) strcmp(x, var_name), namesOut));

[rho_sort,I] = sort(rho(variable_index,:));
namesIn_sorted = namesIn(I);
figure;
barh(rho_sort);
axis([-1 1 0 length(namesIn_sorted)+1]);
set(gca, 'YTick', 1:length(namesIn_sorted));
set(gca, 'YTickLabel', namesIn_sorted)