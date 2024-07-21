% find if all the simulations are used or just the plausible ones

n_PSA = length(params_out.iPatientPlaus);
index = params_out.iPatientPlaus;

n_PSA = length(params_out.iPatient);
index = params_out.iPatient;

% populate simDataPSApost with all the outputs
for i = 1:length(params_out.names)
    if     strcmpi(params_out.(params_out.names{i}).Type , 'compartment')
        for j = 1:n_PSA
            [~,temp,~] = selectbyname(simDataPSA(index(j)).simData, params_out.names{i});
            simDataPSAprep(index(j),i) = temp(end);
        end
    elseif strcmpi(params_out.(params_out.names{i}).Type , 'parameter')
        for j = 1:n_PSA
            [~,temp,~] = selectbyname(simDataPSA(index(j)).simData, params_out.names{i});
            simDataPSAprep(index(j),i) = temp(end);
        end
    elseif strcmpi(params_out.(params_out.names{i}).Type , 'species')
        for j = 1:n_PSA
            [~,temp,~] = selectbyname(simDataPSA(index(j)).simData, [(params_out.(params_out.names{i}).Compartment),'.',(params_out.(params_out.names{i}).Name)]);
            simDataPSAprep(index(j),i) = temp(end);
        end
    elseif strcmpi(params_out.(params_out.names{i}).Type , 'post')
        for j = 1:n_PSA
            k = find(strcmp(simDataPSApost(index(j)).simData.DataNames, params_out.names{i} ));
            simDataPSAprep(index(j),i) = simDataPSApost(index(j)).simData.Data(end,k);
            
        end
    elseif strcmpi(params_out.(params_out.names{i}).Type , 'pre')
        for j = 1:n_PSA
            k = find(strcmp(simDataPSApost(index(j)).simData.DataNames, params_out.names{i} ));
            simDataPSAprep(index(j),i) = simDataPSApost(index(j)).simData.Data(1,k);
            disp(params_out.names{i});
            disp(simDataPSApost(index(j)).simData.Data(1,k));
        end
    end

end

params_outPlaus = params_out;

% find the out-of-bound outputs and the plausible simulation indeces
iPlaus = PSA_plaus(simDataPSAprep,params_out);

params_outPlaus.post          = simDataPSAprep;
params_outPlaus.iPlaus        = iPlaus;
params_outPlaus.iPatientPlaus = intersect(params_out.iPatient,iPlaus);
params_outPlaus.iHealthyPlaus = intersect(params_out.iHealthy,iPlaus);

% Adds response status (RECIST and Responder/Nonresponder) to the params_out
params_outPlaus = responseStatus(simDataPSA,simDataPSApost,params_outPlaus);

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

var_name = 'fibrotic tissue volume fraction';

% Find indices where the cell array matches
variable_index = find(cellfun(@(x) strcmp(x, var_name), namesOut));

[rho_sort,I] = sort(rho(variable_index,:));
namesIn_sorted = namesIn(I);
figure(2);
barh(rho_sort);
axis([-1 1 0 length(namesIn_sorted)+1]);
set(gca, 'YTick', 1:length(namesIn_sorted));
set(gca, 'YTickLabel', namesIn_sorted)