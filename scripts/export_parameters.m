% Load your SimBiology model
immune_oncology_model_PDAC;

parameters = sbioselect(model,'Type','parameter');

parameterNames = {parameters.Name};
parameterUnits = {parameters.Units};
parameterValues = {parameters.Value};
parameterNotes = {parameters.Notes};


% Create a table from the parameter data
T = table(parameterNames', parameterValues',parameterUnits',parameterNotes', 'VariableNames', {'Name', 'Value','Units','Notes'});

% Write the table to a CSV file
% writetable(T, 'simbio_parameters.csv');


T = parameterReactionTableExtended(model);
disp(T)  

writetable(T, 'model_context.csv')

