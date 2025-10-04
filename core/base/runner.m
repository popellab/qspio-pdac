clear; close all; sbioreset; startup;

% Add parameter management path
addpath(fullfile(pwd, 'core'));

immune_oncology_model_core;

[model, ic_success, ~] = initial_conditions(model);

simData = sbiosimulate(model);
