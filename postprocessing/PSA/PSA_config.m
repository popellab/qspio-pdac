function config = PSA_config()
%PSA_CONFIG Configure Parameter Sensitivity Analysis settings
%
% This function provides a simplified PSA configuration that focuses on
% the essential elements: outputs and filters. Simulation parameters are
% handled in the model definition (immune_oncology_model_PDAC.m).
%
% Returns:
%   config - Structure containing PSA configuration
%
% Example:
%   config = PSA_config();
%   config.n_patients = 1000;  % Change number of patients

%% Basic Settings
config.n_patients = 500;           % Number of virtual patients
config.model_script = 'immune_oncology_model_PDAC';  % Model definition script

%% Load Output and Filter Configurations
output_config = PSA_output_config();
config.outputs = output_config.outputs;

filter_config = PSA_filter_config();
config.filters = filter_config.filters;

%% Analysis Settings
config.prcc_method = 'spearman';        % Method for PRCC calculation
config.significance_level = 0.05;       % Significance level for correlation

fprintf('PSA configuration loaded: %d patients, %d outputs, %d filters\n', ...
    config.n_patients, length(fieldnames(config.outputs)), length(fieldnames(config.filters)));

end