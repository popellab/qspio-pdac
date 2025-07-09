function config = PSA_config()
%PSA_CONFIG Configure Parameter Sensitivity Analysis settings
%
% This function combines all PSA configuration settings from modular
% configuration files:
% - Simulation parameters (PSA_simulation_config)
% - Output definitions (PSA_output_config)
% - Plausibility filters (PSA_filter_config)
% - Analysis options
%
% Returns:
%   config - Structure containing all PSA configuration
%
% Example:
%   config = PSA_config();
%   config.simulation.n_patients = 1000;  % Change number of patients
%   config.simulation.end_time = 60;      % Change simulation duration

%% Load Modular Configurations
fprintf('Loading PSA configuration...\n');

% Load simulation configuration
config.simulation = PSA_simulation_config();

% Load output configuration (for sensitivity analysis)
output_config = PSA_output_config();
config.outputs = output_config.outputs;

% Load filter configuration (for plausibility filtering)
filter_config = PSA_filter_config();
config.filters = filter_config.filters;

%% Analysis Options
config.analysis.run_biomarker_analysis = false;  % Whether to run biomarker analysis
config.analysis.run_sensitivity_analysis = true; % Whether to run sensitivity analysis
config.analysis.prcc_method = 'spearman';        % Method for PRCC calculation
config.analysis.significance_level = 0.05;       % Significance level for correlation

%% Biomarker Analysis (optional)
% Define baseline observables for biomarker analysis if enabled
config.biomarkers = struct();

if config.analysis.run_biomarker_analysis
    config.biomarkers.baseline_CD8_density = define_biomarker_output(...
        'calculated', 'CD8_density', 'cell/milliliter', ...
        'Baseline CD8 density in tumor', 'baseline');
    
    config.biomarkers.baseline_CD4_density = define_biomarker_output(...
        'calculated', 'CD4_density', 'cell/milliliter', ...
        'Baseline CD4 density in tumor', 'baseline');
        
    config.biomarkers.baseline_tumor_volume = define_biomarker_output(...
        'compartment', 'V_T', 'milliliter', ...
        'Baseline tumor volume', 'baseline');
end

%% Validation
% Ensure configuration is valid
config = validate_config(config);

fprintf('PSA configuration loaded successfully:\n');
fprintf('  Simulation: %d patients, %.1f days\n', config.simulation.n_patients, config.simulation.end_time);
fprintf('  Outputs: %d defined\n', length(fieldnames(config.outputs)));
fprintf('  Filters: %d defined\n', length(fieldnames(config.filters)));
fprintf('  Biomarkers: %d defined\n', length(fieldnames(config.biomarkers)));

end

function biomarker_def = define_biomarker_output(type, name, units, description, timepoint)
%DEFINE_BIOMARKER_OUTPUT Helper function to define biomarker outputs
%
% Similar to output definition but for biomarker analysis

if nargin < 5
    timepoint = 'baseline';
end

biomarker_def = struct();
biomarker_def.type = type;
biomarker_def.name = name;
biomarker_def.units = units;
biomarker_def.description = description;
biomarker_def.timepoint = timepoint;

end

function config = validate_config(config)
%VALIDATE_CONFIG Validate PSA configuration
%
% Check that all required fields are present and values are reasonable

% Check that modular configs loaded successfully
assert(isfield(config, 'simulation') && isstruct(config.simulation), ...
    'Simulation configuration failed to load');
assert(isfield(config, 'outputs') && isstruct(config.outputs), ...
    'Output configuration failed to load');
assert(isfield(config, 'filters') && isstruct(config.filters), ...
    'Filter configuration failed to load');

% Check analysis options
assert(isfield(config.analysis, 'run_biomarker_analysis') && islogical(config.analysis.run_biomarker_analysis), ...
    'run_biomarker_analysis must be true or false');
assert(isfield(config.analysis, 'run_sensitivity_analysis') && islogical(config.analysis.run_sensitivity_analysis), ...
    'run_sensitivity_analysis must be true or false');

% Validate analysis method
valid_methods = {'spearman', 'pearson', 'kendall'};
assert(ismember(config.analysis.prcc_method, valid_methods), ...
    'PRCC method must be one of: %s', strjoin(valid_methods, ', '));

% Check significance level
assert(config.analysis.significance_level > 0 && config.analysis.significance_level < 1, ...
    'Significance level must be between 0 and 1');

fprintf('PSA configuration validated successfully\n');

end
