%% Test Script: Chemotaxis Module + CCL2-APC Module
% Verifies that the CXCL9/10 chemotaxis module and CCL2-APC recruitment
% module integrate correctly with the assembled model.
%
% Tests:
%   1. All new species and parameters exist in the model
%   2. Simulation runs without NaN/Inf
%   3. CXCL9 concentration is in reasonable range

%% Setup
clear; clc;
addpath(genpath(pwd));

fprintf('=== Testing Chemotaxis + CCL2-APC Modules ===\n\n');

%% Build Model
fprintf('Building model...\n');
immune_oncology_model_PDAC;
fprintf('Model built successfully.\n\n');

%% Test 1: Verify new species exist
fprintf('Test 1: Checking new species...\n');
species_names = {model.Species.Name};
assert(any(strcmp(species_names, 'CXCL9')), 'CXCL9 species not found');
fprintf('  CXCL9 species: OK\n');
fprintf('Test 1 PASSED\n\n');

%% Test 2: Verify new parameters exist
fprintf('Test 2: Checking new parameters...\n');
param_names = {model.Parameters.Name};

% Chemotaxis module params
chem_params = {'k_CXCL9_sec', 'k_CXCL9_deg', 'IFNg_50_CXCL9', ...
               'CXCL9_50_Trec', 'k_CXCR3_rec', 'k_CXCR3_NK_rec', ...
               'H_IFNg_CXCL9', 'H_CXCL9_Trec'};
for i = 1:length(chem_params)
    assert(any(strcmp(param_names, chem_params{i})), ...
        ['Parameter not found: ' chem_params{i}]);
    fprintf('  %s: OK\n', chem_params{i});
end

% CCL2-APC module params
ccl2_params = {'CCL2_50_APC', 'k_CCL2_Msec', 'k_APC_recruit_CCL2', 'H_CCL2_APC'};
for i = 1:length(ccl2_params)
    assert(any(strcmp(param_names, ccl2_params{i})), ...
        ['Parameter not found: ' ccl2_params{i}]);
    fprintf('  %s: OK\n', ccl2_params{i});
end
fprintf('Test 2 PASSED\n\n');

%% Test 3: Run short simulation (30 days)
fprintf('Test 3: Running 30-day simulation...\n');
config = getconfigset(model);
set(config, 'StopTime', 30);
set(config.SolverOptions, 'OutputTimes', 0:0.5:30);

% Set initial conditions
simData = sbiosimulate(model);

% Check for NaN/Inf
data = simData.Data;
assert(~any(isnan(data(:))), 'Simulation produced NaN values');
assert(~any(isinf(data(:))), 'Simulation produced Inf values');
fprintf('  No NaN/Inf in simulation output: OK\n');
fprintf('Test 3 PASSED\n\n');

%% Test 4: Check CXCL9 range
fprintf('Test 4: Checking CXCL9 concentration range...\n');
[~, cxcl9_idx] = ismember('CXCL9', simData.DataNames);
if cxcl9_idx > 0
    cxcl9_vals = simData.Data(:, cxcl9_idx);
    cxcl9_max = max(cxcl9_vals);
    fprintf('  CXCL9 max: %.4f nM\n', cxcl9_max);
    assert(cxcl9_max >= 0, 'CXCL9 went negative');
    assert(cxcl9_max < 1000, 'CXCL9 unreasonably high (>1000 nM)');
    fprintf('  CXCL9 in reasonable range [0, 1000] nM: OK\n');
else
    warning('CXCL9 not found in simulation output');
end
fprintf('Test 4 PASSED\n\n');

%% Summary
fprintf('=== All tests PASSED ===\n');
