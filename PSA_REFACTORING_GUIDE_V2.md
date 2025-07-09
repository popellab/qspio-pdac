# PSA Refactoring Guide (Version 2)

This guide explains the improved Parameter Sensitivity Analysis (PSA) workflow, which addresses all the issues identified with the original PSA functions and provides a much cleaner, more intuitive approach.

## Key Improvements from Version 1

### 1. **Modular Configuration Files**
- **PSA_simulation_config.m**: Simulation parameters (solver, tolerances, etc.)
- **PSA_output_config.m**: PSA output definitions (what to measure for sensitivity)
- **PSA_filter_config.m**: Plausibility filters (applied to any model outputs)
- **PSA_config.m**: Combines all configs with validation

### 2. **Fixed Confusing Nomenclature**
**OLD (Confusing):**
- `'pre'` → Could mean "pretreatment" or "preprocessing"
- `'post'` → Could mean "posttreatment" or "postprocessing"

**NEW (Clear):**
- `'baseline'` → Initial/pretreatment values
- `'calculated'` → Postprocessed values (ratios, densities, etc.)
- `'final'` → End-of-simulation values
- `'species'` → Direct model species outputs
- `'parameter'` → Model parameters
- `'compartment'` → Compartment volumes

### 3. **Correct Workflow Order**
**OLD:** Simulate → Extract outputs → Filter → Analyze
**NEW:** Simulate → Filter (on ANY outputs) → Extract (PSA outputs) → Analyze

This allows filtering on arbitrary model outputs for plausibility, not just PSA outputs.

## Problems with Original PSA Workflow

### 1. Mixed Responsibilities
- **PSA_param_out**: Combined output definitions with plausibility filtering
- **PSA_prep**: Mixed output extraction, filtering, and response calculation
- **PSA_preObs**: Tightly coupled biomarker analysis with main workflow

### 2. Confusing Function Names and Nomenclature
- **PSA_param_obs**: Unclear purpose (biomarker analysis)
- **PSA_preObs**: Not obvious what "preObs" means
- **'pre'/'post'**: Confusing nomenclature referring to different concepts

### 3. Poor Documentation
- Generic comments that don't explain actual functionality
- No clear explanation of parameter requirements
- Missing examples and usage patterns

### 4. Inflexible Design
- Hard to modify outputs without changing core functions
- Difficult to isolate different analysis components
- Parameters for PSA not explicitly stated
- Wrong workflow order (filtering after output extraction)

## New Refactored Architecture

### Configuration Layer
```
PSA_simulation_config.m → Simulation parameters
PSA_output_config.m     → PSA output definitions  
PSA_filter_config.m     → Plausibility filters
PSA_config.m           → Combines all configs
```

### Execution Layer
```
PSA_simulate.m              → Pure simulation runner
PSA_filter_patients_v2.m    → Apply plausibility filters (ANY outputs)
PSA_extract_outputs_v2.m    → Extract PSA outputs (plausible patients only)
PSA_calculate_endpoints.m   → Calculate clinical endpoints
```

### Analysis Layer
```
PSA_PRCC (via wrapper)      → Sensitivity analysis
Biomarker analysis          → Optional baseline correlations
```

## New Functions

### Configuration Functions

#### PSA_simulation_config.m
**Purpose**: Define all simulation parameters
```matlab
config.n_patients = 500;           % Number of patients
config.end_time = 31;              % Simulation duration
config.solver = 'sundials';        % ODE solver
config.abs_tolerance = 1e-9;       % Absolute tolerance
config.rel_tolerance = 1e-6;       % Relative tolerance
config.max_wall_clock = 120;       % Max simulation time per patient
```

#### PSA_output_config.m
**Purpose**: Define outputs for sensitivity analysis
```matlab
config.outputs.Teff_ratio_to_init = define_output(...
    'calculated', ...               % Type
    'Teff_ratio_to_init', ...      % Name in postprocessed data
    'dimensionless', ...           % Units
    'Ratio of CD8+ T cells at end to initial', ... % Description
    'final');                      % Timepoint
```

#### PSA_filter_config.m
**Purpose**: Define plausibility filters for any model outputs
```matlab
config.filters.tumor_volume_final = define_filter(...
    'compartment', ...             % Type
    'V_T', ...                     % Name in model
    0, ...                         % Lower bound
    1500, ...                      % Upper bound (mL)
    'milliliter', ...              % Units
    'Tumor volume must be physiologically reasonable', ... % Description
    'final');                      % Timepoint
```

### Execution Functions

#### PSA_filter_patients_v2.m
**Purpose**: Filter patients based on plausibility (ANY model outputs)
- Works directly with simulation results
- Applies filters to any model outputs (not just PSA outputs)
- Provides detailed filter performance analysis
- Handles different output types with clear nomenclature

#### PSA_extract_outputs_v2.m
**Purpose**: Extract PSA outputs from plausible patients
- Works with filtered results
- Extracts only specified PSA outputs
- Comprehensive error handling
- Clear nomenclature for output types

## Usage Examples

### Basic Usage
```matlab
% 1. Configure (modular)
config = PSA_config();
config.simulation.n_patients = 500;

% 2. Setup and simulate
immune_oncology_model_PDAC;
params_in = PSA_setup(model, PSA_param_in_PDAC_GVAX, config.simulation.n_patients);
[results, sim_metadata] = PSA_simulate(model, params_in, dose_schedule, config);

% 3. Process (correct order)
postprocessed_data = PSA_post_wrapper(results, sim_metadata);
[filtered_results, filter_metadata] = PSA_filter_patients_v2(results, sim_metadata, config, postprocessed_data);
[output_data, extract_metadata] = PSA_extract_outputs_v2(results, sim_metadata, filtered_results, config, postprocessed_data);

% 4. Analyze
[endpoints, endpoint_metadata] = PSA_calculate_endpoints(results, sim_metadata, filtered_results, config);
```

### Adding New PSA Output
```matlab
% In PSA_output_config.m
config.outputs.my_new_ratio = define_output(...
    'calculated', ...
    'my_calculated_ratio', ...
    'dimensionless', ...
    'My custom ratio for PSA', ...
    'final');
```

### Adding New Plausibility Filter
```matlab
% In PSA_filter_config.m
config.filters.my_species_filter = define_filter(...
    'species', ...
    'MySpecies', ...
    1e3, ...                       % Lower bound
    1e9, ...                       % Upper bound
    'cell', ...
    'My species must be in physiological range', ...
    'final', ...
    'V_T');                        % Compartment
```

### Modifying Simulation Parameters
```matlab
% In PSA_simulation_config.m or after loading
config.simulation.end_time = 60;      % Longer simulation
config.simulation.n_patients = 1000;  % More patients
config.simulation.solver = 'ode15s';  % Different solver
```

## Clear Output Type Nomenclature

### Direct Model Outputs
- **`'species'`**: Model species (e.g., cell counts)
  - Requires: `name`, `compartment`, `timepoint`
  - Example: CD8+ T cells in tumor compartment
- **`'parameter'`**: Model parameters (usually constant)
  - Requires: `name`
  - Example: Growth rate parameters
- **`'compartment'`**: Compartment volumes
  - Requires: `name`, `timepoint`
  - Example: Tumor volume over time

### Processed Outputs
- **`'calculated'`**: Postprocessed values (ratios, densities, etc.)
  - Requires: `name` (in postprocessed data), `timepoint`
  - Example: Cell density ratios
- **`'baseline'`**: Initial/pretreatment values
  - Requires: `name` (in postprocessed data)
  - Example: Baseline immune cell counts
- **`'final'`**: End-of-simulation values
  - Requires: `name` (in postprocessed data)
  - Example: Final tumor volume

## Workflow Order Explanation

### Why Filtering Before Output Extraction?

**OLD (Problematic):**
```matlab
Extract PSA outputs → Filter based on PSA outputs → Analyze
```
**Problem**: Can only filter on PSA outputs, missing other plausibility criteria

**NEW (Correct):**
```matlab
Filter on ANY outputs → Extract PSA outputs from plausible patients → Analyze
```
**Benefits**: 
- Filter on comprehensive plausibility criteria
- Extract PSA outputs only from plausible patients
- More efficient (fewer extractions)
- Better separation of concerns

## Migration Guide

### From Original Workflow
```matlab
% OLD WAY (confusing, mixed responsibilities)
params_out = PSA_param_out(model);                    % Mixed outputs + filters
params_in = PSA_param_obs(params_in);                 % Unclear purpose
params_in = PSA_setup(model, params_in, n_PSA);
[simDataPSA, params_out] = simbio_PSA(model, params_in, params_out, dose_schedule);
simDataPSApost = PSA_post(simDataPSA, params_in, params_out);
params_in = PSA_preObs(simDataPSA, simDataPSApost, params_in, params_out);  % Confusing
params_out = PSA_prep(simDataPSA, simDataPSApost, params_out);  % Mixed responsibilities
PSA_PRCC(params_in, params_out, 'plausible');
```

### To New Workflow
```matlab
% NEW WAY (clear, modular, correct order)
config = PSA_config();                                % Modular config
params_in = PSA_setup(model, PSA_param_in_PDAC_GVAX, config.simulation.n_patients);
[results, sim_metadata] = PSA_simulate(model, params_in, dose_schedule, config);
postprocessed_data = PSA_post_wrapper(results, sim_metadata);
[filtered_results, filter_metadata] = PSA_filter_patients_v2(results, sim_metadata, config, postprocessed_data);  % Filter first
[output_data, extract_metadata] = PSA_extract_outputs_v2(results, sim_metadata, filtered_results, config, postprocessed_data);  % Extract from plausible
[endpoints, endpoint_metadata] = PSA_calculate_endpoints(results, sim_metadata, filtered_results, config);
```

## Configuration Examples

### Comprehensive Simulation Config
```matlab
% PSA_simulation_config.m
config.n_patients = 1000;
config.end_time = 60;
config.solver = 'sundials';
config.abs_tolerance = 1e-9;
config.rel_tolerance = 1e-6;
config.max_wall_clock = 180;
config.use_acceleration = true;
config.parallel_processing = false;
```

### Flexible Output Config
```matlab
% PSA_output_config.m - easily add new outputs
config.outputs.my_baseline_marker = define_output(...
    'calculated', 'CD8_density', 'cell/milliliter', ...
    'Baseline CD8 density as biomarker', 'baseline');

config.outputs.my_final_outcome = define_output(...
    'compartment', 'V_T', 'milliliter', ...
    'Final tumor volume as outcome', 'final');
```

### Comprehensive Filter Config
```matlab
% PSA_filter_config.m - filter on any model outputs
config.filters.physiological_tumor_size = define_filter(...
    'compartment', 'V_T', 0.1, 1000, 'milliliter', ...
    'Tumor volume must be physiologically reasonable', 'final');

config.filters.reasonable_immune_response = define_filter(...
    'species', 'T1', 0, 1e12, 'cell', ...
    'CD8+ T cell count must be reasonable', 'final', 'V_T');
```

## Troubleshooting

### Common Issues and Solutions

1. **Output not found**: Check that output names match model species/parameters
2. **Filter extraction fails**: Verify postprocessed data contains expected outputs
3. **Empty plausible patients**: Check filter bounds are reasonable
4. **Simulation failures**: Verify model parameters and initial conditions

### Debug Features
```matlab
% Enable detailed logging
config.simulation.verbose_errors = true;
config.simulation.save_failed_simulations = true;
```

## Benefits Summary

### For Users
1. **Intuitive workflow**: Clear, logical order of operations
2. **Easy customization**: Modify configs without touching core functions
3. **Better error handling**: Clear error messages and validation
4. **Comprehensive filtering**: Filter on any model outputs, not just PSA outputs
5. **Clear nomenclature**: No more confusing 'pre'/'post' terminology

### For Developers
1. **Modular design**: Easy to modify individual components
2. **Single responsibility**: Each function has one clear purpose
3. **Comprehensive testing**: Easy to test individual components
4. **Extensible**: Easy to add new output types or filters
5. **Well documented**: Clear function purposes and examples

### For Newcomers
1. **Clear documentation**: Comprehensive guides and examples
2. **Logical structure**: Easy to understand workflow
3. **Flexible configuration**: Easy to modify without breaking things
4. **Good error messages**: Clear feedback when things go wrong
5. **Working examples**: Complete example scripts

This refactored approach addresses all the original concerns and provides a much more intuitive and maintainable PSA workflow.