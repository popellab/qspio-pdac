# PSA Refactoring Guide

This guide explains the refactored Parameter Sensitivity Analysis (PSA) workflow, which addresses the issues with the original PSA functions and provides a cleaner, more intuitive approach.

## Problems with Original PSA Workflow

### 1. Mixed Responsibilities
- **PSA_param_out**: Combined output definitions with plausibility filtering
- **PSA_prep**: Mixed output extraction, filtering, and response calculation
- **PSA_preObs**: Tightly coupled biomarker analysis with main workflow

### 2. Confusing Function Names
- **PSA_param_obs**: Unclear purpose (biomarker analysis)
- **PSA_preObs**: Not obvious what "preObs" means
- **PSA_plaus**: Abbreviated name, unclear functionality

### 3. Poor Documentation
- Generic comments that don't explain actual functionality
- No clear explanation of parameter requirements
- Missing examples and usage patterns

### 4. Inflexible Design
- Hard to modify outputs without changing core functions
- Difficult to isolate different analysis components
- Parameters for PSA not explicitly stated

## Refactored PSA Workflow

### New Architecture

```
PSA_config.m           → Centralized configuration
    ↓
PSA_simulate.m         → Pure simulation runner
    ↓
PSA_extract_outputs.m  → Extract specified outputs
    ↓
PSA_filter_patients.m  → Apply plausibility filters
    ↓
PSA_calculate_endpoints.m → Calculate clinical endpoints
    ↓
PSA_sensitivity_analysis.m → Perform sensitivity analysis
```

### Key Improvements

1. **Centralized Configuration**: All settings in `PSA_config.m`
2. **Single Responsibility**: Each function has one clear purpose
3. **Better Documentation**: Comprehensive function headers and examples
4. **Modular Design**: Easy to skip or modify individual steps
5. **Clear Naming**: Function names clearly indicate their purpose
6. **Error Handling**: Proper validation and error messages
7. **Flexible Analysis**: Easy to add new outputs or filters

## New Functions

### PSA_config.m
**Purpose**: Centralize all PSA configuration settings
- Simulation parameters (n_patients, end_time, solver, etc.)
- Output definitions (what to measure)
- Plausibility filters (bounds for valid results)
- Analysis options (sensitivity analysis, biomarkers)

**Key Features**:
- Easy to modify without touching core functions
- Validation of configuration settings
- Clear separation of concerns

### PSA_simulate.m
**Purpose**: Run batch simulations with parameter variation
- Pure simulation execution
- No filtering or post-processing
- Handles initial conditions and dosing
- Tracks simulation success/failure

**Key Features**:
- Clean separation from analysis
- Proper error handling
- Progress reporting
- Metadata about simulation status

### PSA_extract_outputs.m
**Purpose**: Extract specified outputs from simulation results
- Handles different output types (species, parameters, compartments, post-processed)
- Configurable time points (baseline, final, minimum)
- Robust error handling for missing outputs

**Key Features**:
- Type-safe output extraction
- Flexible time point selection
- Detailed error reporting

### PSA_filter_patients.m
**Purpose**: Filter patients based on plausibility criteria
- Apply bounds-based filtering
- Generate detailed filter statistics
- Identify which filters are most restrictive

**Key Features**:
- Separate filtering logic from output definition
- Detailed analysis of filter performance
- Clear reporting of filter results

### PSA_calculate_endpoints.m
**Purpose**: Calculate clinically relevant endpoints
- RECIST response classification
- Progression-free survival
- Response rates and disease control rates
- Tumor volume metrics

**Key Features**:
- Standard clinical endpoint calculations
- Flexible response criteria
- Comprehensive endpoint metadata

## Usage Examples

### Basic Usage
```matlab
% 1. Configure PSA
config = PSA_config();
config.simulation.n_patients = 500;

% 2. Setup and run
immune_oncology_model_PDAC;
dose_schedule = schedule_dosing({'nivolumab'}, 'nivolumab_dose', 3, 'nivolumab_schedule', [0,14,30]);
params_in = PSA_setup(model, PSA_param_in_PDAC_GVAX, config.simulation.n_patients);

% 3. Run workflow
[results, sim_metadata] = PSA_simulate(model, params_in, dose_schedule, config);
postprocessed_data = PSA_post_wrapper(results, sim_metadata);
[output_data, extract_metadata] = PSA_extract_outputs(results, sim_metadata, config, postprocessed_data);
[filtered_results, filter_metadata] = PSA_filter_patients(output_data, sim_metadata, config);
[endpoints, endpoint_metadata] = PSA_calculate_endpoints(results, sim_metadata, filtered_results, config);
```

### Customizing Outputs
```matlab
% Add new output to configuration
config.outputs.names{end+1} = 'tumor_volume';
config.outputs.tumor_volume.type = 'compartment';
config.outputs.tumor_volume.units = 'milliliter';
config.outputs.tumor_volume.description = 'Final tumor volume';

% Add corresponding filter
config.filters.names{end+1} = 'tumor_volume';
config.filters.tumor_volume.lower_bound = 0;
config.filters.tumor_volume.upper_bound = 1000;
config.filters.tumor_volume.description = 'Physiologically plausible tumor volume';
```

### Modifying Simulation Parameters
```matlab
% Easy to change simulation settings
config.simulation.end_time = 60;      % Longer simulation
config.simulation.n_patients = 1000;  % More patients
config.simulation.solver = 'ode15s';  % Different solver
```

## Migration Guide

### From Old Workflow
```matlab
% OLD WAY
params_out = PSA_param_out(model);
params_in = PSA_param_obs(params_in);
params_in = PSA_setup(model, params_in, n_PSA);
[simDataPSA, params_out] = simbio_PSA(model, params_in, params_out, dose_schedule);
simDataPSApost = PSA_post(simDataPSA, params_in, params_out);
params_in = PSA_preObs(simDataPSA, simDataPSApost, params_in, params_out);
params_out = PSA_prep(simDataPSA, simDataPSApost, params_out);
PSA_PRCC(params_in, params_out, 'plausible');
```

### To New Workflow
```matlab
% NEW WAY
config = PSA_config();
params_in = PSA_setup(model, PSA_param_in_PDAC_GVAX, config.simulation.n_patients);
[results, sim_metadata] = PSA_simulate(model, params_in, dose_schedule, config);
postprocessed_data = PSA_post_wrapper(results, sim_metadata);
[output_data, extract_metadata] = PSA_extract_outputs(results, sim_metadata, config, postprocessed_data);
[filtered_results, filter_metadata] = PSA_filter_patients(output_data, sim_metadata, config);
[endpoints, endpoint_metadata] = PSA_calculate_endpoints(results, sim_metadata, filtered_results, config);
PSA_PRCC_wrapper(params_in, filtered_results, output_data, 'plausible');
```

## Compatibility

### Wrapper Functions
- **PSA_post_wrapper.m**: Compatibility with existing PSA_post function
- **PSA_PRCC_wrapper.m**: Compatibility with existing PSA_PRCC function

### Legacy Support
The refactored workflow maintains compatibility with existing functions through wrapper functions, allowing gradual migration.

## Testing

### Validation
Run the refactored workflow side-by-side with the original to ensure consistent results:

```matlab
% Run both workflows and compare results
run_comparison_test();
```

### Performance
The new workflow should have similar or better performance due to:
- Reduced redundant calculations
- Better memory management
- Optional step skipping

## Future Enhancements

### Planned Improvements
1. **Parallel Processing**: Add support for parallel simulation execution
2. **Caching**: Cache intermediate results to avoid re-computation
3. **Visualization**: Integrated plotting functions
4. **Export**: Direct export to common formats (CSV, Excel)
5. **Validation**: Automated validation of results

### Extensibility
The modular design makes it easy to:
- Add new output types
- Implement custom filters
- Integrate new analysis methods
- Support different model types

## Troubleshooting

### Common Issues
1. **Missing Outputs**: Check that output names match model species/parameters
2. **Filter Failures**: Verify filter bounds are reasonable
3. **Simulation Failures**: Check model parameters and initial conditions
4. **Memory Issues**: Consider reducing n_patients or using data streaming

### Debug Mode
Enable detailed logging by setting:
```matlab
config.debug.verbose = true;
config.debug.save_intermediate = true;
```

## Support

For questions or issues with the refactored PSA workflow:
1. Check function documentation (`help function_name`)
2. Review examples in `PSA_script_refactored.m`
3. Examine wrapper functions for compatibility issues
4. Validate configuration with `PSA_config()`