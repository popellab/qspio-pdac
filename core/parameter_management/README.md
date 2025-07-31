# Parameter Management System

## Overview

Simplified parameter loading system for QSPIO-PDAC model that handles hierarchical parameter structure with cancer-specific overrides and reliable source selection.

## Key Features

- **Hierarchical Loading**: Cancer-specific parameters override base parameters
- **Source Selection**: Priority-based selection (gpt_synthesis → highest reliability → alphabetical)
- **Calculated Parameters**: Automatic evaluation of equation-based parameters
- **Legacy Fallback**: Seamless fallback to MATLAB parameter files
- **Metadata Tracking**: Full provenance and reliability information

## Main Functions

### `load_parameters_hybrid(cancer_type)`

Main entry point for all parameter loading. Combines YAML parameters, calculated parameters, and legacy MATLAB fallback.

```matlab
% Load all parameters for PDAC model
params_out = load_parameters_hybrid('pdac_2025');

% Use in model setup
model = simbio_init(model_name, time, solver, abs_tol, rel_tol, params_out);
```

### `load_parameter_yaml(param_name, cancer_type)`

Loads individual parameter with hierarchical cancer-specific override support.

```matlab
% Get specific parameter with metadata
[param_struct, metadata] = load_parameter_yaml('IL2_50', 'pdac_2025');
```

## Parameter Selection Priority

The system uses a streamlined priority system:

1. **gpt_synthesis.yaml** - GPT-synthesized parameters (highest priority)
2. **Reliability-based** - Sources with reliability: HIGH > MEDIUM > LOW
3. **Alphabetical** - Consistent fallback for same-reliability sources

## Directory Structure

```
parameters/
├── base/                    # Default parameters for all cancer types
│   ├── IL2_50/
│   │   ├── gpt_synthesis.yaml      # Highest priority
│   │   ├── marchingo_2014.yaml     # HIGH reliability
│   │   └── smith_2020.yaml         # MEDIUM reliability
│   └── K_T_C/
│       └── robertson_2012.yaml
└── pdac_2025/              # Cancer-specific overrides
    ├── tumor_growth_rate/
    │   ├── gpt_synthesis.yaml
    │   └── pdac_study_2023.yaml
    └── stromal_density/
        └── pancreas_2022.yaml
```

## Workflow Integration

The simplified system integrates seamlessly with model scripts:

```matlab
% projects/pdac_2025/immune_oncology_model_PDAC.m
% Single function call loads all parameters (YAML + calculated + legacy)
params_out = load_parameters_hybrid('pdac_2025');

% Use parameters in model initialization
model = simbio_init(model_name, time, solver, abs_tol, rel_tol, params_out);
```

## Calculated Parameters

The system automatically processes equation-based parameters:

```matlab
% Example calculated parameter
params_in.my_rate.Value = [];  % Empty value indicates calculation needed
params_in.my_rate.Equation = 'p(1) * p(2)';  % Expression to evaluate
params_in.my_rate.Factors = {'base_rate', 'scaling_factor'};  % Dependencies

% System automatically calculates:
% params_out.my_rate = base_rate * scaling_factor
```

## Metadata Structure

Each parameter includes comprehensive metadata:

```matlab
metadata = 
    parameter_name: 'IL2_50'
    parameter_units: 'nanomolarity'
    parameter_definition: 'Half-saturation constant for IL-2'
    mathematical_role: 'Controls IL-2 dose response in T cell activation'
    measurement_method: 'In vitro binding assays'
    disease_context: 'Healthy human T cells'
    data_reliability: 'HIGH'
    extraction_confidence: 'HIGH'  
    results: [struct with value, uncertainty, etc.]
    sources: [struct with citation, DOI, etc.]
    extraction_date: '2025-01-26'
    key_limitations: {'In vitro only', 'Healthy subjects'}
```

## Error Handling

The system provides clear error messages:

```matlab
% Parameter not found
Error: Parameter IL2_EC50 not found for cancer type pdac_2025

% Invalid units in YAML
Error: Referenced unit 'nM' does not exist. Use 'nanomolarity' instead.

% Invalid YAML syntax
Error: Error loading YAML file parameters/base/IL2_50/broken.yaml: Invalid syntax at line 15
```

## Testing

Run tests to verify parameter loading:

```matlab
% In MATLAB command window
run_tests  % Runs all tests including TestParameterLoading.m
```

The test suite verifies:
- PSA configuration loading
- Parameter loading and model setup
- Unit validation and model verification
- Integration with simulation framework

## Legacy Support

The system maintains backward compatibility:

- **MATLAB Parameter Files**: Automatic fallback to `.mat` parameter files
- **Existing Scripts**: No changes required to existing model scripts
- **Calculated Parameters**: Full support for equation-based parameter evaluation

## Performance Notes

- **Streamlined Loading**: Reduced complexity from 5 functions to 2 main functions
- **Single Function Call**: Complete parameter loading in one function call
- **Cached Results**: Parameters loaded once and reused throughout model setup
- **Error Prevention**: Early validation prevents downstream simulation errors

## Migration from Previous System

The new system is a drop-in replacement:

```matlab
% Old system (deprecated):
params_out = load_parameters_hybrid('pdac_2025');
params_out = load_parameters(params_out);

% New system (current):
params_out = load_parameters_hybrid('pdac_2025');  % All-in-one
```

## Removed Features

For simplification, the following features were removed:

- **Multi-source averaging**: Weighted averaging across sources
- **Confidence scoring**: Complex confidence-based source selection  
- **Source selection strategies**: Multiple selection algorithms
- **Parameter exclusion lists**: Project-specific parameter filtering

The streamlined system focuses on reliability-based selection with cancer-specific overrides while maintaining all essential functionality.