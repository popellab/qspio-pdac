# Parameter Management System

## Overview

Smart parameter loading system for QSPIO-PDAC model that handles hierarchical parameter structure with cancer-specific overrides and multiple sources per parameter.

## Key Features

- **Hierarchical Loading**: Cancer-specific parameters override base parameters
- **Multi-Source Support**: Handle multiple estimates for same parameter  
- **Source Selection**: Choose best source using various strategies
- **Weighted Averaging**: Combine multiple sources with confidence weighting
- **Metadata Tracking**: Full provenance and reliability information

## Usage Examples

### Basic Parameter Loading

```matlab
% Get parameter with default settings
[value, metadata] = get_parameter_value('IL2_50', 'PDAC');

% Use in model
addparameter(model, 'IL2_50', value, 'Units', metadata.parameter_units);
```

### Advanced Source Selection

```matlab
% Use highest confidence source
options.source_preference = 'highest_confidence';
[value, metadata, info] = get_parameter_value('K_T_C', 'PDAC', options);

% Use specific source file
options.source_preference = 'Robertson-Tessi_2012.yaml';
[value, metadata] = get_parameter_value('TGFb_50', 'base', options);

% Average across all sources
options.source_preference = 'average';
[value, metadata, info] = get_parameter_value('tumor_growth_rate', 'PDAC', options);

% Check what sources were available
fprintf('Selected from %d available sources\n', info.source_count);
```

### Model Building Integration

```matlab
function model = build_pdac_model()
    model = sbiomodel('PDAC_Model');
    cancer_type = 'PDAC';
    
    % Get all required parameters
    param_names = {'IL2_50', 'K_T_C', 'TGFb_50', 'tumor_growth_rate'};
    
    for i = 1:length(param_names)
        [value, metadata] = get_parameter_value(param_names{i}, cancer_type);
        addparameter(model, param_names{i}, value, 'Units', metadata.parameter_units);
        
        % Store metadata for provenance
        model.UserData.parameter_metadata.(param_names{i}) = metadata;
    end
end
```

## Source Selection Methods

### `'default'` (Recommended)
- Looks for `default.yaml` first
- Falls back to first alphabetical source
- Consistent, predictable behavior

### `'highest_confidence'`  
- Uses `data_reliability` and `extraction_confidence` scores
- Includes recency bonus for newer extractions
- Best for high-stakes model applications

### `'latest'`
- Uses most recent `extraction_date`
- Good for incorporating newest research
- May sacrifice quality for recency

### `'average'`
- Confidence-weighted average of all sources
- Provides uncertainty quantification
- Best when sources disagree

### Specific filename
- Use exact source: `'Robertson-Tessi_2012.yaml'`
- Full control over source selection
- Good for reproducing specific analyses

## Directory Structure

```
parameters/
├── base/                    # Default parameters for all cancer types
│   ├── IL2_50/
│   │   ├── marchingo_2014.yaml
│   │   └── smith_2020.yaml
│   └── K_T_C/
│       └── Robertson-Tessi_2012.yaml
└── PDAC/                    # PDAC-specific overrides
    ├── tumor_growth_rate/
    │   ├── pdac_study_2023.yaml
    │   └── default.yaml
    └── stromal_density/
        └── pancreas_2022.yaml
```

## Metadata Structure

Each parameter includes comprehensive metadata:

```matlab
metadata = 
    parameter_name: 'IL2_50'
    parameter_units: 'nanomolar'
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
Error: Parameter IL2_EC50 not found for cancer type PDAC

% Source file not found  
Error: Specified source file smith_2019.yaml not found

% Invalid YAML
Error: Error loading YAML file parameters/base/IL2_50/broken.yaml: Invalid syntax at line 15
```

## Integration with PSA Workflow

The parameter system integrates seamlessly with existing PSA workflow:

```matlab
% PSA script with parameter loading
function run_psa_with_smart_loading()
    % Configure parameter selection
    options.source_preference = 'highest_confidence';
    
    % Load base parameters  
    param_names = get_all_parameter_names('PDAC');
    param_values = [];
    
    for i = 1:length(param_names)
        [value, metadata] = get_parameter_value(param_names{i}, 'PDAC', options);
        param_values(i) = value;
    end
    
    % Run PSA with loaded parameters
    PSA_simulate(model, param_values, ...);
end
```

## Testing

Run tests to verify parameter loading:

```matlab
% In MATLAB command window
cd tests/
TestParameterManagement
```

## Project Configuration Support

### `load_project_parameters.m`

Load parameters according to a project configuration file with support for exclusion lists.

```matlab
params = load_project_parameters('projects/my_study/parameter_config.yaml', options);
```

**Options:**
- `validate_params`: Whether to validate parameter loading (default: true)
- `verbose`: Whether to display detailed loading information (default: false)

### Configuration File Format

```yaml
# projects/my_study/parameter_config.yaml
cancer_type: "PDAC"

parameter_preferences:
  IL2_EC50: "highest_confidence"
  tumor_growth_rate: "average"
  Tcell_prolif_rate: "smith_2020.yaml"
  default_selection: "default"

parameter_overrides:
  stromal_density: 0.6

exclude_list:
  - "deprecated_param"
  - "experimental_param"
```

### Project Configuration Usage

```matlab
% Load all parameters for a project
params = load_project_parameters('projects/pdac_2025/parameter_config.yaml');

% Load with verbose output
options.verbose = true;
params = load_project_parameters('projects/my_study/config.yaml', options);

% Access loaded parameters
tumor_rate = params.tumor_growth_rate;
il2_ec50 = params.IL2_EC50;

% Use in model
addparameter(model, 'tumor_growth_rate', params.tumor_growth_rate);
```

### Benefits of Project Configurations

- **Reproducible parameter sets** for specific studies
- **Exclusion of deprecated or irrelevant parameters**
- **Custom selection strategies** per parameter
- **Direct parameter overrides** when needed
- **Simplified parameter management** for complex projects
- **Study-specific documentation** of parameter choices

## Future Enhancements

- **Automatic Quality Scoring**: ML-based parameter quality assessment
- **Version Control**: Track parameter changes over time  
- **Literature Integration**: Auto-update from PubMed searches
- **Uncertainty Propagation**: Full UQ through parameter loading