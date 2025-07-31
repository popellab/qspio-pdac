# Parameter Management System

## Overview

Simplified parameter loading system for QSP models with automatic cancer-specific parameter selection and predictable source hierarchy.

## Key Features

- **Multi-Cancer Support**: Automatic cancer type detection from project names
- **Hierarchical Loading**: Cancer-specific parameters override base parameters  
- **Simple Source Selection**: gpt_synthesis.yaml → reliability order → alphabetical
- **Legacy Integration**: Seamless fallback to existing MATLAB parameters
- **Single Function Interface**: One call loads everything

## Usage

### Basic Parameter Loading

```matlab
% Load all parameters - cancer type automatically detected
params = load_parameters_hybrid('pdac_2025');  % → PDAC parameters
params = load_parameters_hybrid('tnbc_study'); % → TNBC parameters  
params = load_parameters_hybrid('nsclc_2024'); % → NSCLC parameters

% Use in model
addparameter(model, 'IL2_50', params.IL2_50.Value, 'Units', params.IL2_50.Units);
```

### Model Building Integration

```matlab
function model = build_cancer_model(project_name)
    model = sbiomodel('Cancer_Model');
    
    % Load all parameters automatically
    params = load_parameters_hybrid(project_name);
    
    % Add parameters to model
    param_names = fieldnames(params);
    for i = 1:length(param_names)
        param = params.(param_names{i});
        addparameter(model, param_names{i}, param.Value, 'Units', param.Units);
    end
end
```

## Automatic Cancer Type Detection

The system automatically detects cancer type from project names:

- `'pdac_2025'` → loads from `parameters/PDAC/`
- `'tnbc_study'` → loads from `parameters/TNBC/`  
- `'nsclc_2024'` → loads from `parameters/NSCLC/`
- `'hcc_project'` → loads from `parameters/HCC/`
- `'other_name'` → loads from `parameters/OTHER/`

## Loading Hierarchy

**1. Cancer-Specific Parameters** (highest priority)
- `parameters/PDAC/param_name/` - Cancer-specific values
- Overrides base parameters when available

**2. Base Parameters** (fallback)  
- `parameters/base/param_name/` - Default values for all cancer types
- Used when cancer-specific version doesn't exist

**3. Legacy MATLAB Parameters** (final fallback)
- Existing MATLAB parameter functions
- Used for parameters not yet converted to YAML

## Source Selection Logic

Within each parameter directory, files are selected by priority:

1. **`gpt_synthesis.yaml`** - Preferred for consistency
2. **Highest reliability** - HIGH > MEDIUM > LOW (from YAML metadata)
3. **Alphabetical order** - First file if no reliability data

## Directory Structure

```
parameters/
├── base/                    # Default parameters for all cancer types
│   ├── IL2_50/
│   │   ├── gpt_synthesis.yaml      # ← Selected (priority 1)
│   │   └── marchingo_2014.yaml
│   └── K_T_C/
│       └── Robertson-Tessi_2012.yaml  # ← Selected (only file)
└── PDAC/                    # PDAC-specific overrides
    ├── k_ECM_CAF_sec/
    │   ├── gpt_synthesis.yaml      # ← Selected (priority 1)
    │   ├── brumskill_2023.yaml     # HIGH reliability
    │   └── nissen_2022.yaml        # MEDIUM reliability
    └── stromal_density/
        └── pancreas_2022.yaml      # ← Selected (only file)
```

## Parameter Structure

Each loaded parameter has this structure:

```matlab
params.IL2_50 = 
    Value: 0.22
    Units: 'nanomolar'  
    Notes: 'Half-saturation constant for IL-2 binding'
```

## Error Handling

Clear error messages for common issues:

```matlab
% Missing parameter directory
Warning: YAML PDAC parameters directory not found: /path/to/parameters/PDAC

% Invalid YAML file
Warning: Failed to load YAML parameter k_invalid: Invalid syntax

% Missing project directory  
Error: Project directory not found: /path/to/projects/missing_project
```

## System Architecture  

**Core Files** (505 total lines):
- `load_parameters_hybrid.m` (389 lines) - Main parameter loader
- `load_parameter_yaml.m` (116 lines) - Simple YAML parser

**Workflow**:
1. **Detect cancer type** from project name
2. **Load base parameters** from `parameters/base/`
3. **Override with cancer-specific** from `parameters/CANCER/`  
4. **Fallback to legacy MATLAB** for missing parameters
5. **Process calculated parameters** with dependencies

## Testing

Test the parameter system:

```matlab
% Load parameters and verify
params = load_parameters_hybrid('pdac_2025');
fprintf('Loaded %d parameters\n', length(fieldnames(params)));

% Test cancer type detection
params_pdac = load_parameters_hybrid('pdac_2025');   
params_tnbc = load_parameters_hybrid('tnbc_study');  % Future support
```

## Extending to New Cancer Types

To add support for a new cancer type:

1. **Create directory**: `parameters/NEW_CANCER/`
2. **Add YAML files**: For cancer-specific parameters
3. **Update detection** (optional): Add to `extract_cancer_type()` function
4. **Use immediately**: `load_parameters_hybrid('new_cancer_2025')`