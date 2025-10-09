# QSPIO PDAC

A quantitative systems pharmacology (QSP) modeling framework specifically designed for pancreatic ductal adenocarcinoma (PDAC) immunotherapy simulation and analysis.

## Overview

This MATLAB/SimBiology framework provides a specialized platform for simulating immune responses to PDAC therapies. Built on the core QSPIO framework, this repository contains PDAC-specific implementations, parameters, and analysis workflows. The model includes PDAC tumor dynamics, immune cell populations, and pharmacokinetic/pharmacodynamic relationships optimized for pancreatic cancer immunotherapy research.

## Quick Start

1. **Setup Environment**:
   ```matlab
   startup  % Add paths and configure environment
   ```

2. **Run Tests**:
   ```matlab
   run_tests  % Execute test suite
   ```

3. **PDAC Analysis Workflows**:
   ```matlab
   cd projects/pdac_2025

   % Single patient validation
   single_patient_validation

   % Full population analysis (50 patients)
   PSA_script_PDAC

   % Create comprehensive visualizations
   PSA_visualize_results

   % Analyze individual patient trajectories
   PSA_analyze_patients
   ```

## PDAC-Specific Components

This repository provides specialized components for PDAC research:
- **PDAC Tumor Models**: Pancreatic cancer-specific growth dynamics and microenvironment
- **GVAX Immunotherapy**: Granulocyte-macrophage colony-stimulating factor vaccine modeling
- **Checkpoint Inhibitors**: PD-1/PD-L1 therapy models optimized for PDAC
- **PDAC Parameters**: Disease-specific parameter distributions and patient populations
- **Batch Processing**: SSH cluster integration for large-scale parameter sensitivity analysis
- **Visualization Tools**: PDAC-specific plotting and analysis functions

## Architecture

The framework uses a four-compartment model (Central, Peripheral, Tumor, Lymph Node) with PDAC-specific therapy components:

### PDAC Therapy Modules
- **GVAX**: Pancreatic cancer vaccine therapy (`projects/pdac_2025/gvax_module.m`)
- **Checkpoint inhibitors**: PD-1/PD-L1 optimized for PDAC microenvironment
- **Combination protocols**: GVAX + checkpoint inhibitor combinations

### PDAC-Specific Components
- PDAC tumor microenvironment modeling
- Pancreatic cancer immune cell dynamics
- PDAC-specific pharmacokinetic/pharmacodynamic parameters
- Biomarker simulation for PDAC immunotherapy
- Patient stratification and response prediction

## PDAC Analysis Workflows

This repository contains complete PDAC-specific analysis pipelines:

### Parameter Sensitivity Analysis
```matlab
% Configure virtual patient population
edit projects/pdac_2025/parameters/PSA_param_in_PDAC.m

% Run population analysis
PSA_script_PDAC  % Analyzes 50 virtual PDAC patients

% Visualize population results
PSA_visualize_results  % Creates comprehensive plots

% Analyze individual trajectories
PSA_analyze_patients  % Patient-level response analysis
```

### Model Validation
```matlab
% Single patient simulation with median parameters
single_patient_validation

% Module-specific testing
test_GVAX_module
test_nivolumab_module
```

## File Structure

```
├── core/               # Core MATLAB functionality (shared framework)
│   ├── modules/        # SimBiology therapy modules
│   ├── visualization/  # Plotting and analysis functions
│   ├── model_compilation/ # Model building utilities
│   ├── postprocessing/ # Analysis workflows
│   └── utils/          # Helper functions
├── projects/           # Cancer-specific implementations
│   └── pdac_2025/      # PDAC-specific models and analysis
│       ├── parameters/ # PDAC parameter files and distributions
│       ├── batch_jobs/ # SSH cluster processing workflows
│       ├── cache/      # Simulation result caching
│       ├── PSA_*.m     # Population analysis scripts
│       ├── gvax_module.m # PDAC-specific GVAX implementation
│       ├── test_*.m    # PDAC module testing
│       └── README.md   # PDAC project documentation
├── tests/              # Test suite
├── startup.m           # Environment setup
└── run_tests.m         # Test runner
```

## Requirements

- MATLAB R2020b or later
- SimBiology Toolbox
- Statistics and Machine Learning Toolbox

## License

MIT License - see [LICENSE](LICENSE) file for details.

## PDAC-Specific Features

- **Virtual Patient Population**: 50 PDAC patients with realistic parameter distributions
- **GVAX Modeling**: Comprehensive granulocyte-macrophage colony-stimulating factor vaccine simulation
- **Combination Therapy**: GVAX + checkpoint inhibitor protocols
- **Clinical Endpoints**: RECIST response, progression-free survival, overall survival
- **Biomarker Analysis**: Immune cell populations, cytokine profiles, tumor markers
- **Batch Processing**: Parallel simulation on SSH clusters for large-scale analysis

## Citation

This model builds upon published work in computational immunology and quantitative systems pharmacology, with PDAC-specific implementations and parameters. See `changelog.md` for publication history and PDAC-specific model development.
