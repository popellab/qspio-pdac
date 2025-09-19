# QSPIO Core

A quantitative systems pharmacology (QSP) modeling framework for cancer immunotherapy simulation and analysis.

## Overview

This MATLAB/SimBiology framework provides a modular platform for simulating immune responses to cancer therapies. The model includes tumor dynamics, immune cell populations, and pharmacokinetic/pharmacodynamic relationships to predict treatment outcomes across different cancer types.

## Quick Start

1. **Setup Environment**:
   ```matlab
   startup  % Add paths and configure environment
   ```

2. **Run Tests**:
   ```matlab
   run_tests  % Execute test suite
   ```

3. **Using Core Modules**:
   ```matlab
   % Core modules are designed to be imported into cancer-specific projects
   % See individual module documentation in core/modules/
   ```

## Core Modules

The framework provides modular components for:
- **Cancer Growth Models**: Tumor dynamics and progression
- **Immune Cell Dynamics**: T cell populations, APCs, and macrophages
- **Drug Pharmacokinetics**: PK/PD models for various therapies
- **Visualization Tools**: Plotting and analysis functions
- **Model Compilation**: Utilities for building and validating models

## Architecture

The framework uses a four-compartment model (Central, Peripheral, Tumor, Lymph Node) with modular therapy components:

### Available Therapy Modules
- Checkpoint inhibitors (PD-1, PD-L1, CTLA-4)
- Vaccine therapies (GVAX)
- Chemotherapy agents
- Combination therapy protocols

### Core Components
- Immune cell population dynamics
- Tumor-immune interactions
- Pharmacokinetic/pharmacodynamic modeling
- Biomarker simulation

## Usage in Projects

This repository contains core modules designed to be extended by cancer-specific projects:

```matlab
% Initialize model with core modules
model = simbio_init(model_name, time, solver, abs_tol, rel_tol, params);

% Add therapy modules
model = add_therapy_module(model, 'checkpoint_inhibitor');
model = add_therapy_module(model, 'vaccine_therapy');
```

## File Structure

```
├── core/               # Core MATLAB functionality
│   ├── modules/        # SimBiology therapy modules
│   ├── visualization/  # Plotting and analysis functions
│   ├── model_compilation/ # Model building utilities
│   ├── postprocessing/ # Analysis workflows
│   └── utils/          # Helper functions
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

## Citation

This model builds upon published work in computational immunology and quantitative systems pharmacology. See `changelog.md` for publication history.
