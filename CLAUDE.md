# Claude Development Guide

This file contains instructions and context for Claude Code to help with development and maintenance of the QSPIO PDAC repository.

## Repository Overview

QSPIO PDAC is a quantitative systems pharmacology (QSP) modeling framework specifically designed for pancreatic ductal adenocarcinoma (PDAC) immunotherapy simulation and analysis. This repository extends the core QSPIO framework with PDAC-specific implementations, parameters, and analysis workflows. The codebase is MATLAB-based with SimBiology models.

## Key Commands

### Testing
```bash
# Run MATLAB test suite
matlab -batch "run_tests"

# Run Python tests (use .venv)
.venv/bin/python tests/test_qsp_simulator.py
```

### Setup
```matlab
% Add paths and configure environment
startup
```

```bash
# Python environment (IMPORTANT: always use .venv for Python commands)
source .venv/bin/activate  # Activate virtual environment
# OR directly use: .venv/bin/python <script.py>
```

## Project Structure

- `core/` - Core MATLAB functionality (shared framework)
  - `modules/` - SimBiology model modules for different therapies
  - `visualization/` - Plotting and analysis functions
  - `postprocessing/` - Analysis workflows
  - `model_compilation/` - Model compilation utilities
  - `utils/` - Helper functions
- `projects/` - Cancer-specific implementations
  - `pdac_2025/` - PDAC-specific models and analysis
    - `parameters/` - PDAC-specific parameter files
    - `batch_jobs/` - SSH cluster processing workflows
    - Main analysis scripts (PSA, visualization, validation)
- `metadata/` - Reusable utilities for metadata and workflows
  - Python utilities for SBI workflows
  - MATLAB utilities for parameter management
  - Prior generation and loading functions
- `tests/` - Test suite
- `startup.m` - Environment setup
- `run_tests.m` - Test runner

## Common Development Tasks

### PDAC-Specific Model Development
1. Modify PDAC parameters in `projects/pdac_2025/parameters/`
2. Update PDAC model configuration in `immune_oncology_model_PDAC.m`
3. Test changes with `single_patient_validation.m`
4. Run population analysis with `PSA_script_PDAC.m`

### Adding New Therapy Modules
1. Create new module in `core/modules/` or extend existing PDAC modules
2. Update `projects/pdac_2025/gvax_module.m` for PDAC-specific implementations
3. Follow existing module naming conventions
4. Add appropriate tests in `projects/pdac_2025/test_*.m`

### Extending PDAC Analysis
- Add visualization functions in `core/visualization/`
- Implement PDAC-specific analysis in `projects/pdac_2025/PSA_*.m`
- Create utility functions in `core/utils/`
- Update batch processing workflows in `projects/pdac_2025/batch_jobs/`

### Visualization and Analysis
- Core plotting functions in `core/visualization/`
- PDAC-specific visualizations in `projects/pdac_2025/PSA_visualize_results.m`
- Patient trajectory analysis in `projects/pdac_2025/PSA_analyze_patients.m`
- RECIST response evaluation tools
- Survival analysis capabilities

## Development Guidelines

### Code Style
- Follow existing MATLAB conventions
- Use descriptive function and variable names
- Maintain modular architecture for project extension
- Design for reusability across cancer types

### Testing
- Run `run_tests` before committing changes
- Test module integration with core framework
- Verify compatibility with existing modules

### Module Design
- Create self-contained therapy modules
- Design for PDAC-specific tumor microenvironment
- Document module interfaces and dependencies
- Ensure compatibility with existing PDAC parameters

## PDAC Model Integration

### Running PDAC Analysis
```matlab
% Full population analysis (50 patients)
PSA_script_PDAC

% Single patient validation
single_patient_validation

% Create comprehensive visualizations
PSA_visualize_results

% Analyze individual patient trajectories
PSA_analyze_patients
```

### PDAC Module Types
- **Therapy modules**: GVAX, checkpoint inhibitors for PDAC
- **Visualization modules**: PDAC-specific plotting and analysis functions
- **Parameter modules**: PDAC-specific parameter distributions
- **Batch processing**: SSH cluster integration for large-scale analysis

## Useful File Patterns

### PDAC-Specific Files
- `projects/pdac_2025/PSA_*.m` - PDAC population analysis scripts
- `projects/pdac_2025/*_module.m` - PDAC-specific therapy modules
- `projects/pdac_2025/parameters/*.m` - PDAC parameter files
- `projects/pdac_2025/test_*.m` - PDAC module testing scripts
- `projects/pdac_2025/single_patient_validation.m` - Individual patient validation

### Core Framework Files
- `*_module.m` - Therapy-specific modules in `core/modules/`
- `PSA_*.m` - Analysis functions in `core/postprocessing/` and `core/visualization/`
- `*_plot*.m` - Visualization functions in `core/visualization/`
- `simbio_*.m` - Model compilation utilities

### Core Functions
- `startup.m` - Environment configuration
- `run_tests.m` - Test suite runner
- Functions in `core/utils/` - General utilities

## PDAC-Specific Workflows

### Parameter Sensitivity Analysis
1. Configure parameters in `projects/pdac_2025/parameters/PSA_param_in_PDAC.m`
2. Run analysis with `projects/pdac_2025/PSA_script_PDAC.m`
3. Visualize results with `projects/pdac_2025/PSA_visualize_results.m`
4. Analyze patient trajectories with `projects/pdac_2025/PSA_analyze_patients.m`

### Batch Processing
- SSH cluster integration in `projects/pdac_2025/batch_jobs/`
- Input chunking for parallel processing
- Job script generation and management
- Output aggregation and analysis

### Simulation-Based Inference (SBI)
1. Generate prior distributions: `python metadata/generate_sbi_priors.py`
2. Configure workflow in `projects/pdac_2025/sbi_workflow.py`
3. Run SBI training: `python projects/pdac_2025/sbi_workflow.py`
4. Uses `metadata/qsp_simulator.py` to interface Python SBI with MATLAB QSP models
5. Leverages `metadata/run_sbi_prior_simulations.m` for batch simulation execution