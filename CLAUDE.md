# Claude Development Guide

This file contains instructions and context for Claude Code to help with development and maintenance of the QSPIO Core repository.

## Repository Overview

QSPIO Core is a quantitative systems pharmacology (QSP) modeling framework for cancer immunotherapy simulation and analysis. The codebase is MATLAB-based with SimBiology models, designed as core modules for cancer-specific projects to extend.

## Key Commands

### Testing
```bash
# Run MATLAB test suite
matlab -batch "run_tests"
```

### Setup
```matlab
% Add paths and configure environment
startup
```

## Project Structure

- `core/` - Core MATLAB functionality
  - `modules/` - SimBiology model modules for different therapies
  - `visualization/` - Plotting and analysis functions
  - `postprocessing/` - Analysis workflows
  - `model_compilation/` - Model compilation utilities
  - `utils/` - Helper functions
- `tests/` - Test suite
- `startup.m` - Environment setup
- `run_tests.m` - Test runner

## Common Development Tasks

### Adding New Therapy Modules
1. Create new module in `core/modules/`
2. Follow existing module naming conventions
3. Implement SimBiology model components
4. Add appropriate tests

### Extending Core Functionality
- Add visualization functions in `core/visualization/`
- Implement analysis workflows in `core/postprocessing/`
- Create utility functions in `core/utils/`

### Model Development
- Individual therapy modules in `core/modules/`
- Model compilation utilities in `core/model_compilation/`
- Follow existing naming conventions
- Ensure modular design for project extension

### Visualization and Analysis
- Plotting functions in `core/visualization/`
- Analysis workflows in `core/postprocessing/`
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
- Design for easy integration into cancer-specific projects
- Document module interfaces and dependencies

## Module Integration

### Adding Modules to Projects
```matlab
% Initialize model with core modules
model = simbio_init(model_name, time, solver, abs_tol, rel_tol, params);

% Add therapy modules
model = add_therapy_module(model, 'checkpoint_inhibitor');
model = add_therapy_module(model, 'vaccine_therapy');
```

### Core Module Types
- **Therapy modules**: Individual treatment components
- **Visualization modules**: Plotting and analysis functions
- **Compilation utilities**: Model building and validation

## Useful File Patterns

### MATLAB Files
- `*_module.m` - Therapy-specific modules in `core/modules/`
- `PSA_*.m` - Analysis functions in `core/postprocessing/`
- `*_plot*.m` - Visualization functions in `core/visualization/`
- `simbio_*.m` - Model compilation utilities

### Core Functions
- `startup.m` - Environment configuration
- `run_tests.m` - Test suite runner
- Functions in `core/utils/` - General utilities