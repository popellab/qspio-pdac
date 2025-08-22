# QSPIO-PDAC

A quantitative systems pharmacology (QSP) model for pancreatic ductal adenocarcinoma (PDAC) immunotherapy simulation and analysis.

## Overview

This MATLAB/SimBiology model simulates the immune response to checkpoint inhibitor therapy in PDAC patients. The model includes tumor dynamics, immune cell populations, and pharmacokinetic/pharmacodynamic relationships to predict treatment outcomes.

## Quick Start

1. **Setup Environment**:
   ```matlab
   startup  % Add paths and configure environment
   ```

2. **Run Single Patient Simulation**:
   ```matlab
   immune_oncology_model_PDAC  % Creates model with default parameters
   ```

3. **Run Parameter Sensitivity Analysis**:
   ```matlab
   cd projects/pdac_2025
   PSA_script_PDAC  % Virtual clinical trial with SSH cluster processing
   ```

4. **Single Patient Validation**:
   ```matlab
   cd projects/pdac_2025
   single_patient_validation  % Comprehensive validation with median parameters
   ```

5. **Run Tests**:
   ```matlab
   run_tests  % Execute test suite
   ```

## Key Features

The model uses a modular architecture with separate modules for cancer growth, immune cell dynamics, and drug pharmacokinetics. Virtual clinical trials and sensitivity analyses are conducted with Latin Hypercube Sampling to generate cohorts of virtual patients. Clinical endpoints include RECIST response evaluation, progression-free survival, and biomarker analysis, with comprehensive visualization through waterfall plots, Kaplan-Meier curves, and sensitivity analysis using Partial Rank Correlation Coefficients.

## Model Components

The model simulates four anatomical compartments (Central, Peripheral, Tumor, Lymph Node) with key immune cell populations including CD8+ T cells, CD4+ T cells, regulatory T cells, antigen-presenting cells, and macrophages. Therapeutic interventions include checkpoint inhibitors targeting PD-1, PD-L1, and CTLA-4 pathways, as well as GVAX vaccine therapy. Primary endpoints focus on tumor volume dynamics, immune activation states, and predictive biomarkers.

## Parameter Management

The model uses a hierarchical parameter system with cancer-specific overrides and automated source selection:

### Loading Parameters
```matlab
% Load all parameters for a specific cancer type
params_out = load_parameters_hybrid('pdac_2025');

% Use in model initialization  
model = simbio_init(model_name, time, solver, abs_tol, rel_tol, params_out);
```

### Parameter Hierarchy
- **Cancer-specific parameters** (e.g., `parameters/PDAC/`) override base parameters
- **Source selection** prioritizes: `gpt_synthesis.yaml` → HIGH reliability → MEDIUM → LOW → alphabetical
- **Legacy fallback** maintains compatibility with existing MATLAB parameter files
- **Calculated parameters** automatically evaluate equation-based expressions

### Parameter Structure
```
parameters/
├── base/                    # Default parameters for all cancer types
│   └── parameter_name/
│       ├── gpt_synthesis.yaml      # Highest priority
│       ├── study_high.yaml         # HIGH reliability  
│       └── study_medium.yaml       # MEDIUM reliability
└── CANCER_TYPE/             # Cancer-specific overrides
    └── parameter_name/
        └── cancer_study.yaml
```

## File Structure

```
├── scripts/            # User-facing scripts and utilities
│   ├── generate_parameters.sh      # Generate parameter JSON for browser
│   ├── generate_parameter_json.py  # Python implementation
│   └── deploy_parameters.sh        # Deploy parameters to remote browser
├── model/              # SimBiology model modules
├── parameters/         # Parameter definitions and distributions
├── postprocessing/     # PSA workflow and analysis functions
├── llm-workflows/      # LLM-based parameter extraction workflow
│   ├── batch_jobs/     # Batch processing files (gitignored)
│   ├── to-review/      # Parameter review area (gitignored)
│   └── scripts/        # LLM workflow automation scripts
├── core/parameter_management/
│   └── extraction/     # Parameter extraction from experimental data
│       └── hill_optimization.R  # Hill equation fitting (Hill coefficient, EC50, R²)
├── tests/             # Test suite
├── visualization/     # Plotting functions
├── requirements.txt   # Python dependencies
```

## Requirements

### MATLAB
- MATLAB R2020b or later
- SimBiology Toolbox
- Statistics and Machine Learning Toolbox

### Python (for parameter processing)
- Python 3.8 or later
- Install dependencies: `pip install -r requirements.txt`
  - PyYAML for parameter processing
  - pandas for data analysis
  - openpyxl for Excel file handling
  - openai for LLM batch processing

## License

MIT License - see [LICENSE](LICENSE) file for details.

## Known Issues

### Cabozantinib Module Numerical Instability
The `cabozantinib_module.m` currently has numerical stability issues causing "step size zero" errors:
- **Root cause**: Likely units mismatch in PK parameters or duplicate reaction definitions
- **Workaround**: Use `nabpaclitaxel_module.m` for chemotherapy combinations instead
- **Status**: Under investigation - cabozantinib module disabled in `immune_oncology_model_PDAC.m`
- **Debug files**: See `scratch/debug_cabo_error.m` for systematic troubleshooting

## Future Development

### Code Organization Improvements
As the codebase grows, consider implementing MATLAB Package Directories (`+foldername`) for better namespace management:
- `+parameters/` - Parameter functions with namespace isolation
- `+visualization/` - Plotting functions with clean separation 
- `+postprocessing/` - Analysis utilities in organized packages

This would enable clean dot notation (`parameters.PSA_param_in_PDAC_GVAX()`) and prevent name clashes as modules expand.

## Citation

This model builds upon published work in computational immunology and quantitative systems pharmacology. See `changelog.md` for publication history.
