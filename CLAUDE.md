# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Development Commands

### Running Tests
```matlab
run_tests
```
This command runs all tests in the `tests/` directory. It sets up the test environment and runs test scripts like `TestCheckpointBindingKinetics.m`.

### Parameter Management

#### Virtual Environment Setup
Before working with parameter processing tools, activate the Python virtual environment:
```bash
# From the QSPIO-PDAC root directory
source venv/bin/activate
```

#### Generating Parameter JSON
```bash
# Generate from main parameters directory
./scripts/generate_parameters.sh

# Generate from to-review directory (includes existing parameters for comparison)
./scripts/generate_parameters.sh --review
```
Run this script after modifying parameter YAML files. The `--review` flag generates JSON from `llm-workflows/to-review/` and merges with existing parameters for easy comparison in the parameter browser.

#### Manual Parameter Processing
For direct control over parameter processing:
```bash
# Activate venv first (if using virtual environment)
source venv/bin/activate

# Install requirements (if needed)
pip install -r requirements.txt

# Generate parameters.json directly
python3 scripts/generate_parameter_json.py --parameters-dir parameters --output ../qsp-param-browser/public/parameters.json

# Or generate from to-review parameters for comparison
python3 scripts/generate_parameter_json.py --from-review --output ../qsp-param-browser/public/parameters.json
```

### LLM-Based Parameter Extraction

The project includes an automated workflow for extracting parameters from scientific literature using Large Language Models:

#### Workflow Structure
```
llm-workflows/
├── batch_jobs/           # Batch processing files (gitignored)
│   ├── *.csv            # Input parameter lists
│   ├── batch_requests.jsonl  # Generated batch requests
│   └── *_results.jsonl  # LLM extraction results
├── to-review/           # Extracted parameters for review (gitignored) 
│   ├── base/           # Base parameters
│   ├── PDAC/          # Cancer-specific parameters
│   └── ...            # Other cancer types
└── scripts/           # Automation scripts
    ├── create_batch.py       # Create batch extraction requests
    ├── upload_batch.py       # Upload to OpenAI batch API
    ├── batch_monitor.py      # Monitor batch progress
    ├── unpack_results.py     # Extract results to YAML files
    └── batch_workflow_commands.sh  # Complete workflow
```

#### Running Parameter Extraction
```bash
# 1. Create batch requests from parameter CSV
python llm-workflows/scripts/create_batch.py llm-workflows/batch_jobs/input_parameters.csv

# 2. Upload to OpenAI batch API
python llm-workflows/scripts/upload_batch.py llm-workflows/batch_jobs/batch_requests.jsonl

# 3. Monitor batch completion
python llm-workflows/scripts/batch_monitor.py batch_12345 --download

# 4. Extract results to to-review directory
python llm-workflows/scripts/unpack_results.py llm-workflows/batch_jobs/batch_12345_results.jsonl

# 5. Generate parameter JSON for review
./scripts/generate_parameters.sh --review
```

The `--review` mode merges newly extracted parameters with existing ones, tagging each study by source directory for easy comparison in the parameter browser.

### Environment Setup
```matlab
startup
```
Run this at the beginning of any MATLAB session to add all project subdirectories to the path and set formatting options.

For testing specifically, use:
```matlab
setupTestEnv
```
This sets up SimBiology custom units ('cell', 'mU') and adds all project paths.

### Running Simulations
Main simulation scripts are in `scripts/`:
- `immune_oncology_model_PDAC.m` - Base model setup for PDAC
- `PSA_script_PDAC.m` - Parameter sensitivity analysis and virtual clinical trials
- `PSA_script_PDAC_GVAX.m` - GVAX-specific analysis

## Code Architecture

### Core Model Structure
This is a quantitative systems pharmacology (QSP) model for pancreatic ductal adenocarcinoma (PDAC) immunotherapy built using MATLAB's SimBiology toolbox.

#### Key Components:
- **Model Initialization**: `model/simbio_init.m` creates the base SimBiology model with 4 compartments (Central, Peripheral, Tumor, Lymph Node)
- **Modular Design**: Each biological component is implemented as a separate module in `model/`:
  - `cancer_module.m` - Tumor growth (Gompertzian/logistic)
  - `Teff_module.m` - CD8+ T effector cells
  - `Treg_module.m` - Regulatory T cells
  - `Th_module.m` - CD4+ T helper cells
  - `APC_module.m` - Antigen presenting cells
  - `macrophage_module.m` - Macrophage populations
  - `checkpoint_module.m` - PD-1/PD-L1, CTLA-4 interactions
  - `pk_module.m` - Pharmacokinetic models for drugs

#### Parameter Management:
- `parameters/parameters_PDAC.m` - Base parameter set for PDAC
- `parameters/PSA_param_in_PDAC.m` - Parameter distributions for virtual patient generation
- `parameters/load_parameters.m` - Loads and processes parameter structures
- `core/parameter_management/extraction/` - Parameter extraction tools for experimental data:
  - `hill_optimization.R` - R functions for fitting Hill equation parameters (Hill coefficient, EC50) from dose-response data with R² calculation

#### Parameter Sensitivity Analysis (PSA) - Refactored Workflow:
The PSA workflow has been completely refactored for improved usability and maintainability:

##### Core PSA Functions (`postprocessing/PSA/`):
- `PSA_config.m` - Centralized configuration for PSA settings, outputs, and filters
- `PSA_generate_parameters.m` - Latin Hypercube Sampling for virtual patient generation
- `PSA_simulate.m` - Batch simulations with error handling and metadata tracking
- `PSA_postprocess.m` - Post-processes results (clonality, ratios, tumor size changes)
- `PSA_filter_patients.m` - Patient filtering based on plausibility criteria
- `PSA_extract_outputs.m` - Extract specified outputs from filtered results
- `PSA_PRCC.m` - Partial Rank Correlation Coefficient sensitivity analysis

##### Simplified PSA Script Structure:
Example workflow in `scripts/PSA_script_PDAC_GVAX.m`:
1. **Configuration**: `PSA_config()` - Sets up analysis parameters
2. **Model Setup**: Load model script and dosing schedule
3. **Parameter Setup**: `PSA_generate_parameters()` - Generate virtual patients
4. **Simulation**: `PSA_simulate()` - Run batch simulations
5. **Postprocessing**: `PSA_postprocess()` - Extract derived metrics
6. **Filtering**: `PSA_filter_patients()` - Apply plausibility filters
7. **Output Extraction**: `PSA_extract_outputs()` - Get analysis outputs
8. **Sensitivity Analysis**: `PSA_PRCC()` - Correlation analysis

##### Configuration System:
- `PSA_output_config.m` - Defines outputs for sensitivity analysis
- `PSA_filter_config.m` - Defines patient filtering criteria
- Modular design allows easy customization of analysis parameters

##### Utility Functions (`postprocessing/utils/`):
- `clonality.m` - T cell clonality calculations
- `calculate_ratio.m` - T cell subset ratios
- `tumSizePerc.m` - Tumor size percentage changes
- `calculate_prcc.m` - PRCC calculation utilities

#### Analysis Tools:
- **Visualization**: `visualization/` directory contains plotting functions for waterfall plots, Kaplan-Meier curves, box plots
- **Clinical Endpoints**: Response evaluation (RECIST), progression-free survival, biomarker analysis

### Custom Units
The model uses custom SimBiology units:
- `cell` - Individual cells (mapped to 'molecule' in SimBiology)
- `mU` - Milliunit for concentrations (mapped to 'mole/liter')

### SimBiology Syntax Guidelines

#### Data Selection from Simulation Results
When selecting species data from SimBiology simulation results, use native methods with proper syntax:

**Preferred: `select` method with cell array syntax**
```matlab
% Correct syntax - query arguments as cell array
selected_data = select(simData, {'Type', 'species', 'Compartment', 'V_T', 'Name', 'T1'});
data = selected_data.Data;
time = selected_data.Time;

% For compartment-level selection
selected_data = select(simData, {'Compartment', 'V_T'});
```

**Alternative: `selectbyname` method (deprecated in newer versions)**
```matlab
% Legacy syntax - works but may be deprecated
[time, data, names] = selectbyname(simData, 'V_T.T1');
```

**Common Mistakes to Avoid:**
```matlab
% WRONG - query arguments as separate strings (causes "must be cell array" error)
selected_data = select(simData, 'Type', 'species', 'Compartment', 'V_T', 'Name', 'T1');

% WRONG - mixing parameter styles
selected_data = select(simData, 'Type', 'species', {'Compartment', 'V_T'});
```

#### Documentation Reference
When in doubt about SimBiology syntax, consult the current MATLAB documentation:
- Use `help select` or `doc select` in MATLAB
- Check MathWorks documentation online for the installed SimBiology version
- SimBiology syntax can change between MATLAB releases - always verify current API

### Model Workflow

#### Single Patient Simulation:
1. **Model Setup**: Initialize base model with compartments and basic parameters
2. **Module Addition**: Add biological modules (cancer, immune cells, drugs)
3. **Parameter Assignment**: Load parameter sets from `parameters/parameters_PDAC.m`
4. **Simulation**: Run individual simulation
5. **Analysis**: Calculate clinical endpoints and biomarkers

#### PSA Workflow (Virtual Clinical Trial):
1. **Configuration**: Use `PSA_config()` to set up analysis parameters
2. **Model Setup**: Load model script (e.g., `immune_oncology_model_PDAC.m`)
3. **Parameter Generation**: Use `PSA_generate_parameters()` with Latin Hypercube Sampling
4. **Batch Simulation**: Run `PSA_simulate()` across virtual patient cohort
5. **Postprocessing**: Extract derived metrics with `PSA_postprocess()`
6. **Patient Filtering**: Apply plausibility criteria with `PSA_filter_patients()`
7. **Output Extraction**: Get analysis outputs with `PSA_extract_outputs()`
8. **Sensitivity Analysis**: Perform PRCC analysis with `PSA_PRCC()`

### Testing
Tests are located in `tests/` directory:
- `TestCheckpointBindingKinetics.m` - Tests checkpoint interaction calculations
- `TestCancerModule.m` - Tests cancer growth module functionality
- `setupTestEnv.m` - Common test environment setup

The model has been published in multiple peer-reviewed journals with modifications for different cancer types (TNBC, NSCLC, HCC, PDAC) as documented in `changelog.md`.

## Priority Improvements

Based on codebase analysis, here are the top 5 improvements in priority order:

### 1. Expand Test Coverage
**Current State**: Only 2 test files for 91 MATLAB files (~2% coverage)
- Most model modules (cancer_module.m, checkpoint_module.m, etc.) lack dedicated tests
- PSA workflow functions are untested despite being critical for virtual clinical trials
- No integration tests for end-to-end workflows

**Improvement**: Create comprehensive test suite covering all modules, PSA functions, and integration scenarios.

### 2. Implement Parallel Computing for PSA Simulations
**Current State**: Sequential execution in PSA_simulate.m using regular `for` loop
- Virtual clinical trials with 500+ patients run serially
- Each simulation takes significant time, making large cohorts impractical

**Improvement**: Replace with `parfor` loops and implement parallel-safe model copying to dramatically reduce simulation time for virtual clinical trials.

### 3. Add Input Validation and Error Handling
**Current State**: Minimal validation in model modules
- Functions use basic inputParser but lack comprehensive validation
- Missing bounds checking for physiological parameters
- Error messages could be more informative

**Improvement**: Implement robust parameter validation, bounds checking, and descriptive error messages across all modules.

### 4. Eliminate Version Control Artifacts ✅ COMPLETED
**Current State**: Multiple .asv files present (backup files from MATLAB editor)
- Files like Teff_module.asv, cabozantinib_module.asv should not be in version control
- Git status shows many deleted files, indicating recent cleanup but .asv files remain

**Improvement**: Clean up .asv files and update .gitignore to prevent future inclusion of editor backup files.

**Status**: ✅ Complete - Removed 4 .asv files, .gitignore already properly configured

### 5. Refactor Large Functions for Better Maintainability 🔄 IN PROGRESS
**Current State**: Some model modules appear to be monolithic
- Complex biological modules likely contain multiple responsibilities
- Limited code reuse between similar modules (e.g., different T cell types)

**Improvement**: Break down large functions into smaller, focused functions and extract common patterns into shared utilities to improve maintainability and reduce code duplication.

**Progress**: 
✅ **checkpoint_module.m refactored** (370→352 lines, 5% reduction)
- Extracted `add_checkpoint_binding_params()` helper function
- Simplified repetitive parameter creation (40+ lines → 12 lines in helper)
- Maintained full functionality while improving readability
- Next: Teff_module.m, Treg_module.m (similar patterns)
- Don't use verbose error handling that adds to software bloat.