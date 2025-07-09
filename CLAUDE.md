# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Development Commands

### Running Tests
```matlab
run_tests
```
This command runs all tests in the `tests/` directory. It sets up the test environment and runs test scripts like `TestCheckpointBindingKinetics.m`.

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

#### Virtual Patient Generation:
- Uses Latin Hypercube Sampling for parameter space exploration
- `postprocessing/PSA_setup.m` - Sets up parameter distributions
- `postprocessing/simbio_PSA.m` - Runs batch simulations across parameter space
- `postprocessing/PSA_post.m` - Post-processes simulation results

#### Analysis Tools:
- **Sensitivity Analysis**: `postprocessing/PSA_PRCC.m` - Partial Rank Correlation Coefficients
- **Visualization**: `visualization/` directory contains plotting functions for waterfall plots, Kaplan-Meier curves, box plots
- **Clinical Endpoints**: Response evaluation (RECIST), progression-free survival, biomarker analysis

### Custom Units
The model uses custom SimBiology units:
- `cell` - Individual cells (mapped to 'molecule' in SimBiology)
- `mU` - Milliunit for concentrations (mapped to 'mole/liter')

### Model Workflow
1. **Model Setup**: Initialize base model with compartments and basic parameters
2. **Module Addition**: Add biological modules (cancer, immune cells, drugs)
3. **Parameter Assignment**: Load parameter sets (single patient or virtual cohort)
4. **Simulation**: Run individual or batch simulations
5. **Analysis**: Calculate clinical endpoints and perform sensitivity analysis

### Testing
Tests are located in `tests/` directory:
- `TestCheckpointBindingKinetics.m` - Tests checkpoint interaction calculations
- `TestCancerModule.m` - Tests cancer growth module functionality
- `setupTestEnv.m` - Common test environment setup

The model has been published in multiple peer-reviewed journals with modifications for different cancer types (TNBC, NSCLC, HCC, PDAC) as documented in `changelog.md`.