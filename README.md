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
   PSA_script_PDAC_GVAX  % Virtual clinical trial with 500 patients
   ```

4. **Run Tests**:
   ```matlab
   run_tests  % Execute test suite
   ```

## Key Features

- **Modular Architecture**: Separate modules for cancer, immune cells, and drug PK/PD
- **Virtual Clinical Trials**: Parameter sensitivity analysis with Latin Hypercube Sampling
- **Clinical Endpoints**: RECIST response, progression-free survival, biomarker analysis
- **Sensitivity Analysis**: Partial Rank Correlation Coefficient (PRCC) analysis
- **Visualization**: Waterfall plots, Kaplan-Meier curves, box plots

## Model Components

- **Compartments**: Central, Peripheral, Tumor, Lymph Node
- **Cell Types**: CD8+ T cells, CD4+ T cells, Tregs, APCs, Macrophages
- **Therapies**: Checkpoint inhibitors (PD-1, PD-L1, CTLA-4), GVAX vaccine
- **Endpoints**: Tumor volume, immune activation, biomarkers

## File Structure

```
├── model/              # SimBiology model modules
├── parameters/         # Parameter definitions and distributions
├── postprocessing/     # PSA workflow and analysis functions
├── scripts/            # Main simulation scripts
├── tests/             # Test suite
├── visualization/     # Plotting functions
└── CLAUDE.md          # Detailed developer documentation
```

## Requirements

- MATLAB R2020b or later
- SimBiology Toolbox
- Statistics and Machine Learning Toolbox

## License

MIT License - see [LICENSE](LICENSE) file for details.

## Citation

This model builds upon published work in computational immunology and quantitative systems pharmacology. See `changelog.md` for publication history.