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

The model uses a modular architecture with separate modules for cancer growth, immune cell dynamics, and drug pharmacokinetics. Virtual clinical trials and sensitivity analyses are conducted with Latin Hypercube Sampling to generate cohorts of virtual patients. Clinical endpoints include RECIST response evaluation, progression-free survival, and biomarker analysis, with comprehensive visualization through waterfall plots, Kaplan-Meier curves, and sensitivity analysis using Partial Rank Correlation Coefficients.

## Model Components

The model simulates four anatomical compartments (Central, Peripheral, Tumor, Lymph Node) with key immune cell populations including CD8+ T cells, CD4+ T cells, regulatory T cells, antigen-presenting cells, and macrophages. Therapeutic interventions include checkpoint inhibitors targeting PD-1, PD-L1, and CTLA-4 pathways, as well as GVAX vaccine therapy. Primary endpoints focus on tumor volume dynamics, immune activation states, and predictive biomarkers.

## File Structure

```
├── model/              # SimBiology model modules
├── parameters/         # Parameter definitions and distributions
├── postprocessing/     # PSA workflow and analysis functions
├── core/parameter_management/parameter_tools/  # Parameter processing utilities
├── tests/             # Test suite
├── visualization/     # Plotting functions
```

## Requirements

- MATLAB R2020b or later
- SimBiology Toolbox
- Statistics and Machine Learning Toolbox

## License

MIT License - see [LICENSE](LICENSE) file for details.

## Citation

This model builds upon published work in computational immunology and quantitative systems pharmacology. See `changelog.md` for publication history.
