# QSPIO PDAC

[![Python Tests](https://github.com/jeliason/qspio-pdac/actions/workflows/python-tests.yml/badge.svg)](https://github.com/jeliason/qspio-pdac/actions/workflows/python-tests.yml)
[![codecov](https://codecov.io/gh/jeliason/qspio-pdac/branch/main/graph/badge.svg)](https://codecov.io/gh/jeliason/qspio-pdac)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)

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
   % Single patient validation
   run scripts/single_patient_validation

   % Full population analysis (50 patients)
   run scripts/PSA_script_PDAC

   % Create comprehensive visualizations
   run scripts/PSA_visualize_results

   % Analyze individual patient trajectories
   run scripts/PSA_analyze_patients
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
- **GVAX**: Pancreatic cancer vaccine therapy (`core/modules/gvax_module.m`)
- **Checkpoint inhibitors**: PD-1/PD-L1 optimized for PDAC microenvironment
- **Combination protocols**: GVAX + checkpoint inhibitor combinations

### PDAC-Specific Components
- PDAC tumor microenvironment modeling
- Pancreatic cancer immune cell dynamics
- Chemokine-mediated immune cell recruitment (CCL5/CCR5 for Tregs)
- Enhanced fibroblast/PSC dynamics with activation, proliferation, and ECM remodeling
- T cell exhaustion dynamics with exhausted population turnover
- PDAC-specific pharmacokinetic/pharmacodynamic parameters
- Biomarker simulation for PDAC immunotherapy
- Patient stratification and response prediction

## PDAC Analysis Workflows

This repository contains complete PDAC-specific analysis pipelines:

### Parameter Sensitivity Analysis
```matlab
% Configure virtual patient population
edit parameters/PSA_param_in_PDAC.m

% Run population analysis
run scripts/PSA_script_PDAC  % Analyzes 50 virtual PDAC patients

% Visualize population results
run scripts/PSA_visualize_results  % Creates comprehensive plots

% Analyze individual trajectories
run scripts/PSA_analyze_patients  % Patient-level response analysis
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
│   ├── modules/        # SimBiology therapy modules (GVAX, checkpoint, fibroblast, etc.)
│   ├── visualization/  # Plotting and analysis functions
│   ├── model_compilation/ # Model building utilities (simbio_init, initial_conditions)
│   ├── postprocessing/ # Analysis workflows
│   └── utils/          # Helper functions
├── scripts/            # PDAC analysis and model scripts
│   ├── immune_oncology_model_PDAC.m  # Main model assembly
│   ├── PSA_*.m         # Population analysis scripts
│   ├── test_*.m        # Module testing
│   └── single_patient_validation.m
├── parameters/         # PDAC parameter files and distributions
├── scenarios/          # Scenario configs, priors, test statistics
├── workflows/          # Python SBI/inference workflows
├── metadata/           # Reusable utilities (simulation pooling, parameter management)
├── metadata-storage/   # Calibration targets (YAMLs + derived CSVs)
├── notes/              # Working notes, changelog, and planning documents
├── tests/              # Python test suite (pytest)
├── startup.m           # Environment setup
└── CLAUDE.md           # Development guide
```

## Requirements

- MATLAB R2020b or later
- SimBiology Toolbox
- Statistics and Machine Learning Toolbox
- Julia 1.10+ (for isolated system calibration with Turing.jl)

## License

MIT License - see [LICENSE](LICENSE) file for details.

## PDAC-Specific Features

- **Virtual Patient Population**: 50 PDAC patients with realistic parameter distributions
- **GVAX Modeling**: Comprehensive granulocyte-macrophage colony-stimulating factor vaccine simulation
- **Combination Therapy**: GVAX + checkpoint inhibitor protocols
- **Clinical Endpoints**: RECIST response, progression-free survival, overall survival
- **Biomarker Analysis**: Immune cell populations, cytokine profiles, tumor markers
- **Batch Processing**: Parallel simulation on SSH clusters for large-scale analysis

## Prior Distributions for SBI

The `scenarios/` directory contains prior distribution files for simulation-based inference:

| File | Description | Use Case |
|------|-------------|----------|
| `pdac_priors.csv` | Default priors with uniform σ=0.7 | Standard SBI workflows |
| `pdac_priors_wide.csv` | Wide priors with σ=1.5 | Initial exploration, identifiability testing |
| `pdac_priors_tuned.csv` | Parameter-specific σ values (0.5-1.2) | Production inference with biologically-informed uncertainty |

The tuned priors use narrower distributions (σ=0.5) for well-characterized parameters (e.g., cytokine degradation rates) and wider distributions (σ=1.0-1.2) for PDAC-specific parameters with higher uncertainty (e.g., T cell clonal diversity, tumor diameter at diagnosis).

## Calibration Targets

Calibration targets for SBI are defined in `metadata-storage/calibration_targets/`:
- **Tumor-level targets**: Cancer cell density, tumor volume at resection, doubling time
- **Immune cell targets**: CD8+, CD4+, Treg densities and ratios
- **Stromal targets**: PSC activation, collagen levels, VEGF concentration
- **Isolated system targets**: In vitro experiments for subsystem validation (PSC dynamics, cytokine production, EC50 values)

### Test Statistics Files

Pre-configured test statistics CSVs in `scenarios/test_statistics/`:

| File | Timeframe | Endpoints |
|------|-----------|-----------|
| `baseline_no_treatment.csv` | Day 7 | 30 TME snapshots (cell densities, cytokines, ratios) |
| `clinical_outcomes.csv` | 90 days | 15 clinical endpoints (RECIST response, PFS, tumor doubling time, biomarkers) |

The `clinical_outcomes.csv` provides calibration targets aligned with clinical trial endpoints:
- **RECIST metrics**: Best % change, time to progression
- **Survival**: Tumor doubling time, growth rate
- **Biomarkers**: CD8/Treg ratio, exhaustion fraction, stromal barrier score

### Isolated System Calibration (Turing.jl)

For calibrating model parameters from isolated in vitro experiments, we use Julia/Turing.jl for Bayesian inference with autodiff through ODE solutions:

```bash
# Run calibration with parallel chains
julia -t 4 --project=. scripts/calibrate_isolated_targets_turing.jl
```

This approach:
- Uses NUTS sampler with automatic differentiation through ODE solvers
- Handles stiff dynamics with adaptive solver selection
- Produces posterior distributions, trace plots, and fit diagnostics
- Runs in ~8 seconds for 4 parameters across 3 ODE submodels

## HPC Batch Processing

The framework supports high-performance computing (HPC) cluster integration for large-scale simulations via SSH.

### SSH Configuration Setup

Configure SSH access using `~/.ssh/config` for simplified connections:

```bash
# Edit ~/.ssh/config
Host hpc
    HostName login.rockfish.jhu.edu
    User your_username
    IdentityFile ~/.ssh/id_rsa
    ServerAliveInterval 60
    ServerAliveCountMax 10
```

### HPC Python Environment Setup

The HPC cluster requires a Python virtual environment with numpy, pandas, pyarrow, and scipy for Parquet I/O and test statistics derivation. The environment is automatically created on first use, or can be set up manually:

```bash
# SSH to HPC
ssh hpc

# Run setup script (one-time)
bash metadata/hpc-setup/setup_hpc_venv.sh
```

For detailed setup instructions, troubleshooting, and architecture details, see [`metadata/hpc-setup/README.md`](metadata/hpc-setup/README.md).

### Batch Credentials Configuration

1. Copy the template (if not already present):
   ```bash
   cp batch_credentials.yaml.template batch_credentials.yaml
   ```

2. Edit `batch_credentials.yaml`:
   ```yaml
   ssh:
     host: 'hpc'  # SSH config alias from ~/.ssh/config
     user: ''     # Leave empty when using SSH config
     key: ''      # Leave empty if specified in SSH config
     remote_project_path: '/path/to/remote/project'

   cluster:
     account: 'your_account'
     matlab_module: 'matlab/R2024a'
   ```

### Running Batch Simulations

Python workflows in `workflows/` support HPC batch processing:

```python
# Example: SBI workflow with HPC
from metadata.qsp_simulator import QPSSimulator

simulator = QPSSimulator(
    model_script='immune_oncology_model_PDAC',
    use_hpc=True  # Enable HPC batch processing
)
```

**Note**: `batch_credentials.yaml` is excluded from version control for security.

## Citation

This model builds upon published work in computational immunology and quantitative systems pharmacology, with PDAC-specific implementations and parameters. See `changelog.md` for publication history and PDAC-specific model development.
