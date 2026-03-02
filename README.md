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
- Chemokine-mediated immune cell recruitment (CCL5/CCR5 for Tregs, CXCL12 for T cell exclusion, CXCL9/10 for CXCR3-dependent CD8/NK recruitment, CCL2 for APC recruitment)
- CAF subtype heterogeneity: iCAF (inflammatory), myCAF (myofibroblastic), apCAF (antigen-presenting) with interconversion, subtype-specific secretion, and tolerogenic Treg induction
- ECM-dependent APC migration and recruitment (desmoplastic stroma impedes DC trafficking)
- cDC1/cDC2 dendritic cell subtypes: cDC1 (BATF3+) cross-presents to CD8 T cells, cDC2 (IRF4+) primes CD4 Th/Treg via MHC-II; cDC1 scarcity creates a cross-presentation bottleneck in PDAC
- NK cell innate killing: antigen-independent tumor killing suppressed by IL-10/TGFb/MDSCs, NK-derived IFNg drives M1 macrophage polarization, XCL1 secretion recruits cDC1 (positive feedback loop)
- Hypoxia-HIF-VEGF positive feedback: pO2/HIF algebraic rules drive VEGF amplification, constitutive PD-L1 upregulation, and M2 macrophage polarization
- Metabolic competition: tumor glucose consumption (Warburg effect) impairs T cell killing and IFNg production; glucose-dependent lactate production creates negative feedback (more glucose → more lactate → M2 macrophage polarization)
- CXCL9/10 chemotaxis: IFNg-driven CXCR3 ligand production creates trafficking-level positive feedback (T cells → IFNg → CXCL9/10 → more T cell/NK recruitment); CXCL9 vs CXCL12 balance determines immune-hot vs immune-cold phenotype
- CCL2-driven APC recruitment: M1 macrophage CCL2 secretion recruits cDC1/cDC2 via CCR2, making DC dynamics inflammation-dependent rather than purely homeostatic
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
├── scenarios/          # Scenario configs, priors, calibration targets, test statistics
├── workflows/          # Python SBI/inference, sensitivity, and diagnostic workflows
├── metadata/           # Reusable utilities (simulation pooling, parameter management)
├── metadata-storage/   # Calibration targets (YAMLs + derived CSVs)
├── notes/              # Working notes, changelog, and planning documents
├── presentations/      # Marp markdown slides for lab meetings
├── tests/              # Python test suite (pytest)
├── startup.m           # Environment setup
└── CLAUDE.md           # Development guide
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
- **Qualitative Bounds**: 30 literature-backed structural bounds on TME observables (cell composition, hypoxia, metabolism, treatment response) with verbatim evidence snippets and DOI/PMID provenance validation — reusable snapshot checker for 20 endpoint-evaluable bounds, 124 behavioral tests verify model satisfies these bounds
- **Calibration Targets**: 60 extracted calibration target YAMLs across 3 scenarios (40 baseline TME, 18 GVAX+nivo treatment response, 1 clinical progression, 1 GVAX+nivo+SBRT) with full provenance — each validated against the `CalibrationTarget` pydantic schema from `qsp-llm-workflows`
- **PRCC Sensitivity Analysis**: Permutation-based PRCC ranking of 194 parameters across 35 observables, identifying 111 FDR-significant parameters in 3 tiers for SBI parameter selection

## Prior Distributions for SBI

The `scenarios/` directory contains prior distribution files for simulation-based inference:

| File | Description | Use Case |
|------|-------------|----------|
| `pdac_priors.csv` | Parameter-specific σ values (0.5-1.2) | Production inference with biologically-informed uncertainty |

The priors use narrower distributions (σ=0.5) for well-characterized parameters (e.g., cytokine degradation rates) and wider distributions (σ=1.0-1.2) for PDAC-specific parameters with higher uncertainty (e.g., T cell clonal diversity, tumor diameter at diagnosis).

## Calibration Targets

Calibration targets are extracted from literature via [`qsp-llm-workflows`](https://github.com/popellab/qsp-llm-workflows) with full provenance (DOI, value snippets, experimental context).

The target input CSV is at `scenarios/calibration_targets/pdac_calibration_targets.csv` (53 targets):

| Category | Count | Examples |
|----------|-------|---------|
| Baseline TME (diagnosis) | 42 | Cell densities, cytokines, ratios, ECM, metabolism, NK, chemokines, DC subtypes |
| Treatment-response | 7 | CD8 fold change, M1/M2 shift, exhaustion reduction under GVAX+nivo (Zheng 2022, Blair 2023) |
| Clinical outcomes / negative controls | 4 | Anti-PD-1 mono ORR (0%), GVAX+ipi OS, pathologic response rates |

See `notes/calibration_strategy.md` for the full calibration workflow.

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
