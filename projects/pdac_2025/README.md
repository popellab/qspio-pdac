# PDAC 2025 Project

Quantitative systems pharmacology model for pancreatic ductal adenocarcinoma (PDAC) immunotherapy.

## Main Scripts

- **`PSA_script_PDAC.m`** - Main PSA analysis with SSH cluster batch processing
- **`PSA_visualize_results.m`** - Create comprehensive visualizations from PSA results
- **`PSA_analyze_patients.m`** - Individual patient trajectory analysis and response patterns
- **`single_patient_validation.m`** - Single simulation with median parameters for validation

## Model Configuration

- **`immune_oncology_model_PDAC.m`** - Base PDAC model setup
- **`parameters/`** - Parameter files directory
  - `parameters_PDAC.m` - Model parameters
  - `PSA_param_in_PDAC*.m` - Parameter distributions for virtual patients

## Usage

```matlab
% Run full PSA with 50 patients
PSA_script_PDAC

% Create visualizations from PSA results
PSA_visualize_results

% Analyze individual patient trajectories
PSA_analyze_patients

% Single patient validation with comprehensive plots
single_patient_validation
```

## Output

Results saved to `PSA_results_ssh_simple.mat` with comprehensive analysis plots and clinical endpoints.