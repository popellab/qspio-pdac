# QSPIO-PDAC Standard Scenarios

This directory contains standardized scenario definitions for test statistic validation and model simulation.

## Purpose

Scenarios provide canonical descriptions of:
- **Treatment regimens**: Drug combinations, doses, and schedules
- **Patient parameters**: Weight, body surface area
- **Clinical context**: Cancer type, indication, treatment line

By defining scenarios in a central location, all test statistics for a given model+scenario combination can:
1. Share a consistent context description
2. Generate the same `context_hash` for grouping
3. Reference structured dosing parameters programmatically

## Usage

### In Test Statistic Workflows

Test statistic CSV files can reference scenarios by their `scenario_id`. The batch creator will load the full `scenario_context` from the corresponding YAML file.

Example CSV row:
```csv
test_statistic_id,scenario_id,required_species,derived_species_description
tumor_volume_envelope,gvax_entinostat_combo,V_T.TumorVolume,"Tumor volume in cm³..."
```

### In Model Simulations

Scenario YAML files can be loaded programmatically to configure SimBiology simulations:

```matlab
% Load scenario
scenario = yaml.loadFile('scenarios/gvax_entinostat_combo.yaml');

% Configure model
model = schedule_dosing(model, ...
    scenario.drugs, ...
    scenario.dosing_parameters, ...
    scenario.patient_parameters);
```

## Scenario Schema

Each scenario YAML file contains:

```yaml
scenario_id: "unique_identifier"
scenario_context: |
  Human-readable description for LLM prompts
drugs: ["drug1", "drug2"]
dosing_parameters:
  drug1_dose: VALUE
  drug1_schedule: [start, interval, repeat]
patient_parameters:
  patient_weight: 70
  patient_bsa: 1.9
time_window: [0, 365]
indication: "CANCER_TYPE"
notes: |
  Additional context and references
```

## Available Scenarios

- `baseline_no_treatment.yaml`: No treatment baseline for PDAC (natural disease progression)
- `gvax_monotherapy.yaml`: GVAX vaccination monotherapy for PDAC
- `gvax_entinostat_combo.yaml`: GVAX + entinostat combination for PDAC
- `nivolumab_monotherapy.yaml`: Nivolumab monotherapy for NSCLC

## Adding New Scenarios

1. Create a new YAML file following the schema above
2. Use a descriptive `scenario_id` (lowercase, underscores)
3. Ensure `scenario_context` is a clear, concise description suitable for LLM prompts
4. Document structured parameters for programmatic use
5. Update this README with the new scenario
