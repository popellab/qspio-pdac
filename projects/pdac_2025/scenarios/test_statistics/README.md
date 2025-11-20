# Test Statistics for PDAC Scenarios

Scenario-specific test statistics CSV files for QSPIO-PDAC model validation and SBI workflows.

## Files

| CSV | Scenario | Observables |
|-----|----------|-------------|
| `baseline_no_treatment.csv` | `baseline_no_treatment.yaml` | 9 (tumor dynamics, baseline immunity) |
| `gvax_standard_regimen.csv` | `gvax_standard_regimen.yaml` | 15 (baseline + immune infiltration, systemic immunity, functional markers) |
| `gvax_anti_pd1_combo.csv` | `gvax_anti_pd1_combo.yaml` | 22 (GVAX metrics + enhanced responses, PD-1 occupancy, proliferation, cytotoxicity, exhaustion, M1/M2 ratio) |

## CSV Schema

- `test_statistic_id`: Unique identifier
- `mean`, `variance`: Population statistics from literature
- `units`: Measurement units
- `n_sources`: Number of supporting literature sources
- `raw_means`, `raw_variances`: Individual source data
- `required_species`: SimBiology species needed (e.g., `V_T.C1`, `V_T.CD8`)
- `model_output_code`: MATLAB function to compute statistic from simulation

## Usage

```python
from qsp_hpc import QSPSimulator

sim = QSPSimulator(
    test_stats_csv='projects/pdac_2025/scenarios/test_statistics/gvax_standard_regimen.csv',
    scenario='gvax_standard_regimen',
    ...
)
```

## Version Control

These CSVs are under version control. When modifying:
1. Update CSV with new values
2. Document changes in commit message
3. Bump `MODEL_VERSION` in workflows if observables change
