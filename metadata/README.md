# Metadata Scripts

This directory contains scripts for the QSP model metadata workflow.

## Quick Start: Extraction Workflow

**Goal**: Export model definitions for LLM parameter extraction after model changes.

**Command** (run from qspio-pdac directory):
```bash
# Export model definitions using qsp-llm-workflows script
python ../qsp-llm-workflows/scripts/export_model_definitions.py \
  --matlab-model projects/pdac_2025/immune_oncology_model_PDAC.m \
  --output model_definitions.json
```

**What it does**:
1. Exports parameter definitions from SimBiology model
2. Includes units, descriptions, and model context (reactions, rules, related parameters)
3. Saves as JSON for use with qsp-llm-workflows enrichment scripts

**Next step**: Use with qsp-llm-workflows enrichment:
```bash
cd ../qsp-llm-workflows
python scripts/prepare/enrich_parameter_csv.py \
  simple_input.csv \
  ../qspio-pdac/model_definitions.json \
  PDAC
```

**Note**: The export script now lives in qsp-llm-workflows for reusability across QSP projects.

## Scripts Overview

### Aggregation Workflow

After LLM extraction completes and results are unpacked to qsp-metadata-storage, aggregation scripts pool estimates from multiple sources:

**`aggregate_quick_estimates.py`**
- **Purpose**: Pool quick parameter estimates from multiple LLM derivations
- **Usage**: `python metadata/aggregate_quick_estimates.py extraction_input.csv quick_estimates_dir output_dir`
- **What it does**:
  - Finds all quick estimate YAML files matching parameter name and definition hash
  - Uses lognormal statistics for positive-only parameters (geometric mean)
  - Computes pooled estimates with 95% confidence intervals
  - Outputs CSV ready for parameter initialization

**Example**:
```bash
python metadata/aggregate_quick_estimates.py \
  ../qsp-llm-workflows/batch_jobs/input_data/pdac_extraction_input_8bafb50f.csv \
  ../qsp-metadata-storage/quick-estimates \
  parameters/
```

**`aggregate_test_statistics.py`**
- **Purpose**: Pool test statistic distributions from multiple literature sources
- **Usage**: `python metadata/aggregate_test_statistics.py test_statistic_input.csv test_statistics_dir output_dir`
- **What it does**:
  - Finds all test statistic YAML files matching test_statistic_id and context hash
  - Uses inverse-variance weighting to pool expected distributions
  - Computes pooled mean, variance, 95% CI, and union of all CIs
  - Outputs CSV with format: `{cancer_type}_{scenario_id}_test_statistics_{hash}.csv`
  - Default output directory: `../qsp-metadata-storage/scratch/`

**Example**:
```bash
python metadata/aggregate_test_statistics.py \
  ../qsp-llm-workflows/batch_jobs/input_data/test_statistic_input_gvax_entinostat_abc123.csv \
  ../qsp-metadata-storage/test_statistics \
  ../qsp-metadata-storage/scratch/
```

### Core Extraction Workflow

**Model definition export** now lives in **qsp-llm-workflows** for reusability across QSP projects.

See qsp-llm-workflows documentation for details:
- `scripts/export_model_definitions.py` - Main export script
- `scripts/lib/model_definition_exporter.py` - Export class
- `scripts/matlab/export_model_definitions.m` - MATLAB export function
- `scripts/matlab/parameterReactionTableExtended.m` - MATLAB helper

## Scripts Reference

### Aggregation Scripts (qspio-pdac)

**`aggregate_quick_estimates.py`**
- **Purpose**: Pool quick parameter estimates from multiple LLM derivations
- **Usage**: `python metadata/aggregate_quick_estimates.py extraction_input.csv quick_estimates_dir output_dir`
- **Returns**: CSV with pooled estimates and 95% confidence intervals

**`aggregate_test_statistics.py`**
- **Purpose**: Pool test statistic distributions from multiple literature sources
- **Usage**: `python metadata/aggregate_test_statistics.py test_statistic_input.csv test_statistics_dir output_dir`
- **Returns**: CSV with pooled distributions and inverse-variance weighting

### Export Scripts (qsp-llm-workflows)

**Model definition export scripts are now in qsp-llm-workflows** for reusability.

**`export_model_definitions.py`** ⭐
- **Purpose**: Export model definitions to JSON for parameter extraction workflows
- **Usage**: `python ../qsp-llm-workflows/scripts/export_model_definitions.py --matlab-model <model.m> --output <output.json>`
- **Key Features**:
  - Extracts parameters with units, descriptions, and model context
  - Automatic content-based hash generation
  - Output ready for CSV enrichment scripts

### Supporting Scripts

**`hash_utils.py`** (in qsp-llm-workflows)
- **Purpose**: Content-based hashing and filename generation
- **Called by**: Model definition exporter
- **Returns**: Deterministic hashes for parameter context

## Dependencies

### Python packages:
- `pandas` - CSV/DataFrame handling
- `pyyaml` - YAML file I/O
- `pathlib` - Path manipulation
- `numpy` - Numerical operations (aggregation scripts)
- `scipy` - Statistical functions (aggregation scripts)

### External:
- MATLAB - Required for model export
- SimBiology - Required for model definitions

## Workflow Diagram

```
┌──────────────────────────────────────────────────────────┐
│  EXPORT WORKFLOW (Model → JSON Definitions)             │
│  (Scripts in qsp-llm-workflows)                         │
└──────────────────────────────────────────────────────────┘

Model Changes in qspio-pdac
     │
     ▼
[export_model_definitions.py] ⭐ (in qsp-llm-workflows)
     │
     └──▶ [ModelDefinitionExporter]
               │
               ├──▶ [export_model_definitions.m] (MATLAB)
               │         └──▶ [parameterReactionTableExtended.m]
               │
               └──▶ [hash_utils.py]
     │
     ▼
model_definitions.json (in qspio-pdac)
     │
     ▼
(ready for qsp-llm-workflows enrichment)

┌──────────────────────────────────────────────────────────┐
│  ENRICHMENT WORKFLOW (in qsp-llm-workflows)             │
└──────────────────────────────────────────────────────────┘

model_definitions.json + simple_input.csv
     │
     ▼
[enrich_parameter_csv.py]
     │
     ▼
<cancer_type>_extraction_input_<hash>.csv
     │
     ▼
[run_extraction_workflow.py]

┌──────────────────────────────────────────────────────────┐
│  AGGREGATION WORKFLOW (in qspio-pdac)                   │
└──────────────────────────────────────────────────────────┘

Quick Estimates from qsp-metadata-storage
     │
     ▼
[aggregate_quick_estimates.py]
     │
     ▼
Pooled parameter estimates CSV

Test Statistics from qsp-metadata-storage
     │
     ▼
[aggregate_test_statistics.py]
     │
     ▼
Pooled test statistics CSV
```

## File Locations

**Inputs**:
- Model script: `core/base/immune_oncology_model_core.m`
- Parameter file: `core/base/parameters_core.m` (fallback for descriptions)

**Outputs**:
- YAML definitions: `<output>/definitions/parameter_definitions/*.yaml`
- Extraction CSV: `<output>/extraction_input.csv`

**Temporary**:
- MATLAB exports: `/tmp/model_export_*/` (auto-cleaned)

## Common Issues

**Q: MATLAB not found**
A: Ensure MATLAB is in your PATH: `which matlab`

**Q: Model export fails**
A: Check that model script exists and contains a `model` variable

**Q: Missing descriptions**
A: Check that `parameters_core.m` exists and has `params.*.Notes` fields

**Q: Empty model_context**
A: Ensure parameters are actually used in model reactions/rules
