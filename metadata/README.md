# Metadata Scripts

This directory contains scripts for the QSP model metadata workflow.

## Quick Start: Extraction Workflow

**Goal**: Generate extraction CSV for LLM parameter extraction after model changes.

**Command**:
```bash
python metadata/generate_extraction_csv.py . core/base/immune_oncology_model_core.m -o output/
```

 

**What it does**:
1. Exports model definitions from SimBiology
2. Generates CSV with full model context (reactions, species, descriptions)
3. Each parameter has a content hash for version tracking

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

**`generate_extraction_csv.py`** ⭐ **MAIN INTERFACE**
- **Purpose**: Generate extraction CSV for LLM workflows
- **Usage**: `python metadata/generate_extraction_csv.py <repo> <model> -o <output>`
- **When to use**: After making model changes, to prepare for parameter extraction
- **Dependencies**: Uses `export_model_definitions.py` and `hash_utils.py`

**`export_model_definitions.py`**
- **Purpose**: Export model definitions from SimBiology to YAML
- **Usage**: Called by `generate_extraction_csv.py` (can also use directly)
- **What it exports**: Parameters with units, descriptions, model_context, derived_from
- **Dependencies**: Requires `hash_utils.py`, `export_model_definitions.m`, `parameterReactionTableExtended.m`

**`hash_utils.py`**
- **Purpose**: Content-based hashing for parameter definitions
- **Functions**: `compute_definition_hash()`, `generate_filename()`, etc.
- **Used by**: `export_model_definitions.py`

**`export_model_definitions.m`** (MATLAB)
- **Purpose**: MATLAB function to export SimBiology model data
- **Called by**: `export_model_definitions.py` via MATLAB subprocess
- **Exports**: CSV files with parameters, species, and model context

**`parameterReactionTableExtended.m`** (MATLAB)
- **Purpose**: Extract parameter-reaction relationships from SimBiology
- **Called by**: `export_model_definitions.m`
- **Returns**: Table with reactions, rules, parameters, and species

## Scripts Reference

### Main Workflow Script

**`generate_extraction_csv.py`** ⭐
- **Purpose**: Main interface for generating extraction CSV for LLM parameter extraction workflows
- **Usage**: `python metadata/generate_extraction_csv.py --help` for examples
- **Key Features**:
  - Filter by parameter status (new/changed/missing/all)
  - Interactive parameter selection UI
  - Integration with qsp-metadata-storage
  - Support for alternate parameter files (e.g., with extended descriptions)
  - Automatic content-based hash generation

### Supporting Python Scripts

**`export_model_definitions.py`**
- **Purpose**: Export parameter definitions from SimBiology models
- **Called by**: `generate_extraction_csv.py`
- **Returns**: Dictionary of parameter definitions with context and hashes

**`storage_query.py`**
- **Purpose**: Query qsp-metadata-storage to determine parameter extraction status
- **Called by**: `generate_extraction_csv.py`
- **Returns**: Categorized parameters (new/changed/missing/current)

**`interactive_select.py`**
- **Purpose**: Interactive command-line UI for parameter selection
- **Called by**: `generate_extraction_csv.py` (when --select flag is used)
- **Returns**: User-selected subset of candidate parameters

**`hash_utils.py`**
- **Purpose**: Content-based hashing and filename generation
- **Called by**: `export_model_definitions.py`
- **Returns**: Deterministic hashes for parameter context

### Supporting MATLAB Scripts

## Dependencies

### Python packages:
- `pandas` - CSV/DataFrame handling
- `pyyaml` - YAML file I/O
- `pathlib` - Path manipulation
<<<<<<< HEAD
- `numpy` - Numerical operations (aggregation scripts)
- `scipy` - Statistical functions (aggregation scripts)
=======
>>>>>>> 228e0de1385290cdcc3a70184d782e22abffe2de

### External:
- MATLAB - Required for model export
- SimBiology - Required for model definitions

## Workflow Diagram

```
┌──────────────────────────────────────────────────────────┐
│  EXTRACTION WORKFLOW (Model → Extraction CSV)           │
└──────────────────────────────────────────────────────────┘

Model Changes
     │
     ▼
[generate_extraction_csv.py] ⭐ MAIN INTERFACE
     │
     ├──▶ [export_model_definitions.py]
     │         │
     │         ├──▶ [export_model_definitions.m] (MATLAB)
     │         │         └──▶ [parameterReactionTableExtended.m]
     │         │
     │         └──▶ [hash_utils.py]
     │
     ├──▶ [storage_query.py]
     │         └──▶ qsp-metadata-storage/parameter_estimates/
     │
     ├──▶ [interactive_select.py] (optional, with --select)
     │
     ▼
<cancer_type>_extraction_input_<hash>.csv
     │
     ▼
(ready for LLM extraction workflow in qsp-llm-workflows)
<<<<<<< HEAD
     │
     ▼
LLM Batch Processing (in qsp-llm-workflows)
     │
     ▼
qsp-metadata-storage/quick-estimates/*.yaml
qsp-metadata-storage/test_statistics/*.yaml
     │
     ▼
┌──────────────────────────────────────────────────────────┐
│  AGGREGATION WORKFLOW (YAML → Pooled CSV)               │
└──────────────────────────────────────────────────────────┘
     │
     ├──▶ [aggregate_quick_estimates.py]
     │         └──▶ parameters/<cancer>_quick_estimates_<hash>.csv
     │
     └──▶ [aggregate_test_statistics.py]
           └──▶ ../qsp-metadata-storage/scratch/<cancer>_<scenario>_test_statistics_<hash>.csv
=======
>>>>>>> 228e0de1385290cdcc3a70184d782e22abffe2de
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
