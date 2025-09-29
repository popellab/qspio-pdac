# Metadata Scripts

This directory contains scripts for the QSP model metadata workflow.

## Quick Start: Extraction Workflow

**Goal**: Generate extraction CSV for LLM parameter extraction after model changes.

**Command**:
```bash
python metadata/generate_extraction_csv.py . core/base/immune_oncology_model_core.m -o output/
```

**Output**:
- `output/definitions/parameter_definitions/*.yaml` - Parameter definitions (temporary)
- `output/extraction_input.csv` - Input CSV for LLM extraction workflow

**What it does**:
1. Exports model definitions from SimBiology
2. Generates CSV with full model context (reactions, species, descriptions)
3. Each parameter has a content hash for version tracking

## Scripts Overview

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

### Storage ↔ Model Workflows

**`model_commit.py`**
- **Purpose**: Full workflow coordinator (Model → Storage)
- **Usage**: `python metadata/model_commit.py <repo> <model> -m "message"`
- **What it does**:
  1. Commits project changes
  2. Exports definitions to metadata storage
  3. Generates extraction CSV for new parameters
- **Dependencies**: `export_model_definitions.py`, `parameter_impact_analysis.py`
- **Needed for**: Committing model changes to shared metadata storage

**`parameter_impact_analysis.py`**
- **Purpose**: Analyze parameter changes between model versions
- **Used by**: `model_commit.py`
- **Classification**: Semantic (new extraction needed) vs syntactic (reuse existing)
- **Needed for**: Determining which parameters need re-extraction

**`generate_parameters_from_metadata.py`**
- **Purpose**: Generate MATLAB parameter files from metadata (Storage → Model)
- **Usage**: `python metadata/generate_parameters_from_metadata.py --project <proj> --cancer <type>`
- **What it does**: Reads stored parameter estimates and generates MATLAB `.m` files
- **Needed for**: Using calibrated parameters from storage in model runs

**`update_parameters.py`**
- **Purpose**: Sync model with parameter storage (Model ↔ Storage)
- **Usage**: `python metadata/update_parameters.py --project <repo> --model <script> --storage <repo>`
- **What it does**: Identifies parameters needing extraction based on context changes
- **Needed for**: Keeping storage up-to-date with model changes

### Utilities

**`rename_parameter.py`**
- **Purpose**: Coordinated parameter renaming across model and metadata
- **Usage**: `python metadata/rename_parameter.py --old <name> --new <name>`
- **What it does**: Renames in model code, YAML files, and CSVs while preserving hashes
- **Needed for**: Large-scale refactoring (preserves calibration data)

## Which Scripts Do You Need?

### If you only want extraction CSV generation:
✅ **KEEP**:
- `generate_extraction_csv.py` ⭐ **Use this**
- `export_model_definitions.py`
- `hash_utils.py`
- `export_model_definitions.m`
- `parameterReactionTableExtended.m`

❌ **CAN REMOVE** (if not using storage workflows):
- `model_commit.py`
- `parameter_impact_analysis.py`
- `generate_parameters_from_metadata.py`
- `update_parameters.py`
- `rename_parameter.py`

### If you're using the full metadata storage system:
✅ **KEEP ALL SCRIPTS**

## Dependencies

### Python packages:
- `pandas` - CSV/DataFrame handling
- `pyyaml` - YAML file I/O
- `pathlib` - Path manipulation

### External:
- MATLAB - Required for model export
- SimBiology - Required for model definitions

## Workflow Diagram

```
┌─────────────────────────────────────────────────────┐
│  EXTRACTION WORKFLOW (Model → Extraction CSV)      │
└─────────────────────────────────────────────────────┘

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
     ▼
extraction_input.csv (ready for LLM workflows)


┌─────────────────────────────────────────────────────┐
│  STORAGE WORKFLOW (Model ↔ Storage)                │
└─────────────────────────────────────────────────────┘

Model Changes
     │
     ▼
[model_commit.py]
     │
     ├──▶ [export_model_definitions.py]
     ├──▶ [parameter_impact_analysis.py]
     │
     ▼
Metadata Storage (qsp-metadata-storage)
     │
     ▼
[generate_parameters_from_metadata.py] (Storage → Model)
     │
     ▼
MATLAB parameter files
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