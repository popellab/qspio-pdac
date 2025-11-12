# Model Data Export for LLM Workflows

## Overview

This directory contains tools for exporting model data to qsp-llm-workflows for parameter extraction and test statistic generation.

**For complete instructions**, see [EXPORT_FOR_LLM_WORKFLOWS.md](EXPORT_FOR_LLM_WORKFLOWS.md)

## Files

- `model_context.txt.template` - Template for model context file (tracked in git)
- `model_context.txt` - Project-specific model context (gitignored, generated locally)

## Setup

### First Time Setup

1. **Create your model context file from template:**
   ```bash
   cp metadata/model/model_context.txt.template metadata/model/model_context.txt
   ```

2. **Add your model description:**
   Edit the first section with a brief description of your model including:
   - Compartments
   - Cell populations
   - Cytokines
   - Checkpoint mechanisms
   - Interventions

   Example:
   ```
   QSPIO_PDAC quantitative systems pharmacology model. Compartments: central (V_C), peripheral (V_P), tumor (V_T), tumor-draining lymph node (V_LN). Cell populations: cancer cells (C), CD8+ T effector (T_eff), ...
   ```

3. **Generate species listing from your model:**
   ```matlab
   % From MATLAB command line
   export_species_to_model_context('projects/pdac_2025/immune_oncology_model_PDAC', 'metadata/model/model_context.txt')
   ```

   This will append a complete species listing organized by compartment.

## Usage

The `model_context.txt` file is used by:

- `qsp-llm-workflows/scripts/prepare/enrich_test_statistic_csv.py` - Includes model context in test statistic batch requests
- LLM parameter extraction workflows - Provides context for extracting parameters from literature

## Updating

To update the species listing after model changes:

```matlab
export_species_to_model_context('projects/pdac_2025/immune_oncology_model_PDAC', 'metadata/model/model_context.txt')
```

This will replace the `## Model Species` section while preserving your model description.
