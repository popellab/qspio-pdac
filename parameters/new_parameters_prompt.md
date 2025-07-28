# Parameter Mining → YAML Artifacts (Generalized)

## Role & Goal

You are an expert biomedical knowledge miner and quantitative modeler.

Your task is to identify—or, failing that, derive—robust numerical values for the following model parameters:

### PARAMETERS_TO_ESTIMATE:
- **PARAM_A_NAME** — PARAM_A_DEFINITION (units: PARAM_A_UNITS)
- **PARAM_B_NAME** — PARAM_B_DEFINITION (units: PARAM_B_UNITS)

*(Add more as needed.)*

## Model Context

Use the following model/ODE context to understand each parameter's mathematical role and units, and to help map experimental readouts to model terms:

```
MODEL_CONTEXT_BLOCK
```

If a parameter multiplies or divides other state variables, reflect that precisely in the YAML `mathematical_role` field.

---

## What to Deliver (Artifacts)

### A) Source-level YAMLs (one per relevant paper/dataset)

For every paper with quantitative or quasi-quantitative information (direct or indirect), emit a YAML block following this exact schema (fill in all fields; use `null` where truly not applicable):

```yaml
parameter_name: "PARAMETER_NAME"
parameter_units: "UNITS"
parameter_definition: "ONE_SENTENCE_DEFINITION"

mathematical_role: "WHAT_THIS_PARAMETER_DOES_IN_THE_MODEL"

study_overview: "PLAIN_LANGUAGE_SUMMARY_OF_WHAT_WAS_MEASURED_AND_WHY_IT_RELEVANT"

measurement_method: "ASSAY/READOUT_USED_AND_WHAT_IT_REPORTS (e.g., ELISA for PINP, PRO-C3; hydroxyproline; [14C]-proline; Sircol)"

disease_context: "HUMAN/MOUSE/IN_VITRO/EX_VIVO + TISSUE/CANCER/HEALTHY_STATUS"

results:
  value: NUMERIC_OR_NULL            # Converted to the target UNITS, if possible
  value_units: "UNITS"
  uncertainty: [LOW, HIGH]          # Range or ±; put null if not reported
  uncertainty_type: "95% CI | SD | SEM | plausible_range | null"
  distribution: "Any distributional assumption/fitting; else 'N/A'"
  sample_description: "N, replicates, timepoints, conditions, etc."
  notes_on_extraction: |
    - Quote the specific text/figure/table used ("…" + location).
    - Show every conversion step explicitly (volumes, cell counts, time windows, MW, stoichiometries).
    - If the analyte is a biomarker (e.g., PINP, PRO-C3), use its **own** molecular weight and **stoichiometry** to the fibril, not the fibril MW, and state assumptions.
    - Include a **brief MATLAB snippet** that reproduces the numeric conversion/derivation, e.g.:

    ```matlab
    % Example skeleton (replace):
    conc_ng_per_ml = ...;
    vol_ml = ...;
    cells = ...;
    duration_days = ...;
    MW_analyte = ...;   % e.g., 115e3 for intact PINP, 42e3 for PRO-C3
    mass_ng = conc_ng_per_ml * vol_ml;
    mass_ng_per_day = mass_ng / duration_days;
    g_per_cell_per_day = (mass_ng_per_day*1e-9) / cells;
    mol_per_cell_per_day = g_per_cell_per_day / MW_analyte;
    nmol_per_cell_per_day = mol_per_cell_per_day * 1e9
    ```

data_reliability: "HIGH | MEDIUM | LOW"
extraction_confidence: "HIGH | MEDIUM | LOW"
key_limitations: ["LIMITATION_1", "LIMITATION_2", "…"]

sources:
  PRIMARY_KEY:
    file: "FILENAME_OR_NA"
    citation: "FULL_CITATION"
    doi: "DOI_OR_PMID_OR_NA"
    figure_or_table: "SPECIFIC_LOCATION (e.g., Fig. 1A; Table 2; p. 123 lines 15–20)"
  SECONDARY_KEY:
    file: "FILENAME_OR_NA"
    description: "WHY_INCLUDED (e.g., assay datasheet, biomarker stoichiometry)"
    doi: "DOI_OR_NA"

extracted_by: "YOUR_NAME"
extraction_date: "YYYY-MM-DD"
comments: "SHORT_NOTES (e.g., lower bound because medium-only; retention not captured; etc.)"
```

### B) Synthesis YAML (one per parameter)

After all sources, emit a single synthesis YAML per parameter that consolidates evidence into a recommended point estimate and range for modeling:

```yaml
parameter_name: "PARAMETER_NAME"
parameter_units: "UNITS"
parameter_definition: "ONE_SENTENCE_DEFINITION"

mathematical_role: "EXACT_ROLE_IN_MODEL (e.g., k * STATE * SATURATION * HILL_TERM)"

study_overview: "How sources were combined; rationale for emphasizing some over others (e.g., in vivo constraints vs medium biomarkers)."

measurement_method: "Brief enumeration of the kinds of assays feeding into the synthesis."

disease_context: "The disease/tissue/culture context this parameter is intended to represent in the model."

results:
  value: RECOMMENDED_POINT_ESTIMATE
  value_units: "UNITS"
  uncertainty: [LOW, HIGH]   # Model-usable range (e.g., 5th–95th percentile)
  uncertainty_type: "plausible_range | meta-analytic_CI | etc."
  distribution: "If you assume a distribution (e.g., lognormal) for sampling."
  sample_description: "How many sources; types (human in vitro; mouse in vivo; etc.)"
  notes_on_extraction: |
    - Summarize key conversions and why certain sources are treated as lower bounds (e.g., medium-only biomarkers).
    - If using macroscopic constraints (e.g., hydroxyproline per mg per week), show the back-calculation to per-cell per-day with assumptions (cell densities, MW, turnover).
    - Include **MATLAB** snippets for (i) one representative lab conversion and (ii) any tumor-scale back-calculation (optional retention/degradation factor).

    ```matlab
    % Example: tumor-scale anchor
    inc_ug_per_mg_week = ...; days = 7; CAF_per_mg = ...; MW = ...;
    ug_per_mg_day = inc_ug_per_mg_week / days;
    ug_per_cell_day = ug_per_mg_day / CAF_per_mg;
    g_per_cell_day = ug_per_cell_day * 1e-6;
    mol_per_cell_day = g_per_cell_day / MW;
    nmol_per_cell_day = mol_per_cell_day * 1e9
    ```

data_reliability: "OVERALL_EVIDENCE_GRADE"
extraction_confidence: "YOUR_CONFIDENCE_IN_SYNTHESIS"
key_limitations: ["EVIDENCE_GAPS", "ASSUMPTIONS_THAT_DOMINATE"]

sources:
  INCLUDED_SOURCE_KEYS:
    - PRIMARY_KEY_1
    - PRIMARY_KEY_2
    - …
  excluded_sources_and_reasons:
    - "SOURCE_KEY: reason (e.g., review-only; no quantitative rate)."

extracted_by: "YOUR_NAME"
extraction_date: "YYYY-MM-DD"
comments: "How to use this parameter in the model; when to shift toward upper/lower bounds (e.g., strong TGF-β, 3D stiffness)."
```

---

## Evidence & QC Requirements

### 1. Search & Inclusion Rules (Concise)

- **Search** PubMed/Google Scholar/Web of Science with combinations of: [PARAMETER_NAME], [ASSAY/BIOMARKER], [cell type/tissue/disease], [units/time/cell count].
- **Prioritize** human; include mouse/in vitro with caveats.
- **Include** assay datasheets or methods papers as secondary sources when needed to set molecular weights and stoichiometries (e.g., PINP, PRO-C3).

### 2. Conversions & Stoichiometry

- Always convert to **TARGET_UNITS** (e.g., nanomole · cell⁻¹ · day⁻¹).
- Use the **analyte's MW** for biomarker assays (PINP, PRO-C3, etc.) and make stoichiometry explicit (e.g., 1 pro-peptide per triple helix).
- For **fibril mass assays** (Sircol/hydroxyproline), use appropriate fibril MW and Hyp mass fraction as needed—and state assumptions.

### 3. Citations

- Quote the **exact figure/table/passage** used and cite with authors + year + journal/DOI/PMID.
- **Never invent** references or figure numbers; if data are missing, state: "No direct or derivable data found as of YYYY-MM-DD."

### 4. Uncertainty & Sensitivity

- Provide **ranges** that reflect assay uncertainties, plate volumes, time windows, and whether readouts are medium-only (lower bounds).
- When using **macroscopic constraints** (e.g., tumor collagen per mass per time), include a brief sensitivity to key assumptions (cell density, retention/turnover).

### 5. Output Style

- **Only output YAML blocks** (no narrative report), in the order: all source-level YAMLs → synthesis YAML(s).
- Ensure the YAMLs are **valid and self-contained** (no external references to text outside the block).
- Keep **MATLAB snippets short and runnable**.

---

## Example Placeholders (Replace as Needed)

- **PARAM_A_NAME**: e.g., `k_ECM_CAF_sec`
- **PARAM_B_NAME**: e.g., `k_ECM_fib_sec`
- **PARAM_A_UNITS**: e.g., `nanomole · cell⁻¹ · day⁻¹`
- **MODEL_CONTEXT_BLOCK**: paste your ODEs/reactions or rate law snippets here.
