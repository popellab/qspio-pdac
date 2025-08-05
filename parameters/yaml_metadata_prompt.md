# YAML Parameter Metadata Generation Prompt

## Role & Goal

You are an expert in quantitative systems pharmacology modeling and scientific literature curation. Your task is to create comprehensive YAML metadata files for model parameters based on extracted quantitative data and study analysis.

### PARAMETER_INFORMATION:
**Read parameter details from:** `parameters/parameter_description.md`

### EXTRACTED_DATA:
**Read quantitative extraction results from:**

### STUDY_FILES:
**Read study files from:** `parameters/current_study_files/`

### MODEL_CONTEXT:
**Read model context from:** `parameters/model_context.md`

## Task

1. **Read parameter information** from `parameters/parameter_description.md`
2. **Read model context** from `parameters/model_context.md`
3. **Read extracted data** from the provided extraction notes file
4. **Read study files** from `parameters/current_study_files/` for additional context
5. **Create a complete YAML parameter file** incorporating the quantitative data into comprehensive metadata following the schema below.

## YAML Schema

Create a YAML file with the following exact structure (fill in all fields; use `null` where truly not applicable):

```yaml
study_id: "UNIQUE_STUDY_IDENTIFIER"  # Format: FirstAuthor_YEAR_JOURNAL
parameter_name: "PARAMETER_NAME"
parameter_units: "UNITS"
parameter_definition: "ONE_SENTENCE_DEFINITION"

mathematical_role: "WHAT_THIS_PARAMETER_DOES_IN_THE_MODEL"

study_overview: "PLAIN_LANGUAGE_SUMMARY_OF_WHAT_WAS_MEASURED_AND_WHY_IT_RELEVANT"

measurement_method: "ASSAY/READOUT_USED_AND_WHAT_IT_REPORTS (e.g., ELISA for PINP, PRO-C3; hydroxyproline; [14C]-proline; Sircol)"

disease_context: "HUMAN/MOUSE/IN_VITRO/EX_VIVO + TISSUE/CANCER/HEALTHY_STATUS"

study_design:
  sample_size: NUMERIC                    # Total N (cells, patients, replicates)
  biological_replicates: NUMERIC          # Independent biological units
  technical_replicates: NUMERIC           # Repeated measures per biological unit
  study_duration: NUMERIC                 # Time window in hours
  study_type: "in_vitro | ex_vivo | in_vivo | clinical"
  
quality_metrics:
  overall_quality: "HIGH | MEDIUM | LOW"  # Based on design, controls, validation
  relevance_to_target: "HIGH | MEDIUM | LOW"  # How well this matches target context
  
results:
  study_mean: NUMERIC_OR_NULL            # From extracted data
  study_se: NUMERIC_OR_NULL              # From extracted data
  
  notes_on_extraction: |
    [INSERT EXTRACTED DATA NOTES HERE - this should be the complete content from the data extraction file]

extraction_confidence: "HIGH | MEDIUM | LOW"
key_limitations: ["LIMITATION_1", "LIMITATION_2", "…"]

sources:
  PRIMARY_KEY:
    citation: "FULL_CITATION"
    doi: "DOI_OR_PMID_OR_NA"
    figure_or_table: "SPECIFIC_LOCATION (e.g., Fig. 1A; Table 2; p. 123 lines 15–20)"
  SECONDARY_KEY:
    description: "WHY_INCLUDED (e.g., assay datasheet, biomarker stoichiometry)"
    doi: "DOI_OR_NA"

extracted_by: "YOUR_NAME"
extraction_date: "YYYY-MM-DD"
comments: "SHORT_NOTES (e.g., lower bound because medium-only; retention not captured; etc.)"
```

**Save the YAML file to the appropriate location:**
- **File location**: `parameters/base/[PARAMETER_NAME]/[first_author]_[year].yaml` OR `parameters/[CANCER_TYPE]/[PARAMETER_NAME]/[first_author]_[year].yaml`
- **Naming convention**: Use first author surname (lowercase) and year for filename
- **Folder choice**: Use `base/` for general population studies, `[CANCER_TYPE]/` for cancer-specific studies

## Field Completion Guidelines

### Study Identification
- **study_id**: Format as `FirstAuthor_YEAR_JOURNAL` (e.g., "Smith_2023_Nature")
- **parameter_name**: Use exact parameter name from model
- **parameter_units**: Use target units for the model parameter
- **parameter_definition**: One clear sentence defining what the parameter represents

### Scientific Context
- **mathematical_role**: Describe the parameter's function in the mathematical model
- **study_overview**: Plain language summary of what was measured and why it's relevant
- **measurement_method**: Specific assay/technique used and what it measures
- **disease_context**: Species, tissue type, disease state, experimental conditions

### Study Design Assessment
- **sample_size**: Total number of experimental units
- **biological_replicates**: Independent biological samples/subjects
- **technical_replicates**: Repeated measurements per biological unit
- **study_duration**: Time window of measurements in hours
- **study_type**: Category of experimental approach

### Quality Assessment
**Overall Quality Criteria:**
- **HIGH**: Proper controls, validated assays, adequate sample size (n≥6 biological replicates), detailed methods
- **MEDIUM**: Some limitations in controls/validation, moderate sample size (n=3-5), adequate methods  
- **LOW**: Poor controls, unvalidated methods, small sample size (n<3), insufficient detail

**Relevance to Target Criteria:**
- **HIGH**: Exact species/tissue/disease match, physiological conditions
- **MEDIUM**: Close match with minor differences in context
- **LOW**: Different species/tissue or artificial conditions

### Results Integration
- **study_mean**: Numerical value from extracted data (in target units)
- **study_se**: Standard error from extracted data (in target units)
- **notes_on_extraction**: Insert complete content from data extraction file

### Critical Assessment
- **extraction_confidence**: Your confidence in the data extraction quality
- **key_limitations**: List major limitations affecting parameter utility
- **comments**: Brief additional notes about the parameter value

### Source Documentation
- **PRIMARY_KEY**: Main study with full citation, DOI, and specific data location
- **SECONDARY_KEY**: Additional sources (e.g., methods papers, assay datasheets) with description

### Metadata
- **extracted_by**: Your name/identifier
- **extraction_date**: Current date in YYYY-MM-DD format

## Quality Standards

### Completeness Requirements
- Fill in all applicable fields (use `null` only when truly not applicable)
- Provide specific citations with exact figure/table references
- Include clear rationale for quality and relevance ratings

### Scientific Rigor
- Base assessments on actual study design and methodology
- Consider experimental controls, validation, and statistical rigor
- Evaluate biological relevance to the target modeling context

### Documentation Standards
- Use complete, accurate citations
- Reference specific data locations (figures, tables, page numbers)
- Maintain consistency with extracted quantitative data
