# Multi-Study Parameter Synthesis Prompt

## Goal
Synthesize parameter values from multiple studies and create a YAML file with explicit synthesis calculations.

## Simple Synthesis Method

Use inverse variance weighting to combine studies:

```python
import numpy as np

def combine_studies(means, ses):
    """Simple meta-analysis calculation"""
    means = np.array(means)
    ses = np.array(ses)
    
    weights = 1 / (ses**2)
    pooled_mean = np.sum(means * weights) / np.sum(weights)
    pooled_se = np.sqrt(1 / np.sum(weights))
    
    return {
        'pooled_mean': pooled_mean,
        'pooled_se': pooled_se,
        'weights': weights.tolist()
    }
```

## YAML Output Format

```yaml
parameter_name: "PARAMETER_NAME"
parameter_units: "UNITS"
parameter_definition: "BRIEF_DEFINITION"

# SYNTHESIS RESULTS
synthesis:
  pooled_mean: NUMERIC
  pooled_se: NUMERIC
  method: "inverse_variance_weighted"
  n_studies: NUMERIC
  
  # EXPLICIT CALCULATION DETAILS
  calculation_details:
    individual_means: [MEAN1, MEAN2, MEAN3]
    individual_ses: [SE1, SE2, SE3]
    individual_weights: [WEIGHT1, WEIGHT2, WEIGHT3]
    weight_calculation: "1/SE^2 for each study"
    pooled_mean_formula: "sum(means * weights) / sum(weights)"
    pooled_se_formula: "sqrt(1 / sum(weights))"
    
    # Show the actual calculation
    calculation_steps:
      - "Study 1: mean=X, se=Y, weight=1/Y^2=Z"
      - "Study 2: mean=A, se=B, weight=1/B^2=C"
      - "Study 3: mean=D, se=E, weight=1/E^2=F"
      - "Pooled mean = (X*Z + A*C + D*F) / (Z+C+F) = RESULT"
      - "Pooled SE = sqrt(1/(Z+C+F)) = RESULT"

# INDIVIDUAL STUDIES
studies:
  study_1:
    study_id: "Author_Year"
    mean: NUMERIC
    se: NUMERIC
    sample_size: NUMERIC
    quality: "HIGH | MEDIUM | LOW"
    design: "BRIEF_STUDY_DESIGN"
    citation: "CITATION"
    data_location: "FIGURE/TABLE"
    
  study_2:
    study_id: "Author_Year"
    mean: NUMERIC
    se: NUMERIC
    sample_size: NUMERIC
    quality: "HIGH | MEDIUM | LOW"
    design: "BRIEF_STUDY_DESIGN"
    citation: "CITATION"
    data_location: "FIGURE/TABLE"
    
  study_3:
    # [Same structure]

# ASSESSMENT
quality_assessment:
  synthesis_confidence: "HIGH | MEDIUM | LOW"
  study_consistency: "CONSISTENT | VARIABLE | INCONSISTENT"
  evidence_strength: "STRONG | MODERATE | WEAK"

# RECOMMENDATIONS
modeling_recommendation:
  recommended_value: NUMERIC
  uncertainty_range: [LOWER, UPPER]
  
# METADATA
synthesized_by: "NAME"
synthesis_date: "YYYY-MM-DD"
comments: "ADDITIONAL_NOTES"
```

## Key Requirements

### Synthesis Transparency
- **Show all individual study values** (means, SEs, sample sizes)
- **Show exact weights used** for each study
- **Show step-by-step calculation** of pooled results
- **Include the mathematical formulas** used

### Study Documentation
- **Brief but complete** study information
- **Quality rating** for each study
- **Sample size** for each study
- **Specific data location** (figure/table) for each study

### Assessment Criteria
**Synthesis Confidence:**
- **HIGH**: 3+ studies, consistent results, good quality
- **MEDIUM**: 2-3 studies, some variation, adequate quality  
- **LOW**: Few studies, high variation, or poor quality

**Study Consistency:**
- **CONSISTENT**: Results within 2-fold range
- **VARIABLE**: Results within 5-fold range
- **INCONSISTENT**: Results vary >5-fold

## Deliverable

Create a single YAML file that:
1. **Shows explicit synthesis calculations** with step-by-step math
2. **Documents all contributing studies** with key details
3. **Provides final recommendation** with uncertainty range
4. **Assesses synthesis quality** and confidence

**File location**: `parameters/base/[PARAMETER_NAME]/multi_study_synthesis.yaml`
