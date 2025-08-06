# Hill Parameter Extraction Prompt (EC50, IC50, Hill Coefficients)

## Goal
Extract Hill equation parameters (EC50, IC50, Hill coefficients) from dose-response studies using rigorous curve fitting methodology.

### PARAMETER_TO_EXTRACT:
[Hill parameter details will be provided - EC50, IC50, or Hill coefficient]

### MODEL_CONTEXT:
[Model context will be provided]

### PRIMARY_STUDY:
[Primary study information will be provided]

### STUDY_FILES:
[Study files will be provided as attachments]

## Hill Parameter Requirements

**CRITICAL REQUIREMENTS**:
- **ALWAYS fit Hill curves to each individual replicate separately**
- **Sample size = number of independent curve fits**, NOT number of data points or concentrations
- **Calculate mean ± SE of fitted parameters across replicates**
- **Works with any number of concentrations** (even just 2 points can provide estimates)
- **Extract only from provided study data** - do not search for additional literature

## Python Hill Fitting Functions

**Core Python Functions for Hill Curve Fitting:**

```python
import numpy as np
from scipy.optimize import curve_fit
import warnings

def hill_equation(x, bottom, top, ec50, hill):
    """Hill equation: y = bottom + (top - bottom) / (1 + (ec50/x)^hill)"""
    return bottom + (top - bottom) / (1 + (ec50/x)**hill)

def fit_hill_curve(concentrations, responses):
    """Fit Hill curve to single replicate"""
    concentrations = np.array(concentrations)
    responses = np.array(responses)
    
    # Initial parameter estimates
    initial_bottom = np.min(responses)
    initial_top = np.max(responses)
    initial_ec50 = np.median(concentrations)
    initial_hill = 1.0
    
    try:
        # Fit using scipy curve_fit
        popt, pcov = curve_fit(
            hill_equation, 
            concentrations, 
            responses,
            p0=[initial_bottom, initial_top, initial_ec50, initial_hill],
            bounds=([0, 0, 0, 0.1], [np.inf, np.inf, np.inf, 10]),
            maxfev=1000
        )
        
        bottom, top, ec50, hill = popt
        
        # Calculate R-squared
        predicted = hill_equation(concentrations, *popt)
        ss_res = np.sum((responses - predicted)**2)
        ss_tot = np.sum((responses - np.mean(responses))**2)
        r_squared = 1 - (ss_res / ss_tot) if ss_tot > 0 else 0
        
        return {
            'ec50': ec50,
            'hill': hill,
            'bottom': bottom,
            'top': top,
            'r_squared': r_squared,
            'success': True
        }
    except:
        return {
            'ec50': np.nan,
            'hill': np.nan, 
            'bottom': np.nan,
            'top': np.nan,
            'r_squared': np.nan,
            'success': False
        }

def analyze_hill_replicates(concentrations, replicate_data):
    """Fit multiple replicates and calculate mean ± SE"""
    replicate_data = np.array(replicate_data)
    n_reps = replicate_data.shape[0]
    
    ec50_values = []
    hill_values = []
    r_squared_values = []
    
    # Fit each replicate
    for i in range(n_reps):
        result = fit_hill_curve(concentrations, replicate_data[i, :])
        ec50_values.append(result['ec50'])
        hill_values.append(result['hill'])
        r_squared_values.append(result['r_squared'])
    
    # Calculate statistics (exclude failed fits)
    ec50_array = np.array(ec50_values)
    hill_array = np.array(hill_values)
    r2_array = np.array(r_squared_values)
    
    valid_ec50 = ec50_array[~np.isnan(ec50_array)]
    valid_hill = hill_array[~np.isnan(hill_array)]
    
    return {
        'mean_ec50': np.mean(valid_ec50) if len(valid_ec50) > 0 else np.nan,
        'se_ec50': np.std(valid_ec50, ddof=1) / np.sqrt(len(valid_ec50)) if len(valid_ec50) > 0 else np.nan,
        'mean_hill': np.mean(valid_hill) if len(valid_hill) > 0 else np.nan,
        'se_hill': np.std(valid_hill, ddof=1) / np.sqrt(len(valid_hill)) if len(valid_hill) > 0 else np.nan,
        'n_successful': len(valid_ec50),
        'individual_ec50': ec50_values,
        'individual_hill': hill_values,
        'mean_r_squared': np.nanmean(r2_array)
    }

def convert_concentration(value, from_unit, to_unit, mw=None):
    """Simple unit conversion via µM intermediate"""
    # Convert to µM
    conversion_to_uM = {
        'M': 1e6,
        'mM': 1e3,
        'µM': 1,
        'nM': 1e-3,
        'pM': 1e-6
    }
    
    if from_unit in conversion_to_uM:
        to_uM = value * conversion_to_uM[from_unit]
    elif from_unit in ['mg/mL', 'µg/mL', 'ng/mL'] and mw is not None:
        mass_to_uM = {'mg/mL': 1e6/mw, 'µg/mL': 1e3/mw, 'ng/mL': 1/mw}
        to_uM = value * mass_to_uM[from_unit]
    else:
        raise ValueError(f"Cannot convert from {from_unit} (MW needed for mass units)")
    
    # Convert from µM to target
    conversion_from_uM = {
        'M': 1e-6,
        'mM': 1e-3,
        'µM': 1,
        'nM': 1e3,
        'pM': 1e6
    }
    
    if to_unit in conversion_from_uM:
        return to_uM * conversion_from_uM[to_unit]
    elif to_unit in ['mg/mL', 'µg/mL', 'ng/mL'] and mw is not None:
        uM_to_mass = {'mg/mL': mw/1e6, 'µg/mL': mw/1e3, 'ng/mL': mw}
        return to_uM * uM_to_mass[to_unit]
    else:
        raise ValueError(f"Cannot convert to {to_unit} (MW needed for mass units)")
```

## Hill Parameter Standards

### Data Requirements
- **Individual replicate data**: Each independent experiment must be fit separately
- **Dose-response curves**: Minimum 3 concentrations, preferably 5+ spanning the response range
- **Quality thresholds**: R² > 0.7 for acceptable fits, R² > 0.9 for high quality
- **Sample size**: Number of successful individual curve fits (NOT total data points)

### Parameter Validation
- **EC50/IC50**: Must be positive, within concentration range tested
- **Hill coefficient**: Typically 0.5-4.0, values outside this range require justification
- **Bottom/Top**: Should be physiologically reasonable for the assay
- **R-squared**: Document fit quality and exclude poor fits (R² < 0.5)

### Documentation Requirements
- Report individual fit results for each replicate
- Show example fitted curve with data points
- Document any excluded replicates and reasons
- Provide goodness-of-fit statistics

## Deliverable: Hill Parameter Extraction Notes

**Output format:**

```markdown
# Hill Parameter Extraction: [PARAMETER_NAME] from [Author Year]

## Parameter Information
- **Parameter Name**: [EC50/IC50/Hill coefficient]
- **Target Units**: [Concentration units for EC50/IC50, dimensionless for Hill]
- **Model Role**: [Brief description of parameter's role in model]

## Raw Data Extraction

### Source Location
- **Paper**: [Citation]
- **Data Location**: [Figure/Table with dose-response data]
- **Raw Quote**: "[Exact text describing experimental conditions and results]"

### Dose-Response Data
- **Concentrations Tested**: [List all concentrations with units]
- **Number of Replicates**: [N independent experiments]
- **Response Measured**: [What was measured - e.g., % inhibition, cell viability]
- **Experimental Context**: [Cell type, conditions, duration, etc.]

## Hill Curve Fitting Analysis

### Individual Replicate Data
```r
# Extract dose-response data
concentrations <- c([CONC_VALUES])  # [UNITS]
replicate_responses <- matrix(c(
  [REP1_VALUES],  # Replicate 1
  [REP2_VALUES],  # Replicate 2
  [REP3_VALUES]   # Replicate 3
), nrow = [N_REPS], byrow = TRUE)

# Fit Hill curves to all replicates
results <- analyze_hill_replicates(concentrations, replicate_responses)

# Extract target parameter
if ("[PARAMETER_TYPE]" == "EC50" || "[PARAMETER_TYPE]" == "IC50") {
  study_mean <- results$mean_ec50
  study_se <- results$se_ec50
} else if ("[PARAMETER_TYPE]" == "Hill_coefficient") {
  study_mean <- results$mean_hill
  study_se <- results$se_hill
}

# Convert units if needed
study_mean <- convert_concentration(study_mean, "[FROM_UNITS]", "[TO_UNITS]", mw = [MW])
study_se <- convert_concentration(study_se, "[FROM_UNITS]", "[TO_UNITS]", mw = [MW])
```

### Fitting Results Summary
- **Individual EC50s**: [List all fitted EC50 values]
- **Individual Hill coefficients**: [List all fitted Hill values]
- **Individual R²**: [List all R-squared values]
- **Successful fits**: [N out of total replicates]
- **Mean R²**: [Average goodness of fit]

## Final Results
- **study_mean**: [VALUE] [TARGET_UNITS]
- **study_se**: [SE_VALUE] [TARGET_UNITS]
- **Sample size**: [N] (number of successful curve fits)
- **Fit quality**: [HIGH/MEDIUM/LOW based on R²]
- **Extraction confidence**: [HIGH/MEDIUM/LOW]

## Quality Assessment
- **Curve fitting quality**: [Assessment based on R² values and visual inspection]
- **Parameter reliability**: [Assessment of consistency across replicates]
- **Experimental design**: [Quality of dose-response experimental setup]
- **Data completeness**: [Availability of individual replicate data]

## Key Assumptions and Limitations
- [Assumptions about Hill equation applicability]
- [Limitations of concentration range tested]
- [Any excluded data points or replicates]
- [Assumptions about experimental conditions]
```

**Output**: Provide complete Hill parameter extraction notes with individual curve fitting results and statistical analysis.