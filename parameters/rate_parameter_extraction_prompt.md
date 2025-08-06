# Rate Parameter Extraction Prompt (Kinetic Constants, Rates)

## Goal
Extract kinetic rate parameters (rate constants, clearance rates, production rates, binding rates) from experimental studies using appropriate kinetic analysis methods.

### PARAMETER_TO_EXTRACT:
[Rate parameter details will be provided - e.g., k_on, k_off, clearance rate, production rate]

### MODEL_CONTEXT:
[Model context will be provided]

### PRIMARY_STUDY:
[Primary study information will be provided]

### STUDY_FILES:
[Study files will be provided as attachments]

## Rate Parameter Requirements

**CRITICAL REQUIREMENTS**:
- **Identify the kinetic model** underlying the experimental data (first-order, Michaelis-Menten, etc.)
- **Extract time-course or concentration-dependent data** for kinetic analysis
- **Calculate rates from slopes, half-lives, or clearance measurements**
- **Account for experimental conditions** (temperature, pH, cofactors) that affect rates
- **Report confidence intervals** when available from kinetic fitting
- **Extract only from provided study data** - do not search for additional literature

## Python Rate Analysis Functions

**Simple Python Functions for Rate Analysis:**

```python
import numpy as np
from scipy import stats
from scipy.optimize import curve_fit

def half_life_to_rate(half_life, time_units="hours"):
    """Convert half-life to rate constant: k = ln(2) / t_half"""
    time_conversion = {
        "seconds": 1/3600,
        "minutes": 1/60,
        "hours": 1,
        "days": 24
    }
    
    rate_per_hour = np.log(2) / (half_life / time_conversion[time_units])
    return {
        'rate_per_hour': rate_per_hour,
        'rate_per_day': rate_per_hour * 24
    }

def fit_decay_curve(time_points, concentrations):
    """Fit exponential decay: C(t) = C0 * exp(-k*t)"""
    time_points = np.array(time_points)
    concentrations = np.array(concentrations)
    
    # Filter valid data (positive concentrations)
    valid_mask = (concentrations > 0) & (~np.isnan(concentrations))
    t = time_points[valid_mask]
    c = concentrations[valid_mask]
    
    if len(t) < 3:
        raise ValueError("Need at least 3 data points")
    
    # Linear regression on log-transformed data: ln(C) = ln(C0) - k*t
    log_c = np.log(c)
    slope, intercept, r_value, p_value, std_err = stats.linregress(t, log_c)
    
    rate_constant = -slope  # Rate constant is negative slope
    rate_se = std_err       # Standard error of slope
    r_squared = r_value**2
    half_life = np.log(2) / rate_constant
    
    return {
        'rate_constant': rate_constant,
        'rate_se': rate_se,
        'r_squared': r_squared,
        'half_life': half_life
    }

def calculate_clearance(dose, auc):
    """Calculate clearance: CL = Dose / AUC"""
    clearance = dose / auc
    return {'clearance': clearance}

def michaelis_menten(substrate, vmax, km):
    """Michaelis-Menten equation: V = Vmax * S / (Km + S)"""
    return vmax * substrate / (km + substrate)

def fit_mm_kinetics(substrate_conc, reaction_rates):
    """Fit Michaelis-Menten kinetics"""
    substrate_conc = np.array(substrate_conc)
    reaction_rates = np.array(reaction_rates)
    
    try:
        # Initial parameter estimates
        vmax_init = np.max(reaction_rates) * 1.2
        km_init = np.median(substrate_conc)
        
        # Curve fitting
        popt, pcov = curve_fit(
            michaelis_menten,
            substrate_conc,
            reaction_rates,
            p0=[vmax_init, km_init],
            bounds=([0, 0], [np.inf, np.inf])
        )
        
        vmax, km = popt
        
        # Calculate R-squared
        predicted = michaelis_menten(substrate_conc, vmax, km)
        ss_res = np.sum((reaction_rates - predicted)**2)
        ss_tot = np.sum((reaction_rates - np.mean(reaction_rates))**2)
        r_squared = 1 - (ss_res / ss_tot) if ss_tot > 0 else 0
        
        return {
            'vmax': vmax,
            'km': km,
            'r_squared': r_squared
        }
    except:
        return {
            'vmax': np.nan,
            'km': np.nan,
            'r_squared': np.nan
        }

def convert_rate(rate, from_time, to_time):
    """Simple time unit conversion for rates"""
    # Convert to per-hour, then to target
    time_factors = {
        "second": 3600,
        "minute": 60,
        "hour": 1,
        "day": 1/24
    }
    
    rate_per_hour = rate * time_factors[from_time]
    return rate_per_hour / time_factors[to_time]
```

## Rate Parameter Standards

### Data Requirements
- **Time-course data**: For decay rates, clearance rates, production rates
- **Concentration-dependent data**: For Michaelis-Menten parameters, binding rates
- **Experimental conditions**: Temperature, pH, buffer conditions affecting rates
- **Multiple replicates**: Independent experiments for statistical analysis
- **Appropriate time range**: Sufficient duration to capture rate process

### Parameter Validation
- **Rate constants**: Must be positive, units consistent with experimental timescale
- **Half-lives**: Should be reasonable for biological process being studied
- **Michaelis-Menten parameters**: Vmax > 0, Km within concentration range tested
- **Clearance rates**: Physiologically plausible for the system studied

### Documentation Requirements
- Report kinetic model used for analysis
- Show example fitted curves with experimental data
- Document experimental conditions affecting rates
- Provide goodness-of-fit statistics

## Deliverable: Rate Parameter Extraction Notes

**Output format:**

```markdown
# Rate Parameter Extraction: [PARAMETER_NAME] from [Author Year]

## Parameter Information
- **Parameter Name**: [Rate constant, clearance, production rate, etc.]
- **Target Units**: [Rate units - e.g., 1/hour, mL/hour, mg/day]
- **Model Role**: [Brief description of parameter's role in model]

## Raw Data Extraction

### Source Location
- **Paper**: [Citation]
- **Data Location**: [Figure/Table with kinetic data]
- **Raw Quote**: "[Exact text describing rate measurements and conditions]"

### Kinetic Data
- **Experimental Design**: [Time-course, dose-response, steady-state, etc.]
- **Measured Variables**: [What was measured over time/concentration]
- **Sample Size**: [Number of independent experiments]
- **Experimental Conditions**: [Temperature, pH, buffer, cofactors, etc.]

## Kinetic Analysis

### Data Analysis Method
```r
# Choose analysis method based on parameter type:

# For decay/elimination rates:
if ("[PARAMETER_TYPE]" == "decay_rate") {
  time_data <- c([TIME_VALUES])
  conc_data <- c([CONC_VALUES])
  
  result <- fit_decay_curve(time_data, conc_data)
  study_mean <- result$rate_constant
  study_se <- result$rate_se
}

# For half-life to rate conversion:
if ("[PARAMETER_TYPE]" == "half_life") {
  half_life_value <- [HALF_LIFE_VALUE]
  result <- half_life_to_rate(half_life_value, "[TIME_UNITS]")
  study_mean <- result$rate_per_hour  # or rate_per_day
}

# For clearance rates:
if ("[PARAMETER_TYPE]" == "clearance") {
  dose <- [DOSE_VALUE]
  auc <- [AUC_VALUE]
  result <- calculate_clearance(dose, auc)
  study_mean <- result$clearance
}

# For Michaelis-Menten parameters:
if ("[PARAMETER_TYPE]" == "vmax" || "[PARAMETER_TYPE]" == "km") {
  substrate_conc <- c([SUBSTRATE_VALUES])
  rates <- c([RATE_VALUES])
  
  result <- fit_mm_kinetics(substrate_conc, rates)
  study_mean <- if("[PARAMETER_TYPE]" == "vmax") result$vmax else result$km
}

# Convert time units if needed
study_mean <- convert_rate(study_mean, "[FROM_TIME]", "[TO_TIME]")
```

### Kinetic Fitting Results
- **Rate constant**: [VALUE] [UNITS]
- **Half-life** (if applicable): [VALUE] [TIME_UNITS]
- **R-squared**: [Goodness of fit]
- **Confidence interval**: [If available from study]

## Final Results
- **study_mean**: [VALUE] [TARGET_UNITS]
- **study_se**: [SE_VALUE] [TARGET_UNITS]
- **Sample size**: [N] (number of independent experiments)
- **Kinetic model**: [First-order, MM, etc.]
- **Extraction confidence**: [HIGH/MEDIUM/LOW]

## Quality Assessment
- **Kinetic model validity**: [Assessment of model appropriateness]
- **Data quality**: [Time range, number of points, experimental controls]
- **Parameter reliability**: [Consistency with known biology]
- **Experimental conditions**: [Relevance to target model conditions]

## Key Assumptions and Limitations
- [Kinetic model assumptions (e.g., first-order kinetics)]
- [Experimental condition effects on rates]
- [Extrapolation assumptions for different conditions]
- [Temperature, pH, or other condition corrections needed]
```

**Output**: Provide complete rate parameter extraction notes with kinetic analysis and experimental validation.