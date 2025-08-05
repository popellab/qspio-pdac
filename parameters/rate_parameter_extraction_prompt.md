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

## R Rate Analysis Functions

**Simple R Functions for Rate Analysis:**

```r
# Basic kinetic analysis functions

# Convert half-life to rate constant
half_life_to_rate <- function(half_life, time_units = "hours") {
  # k = ln(2) / t_half
  time_conversion <- switch(time_units,
    "seconds" = 1/3600,
    "minutes" = 1/60, 
    "hours" = 1,
    "days" = 24
  )
  
  rate_per_hour <- log(2) / (half_life / time_conversion)
  list(rate_per_hour = rate_per_hour, 
       rate_per_day = rate_per_hour * 24)
}

# Fit exponential decay: C(t) = C0 * exp(-k*t)
fit_decay_curve <- function(time_points, concentrations) {
  # Use linear regression on log-transformed data
  valid_data <- concentrations > 0 & !is.na(concentrations)
  t <- time_points[valid_data]
  c <- concentrations[valid_data]
  
  if (length(t) < 3) stop("Need at least 3 data points")
  
  # ln(C) = ln(C0) - k*t
  log_c <- log(c)
  lm_fit <- lm(log_c ~ t)
  
  rate_constant <- -coef(lm_fit)[2]  # Slope
  rate_se <- summary(lm_fit)$coefficients[2, 2]
  r_squared <- summary(lm_fit)$r.squared
  
  list(
    rate_constant = rate_constant,
    rate_se = rate_se,
    r_squared = r_squared,
    half_life = log(2) / rate_constant
  )
}

# Calculate clearance from dose and AUC
calculate_clearance <- function(dose, auc) {
  # CL = Dose / AUC
  clearance <- dose / auc
  list(clearance = clearance)
}

# Simple Michaelis-Menten fitting: V = Vmax * S / (Km + S)
fit_mm_kinetics <- function(substrate_conc, reaction_rates) {
  # Use nls for nonlinear fitting
  tryCatch({
    fit <- nls(reaction_rates ~ vmax * substrate_conc / (km + substrate_conc),
               start = list(vmax = max(reaction_rates) * 1.2, 
                          km = median(substrate_conc)))
    
    params <- coef(fit)
    predicted <- predict(fit)
    r_squared <- 1 - sum((reaction_rates - predicted)^2) / 
                     sum((reaction_rates - mean(reaction_rates))^2)
    
    list(vmax = params[["vmax"]], 
         km = params[["km"]], 
         r_squared = r_squared)
  }, error = function(e) {
    list(vmax = NA, km = NA, r_squared = NA)
  })
}

# Simple unit conversion for rates
convert_rate <- function(rate, from_time, to_time) {
  # Convert to per-hour, then to target
  to_hour <- switch(from_time,
    "second" = rate * 3600,
    "minute" = rate * 60,
    "hour" = rate,
    "day" = rate / 24
  )
  
  switch(to_time,
    "second" = to_hour / 3600,
    "minute" = to_hour / 60,
    "hour" = to_hour,
    "day" = to_hour * 24
  )
}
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