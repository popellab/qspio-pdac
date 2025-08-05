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

## R Hill Fitting Functions

**Core R Functions for Hill Curve Fitting:**

```r
# Simple Hill curve fitting functions

# Hill equation: y = bottom + (top - bottom) / (1 + (ec50/x)^hill)
hill_equation <- function(x, bottom, top, ec50, hill) {
  bottom + (top - bottom) / (1 + (ec50/x)^hill)
}

# Fit Hill curve to single replicate
fit_hill_curve <- function(concentrations, responses) {
  # Simple optimization approach
  initial_bottom <- min(responses)
  initial_top <- max(responses)
  initial_ec50 <- median(concentrations)
  initial_hill <- 1.0
  
  # Use nls for nonlinear least squares fitting
  tryCatch({
    fit <- nls(responses ~ bottom + (top - bottom) / (1 + (ec50/concentrations)^hill),
               start = list(bottom = initial_bottom, top = initial_top, 
                          ec50 = initial_ec50, hill = initial_hill),
               control = nls.control(maxiter = 100, warnOnly = TRUE))
    
    # Extract parameters
    params <- coef(fit)
    
    # Calculate R-squared
    predicted <- predict(fit)
    ss_res <- sum((responses - predicted)^2)
    ss_tot <- sum((responses - mean(responses))^2)
    r_squared <- 1 - (ss_res / ss_tot)
    
    list(
      ec50 = params[["ec50"]],
      hill = params[["hill"]],
      bottom = params[["bottom"]],
      top = params[["top"]],
      r_squared = r_squared,
      success = TRUE
    )
  }, error = function(e) {
    list(ec50 = NA, hill = NA, bottom = NA, top = NA, 
         r_squared = NA, success = FALSE)
  })
}

# Fit multiple replicates and calculate mean ± SE
analyze_hill_replicates <- function(concentrations, replicate_data) {
  # replicate_data: matrix with rows = replicates, columns = concentrations
  
  n_reps <- nrow(replicate_data)
  ec50_values <- numeric(n_reps)
  hill_values <- numeric(n_reps)
  r_squared_values <- numeric(n_reps)
  
  # Fit each replicate
  for (i in 1:n_reps) {
    fit_result <- fit_hill_curve(concentrations, replicate_data[i, ])
    ec50_values[i] <- fit_result$ec50
    hill_values[i] <- fit_result$hill
    r_squared_values[i] <- fit_result$r_squared
  }
  
  # Calculate statistics (exclude failed fits)
  valid_ec50 <- ec50_values[!is.na(ec50_values)]
  valid_hill <- hill_values[!is.na(hill_values)]
  
  list(
    mean_ec50 = mean(valid_ec50),
    se_ec50 = sd(valid_ec50) / sqrt(length(valid_ec50)),
    mean_hill = mean(valid_hill),
    se_hill = sd(valid_hill) / sqrt(length(valid_hill)),
    n_successful = length(valid_ec50),
    individual_ec50 = ec50_values,
    individual_hill = hill_values,
    mean_r_squared = mean(r_squared_values, na.rm = TRUE)
  )
}

# Simple unit conversion
convert_concentration <- function(value, from_unit, to_unit, mw = NULL) {
  # Convert to µM as intermediate
  to_uM <- switch(from_unit,
    "M" = value * 1e6,
    "mM" = value * 1e3,
    "µM" = value,
    "nM" = value / 1e3,
    "pM" = value / 1e6,
    "mg/mL" = if(!is.null(mw)) value * 1e6 / mw else stop("Need MW"),
    "µg/mL" = if(!is.null(mw)) value * 1e3 / mw else stop("Need MW"),
    "ng/mL" = if(!is.null(mw)) value / mw else stop("Need MW")
  )
  
  # Convert from µM to target
  switch(to_unit,
    "M" = to_uM / 1e6,
    "mM" = to_uM / 1e3,
    "µM" = to_uM,
    "nM" = to_uM * 1e3,
    "pM" = to_uM * 1e6,
    "mg/mL" = if(!is.null(mw)) to_uM * mw / 1e6 else stop("Need MW"),
    "µg/mL" = if(!is.null(mw)) to_uM * mw / 1e3 else stop("Need MW"),
    "ng/mL" = if(!is.null(mw)) to_uM * mw else stop("Need MW")
  )
}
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