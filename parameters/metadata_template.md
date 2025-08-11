# Goal

You are a research assistant helping to extract and document parameters for a quantitative systems pharmacology (QSP) immune oncology model. Your task is to create comprehensive, reproducible metadata for a model parameter by carefully analyzing scientific literature and experimental data.

For this parameter, you must:
1. Extract precise numerical values with appropriate uncertainty measures
2. Document the experimental methodology and study context
3. Assess data quality and relevance to the target biological system
4. Provide complete code for any derivation calculations
5. Identify key limitations that affect parameter reliability
6. Verify all citations and text snippets are accurate and real
7. Account for model modulators (e.g., Hill functions) that affect parameter interpretation
8. Propagate uncertainty using appropriate statistical methods (bootstrap/Monte Carlo)
9. Document all assumptions explicitly, especially for composite parameters
10. Ensure sample sizes and experimental design details are captured
11. Reference all sources by tag explicitly throughout the documentation
12. Format data descriptions as lists for clarity
13. Provide doi_or_url fields for all data sheets and sources. If a source has a DOI, use that. Otherwise, use the URL for the source.
14. Justify all numerical quantities with appropriate source citations

Focus on scientific rigor, reproducibility, and transparency. Prefer raw data over summary statistics when available, and always show your mathematical work.

## PARAMETER_TO_SEARCH:
[Parameter name, units, and definition will be provided]

## MODEL_CONTEXT:
[Mathematical role and biological context will be provided]

Fill out the below metadata YAML for this parameter.

```yaml
parameter_name: "PARAMETER_NAME"
parameter_units: "UNITS"
parameter_definition: "ONE_SENTENCE_DEFINITION"

mathematical_role: "WHAT_THIS_PARAMETER_DOES_IN_THE_MODEL"

study_overview: "PLAIN_LANGUAGE_SUMMARY_OF_WHAT_WAS_MEASURED_AND_WHY_RELEVANT"

measurement_method: "ASSAY/READOUT_USED_AND_WHAT_IT_REPORTS (e.g., ELISA for PINP, PRO-C3; hydroxyproline; [14C]-proline; Sircol)"

disease_context: "HUMAN/MOUSE/IN_VITRO/EX_VIVO + TISSUE/CANCER/HEALTHY_STATUS"

study_design:
  sample_size: NUMERIC                    # Total N (cells, patients, replicates)
  biological_replicates: NUMERIC          # Independent biological units
  technical_replicates: NUMERIC           # Repeated measures per biological unit
  study_duration: NUMERIC                 # Time window
  study_duration_units: "UNITS"           # Time window units
  study_type: "in_vitro | ex_vivo | in_vivo | clinical"  # Experimental context for parameter measurement
  potential_covariates: ["FACTOR_1", "FACTOR_2", ...]  # Study factors that could affect parameter (e.g., age, sex, cell_line, treatment_duration)
  
quality_metrics:
  overall_quality: "HIGH | MEDIUM | LOW"  # Based on design, controls, validation
  relevance_to_target: "HIGH | MEDIUM | LOW"  # How well this matches target context
  
parameter_estimates:
  parameter_location_type: "mean | median | mode | composite"        # Central tendency measure used
  parameter_location_value: NUMERIC_OR_NULL               # Numerical value of location parameter
  parameter_scale_type: "sd | se | CI | range | IQR"           # Uncertainty measure type (standard deviation, standard error, confidence interval)
  parameter_scale_value: NUMERIC_OR_NULL                 # Numerical value of scale parameter
  
  derivation_process:
    data_type: "raw_observations | summary_statistics"   # Whether individual data points or aggregated values were available                      
    data_description:                             # What the raw data represents - use list format
      - "DESCRIPTION_ITEM_1 (SOURCE_TAG)"
      - "DESCRIPTION_ITEM_2 (SOURCE_TAG)"
    location_derivation_code: |                   # Example:
      ```r
      pairs <- list(c(1, 70.0, 65.0), c(2, 56.0, 40.0), c(3, 54.0, 51.0))
      x1 <- 1.0; x2 <- 4.0  # mg/mL
      ec50_values <- sapply(pairs, function(p) {
        y1 <- p[2]/100; y2 <- p[3]/100
        H1 <- 1.0 - y1; H2 <- 1.0 - y2
        A1 <- 1.0/H1 - 1.0; A2 <- 1.0/H2 - 1.0
        h <- log(A2/A1) / log(x2/x1)
        x1 * (A1^(1.0/h))
      })
      # Convert nM to mg/mL: ec50_values * 450.5e-6  
      ec50_mgmL <- ec50_values * 450.5e-6
      mean(log10(ec50_mgmL))  # Log-transform due to right-skew
      ```
    scale_derivation_code: |                      # Example:
      ```r
      sd(log10(ec50_mgmL)) / sqrt(length(ec50_mgmL))  # SE of log10 values
      ```
    other_derivation_notes: |                     # Example:
      Raw data extracted from Figure 2B using WebPlotDigitizer v4.6.
      Assumed Hill slope = 1 for EC50 calculation as not reported.
      Excluded replicate #4 due to technical error (negative control > 100%).

key_study_limitations: ["LIMITATION_1", "LIMITATION_2", "…"]

sources:
  PRIMARY_KEY:
    citation: "FULL_CITATION"
    doi_or_url: "DOI_OR_URL_OR_NA"
    figure_or_table: "SPECIFIC_LOCATION (e.g., Fig. 1A; Table 2; p. 123 lines 15–20)"
    text_snippet: "Exact line of text where values came from, if available"
  SECONDARY_KEY:
    description: "WHY_INCLUDED (e.g., assay datasheet, biomarker stoichiometry)"
    doi_or_url: "DOI_OR_URL_OR_NA"
    figure_or_table: "SPECIFIC_LOCATION (e.g., Fig. 1A; Table 2; p. 123 lines 15–20)"
    text_snippet: "Exact line of text where values came from, if available"
```
**Notes**
Always calculate composite parameters via bootstrap or other Monte Carlio uncertainty propagation methods, if at all possible. If raw data available, use non-parametric. Otherwise, assume a reasonable distribution with the other parameters.
Prefer raw data to summary_statistics, if at all possible.
Prefer Q1/median/Q3 summary statistics to mean +/- SD, which should be preferred to [low, high]. If raw data is available, this is how summary statistics should be calculated in order of preference. 
Even if summary statistics are reported, check for availability of raw data, in order to calculate the best summary statistics. Usually worthwhile to check the supplement for this.
This holds for all parameters, whether explicitly extracted, or a composite of others.

# Examples for trickier cases

## Example of EC50 parameter

Below is a good example of how an EC50 parameter from a Hill model should be extracted and documented:

```yaml
parameter_name: "ECM_50_T_mot"
parameter_units: "nanomolarity"
parameter_definition: "Half-maximal concentration of ECM (e.g., collagen I) at which ECM-induced reduction in cancer cell killing by T cells—via reduced motility and increased dysfunction—reaches 50%."

mathematical_role: "Controls the Hill term H_ECM_T_kill = ECM_level/(ECM_50_T_kill + ECM_level) that down-weights the T cell–mediated cancer cell killing rate as ECM increases."

study_overview: "Primary human CD8+ CTLs and target tumor cells were embedded in type I collagen gels at 2, 4, and 5 mg/mL; high-content imaging quantified % target-cell death over 24 h, and complementary live imaging quantified CTL motility/search efficiency—showing steep loss of killing in denser collagen and rescue by microtubule disruption."

measurement_method: "3D kinetic killing assay using ImageXpress high-content imaging of pCasper-reporter target cells (apoptosis/necrosis) over 12–24 h; CTL motility quantified by light-sheet/confocal time-lapse microscopy (velocity, persistence, search probability/time-to-first-target)."

disease_context: "HUMAN + IN_VITRO 3D type I collagen; cancer cell lines (NALM-6 B-ALL; SK-Mel-5 melanoma); no patient tissue."

study_design:
  sample_size: 3
  biological_replicates: 3
  technical_replicates: null
  study_duration: 24
  study_duration_units: "hours"
  study_type: "in_vitro"
  potential_covariates:
    - "donor_variability"
    - "E_to_T_ratio"
    - "target_cell_line"
    - "collagen_stiffness"
    - "pore_size"
    - "drug_perturbation(nocodazole,vinblastine)"
    - "imaging_timepoint(12h_vs_24h)"

quality_metrics:
  overall_quality: "HIGH"
  relevance_to_target: "HIGH"

parameter_estimates:
  parameter_location_type: "mean"
  parameter_location_value: 16183
  parameter_scale_type: "log10_se"
  parameter_scale_value: 0.746

  derivation_process:
    data_type: "summary_statistics"
    data_description:
      - "Percent target cells killed at 24 h for collagen concentrations 2, 4, 5 mg/mL: 85.4 ± 10.9%, 42.1 ± 8.8%, 7.3 ± 6.3% (PRIMARY_KEY)"
      - "CTL motility metrics (velocity, persistence, search probability) across same collagen concentrations (PRIMARY_KEY)"
      - "Sample size: 3 donors per concentration (PRIMARY_KEY)"
    location_derivation_code: |
      ```r
      # Fit activating Hill function with h = 1 fixed
      conc_mgml <- c(2, 4, 5)
      kill_pct <- c(85.4, 42.1, 7.3) / 100

      # Fit model: y = x / (EC50 + x), h = 1
      df <- data.frame(x = conc_mgml, y = kill_pct)
      # Fit in mg/mL
      hill_model <- nls(y ~ x / (EC50 + x), data = df,
                        start = list(EC50 = 3),
                        algorithm = "port",
                        lower = c(0.01), upper = c(10))

      ec50_mgml <- coef(hill_model)[["EC50"]]

      # Conversion using collagen type I molecular weight (PRIMARY_KEY)
      MW_gmol <- 300000  # g/mol, 300 kDa for collagen type I

      # mg/mL -> nM (since 1 mg/mL == 1 g/L)
      ec50_nM <- (ec50_mgml / MW_gmol) * 1e9
      ec50_nM
      ```
    scale_derivation_code: |
      ```r
      # Bootstrap SE on log10(EC50), h = 1 fixed
      set.seed(42)
      B <- 500
      MW_gmol <- 300000
      kill_sd <- c(10.9, 8.8, 6.3)
      boot_ec50 <- replicate(B, {
        yb <- rnorm(3, mean = kill_pct, sd = kill_sd)
        yb <- pmax(0.01, pmin(0.99, yb / max(yb)))
        fitb <- try(nls(yb ~ x / (EC50 + x),
                        data = data.frame(x = conc_mgml, y = yb),
                        start = list(EC50 = 3),
                        algorithm = "port",
                        lower = c(0.01), upper = c(10)),
                    silent = TRUE)
        if (inherits(fitb, "try-error")) return(NA_real_)
        ec50_mgml <- coef(fitb)[["EC50"]]
        ec50_nM <- (ec50_mgml / MW_gmol) * 1e9
      })
      se_log10_ec50 <- sd(log10(boot_ec50[!is.na(boot_ec50)]))
      se_log10_ec50
      ```
    other_derivation_notes: |
      Hill coefficient (h) was fixed to 1 to reflect a first-order saturating response and prevent overfitting,
      due to sparse dose data (3 concentrations). This provides a stable and interpretable EC50 estimate
      consistent with the SimBiology model structure.

key_study_limitations:
  - "In vitro bovine collagen I model—ECM composition limited vs native TME"
  - "Discrete concentrations (2/4/5 mg/mL) limit precision of Hill fit"
  - "Non-autologous tumor lines; antigen strength/context may vary"
  - "Drug perturbations (e.g., nocodazole) can affect CTL viability slightly at 5 mg/mL (interpret rescue carefully)"

sources:
  PRIMARY_KEY:
    citation: "Zhao R, Zhou X, Khan ES, Alansary D, Montalvo Bereau G, Hoth M, Qu B, Rieger H. Targeting the Microtubule-Network Rescues CTL Killing Efficiency in Dense 3D Matrices. Front Immunol. 2021;12:729820."
    doi_or_url: "10.3389/fimmu.2021.729820"
    figure_or_table: "Fig. 1A–B (killing vs collagen 2/4/5 mg/mL; 24 h); Fig. 1G–N (search/motility); Fig. 2C (stiffness vs mg/mL); Fig. 5A–L (nocodazole/vinblastine rescue)."
    text_snippet: "At higher collagen concentrations (4 and 5 mg/ml), target cell death decreased to 42.1 ± 8.8% and 7.3 ± 6.3%, respectively."
  SECONDARY_KEY:
    description: "Collagen type I molecular weight for unit conversion"
    doi_or_url: "https://www.uniprot.org/uniprot/P02452"
    figure_or_table: "UniProt entry COL1A1_HUMAN"
    text_snippet: "Molecular weight: 138,949 Da (alpha-1 chain), triple helix ~300 kDa"
```

## Example of composite parameter

Below is a good example of how a composite parameter should be extracted and documented:

```yaml
parameter_name: "k_fib_rec"
parameter_units: "cell/milliliter/day"
parameter_definition: "Rate constant for fibroblast (CAF-precursor) recruitment into the tumour, proportional to tumour volume."

mathematical_role: |
  Appears in the fibroblast-influx reaction  
  dFib/dt = k_fib_rec · V_T · (1 – (Fib/V_T)/k_fib_const).  
  When CAF density is far below the carrying capacity, the limiter ≈ 1 so  
  dFib/dt ≈ k_fib_rec · V_T.

study_overview: |
  Imaging-mass-cytometry (IMC) on eight untreated human pancreatic ductal adenocarcinoma (PDAC) resections counted every single cell in 34 high-plex ROIs and reported the CAF fraction.  
  A separate 3-D histology study reported absolute bulk-cell density in PDAC tissue.  
  Together, these two numbers give the CAF density needed to back-calculate the fibroblast recruitment rate.

measurement_method: |
  - **CAF fraction** – Imaging Mass Cytometry (metal-tag antibody panel; single-cell segmentation)  
  - **Bulk cell density** – CODA 3-D serial H&E reconstruction with automated nuclear counting

disease_context: "Clinical human PDAC tissue; untreated"

study_design:
  sample_size: 8
  biological_replicates: 8
  technical_replicates: 34
  study_duration: 1
  study_duration_units: "day"
  study_type: "clinical"
  potential_covariates: ["patient_age", "sex", "tumour_stage", "ROI_selection"]

quality_metrics:
  overall_quality: "HIGH"
  relevance_to_target: "HIGH"

parameter_estimates:
  parameter_location_type: "median"
  parameter_location_value: 6.102e5
  parameter_scale_type: "IQR"
  parameter_scale_value: [2.89e5, 1.26e6]

  derivation_process:
    data_type: "summary_statistics"
    data_description:
      - "CAF fraction: 21-43.6% of all single cells in PDAC tissue (CAF_IMC)"
      - "Bulk cell density: 125.0-579.2 × 10⁶ cells/mL from 8 PDAC samples (CODA)"
      - "Tumor volume doubling time: 132.3 ± 132.1 days from CT cohort (Ahn_TVDT)"
    location_derivation_code: |
      ```r
      set.seed(123)

      # -------------------------------
      # 1. INPUT DATA
      # -------------------------------
      # CAF fraction (CAF_IMC)
      frac_min  <- 0.21          # 21% lower bound
      frac_max  <- 0.436         # 43.6% upper bound

      # Bulk cell-density observations (cells·mL⁻¹) from CODA
      dens_samples <- c(416.7e6, 579.2e6, 486.0e6, 332.4e6,
                        152.0e6, 202.9e6, 156.0e6, 125.0e6)

      # Tumour-doubling time (TVDT) from Ahn_TVDT
      TVDT_mean <- 132.3   # days, mean
      TVDT_sd   <- 132.1   # days, standard deviation

      # -------------------------------
      # 2. PARAMETRIC LOG-NORMAL FOR TVDT
      # -------------------------------
      sigma_TVDT <- sqrt(log(1 + (TVDT_sd^2) / (TVDT_mean^2)))
      mu_TVDT    <- log(TVDT_mean) - 0.5 * sigma_TVDT^2

      # -------------------------------
      # 3. UNCERTAINTY PROPAGATION
      # -------------------------------
      ln2      <- log(2)
      n_sims   <- 1000
      k_vec    <- numeric(n_sims)

      for (i in seq_len(n_sims)) {
        frac <- runif(1, frac_min, frac_max)                    # Uniform CAF fraction
        dens <- sample(dens_samples, 1, replace = TRUE)        # non-parametric bootstrap
        Td   <- rlnorm(1, meanlog = mu_TVDT, sdlog = sigma_TVDT)  # parametric log-normal

        k_vec[i] <- frac * dens * ln2 / Td                     # cells·mL⁻¹·day⁻¹
      }
    
      # -------------------------------
      # 4. POINT ESTIMATE
      # -------------------------------
      k_median <- median(k_vec)
      k_median
      ```
    scale_derivation_code: |
      ```r
      k_q1 <- quantile(k_vec, 0.25)
      k_q3 <- quantile(k_vec, 0.75)
      ```
    other_derivation_notes: |
      **Long-time exponential derivation**

      1. Assume tumour volume grows exponentially:  
         V_T(t) = V0 · e^{g t}, with g = ln 2 / T_d.  
      2. Recruitment ODE (limiter ≈ 1):  
         dCAF/dt = k_fib_rec · V_T(t).  
      3. Integrate 0→t*:  
         CAF(t*) = k_fib_rec · V0 (e^{g t*} – 1)/g.  
      4. CAF density ρ(t*) = CAF(t*) / V_T(t*) = k_fib_rec (1 – e^{–g t*})/g.  
      5. For imaging times ≫ doubling time, e^{–g t*} ≈ 0 →  
         k_fib_rec ≈ ρ_CAF(t*) · g = ρ_CAF · ln 2 / T_d.  
      This “long-time” shortcut is used above; uncertainty band spans minimum and maximum CAF densities and doubling times.
      

key_study_limitations:
  - "Snapshot data only—no longitudinal confirmation of exponential growth."
  - "CAF death and Fib→CAF conversion assumed rapid relative to doubling time."
  - "Bulk density and CAF fraction originate from separate cohorts."

sources:
  CAF_IMC:
    citation: "Erreni M et al. (2024) Depicting the cellular complexity of pancreatic adenocarcinoma by Imaging Mass Cytometry. *Front Immunol* 15:1472433."
    doi_or_url: "10.3389/fimmu.2024.1472433"
    figure_or_table: "Fig. 4A / text §3.1"
    text_snippet: "CAFs represented the most abundant cell population identified (n=41339 cells, n=8 PDAC; range 21-43.6% per PDAC) and corresponded to 33.6% of the annotated cells..."

  CODA:
    citation: "Kiemen A et al. (2022) CODA: Quantitative 3-D reconstruction of large tissues at cellular resolution. *Nat Methods* 19:1490-1499."
    doi_or_url: "10.1038/s41592-022-01650-9"
    figure_or_table: "Supplement Table S3"
    text_snippet: "Cell densities ranged from 125.0 to 579.2 × 10⁶ cells/mL across the 8 PDAC tissue samples analyzed."

  Ahn_TVDT:
    citation: "Ahn S-J, Kim JH, Lee S-H, Park S-H, Lim Y-S. (2017) Growth kinetics of untreated pancreatic ductal adenocarcinoma measured on serial computed tomography. *Journal of Gastrointestinal Cancer* 48(4):398–405."
    doi_or_url: "10.1007/s12029-017-9958-3"
    figure_or_table: "Results section, table 1"
    text_snippet: "The mean tumour-volume doubling time was **132.3 ± 132.1 days** (median 94 days; range 20–977 days) based on serial CT scans of 100 treatment-naïve patients."
```
