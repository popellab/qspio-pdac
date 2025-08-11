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
parameter_name: “k_ECM_CAF_sec”
parameter_units: “nanomole/cell/day”
parameter_definition: “Maximal per-cell secretion rate of extracellular matrix (ECM; proxied as type I collagen) by cancer-associated fibroblasts (CAFs) in the tumor compartment.”

mathematical_role: |
  Appears in the tumor ECM secretion reaction:
  d(ECM)/dt = k_ECM_CAF_sec * ((ECM_max - ECM_level)/ECM_max) * V_T.CAF * (V_T.TGFb/(V_T.TGFb + TGFb_50)).
  k_ECM_CAF_sec is interpreted as the TGFβ-saturated (maximal) per-CAF secretion rate; the Hill term in TGFβ downscales it at sub-saturating TGFβ, and the (ECM_max – ECM_level)/ECM_max term provides a capacity limiter.

study_overview: |
  We quantify PDAC CAF secretion of collagen using a direct human Pro-Collagen 1α1 ELISA readout from three independent patient-derived CAF lines over 72 h (basal, no exogenous TGFβ) (BRUMSKILL_2023), convert mass to moles of collagen I triple-helix equivalents using chain stoichiometry, normalize per cell per day, and then scale to TGFβ-maximal conditions using a PDAC CAF dataset that reports the fold-increase in collagen synthesis markers under 2 ng/mL TGFβ1 (day 6 PRO-C3) (NISSEN_2022). This produces a maximal per-CAF secretion rate compatible with the model’s TGFβ Hill modulator.

measurement_method: |
	-	Primary readout: Human Pro-Collagen 1α1 DuoSet ELISA, supernatant after 72 h (BRUMSKILL_2023).
	-	Scaling to TGFβ saturation: Fold change from PRO-C3 (type III collagen formation neo-epitope ELISA) in PDAC CAFs ± 2 ng/mL TGFβ1 at day 6 of a Scar-in-a-Jar assay (NISSEN_2022).
	-	Unit conversion: Chain stoichiometry for collagen I (2× α1(I) + 1× α2(I) per triple helix) (NCBI_GENE_COL1A1) and α1(I) chain molecular mass (PTGLAB_COL1A1; GENECARDS_COL1A1).
	-	Culture volume assumption: Manufacturer-recommended working volume for 12-well plates (0.76–1.14 mL/well) (CORNING_12WELL).

disease_context: “HUMAN + IN_VITRO; primary PDAC cancer-associated fibroblasts (basal secretion), PDAC CAFs under TGFβ for fold scaling”

study_design:
  sample_size: 3
  biological_replicates: 3            # three independent PDAC CAF lines (R3072, R3088, R3134)
  technical_replicates: 3             # seeded in triplicate for ELISA
  study_duration: 3
  study_duration_units: “days”         # 72 h accumulation window
  study_type: “in_vitro”
  potential_covariates:
    - “CAF_donor_line”
    - “serum_content”
    - “plate_working_volume”
    - “cell_number_variation(72h)”
    - “autocrine_TGFb”
    - “assay_batch(ELISA)”
    - “matrix_or_plastic(substrate)”

quality_metrics:
  overall_quality: “MEDIUM”            # direct human CAFs with ELISA readout; figure digitization for concentrations; volume from manufacturer spec
  relevance_to_target: “HIGH”          # human PDAC CAFs; secretion assay aligns with tumor ECM production mechanism

parameter_estimates:
  parameter_location_type: “median”
  parameter_location_value: 3.63e-10   # nmol/cell/day (TGFβ-saturated)
  parameter_scale_type: “IQR”
  parameter_scale_value: [3.13e-10, 4.17e-10]   # nmol/cell/day (TGFβ-saturated)

  derivation_process:
  data_type: “raw_observations”
  data_description:
    - “Pro-COL1A1 concentrations (pg/mL) in 72 h supernatants for three PDAC CAF lines (R3072, R3088, R3134); 12-well plates; 10,000 cells/well; methods and Fig. 1A (BRUMSKILL_2023).”
    - “Recommended 12-well working volume = 0.76–1.14 mL/well (CORNING_12WELL).”
    - “Type I collagen stoichiometry = 2× α1(I) + 1× α2(I) per triple helix (NCBI_GENE_COL1A1).”
    - “α1(I) chain properties (length 1464 aa; ~139 kDa order-of-magnitude mass used) (PTGLAB_COL1A1; GENECARDS_COL1A1).”
    - “TGFβ1 increases collagen synthesis markers in PDAC CAFs - day-6 PRO-C3 = 49 ng/mL (no TGFβ) vs 99 ng/mL (+2 ng/mL TGFβ1) → fold ≈ 2.02 (NISSEN_2022).”
  location_derivation_code: |
    ```r
    # Monte Carlo to propagate measurement + conversion uncertainty
    set.seed(123)

    # 1) Digitized CAF Pro-COL1A1 concentrations (pg/mL) from Fig. 1A (BRUMSKILL_2023).
    #    Values were read from the y-axis using WebPlotDigitizer:
    conc_pgml <- c(2000, 2000, 1800)   # R3072, R3088, R3134 over 72 h
    conc_sd <- c(250, 225, 180)
    # 2) Plate working volume for 12-well (mL): manufacturer recommended range
    vol_min <- 0.76; vol_max <- 1.14   # CORNING_12WELL

    # 3) Cells per well and time window
    cells_min <- 9000; cells_max <- 11000  # ±10% around 10,000 seeded
    days <- 3.0

    # 4) Collagen I conversion: mass -> moles of triple helix
    #    Assume α1(I) chain MW in [139, 200] kDa to conservatively cover pro/mature forms and assay calibrator uncertainty.
    mw_min <- 139e3; mw_max <- 200e3

    # 5) Collagen I stoichiometry: 2 alpha1 chains per triple helix
    chains_per_triple <- 2

    # 6) TGFβ saturation scaling using PDAC CAF PRO-C3 fold (day 6, 2 ng/mL TGFβ1)
    fold_TGFb <- 99/49  # NISSEN_2022

    B <- 5000

    # resample donor line identity (one of the three CAF lines)
    conc_idx <- sample(length(conc_pgml), B, replace = TRUE)           # pg/mL over 72 h
    conc_line <- conc_pgml[conc_idx]
    conc_line_sd <- conc_sd[conc_idx]
    conc <- pmax(rnorm(B,conc_line,conc_line_sd),0.001)
    vol  <- runif(B, vol_min, vol_max)                     # mL/well
    ncell <- runif(B, cells_min, cells_max)                # cells/well
    mw   <- runif(B, mw_min, mw_max)                       # g/mol per α1(I) chain

    # mass (g) over 72 h per well: conc * vol (pg) -> g
    mass_g <- conc * 1e-12 * vol

    # moles of α1(I) chains (mol)
    mol_alpha1 <- mass_g / mw

    # moles of collagen I triple helix equivalents (mol)
    mol_triple <- mol_alpha1 / chains_per_triple

    # per-cell per-day, in nmol·cell^-1·day^-1
    k_basal <- (mol_triple / (ncell * days)) * 1e9

    # scale to TGFβ-saturated (maximal) rate using PDAC CAF fold change
    k_max <- k_basal * fold_TGFb

    # point estimate (median) and uncertainty (IQR)
    k_max_median <- median(k_max, na.rm = TRUE)
    k_max_q1     <- quantile(k_max, 0.25, na.rm = TRUE)
    k_max_q3     <- quantile(k_max, 0.75, na.rm = TRUE)

    k_max_median; k_max_q1; k_max_q3
    ```
  scale_derivation_code: |
    ```r
    # IQR already computed above; report as:
    c(k_max_q1, k_max_q3)
    ```
  other_derivation_notes: |
    - The model’s TGFβ Hill term implies k_ECM_CAF_sec should represent a **maximal** rate; therefore,
      basal CAF secretion (ELISA, 72 h) was scaled by a **PDAC-CAF–specific** TGFβ fold measured in the
      Scar-in-a-Jar framework (NISSEN_2022).
    - The ELISA detects **Pro-COL1A1**; conversion to **collagen I triple-helix equivalents** assumes
      stoichiometry 2×α1(I) chains per triple helix and samples α1(I) chain MW within 139–200 kDa to
      conservatively cover pro/mature forms and potential calibrator/glycosylation uncertainty.
    - 12-well working volume was not reported in BRUMSKILL_2023; we propagated uncertainty using the
      manufacturer’s recommended **0.76–1.14 mL/well** range (CORNING_12WELL).
    - Concentrations were digitized from Fig. 1A with WebPlotDigitizer v4.6; exact numeric values were
      not tabulated in the paper. This is reflected in the uncertainty band.
    - Assumes 2 ng/mL TGFβ1 is near-saturating relative to the model’s TGFβ₅₀; if not, k_ECM_CAF_sec may be
      a slight **underestimate** of true Vmax.

  key_study_limitations:
    -	“Primary readout is Pro-COL1A1 (precursor), not fibrillar collagen mass; assumes proportionality to collagen I assembly.”
    -	“72 h accumulation in 2D plastic without exogenous TGFβ; autocrine factors may differ from tumor TME.”
    -	“12-well medium volume not reported; working-volume range used (manufacturer guidance).”
    -	“CAF cell counts over 72 h not directly measured; ±10% variation assumed.”
    -	“TGFβ scaling uses PRO-C3 (type III collagen) fold as a proxy for type I; true fold for type I may differ.”
    -	“Figure-based digitization (no raw numeric table) introduces small reading error.”

sources:
  BRUMSKILL_2023:
    citation: “Brumskill S, Barrera LN, Calcraft P, Phillips C, Costello E. Inclusion of cancer-associated fibroblasts in drug screening assays to evaluate pancreatic cancer resistance to therapeutic drugs. J Physiol Biochem. 2023;79(1):223–234.”
    doi_or_url: “10.1007/s13105-021-00857-2”
    figure_or_table: “Fig. 1A; Methods (Collagen 1a1 ELISA).”
    text_snippet: “CAFs and PDAC cells were seeded in triplicate at a density of 10,000 cells/well in a 12-well plate and after 72 h supernatant was harvested… a Human Pro-Collagen 1 alpha 1 DuoSet ELISA (R&D Systems) was used…”
  NISSEN_2022:
    citation: “Nissen NI, Johansen AZ, Chen I, et al. Collagen biomarkers quantify fibroblast activity in vitro and predict survival in PDAC. Cancers (Basel). 2022;14(3):819.”
    doi_or_url: “10.3390/cancers14030819”
    figure_or_table: “§3.2; Fig. 2A (PDAC CAF Scar-in-a-Jar; day-6 PRO-C3 with/without TGFβ1).”
    text_snippet: “At day 6, there was a 2-fold increase in PRO-C3 between CAFs treated with TGF-β1 and no treatment (CAFs w/o TGF-β1, mean = 49 ng/mL vs. CAFs w. TGF-β1, mean = 99 ng/mL).”
  CORNING_12WELL:
    description: “Manufacturer volume table for multiwell plates; used to bound 12-well culture volume uncertainty.”
    doi_or_url: “https://www.corning.com/catalog/cls/documents/application-notes/CLS-AN-209.pdf"
    figure_or_table: “‘Corning Multiwell Plates’ table.”
    text_snippet: “12-well … Working Volume (mL): 0.76–1.14.”
  PTGLAB_COL1A1:
    description: “Proteintech datasheet confirming COL1A1 length and calculated molecular weight.”
    doi_or_url: “https://www.ptglab.com/products/pictures/pdf/86093-1-RR.pdf”
    figure_or_table: “Product sheet.”
    text_snippet: “Calculated MW: 1464 aa, 139 kDa.”
  GENECARDS_COL1A1:
    description: “GeneCards summary for COL1A1 including protein size and mass.”
    doi_or_url: “https://www.genecards.org/cgi-bin/carddisp.pl?gene=COL1A1”
    figure_or_table: “Protein attributes.”
    text_snippet: “Size: 1464 amino acids; Molecular mass: 138,911 Da.”
  NCBI_GENE_COL1A1:
    description: “Confirms type I collagen stoichiometry (2 α1 + 1 α2 chains per triple helix).”
    doi_or_url: “https://www.ncbi.nlm.nih.gov/gene/1277”
    figure_or_table: “Gene summary.”
    text_snippet: “…triple helix comprises two alpha1 chains and one alpha2 chain.”
```
