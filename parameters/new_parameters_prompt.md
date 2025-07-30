## Role & Goal

You are an expert biomedical knowledge miner and quantitative modeler. Identify—or, failing that, derive—robust numerical values and parametric priors for the following model parameters.

### PARAMETERS_TO_ESTIMATE:

-	ECM_50_T_exh — half maximal concentration of ECM-induced T cell exhaustion (units: nanomolarity)
-	ECM_50_T_mot — half maximal concentration of ECM-induced reduction in cancer cell killing due to reduced T cell motility (units: nanomolarity)

### Model / ODE Context (paste the relevant snippets)

```matlab
addrule(model,'H_ECM_T_exh = ECM_level/(ECM_50_T_exh+ECM_level)','repeatedAssignment');
addrule(model,'H_ECM_T_mot = ECM_level/(ECM_50_T_mot+ECM_level)','repeatedAssignment');

k_Tcell = addparameter(model,'k_Tcell',params.k_Tcell.Value,'ValueUnits',params.k_Tcell.Units);
    set(k_Tcell,'Notes',['Rate of T cell exhaustion by cancer cells ' params.k_Tcell.Notes]);
k_C_Tcell = addparameter(model,'k_C_Tcell',params.k_C_Tcell.Value,'ValueUnits',params.k_C_Tcell.Units);
    set(k_C_Tcell,'Notes',['Rate of cancer cell death by T cells ' params.k_C_Tcell.Notes]);

k_Tcell_ECM = addparameter(model,'k_Tcell_ECM',params.k_Tcell_ECM.Value,'ValueUnits',params.k_Tcell_ECM.Units);
    set(k_Tcell_ECM,'Notes',['Rate of T cell exhaustion by ECM' params.k_Tcell_ECM.Notes]);
H_ECM_T_mot = addparameter(model,'H_ECM_T_mot',1,'ValueUnits','dimensionless','ConstantValue',false);
    set(H_ECM_T_mot,'Notes','Hill function for reduced cancer killing due to decreased T cell motility ');
H_ECM_T_exh = addparameter(model,'H_ECM_T_exh',1,'ValueUnits','dimensionless','ConstantValue',false);
    set(H_ECM_T_exh,'Notes','Hill function for ECM mediated T cell exhaustion');

% T cell exhaustion from ECM
reaction = addreaction(model,'V_T.T -> V_T.T1_exh');
    set(reaction,'ReactionRate','k_Tcell_ECM*V_T.T*H_ECM_T_exh');
    set(reaction,'Notes','T cell death from cancer');

if (exist('cancer_types','var'))
    for i = 1:length(cancer_types)
        reaction = addreaction(model,['V_T.' cancer_types{i} ' -> V_T.C_x']);
           %set(reaction,'ReactionRate',['k_C_Tcell*V_T.' cancer_types{i} '*V_T.T/(K_T_C*V_T.' cancer_types{i} '+V_T.T+cell)*V_T.T/(V_T.T+K_T_Treg*Tregs_+cell)*(1-H_PD1_C1)*(1-H_TGFb_Teff)*(1-H_ECM_T_mot)']);
            set(reaction,'ReactionRate',['k_C_Tcell*V_T.' cancer_types{i} '*V_T.T/(K_T_C*C_total+V_T.T+cell)*V_T.T/(V_T.T+K_T_Treg*Tregs_+cell)*(1-H_PD1_C1)*(1-H_TGFb_Teff)*(1-H_ECM_T_mot)']);
            set(reaction,'Notes','Cancer cell killing by T cells');
        rule = get(model_rules(5),'Rule');
           %set(model_rules(5),'Rule',[rule,'+(k_' cancer_types{i} '_death+k_' cancer_types{i} '_therapy)*V_T.' cancer_types{i} '+k_C_Tcell*V_T.' cancer_types{i} '*V_T.T/(K_T_C*V_T.' cancer_types{i} '+V_T.T+cell)*V_T.T/(V_T.T+K_T_Treg*Tregs_+cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_ECM_T_mot)']);
            set(model_rules(5),'Rule',[rule,'+(k_' cancer_types{i} '_death+k_' cancer_types{i} '_therapy)*V_T.' cancer_types{i} '+k_C_Tcell*V_T.' cancer_types{i} '*V_T.T/(K_T_C*C_total+V_T.T+cell)*V_T.T/(V_T.T+K_T_Treg*Tregs_+cell)*(1-H_PD1_C1)*(1-H_TGFb_Teff)*(1-H_ECM_T_mot)']);
    end
end
```

- Mirror how each parameter enters the equations in a `mathematical_role` field for every YAML.

### Target Biological Context

- **Priority:** Human > (if absent) closest human in vitro/ex vivo > (if still absent) relevant animal in vivo.
- **Disease/tissue focus:** pancreatic ductal adenocarcinoma; steady-state baseline unless otherwise specified.
- Use therapy-induced/withdrawal/stress datasets only as bounds; do not center priors on those unless explicitly requested.

---

## What to Deliver

### 1) Source-level YAMLs (one per usable paper/dataset)

- Only output YAML blocks. One block per source per parameter if the mapping differs. Fill every field; use `null` when truly inapplicable.
- Convert all values to the target units for the parameter (state in `parameter_units`).

```yaml
parameter_name: "PARAMETER_NAME"
parameter_units: "UNITS"
parameter_definition: "ONE_SENTENCE_DEFINITION"

mathematical_role: "Exact role in your model (e.g., -k * STATE, or Vmax * STATE * (S/(S+Km)) )."

study_overview: "Plain-language summary of what was measured and why it maps to this parameter."

measurement_method: "Assay/readout and what it reports (e.g., survival curve, Ki-67, BrdU/EdU, TUNEL, ELISA biomarker, SPR/BLI for kon/koff, imaging)."

disease_context: "Human/Mouse/In vitro/Ex vivo + tissue/cancer/healthy; treatment status."

results:
  value: NUMERIC_OR_NULL
  value_units: "UNITS"
  uncertainty: [LOW, HIGH]          # range or ±; null if not reported
  uncertainty_type: "95% CI | SD | SEM | plausible_range | null"
  distribution: "N/A"               # source-level blocks don't fit parametric priors
  sample_description: "N, replicates, timepoints, conditions."
  notes_on_extraction: |
    - Quote the specific text/figure/table used ("…" + exact location).
    - Show every conversion step to the target units with brief math.
    - Include a short MATLAB snippet that reproduces the conversion.

data_reliability: "HIGH | MEDIUM | LOW"
extraction_confidence: "HIGH | MEDIUM | LOW"
key_limitations: ["LIMITATION_1", "LIMITATION_2"]

sources:
  PRIMARY_KEY:
    citation: "FULL_CITATION"
    doi: "DOI_OR_PMID_OR_NA"
    figure_or_table: "e.g., Fig. 1A; Table 2; p. 123 lines 15–20"
  SECONDARY_KEY:
    description: "Why included (e.g., assay stoichiometry, datasheet)"
    doi: "DOI_OR_NA"

extracted_by: "YOUR_NAME"
extraction_date: "YYYY-MM-DD"
comments: "Short notes (e.g., lower bound because medium-only; confounded by therapy; etc.)"
```

### 2) Synthesis YAMLs (one per parameter)

- Consolidate the sources into a recommended point estimate, model-usable uncertainty range, and a parametric prior with explicit fields {family, location, scale, notes}.

```yaml
parameter_name: "PARAMETER_NAME"
parameter_units: "UNITS"
parameter_definition: "ONE_SENTENCE_DEFINITION"

mathematical_role: "Exact ODE/form (e.g., k * STATE, k * STATE * saturation, Hill…)."

study_overview: "How sources were combined; anchors vs. bounds; transfer across contexts if needed."

measurement_method: "Brief enumeration of contributing assay types."

disease_context: "Intended target context (e.g., human {{DISEASE}}; baseline/steady-state unless otherwise noted)."

results:
  value: POINT_ESTIMATE
  value_units: "UNITS"
  uncertainty: [LOW, HIGH]                 # e.g., 5th–95th or plausible bounds
  uncertainty_type: "plausible_range | meta-analytic_CI | etc."
  distribution:
    family: "lognormal | gamma | beta | logit-normal | normal | Dirichlet | etc."
    location: PARAM_1                      # e.g., μ for lognormal (ln-scale), shape k for gamma, α for beta
    scale: PARAM_2                         # e.g., σ for lognormal (ln-scale), rate θ⁻¹ or β for gamma, β for beta
    notes: |
      - Define which quantiles LOW/HIGH represent, and verify they match.
      - State implied mean/median and key quantiles in the original units.
      - Justify family choice (positivity, multiplicative heterogeneity, bounded support, compositional constraint, etc.).
  sample_description: "How many sources; types (human in vitro, animal in vivo, etc.)."
  notes_on_extraction: |
    - Summarize conversions; identify which sources are **lower bounds** (e.g., medium-only biomarkers) or **upper bounds** (stress/withdrawal).
    - State any steady-state logic explicitly (e.g., death ≈ division if population stable).
    - Provide one minimal MATLAB snippet that reproduces either the central value or the quantile→parameter mapping.

data_reliability: "OVERALL_EVIDENCE_GRADE"
extraction_confidence: "YOUR_CONFIDENCE_IN_SYNTHESIS"
key_limitations: ["EVIDENCE_GAPS", "DOMINANT_ASSUMPTIONS"]

sources:
  INCLUDED_SOURCE_KEYS:
    - PRIMARY_KEY_1
    - PRIMARY_KEY_2
  excluded_sources_and_reasons:
    - "KEY: reason (e.g., review-only; no quantitative rate)."

extracted_by: "YOUR_NAME"
extraction_date: "YYYY-MM-DD"
comments: "When to shift toward bounds (e.g., strong cytokine support vs. post-therapy clearance); avoid double-counting with other model terms."
```

---

## Search & Inclusion Rules (Concise)

- Use combinations of: parameter name, synonyms, units/time, cell type/tissue/disease, and assay names.
- Prioritize human; include animal/in vitro with explicit caveats and transfer rationale.
- Include assay datasheets/methods as secondary sources for stoichiometries (e.g., propeptide-to-collagen), molecular weights, kinetic conventions.

---

## Parameter→Assay Mapping & Conversions (Cookbook)

### General unit targets (customize per parameter):

- **First-order rates:** 1/day (default).
- **Binding kinetics:** kon (1/(M·s)), koff (1/s), KD (M).
- **Transport/clearance:** 1/day or mL/day as appropriate.
- **Concentrations:** nM (default).
- **Fractions/probabilities:** unitless in [0,1].

### Common conversions (provide a MATLAB snippet in each source):

- **% loss over Δt → first-order k:** `k = -ln(1 - f) / Δt`
- **Half-life → k:** `k = ln(2) / t_half`
- **Survival curve S(t) → constant hazard k:** `k ≈ -d(ln S)/dt` (use piecewise constant if needed)
- **Doubling time td → growth rate r:** `r = ln(2)/td`
- **kon/koff ↔ KD:** `KD = koff/kon`; check temperature/ionic strength; convert units carefully (M↔nM)
- **EC50/IC50:** clarify Hill form; convert to T50 or K consistent with model's saturation term
- **Biomarkers (e.g., PINP/PRO-C3):** use analyte MW and stoichiometry to the structural molecule; state assumptions
- **Hydroxyproline→collagen:** apply appropriate Hyp mass fraction; state the fraction and cite
- **From per-well/per-area to per-cell/day:** divide by cell count (or density×area×thickness) and duration

---

## Prior Family Recommendations (by parameter type)

### Rates, clearances, positive scales (k, λ, Vmax, Km, KD, EC50, time constants):
- **Default:** Lognormal (positivity + multiplicative heterogeneity)
- **Alternative:** Gamma when you have mean & CV or count-process reasoning

### Fractions/probabilities (0–1):
- **Beta** (or logit-normal if you prefer symmetry on logit scale)

### Hill coefficients / exponents (>0):
- **Lognormal** (often right-skewed across studies)

### Compositions (summing to 1 across categories, e.g., phenotype fractions):
- **Dirichlet**

### Additive noise / residuals:
- **Half-normal** or **half-Cauchy** on SD/variance components

### Quantile-to-parameter formulas (include in synthesis notes):

#### Lognormal from Q5/Q95:
```matlab
μ = (ln(q05)+ln(q95))/2 ; 
σ = (ln(q95)-ln(q05)) / (2*z) % with z=1.64485362695
```

#### Gamma (shape k, rate β) from mean m and CV:
```matlab
k = 1/CV^2 ; 
β = k/m
```

#### Beta (α, β) from mean p and total count s:
```matlab
α = p*s ; 
β = (1-p)*s % (choose s from prior strength or via matching quantiles)
```

---

## Quality & Consistency Safeguards

- Mirror the exact mathematical role in the ODEs; ensure units are consistent with that placement.
- Avoid double-counting processes represented elsewhere (e.g., baseline death vs. therapy-induced clearance terms).
- Flag context drift (e.g., serum starvation, cytokine withdrawal, cytotoxic treatment) and treat such data as bounds, not centers.
- For coupled parameters (e.g., KD = koff/kon, or EC50 vs. n), consider re-parameterizing priors (e.g., place priors on KD and kon, derive koff) and document dependency in notes.
- Explicitly state assumptions (steady state, death≈division, retention/turnover factors) and run a brief sensitivity note when a single assumption dominates.

---

## Citations

- Quote the **exact figure/table/passage** used and cite with authors + year + journal/DOI/PMID.
- If no direct or derivable data are found for a parameter, state:

> "No direct or derivable data found as of YYYY-MM-DD."

Then (i) propose a mechanistically adjacent proxy, (ii) produce transparent conversions, and (iii) widen the plausible range.

## Output Style

- **Only output YAML blocks** (no narrative report), in the order: all source-level YAMLs → synthesis YAML(s).
- Ensure the YAMLs are **valid and self-contained** (no external references to text outside the block).
- Keep **MATLAB snippets short and runnable**.
