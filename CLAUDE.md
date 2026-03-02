# Claude Development Guide

This file contains instructions and context for Claude Code to help with development and maintenance of the QSPIO PDAC repository.

## Repository Overview

QSPIO PDAC is a quantitative systems pharmacology (QSP) modeling framework specifically designed for pancreatic ductal adenocarcinoma (PDAC) immunotherapy simulation and analysis. This repository extends the core QSPIO framework with PDAC-specific implementations, parameters, and analysis workflows. The codebase is MATLAB-based with SimBiology models.

## Key Commands

### Testing
```bash
# Run Python tests (use .venv)
.venv/bin/pytest tests/

# Run slow tests (includes MATLAB simulations)
.venv/bin/pytest tests/ -m slow
```

### Setup
```matlab
% Add paths and configure environment
startup
```

```bash
# Python environment (IMPORTANT: always use .venv for Python commands)
source .venv/bin/activate  # Activate virtual environment
# OR directly use: .venv/bin/python <script.py>
```

## Project Structure

- `core/` - Core MATLAB functionality (shared framework)
  - `modules/` - SimBiology model modules for different therapies (including GVAX)
  - `visualization/` - Plotting and analysis functions
  - `postprocessing/` - Analysis workflows
  - `model_compilation/` - Model compilation utilities
  - `utils/` - Helper functions
- `scripts/` - PDAC analysis scripts
  - PSA analysis scripts (PSA_script_PDAC.m, PSA_visualize_results.m, PSA_analyze_patients.m)
  - Model validation scripts (single_patient_validation.m)
  - Module testing scripts (test_*.m)
  - Main model file (immune_oncology_model_PDAC.m)
- `workflows/` - Python SBI/inference workflows
  - sbi_workflow.py - Single-scenario SBI workflow (with PRCC tier filtering)
  - multi_scenario_sbi_workflow.py - Multi-scenario SBI workflow
  - sequential_sbi_workflow.py - SNPE-C multi-round focused inference
  - hierarchical_sbi_workflow.py - Hierarchical SBI for virtual patient generation
  - prcc_sensitivity.py - PRCC sensitivity analysis (parameter ranking)
  - npe_capacity_sweep.py - NSF architecture search for NPE diagnostics
  - ablation_study.py - Noise vs parameter count ablation
- `parameters/` - PDAC-specific parameter files
- `scenarios/` - Scenario configurations
  - `priors/` - Prior distributions for different scenarios
  - `test_statistics/` - Observables for different treatment scenarios (legacy, provenance unverified)
  - `calibration_targets/` - Calibration target input CSVs for `maple` extraction
  - YAML files defining treatment scenarios
- `batch_jobs/` - SSH cluster processing workflows
- `metadata/` - Reusable utilities for metadata and workflows
  - `qualitative_bounds.py` - Pydantic model, loader, provenance validation (DOI/PMID), and snapshot bounds checker for qualitative bounds
  - Python utilities for SBI workflows
  - MATLAB utilities for parameter management
  - Prior generation and loading functions
- `notes/` - Working notes and planning documents
- `presentations/` - Marp markdown slides (build with `npx @marp-team/marp-cli --no-stdin`)
- `tests/` - Python test suite (pytest)
- `startup.m` - MATLAB environment setup

## Common Development Tasks

### PDAC-Specific Model Development
1. Modify PDAC parameters in `parameters/`
2. Update PDAC model configuration in `scripts/immune_oncology_model_PDAC.m`
3. Test changes with `scripts/single_patient_validation.m`
4. Run population analysis with `scripts/PSA_script_PDAC.m`

### Adding New Therapy Modules
1. Create new module in `core/modules/`
2. Update `core/modules/gvax_module.m` for PDAC-specific implementations
3. Follow existing module naming conventions
4. Add appropriate tests in `scripts/test_*.m`
5. Document mechanism in `notes/mechanism_changelog.md`

### Adding New Mechanistic Modules
When adding new biological mechanisms (e.g., chemokine pathways, cell recruitment):
1. Create module in `core/modules/` (e.g., `CCL5_Treg_module.m`)
2. Add parameters to `parameters/parameters_PDAC.m` with `.derivedFrom = {}`
3. Add module call in `scripts/immune_oncology_model_PDAC.m`
4. Add parameters to priors CSV if they should be varied in SBI
5. Document in `notes/mechanism_changelog.md` with literature references

### Extending PDAC Analysis
- Add visualization functions in `core/visualization/`
- Implement PDAC-specific analysis scripts in `scripts/PSA_*.m`
- Create utility functions in `core/utils/`
- Update batch processing workflows in `batch_jobs/`

### Visualization and Analysis
- Core plotting functions in `core/visualization/`
- PDAC-specific visualizations in `scripts/PSA_visualize_results.m`
- Patient trajectory analysis in `scripts/PSA_analyze_patients.m`
- RECIST response evaluation tools
- Survival analysis capabilities

## Development Guidelines

### Code Style
- Follow existing MATLAB conventions
- Use descriptive function and variable names
- Maintain modular architecture for project extension
- Design for reusability across cancer types

### Testing
- Run `pytest tests/` before committing changes
- Test module integration with core framework
- Verify compatibility with existing modules

### Module Design
- Create self-contained therapy modules
- Design for PDAC-specific tumor microenvironment
- Document module interfaces and dependencies
- Ensure compatibility with existing PDAC parameters

### Module Assembly Caveats
The macrophage module (`macrophage_module.m`) modifies reactions from earlier modules at assembly time:
- **Appends** `*H_IL10` to Treg-mediated CD8 exhaustion reaction rate
- Creates IL-12, IL-10, IFNg species and Hill functions used by APC_module's maturation formula

The APC module (`APC_module.m`) splits dendritic cells into two subtypes: **cDC1** (BATF3+, cross-presenting, primes CD8 via MHC-I) and **cDC2** (IRF4+, MHC-II presenting, primes CD4 Th/Treg). Species: `cDC1`, `cDC2`, `mcDC1`, `mcDC2` in both V_T and V_LN (8 total). Homeostatic densities are **independently parameterized** per subtype and compartment (`APC0_cDC1_T`, `APC0_cDC2_T`, `APC0_cDC1_LN`, `APC0_cDC2_LN`) — the old `f_cDC1 × APC0_T` parameterization was replaced because the locked ratio prevented SBI from matching both densities simultaneously (LOO D² dominated by the cDC1/cDC2 pair). Hill function routing: `H_mAPC` uses `V_LN.mcDC1` (CD8 priming), `H_APC` and `H_APCh` use `V_LN.mcDC2` (Treg/Th priming). cDC1 recruitment is boosted by `H_XCL1_cDC1` (forward reference from `simbio_init.m`, set by `NK_module.m`). GVAX-matured APCs route to `V_LN.mcDC2` (GM-CSF recruits cDC2/moDCs). Aggregate alias rules (`APC_total_T`, `mAPC_total_T`, `mAPC_total_LN`) sum subtypes for backward compatibility. IL-12 secretion uses `V_T.mcDC1` (not total mAPC). Antigen uptake uses `APC_total_T` (all immature DCs).

APC maturation logic (DAMP+IL-12 OR, IL-10+TGFb inhibition) is self-contained in `APC_module.m` with subtype-specific rates (`k_APC_mat_cDC1`, `k_APC_mat_cDC2`). The macrophage module provides the cytokine Hill functions (`H_IL12`, `H_IL10`) that appear in both cDC1 and cDC2 maturation rate expressions, but does not modify them.

The APC module creates `H_ECM_APC_mig` (ECM inhibition of APC migration/recruitment) which depends on `ECM_level` and `ECM_50_APC_mig` from `fibroblast_module_enhanced.m`. Since APC_module is called before fibroblast_module_enhanced in model assembly, these are forward references resolved at simulation time by SimBiology.

The fibroblast module (`fibroblast_module_enhanced.m`) manages three CAF subtypes: `iCAF` (inflammatory, secretes IL-6/CCL5), `myCAF` (myofibroblastic, secretes ECM/CXCL12/TGFb/VEGF), and `apCAF` (antigen-presenting, sequesters P1 and induces Tregs). The old single `aPSC` species no longer exists. CCL5 secretion by CAFs is handled in the fibroblast module (not CCL5_Treg_module).

The NK module (`NK_module.m`) adds antigen-independent innate killing of tumor cells. NK function is suppressed by IL-10, TGFb, and MDSCs, and enhanced by IL-12 (`H_IL12_NK`). NK-derived IFNg feeds into existing M2→M1 polarization. NK cells also secrete XCL1 (`V_T.XCL1`), which boosts cDC1 recruitment via `H_XCL1_cDC1` (overwrites simbio_init default). IL-12 enhancement of NK killing, IFNg, and XCL1 secretion closes the innate amplification loop: NK → XCL1 → cDC1 → IL-12 → NK activation. Assembly order: after macrophage_module, before hypoxia_module. Uses `H_CXCL12_Texcl` (forward reference from fibroblast_module) and `H_MDSC` (from MDSC_module). Updates Rule 1 (tumor volume) and Rule 5 (antigen release rate).

The hypoxia module (`hypoxia_module.m`) modifies the M1→M2 polarization reaction at assembly time, appending `*(1-HIF)` to the OR logic (same string-replacement pattern as macrophage_module). It also adds `pO2` and `HIF` as algebraic parameters (repeated assignment rules, not ODE species) and forward-references `aPSC_total` from `fibroblast_module_enhanced.m`. Assembly order: after macrophage_module, before fibroblast_module_enhanced.

The metabolism module (`metabolism_module.m`) adds glucose depletion and lactate accumulation. Glucose (`glc`) is a QSS algebraic parameter (same `repeatedAssignment` pattern as `pO2`), not an ODE species. Lactate (`V_T.lactate`) is an ODE species with HIF-amplified, glucose-dependent production (`k_lac_Csec * C_total * glc / glc_normal * (1 + f_HIF_glycolysis * HIF)`). Lactate clearance scales with vascular quality (`* pO2 / pO2_normal`), so clearance decreases as tumor becomes more hypovascular during progression. At assembly time, the module appends `* H_glc_Teff * (1-H_lac_Teff)` to the `k_C_Tcell_eff` rule (T cell killing impairment) and to CD8/Th IFNg secretion reactions, appends `*(1-H_lac_M2)` to the M1→M2 polarization OR logic (after `*(1-HIF)`), and appends `*(1-H_lac_Teff)` to NK killing and NK IFNg secretion reactions. Assembly order: after hypoxia_module and NK_module, before fibroblast_module_enhanced. Reuses `VEGF_norm_50` from hypoxia_module. Forward-references `aPSC_total` from fibroblast_module_enhanced.

The chemotaxis module (`chemotaxis_module.m`) adds IFNg-driven CXCL9/10 production and CXCR3-mediated recruitment of CD8 T cells, Th1 cells, and NK cells. Species: `V_T.CXCL9` (lumped CXCR3 ligands). CXCL9 production depends on IFNg via `H_IFNg_CXCL9` and is secreted by tumor cells, M1 macrophages, and mcDC1s. T cell, Th1, and NK recruitment reactions are additive (separate from baseline `q_CD8_T_in`, `q_Treg_T_in` for Th, and `k_NK_rec`), modulated by `H_CXCL9_Trec` and opposed by `H_CXCL12_Texcl`. Tregs are NOT recruited via CXCR3 (they lack the receptor; Treg recruitment uses CCL5/CCR5). **Important**: The CXCR3 CD8 recruitment reaction uses species name `CD8` (not `T`) since Teff_module renames `T` to `CD8` before this module runs; Th1 recruitment uses `Th` (post-rename by Th_module). No assembly-time modifications — all reactions are purely additive. Assembly order: after metabolism_module, before fibroblast_module_enhanced. Uses `Mac_M1`, `mcDC1` (from macrophage/APC modules), `NK`/`NK_P_steady` (from NK_module), `Th` (from Th_module), and `H_CXCL12_Texcl` (forward reference from fibroblast_module_enhanced).

The angiogenic factor species is named `VEGF` (renamed from the legacy `c_vas`). Rate constant parameter names (`k_vas_Csec`, `k_vas_deg`, `k_vas_Msec`, `k_vas_myCAF_sec`) retain the `vas` prefix for continuity.

The antigen release function (`antigen_rate.m`) searches for killing reactions by string-matching parameter names in reaction rates. If killing parameters are renamed, the search string must be updated or the killing-dependent antigen release term silently evaluates to zero.

**Scenario YAML requirements**: All scenario YAMLs that simulate from diagnosis must include `initialization_function: 'evolve_to_diagnosis'` in their `sim_config` section. Without this, `batch_worker.m` starts from default initial conditions (C1=1 cell) instead of diagnosis state, producing near-zero values. The `evolve_to_diagnosis` function evolves the model from healthy state to a target tumor diameter (extracted from the variant's `initial_tumour_diameter` parameter).

**Test statistics function signature**: All test statistics in `scenarios/test_statistics/*.csv` must use the 3-argument Pint-aware signature: `compute_test_statistic(time, species_dict, ureg)`. The `species_dict` values are Pint Quantities with units from `batch_jobs/input_data/species_units.json`. Functions returning dimensionless values should return `value * ureg.dimensionless`. The old 2-argument signature `(time, species_dict)` without Pint will silently produce NaN.

See `notes/model_additions_ranked.md` (Implementation Audit section) for full details.

See `notes/calibration_strategy.md` for calibration workflow, target coverage analysis, and priority targets to add.

## PDAC Model Integration

### Running PDAC Analysis
```matlab
% Full population analysis (50 patients)
run scripts/PSA_script_PDAC

% Single patient validation
run scripts/single_patient_validation

% Create comprehensive visualizations
run scripts/PSA_visualize_results

% Analyze individual patient trajectories
run scripts/PSA_analyze_patients
```

### PDAC Module Types
- **Therapy modules**: GVAX, checkpoint inhibitors for PDAC
- **Visualization modules**: PDAC-specific plotting and analysis functions
- **Parameter modules**: PDAC-specific parameter distributions
- **Batch processing**: SSH cluster integration for large-scale analysis

## Useful File Patterns

### PDAC Analysis Scripts
- `scripts/PSA_*.m` - PDAC population analysis scripts
- `scripts/test_*.m` - PDAC module testing scripts
- `scripts/single_patient_validation.m` - Individual patient validation
- `scripts/immune_oncology_model_PDAC.m` - Main PDAC model file
- `scripts/debug_*.m` - Debugging and visualization scripts

### Therapy Modules
- `core/modules/*_module.m` - Therapy-specific modules (GVAX, checkpoint inhibitors, etc.)

### Python Workflows
- `workflows/sbi_workflow.py` - Single-scenario SBI workflow (with PRCC tier filtering)
- `workflows/multi_scenario_sbi_workflow.py` - Multi-scenario SBI workflow
- `workflows/sequential_sbi_workflow.py` - SNPE-C multi-round focused inference
- `workflows/hierarchical_sbi_workflow.py` - Hierarchical SBI (infer population μ + ω)
- `workflows/prcc_sensitivity.py` - PRCC sensitivity analysis → `results/prcc_sensitivity/`
- `workflows/npe_capacity_sweep.py` - NSF architecture search → `figures/npe_capacity_sweep/`
- `workflows/ablation_study.py` - Noise vs parameter count ablation

### Configuration Files
- `parameters/*.m` - PDAC parameter files
- `scenarios/pdac_priors.csv` - Prior distributions for SBI with parameter-specific σ values
- `scenarios/priors/*.csv` - Scenario-specific prior distributions
- `scenarios/test_statistics/*.csv` - Observables for different scenarios (legacy, provenance unverified — being replaced by calibration targets)
  - `baseline_no_treatment.csv` - 31 baseline TME metrics at diagnosis (day 0)
  - `gvax_nivo_neoadjuvant_zheng2022.csv` - 6 GVAX+nivo endpoints at day 21 (Zheng 2022)
  - `clinical_outcomes.csv` - 15 clinical endpoints over 90 days (RECIST, PFS, biomarkers)
- `scenarios/calibration_targets/pdac_calibration_targets.csv` - Main calibration target input CSV for `qsp-extract` (42 targets: cell densities, ratios, stromal, metabolic, clinical)
- `scenarios/calibration_targets/pdac_cytokine_chemokine_targets.csv` - Deferred cytokine/chemokine targets (12 targets) with notes on submodel feasibility; extract after sensitivity analysis identifies which matter
- `scenarios/qualitative_bounds.yaml` - 30 literature-backed structural bounds on TME observables (with required `evidence_snippet` verbatim quotes and DOI/PMID provenance)
- `scenarios/*.yaml` - Treatment scenario configurations
  - `baseline_no_treatment.yaml` - Diagnosis snapshot (stop_time=1, evolve_to_diagnosis)
  - `gvax_nivo_neoadjuvant_zheng2022.yaml` - Neoadjuvant GVAX+nivo (stop_time=21, evolve_to_diagnosis)
  - `clinical_progression.yaml` - 90-day progression for clinical outcome calibration
- `batch_jobs/input_data/species_units.json` - Species-to-unit mapping for Pint conversions in test statistics

### Core Framework Files
- `PSA_*.m` - Analysis functions in `core/postprocessing/` and `core/visualization/`
- `*_plot*.m` - Visualization functions in `core/visualization/`
- `simbio_*.m` - Model compilation utilities
- `startup.m` - Environment configuration
- Functions in `core/utils/` - General utilities

## PDAC-Specific Workflows

### Parameter Sensitivity Analysis
1. Configure parameters in `parameters/PSA_param_in_PDAC.m`
2. Run analysis with `scripts/PSA_script_PDAC.m`
3. Visualize results with `scripts/PSA_visualize_results.m`
4. Analyze patient trajectories with `scripts/PSA_analyze_patients.m`

### Batch Processing
- SSH cluster integration in `batch_jobs/`
- Input chunking for parallel processing
- Job script generation and management
- Output aggregation and analysis

### Simulation-Based Inference (SBI)
1. Generate prior distributions: `python metadata/generate_sbi_priors.py`
2. Configure workflow in `workflows/sbi_workflow.py` or `workflows/multi_scenario_sbi_workflow.py`
3. Run SBI training: `python workflows/sbi_workflow.py`
4. Uses `metadata/qsp_simulator.py` to interface Python SBI with MATLAB QSP models
5. Leverages `metadata/run_sbi_prior_simulations.m` for batch simulation execution

**PRCC tier filtering**: `sbi_workflow.py` supports PRCC-based parameter subsetting via `PRCC_TIER` config (1=top 30, 2=top 70, 3=all 112 significant, None=all 194). PRCC rankings from `results/prcc_sensitivity/aggregate_parameter_ranking.csv` (generated by `workflows/prcc_sensitivity.py`). The simulator still runs with all parameters from the pool — theta columns are subsetted for NPE training, and posterior predictive simulations embed the subset back into the full parameter space (non-selected params filled from prior). An NPE capacity sweep (`workflows/npe_capacity_sweep.py`) showed R² is flat across 15× NN capacity range, confirming the bottleneck is parameter degeneracy (correlated effects on shared observables), not network expressivity.

**Observation noise injection**: The SBI workflow adds per-observable measurement noise to training data via `add_observation_noise()` (from `qsp-sbi`). For each observable, the function auto-selects lognormal (multiplicative) or Gaussian (additive) noise based on CI95 asymmetry from calibration target YAMLs. This teaches the NPE that observations are noisy measurements, so targets with wide CIs constrain posteriors less than precise ones. Noise is only applied to training data; test data and coverage checks use raw simulator outputs.

### Calibration Targets
Calibration targets are extracted via `maple` with full provenance (DOI, value_snippet, experimental context). Two types:
- **CalibrationTarget**: Full-model observables (IHC densities, cytokine concentrations, clinical outcomes)
- **IsolatedSystemTarget**: Submodel-based targets from in vitro/ex vivo experiments constraining individual parameters

**Target input CSVs:** Two CSVs in `scenarios/calibration_targets/`, split by mapping feasibility:
- `pdac_calibration_targets.csv` — Main targets (42 rows) with clean model mappings: cell densities, ratios/fractions, stromal metrics, metabolites, and clinical outcomes. These map directly to model species counts, ratios, or population-level response rates.
- `pdac_cytokine_chemokine_targets.csv` — Deferred targets (12 rows) for cytokines/chemokines (CCL2, TGFb, IFNg, IL-10, IL-6, IL-12, VEGF, arginase, CXCL9, CXCL12, CCL5). These share a common mapping challenge: published data is typically IHC scores or RNA expression rather than the absolute nM concentrations the model uses. They are candidates for `IsolatedSystemTarget` extraction (submodel-based, constraining production/degradation rate parameters) once sensitivity analysis identifies which cytokine parameters drive clinically relevant outputs. Until then, cytokine axes are constrained indirectly through the cell density and ratio targets in the main CSV.

**Extraction workflow:**
1. Edit the appropriate CSV in `scenarios/calibration_targets/` to add/modify targets
2. Run `qsp-extract` from `maple` with `--output-dir` pointing to this repo
3. Review extracted YAMLs in `to-review/` for provenance (DOI validity, snippet fidelity, observable mapping correctness, denominator audit)
4. Approved targets are moved to `calibration_targets/` for SBI calibration

**Manual targets from qualitative bounds:** 8 calibration targets in `calibration_targets/baseline_no_treatment/` were manually created from qualitative bounds sources (tagged `from-qualitative-bound`). These use the same `CalibrationTarget` schema but have `extraction_method: manual` and derive distributions from reported mean±SD or median(IQR). See `notes/qual_bounds_to_cal_targets_progress.md` for provenance details.

**Validator gotcha — keep inputs in paper units:** The `CalibrationTarget` validator checks that each input's `value` appears in its `value_snippet`. When unit conversion is needed (e.g., nmol/mg → µM, mm → cm), keep inputs in original paper units and convert in `distribution_code`. Otherwise validation fails because the converted value doesn't match the snippet.

**Legacy test statistics:** The CSVs in `scenarios/test_statistics/` have unverified provenance and are being replaced by properly extracted calibration targets. They can serve as rough cross-checks but should not be trusted as ground truth.

See `notes/calibration_strategy.md` for the full calibration workflow (target extraction → sensitivity screening → modular SBI → joint refinement → validation).

**YAML Schema:**
- `parameters`: Root-level field listing QSP model parameters constrained by this target
- `submodel`: Optional ODE specification for submodel-based calibration
- `empirical_data`: Observed data with median, CI95, units

**Two calibration modes:**
1. **Submodel mode** (`submodel.code` present): ODE-based calibration where parameters influence simulated dynamics
2. **Direct mode** (no `submodel.code`): Empirical data directly constrains parameter values (e.g., EC50 measurements)

### Qualitative Bounds

Qualitative bounds (`scenarios/qualitative_bounds.yaml`) encode literature-backed thresholds and ranges that the model must satisfy structurally. These are "sanity checks" — if the model violates any, no amount of SBI calibration will fix it.

**Schema** (`metadata/qualitative_bounds.py`):
- `bound_id`: Unique identifier (e.g., `cd8_exhaustion_fraction_min_diagnosis`)
- `lower`/`upper`: Inclusive bounds (at least one required)
- `units`: Pint-parseable (e.g., `mmHg`, `dimensionless`, `uM`)
- `rationale`: Why this value/range was chosen
- `evidence_snippet`: Required verbatim quote from source supporting the threshold
- `pmid`: PubMed ID (fallback when DOI is null for pre-DOI-era journals)
- `primary_data_source`: Source provenance (same schema as calibration targets)
- `category`: One of `baseline_tme`, `clinical_range`, `cell_composition`, `temporal_dynamics`, `treatment_response`, `qss_consistency`

**Provenance validation** (`validate_provenance()`): DOI-first via CrossRef, PMID-fallback via NCBI E-utilities, warning if neither. Checks year and first-author fuzzy match.

**Snapshot bounds checker** (`check_snapshot_bounds()`, `is_valid_snapshot()`, `filter_valid_snapshots()`): 20 of 30 bounds can be evaluated from a single species dict (endpoint values at diagnosis). The `SNAPSHOT_OBSERVABLES` registry maps `bound_id` → compute function. The remaining 10 bounds require temporal/perturbation/QSS data and are only checked in the MATLAB-driven test suite. These snapshot checker functions are primarily used in tests for structural model validation during development; the same literature evidence may also be expressed as calibration targets for SBI.

**Testing**:
- `tests/test_qualitative_bounds.py` — 45 tests: 8 fast schema + 11 snapshot checker + 22 DOI + 4 PMID validation
- `tests/scenarios/test_qualitative_behaviors.py` — 124 tests: behavior tests pull thresholds from the YAML (not hardcoded) via `load_bounds()`, plus 3 snapshot checker regression tests

**Current coverage**: 30 bounds across 6 categories, all with evidence snippets and provenance.

### Simulation Pooling for SBI/BayesFlow

The repository implements simulation pooling to accumulate and reuse expensive QSP simulations across training runs. Simulations are organized into pools based on model configuration (priors, observables, model version) rather than specific batch parameters.

#### Architecture

```
cache/sbi_simulations/
└── {model_version}_{config_hash}/
    ├── manifest.json          # Pool metadata + batch registry
    ├── batch_YYYYMMDD_HHMMSS_Nsims_seedN.mat
    └── ...
```

#### Model Versioning

Version your models using **descriptive names** and bump version when configuration changes:

```python
# In bayesflow_workflow.py or sbi_workflow.py
MODEL_VERSION = 'baseline_gvax'  # Descriptive version name
MODEL_DESCRIPTION = 'PDAC baseline: 8 params, 12 observables, GVAX therapy'
NUM_TOTAL_SIMULATIONS = 5000  # Will accumulate/reuse from pool
```

**When to bump MODEL_VERSION:**
- ✅ Priors change (parameter ranges, distributions)
- ✅ Test statistics change (new/removed observables)
- ✅ Model equations change (affects simulation outputs)
- ✅ Therapy modules change (dosing, mechanisms)

**Don't bump for:**
- ❌ Visualization/plotting changes
- ❌ Analysis code changes
- ❌ Documentation updates
- ❌ Comments, formatting
- ❌ Bug fixes that don't affect outputs

#### Usage Examples

**Running workflows:**
```bash
# First run: generates 2000 new simulations
python workflows/sbi_workflow.py

# Second run with same version: reuses all 2000 simulations
python workflows/sbi_workflow.py

# Third run requesting more: reuses 2000, generates 3000 new
# (Edit NUM_TOTAL_SIMULATIONS = 5000 first)
python workflows/sbi_workflow.py
```

#### How It Works

1. **Configuration Hashing**: Pools are identified by hash of priors CSV content, test stats CSV content, model script, and model version
2. **Batch Accumulation**: Each simulation run adds a new batch to the pool
3. **Automatic Reuse**: When requesting N simulations, the system:
   - Checks pool for available simulations
   - If enough exist, loads from pool (no MATLAB execution)
   - If not enough, runs only the additional simulations needed
   - Adds new batch to pool for future reuse
4. **Random Sampling**: If pool has more simulations than requested, randomly samples subset

#### Benefits

- **Efficiency**: Reuse expensive simulations across runs
- **Flexibility**: Change NUM_TOTAL_SIMULATIONS or SEED without invalidating cache
- **Iteration**: Accumulate simulations over multiple runs
- **Transparency**: Manifest tracks all batches with metadata
- **Self-Documenting**: Pool names include version and config hash

#### Implementation Files

- `metadata/simulation/simulation_pool.py` - Core pool management class
- `metadata/simulation/qsp_simulator.py` - Simulator with pool integration
- `workflows/sbi_workflow.py` - Single-scenario SBI workflow with pooling
- `workflows/multi_scenario_sbi_workflow.py` - Multi-scenario SBI workflow with pooling

**Posterior predictive caching**: `simulate_with_parameters()` also caches results in suffix pools keyed by a hash of the theta matrix (`posterior_predictive_{hash}`). Repeated calls with the same posterior draws hit the cache instantly, avoiding redundant MATLAB runs during iterative development.