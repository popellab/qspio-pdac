# QSPIO-PDAC Core Model Comprehensive Outline

## Overview

The QSPIO-PDAC (Quantitative Systems Pharmacology Immuno-Oncology for Pancreatic Ductal Adenocarcinoma) model is a comprehensive systems biology model implemented in MATLAB's SimBiology toolbox. It simulates cancer-immune system interactions, drug pharmacokinetics/pharmacodynamics, and therapeutic responses for immunotherapy and chemotherapy combinations.

## Model Architecture

### Core Structure

The model is built using a **modular architecture** with standardized interfaces, allowing flexible combination of biological components. Each module can be independently developed, tested, and integrated.

### Spatial Organization: Four-Compartment System

1. **V_C (Central/Blood Compartment)**
   - Drug distribution and systemic circulation
   - Naive immune cell reservoirs
   - Clearance and metabolism

2. **V_P (Peripheral Compartment)**
   - Tissue distribution of drugs and cells
   - Secondary immune cell populations

3. **V_T (Tumor Compartment)**
   - Primary tumor site with dynamic volume
   - Cancer-immune interactions
   - Local drug effects and immune infiltration

4. **V_LN (Lymph Node Compartment)**
   - Antigen presentation and immune activation
   - T cell priming and proliferation
   - Immune memory formation

### Dynamic Volume Calculation

The tumor compartment volume is **dynamically calculated** based on cellular content:
```matlab
V_T = ((C_x+C_total)*vol_cell + (CD8_exh+Th_exh+T_total)*vol_Tcell) / Ve_T
```
Where:
- `C_total`: Total cancer cells
- `C_x`: Dead cancer cells
- `T_total`: Total activated T cells
- `vol_cell`, `vol_Tcell`: Cell volumes
- `Ve_T`: Intracellular volume fraction

## Core Modules

### 1. Model Initialization (`simbio_init.m`)

**Purpose**: Creates the foundational SimBiology model structure

**Key Features**:
- Establishes four-compartment system
- Sets up dead cell clearance mechanisms
- Defines global parameters (cell volumes, time units)
- Initializes Hill functions for immune interactions
- Creates dynamic rules for tumor volume and cell totals

**Critical Components**:
- Dead cell species: `C_x`, `CD8_exh`, `Th_exh`
- Global parameters: `cell`, `day`, `vol_cell`, `vol_Tcell`
- Default Hill functions: `H_APC`, `H_mAPC`, `H_PD1_C1`, `H_CD28_APC`

### 2. Cancer Module (`cancer_module.m`)

**Purpose**: Models tumor growth dynamics and therapy resistance

**Growth Models**:
- **Logistic Growth**: `dC/dt = k_growth * C * (1 - C/C_max) - k_death * C`
- **Gompertzian Growth**: Alternative growth kinetic option

**Key Features**:
- Carrying capacity limitations (`C_max`)
- Therapy-induced death rates (`k_therapy`)
- Multiple cancer clone support
- Vascular interactions

**Parameters**:
- `k_*_growth`: Clone-specific growth rates
- `k_*_death`: Baseline death rates
- `k_*_therapy`: Treatment-induced death rates

### 3. Immune Cell Modules

#### T Effector Module (`Teff_module.m`)
**Purpose**: CD8+ T cell lifecycle and anti-tumor activity

**Cell States and Locations**:
- **Naive**: `nT` (Central, Peripheral, Lymph Node)
- **Activated**: `aT` (Lymph Node - priming site)
- **Effector**: `T` (All compartments - trafficking)

**Key Processes**:
- APC-mediated activation: `nT → aT` (requires antigen + costimulation)
- Proliferation: `aT → multiple aT` (IL-2 dependent)
- Differentiation: `aT → T` (mature effectors)
- Trafficking: Inter-compartmental migration
- Cytotoxicity: Direct cancer cell killing

**Critical Parameters**:
- `k_nCD8_act`: Activation rate by APCs
- `k_CD8_pro`: Proliferation rate (GVAX target)
- `k_CD8_death`: Death/exhaustion rate

#### T Regulatory Module (`Treg_module.m`)
**Purpose**: CD4+ Treg suppressive functions

**Mechanisms**:
- **Self-antigen recognition**: P0-specific activation
- **Immunosuppression**: Inhibits effector T cell function
- **Checkpoint interactions**: CTLA-4 mediated suppression

#### T Helper Module (`Th_module.m`)
**Purpose**: CD4+ helper T cell support functions

**Functions**:
- Cytokine production (IL-2, IFN-γ)
- APC activation enhancement
- Memory formation

#### APC Module (`APC_module.m`)
**Purpose**: Antigen presentation and immune priming

**Cell States**:
- **Naive APCs**: `APC` (immature, tissue-resident)
- **Mature APCs**: `mAPC` (activated, migrate to lymph nodes)

**Key Processes**:
- **Maturation**: `APC → mAPC` (cytokine-dependent, GVAX target)
- **Migration**: `V_T.mAPC → V_LN.mAPC`
- **Antigen presentation**: MHC-peptide complex display
- **T cell activation**: Provides signal 1 (antigen) + signal 2 (costimulation)

**Critical Parameters**:
- `k_APC_mat`: Maturation rate (enhanced by GVAX)
- `k_APC_mig`: Migration rate to lymph nodes
- `n_sites_APC`: Interaction capacity with T cells

### 4. Antigen Processing Module (`antigen_module.m`)

**Purpose**: Antigen uptake, processing, and presentation

**Antigen Types**:
- **P0**: Self-antigens (Treg recognition)
- **P1, P2, ...**: Tumor-associated antigens (TAAs)

**Compartments**:
- **V_e**: APC endosomal compartment (processing)
- **A_e**: Endosomal surface (MHC loading)
- **A_s**: APC surface (presentation to T cells)

**Processes**:
1. **Uptake**: Tumor antigens → APC endosomes
2. **Processing**: Protein degradation → peptides
3. **Loading**: Peptide-MHC complex formation
4. **Presentation**: Surface display for T cell recognition

### 5. Checkpoint Module (`checkpoint_module.m`)

**Purpose**: PD-1/PD-L1 and CTLA-4/CD80-86 immune checkpoint interactions

**Checkpoint Pathways**:

**PD-1/PD-L1 Axis**:
- **Inhibitory signals**: Reduces T cell activation and effector function
- **Complex formation**: PD1 + PDL1 ⟷ PD1_PDL1
- **Drug interference**: aPD1 (nivolumab) + PD1 ⟷ PD1_aPD1

**CTLA-4/CD28 Axis**:
- **Costimulatory signals**: CD28 + CD80/86 → T cell activation
- **Inhibitory competition**: CTLA4 + CD80/86 → T cell suppression
- **Drug interference**: aCTLA4 (ipilimumab) blocks CTLA4 binding

**Synapse Formation**:
- Creates virtual synaptic compartments between T cells and APCs/cancer cells
- Models spatial organization of receptor-ligand interactions
- Calculates Hill functions for downstream signaling

### 6. Pharmacokinetic Module (`pk_module.m`)

**Purpose**: Multi-compartment drug distribution and clearance

**Transport Processes**:
- **Diffusion**: `C ⟷ P`, `C ⟷ T`, `C ⟷ LN`
- **Convection**: `T → LN` (lymphatic drainage)
- **Clearance**: Central compartment elimination

**Drug Types Supported**:
- **Monoclonal antibodies**: Nivolumab, ipilimumab, atezolizumab
- **Small molecules**: Cabozantinib, entinostat
- **Chemotherapy**: Nab-paclitaxel
- **Immunomodulators**: GVAX vaccine

**Key Parameters**:
- `q_P`, `q_T`, `q_LN`: Inter-compartmental clearances
- `k_cl`: Central elimination rate
- `gamma_*`: Volume fractions for tissue distribution

### 7. GVAX Module (`gvax_module.m`)

**Purpose**: Cancer vaccine effects on immune system

**Mechanism**:
- **Two-compartment PK**: S1 (injection) → S2 (effective exposure)
- **APC enhancement**: Increases `k_APC_mat` via Emax model
- **T cell boost**: Increases `k_CD8_pro` via Emax model

**Pharmacodynamics**:
```
Enhancement = Emax * [GVAX] / ([GVAX] + EC50)
k_enhanced = k_base * (1 + Enhancement)
```

**Key Parameters**:
- `k_GVAX_transit`, `k_GVAX_clear`: PK parameters
- `Emax_GVAX_APC`, `EC50_GVAX_APC`: APC effect parameters
- `Emax_GVAX_Teff`, `EC50_GVAX_Teff`: T cell effect parameters

### 8. Specialized Modules

#### Macrophage Module (`macrophage_module.m`)
- M1/M2 polarization
- Cytokine production (IL-12, IL-10)
- Interaction with T cell activation

#### MDSC Module (`MDSC_module.m`)
- Myeloid-derived suppressor cells
- T cell suppression mechanisms
- Tumor microenvironment immunosuppression

#### Fibroblast Module (`fibroblast_module.m`)
- Cancer-associated fibroblasts (CAFs)
- Extracellular matrix effects
- Immune exclusion mechanisms

#### Phagocytosis Module (`phagocytosis_module.m`)
- Dead cell clearance
- Antigen release and uptake
- Immune activation from dying cells

## Model Integration and Interactions

### Cellular Interaction Networks

**Cancer-Immune Axis**:
1. **Tumor growth** produces antigens and damage signals
2. **APCs** uptake antigens and mature in response to danger signals
3. **Mature APCs** migrate to lymph nodes and prime T cells
4. **Activated T cells** proliferate and differentiate into effectors
5. **Effector T cells** traffic to tumors and eliminate cancer cells
6. **Regulatory mechanisms** (Tregs, checkpoints) modulate responses

**Drug Integration Points**:
- **Checkpoint inhibitors**: Block PD-1/PD-L1 and CTLA-4 pathways
- **GVAX vaccine**: Enhances APC maturation and T cell activation
- **Chemotherapy**: Direct tumor cell killing + immunogenic cell death
- **Targeted therapy**: Specific pathway inhibition (e.g., cabozantinib)

### Hill Function Framework

The model uses **Hill functions** to model cooperative binding and saturation kinetics:

```matlab
H_effect = n_sites * [Activator] / (n_sites * [Activator] + [Competitor] + baseline)
```

**Key Hill Functions**:
- `H_APC`: APC availability for T cell activation
- `H_mAPC`: Mature APC availability
- `H_PD1_*`: Checkpoint inhibition effects
- `H_CD28_*`: Costimulatory effects

### Rule-Based Dynamics

The model uses **algebraic rules** for dynamic calculations:

1. **Tumor Volume**: Calculated from total cellular content
2. **Cell Totals**: Summed across all clones/subtypes
3. **Hill Functions**: Updated based on current cell concentrations
4. **Enhancement Factors**: Drug effects on biological rates

## Analysis Framework

### Parameter Sensitivity Analysis (PSA)

**Workflow Components**:
1. **PSA_config**: Central configuration management
2. **PSA_generate_parameters**: Latin Hypercube Sampling for virtual patients
3. **PSA_simulate**: Batch simulation engine with intelligent caching
4. **PSA_postprocess**: Biomarker and endpoint calculation
5. **PSA_filter_patients**: Physiological plausibility filtering
6. **PSA_extract_outputs**: Sensitivity analysis output preparation

**Caching System**:
- **Seed-based reproducibility**: Same seed = identical results
- **Automatic cache management**: Transparent performance optimization
- **Project-specific storage**: Organized by analysis name
- **10-100x speedup** for repeated analyses

### Clinical Endpoints

**RECIST Response Criteria**:
- **Progressive Disease (PD)**: >20% tumor growth
- **Stable Disease (SD)**: -30% to +20% change
- **Partial Response (PR)**: >30% tumor reduction
- **Complete Response (CR)**: 100% tumor elimination

**Biomarker Analysis**:
- **T cell clonality**: Diversity measures
- **Immune ratios**: Effector/regulatory balance
- **Cytokine profiles**: Inflammatory vs. suppressive
- **Pharmacokinetic metrics**: Drug exposure and target engagement

### Visualization Tools

**Standard Plots**:
- **Waterfall plots**: Individual patient responses
- **Kaplan-Meier**: Progression-free survival
- **Box plots**: Population distribution analysis
- **Tornado plots**: Parameter sensitivity rankings
- **Heatmaps**: Correlation and sensitivity matrices

**Comprehensive Plotting**:
- **Multi-panel dashboards**: Complete system state visualization
- **Time course analysis**: Dynamic behavior over treatment period
- **Dose-response curves**: Therapeutic window analysis

## Model Validation and Applications

### Validation Approaches

1. **Literature benchmarking**: Parameters derived from experimental data
2. **Clinical correlation**: Calibration against trial outcomes  
3. **Sensitivity analysis**: Robustness to parameter uncertainty
4. **Biological plausibility**: Physiological constraint checking

### Research Applications

**Drug Development**:
- **Combination screening**: Optimal drug pairing identification
- **Dose optimization**: Therapeutic window determination
- **Schedule optimization**: Timing and sequencing effects
- **Biomarker identification**: Predictive marker discovery

**Clinical Translation**:
- **Patient stratification**: Responder vs. non-responder identification
- **Personalized dosing**: Individual patient optimization
- **Resistance mechanisms**: Failure mode analysis
- **Combination rationale**: Mechanistic combination design

### Cancer Types

The model has been **adapted and validated** for multiple cancer types:
- **PDAC**: Pancreatic ductal adenocarcinoma (current focus)
- **TNBC**: Triple-negative breast cancer
- **NSCLC**: Non-small cell lung cancer  
- **HCC**: Hepatocellular carcinoma
- **Melanoma**: Advanced melanoma

## Technical Implementation

### SimBiology Integration

**Model Structure**:
- **Species**: Cell populations and drug concentrations
- **Compartments**: Anatomical and functional spaces
- **Parameters**: Rate constants and system properties
- **Rules**: Dynamic calculations and relationships
- **Reactions**: Mass action and enzymatic processes

**Custom Units**:
- `cell`: Individual cells (mapped to 'molecule')
- `mU`: Milliunit concentrations (mapped to 'mole/liter')

### Computational Performance

**Optimization Strategies**:
- **Modular design**: Independent development and testing
- **Intelligent caching**: Automatic result storage and retrieval
- **Vectorized operations**: Efficient MATLAB computation
- **Parallel processing**: Multi-core simulation support

**Scalability**:
- **Virtual clinical trials**: 500-1000+ virtual patients
- **Parameter screening**: High-dimensional optimization
- **Real-time analysis**: Interactive exploration support

## File Organization

```
core/
├── model_compilation/          # Model initialization
│   ├── simbio_init.m          # Base model structure  
│   ├── schedule_dosing.m      # Drug administration
│   └── initial_conditions.m   # Starting conditions
├── modules/                   # Biological components
│   ├── cancer_module.m        # Tumor growth
│   ├── Teff_module.m         # CD8+ T cells
│   ├── checkpoint_module.m    # PD-1/CTLA-4 pathways
│   ├── gvax_module.m         # Cancer vaccine
│   └── pk_module.m           # Drug pharmacokinetics
├── postprocessing/           # Analysis framework
│   ├── PSA/                  # Parameter sensitivity analysis
│   └── utils/                # Analysis utilities
├── visualization/            # Plotting and graphics
└── parameter_management/     # Parameter handling
```

## Key Strengths and Innovations

1. **Modular Architecture**: Enables flexible model composition and testing
2. **Multi-scale Integration**: Connects molecular, cellular, and tissue levels
3. **Clinical Translation**: Direct connection to therapeutic outcomes
4. **Computational Efficiency**: Intelligent caching and optimization
5. **Mechanistic Foundation**: Biologically-grounded parameter derivation
6. **Validation Framework**: Systematic model verification approaches
7. **Extensibility**: Easy addition of new drugs, pathways, and cancer types

This comprehensive model provides a powerful platform for understanding cancer immunotherapy mechanisms, optimizing treatment strategies, and accelerating clinical translation of novel therapeutic approaches.