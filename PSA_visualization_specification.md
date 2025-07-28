# PSA Visualization Specification

## Overview
This specification defines a comprehensive set of visualizations for Parameter Sensitivity Analysis (PSA) results in the QSPIO-PDAC model. The goal is to create publication-ready, informative visualizations that help researchers understand parameter sensitivity, patient heterogeneity, and clinical outcomes.

## Design Principles

### 1. **Clarity & Interpretability**
- Clear axis labels with proper units
- Informative titles and legends
- Color schemes that are colorblind-friendly
- Statistical significance indicators where applicable

### 2. **Publication Quality**
- Vector graphics output (SVG/EPS)
- Consistent typography and sizing
- Professional color palettes
- Proper figure dimensions for journals

### 3. **Interactive Elements** (Future)
- Hover tooltips for data points
- Zoomable plots for detailed exploration
- Parameter filtering controls

## Core Visualization Types

### 1. **Sensitivity Analysis Visualizations**

#### A. **Enhanced PRCC Heatmap**
**Purpose**: Show parameter sensitivity across multiple outputs
**Improvements over existing**:
- Enhanced `PSA_PRCC.m` with better color schemes
- Statistical significance indicators (p-values)
- Hierarchical clustering of parameters and outputs
- Annotations for strong correlations (|PRCC| > 0.3)

**Features**:
- Diverging color map (red-white-blue)
- Parameter names on y-axis, outputs on x-axis
- Color intensity represents correlation strength
- Stars/symbols for significance levels

#### B. **Parameter Ranking Plots**
**Purpose**: Rank parameters by influence on key outcomes
**New visualization**:
- Horizontal bar charts showing absolute PRCC values
- Separate plots for different outcomes (tumor size, PFS, etc.)
- Color coding by parameter category (kinetic rates, initial conditions, etc.)

#### C. **Tornado Plots**
**Purpose**: Show parameter impact range on single outcome
**New visualization**:
- Parameters sorted by influence magnitude
- Horizontal bars showing output range when parameter varies
- Baseline value marked with vertical line

### 2. **Patient Population Visualizations**

#### D. **Enhanced Waterfall Plots**
**Purpose**: Show treatment response heterogeneity
**Improvements over existing `PSA_plot_Waterfall.m`**:
- Color coding by response category (CR, PR, SD, PD)
- Parameter overlay options (size, shape, color)
- Statistical annotations (median, percentiles)
- Response threshold lines (RECIST criteria)

#### E. **Response Correlation Matrix**
**Purpose**: Show relationships between clinical endpoints
**New visualization**:
- Scatter plot matrix of key outputs
- Correlation coefficients displayed
- Response category color coding
- Marginal histograms

#### F. **Patient Stratification Plots**
**Purpose**: Identify patient subgroups
**Enhanced from `PSA_tSNE.m`**:
- t-SNE with better parameter selection
- UMAP as alternative dimensionality reduction
- Overlay clinical outcomes on embeddings
- Cluster identification and characterization

### 3. **Clinical Outcome Visualizations**

#### G. **Enhanced Kaplan-Meier Plots**
**Purpose**: Survival analysis with parameter stratification
**Improvements over existing `PSA_plot_KaplanMeier.m`**:
- Parameter-based stratification (high/low groups)
- Confidence intervals
- Log-rank test p-values
- Risk tables below plots
- Number at risk annotations

#### H. **Dose-Response Surfaces**
**Purpose**: Show 2-parameter interactions
**New visualization**:
- 3D surface plots or contour maps
- Key parameter pairs vs. outcomes
- Optimal parameter regions highlighted

#### I. **Time Series Ensemble Plots**
**Purpose**: Show population trajectory spread
**New visualization**:
- Mean ± percentile bands for key species
- Individual trajectory overlays (subset)
- Parameter-stratified comparisons
- Critical time points marked

### 4. **Diagnostic & Quality Control**

#### J. **Parameter Distribution Plots**
**Purpose**: Verify sampling quality
**New visualization**:
- Marginal distributions vs. target distributions
- Parameter correlation checks
- Coverage diagnostics for Latin Hypercube Sampling

#### K. **Model Convergence Plots**
**Purpose**: Assess simulation quality
**New visualization**:
- Failed simulation tracking
- Convergence metrics over time
- Solver performance statistics

## Implementation Plan

### Phase 1: Core Sensitivity Visualizations
1. **Enhanced PRCC Heatmap** (`PSA_plot_sensitivity_heatmap.m`)
2. **Parameter Ranking Plots** (`PSA_plot_parameter_ranking.m`)
3. **Tornado Plots** (`PSA_plot_tornado.m`)

### Phase 2: Population Analysis
1. **Enhanced Waterfall Plots** (`PSA_plot_waterfall_enhanced.m`)
2. **Response Correlation Matrix** (`PSA_plot_response_correlation.m`)
3. **Patient Stratification** (`PSA_plot_patient_stratification.m`)

### Phase 3: Clinical Outcomes
1. **Enhanced Kaplan-Meier** (`PSA_plot_kaplan_meier_enhanced.m`)
2. **Dose-Response Surfaces** (`PSA_plot_dose_response.m`)
3. **Time Series Ensembles** (`PSA_plot_timeseries_ensemble.m`)

### Phase 4: Quality Control
1. **Parameter Diagnostics** (`PSA_plot_parameter_diagnostics.m`)
2. **Model Convergence** (`PSA_plot_convergence_diagnostics.m`)

## Technical Requirements

### Dependencies
- MATLAB Statistics and Machine Learning Toolbox
- SimBiology Toolbox
- (Optional) MATLAB Mapping Toolbox for advanced colormaps

### Function Interface
All visualization functions should follow this pattern:
```matlab
function fig_handles = PSA_plot_[name](results, params_in, config, varargin)
% Inputs:
%   results   - PSA results structure from PSA_extract_outputs
%   params_in - Parameter structure from PSA_generate_parameters  
%   config    - PSA configuration from PSA_config
%   varargin  - Optional name-value pairs for customization
% 
% Outputs:
%   fig_handles - Array of figure handles for saving/manipulation
```

### Configuration Options
Each plot should support:
- `'SavePath'` - Directory for saving figures
- `'Format'` - Output format ('png', 'svg', 'eps')
- `'ColorScheme'` - Color palette selection
- `'FontSize'` - Text sizing
- `'FigureSize'` - Dimensions for publication

### Integration with PSA Workflow
- Add `PSA_visualize.m` master function to generate all plots
- Integrate with existing `PSA_script_PDAC_GVAX.m` workflow
- Automatic figure saving with descriptive filenames

## Success Metrics
- All visualizations render without errors on test dataset
- Figures meet journal quality standards (300 DPI, proper sizing)
- Code passes existing test framework
- Documentation includes usage examples
- Performance: Generate all plots in <5 minutes for 500-patient cohort

## Future Enhancements
- Interactive web-based dashboard using MATLAB Web Apps
- Integration with external tools (R Shiny, Python Plotly)  
- Automated report generation with key findings
- Machine learning-based pattern detection in parameter space