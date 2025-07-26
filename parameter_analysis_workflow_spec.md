# Parameter Analysis Workflow Specification

## Overview

This specification outlines a comprehensive workflow for understanding, analyzing, and managing parameters in the QSPIO-PDAC model. The goal is to provide new users with intuitive tools to explore parameter reliability, uncertainty, and biological significance across different cancer contexts.

## Current Parameter Structure

The model currently uses a structured YAML-based parameter system:
- **Base parameters**: `parameters/base/PARAM_NAME/SOURCE.yaml` - Core biological parameters
- **Cancer-specific**: `parameters/PDAC/` (and future cancer types) - Disease-specific overrides
- **Metadata**: Rich annotation including uncertainty, measurement methods, reliability scores

## Proposed Workflow Components

### 1. Parameter Discovery & Exploration

**Goal**: Help users understand what parameters exist and their biological roles

**Implementation**: Simple React web application (see `simple_parameter_browser_spec.md`)

**Features**:
- **Parameter Browser**: Clean two-panel interface with:
  - Left panel: Searchable parameter list with reliability stars
  - Right panel: Detailed parameter information and metadata
  - Real-time search by parameter name and definition
  - Filter by reliability level (High/Medium/Low)
- **Parameter Details**: For each parameter show:
  - Value with units and definition
  - Reliability scores (data quality + extraction confidence)  
  - Source citation with DOI links
  - Mathematical role and measurement context
  - Key limitations and caveats
- **Technology**: React + TypeScript, client-side JSON data, no backend required

### 2. Uncertainty & Reliability Analysis

**Goal**: Quantify and visualize parameter confidence levels

**Implementation**: Multiple scoring methods with different use cases (see `reliability_scoring_methods.md`)

**Scoring Methods Available**:
- **Simple Categorical** (MVP): HIGH/MEDIUM/LOW based on existing YAML metadata
- **Weighted Composite**: 0-100 score combining data quality, extraction confidence, recency, species relevance
- **Evidence-Based**: 1-5 stars using medical evidence hierarchy (meta-analysis > clinical > animal > in vitro)
- **Model-Centric**: Weight by parameter sensitivity analysis results
- **Multi-source**: Account for agreement/disagreement across sources

**Uncertainty Representations**:
- **Single Point**: Current state - one value per parameter
- **Distribution Plotting**: Visualize parameter distributions when available
- **Multi-source Confidence**: Show agreement/disagreement across sources
- **Sensitivity Integration**: Combine uncertainty with parameter importance

### 3. Multi-Source Parameter Management

**Goal**: Handle multiple estimates for the same parameter from different sources

**Implementation**: Smart MATLAB parameter loader (see `core/parameter_management/`)

**Source Selection Strategies**:
- **Default**: Look for `default.yaml`, fallback to alphabetical
- **Highest Confidence**: Use reliability and extraction confidence scores
- **Latest**: Most recent extraction date
- **Average**: Confidence-weighted average across all sources
- **Specific Source**: Use exact filename when specified

**Key Features**:
- **Hierarchical Loading**: Cancer-specific parameters override base parameters  
- **Metadata Tracking**: Full provenance and reliability information
- **Error Handling**: Clear messages for missing parameters or invalid sources
- **PSA Integration**: Works seamlessly with existing virtual clinical trial workflow

### 4. Cancer-Specific Parameter Analysis

**Goal**: Understand parameter variations across cancer types

**Features**:
- **Parameter Override Tracking**: Which base parameters are modified for each cancer
- **Cross-Cancer Comparison**: Side-by-side parameter values across diseases
- **Context Sensitivity**: Parameters that vary significantly by cancer type
- **Gap Analysis**: Missing cancer-specific data for important parameters

### 5. Uncertainty Propagation Tools

**Goal**: Understand how parameter uncertainty affects model predictions

**Analysis Types**:
- **Local Sensitivity**: How small parameter changes affect outputs
- **Global Sensitivity**: Parameter importance across full uncertainty ranges
- **Uncertainty Quantification**: Monte Carlo with parameter distributions
- **Scenario Analysis**: Model behavior under different parameter assumptions

### 6. Parameter Quality Assessment

**Goal**: Systematic evaluation of parameter evidence strength

**Quality Dimensions**:
- **Biological Relevance**: How well measurement context matches model application
- **Methodological Rigor**: Quality of experimental design and analysis
- **Statistical Power**: Sample sizes, replication, statistical methods
- **Consistency**: Agreement across multiple studies
- **Temporal Relevance**: How recent/current the data is

**Quality Indicators**:
- **Red Flags**: Parameters with high uncertainty, poor evidence
- **Gold Standard**: Parameters with excellent evidence base
- **Research Priorities**: Parameters needing better characterization

## Implementation Architecture

### Data Layer
- **Extended YAML Schema**: Add fields for uncertainty distributions, source weights, quality scores
- **Parameter Database**: Queryable structure for complex analyses
- **Version Control**: Track parameter changes over time

### Analysis Engine
- **Parameter Loader**: Smart loading with cancer-specific overrides
- **Uncertainty Sampler**: Generate parameter sets from distributions
- **Sensitivity Calculator**: Efficient computation of parameter importance
- **Quality Scorer**: Automated assessment of parameter evidence

### User Interfaces
- **Interactive Dashboard**: Web-based parameter exploration tool
- **MATLAB Functions**: Analysis functions integrated with existing workflow
- **Reporting Tools**: Generate parameter quality reports and summaries

### Workflow Integration
- **PSA Enhancement**: Use uncertainty distributions in virtual clinical trials
- **Model Validation**: Compare predictions with parameter uncertainty bounds
- **Documentation**: Auto-generate parameter documentation from metadata

## Example Use Cases

### New User Onboarding
1. **Parameter Overview**: Browse all parameters with biological context
2. **Reliability Check**: Identify which parameters have high vs. low confidence
3. **Critical Parameters**: Find parameters most important for model behavior
4. **Knowledge Gaps**: Discover parameters needing better characterization

### Model Development
1. **Parameter Selection**: Choose best estimates from multiple sources
2. **Uncertainty Analysis**: Understand prediction confidence bounds
3. **Sensitivity Screening**: Identify parameters worth refining
4. **Cross-Validation**: Test model robustness to parameter assumptions

### Research Planning
1. **Evidence Gaps**: Identify parameters needing experimental validation
2. **Impact Assessment**: Prioritize parameters by model sensitivity
3. **Study Design**: Design experiments to improve critical parameters
4. **Literature Review**: Systematic search for additional parameter sources

## Success Metrics

- **User Adoption**: New users can understand model parameters within first session
- **Parameter Quality**: Systematic improvement in evidence scores over time
- **Model Confidence**: Quantified uncertainty bounds on all predictions
- **Research Efficiency**: Faster identification of critical knowledge gaps

## Future Extensions

- **Machine Learning**: Automated parameter extraction from literature
- **Collaborative Curation**: Community-driven parameter quality assessment
- **Real-time Updates**: Integration with literature databases for new evidence
- **Cross-Model Transfer**: Parameter sharing between related QSP models