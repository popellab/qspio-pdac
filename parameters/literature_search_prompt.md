# Literature Search and Study Ranking Prompt

## Goal
Find and rank the best studies for extracting the specified parameter value for quantitative systems pharmacology modeling.

### PARAMETER_TO_SEARCH:
[Parameter name, units, and definition will be provided]

### MODEL_CONTEXT:
[Mathematical role and biological context will be provided]

## Search Focus
Prioritize studies that provide:

1. **Quantitative data** - numerical measurements, not just qualitative descriptions
2. **Statistical information** - mean/median values with uncertainty measures (SD, SE, CI)
3. **Sample size information** - number of biological and technical replicates
4. **Methodological details** - assay methods, experimental conditions
5. **Appropriate context** - relevant disease state, species, experimental system

### Context Hierarchy (prefer higher when available):
- Clinical studies > In vivo animal models > Ex vivo systems > In vitro assays
- Target disease state > Related disease > Healthy controls
- Human data > Relevant animal model > Cell culture
- Direct measurements > Derived/calculated values

### Essential Data Elements
For each study, identify location of:
- **Parameter values** (mean, median, individual measurements)
- **Uncertainty measures** (standard deviation, standard error, confidence intervals)  
- **Sample sizes** (n for biological and technical replicates)
- **Raw data** (if summary statistics unavailable: scatter plots, individual data points, dose-response curves)
- **Experimental conditions** (time points, concentrations, methods)
- **Study design details** (controls, covariates, limitations)

## Ranking Criteria
1. **Statistical completeness** - Has mean/median + uncertainty + sample size
2. **Data accessibility** - Values clearly extractable from figures/tables/text, or raw data available for calculation
3. **Methodological rigor** - Validated assays, proper controls, adequate replication
4. **Context relevance** - Appropriate disease/species/experimental system for model

## Output Format

```markdown
# Literature Search Results: [PARAMETER_NAME]

## Top 5-10 Studies (Ranked)

### 1. [First Author et al., Year] - [Journal]
**DOI/PMID**: [identifier]
**Study Type**: [clinical/in_vivo/ex_vivo/in_vitro]
**Context**: [disease state, species, experimental system]
**Data Available**: [parameter values, uncertainty type, sample size]
**Data Location**: [specific figure/table/page - e.g., "Figure 2A", "Table 3", "p.145"]
**Quality**: [HIGH/MEDIUM/LOW]
**Key Strengths**: [why ranked highly]

### 2-5. [Continue same format]

## Search Summary
- **Search Date**: [date]
- **Key Databases**: [if specified]
- **Search Strategy**: [brief description of approach]
- **Total Studies Screened**: [approximate number if available]
```

**Note**: Focus on identifying studies with complete statistical information needed for the metadata template. No parameter extraction required - just study identification and ranking.
