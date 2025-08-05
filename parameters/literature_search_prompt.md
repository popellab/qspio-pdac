# Literature Search and Study Ranking Prompt

## Goal
Find and rank the best studies for extracting the specified parameter value.

### PARAMETER_TO_SEARCH:
[Parameter details will be provided]

### MODEL_CONTEXT:
[Model context will be provided]

## Steps

1. **Search literature** for studies with quantitative measurements relevant to the parameter
2. **Rank studies** by quality and relevance
3. **Provide results** as a ranked list

## Search Focus
- Studies with quantitative measurements relevant to the parameter
- Appropriate experimental contexts for the model
- Human > animal model > in vitro data (when applicable)
- Disease-relevant contexts when specified
- Direct measurements preferred over indirect estimates

### Data Location Identification
When evaluating studies, specifically identify:
- **Figures**: Dose-response curves, time courses, bar/scatter plots with quantitative data
- **Tables**: Summary statistics, kinetic parameters, experimental measurements
- **Text sections**: Methods (experimental conditions), Results (reported values), Supplementary data
- **Supplementary materials**: Additional datasets, detailed protocols, raw data tables

## Deliverable: Ranked List

**Output should follow this format:**

```markdown
# Top Studies for [PARAMETER_NAME]

## Ranked Recommendations

### 1. [Author Year] - [Journal]
**DOI**: [link]
**Why #1**: [High quality and relevance]
**Data**: [Description of quantitative data available]
**Location**: [Figure/Table/Section with data - e.g., "Figure 3B dose-response curve" or "Table 2 kinetic parameters"]
**Quality**: HIGH/MEDIUM
**Expected Value**: [Range if obvious]

### 2. [Next study]
[Same format]

[Continue for top 5 studies]

## Search Methodology
- **Parameter Context**: [Brief description of parameter]
- **Model Role**: [Brief description of parameter role in model]
- **Search Focus**: [Key search criteria used]
- **Date Conducted**: [Current date]
```

## Ranking Criteria
1. **Data quality** (quantitative measurements, adequate replication, statistical reporting)
2. **Methodology** (validated methods, proper controls, appropriate experimental design)
3. **Data accessibility** (clear figures/tables with extractable values, not just qualitative descriptions)
4. **Relevance** (appropriate experimental context and model applicability)

**Output**: Provide the ranked list - no parameter extractions needed.