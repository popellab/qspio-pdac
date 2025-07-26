# Parameter Reliability Scoring Methods

## Overview

Multiple approaches for assessing parameter reliability, each with different strengths and use cases. These scores help users understand confidence levels and prioritize parameters for model development.

## Scoring Method Options

### 1. Simple Categorical Score (Recommended for MVP)

**Description**: Direct mapping from existing YAML metadata categories
**Scale**: HIGH (3 stars) / MEDIUM (2 stars) / LOW (1 star)

**Calculation**:
```matlab
function score = simple_categorical_score(metadata)
    data_rel = metadata.data_reliability;      % 'HIGH'/'MEDIUM'/'LOW'
    extract_conf = metadata.extraction_confidence; % 'HIGH'/'MEDIUM'/'LOW'
    
    % Simple average of both scores
    score = (reliability_to_number(data_rel) + reliability_to_number(extract_conf)) / 2;
    score = round(score); % Round to nearest integer (1, 2, or 3)
end
```

**Pros**:
- Uses existing metadata without additional complexity
- Easy to understand and interpret
- Directly reflects expert judgment already captured
- No arbitrary weighting decisions needed

**Cons**:
- Coarse granularity (only 3 levels)
- Doesn't incorporate other quality indicators
- May not capture subtle differences between parameters
- Relies on consistent application of categories across extractors

**Best For**: Initial implementation, user-facing displays, quick parameter triage

---

### 2. Weighted Composite Score

**Description**: Combines multiple factors with expert-defined weights
**Scale**: 0-100 continuous score

**Factors & Weights**:
- Data Reliability (40%): Experimental design and measurement quality
- Extraction Confidence (30%): Certainty in value extraction from paper  
- Source Recency (15%): How recent the data is
- Species Relevance (10%): Human > mouse > in vitro
- Sample Size (5%): Larger studies get bonus points

**Calculation**:
```matlab
function score = weighted_composite_score(metadata)
    % Base scores (0-10 scale)
    data_score = reliability_to_score(metadata.data_reliability);
    extract_score = reliability_to_score(metadata.extraction_confidence);
    
    % Recency bonus (decay over time)
    years_old = year(datetime('now')) - year(datetime(metadata.extraction_date));
    recency_score = max(0, 10 - years_old);
    
    % Species bonus
    species_score = get_species_score(metadata.measurement_method);
    
    % Sample size bonus (if available)
    sample_score = get_sample_score(metadata.sample_description);
    
    % Weighted combination
    score = 0.4*data_score + 0.3*extract_score + 0.15*recency_score + ...
            0.1*species_score + 0.05*sample_score;
    
    score = round(score * 10); % Scale to 0-100
end
```

**Pros**:
- More nuanced than categorical scoring
- Incorporates multiple quality dimensions
- Can be tuned based on model sensitivity analysis
- Provides continuous ranking for prioritization

**Cons**:
- Requires arbitrary weight decisions
- More complex to compute and explain
- May give false precision impression
- Sensitive to metadata completeness

**Best For**: Research prioritization, parameter ranking, advanced users

---

### 3. Evidence-Based Score

**Description**: Scores based on strength of scientific evidence
**Scale**: 1-5 stars based on evidence quality tiers

**Evidence Tiers**:
- **5 Stars**: Meta-analysis or systematic review of human studies
- **4 Stars**: Well-designed human clinical study
- **3 Stars**: Animal model with good human relevance
- **2 Stars**: In vitro study with biological plausibility
- **1 Star**: Theoretical estimate or poor-quality measurement

**Calculation**:
```matlab
function score = evidence_based_score(metadata)
    % Classify study type from measurement_method and disease_context
    study_type = classify_study_type(metadata);
    
    switch study_type
        case 'meta_analysis'
            base_score = 5;
        case 'human_clinical'
            base_score = 4;
        case 'animal_model'
            base_score = 3;
        case 'in_vitro'
            base_score = 2;
        case 'theoretical'
            base_score = 1;
        otherwise
            base_score = 2; % Default
    end
    
    % Adjust for extraction confidence
    if strcmp(metadata.extraction_confidence, 'LOW')
        score = max(1, base_score - 1);
    else
        score = base_score;
    end
end
```

**Pros**:
- Aligns with established medical evidence hierarchy
- Easy to explain to clinicians and regulators
- Objective criteria reduce scorer bias
- Maps well to model validation needs

**Cons**:
- May not capture parameter-specific measurement challenges
- Requires detailed study type classification
- Can be harsh on necessary but low-evidence parameters
- May not reflect parameter importance in model

**Best For**: Regulatory submissions, clinical model validation, evidence gap analysis

---

### 4. Model-Centric Score

**Description**: Weights reliability by parameter impact on model outputs
**Scale**: Critical/Important/Minor based on sensitivity analysis

**Calculation**:
```matlab
function score = model_centric_score(param_name, metadata, sensitivity_data)
    % Get parameter sensitivity from PSA results
    param_sensitivity = sensitivity_data.prcc_values(param_name);
    
    % Classify by sensitivity magnitude
    if abs(param_sensitivity) > 0.7
        impact = 'critical';
        impact_weight = 3;
    elseif abs(param_sensitivity) > 0.3
        impact = 'important';  
        impact_weight = 2;
    else
        impact = 'minor';
        impact_weight = 1;
    end
    
    % Combine with evidence quality
    evidence_score = simple_categorical_score(metadata);
    
    % Weight by impact - critical parameters need higher evidence
    if strcmp(impact, 'critical') && evidence_score < 3
        score = 'NEEDS_ATTENTION';
    else
        score = sprintf('%s_%d_STAR', upper(impact), evidence_score);
    end
end
```

**Pros**:
- Prioritizes parameters that matter most for predictions
- Identifies critical knowledge gaps
- Guides resource allocation for parameter improvement
- Model-specific and context-aware

**Cons**:
- Requires completed sensitivity analysis
- Changes as model evolves
- May undervalue parameters important for biological realism
- Complex to compute and update

**Best For**: Model development prioritization, research planning, parameter improvement strategies

---

### 5. Multi-Source Confidence Score

**Description**: Accounts for agreement across multiple parameter sources
**Scale**: Single/Supported/Consensus based on source agreement

**Calculation**:
```matlab
function score = multisource_confidence_score(param_name, all_sources)
    source_values = [];
    source_weights = [];
    
    % Collect all available estimates
    for i = 1:length(all_sources)
        source = all_sources{i};
        source_values(i) = source.results.value;
        source_weights(i) = reliability_to_number(source.data_reliability);
    end
    
    if length(source_values) == 1
        category = 'single';
        confidence = source_weights(1);
    else
        % Calculate coefficient of variation
        cv = std(source_values) / mean(source_values);
        
        if cv < 0.2  % Good agreement
            category = 'consensus';
            confidence = max(source_weights) + 1; % Bonus for agreement
        elseif cv < 0.5  % Moderate agreement  
            category = 'supported';
            confidence = mean(source_weights);
        else  % Poor agreement
            category = 'conflicting';
            confidence = min(source_weights); % Penalty for disagreement
        end
    end
    
    score = struct('category', category, 'confidence', min(confidence, 3));
end
```

**Pros**:
- Rewards parameter estimates supported by multiple studies
- Identifies conflicting evidence requiring reconciliation
- Naturally handles uncertainty from source disagreement
- Encourages comprehensive literature review

**Cons**:
- Requires multiple sources (many parameters have only one)
- May penalize parameters that are simply well-established
- Doesn't account for source quality differences
- Complex aggregation rules

**Best For**: Parameter validation, identifying conflicting literature, meta-analysis applications

## Recommended Implementation Strategy

### Phase 1: Simple Categorical (Immediate)
- Implement for browser MVP
- Use existing YAML metadata
- Provides immediate user value

### Phase 2: Add Weighted Composite (3-6 months)
- Develop after collecting user feedback
- Use for parameter prioritization
- Integrate with model sensitivity data

### Phase 3: Multi-Method Dashboard (6-12 months)
- Allow users to switch between scoring methods
- Compare results from different approaches
- Support research-specific needs

## Scoring Method Comparison

| Method | Complexity | Data Needed | User Understanding | Use Case |
|--------|------------|-------------|-------------------|----------|
| Simple Categorical | Low | Existing YAML | High | Browser, general use |
| Weighted Composite | Medium | Metadata + weights | Medium | Research prioritization |
| Evidence-Based | Medium | Study classification | High | Clinical validation |
| Model-Centric | High | Sensitivity analysis | Low | Development planning |
| Multi-Source | High | Multiple sources | Medium | Parameter validation |

## Implementation Notes

### Metadata Requirements
All methods require consistent metadata fields:
- `data_reliability`: HIGH/MEDIUM/LOW
- `extraction_confidence`: HIGH/MEDIUM/LOW  
- `extraction_date`: YYYY-MM-DD format
- `measurement_method`: Free text (for classification)
- `disease_context`: Context description

### Display Recommendations
- **Browser UI**: Use star ratings (1-3 stars) for visual simplicity
- **Technical Reports**: Include numerical scores and method details
- **Comparison Views**: Show multiple scoring methods side-by-side
- **Uncertainty Indicators**: Flag parameters with conflicting sources

### Validation Strategy
- **Expert Review**: Have domain experts score sample parameters manually
- **Consistency Check**: Compare scores across similar parameters
- **Outcome Validation**: Correlate scores with model prediction accuracy
- **User Testing**: Gather feedback on score interpretability and usefulness