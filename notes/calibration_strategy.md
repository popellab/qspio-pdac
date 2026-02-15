# Calibration Strategy Notes

## Context

With ~165 free parameters in `pdac_priors.csv` and ~47 calibration targets (32 baseline + 15 clinical), the model is significantly underdetermined (~3.5:1 parameter-to-target ratio). This document summarizes key considerations for calibration strategy.

## Calibration Workflow

1. **Submodel targets** (done) - Individual parameter estimation from isolated experiments via LLM-assisted literature extraction (`qsp-llm-workflows`). Pins the absolute scale of each parameter independently.
2. **Prior predictive checks** - Simulate from priors, verify outputs span clinically plausible ranges. If some targets are systematically missed, that signals structural model issues, not just parameter issues.
3. **SBI round 1: baseline targets** - Find the joint posterior that reproduces the median untreated PDAC TME. The ratios (M1/M2, CD8/Treg, etc.) are the most powerful constraints on relative feedback loop balance.
4. **SBI round 2: baseline + clinical targets** - Adding treatment-response targets pins the *sensitivity* of each feedback loop, not just its steady-state operating point. This is what breaks parameter degeneracies.
5. **Emergent validation** - Hold out targets from SBI, predict from posterior. If the model predicts held-out ratios correctly, the feedback balance is real rather than overfit.

## What Different Target Types Constrain

- **Absolute densities** (CD8, Th, Treg, TAM, etc.) - Pin the scale of each population. Necessary but not sufficient; compensating parameters can match densities while getting feedback balance wrong.
- **Ratios** (M1/M2, CD8/Treg, stromal fraction, etc.) - Most powerful constraints on relative balance. M1/M2=0.57 directly constrains the net balance of HIF + lactate + IFNg polarization drivers. These are the targets that force feedback loops to be weighted correctly.
- **Cytokine concentrations** (IFNg, IL-10, TGFb, etc.) - Constrain the signaling intensity that mediates feedback loops. These are the "intermediate variables" inside the loops.
- **Dynamic/temporal targets** (growth rate, fold changes, AUCs) - Constrain time derivatives and perturbation responses. Reveal feedback loop *gain*, not just operating point.

## Quality vs Quantity

More targets of the same type add very little. What matters is:

1. **Unique sensitivity to under-constrained axes** - One lactate measurement constrains 6 metabolism parameters more than 10 additional immune cell ratios.
2. **Sensitivity to interaction terms** - Ratios depend on the net balance of competing mechanisms, making them more informative than absolute counts.
3. **Different timepoints or conditions** - Two measurements of the same species at different times constrain dynamics in a way that two different species at the same time cannot.
4. **Perturbation responses** - Treatment-induced fold changes reveal feedback loop gain, which steady-state snapshots cannot.

With 165 parameters, ~40-60 are likely identifiable from any reasonable target set. The rest remain prior-determined. This is acceptable if priors are well-calibrated from submodel targets.

## Current Target Coverage Assessment

| Mechanistic Axis | Baseline Targets | Clinical Targets | Free Parameters | Assessment |
|---|---|---|---|---|
| Tumor volume/growth | 2 | 7 (redundant) | ~3 | Over-constrained |
| CD8/exhaustion | 3 | 3 | ~10 | Adequate |
| Fibroblast/ECM | 5 | 1 | ~15 | Baseline OK, dynamics sparse |
| Macrophage polarization | 2 | **0** | ~8 | Gap: no treatment dynamics |
| Cytokines | 8 | 1 (IFNg AUC) | ~20 | Baseline OK, dynamics sparse |
| MDSC | 2 | 1 | ~6 | Minimal |
| Vasculature/hypoxia | 1 | **0** | ~10 | Gap |
| Metabolism (glucose/lactate) | **0** | **0** | 6 | Gap: completely unconstrained |
| NK cells | **0** | **0** | ~6 | Gap: completely unconstrained |

### Redundancy in clinical targets

7/15 clinical targets are tumor volume derivatives (`best_percent_change`, `time_to_progression`, `tumor_doubling_time`, `tumor_volume_d30/d60/d90`, `tumor_growth_rate_log`). These are all derived from the same V_T trajectory and provide ~2-3 effective independent constraints.

## Priority Targets to Add

Listed in order of expected information gain:

1. **M1/M2 ratio at d30** - Directly constrains how treatment shifts macrophage polarization dynamics (HIF, lactate, IFNg balance under perturbation). Currently zero treatment-response targets for macrophages despite 8 free parameters.
2. **Tumor lactate** - One measurement from PDAC tissue metabolomics would pin the entire metabolism module (6 parameters, currently zero targets).
3. **VEGF or vascular density at d30** - Constrains the vascular normalization axis and its response to treatment. 10 parameters, 1 baseline target, 0 dynamic targets.
4. **IL-10 or TGFb at d30** - Constrains immunosuppressive cytokine dynamics. These mediate multiple feedback loops (Treg suppression, M2 polarization, APC maturation inhibition); temporal change constrains secretion/degradation rates that snapshots cannot.

## Glucose-Lactate Feedback Fix

During this analysis, identified that lactate production was glucose-independent (`k_lac_Csec * C_total`), meaning the model assumed immune cells always benefit more from vasculature-delivered glucose. Fixed by making lactate production proportional to glucose availability:

```matlab
% Before (biased):
set(reaction,'ReactionRate','k_lac_Csec * C_total');

% After (glucose-dependent):
set(reaction,'ReactionRate','k_lac_Csec * C_total * glc / glc_normal');
```

This creates the negative feedback: better vasculature -> more glucose -> more lactate -> partial offset of immune benefit. At normal glucose the rate is unchanged; the model now discovers whether immune cells win rather than assuming it.

## SBI Dimensionality Considerations

At 165 parameters, neural posterior estimation (BayesFlow, SNPE) may struggle. Options:
- **Sensitivity-based reduction**: Fix parameters with near-zero sensitivity across all targets at prior medians.
- **Staged calibration**: Calibrate subsystems sequentially (fibroblast -> immune trafficking -> cytokines) with manageable parameter-to-target ratios per stage.
- **Dimensionality reduction**: PCA on the prior-predictive Jacobian to learn a ~40-50D effective posterior.
