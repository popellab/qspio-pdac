# BayesFlow Training Improvements

## Problem
Validation loss not improving significantly over epochs with 2000 simulations, 35 parameters, 9 observables.

## Root Causes & Solutions

### 1. **Insufficient Training Data** (Most Critical)
**Problem**: ~57 simulations per parameter is too low for complex 35-parameter inference.

**Solution**: Increase to 10,000-20,000 simulations (200-500 per parameter)
```python
# In bayesflow_workflow.py
NUM_TOTAL_SIMULATIONS = 10000  # Start here
# If still poor: try 20000
```

**Why**: Neural density estimation needs enough samples to learn the complex parameter-observable mapping. Rule of thumb: 100-500 simulations per parameter dimension.

### 2. **Network Capacity** (Already Fixed)
**Problem**: Network was too small (4 layers, 64x64 units) for 35-parameter space.

**Solution Applied**:
- Increased coupling layers: 4 → 8
- Increased hidden units: 64x64 → 128x128x128
- Added summary network to extract features from 9 observables → 32 summary features

**Why**: Larger network can learn more complex posteriors. Summary network helps when observables << parameters.

### 3. **Training Optimization** (Already Fixed)
**Problem**: Default learning rate and no LR scheduling.

**Solution Applied**:
- Lower initial LR: 1e-3 → 5e-4 (more stable)
- Added ReduceLROnPlateau: reduces LR when validation plateaus
- Increased patience: 10 → 15 epochs (larger network needs more time)

**Why**: Lower LR prevents overshooting, LR scheduling helps escape plateaus.

### 4. **Better Preprocessing** (Already Fixed)
**Problem**: Only log(x+1) transform, no standardization.

**Solution Applied**:
- Added standardization after log transform
- Now: log(x+1) → standardize to mean=0, std=1

**Why**: Standardization helps neural networks train faster and more stably.

## Next Steps

### Immediate Actions:
1. **Run diagnostics**:
   ```bash
   .venv/bin/python projects/pdac_2025/diagnose_bayesflow.py
   ```
   This will show:
   - Parameter-observable correlations (identifiability)
   - Which parameters are hard to infer
   - Observable informativeness
   - Prior coverage

2. **Retrain with updated architecture**:
   ```bash
   .venv/bin/python projects/pdac_2025/bayesflow_workflow.py
   ```
   The simulation pool will be reused, just training the new architecture.

3. **If still poor, increase simulations**:
   ```python
   NUM_TOTAL_SIMULATIONS = 10000  # or 20000
   ```

### Diagnostic Checks:

After training, check:

1. **Loss curves**: Should see steady decrease in both train and val loss
   - Flat from start → Network too small or LR wrong (fixed)
   - Decreasing then plateau → Need more data
   - Train decreasing, val increasing → Overfitting (early stopping will catch)

2. **Parameter identifiability**: Run diagnostics to see which parameters are hardest to infer
   - Weak correlation → Consider removing or adding observables
   - All parameters well-correlated → Good!

3. **Posterior quality**: After training:
   ```python
   # Check posterior samples are sensible
   # Should see reasonable parameter ranges
   # Should match prior roughly if no strong information
   ```

## Advanced Improvements (If Basic Fixes Don't Work)

### A. Reduce Parameter Space
If diagnostics show many parameters are unidentifiable:
- Remove parameters with weak correlations to all observables
- Fix parameters to nominal values
- Use informative priors (narrower distributions)

### B. Add More Observables
If 9 observables aren't constraining 35 parameters:
- Add time-resolved measurements
- Add spatial measurements
- Add derivative quantities (slopes, AUC, etc.)

### C. Sequential Neural Posterior Estimation (SNPE)
If amortized inference is too hard:
- Use `sbi` package with SNPE instead of BayesFlow
- SNPE does multiple rounds: posterior → prior → simulate → posterior
- Can achieve better results with less data

### D. Embedding Network for Observables
If summary network isn't enough:
- Try recurrent network (LSTM/GRU) for time series
- Try convolutional network for spatial data
- Try attention mechanism for complex structure

### E. Alternative Architectures
Instead of coupling flows:
- Neural Spline Flows (NSF): more flexible transformations
- Masked Autoregressive Flows (MAF): different ordering
- Neural networks with mixture of Gaussians output

## Monitoring Progress

Good training should show:
- ✅ Validation loss steadily decreasing
- ✅ Gap between train/val loss not too large (<20%)
- ✅ Posterior samples in reasonable ranges
- ✅ Posterior narrower than prior for identifiable parameters
- ✅ Posterior predictive checks: simulations from posterior match observations

Bad training shows:
- ❌ Validation loss flat or increasing
- ❌ Huge gap between train/val loss (overfitting)
- ❌ Posterior samples have NaNs or extreme values
- ❌ Posterior same as prior (no learning)
- ❌ Posterior predictive checks fail

## Expected Results

With 10,000 simulations and updated architecture:
- Should see validation loss decrease over first 20-30 epochs
- Might plateau around epoch 40-60
- Early stopping should trigger around epoch 60-80
- Final val loss should be lower than initial loss by 1-2 orders of magnitude

If not seeing this, run diagnostics and consider:
- Identifiability issues (some parameters can't be inferred)
- Observable quality issues (not informative enough)
- Prior-posterior mismatch (prior too wide)

## References

- BayesFlow paper: https://arxiv.org/abs/2003.06281
- SBI benchmarking: https://arxiv.org/abs/2101.04653
- Neural density estimation review: https://arxiv.org/abs/1911.01429
