# Restriction classifier (test fixture)

> **DRIFT WATCH.** This fixture is a *trained ML model* — it ages as the prior structure evolves. Run `python tests/fixtures/restriction_classifier/probe_drift.py` periodically (or before any larger prior overhaul) and regenerate if **recall under the live prior drops below 0.95** or the top-15 features change. Last regenerated: 2026-05-20 against pool `multi_scenario_v5_qual_migration_81f53493` (5k baseline draws under the current prior: post v_T_search 100× raise (Issue #192) + Th-collapse fix (PR #199) + NK/CXCL9 module; 216 features; 1841 valid / 36.8% raw survival; CV AUC 0.778, in-sample 0.938; threshold geometry max KS 0.094 / 0.102 / 0.125 at τ=0.5 / 0.6 / 0.7 — marginals intact). **STOPGAP: trained on a 5k pool (vs the prior 20k) — CV AUC 0.778 is below the historical ~0.90; it is a deliberately leaky-but-unbiased filter. Retrain on a 50k pool with the deep config restored in `restrict_prior_train.py` to recover discriminative power.** See "When to regenerate" below.

Cached `HistGradientBoostingClassifier` used by `tests/scenarios/test_qualitative_coverage.py` to filter prior draws to thetas likely to evolve to diagnosis successfully. Without this filter, ~55% of prior draws fail evolution and per-bound coverage estimates get noisy.

Loaded by `_load_restriction_classifier()` in `tests/scenarios/_cpp_helper.py` via `qsp_inference.inference.restriction.RestrictionClassifier.load()`.

## Provenance

- Trained on 5,000 baseline draws under the composite prior (1,841 valid; baseline-only joint mask, 36.8% raw survival). Current prior = post v_T_search 100× raise (Issue #192) + Th-collapse fix (PR #199) + NK/CXCL9 module addition.
- Model: `sklearn.ensemble.HistGradientBoostingClassifier(max_iter=800, max_depth=4, learning_rate=0.05, l2_regularization=10.0, min_samples_leaf=60, early_stopping=True, validation_fraction=0.2, n_iter_no_change=30)`, log input transform, default threshold 0.5. Low-capacity config: the 50k-tuned deep config (`max_iter=1000, max_depth=8, l2=1.0`) memorizes a 5k×216 pool outright (in-sample AUC 1.0, degenerate threshold curve).
- 5-fold CV AUC = 0.778; in-sample AUC = 0.938.
- Feature order (216 params) and threshold curve are recorded in `metadata.json`.
- Threshold geometry (per `workflows/restrict_threshold_geometry.py`): max per-param KS = 0.094 / 0.102 / 0.125 at τ=0.5 / 0.6 / 0.7 — all under the 0.15 target, marginals essentially intact. Regularized-model sim survival from `metadata.json` threshold curve: τ=0.5 → 87.3%, τ=0.6 → 94.2%, τ=0.7 → 97.3%. τ=0.6 recommended (94% survival, marginals intact).
- Top-driver shape unchanged from prior regen: `k_stroma_support`, `f_stroma_max`, `k_C1_growth`, `k_vas_growth`, `initial_tumour_diameter` dominate (integrator-blow-up directions).
- **Caveat:** the 5k pool caps CV AUC at ~0.78–0.81 regardless of capacity tuning; the historical ~0.90 came from 20k. This fixture is a param-complete stopgap — retrain on a 50k unfiltered pool (revert `restrict_prior_train.py` to the deep config) to recover discriminative power.

## Drift behavior

Feature order matches the live `parameters/pdac_priors.csv` at the time of training (216 params, including the NK/CXCL9 module — `k_NK_rec`, `k_NK_kill`, `k_CXCL9_sec`, `k_CXCR3_rec`, etc. — and `k_stroma_{myCAF,iCAF,apCAF}`). Future param additions/removals will be handled by `_project_to_classifier_features()` in `tests/scenarios/_cpp_helper.py`: dropped at projection if absent from current prior, filled with old prior median if retired.

## When to regenerate

- Recall under the live prior drops below ~0.95 (rerun `tests/fixtures/restriction_classifier/probe_drift.py` to check).
- The dominant top-15 features by permutation importance change (e.g., a major param-set overhaul, not a single addition).
- `pickle.loads(classifier.pkl)` errors out under the current `scikit-learn` pin.

## How to regenerate

The canonical training entrypoint is `workflows/restrict_prior_train.py` (which calls `qsp_inference.inference.restriction.train_restriction_classifier` under the hood). Recipe:

1. Launch an unfiltered SBI sweep against the current priors:
   ```
   python -m workflows.sbi_runner --scenarios baseline_no_treatment \\
       --no-restriction-classifier --num-total-simulations 50000 ...
   ```
   You can kill the runner once the HPC sweep + derivation completes — NPE training is not needed.
2. Update the `POOLS` dict in `workflows/restrict_prior_train.py` to point at the new pool's `test_stats/<hash>/test_stats.parquet`.
3. Run `python -m workflows.restrict_prior_train` (writes to `cache/restriction_classifier/`).
4. Optional: inspect threshold geometry with `python -m workflows.restrict_threshold_geometry --pool <pool_dir>` to confirm marginals are preserved at the threshold you'll use (target: max KS ≤ 0.15 at τ=0.7).
5. Promote: `cp cache/restriction_classifier/* tests/fixtures/restriction_classifier/` and update the DRIFT WATCH banner above with the regen date + pool hash.

The pickle format ties to the installed `scikit-learn` version. If the load fails, regenerate against the current pin.
