# Restriction classifier (test fixture)

> **DRIFT WATCH.** This fixture is a *trained ML model* — it ages as the prior structure evolves. Run `python tests/fixtures/restriction_classifier/probe_drift.py` periodically (or before any larger prior overhaul) and regenerate if **recall under the live prior drops below 0.95** or the top-15 features change. Last regenerated: 2026-06-01 against the **10k 4-scenario unrestricted pool** on `feature/cytokine-sources-rebased` (baseline `a109e6de`, clinical `3a908072`, gvax `ab53599c`, gvax_nivo `858e2088`). Prior = the previous cytokine-source branch (IL-10 ← M2/Treg/MDSC, IL-6 ← iCAF/cancer/TAM) **rebased onto main**, so it now also carries PR #216: `PD1_50`, `CCL2_50`, the NK round, and cytokine EC50 anchors (the TGFb killing-gate `Emax_TGFb_Teff` floor is a *fixed* param, not sampled, so it is not a feature). **225 sampled features**; joint-valid survival across all 4 scenarios = 2968/10000 = **29.7%** raw (stricter than the old baseline-only mask); CV AUC 0.781, in-sample 0.940; threshold-curve survival τ=0.5 → 90.9% (accept 19.6%) / τ=0.6 → 96.8% (accept 9.6%) / τ=0.7 → 98.9% (accept 2.6%). **Per-param KS threshold geometry was NOT recomputed this cycle — run `python -m workflows.restrict_threshold_geometry --pool <pool_dir>` before relying on a specific τ.** **STOPGAP: trained on a 10k pool (up from 5k, but still below the historical 20k) — CV AUC 0.781 is below the historical ~0.90; deliberately leaky-but-unbiased. Retrain on a 50k pool with the deep config in `restrict_prior_train.py` to recover discriminative power.** See "When to regenerate" below.

Cached `HistGradientBoostingClassifier` used by `tests/scenarios/test_qualitative_coverage.py` to filter prior draws to thetas likely to evolve to diagnosis successfully. Without this filter, ~55% of prior draws fail evolution and per-bound coverage estimates get noisy.

Loaded by `_load_restriction_classifier()` in `tests/scenarios/_cpp_helper.py` via `qsp_inference.inference.restriction.RestrictionClassifier.load()`.

## Provenance

- Trained on the **10k 4-scenario unrestricted pool** under the composite prior (2,968 valid; joint-valid mask across baseline/clinical/gvax/gvax_nivo, 29.7% raw survival). Current prior = the cytokine-source branch (IL-10 ← M2/Treg/MDSC, IL-6 ← iCAF/cancer/TAM) **rebased onto main**, so it now also carries PR #216 (`PD1_50`, `CCL2_50`, the NK round, cytokine EC50 anchors) and the TGFb killing-gate `Emax_TGFb_Teff` floor (fixed, not sampled). **225 sampled features.**
- Model: `sklearn.ensemble.HistGradientBoostingClassifier(max_iter=800, max_depth=4, learning_rate=0.05, l2_regularization=10.0, min_samples_leaf=60, early_stopping=True, validation_fraction=0.2, n_iter_no_change=30)`, log input transform, default threshold 0.5. Low-capacity config: the 50k-tuned deep config (`max_iter=1000, max_depth=8, l2=1.0`) memorizes a small×225 pool outright (in-sample AUC 1.0, degenerate threshold curve).
- 5-fold CV AUC = 0.781; in-sample AUC = 0.940.
- Feature order (225 params) and threshold curve are recorded in `metadata.json`.
- Threshold-curve sim survival (from `metadata.json`): τ=0.4 → 80.2% (accept 30.1%), τ=0.5 → 90.9% (accept 19.6%), τ=0.6 → 96.8% (accept 9.6%), τ=0.7 → 98.9% (accept 2.6%). **Per-param KS geometry was NOT recomputed this cycle** — run `python -m workflows.restrict_threshold_geometry --pool <pool_dir>` to confirm marginals before adopting a specific τ.
- **Caveat:** the 10k pool caps CV AUC at ~0.78–0.81 regardless of capacity tuning; the historical ~0.90 came from 20k+. This fixture is a param-complete stopgap — retrain on a 50k unfiltered pool (revert `restrict_prior_train.py` to the deep config) to recover discriminative power.

## Drift behavior

Feature order matches the live `parameters/pdac_priors.csv` at the time of training (225 params, including the NK/CXCL9 module — `k_NK_rec`, `k_NK_kill`, `k_CXCL9_sec`, `k_CXCR3_rec`, etc. — `k_stroma_{myCAF,iCAF,apCAF}`, and the per-source IL-10/IL-6 secretion params). Future param additions/removals will be handled by `_project_to_classifier_features()` in `tests/scenarios/_cpp_helper.py`: dropped at projection if absent from current prior, filled with old prior median if retired.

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
