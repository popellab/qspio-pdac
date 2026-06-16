# Restriction classifier (test fixture)

> **DRIFT WATCH.** This fixture is a *trained ML model* — it ages as the prior structure evolves. Run `python tests/fixtures/restriction_classifier/probe_drift.py` periodically (or before any larger prior overhaul) and regenerate if **recall under the live prior drops below 0.95** or the top-15 features change. Last regenerated: 2026-06-16 against the **10k baseline-only unrestricted pool** on `feature/tla-compartment` (model_version `multi_scenario_v8_tpex`, baseline pool `225584f5`). Prior = the **CD8 Tpex-reservoir cycle**: adds 5 new progenitor-exhausted reservoir params (`rho_pex_max`, `p_pex_renew`, `k_pex_diff`, `k_pex_death`, `k_pex_reflux`) plus the gateway exhaustion topology (effector CD8 → `CD8_pex` → terminal `CD8_exh`) and the `CD8_total_T` aggregate, on top of the TLA/CD137 model. **255 sampled features** (up from 250 in the TLA cycle — the Tpex params widen theta and shift the evolve-to-diagnosis validity boundary, so the old 250-feature fixture was feature-stale). Baseline evolve-to-diagnosis survival = 5537/10000 = **55.4%** raw; CV AUC **0.875**, in-sample 0.983; threshold-curve survival τ=0.5 → 92.1% (accept 58.4%) / τ=0.6 → 95.6% (accept 54.4%) / τ=0.7 → 97.6% (accept 49.1%). Drift probe (fresh 200-sim): recall 0.812, yield speedup 1.21×, `p_pex_renew` enters the top-15 features — confirming the new Tpex knobs are validity-relevant. Recall sits below the 0.95 trigger because the 10k pool caps discriminative power (see Caveat below); the fixture is param-current, not drifted. Per-param KS threshold geometry NOT recomputed this cycle (optional step; AUC healthy and feature set matches the live prior). **NOTE: baseline-only retrain** — the classifier gates evolve-to-diagnosis (the baseline gate shared by all scenarios); treatment-scenario instabilities are caught by the joint NaN filter at SBI time. See "When to regenerate" below.

Cached `HistGradientBoostingClassifier` used by `tests/scenarios/test_qualitative_coverage.py` to filter prior draws to thetas likely to evolve to diagnosis successfully. Without this filter, ~55% of prior draws fail evolution and per-bound coverage estimates get noisy.

Loaded by `_load_restriction_classifier()` in `tests/scenarios/_cpp_helper.py` via `qsp_inference.inference.restriction.RestrictionClassifier.load()`.

## Provenance

- Trained on the **10k 4-scenario unrestricted pool** under the composite prior (2,947 valid; joint-valid mask across baseline/clinical/gvax/gvax_nivo, 29.5% raw survival). Current prior = the cytokine-source branch **plus the cyclophosphamide durable effect compartment** (`Cy_eff`), adding `k_Cy_eff_decay` and `Emax_Cy_Treg` (beta(8,2)) on top of the PR #216 params (`PD1_50`, `CCL2_50`, NK round, cytokine EC50 anchors). **227 sampled features.**
- Model: `sklearn.ensemble.HistGradientBoostingClassifier(max_iter=800, max_depth=4, learning_rate=0.05, l2_regularization=10.0, min_samples_leaf=60, early_stopping=True, validation_fraction=0.2, n_iter_no_change=30)`, log input transform, default threshold 0.5. Low-capacity config: the 50k-tuned deep config (`max_iter=1000, max_depth=8, l2=1.0`) memorizes a small×227 pool outright (in-sample AUC 1.0, degenerate threshold curve).
- 5-fold CV AUC = 0.780; in-sample AUC = 0.955.
- Feature order (227 params) and threshold curve are recorded in `metadata.json`.
- Threshold-curve sim survival (from `metadata.json`): τ=0.4 → 85.0% (accept 29.1%), τ=0.5 → 93.6% (accept 21.6%), τ=0.6 → 97.5% (accept 13.2%), τ=0.7 → 99.5% (accept 4.4%). **Per-param KS geometry was NOT recomputed this cycle** — run `python -m workflows.restrict_threshold_geometry --pool <pool_dir>` to confirm marginals before adopting a specific τ.
- **Caveat:** the 10k pool caps CV AUC at ~0.78–0.81 regardless of capacity tuning; the historical ~0.90 came from 20k+. This fixture is a param-complete stopgap — retrain on a 50k unfiltered pool (revert `restrict_prior_train.py` to the deep config) to recover discriminative power.

## Drift behavior

Feature order matches the live `parameters/pdac_priors.csv` at the time of training (227 params, including the Cy durable-effect params `k_Cy_eff_decay`/`Emax_Cy_Treg`, the NK/CXCL9 module — `k_NK_rec`, `k_NK_kill`, `k_CXCL9_sec`, `k_CXCR3_rec`, etc. — `k_stroma_{myCAF,iCAF,apCAF}`, and the per-source IL-10/IL-6 secretion params). Future param additions/removals will be handled by `_project_to_classifier_features()` in `tests/scenarios/_cpp_helper.py`: dropped at projection if absent from current prior, filled with old prior median if retired.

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
