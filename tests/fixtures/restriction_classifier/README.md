# Restriction classifier (test fixture)

> **DRIFT WATCH.** This fixture is a *trained ML model* — it ages as the prior structure evolves. Run `python tests/fixtures/restriction_classifier/probe_drift.py` periodically (or before any larger prior overhaul) and regenerate if **recall under the live prior drops below 0.95** or the top-15 features change. Last regenerated: 2026-06-30 against the **10k baseline pool** on `main` after the `feature/tla-compartment` merge (model_version `multi_scenario_v5_qual_migration`, baseline pool `a7b8fee3`). Prior = the **TLA compartment + cd8_fc** structure: the TLA module added its params (`k_TLA_form/decay/egress`, `CD137_50`, `V_niche`, `CXCL13`/`CXCL9` secretion + EC50s) and `f_epitope_spread` was split into `f_epitope_spread_CD4`/`_CD8`, taking the sampled baseline theta **255 → 262**. Baseline evolve-to-diagnosis survival = 7891/10000 = **78.9%** raw (up from 54.1% — the post-merge param space evolves far more reliably); CV AUC **0.815**, in-sample 0.976; threshold-curve survival τ=0.5 → 92.6% (accept 84.7%) / τ=0.6 → 95.2% (accept 81.7%) / τ=0.7 → 97.0% (accept 78.9%). Drift probe re-run: classifier-filtered yield 0.673 vs baseline 0.595 (1.13× speedup — modest because raw survival is already high); top features are growth/structural (`f_stroma_max`, `k_C1_growth`, `initial_tumour_diameter`, NK params), correctly *not* the vaccine-gated TLA/epitope params. Per-param KS threshold geometry NOT recomputed this cycle (optional; AUC healthy and feature set matches the live prior). **NOTE: baseline-only retrain** — the classifier gates evolve-to-diagnosis (the baseline gate shared by all scenarios); treatment-scenario instabilities are caught by the joint NaN filter at SBI time. See "When to regenerate" below. **History:** 2026-06-17 — 5k pool `2a2d5e0c`, 255 features, CV AUC 0.852 (Treg/Th binding-cap niche cycle). Prior = the **Treg/Th binding-cap niche cycle** on top of the Tpex model: the tumoral linear death terms were removed from both the Treg and Th compartments so their logistic niche caps (`rho_Treg_max`, `rho_Th_max`) now bind and set the in-tumor level, and the `rho_Treg_max` submodel anchor was re-scoped from the cohort-max Treg density to the median operating density (Brouwer ~36 cells/mm², composed median ~8.95e6). The `p1_II_50` MHC-II gate EC50 was also re-centered (1e-9 → 1e-11). **Still 255 sampled features** — these are structural reaction + submodel-anchor changes, not new params, but they move the evolve-to-diagnosis validity boundary, so the v8 Tpex fixture (`225584f5`) was structure-stale. Baseline evolve-to-diagnosis survival = 2704/5000 = **54.1%** raw; CV AUC **0.852**, in-sample 0.984; threshold-curve survival τ=0.5 → 94.0% (accept 55.7%) / τ=0.6 → 96.3% (accept 53.0%) / τ=0.7 → 97.7% (accept 48.4%). Drift probe NOT re-run this cycle (feature set unchanged at 255, CV AUC healthy at 0.85). Per-param KS threshold geometry NOT recomputed this cycle (optional step; AUC healthy and feature set matches the live prior). **NOTE: baseline-only retrain** — the classifier gates evolve-to-diagnosis (the baseline gate shared by all scenarios); treatment-scenario instabilities are caught by the joint NaN filter at SBI time. See "When to regenerate" below.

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
