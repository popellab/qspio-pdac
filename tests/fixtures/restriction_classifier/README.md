# Restriction classifier (test fixture)

> **DRIFT WATCH.** This fixture is a *trained ML model* — it ages as the prior structure evolves. Run `python tests/fixtures/restriction_classifier/probe_drift.py` periodically (or before any larger prior overhaul) and regenerate if **recall under the live prior drops below 0.95** or the top-15 features change. Last verified: 2026-04-24 (recall = 0.982, precision = 0.884 at N=200). See "When to regenerate" below.

Cached `HistGradientBoostingClassifier` used by `tests/scenarios/test_qualitative_coverage.py` to filter prior draws to thetas likely to evolve to diagnosis successfully. Without this filter, ~46% of prior draws fail evolution and per-bound coverage estimates get noisy.

Loaded by `_load_restriction_classifier()` in `tests/scenarios/_cpp_helper.py` via `qsp_inference.inference.restriction.RestrictionClassifier.load()`.

## Provenance

- Trained on 100,000 prior draws (54,311 valid).
- Model: `sklearn.ensemble.HistGradientBoostingClassifier`, log input transform, default threshold 0.5.
- 5-fold CV AUC = 0.989 ± 0.001; in-sample AUC = 0.996.
- Feature order (177 params) and threshold curve are recorded in `metadata.json`.
- Pre-drift snapshot: under the current 186-param prior, recall = 0.982 / precision = 0.884 (probed at N=200, 2026-04-24, via `tests/fixtures/restriction_classifier/probe_drift.py`).

## Drift behavior

Newer params introduced after training are dropped at projection time; the retired `IFNg_50` is filled with its old prior median (1000 pM). See `_project_to_classifier_features()` in `tests/scenarios/_cpp_helper.py`. Permutation-importance analysis confirms `IFNg_50` is not in the top-15 features, so the fill is quantitatively negligible.

## When to regenerate

- Recall under the live prior drops below ~0.95 (rerun `tests/fixtures/restriction_classifier/probe_drift.py` to check).
- The dominant top-15 features by permutation importance change (e.g., a major param-set overhaul, not a single addition).
- `pickle.loads(classifier.pkl)` errors out under the current `scikit-learn` pin.

## How to regenerate

The canonical training entrypoint is `qsp_inference.inference.restriction.train_restriction_classifier`. The recipe is:

1. Load the prior from `parameters/pdac_priors.csv` (`qsp_inference.priors.load_prior`).
2. Sample N draws (e.g., N=100k).
3. For each scenario referenced in `_cpp_helper.py::build_coverage_outputs` (baseline + progression + treatment), run the C++ batch runner (`_run_scenario_batch`) and record `status == 0` as the validity bit. Intersect across scenarios.
4. Call `train_restriction_classifier(theta, valid_mask, feature_order=priors_csv['name'].tolist(), input_transform='log')`.
5. `classifier.save(tests/fixtures/restriction_classifier/)` to overwrite `classifier.pkl` and `metadata.json` here.

The pickle format ties to the installed `scikit-learn` version. If the load fails, regenerate against the current pin.
