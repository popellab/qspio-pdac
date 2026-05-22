# Deferred mechanistic targets

YAMLs here are **not loaded** by any scenario — the scenario configs in
`workflows/run_config.py` (`DEFAULT_SCENARIOS`) list the per-scenario
`calibration_targets/mechanistic/<scenario>/` dirs but not this `deferred/`
subtree. Files are kept (not deleted) so the provenance and rationale survive
for a future reworked version.

## `tumor_min_follows_cd8_peak_{gvax,gvax_nivo}_mechanistic`

Pulled 2026-05-22 after the 20k 4-scenario run (`figures/sbi_multi`). Reasons:

- **No literature anchor** — `epistemic_basis: mechanistic`,
  `primary_data_source: null`. The 3.74 d "observation" is the geometric mean
  of an assumed [1, 14]-day lognormal, not measured data.
- **Degenerate observable** — pinned at the `EPS_OUTPUT=0.01` clip for ~99.6%
  of prior draws (prior 90% CI `[0.01, 0.01]`). A constant column contributes
  no gradient to NPE training.
- **Fully downstream of `tumor_fold_d21_*_mechanistic`** — the timing claim
  only carries signal once GVAX-driven shrinkage exists, which the model does
  not yet produce (see the tumor_fold killing-rate cluster). No information
  independent of the magnitude target.
- **False MECHANISM_MISSING flag** — the misspec audit flagged it z=−8.80 with
  top_driver `k_MDSC_death`, a partial-correlation red herring that misdirects
  away from the real tumor_fold root cause.
- **Window/CI geometry bug** — CI95 upper is 14 d but the integration window
  `t ∈ [7, 21]` is only 14 d wide; a 14-day centroid lag between two
  excursions both confined to that window is geometrically impossible.

Controlled drop-test (`--drop-observables`, `figures/sbi_multi_droptest`)
confirmed the pull is clean: max posterior-median shift across all 216
parameters was 0.18 IQR (median 0.04). The two audit diagnosis flips were
NPE-reseed boundary noise.

**Before reinstating:** (1) fix the model so GVAX produces tumor shrinkage,
(2) rework the observable — wider window + literal `t(C1 min) − t(CD8 max)`,
with a CI compatible with the window width, and ideally (3) attach a real
literature anchor.
