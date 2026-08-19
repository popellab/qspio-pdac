I would not propose a rate-law re-centering from this evidence. The strongest falsification of the owner framing is that the “50x denominator” and “2–3x population spread” claims are not yet separated from readout/statistic conventions.

The CD8 denominator isolation is especially fragile: the “CD8 numerator is right” evidence mostly comes from density means/medians in other cohorts, while the Li baseline CD8 percent row is a median/quantile of a per-patient ratio. In an overdispersed cloud with a left CD8 tail, `mean(CD8/V_T)` can be right while `median(CD8/nucleated_total_T)` is far low without proving that `nucleated_total_T` is 50x high. The check must be paired within the same virtual patients and same summary statistic.

The cheap code-level problems I would test before any mechanism campaign are:

1. `nucleated_total_T` includes `V_T.C_x`, a dead-cell clearance pool. mIHC “all nucleated cells” is a segmented intact-nucleus denominator; necrotic/apoptotic clearance state is at least questionable. Removing it should raise every `% of all nucleated cells` row and leave density rows unchanged. If `C_x` is small, this is falsified in minutes.

2. `CD8_total_T` excludes `V_T.CD8_TLA` and `V_T.CD8_TLA_act`, despite those being CD8 states. That can specifically depress day-21 CD8 percent while leaving CD4/Treg percent apparently acceptable. Whether this is a bug depends entirely on whether the Li “non-LA” targets truly exclude all TLA-pool cells. This is a readout membership check, not a rate-law change.

3. For n=9 and n=16 Li quantile targets, comparing population q25/q75 to printed finite-sample quartiles makes model tails too extreme. The effect is not large enough to explain a 3x spread alone—about 22% IQR shrinkage for n=9 under type-7 quartiles—but it moves exactly in the observed direction and is cheap to correct.

```json
{
  "lens": "skeptic",
  "recentre": [],
  "structural": [
    {
      "id": "S1",
      "file": "core/generated/observables.py",
      "quote": "nucleated_total_T = V_T_C1 + V_T_C_x + CD8_total_T + V_T_Th + V_T_Th_exh + V_T_Treg + V_T_Mac_M1 + V_T_Mac_M2 + V_T_MDSC + V_T_cDC1 + V_T_cDC2 + V_T_mcDC1 + V_T_mcDC2 + V_T_qPSC + V_T_iCAF + V_T_myCAF + V_T_apCAF",
      "defect": "The mIHC denominator is DAPI/segmented intact nucleated cells in an ROI; the aggregate includes V_T.C_x, a dead-cancer-cell clearance pool, which may not be counted as intact nuclei.",
      "fix": "Create a separate mIHC denominator such as nucleated_live_total_T that excludes V_T.C_x, and use it only for '% of all nucleated cells' mIHC targets. First report C_x/nucleated_total_T in the saved clouds; if it is small, discard this.",
      "rows": [
        "cd8_pct_baseline_li2022",
        "cd8gzmb_pct_baseline_li2022",
        "cd8_pct_nonLA_gvax_d21",
        "cd8_pct_nonLA_gvax_nivo_d21",
        "cd4_pct_nonLA_gvax_d21",
        "cd4_pct_nonLA_gvax_nivo_d21",
        "treg_pct_nonLA_gvax_d21",
        "treg_pct_nonLA_gvax_nivo_d21"
      ],
      "severity": "medium"
    },
    {
      "id": "S2",
      "file": "core/generated/observables.py",
      "quote": "CD8_total_T = V_T_CD8 + V_T_CD8_exh + V_T_CD8_pex + V_T_CD8_vic",
      "defect": "The observable state list contains V_T.CD8_TLA and V_T.CD8_TLA_act, but pan-CD8 aggregates exclude them. This is a CD8-specific readout-membership error if any calibration target's ROI includes those cells.",
      "fix": "Define separate CD8 aggregates: CD8_total_T_nonLA retaining the current expression, and CD8_total_T_all adding V_T.CD8_TLA + V_T.CD8_TLA_act. Map Li non-LA rows only after confirming that the model's TLA pools are truly outside the non-LA ROI.",
      "rows": [
        "cd8_pct_nonLA_gvax_d21",
        "cd8_pct_nonLA_gvax_nivo_d21",
        "cd8gzmb_pct_baseline_li2022"
      ],
      "severity": "medium"
    },
    {
      "id": "S3",
      "file": "calibration_targets/gvax_neoadjuvant/cd4_pct_nonLA_gvax_d21_PDAC_deriv001.yaml",
      "quote": "\"samples\": pop.empirical_population(vals, rng=rng, n=10000)",
      "defect": "Small-n printed quartiles are finite-sample order statistics, not population quantiles. If tau is the model population q25/q75, model tails are compared to narrower sample quartiles.",
      "fix": "For each target with n patient points, compute tau as the expected printed statistic from pseudo-cohorts of the same n and same quantile convention, not as the raw population quantile. This will raise q25 tau and lower q75 tau.",
      "rows": [
        "cd4_pct_nonLA_gvax_d21",
        "cd4_pct_nonLA_gvax_nivo_d21",
        "treg_pct_nonLA_gvax_d21",
        "treg_pct_nonLA_gvax_nivo_d21",
        "treg_density_baseline",
        "cd4_helper_density",
        "cd8_pct_baseline_li2022",
        "cd8gzmb_pct_baseline_li2022"
      ],
      "severity": "low"
    }
  ],
  "not_a_mechanism_problem": [
    {
      "row": "cd8_pct_baseline_li2022 and cd8gzmb_pct_baseline_li2022",
      "claim": "The stated 50x denominator isolation is not established by the supplied arithmetic because the 'numerator is right' evidence comes from density summaries in other cohorts and mostly means, whereas these rows are medians/quantiles of per-patient ratios.",
      "how_to_check": "In the same baseline virtual patients, compute paired q25/q50/q75 of CD8_density, CD8_total_T/nucleated_total_T, and nucleated_total_T/V_T. If median CD8 density is also low, this is CD8 left-tail/overdispersion, not a 50x denominator defect."
    },
    {
      "row": "cd8_density_baseline_jansen2021_dog1neg and cd8_density_baseline_jansen2021_dog1pos spread rows",
      "claim": "The source's ± values are SEMs, not patient SDs; any diagnostic table labeling the observed 15 and 33 as 'sd' is a statistic-label convention issue.",
      "how_to_check": "Verify the likelihood row computes the model expectation of the printed SEM, i.e. patient SD divided by sqrt(n), for n=368 and n=76. If it instead compares patient SD directly to 15 or 33, the Jansen spread miss is a target-statistic bug."
    }
  ]
}
```