I would not spend a simulator campaign on Treg biology first. The Treg numerator is not the failing object: Treg density is close, Treg/CD4 is close, and the large `treg_fraction_baseline` miss is a denominator/statistic convention error, not a Treg expansion error.

The first real Treg-specific problem is that `treg_fraction_baseline` is being treated as if Kiryu printed patient-wise Foxp3/CD3 ratios. It did not. The target was derived from two separately reported cohort medians, Foxp3 density and CD3 density. The model is instead taking the median of virtual-patient `Treg/Tcell_total_T`. With an over-wide CD8 left tail, that ratio is mathematically expected to acquire a high tail. The model’s own density medians give `16.7/(231+90.6+16.7)=0.049`, essentially the observed 0.0515. That row should be a ratio-of-centres/derived-centre target, not an across-patient ratio distribution.

For the all-nucleated-cell denominator, the code gives me no Treg-specific reconciliation of baseline vs day 21. `nucleated_total_T` is one aggregate expression; it does not switch definition between EUS-FNB baseline and resection day 21. Therefore if baseline Li 2022 needs a ~50-fold smaller denominator while day-21 CD4/Treg percentages look acceptable, the day-21 agreement is either numerator-denominator cancellation or a cohort/ROI denominator mismatch, not proof that the denominator is correct. Adding missing B cells/endothelium/pericytes would move the fractions further down, so that is the wrong direction for the baseline Li rows.

I did run the Treg-only renewal balance as a reduction. With the live values, the Treg density sits near a proliferation/death cancellation:  
`dx/dt = I + k_Treg_pro_tumor*x/(1+x/rho_Treg_max) - k_Treg_death*x`.  
At the observed 14 cells/mm² equivalent, the elasticities are about `+1.7` to `k_Treg_pro_tumor` and `-1.9` to `k_Treg_death`. So independent patient variation in Treg proliferation, death, and cap will over-amplify Treg-density spread even if the median is right. I would only batch that as a structural rate-law change if a full-cloud regression confirms those parameters explain the Treg high tail.

```json
{
  "lens": "treg",
  "recentre": [],
  "structural": [
    {
      "id": "S1",
      "file": "calibration_targets/baseline_no_treatment/treg_fraction_baseline_PDAC_deriv001.yaml",
      "quote": "frac = (treg / total_t)",
      "defect": "The source-derived value is Foxp3 median density divided by CD3 median density, not the median across patients of Foxp3/CD3. The current observable turns a ratio of cohort medians into a population ratio quantile, so the model's CD8 left tail inflates the Treg fraction even though Treg and T-cell density centres are already correct.",
      "fix": "Make this a centre-only derived ratio target: compare ratio_of_model_centres, or compute it from the model's matched density medians, rather than median(Treg/Tcell_total_T). Expected movement: treg_fraction_baseline tau down from about 0.19 toward about 0.049, with no change required in Treg rates.",
      "rows": [
        "treg_fraction_baseline"
      ],
      "severity": "high"
    },
    {
      "id": "S2",
      "file": "core/generated/observables.py",
      "quote": "nucleated_total_T = V_T_C1 + V_T_C_x + CD8_total_T + V_T_Th + V_T_Th_exh + V_T_Treg + V_T_Mac_M1 + V_T_Mac_M2 + V_T_MDSC + V_T_cDC1 + V_T_cDC2 + V_T_mcDC1 + V_T_mcDC2 + V_T_qPSC + V_T_iCAF + V_T_myCAF + V_T_apCAF",
      "defect": "This is a whole-model bookkeeping count, not yet an audited mIHC DAPI-positive viable-nucleus ROI denominator. Baseline Li rows show the denominator is about 50x too large while the same CD8 numerator gives correct density. The same aggregate is used at day 21, so the apparent day-21 CD4/Treg agreement cannot be taken as denominator validation.",
      "fix": "Create and test a separate mIHC viable-nucleus ROI denominator observable before changing mechanisms: apply the same 2D section operator used by density rows, exclude non-viable C_x unless the assay segmented dead nuclei, and audit whether FNB baseline and resection day-21 targets should share the denominator. Expected movement if denominator is reduced: cd8_pct_baseline_li2022 and cd8gzmb_pct_baseline_li2022 up strongly; global application would also move cd4_pct_nonLA_gvax_d21, treg_pct_nonLA_gvax_d21, cd8_pct_nonLA_gvax_d21 and nivo analogues up, which is the falsification check for a single shared denominator.",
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
      "severity": "high"
    },
    {
      "id": "S3",
      "file": "core/modules/Treg_module.m",
      "quote": "k_Treg_pro_tumor*V_T.Treg/(1 + V_T.Treg/(rho_Treg_max*V_T + cell))",
      "defect": "The local Treg density is set by a near-cancellation between independent patient-random proliferation, death, and cap parameters. In a reduced Treg balance at the live values, the steady density has elasticities of about +1.7 to k_Treg_pro_tumor and -1.9 to k_Treg_death, so modest parameter variation becomes excessive patient-to-patient Treg-density spread while leaving the median acceptable.",
      "fix": "Reparameterize tumour Treg homeostasis so the steady Treg density or Treg/CD4 set point is the patient-level variable, and proliferation/death control turnover around that set point. A cheaper pre-batch falsification is to regress log Treg density and log Treg fraction tails in the full simulator cloud on log(rho_Treg_max) and log(k_Treg_pro_tumor/k_Treg_death); if they do not explain the high tail, do not retrain for this.",
      "rows": [
        "treg_density_baseline",
        "treg_fraction_baseline",
        "treg_pct_nonLA_gvax_d21",
        "treg_pct_nonLA_gvax_nivo_d21",
        "cd8_treg_ratio"
      ],
      "severity": "medium"
    }
  ],
  "not_a_mechanism_problem": [
    {
      "row": "treg_fraction_baseline",
      "claim": "Not a Treg abundance defect. The model's own density centres give 16.7/(231+90.6+16.7)=0.049, matching the observed 0.0515; the miss comes from using a population quantile of a ratio instead of the ratio of reported cohort medians.",
      "how_to_check": "Recompute tau as median(V_T.Treg density) divided by median(CD8_total_T + CD4_total_T density), or as the ratio of the model summaries matched to Kiryu's printed Foxp3 and CD3 medians."
    },
    {
      "row": "cd8_pct_baseline_li2022",
      "claim": "Not a Treg or CD8 numerator mechanism. Baseline CD8 density rows using the same CD8_total_T numerator are correct, while the all-nucleated-cell fraction is about 50x low, isolating nucleated_total_T or the Li baseline ROI denominator.",
      "how_to_check": "For the same baseline cloud, compute the implied all-nucleated areal density as CD8_density/cd8_pct and compare it with the audited mIHC/DAPI denominator; then inspect species shares in nucleated_total_T."
    },
    {
      "row": "cd8gzmb_pct_baseline_li2022",
      "claim": "Same denominator issue as cd8_pct_baseline_li2022. The GZMB+ numerator choice may affect the level, but a 50x deficit with the same all-nucleated denominator points first to denominator/ROI convention.",
      "how_to_check": "Re-evaluate V_T.CD8/nucleated_total_T using an audited viable-nucleus ROI denominator; the row should move up if the denominator is corrected downward."
    }
  ]
}
```