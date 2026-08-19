My kinetic read is that the model is not simply “wide”; it is slow and near-cancelled. Several tumour lymphocyte pools are being set by the small difference between a renewal term and one or more loss terms, so the local eigenvalue is much smaller than either biological rate. That is the pharmacometric recipe for exaggerated between-patient spread: \(X^* \sim \mathrm{influx}/\lambda\), with \(\lambda\) small and variable.

The clearest reduction is the tumour Treg renewal law:

\[
\dot T = I + k_{\mathrm{pro}}T/(1+T/K) - k_{\mathrm{death}}T
\]

using the live medians \(k_{\mathrm{pro}}=0.1348\,\mathrm{d^{-1}}\), \(k_{\mathrm{death}}=0.0743\,\mathrm{d^{-1}}\). Ignoring influx, the low-density doubling time is 11.5 d, the nonzero fixed point is \(0.814K\), and the local relaxation rate at that fixed point is only 0.033 d\(^{-1}\): half-time 20.8 d, 95% time about 90 d. Sampling only \(k_{\mathrm{pro}}\) and \(k_{\mathrm{death}}\) at their stated prior CVs in that one-dimensional reduction gives an IQR ratio about 2.7 before even varying the cap. That is already the size of the corpus over-dispersion.

CD8 has the same qualitative problem but more dangerous: its net turnover is the difference between \(k_{\mathrm{CD8,T,pro}}=0.1196\,\mathrm{d^{-1}}\) and a stack of death/exhaustion terms. For plausible effective drains 0.13–0.18 d\(^{-1}\), the relaxation half-time ranges from about 67 d down to 11 d. That is not a bifurcation, which has already been ruled out; it is critical slowing. The output can be smooth and still grossly over-dispersed.

For the day-21 GVAX rows, the timing matters. The vaccine/APC pulse is fast: GVAX clearance half-time 2.3 d, GM-CSF half-time 0.13 d, depot APC maturation/migration half-times about 0.22–0.25 d. By day 21 the upstream pulse is mostly over. But the cell populations being read out are not at steady state: activated T-cell maturation has an \(N/k\) residence scale of several days, CD8/Treg tumour turnover is 10–20+ days, and the cyclophosphamide effect compartment has half-time 10.9 d. So day 21 is a transient lymphocyte readout after a fast input pulse, not a post-transient tumour-composition readout.

That also changes how I interpret the denominator inconsistency. The fact that day-21 CD4 and Treg percentages can be near the observed medians does not prove `nucleated_total_T` is correct at day 21. Those numerators are in a treatment-induced transient. The baseline Li CD8 and CD8/GZMB fractions are the cleaner denominator diagnostic because the corresponding CD8 density rows are already correct.

```json
{
  "lens": "kinetics",
  "recentre": [
    {
      "parameter": "k_Cy_eff_decay",
      "step_prior_sd": 1.5,
      "rows": [
        "treg_pct_nonLA_gvax_d21",
        "treg_pct_nonLA_gvax_nivo_d21"
      ],
      "direction": "up",
      "why": "The current Cy effect half-life is 10.9 d, and combined with a roughly 21 d Treg recovery half-time leaves day 21 inside a suppressive transient; a +1.5 sd increase shortens the effect half-life to about 5 d and should raise day-21 Treg percentages without moving baseline density rows.",
      "confidence": "medium"
    }
  ],
  "structural": [
    {
      "id": "S1",
      "file": "core/modules/Teff_module.m; core/modules/Treg_module.m; core/modules/Th_module.m",
      "quote": "k_CD8_T_pro*V_T.CD8/(1 + V_T.CD8/(rho_CD8_max*V_T + cell)); k_Treg_pro_tumor*V_T.Treg/(1 + V_T.Treg/(rho_Treg_max*V_T + cell)); k_Th_pro_tumor*V_T.Th/(1 + V_T.Th/(rho_Th_max*V_T + cell))",
      "defect": "Tumour lymphocyte densities are set by slow, near-cancelled birth-minus-death balances with independent lineage-specific caps. The implied local half-times are about 20 d for Treg and often 10-70 d for CD8, so modest patient variation in turnover rates is amplified into 2-3x excess spread.",
      "fix": "Replace the independent lineage-specific renewal/cap structure with a centre-preserving turnover/homeostatic formulation: either a shared total-lymphocyte niche or total-T-cell crowding term using Tcell_total_T, with local relaxation at the operating point forced to at least about 0.1/day while retaining the current median setpoints. This should pull low and high tails toward the same centre rather than changing the centre itself.",
      "rows": [
        "cd8_density_baseline_liu2015",
        "cd8_density_baseline_jansen2021_dog1neg",
        "cd8_density_baseline_jansen2021_dog1pos",
        "cd8_density_baseline_golesworthy2022",
        "cd8_treg_ratio",
        "cd4_pct_nonLA_gvax_d21",
        "cd4_pct_nonLA_gvax_nivo_d21",
        "treg_pct_nonLA_gvax_d21",
        "treg_pct_nonLA_gvax_nivo_d21",
        "treg_density_baseline",
        "cd4_helper_density",
        "treg_fraction_baseline"
      ],
      "severity": "high"
    },
    {
      "id": "S2",
      "file": "core/generated/observables.py",
      "quote": "nucleated_total_T = V_T_C1 + V_T_C_x + CD8_total_T + V_T_Th + V_T_Th_exh + V_T_Treg + V_T_Mac_M1 + V_T_Mac_M2 + V_T_MDSC + V_T_cDC1 + V_T_cDC2 + V_T_mcDC1 + V_T_mcDC2 + V_T_qPSC + V_T_iCAF + V_T_myCAF + V_T_apCAF",
      "defect": "The same whole-tumour cell-count denominator is being used as an mIHC all-nucleated-cells denominator. At baseline, where the CD8 density numerator is independently correct, this denominator makes CD8 and CD8/GZMB fractions about 50x too low. The apparent day-21 CD4/Treg agreement is not a clean denominator check because the CD4/Treg numerators are still in a GVAX/Cy transient.",
      "fix": "Create an assay/cohort-specific mIHC denominator observable and first test it cheaply by recomposition only. For the Li baseline EUS-FNB rows, reduce or re-map the denominator so that the CD8 density-correct numerator gives the observed CD8 fraction. Do not apply the same correction globally until day-21 absolute CD4/Treg/CD8 densities or time traces show that the post-GVAX agreement is not a transient cancellation.",
      "rows": [
        "cd8_pct_baseline_li2022",
        "cd8gzmb_pct_baseline_li2022",
        "cd8_pct_nonLA_gvax_d21",
        "cd8_pct_nonLA_gvax_nivo_d21",
        "cd4_pct_nonLA_gvax_d21",
        "treg_pct_nonLA_gvax_d21"
      ],
      "severity": "high"
    }
  ],
  "not_a_mechanism_problem": [
    {
      "row": "cd4_pct_nonLA_gvax_d21",
      "claim": "A near-correct day-21 CD4 percentage is not evidence that nucleated_total_T is correct; day 21 is before the model's slow lymphocyte turnover and Cy-effect transient have relaxed.",
      "how_to_check": "Plot CD4_total_T, V_T.Treg, CD8_total_T and nucleated_total_T from day 0 to day 60 under GVAX and GVAX+nivo, then recompute the fractions with the baseline-corrected denominator. If CD4/Treg percentages cross the observed values at a narrow time while the denominator remains inconsistent with baseline, the agreement is transient cancellation."
    },
    {
      "row": "treg_fraction_baseline",
      "claim": "This is not a Treg production defect. It is a ratio-of-distributions problem produced by the model's slow CD8 left tail; the ratio Treg/(CD8+CD4) develops a heavy right tail even though the component density medians are correct.",
      "how_to_check": "After applying a turnover/niche change that narrows the CD8 and CD4 density clouds, recompute the population median of V_T.Treg/Tcell_total_T without changing Treg-specific rates."
    }
  ]
}
```