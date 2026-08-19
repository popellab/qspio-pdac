From an identifiability standpoint, I would not start by moving a biological centre. The clean signal is that the model is in the right place and has the wrong width. A single parameter re-centering mostly translates the cloud; it does not remove the fact that several independently varied patient-level parameters enter the same readout only through products or near-differences. That is exactly the setting where a virtual population can have correct medians and excessive tails.

My main diagnosis is: the model is treating too many weakly identified mechanistic quantities as independent patient-to-patient random effects. For density readouts, tumour volume cancels and the observable mostly sees an influx-density product divided by a net turnover. The individual factors in that product are not separately identifiable from the calibration corpus, but their independent variation is all propagated into the virtual-patient cloud.

I also do not think the day-21 CD4/Treg percentage rows resolve the CD8 denominator problem. A fraction row alone cannot tell whether the denominator is right; numerator and denominator can move together exactly. The baseline CD8 density-plus-fraction comparison is the cleaner denominator isolation because the numerator is separately constrained by density rows.

I transcribed the Treg local balance into a one-state reduction using the bundled prior-table values. With the median Treg density fixed at about 16.7 cells/mm², the code’s local structure is essentially:

`influx + k_Treg_pro_tumor*Treg/(1+Treg/(rho_Treg_max*V_T)) - k_Treg_death*Treg`.

At the operating point, the birth and death terms are close enough that the required influx is a small residual. Sampling only the listed spreads for `k_Treg_pro_tumor`, `k_Treg_death`, `rho_Treg_max`, and `q_Treg_T_in` produced a long high tail with roughly q25/q50/q75 ≈ 7/15/41 cells/mm² in the toy. That is the same shape as the corpus: median near right, q25 too low, q75 too high. I do not read that as a Treg biology error; I read it as a high-condition-number parameterization of a density set point.

The three testable proposals I would return are therefore: first, fix/check the mIHC denominator observable; second, collapse or correlate the non-identified trafficking products; third, reparameterize the local T-cell renewal/cap terms into identifiable density set points or at least stop sampling their cap/rate components independently as patient effects.

```json
{
  "lens": "identifiability",
  "recentre": [],
  "structural": [
    {
      "id": "S1",
      "file": "core/generated/observables.py / core/modules/aggregate_observables_module.m",
      "quote": "nucleated_total_T = V_T_C1 + V_T_C_x + CD8_total_T + V_T_Th + V_T_Th_exh + V_T_Treg + V_T_Mac_M1 + V_T_Mac_M2 + V_T_MDSC + V_T_cDC1 + V_T_cDC2 + V_T_mcDC1 + V_T_mcDC2 + V_T_qPSC + V_T_iCAF + V_T_myCAF + V_T_apCAF",
      "defect": "The mIHC denominator is a raw whole-compartment cell-count aggregate, while the density targets use a histology-style areal projection. Baseline CD8 density is right but CD8/all-nucleated is about 50x low, so this denominator or its unit/ROI convention is the cheapest isolated failure. It also counts V_T.C_x as nucleated unless that dead-cell pool is explicitly DAPI-positive.",
      "fix": "Add an explicit mIHC denominator observable, e.g. live nucleated areal density by ROI, using the same section-projection convention as the density targets; exclude V_T.C_x unless validated as DAPI-positive; then use that denominator for all '% of all nucleated cells' targets. If the corrected denominator is smaller, cd8_pct_baseline_li2022 and cd8gzmb_pct_baseline_li2022 move up toward observation; cd4_pct_nonLA_* and treg_pct_nonLA_* also move up, which is a diagnostic of whether their day-21 numerators were compensating.",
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
      "id": "S2",
      "file": "core/modules/Teff_module.m; core/modules/Treg_module.m; core/modules/Th_module.m; core/modules/chemotaxis_module.m; core/modules/CCL5_Treg_module.m",
      "quote": "q_CD8_T_in*V_T*V_C.CD8*(C_total^2/(C_total^2 + K_C2_recruit))*(1-H_CXCL12_Texcl)*H_vasc; q_Treg_T_in*V_T*V_C.Treg*(C_total^2/(C_total^2 + K_C2_recruit))*H_vasc; q_Treg_T_in*V_T*V_C.Th*(C_total^2/(C_total^2 + K_C2_recruit))*(1-H_CXCL12_Texcl)*H_vasc; k_CXCR3_rec*V_T*V_C.CD8*H_CXCL9_Trec*(1-H_CXCL12_Texcl)*H_vasc",
      "defect": "For density readouts, dividing by V_T leaves only products such as q_T_in * circulating_pool * H_vasc * exclusion_gate. The corpus cannot separately identify those factors, but the virtual population samples them as if their variations were independent patient biology. That sums variances in a structurally non-identified product and gives correct centres with excessive spread.",
      "fix": "Reparameterize the population model around composite infiltration-density variables, or impose strong correlated random effects among q_*_T_in, circulating T-cell pools, H_vasc, H_CXCL12_Texcl, and CXCR3/CCR5 gates. This can be tested without retraining by post-processing or resampling existing surrogate inputs with the composite products held fixed. Expected movement: density SD rows decrease; q25 rows move up; q75 rows move down; medians change little.",
      "rows": [
        "cd8_density_baseline_liu2015",
        "cd8_density_baseline_jansen2021_dog1neg",
        "cd8_density_baseline_jansen2021_dog1pos",
        "cd8_density_baseline_golesworthy2022",
        "cd8_treg_ratio",
        "cd4_helper_density",
        "treg_density_baseline",
        "treg_fraction_baseline"
      ],
      "severity": "high"
    },
    {
      "id": "S3",
      "file": "core/modules/Treg_module.m; core/modules/Teff_module.m; core/modules/Th_module.m; notes/model/prior_table.csv",
      "quote": "k_Treg_pro_tumor*V_T.Treg/(1 + V_T.Treg/(rho_Treg_max*V_T + cell)); k_CD8_T_pro*V_T.CD8/(1 + V_T.CD8/(rho_CD8_max*V_T + cell)); k_Th_pro_tumor*V_T.Th/(1 + V_T.Th/(rho_Th_max*V_T + cell))",
      "defect": "The 'rho_*_max' quantities are not hard caps; they are half-saturation densities in a birth term. The observed one-time density identifies only a net balance between influx, saturating birth, death, exhaustion and conversion. Independent patient-level variation in k_pro, death/drain and rho produces a high-tail density distribution while preserving the median. The broad cap spreads in the prior table, especially rho_Treg_max with sigma_log 1.5, are therefore being interpreted as patient variability in an only weakly identified direction.",
      "fix": "Before a rate-law rewrite, run a variance-ablation: clamp rho_Treg_max, rho_CD8_max, rho_Th_max and the paired local k_pro/death terms to cohort-level values or impose correlated random effects preserving the fitted net turnover. If the spread rows contract, reparameterize these modules in terms of identifiable density set points plus turnover rates, or make the rho parameters fixed tissue constants rather than independent patient random effects. Expected movement: q25 up and q75 down for CD4/Treg/CD8 density and fraction quantile rows; treg_fraction_baseline median falls because the left tail in CD8/CD4 is reduced.",
      "rows": [
        "treg_density_baseline",
        "cd4_helper_density",
        "cd8_density_baseline_liu2015",
        "cd8_density_baseline_jansen2021_dog1neg",
        "cd8_density_baseline_jansen2021_dog1pos",
        "cd8_density_baseline_golesworthy2022",
        "cd8_treg_ratio",
        "treg_fraction_baseline",
        "cd4_pct_nonLA_gvax_d21",
        "treg_pct_nonLA_gvax_d21"
      ],
      "severity": "medium"
    }
  ],
  "not_a_mechanism_problem": [
    {
      "row": "treg_fraction_baseline",
      "claim": "This is not evidence for excessive Treg biology. The model's own density medians give 16.7/(231+90.6+16.7)=0.049, matching the observed 0.0515. The miss is the median of a ratio over an over-wide patient cloud, amplified by low-CD8/low-CD4 tail patients.",
      "how_to_check": "Compute both ratio-of-medians and median-of-patient-ratios before and after any variance-ablation of the T-cell density cloud. The row should correct when the CD8/CD4/Treg spread contracts, without changing Treg mechanisms."
    },
    {
      "row": "cd4_pct_nonLA_gvax_d21; treg_pct_nonLA_gvax_d21",
      "claim": "Their near-correct medians do not prove nucleated_total_T is correct at day 21. A fraction row identifies only numerator/denominator. CD4 and Treg numerators could be high while the denominator is also high, giving an apparently correct ratio.",
      "how_to_check": "Compare absolute day-21 CD4 and Treg areal densities, or post-process the existing cloud with the proposed mIHC denominator correction. If these percentage rows move upward and become too high, that reveals numerator compensation rather than a scenario-dependent denominator rescue."
    },
    {
      "row": "all density SD and IQR rows",
      "claim": "The dominant failure is not a centre mechanism error. The means and medians are already close; the row pattern is a population-variance error from non-identified products and net-turnover combinations.",
      "how_to_check": "Run a surrogate-side variance decomposition or ablation: clamp/correlate the product factors and local cap/turnover factors while keeping fitted medians. The falsifier is simple: if SD rows do not fall and q25/q75 do not move inward, this identifiability diagnosis is wrong."
    }
  ]
}
```