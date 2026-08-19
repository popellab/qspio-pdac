From a stromal/ECM lens, I see two separable failures.

First, the Li baseline CD8 “% all nucleated cells” rows should be treated as a denominator/composition problem before any CD8 biology is touched. The code denominator is a whole-tumour inventory including dead cancer plus all qPSC/iCAF/myCAF/apCAF pools. The Li baseline material is an EUS-FNB biopsy ROI. Those are not the same sampling object. Because the CD8 density rows using the same CD8 numerator are centred correctly, the baseline CD8% failure is not a stromal exclusion numerator defect; it is the “all nucleated cells” denominator being composed from the wrong compartment/sampling frame.

Second, the CAF subsystem has a strong structural source of population over-dispersion. The code comments call `f_apCAF_of_total` and `f_iCAF_of_non_apCAF` a stick-breaking simplex, but the simulator uses the raw parameters directly. In the supplied prior table these are `sigma_log` variables with medians 0.1 and 0.222 and spreads 18 and 7. In a reduced check using those live values literally, about 45% of draws have `f_apCAF_of_total > 1`, about 41% have `f_iCAF_of_non_apCAF > 1`, and about 68% give a negative iCAF or myCAF carrying cap. For the reduced CAF equation

`dM/dt = k_myCAF_prolif*M*(1 - M/K_my) - k_myCAF_death*M`

a negative `K_my` makes the quadratic term positive, not limiting. Since `k_myCAF_prolif - k_myCAF_death` is positive at the operating point, that branch has no finite positive stromal fixed point. That is exactly the kind of mechanism that can preserve a median while creating an excessive high-stroma/high-denominator tail and excessive lymphocyte-density spread.

Finally, the CXCL12 gate is placed on entry into `V_T.CD8` and `V_T.Th`, but `V_T` is also the compartment whose cell counts are compared with non-LA tumour/stromal mIHC densities. In PDAC, CXCL12-rich CAF stroma excludes T cells from cancer nests; it does not necessarily make stromal CD8 invisible to a non-LA ROI count. The code turns spatial mislocalisation into absence from the counted tumour compartment. That will inflate CD8/Th left tails and ratio tails. The d21 inconsistency is therefore not a scenario-specific aggregate in the code: the same denominator is used. It is most consistent with baseline biopsy denominator mismatch plus a CD8-specific counted-pool problem under stromal exclusion.

```json
{
  "lens": "stroma",
  "recentre": [
    {
      "parameter": "CXCL12_50_Texcl",
      "step_prior_sd": 2.0,
      "rows": [
        "cd8_pct_nonLA_gvax_d21",
        "cd8_pct_nonLA_gvax_nivo_d21",
        "cd4_pct_nonLA_gvax_d21",
        "treg_fraction_baseline"
      ],
      "direction": "CD8/Th lower-tail up; Treg/(CD8+CD4) ratio tail down",
      "why": "Cheap screen for whether iCAF/CXCL12 is being used as a whole-tumour absence gate rather than a cancer-nest localisation gate.",
      "confidence": "low"
    }
  ],
  "structural": [
    {
      "id": "S1",
      "file": "core/generated/observables.py",
      "quote": "nucleated_total_T = V_T_C1 + V_T_C_x + CD8_total_T + V_T_Th + V_T_Th_exh + V_T_Treg + V_T_Mac_M1 + V_T_Mac_M2 + V_T_MDSC + V_T_cDC1 + V_T_cDC2 + V_T_mcDC1 + V_T_mcDC2 + V_T_qPSC + V_T_iCAF + V_T_myCAF + V_T_apCAF",
      "defect": "The mIHC all-nucleated-cell denominator is implemented as the whole-tumour desmoplastic cell inventory, including dead cancer and all PSC/CAF pools. The Li baseline rows are EUS-FNB biopsy ROI denominators, not whole-resection stromal inventories; with CD8 density centred correctly, this isolates the baseline CD8% failure to denominator composition/sampling.",
      "fix": "Add a target-specific mIHC biopsy denominator. First minute test: recompute Li baseline fractions after excluding V_T.C_x and sweeping qPSC/CAF sampling weights from 0 to full inclusion. Apply the change globally only if d21 CD4/Treg rows remain acceptable; otherwise restrict it to EUS-FNB baseline rows.",
      "rows": [
        "cd8_pct_baseline_li2022",
        "cd8gzmb_pct_baseline_li2022"
      ],
      "severity": "high"
    },
    {
      "id": "S2",
      "file": "core/modules/fibroblast_module_enhanced.m",
      "quote": "k_myCAF_prolif*V_T.myCAF*(1 - V_T.myCAF/((1 - f_apCAF_of_total)*(1 - f_iCAF_of_non_apCAF)*(f_stroma_max*C_total + K_stiff_niche*H_stiff_fib) + cell))",
      "defect": "The CAF subtype fractions are used as raw unbounded parameters although the comments require a 0-1 stick-breaking simplex. Out-of-range draws make subtype caps negative; then the logistic CAF term becomes a positive quadratic source rather than a carrying-capacity brake, creating extreme stromal/ECM tails and excessive lymphocyte-density spread.",
      "fix": "Replace raw f_apCAF_of_total and f_iCAF_of_non_apCAF by bounded logit stick-breaking variables inside the simulator, or hard-enforce 0<f<1 before cap construction. Falsify before retraining by checking fitted-cloud cap signs and testing whether negative or extreme caps coincide with high CAF/nucleated denominator and lymphocyte spread tails.",
      "rows": [
        "cd8_density_baseline_liu2015",
        "cd8_density_baseline_jansen2021_dog1neg",
        "cd8_density_baseline_jansen2021_dog1pos",
        "cd8_density_baseline_golesworthy2022",
        "cd8_treg_ratio",
        "cd4_pct_nonLA_gvax_d21",
        "treg_pct_nonLA_gvax_d21",
        "treg_density_baseline",
        "cd4_helper_density"
      ],
      "severity": "high"
    },
    {
      "id": "S3",
      "file": "core/modules/Teff_module.m",
      "quote": "q_CD8_T_in*V_T*V_C.CD8*(C_total^2/(C_total^2 + K_C2_recruit))*(1-H_CXCL12_Texcl)*H_vasc",
      "defect": "CXCL12-mediated CAF exclusion is applied to entry into the counted whole-tumour CD8 pool. But the model's V_T density readouts count stromal/non-LA CD8, and PDAC CXCL12 exclusion is primarily a localisation/contact barrier to cancer nests. This converts spatial exclusion into absence, exaggerating CD8/Th left tails and the Treg-ratio heavy tail.",
      "fix": "Split counted stromal T cells from cancer-nest-accessible T cells, or remove (1-H_CXCL12_Texcl) from whole-region CD8/Th recruitment and apply the CXCL12/pore barrier to killing/contact access. Count both stromal and accessible CD8 in CD8_total_T; let only the accessible pool kill.",
      "rows": [
        "cd8_pct_nonLA_gvax_d21",
        "cd8_pct_nonLA_gvax_nivo_d21",
        "cd8_density_baseline_liu2015",
        "cd8_density_baseline_golesworthy2022",
        "cd4_pct_nonLA_gvax_d21",
        "treg_fraction_baseline"
      ],
      "severity": "medium"
    }
  ],
  "not_a_mechanism_problem": [
    {
      "row": "cd8_pct_baseline_li2022",
      "claim": "This is primarily a denominator/sampling issue: CD8 density rows using the same numerator are centred, while the fraction row uses whole-tumour nucleated_total_T for an EUS-FNB mIHC ROI.",
      "how_to_check": "Decompose nucleated_total_T by component in the 250-patient cloud and recompute the row with biopsy-style denominators excluding C_x and varying qPSC/CAF inclusion."
    },
    {
      "row": "cd8gzmb_pct_baseline_li2022",
      "claim": "Same denominator issue as cd8_pct_baseline_li2022; changing CD8 effector biology would also move density rows that are already centred.",
      "how_to_check": "Reuse the same denominator recomposition as for cd8_pct_baseline_li2022, with numerator V_T.CD8 unchanged."
    },
    {
      "row": "treg_fraction_baseline",
      "claim": "Not a Treg biology defect; it is the stromal/CD8 over-dispersion left tail amplified through Treg/(CD8+CD4).",
      "how_to_check": "Recompute the ratio after fixing or clipping the CD8/Th low-tail drivers; Treg density and Treg/CD4 should not need a Treg-specific rate change."
    }
  ]
}
```