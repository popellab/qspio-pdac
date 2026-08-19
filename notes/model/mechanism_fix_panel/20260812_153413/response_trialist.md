The trial-biopsy lens points me first to the readout layer, not to a CD8 or Treg rate.

For the Li 2022 baseline rows, I would not interpret the 50-fold miss as baseline CD8 biology. Those pre-treatment values come from EUS-FNB biopsy material. On those slides, “% of all nucleated cells” is a DAPI/nuclear-segmentation denominator inside small, selected, evaluable biopsy ROIs. It is not the same object as a whole-tumour 3D inventory summed over cancer, dead cancer, T cells, macrophages, MDSC, DCs and CAFs. The fact that day-21 resection CD4 and Treg percentages can be close while the baseline biopsy CD8 percentages are 50-fold low argues against a universal denominator scale error. It argues for a tissue-source/ROI denominator problem: baseline biopsy and post-treatment resection should not be composed through the same `nucleated_total_T` observable.

The day-21 CD8 problem is different. In the post-GVAX resection rows, the denominator cannot be 50-fold wrong, because CD4 and Treg percentages using that denominator are roughly in range. The remaining CD8-specific miss should be checked against the post-vaccine CD8 compartment composition. In `observables.py`, the model has `V_T.CD8_TLA` and `V_T.CD8_TLA_act` states, but `CD8_total_T` omits them. If those pools are nonzero after GVAX, then the observable may be throwing away exactly the vaccine-induced CD8 population. If those species truly mean pathologist-defined lymphoid aggregates, excluding them from the non-LA Li rows is correct; if they are a model activation niche rather than an anatomic LA mask, the observable is too strict.

For the global over-dispersion, I see two clinically plausible layers. The cheap one is cohort/ROI conditioning: the sources are resection/TMA/trial-biopsy cohorts with pathologist-selected viable tumour ROIs, not an unconditioned draw from all virtual PDAC patients. If the current cloud is being compared directly to every cohort’s SD/IQR, it will naturally be wider than resectable, tissue-adequate, non-LA histology cohorts. That should be tested as a post-processing/readout operator before retraining anything. If that does not shrink the width enough, then I would pay for the mechanistic change: the three T-cell lineages have independent self-niches and independently sampled rate/influx parameters. Real mIHC slides usually show a shared “inflamed vs excluded” axis and a finite non-LA lymphocyte occupancy. A shared lymphocyte niche/crowding term would reduce q25/q75 spread while leaving centres approximately intact.

I would not re-centre a single parameter for this pattern. A single prior-centre move cannot selectively halve population spread while preserving four independent density centres.

```json
{
  "lens": "trialist",
  "recentre": [],
  "structural": [
    {
      "id": "S1",
      "file": "core/generated/observables.py; calibration_targets/baseline_no_treatment/cd8_pct_baseline_li2022_PDAC_deriv001.yaml; calibration_targets/baseline_no_treatment/cd8gzmb_pct_baseline_li2022_PDAC_deriv001.yaml",
      "quote": "nucleated_total_T = V_T_C1 + V_T_C_x + CD8_total_T + V_T_Th + V_T_Th_exh + V_T_Treg + V_T_Mac_M1 + V_T_Mac_M2 + V_T_MDSC + V_T_cDC1 + V_T_cDC2 + V_T_mcDC1 + V_T_mcDC2 + V_T_qPSC + V_T_iCAF + V_T_myCAF + V_T_apCAF; return numerator / species_dict['nucleated_total_T']",
      "defect": "The Li baseline rows are pre-treatment EUS-FNB biopsy mIHC percentages, but the model uses the same whole-tumour 3D nucleated-cell aggregate used for resection readouts. A biopsy DAPI denominator is a selected 2D ROI nuclear count; it is not this aggregate, and it should not include non-DAPI/necrotic pools such as C_x.",
      "fix": "Create a tissue-source-specific mIHC denominator. For resection non-LA rows, revalidate the current aggregate after excluding non-DAPI pools such as V_T.C_x. For Li baseline EUS-FNB rows, either mark the percentage rows as biopsy-denominator targets with a biopsy-cellularity/ROI factor or remove them from mechanism calibration and keep only absolute/density evidence. Do not apply a global 50x denominator scale.",
      "rows": [
        "cd8_pct_baseline_li2022",
        "cd8gzmb_pct_baseline_li2022"
      ],
      "direction": "up for both baseline Li percentage rows; density rows should not move",
      "severity": "high"
    },
    {
      "id": "S2",
      "file": "core/generated/observables.py",
      "quote": "CD8_total_T = V_T_CD8 + V_T_CD8_exh + V_T_CD8_pex + V_T_CD8_vic",
      "defect": "The generated CD8 mIHC numerator omits V_T.CD8_TLA and V_T.CD8_TLA_act. Those pools are GVAX-seeded and therefore can create a post-treatment CD8-specific miss while leaving CD4 and Treg denominator checks intact.",
      "fix": "Recompute the day-21 CD8 percentage rows with an alternate CD8 observable that includes V_T.CD8_TLA and V_T.CD8_TLA_act, and include those same cells in the all-nucleated denominator. If this rescues the d21 CD8 rows, decide whether the TLA species are truly pathologist-defined lymphoid aggregates. If yes, keep them excluded and adjust TLA sequestration/egress as a rate-law issue; if no, use the inclusive CD8 observable for the Li non-LA readout.",
      "rows": [
        "cd8_pct_nonLA_gvax_d21",
        "cd8_pct_nonLA_gvax_nivo_d21"
      ],
      "direction": "up for post-GVAX CD8 percentage rows; little or no movement expected for CD4_pct_nonLA_gvax_d21, treg_pct_nonLA_gvax_d21, or baseline density rows",
      "severity": "high"
    },
    {
      "id": "S3",
      "file": "calibration_targets/*/*.yaml; core/generated/observables.py; readout h_r population-composition layer",
      "quote": "Example target code: numerator = species_dict['CD4_total_T']; return numerator / species_dict['nucleated_total_T']",
      "defect": "The readout functions ignore study context. Resection/TMA/GVAX trial specimens are resectable, tissue-adequate, pathologist-selected viable non-LA ROIs, but the model quantiles appear to use the unconditioned virtual-patient cloud. That inflates patient-to-patient spread without necessarily moving the median.",
      "fix": "Before computing each study's quantiles or SD, apply a cohort/ROI operator keyed to experimental_context: resection versus EUS-FNB biopsy, resectable stage, viable non-LA ROI, and adequate cellularity. First test this as pure post-processing on the existing simulator/emulator cloud by filtering or weighting patients using tumour size, V_T, C_total/V_T, phi_collagen and nucleated-cell density. If this cannot reduce the spread rows by about twofold with minimal median movement, then the spread is mechanistic rather than cohort-composition.",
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
        "cd4_helper_density"
      ],
      "direction": "spread down; lower quantiles up and upper quantiles down; medians should move little",
      "severity": "high"
    },
    {
      "id": "S4",
      "file": "core/modules/Teff_module.m; core/modules/Th_module.m; core/modules/Treg_module.m",
      "quote": "CD8: k_CD8_T_pro*V_T.CD8/(1 + V_T.CD8/(rho_CD8_max*V_T + cell)); Th: k_Th_pro_tumor*V_T.Th/(1 + V_T.Th/(rho_Th_max*V_T + cell)); Treg: k_Treg_pro_tumor*V_T.Treg/(1 + V_T.Treg/(rho_Treg_max*V_T + cell))",
      "defect": "The three non-LA T-cell lineages have independent self-niches. Real resection mIHC more often shows a shared inflamed-versus-excluded tumour state with a finite lymphocyte occupancy; independent lineage-specific niches let virtual patients develop tails that are not seen in the biopsy/resection cohorts.",
      "fix": "Add a shared lymphocyte-density constraint to local T-cell renewal or death, for example a shared crowding death proportional to each lineage times lymphocyte_total_T/(rho_Lymph_crowd*V_T), or a shared occupancy factor multiplying local proliferation. I would only pay the full re-simulation/retraining cost after S3 fails in post-processing.",
      "rows": [
        "cd8_density_baseline_liu2015",
        "cd8_density_baseline_jansen2021_dog1neg",
        "cd8_density_baseline_jansen2021_dog1pos",
        "cd8_density_baseline_golesworthy2022",
        "cd8_treg_ratio",
        "treg_fraction_baseline",
        "cd4_pct_nonLA_gvax_d21",
        "treg_pct_nonLA_gvax_d21",
        "treg_density_baseline",
        "cd4_helper_density"
      ],
      "direction": "spread down across CD8/CD4/Treg; q25 up and q75 down; treg_fraction_baseline down because the low-CD8 left tail is clipped",
      "severity": "medium"
    }
  ],
  "not_a_mechanism_problem": [
    {
      "row": "treg_fraction_baseline",
      "claim": "This is not a Treg biology miss. The model's own density medians give 16.7/(231 + 90.6 + 16.7) = 0.049, essentially the observed 0.0515; the miss is the population ratio tail created by over-dispersed CD8/CD4.",
      "how_to_check": "Recompute the row after any spread-compressing change. It should fall without changing k_Treg_pro, k_Treg_death, k_Th_to_Treg or Treg trafficking."
    },
    {
      "row": "cd8_pct_baseline_li2022 and cd8gzmb_pct_baseline_li2022",
      "claim": "These are biopsy-denominator/convention rows, not evidence for a 50-fold CD8 deficit. The same baseline model CD8 numerator matches independent density rows, while the Li baseline percentage rows uniquely use the EUS-FNB all-nucleated denominator.",
      "how_to_check": "Compute model CD8 density and CD8 percentage in the same virtual patients, infer nucleated cells/mm2, and compare that inferred denominator to actual DAPI nuclear densities from the Li biopsy images or QC masks. Then repeat for day-21 resections; the denominator error should be biopsy-specific if this claim is right."
    },
    {
      "row": "cd8_density_baseline_jansen2021_dog1neg and cd8_density_baseline_jansen2021_dog1pos spread rows",
      "claim": "The printed +/- 15 and +/- 33 in Jansen are SEMs, not patient SDs. If any corpus row is treating those numbers as patient SD rather than as uncertainty on the mean, that part of the over-dispersion signal is a target-convention bug.",
      "how_to_check": "Audit the row construction. The patient SD implied by the paper is approximately 15*sqrt(368) and 33*sqrt(76), both about 288 cells/mm2. The model expectation for the printed SEM should be model population SD divided by sqrt(n), not the raw model population SD."
    }
  ]
}
```