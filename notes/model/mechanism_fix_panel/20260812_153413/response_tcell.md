From a TIL-phenotype view, I would not start by re-centring a T-cell parameter. The medians are already where the stains put them. The failure looks like a virtual-patient generator that is allowing too many mutually independent “hot” and “cold” T-cell kinetic programmes, not like wrong average CD8, CD4 or Treg biology.

The local T-cell renewal code has exactly the shape that gives this. For example, Treg in tumour is governed by a saturating local renewal term and a linear death term: `k_Treg_pro_tumor*Treg/(1+Treg/(rho_Treg_max*V_T)) - k_Treg_death*Treg`, plus influx/conversion. Reducing that to one density state, and centring it at the model’s own Treg density median, the observed Treg level is a small residual between two larger opposing fluxes. With the quoted prior spreads alone, I get q25/q50/q75 around 0.40/0.87/2.45 of target. That is the corpus pattern: correct median, q25 too low, q75 too high. It is not a Treg-specific programme; it is the same kind of independent kinetic/cap variation repeated through CD8, Th and Treg.

In a resection specimen, pan-CD8 IHC and flow do not see only the tumour-reactive effector clone. They see bystander/resident CD8, exhausted CD8, TCF1-like progenitor exhausted cells, and vaccine-expanded activated cells if those cells are physically in the ROI. The model gives CD4 a live tumour immunosurveillance seed but explicitly removed the analogous CD8 seed. That is a plausible source of the almost-no-CD8 left tail that then inflates Treg/(CD8+CD4).

On the Li baseline CD8 percentage rows, I would not spend wet-lab effort on CD8 activation or exhaustion. The same numerator matches CD8 density rows, so those baseline percent rows are a denominator/ROI/unit problem. The day-21 inconsistency is not resolved by the code: `nucleated_total_T` is the same aggregate expression at baseline and day 21. Therefore the apparently acceptable day-21 CD4/Treg percentages do not prove the denominator becomes correct; they could just be compensating CD4/Treg overproduction in the resection scenario. CD8 at day 21 then has an additional CD8-specific defect: either vaccine-expanded CD8 is hidden in TLA species not counted by `CD8_total_T`, or the non-LA CD8 expansion mechanism is too weak.

```json
{
  "lens": "tcell",
  "recentre": [],
  "structural": [
    {
      "id": "S1",
      "file": "notes/model/prior_table.csv",
      "quote": "k_CD8_T_pro,0.119594,0.5765,cv,1/day; k_Th_pro_tumor,0.17086,0.6057,cv,1/day; k_Treg_pro_tumor,0.134817,0.5256,cv,1/day; rho_Treg_max,1300000.0,1.5,sigma_log,cell/milliliter; rho_pex_max,10000000.0,1.5,sigma_log,cell/milliliter",
      "defect": "T-cell kinetic and niche-cap uncertainty is being used as independent patient-to-patient phenotype variation. A one-state Treg reduction of the quoted renewal law, centred at 16.7 cells/mm2, gives q25/q50/q75 about 0.40/0.87/2.45 from these spreads alone, i.e. the observed median-correct but tail-wide pattern.",
      "fix": "Surrogate-unaffected first test: move T-cell kinetic constants and lineage cap parameters to a global epistemic layer, or tie them to one or two correlated latent T-cell-inflamed/exhausted patient programmes instead of independent omegas.",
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
      "direction": "spread down; q25 up and q75 down with medians approximately preserved; treg_fraction_baseline down because the low-CD8 denominator tail is removed",
      "severity": "high"
    },
    {
      "id": "S2",
      "file": "core/modules/Teff_module.m; core/modules/Th_module.m; core/modules/Treg_module.m",
      "quote": "CD8 death: k_CD8_death*V_T.CD8*(1 + V_T.CD8/(rho_CD8_crowd*V_T + cell)); Th death: k_CD4_death*V_T.Th; Treg death: k_Treg_death*V_T.Treg",
      "defect": "The live T-cell lineages do not share a tumour lymphocyte niche. CD8 has only self-crowding; Th and Treg have no crowding term. Independent lineage renewal plus independent caps permits unrealistically hot CD8, CD4 and Treg patients instead of the correlated total-TIL constraint seen by flow/scRNA in PDAC specimens.",
      "fix": "Rate-law change, retraining required: put a shared live lymphocyte density term, for example 1 + Tcell_total_T/(rho_Tcell_crowd*V_T + cell), on tumour-local CD8, Th and Treg death or equivalently in the renewal denominators. Infer rho_Tcell_crowd from the density rows, then refit influxes to retain medians.",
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
      "direction": "upper tails and sd down across CD8, CD4 and Treg; ratio tails down after refit",
      "severity": "medium"
    },
    {
      "id": "S3",
      "file": "core/modules/Teff_module.m",
      "quote": "k_CD8_seed REMOVED 2026-07-13 ... the collapse branch no longer exists and the seed was commented out; CD4 analog k_Th_seed ... is deliberately RETAINED and live",
      "defect": "Pan-CD8 IHC and flow count bystander/resident-memory CD8 as well as tumour-reactive clones. The model gives CD4 a cancer-gated immunosurveillance seed but removed the analogous CD8 floor, so low-priming virtual patients can carry almost no CD8 and produce the left-tail amplified Treg fraction.",
      "fix": "Rate-law change, retraining required: add a non-killing CD8_bystander or restore a small cancer-gated CD8 seed, e.g. null -> V_T.CD8_bystander at k_CD8_bystander_seed*V_T*C_total^2/(C_total^2+K_C2_recruit)*(1-H_CXCL12_Texcl)*H_vasc. Count it in pan-CD8 observables but not in k_C_Tcell_eff or IFNg secretion unless activated.",
      "rows": [
        "cd8_density_baseline_liu2015",
        "cd8_density_baseline_jansen2021_dog1neg",
        "cd8_density_baseline_jansen2021_dog1pos",
        "cd8_density_baseline_golesworthy2022",
        "cd8_pct_nonLA_gvax_d21",
        "cd8_pct_nonLA_gvax_nivo_d21",
        "treg_fraction_baseline",
        "cd8_treg_ratio"
      ],
      "direction": "CD8 q25 and day-21 CD8 percent rows up; CD8 sd down after refit; treg_fraction_baseline down",
      "severity": "high"
    },
    {
      "id": "S4",
      "file": "core/generated/observables.py",
      "quote": "CD8_total_T = V_T_CD8 + V_T_CD8_exh + V_T_CD8_pex + V_T_CD8_vic; nucleated_total_T = V_T_C1 + V_T_C_x + CD8_total_T + ...",
      "defect": "The generated pan-CD8 total excludes V_T.CD8_TLA and V_T.CD8_TLA_act. If the GVAX response is being stored in these TLA activation pools, the d21 pan-CD8 mIHC rows can be low even though the model made vaccine-expanded CD8 cells.",
      "fix": "Observable-only diagnostic, minutes: recompute d21 CD8 fractions with V_T.CD8_TLA and V_T.CD8_TLA_act included in the pan-CD8 numerator, and included in the all-nucleated denominator if the ROI is not truly non-LA. If this fixes d21 CD8, either the target ROI is not matching the model TLA exclusion or TLA egress to non-LA CD8 is too weak.",
      "rows": [
        "cd8_pct_nonLA_gvax_d21",
        "cd8_pct_nonLA_gvax_nivo_d21"
      ],
      "direction": "up at d21; baseline unchanged because TLA pools are GVAX-seeded",
      "severity": "medium"
    }
  ],
  "not_a_mechanism_problem": [
    {
      "row": "cd8_pct_baseline_li2022 and cd8gzmb_pct_baseline_li2022",
      "claim": "These are not baseline CD8 biology failures. The same CD8 numerator matches independent density rows, so the approximately 50x miss is the all-nucleated denominator/ROI/unit composition. The code uses the same nucleated_total_T expression at baseline and d21, so the apparently acceptable d21 CD4 and Treg fractions cannot by themselves prove the denominator is fixed; they may be compensating numerator overproduction in the resection scenario.",
      "how_to_check": "Without new simulations, compute nucleated_total_T/V_T as a DAPI nuclei per mm2 equivalent for the fitted cloud and compare it with the all-nucleated density implied by observed CD8 density divided by Li2022 CD8 percent. Also recompute the Li percent rows with C_x excluded and with a histology-calibrated non-LA cellularity denominator."
    },
    {
      "row": "treg_fraction_baseline",
      "claim": "Not a Treg mechanism problem. The model Treg, CD8 and CD4 density medians imply the observed Foxp3/CD3 ratio, while the population median of Treg/(CD8+CD4+Treg) is high because the CD8 left tail is too heavy.",
      "how_to_check": "Recompute the row as the ratio of population medians, or repeat the virtual-population summary after truncating/flooring the low-CD8 tail; it should move toward 0.05 without changing Treg kinetics."
    }
  ]
}
```