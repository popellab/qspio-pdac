From this scaling lens, I would not spend effort on a single centre shift. The clean density centres say the model can put the average human PDAC T-cell density in the right place. The failure is that the virtual patients are too different from each other, and one mIHC denominator is not behaving like a histology denominator.

The day-21 denominator inconsistency is partly resolvable from the generated observable code. At day 21, `cd4_pct` and `treg_pct` use the same `nucleated_total_T` denominator as `cd8_pct` and are not 50× low. So I would not call the day-21 problem a global denominator error. A global denominator correction would move CD4 and Treg too. The baseline Li EUS-FNB rows still look like a denominator/ROI convention problem, because baseline CD8 density is right while CD8/all-nucleated is about 50× low. The d21 CD8 problem then needs a CD8-specific observable/compartment check.

One cheap code check stands out: `observables.py` has `V_T.CD8_TLA` and `V_T.CD8_TLA_act` as states, but they are omitted from `CD8_total_T`. Those pools are GVAX-seeded and baseline-inert, so this omission can selectively depress post-GVAX CD8 rows without moving baseline density rows or CD4/Treg rows. Because the Li rows are labelled non-LA, inclusion may or may not be biologically correct; that is exactly why it is a useful discriminator.

For the dominant over-dispersion, my strongest scaling diagnosis is that uncertainty from submodels and exploratory human/murine estimates is being used as patient-to-patient biological variation. I reduced the CD8 local balance to the rate laws in `Teff_module` and used the live centres for `k_CD8_T_pro`, `k_CD8_death`, `rho_CD8_max`, and the code-commented CD8 crowding scale. With the fitted density set to the observed CD8 scale, independent lognormal draws of the live per-cell rate CVs widen the density cloud without moving the median. Narrowing those patient-level rate CVs to about one-third collapses the IQR while preserving the centre. That is the same shape as the corpus: right median, too-wide tails.

The other rate-law scaling issue I would test before retraining is the whole-tumour-volume trafficking form. CD8, CD4, Treg, NK, MDSC and macrophage entry are all driven by `V_T` times a vascular-density Hill. A human mIHC ROI samples a local perfused tissue region; it does not see a whole-tumour-volume homing flux inherited from small-animal or compartment models. A shared nonlinear vascular gate is a plausible way to make all lymphocyte lineages over-dispersed together.

```json
{
  "lens": "scaling",
  "recentre": [],
  "structural": [
    {
      "id": "S1",
      "file": "core/generated/observables.py and core/modules/aggregate_observables_module.m",
      "quote": "nucleated_total_T = V_T_C1 + V_T_C_x + CD8_total_T + V_T_Th + V_T_Th_exh + V_T_Treg + V_T_Mac_M1 + V_T_Mac_M2 + V_T_MDSC + V_T_cDC1 + V_T_cDC2 + V_T_mcDC1 + V_T_mcDC2 + V_T_qPSC + V_T_iCAF + V_T_myCAF + V_T_apCAF",
      "defect": "A whole-tumour 3D model cell inventory is being used as the mIHC segmented-nuclei ROI denominator. Baseline CD8 density is right but CD8/all-nucleated is about 50x low, so the baseline Li EUS-FNB denominator is not behaving like the histology denominator.",
      "fix": "Create an mIHC all-nucleated ROI denominator and validate it by rendering model-implied nuclei/mm2 against the histology denominator. Apply any correction separately by tissue source, especially EUS-FNB baseline versus surgical resection d21; do not apply a global 50x correction if it breaks d21 CD4/Treg.",
      "rows": [
        "cd8_pct_baseline_li2022",
        "cd8gzmb_pct_baseline_li2022",
        "cd8_pct_nonLA_gvax_d21",
        "cd4_pct_nonLA_gvax_d21",
        "treg_pct_nonLA_gvax_d21"
      ],
      "direction": "cd8_pct_baseline_li2022 and cd8gzmb_pct_baseline_li2022 up by order 50 if the denominator correction is right; a global correction would also push all d21 all-nucleated fraction rows up and is falsified if cd4_pct_nonLA_gvax_d21 and treg_pct_nonLA_gvax_d21 overshoot.",
      "severity": "high"
    },
    {
      "id": "S2",
      "file": "core/generated/observables.py",
      "quote": "CD8_total_T = V_T_CD8 + V_T_CD8_exh + V_T_CD8_pex + V_T_CD8_vic",
      "defect": "The generated pan-CD8 aggregate omits the GVAX-seeded TLA pools V_T.CD8_TLA and V_T.CD8_TLA_act. This omission is inert at baseline but can selectively depress post-GVAX CD8 fraction rows while CD4 and Treg rows sharing the same denominator remain centred.",
      "fix": "Cheap discriminator: recompute d21 CD8 rows with CD8_total_T_plus_TLA = CD8_total_T + V_T.CD8_TLA + V_T.CD8_TLA_act. If this fixes d21 CD8 without breaking other rows, either the readout should include those pools or the TLA module is over-sequestering CD8 from the non-LA compartment. If non-LA exclusion is confirmed and plus-TLA overshoots, discard this as an observable fix and treat d21 CD8 as a true CD8-rate/partition defect.",
      "rows": [
        "cd8_pct_nonLA_gvax_d21",
        "cd8_pct_nonLA_gvax_nivo_d21"
      ],
      "direction": "up; baseline CD8 density and baseline CD8 percent should be unchanged because TLA pools are GVAX-seeded and baseline-zero.",
      "severity": "medium"
    },
    {
      "id": "S3",
      "file": "notes/model/prior_table.csv plus core/modules/Teff_module.m, core/modules/Th_module.m and core/modules/Treg_module.m",
      "quote": "k_CD8_T_pro,0.119594,0.5765,cv,1/day,submodel_posterior; k_Th_pro_tumor,0.17086,0.6057,cv,1/day,submodel_posterior; k_Treg_pro_tumor,0.134817,0.5256,cv,1/day,submodel_posterior; rate expressions include k_CD8_T_pro*V_T.CD8/(1 + V_T.CD8/(rho_CD8_max*V_T + cell)), k_Th_pro_tumor*V_T.Th/(1 + V_T.Th/(rho_Th_max*V_T + cell)), and k_Treg_pro_tumor*V_T.Treg/(1 + V_T.Treg/(rho_Treg_max*V_T + cell))",
      "defect": "Submodel posterior uncertainty and broad literature/murine scaling uncertainty are being used as independent patient-to-patient random effects on per-cell proliferation and turnover. These rates enter near a net-turnover balance, so independent CVs of about 0.5 create large density tails while leaving the median correct.",
      "fix": "Split epistemic parameter uncertainty from patient-level omega. For a cheap screen, hold the submodel_posterior kinetic-rate deviations global, or shrink/correlate the patient-level deviations for the local proliferation/death/exhaustion block, then recompute corpus clouds with the existing surrogate. If the density SD rows collapse without moving centres, make this a hierarchy change rather than a rate-law retrain.",
      "rows": [
        "cd8_density_baseline_liu2015",
        "cd8_density_baseline_jansen2021_dog1neg",
        "cd8_density_baseline_jansen2021_dog1pos",
        "cd8_density_baseline_golesworthy2022",
        "cd8_treg_ratio",
        "cd4_pct_nonLA_gvax_d21",
        "treg_pct_nonLA_gvax_d21",
        "treg_density_baseline",
        "cd4_helper_density",
        "treg_fraction_baseline"
      ],
      "direction": "spread down; q25 rows up, q75 rows down, medians approximately preserved; treg_fraction_baseline down because the low-CD8 tail is removed.",
      "severity": "high"
    },
    {
      "id": "S4",
      "file": "core/modules/Teff_module.m, core/modules/Treg_module.m, core/modules/Th_module.m and core/modules/chemotaxis_module.m",
      "quote": "H_vasc = vasc_ratio^n_vasc/(1 + vasc_ratio^n_vasc); vasc_ratio = (V_T.K_vasc/V_T)/K50_vasc; CD8 influx: q_CD8_T_in*V_T*V_C.CD8*(C_total^2/(C_total^2 + K_C2_recruit))*(1-H_CXCL12_Texcl)*H_vasc; Treg influx: q_Treg_T_in*V_T*V_C.Treg*(C_total^2/(C_total^2 + K_C2_recruit))*H_vasc",
      "defect": "Blood-to-tumour trafficking scales with whole human tumour volume and a steep vascular-density Hill. mIHC density is a local ROI measurement, and human PDAC access should scale with perfused surface or local vascularised tissue, not whole-tumour volume inherited from a compartment or murine-scale homing rate. This common gate can over-dispense all lymphocyte lineages together.",
      "fix": "Before retraining, trace current virtual patients and regress lymphocyte density tails against H_vasc, vasc_ratio and V_T. If the low-density tails are vascular-gate tails, replace V_T*H_vasc with a bounded perfused-volume or vascular-surface term, or weaken the Hill, then retrain. If no correlation is present, discard this proposal.",
      "rows": [
        "cd8_density_baseline_liu2015",
        "cd8_density_baseline_jansen2021_dog1neg",
        "cd8_density_baseline_jansen2021_dog1pos",
        "cd8_density_baseline_golesworthy2022",
        "cd4_helper_density",
        "treg_density_baseline",
        "cd8_treg_ratio",
        "cd4_pct_nonLA_gvax_d21",
        "treg_pct_nonLA_gvax_d21"
      ],
      "direction": "spread down across lineages; low-vascular virtual patients move up, high-access tails move down after re-centering the trafficking scale.",
      "severity": "medium"
    }
  ],
  "not_a_mechanism_problem": [
    {
      "row": "cd8_pct_baseline_li2022",
      "claim": "With baseline CD8 density centred correctly, the approximately 50x miss in CD8/all-nucleated is a denominator or ROI-unit problem until nucleated_total_T is shown to reproduce an mIHC DAPI nuclei/mm2 denominator.",
      "how_to_check": "Compute CD8_total_T/V_T projected to cells/mm2 and nucleated_total_T/V_T projected to nuclei/mm2 for the same virtual patients; the former should match the density rows and the latter should be compared directly with segmented all-nuclei histology."
    },
    {
      "row": "cd8gzmb_pct_baseline_li2022",
      "claim": "Same denominator issue as cd8_pct_baseline_li2022; changing CD8 effector biology is not the first move because rows using the CD8 numerator without nucleated_total_T are already centred.",
      "how_to_check": "Recompute the row with the candidate mIHC ROI denominator while leaving V_T.CD8 unchanged."
    },
    {
      "row": "treg_fraction_baseline",
      "claim": "This is the over-dispersed CD8/T-cell denominator tail viewed through a ratio, not a Treg centre defect; the model's own density medians reproduce the observed ratio of medians.",
      "how_to_check": "Clamp or shrink the patient-level lymphocyte-rate deviations and verify that the ratio tail and median fall while V_T.Treg density remains near its current centre."
    }
  ]
}
```