I do not see a defensible **myeloid re-centring** that would fix this corpus. Lowering TAM or MDSC recruitment would mostly move already-correct lymphocyte centres, and the 50x baseline all-nucleated denominator error is too large to be explained by macrophages, MDSCs, or DCs alone.

The myeloid code-level problem I would test first is different: several soluble suppressive mediators are written so that their “concentration” depends on **whole-tumour cell count**, not local cell density. In a reduced algebraic steady state, with fixed cancer/MDSC/TAM density, the current CCL2/IL10/IL12/ArgI/NO form gives `d log mediator / d log V_T ≈ 1`; a true local concentration should give ~0. With the tumour-diameter prior alone, `sigma_log(volume) ≈ 3 * 0.31 = 0.93`, so this can inject almost a log-unit of patient-to-patient variation into myeloid gates before any biology changes. At an EC50 gate that maps identical local biology from roughly H=0.35 to H=0.65 over the interquartile volume range. That is exactly the kind of “right centre, too-wide cloud” failure seen here.

Separately, the day-21 CD8-percent inconsistency has a cheap aggregate explanation in the generated observables: GVAX/TLA CD8 pools exist as states but are not in `CD8_total_T` or `nucleated_total_T`. That is not a myeloid mechanism, but it is a code-level aggregate defect that specifically moves CD8 percent at day 21 while leaving baseline almost untouched.

```json
{
  "lens": "myeloid",
  "recentre": [],
  "structural": [
    {
      "id": "S1",
      "file": "core/generated/observables.py",
      "quote": "CD8_total_T = V_T_CD8 + V_T_CD8_exh + V_T_CD8_pex + V_T_CD8_vic",
      "defect": "The GVAX/TLA CD8 pools V_T.CD8_TLA and V_T.CD8_TLA_act are states but are omitted from CD8_total_T, Tcell_total_T, lymphocyte_total_T and nucleated_total_T. Baseline TLA pools are zero, but day-21 GVAX scenarios can sequester CD8 into these omitted pools, making CD8 percent specifically too low while CD4 and Treg percents can remain plausible.",
      "fix": "Add V_T_CD8_TLA and V_T_CD8_TLA_act to CD8_total_T and to the all-nucleated/T-cell aggregate denominators. If CD8_TLA_act is intended to be GZMB-positive, also add it to any CD8GZMB day-21 numerator.",
      "rows": [
        "cd8_pct_nonLA_gvax_d21",
        "cd8_pct_nonLA_gvax_nivo_d21"
      ],
      "direction": "up for CD8 percent at day 21; very small downward denominator-only movement for cd4_pct_nonLA_gvax_d21 and treg_pct_nonLA_gvax_d21 if the omitted TLA pools are large; no baseline movement if TLA pools remain zero",
      "severity": "high"
    },
    {
      "id": "S2",
      "file": "core/modules/macrophage_module.m; core/modules/MDSC_module.m",
      "quote": "set(reaction,'ReactionRate','k_CCL2_sec*C_total'); set(reaction,'ReactionRate','k_CCL2_deg*V_T.CCL2'); set(reaction,'ReactionRate','k_IL10_sec*V_T.Mac_M2'); set(reaction,'ReactionRate','k_IL10_deg*V_T.IL10'); set(reaction,'ReactionRate','k_ArgI_sec*V_T.MDSC'); set(reaction,'ReactionRate','k_ArgI_deg*V_T.ArgI')",
      "defect": "Several myeloid mediator species are treated as concentrations in their Hill gates, but their steady states scale with total cell number because secretion is proportional to whole-tumour cell counts and the first-order sink lacks the tumour-volume factor used elsewhere for TGFb, IL6, CXCL12 and IL1. This makes local CCL2, IL10, IL12, NO and ArgI gates vary with tumour size at fixed cell density, injecting non-biological patient-to-patient spread into MDSC recruitment, TAM polarization, APC suppression and Treg-mediated CD8 exhaustion.",
      "fix": "Use one consistent concentration convention. In the existing amount-form style, keep per-cell secretion as amount/time and change first-order sinks to k_deg*mediator*V_T for CCL2, IL10, IL12, NO and ArgI. Equivalently, use concentration-form sources k_sec*cell_count/V_T with k_deg*mediator sinks. Then re-anchor the affected secretion rates after checking the centre.",
      "rows": [
        "cd8_density_baseline_liu2015",
        "cd8_density_baseline_jansen2021_dog1neg",
        "cd8_density_baseline_jansen2021_dog1pos",
        "cd8_density_baseline_golesworthy2022",
        "cd8_treg_ratio",
        "cd4_pct_nonLA_gvax_d21",
        "treg_pct_nonLA_gvax_d21",
        "treg_fraction_baseline"
      ],
      "direction": "compress population spread: sd rows down; q25 rows generally up where the model has low tails; q75 rows generally down where the model has high tails; treg_fraction_baseline median down because the CD8-left-tail ratio artifact is reduced",
      "severity": "high"
    },
    {
      "id": "S3",
      "file": "core/modules/MDSC_module.m",
      "quote": "addrule(model,'H_MDSC = 1-(1-H_NO)*(1-H_ArgI_Teff)','repeatedAssignment'); model_rules(i).Rule = insertAfter(model_rules(i).Rule, ['(1-H_PD1_' cancer_types{j} ')'], '*(1-H_MDSC)');",
      "defect": "MDSC/arginase/NO suppression has an implicit Emax of 1 on CD8 killing and therefore on R_Tcell-driven antigen/DAMP feedback. In myeloid-high virtual patients, small changes in ArgI or NO can drive residual killing and antigen release nearly to zero, creating a low-T-cell tail rather than a graded suppressive phenotype.",
      "fix": "Replace the hard multiplier with a bounded effect, e.g. *(1 - Emax_MDSC_Teff*H_MDSC) with Emax_MDSC_Teff < 1, and fit or anchor Emax separately from the ArgI/NO EC50s. Falsify before retraining by checking whether the low CD8-density tail is enriched for H_MDSC near 1; if not, do not batch this change.",
      "rows": [
        "cd8_density_baseline_liu2015",
        "cd8_density_baseline_jansen2021_dog1neg",
        "cd8_density_baseline_jansen2021_dog1pos",
        "cd8_density_baseline_golesworthy2022",
        "cd8_treg_ratio",
        "treg_fraction_baseline"
      ],
      "direction": "raises the low CD8 tail and reduces ratio-driven right tails; should lower sd rows with limited movement of medians if only saturated-H_MDSC patients are affected",
      "severity": "medium"
    }
  ],
  "not_a_mechanism_problem": [
    {
      "row": "treg_fraction_baseline",
      "claim": "This is not a Treg biology miss. The model's own CD8, CD4 and Treg density medians reproduce the observed Foxp3/CD3 ratio; the row is high because an over-wide CD8 left tail makes Treg/(CD8+CD4) heavy-tailed.",
      "how_to_check": "Recompute the row from ratios of per-patient virtual samples versus the ratio of density medians; it should move when the CD8/CD4/Treg population spread is compressed."
    },
    {
      "row": "cd8_pct_baseline_li2022",
      "claim": "As a myeloid mechanism this is not credible: CD8 density is already right, and macrophage/MDSC/DC membership cannot explain a roughly 50x all-nucleated denominator excess. Missing B cells, endothelial cells and pericytes would move the denominator in the opposite direction.",
      "how_to_check": "Decompose nucleated_total_T by lineage at baseline and recompute CD8/nucleated after excluding Mac_M1, Mac_M2, MDSC and DC pools. If the row remains tens-fold low, the defect is aggregate/unit/ROI composition, not myeloid suppression."
    },
    {
      "row": "cd8gzmb_pct_baseline_li2022",
      "claim": "Same denominator issue as cd8_pct_baseline_li2022: the numerator mapping differs, but both baseline Li rows share nucleated_total_T and are about 50x low while density numerators are not.",
      "how_to_check": "Use the same lineage decomposition and compare projected total nucleated areal density nucleated_total_T/V_T*(section_thickness+cell_diameter) against histology-scale nuclear densities."
    }
  ]
}
```