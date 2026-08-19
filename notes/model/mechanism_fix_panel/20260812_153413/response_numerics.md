I am not proposing a single-parameter re-centering. The code problems I see are mostly composition/rate-law problems that create tails while leaving medians tunable.

The first cheap thing I would test is the mIHC denominator. The installed observable defines `nucleated_total_T` as a whole-tumour aggregate including viable cancer, dead cancer, T cells, myeloid cells, DCs and all PSC/CAF pools:

`nucleated_total_T = V_T_C1 + V_T_C_x + CD8_total_T + V_T_Th + V_T_Th_exh + V_T_Treg + V_T_Mac_M1 + V_T_Mac_M2 + V_T_MDSC + V_T_cDC1 + V_T_cDC2 + V_T_mcDC1 + V_T_mcDC2 + V_T_qPSC + V_T_iCAF + V_T_myCAF + V_T_apCAF`

That is not obviously the same object as “DAPI+ all nucleated cells in an mIHC ROI”. The immediately suspicious term is `V_T.C_x`: a dead-cell compartment is being counted as a nucleated denominator. If that pool is large in the diagnosis attractor, it directly explains low CD8% with correct CD8 density. This is cheap: decompose `nucleated_total_T` in the fitted cloud and recompute Li baseline percent rows with a viable-cell mIHC denominator. If `C_x` is small, this specific fix is falsified, but the decomposition will show which compartment is making the 50x denominator.

The second cheap thing is CD8-specific and explains the day-21 inconsistency from code. The generated state list contains treatment/TLA CD8 pools, `V_T.CD8_TLA` and `V_T.CD8_TLA_act`, but `CD8_total_T` excludes them:

`CD8_total_T = V_T_CD8 + V_T_CD8_exh + V_T_CD8_pex + V_T_CD8_vic`

CD4 and Treg have no analogous treatment-sequestered pools in the observable. That gives exactly the shape in section 4: baseline CD8% is a denominator problem, while day-21 CD8% can stay selectively low even when CD4% and Treg% are reasonable. This is also cheap: recompute only the day-21 CD8 percent rows with `CD8_TLA` and `CD8_TLA_act` included or, if the target truly excludes lymphoid aggregates, verify that those pools are spatially excluded by construction. If the TLA pools are negligible, this explanation is falsified.

For the over-dispersion itself, the most concrete rate-law bug I see is the unbounded CAF “fraction” parameters. The comments say `f_apCAF_of_total` and `f_iCAF_of_non_apCAF` are simplex fractions in `(0,1)`, but the installed CAF proliferation caps use the raw parameters directly:

`(1 - f_apCAF_of_total)*(1 - f_iCAF_of_non_apCAF)*(f_stroma_max*C_total + K_stiff_niche*H_stiff_fib)`

and analogous expressions for iCAF/apCAF. In `prior_table.csv`, these are declared as log-normal with enormous spreads: `f_apCAF_of_total` median 0.1, `sigma_log=18`; `f_iCAF_of_non_apCAF` median 0.222, `sigma_log=7`. If those are the actual operated patient-level values, about 45% and 41% of draws respectively exceed 1. That makes subtype caps negative or nonsensical, converting “logistic cap” terms into sign-flipped sources/sinks and injecting huge stromal/cytokine/denominator variation without necessarily moving the median. This is a classic ODE assembly bug: a comment promises a bounded simplex, the rate law receives unbounded raw parameters. The falsification check is simple before retraining: sample the fitted virtual population and count negative subtype caps. If any appreciable mass has caps outside the simplex, bound these parameters with a logit/simplex transform and rerun.

A second, related over-dispersion mechanism is inconsistent concentration-volume bookkeeping in chemokine/cytokine species. Several concentration species have total-cell sources but degradation terms without a `*V_T` volume factor, e.g. CCL2:

`null -> V_T.CCL2` at `k_CCL2_sec*C_total`  
`V_T.CCL2 -> null` at `k_CCL2_deg*V_T.CCL2`

while TGFβ, CXCL12, IL6 and IL1 use explicit `*V_T` sinks for concentration species. With source proportional to total cell number and sink not volume-normalized, tumour-size variation becomes cytokine-concentration variation. A toy calculation with the installed `initial_tumour_diameter` log-spread 0.31 gives tumour-volume log-spread about 0.93; for a Hill near EC50 that alone moves a gate from about 0.35 to 0.65 across the IQR, and if the gate is below EC50 the q75/q25 ratio is around 2.7–3.1. That is the right order for the observed over-dispersion. This should be tested by normalizing these concentration balances consistently and by checking whether fitted TIL tails correlate with tumour volume through CCL2/CCL5/IL10/IL12/ArgI/NO gates.

```json
{
  "lens": "numerics",
  "recentre": [],
  "structural": [
    {
      "id": "S1",
      "file": "core/generated/observables.py",
      "quote": "nucleated_total_T = V_T_C1 + V_T_C_x + CD8_total_T + V_T_Th + V_T_Th_exh + V_T_Treg + V_T_Mac_M1 + V_T_Mac_M2 + V_T_MDSC + V_T_cDC1 + V_T_cDC2 + V_T_mcDC1 + V_T_mcDC2 + V_T_qPSC + V_T_iCAF + V_T_myCAF + V_T_apCAF",
      "defect": "The mIHC denominator is a whole-tumour model aggregate and includes the dead cancer pool V_T.C_x; an mIHC 'all nucleated cells' ROI denominator should be viable DAPI+ nuclei, not cleared dead-cell bookkeeping.",
      "fix": "Create a target-specific viable mIHC denominator, at minimum excluding V_T.C_x, then decompose the fitted denominator by species to see whether this accounts for the ~50x baseline denominator excess.",
      "rows": [
        "cd8_pct_baseline_li2022",
        "cd8gzmb_pct_baseline_li2022",
        "cd8_pct_nonLA_gvax_d21",
        "cd8_pct_nonLA_gvax_nivo_d21",
        "cd4_pct_nonLA_gvax_d21",
        "treg_pct_nonLA_gvax_d21"
      ],
      "severity": "high"
    },
    {
      "id": "S2",
      "file": "core/generated/observables.py",
      "quote": "CD8_total_T = V_T_CD8 + V_T_CD8_exh + V_T_CD8_pex + V_T_CD8_vic",
      "defect": "The generated CD8 observable omits treatment/TLA CD8 pools V_T.CD8_TLA and V_T.CD8_TLA_act even though those states exist and are GVAX/nivolumab-relevant; CD4 and Treg have no analogous omitted treatment pool.",
      "fix": "As a diagnostic, recompute day-21 CD8 percent readouts with V_T.CD8_TLA and V_T.CD8_TLA_act included in CD8_total_T and nucleated_total_T, unless the target's non-LA definition explicitly requires excluding those model pools.",
      "rows": [
        "cd8_pct_nonLA_gvax_d21",
        "cd8_pct_nonLA_gvax_nivo_d21"
      ],
      "severity": "medium"
    },
    {
      "id": "S3",
      "file": "core/modules/fibroblast_module_enhanced.m",
      "quote": "k_myCAF_prolif*V_T.myCAF*(1 - V_T.myCAF/((1 - f_apCAF_of_total)*(1 - f_iCAF_of_non_apCAF)*(f_stroma_max*C_total + K_stiff_niche*H_stiff_fib) + cell))",
      "defect": "The comments define f_apCAF_of_total and f_iCAF_of_non_apCAF as simplex fractions in (0,1), but the rate law uses raw unbounded parameters. In prior_table.csv they have sigma_log 18 and 7, so many draws exceed 1 and create negative or nonsensical CAF caps, a sign-flip source of stromal/cytokine/denominator spread.",
      "fix": "Replace the raw fraction parameters by bounded logit/simplex variables before they enter CAF caps, or impose hard support 0<f<1 in the sampled operating values; falsify by showing fitted virtual patients never leave the simplex and never generate negative caps.",
      "rows": [
        "cd8_density_baseline_liu2015",
        "cd8_density_baseline_jansen2021_dog1neg",
        "cd8_density_baseline_jansen2021_dog1pos",
        "cd8_density_baseline_golesworthy2022",
        "cd4_helper_density",
        "treg_density_baseline",
        "cd8_treg_ratio",
        "treg_fraction_baseline",
        "cd8_pct_baseline_li2022"
      ],
      "severity": "high"
    },
    {
      "id": "S4",
      "file": "core/modules/MDSC_module.m; core/modules/CCL5_Treg_module.m; core/modules/macrophage_module.m; core/modules/cytokine_tcell_module.m",
      "quote": "null -> V_T.CCL2: k_CCL2_sec*C_total; V_T.CCL2 -> null: k_CCL2_deg*V_T.CCL2",
      "defect": "Several concentration species use total-cell sources but first-order sinks without the V_T factor used elsewhere for concentration balances. This makes cytokine/chemokine Hills depend on tumour size rather than local density, converting tumour-volume variation into lymphocyte-density variation.",
      "fix": "Make concentration kinetics consistent: either write concentration ODEs as source_per_volume - k*C, or write amount reactions with both source and sink scaled by V_T. Test first on CCL2/CCL5/IL10/IL12/ArgI/NO and check whether density IQRs shrink.",
      "rows": [
        "cd8_density_baseline_liu2015",
        "cd8_density_baseline_jansen2021_dog1neg",
        "cd8_density_baseline_jansen2021_dog1pos",
        "cd8_density_baseline_golesworthy2022",
        "cd4_helper_density",
        "treg_density_baseline",
        "cd8_treg_ratio",
        "cd4_pct_nonLA_gvax_d21",
        "treg_pct_nonLA_gvax_d21",
        "treg_fraction_baseline"
      ],
      "severity": "medium"
    }
  ],
  "not_a_mechanism_problem": [
    {
      "row": "treg_fraction_baseline",
      "claim": "The large miss is a ratio-of-a-cloud effect caused by the over-dispersed CD8 left tail, not a Treg biology defect; using the model's own density medians gives 16.7/(231+90.6+16.7)=0.049 versus observed 0.0515.",
      "how_to_check": "Recompute the row as a ratio of cohort medians rather than the median of patient-level Treg/Tcell_total_T; it should move to the observed value without changing any Treg rate law."
    }
  ]
}
```