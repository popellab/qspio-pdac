# Excluded calibration targets

YAMLs in this directory are **not loaded by any scenario** and **not
discovered as auxiliary-parameter members**:

- no scenario's `calibration_targets` list points at `calibration_targets/excluded/`;
- `sbi_runner` only walks per-scenario dirs for `discover_auxiliary_members`;
- the test suite's `SKIP_SUBTREES` skips `excluded`.

They are kept for provenance and in case the decision is revisited — they
are valid, current-schema targets, just not used in inference.

## 2026-05-19 — four nuisance-bridged cytokine targets

| File | Was in | Auxiliary parameter |
|---|---|---|
| `il12_concentration_tumor_PDAC_deriv001.yaml` | `baseline_no_treatment` | `f_serum_to_tumor_IL12` |
| `arginase_concentration_tumor_PDAC_deriv001.yaml` | `baseline_no_treatment` | `f_serum_to_tumor_ArgI` |
| `tgfb_concentration_tumor_PDAC_deriv001.yaml` | `baseline_no_treatment` | `f_serum_to_tumor_TGFb` |
| `PDAC_VT_IL1_tumor_tissue_diagnosis_GhassemZadeh2017_PDAC_deriv001.yaml` | `baseline_no_treatment` | `active_fraction_IL1` |

**Why excluded.** Each observable is `model_species × f_nuisance` (or
`/ f`), where the auxiliary parameter has a wide prior and appears in no
other observable. The target therefore constrains only the *product*
`f × model_species` — `f` roams freely and absorbs the signal, so nothing
real about the QSP is pinned. IL-12 / ArgI / TGFb bridge serum or plasma
data to a `V_T.*` tumor-compartment species; IL-1 additionally has an
analyte mismatch (the data is total IL-1β while the model species
`V_T.IL1` is IL-1α, and `active_fraction_IL1` was overloaded to absorb the
isoform gap).

The cytokine axes remain constrained without these targets: IL-12
secretion / EC50 via the `k_IL12_sec` and `IL12_50` submodel targets, and
all cytokines indirectly through the cell-density and ratio targets. The
kept tumor-tissue cytokine targets (IL-10, IL-6, CCL2, VEGF) are direct,
nuisance-free measurements.

**To restore one.** Move its YAML back into the scenario dir
(`calibration_targets/baseline_no_treatment/`) and re-add its auxiliary
group to `auxiliary_config.yaml` — recover the group block from git
history before 2026-05-19.
