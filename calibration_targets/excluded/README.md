# Excluded calibration targets

YAMLs in this directory are **not loaded by any scenario** and **not
discovered as auxiliary-parameter members**:

- no scenario's `calibration_targets` list points at `calibration_targets/excluded/`;
- `sbi_runner` only walks per-scenario dirs for `discover_auxiliary_members`;
- the test suite's `SKIP_SUBTREES` skips `excluded`.

They are kept for provenance and in case the decision is revisited — they
are valid, current-schema targets, just not used in inference.

## 2026-08-12 — three CD8 GZMB percentage targets, not replaced

| File | Was in |
|---|---|
| `cd8gzmb_pct_baseline_li2022_PDAC_deriv001.yaml` | `baseline_no_treatment` |
| `cd8gzmb_pct_nonLA_gvax_d21_PDAC_deriv001.yaml` | `gvax_neoadjuvant` |
| `cd8gzmb_pct_nonLA_gvax_nivo_d21_PDAC_deriv001.yaml` | `gvax_nivo_neoadjuvant` |

**Read the entry below first.** Two of these three were written on this same day
to replace the GZMB fold changes. The replacement did not survive its own audit,
so GZMB now leaves the corpus entirely and the entry below should not be used as
a reason to reinstate it.

**Why excluded.** The model has no GZMB. The only mentions in the source are
comments in `tla_module.m`. All three targets therefore map GZMB+ CD8 onto
`V_T.CD8`, the whole non-exhausted effector pool, and nothing in the target says
that this is a proxy rather than a measurement.

That identity is contradicted by the corpus's own rows. `CD8_total_T` is
`V_T.CD8 + CD8_exh + CD8_pex + CD8_vic` and `CD8_exh_total_T` is
`CD8_exh + CD8_pex`, so pairing each GZMB row with the `cd8_pct` row of the same
cohort states `V_T.CD8 / CD8_total_T` directly:

| cohort | `cd8_pct` q50 | `cd8gzmb_pct` q50 | implied `V_T.CD8 / CD8_total_T` |
|---|---|---|---|
| baseline li2022 | 0.01710 | 0.00447 | 0.26 |
| gvax d21 | 0.0804 | 0.01069 | 0.13 |
| gvax + nivo d21 | 0.08185 | 0.00862 | 0.11 |

`cd8_exhausted_fraction_PDAC_deriv002` puts the exhausted fraction at 0.306, so
the same quantity is 0.694 minus whatever sits in `CD8_vic`. Reconciling the two
needs `CD8_vic` to hold 43 to 58% of all CD8, and it cannot:
`aggregate_observables_module.m:36` records that `CD8_vic ~ 0 without urelumab`,
it is fed only by TLA egress, and none of these three cohorts sees urelumab. On
these cohorts there is no free quantity between the two claims.

**Why nothing is lost.** GZMB has no differential effect anywhere in the model.
The one pool that carries a distinct killing quality is `CD8_vic`
(`phi_vic_kill`, prior median 2.0, with its own `k_vic_decay`), and it is empty
in every arm without urelumab. So a GZMB row constrains only the split between
`V_T.CD8` and the exhausted pools, which `cd8_exhausted_fraction` already
constrains, and it constrains it to a different value. The row adds a conflict
rather than a quantity.

**Reinstating them** needs GZMB to mean something in the model: either a state
with its own cytotoxic coefficient, or an observable that composes the existing
pools behind a stated GZMB+ fraction rather than asserting the whole pool. Either
way the mapping has to be written down in the target.

**Corpus effect.** 132 rows over 52 targets becomes 123 rows over 49. `mihc` is
declared by 29 other targets, so the `assay:mihc` column of `Z_a` and `Z_b`
survives and the latent space is unchanged: unlike the fold-change removal below,
this one does not make earlier fits unreadable. The `mu` basis is row-indexed and
does have to be rebuilt, `basis_w_k16_132.npz` to `basis_w_k16_123.npz`.

**What is still open.** Both exhaustion targets declare in `key_assumptions` that
the source's PD-1+ CD8 corresponds to `V_T.CD8_exh`, and both compute
`CD8_exh_total_T`, which is `V_T.CD8_exh + V_T.CD8_pex`. The stated assumption
and the implemented numerator are not the same species set. Whether that matters
is a question about the size of `CD8_pex` and has not been measured.

## 2026-08-12 — four CD8 fold-change targets, replaced by paired levels

| File | Was in | Replaced by |
|---|---|---|
| `cd8_fc_nonLA_gvax_d21_PDAC_deriv001.yaml` | `gvax_neoadjuvant` | `cd8_pct_baseline_li2022` + `cd8_pct_nonLA_gvax_d21` |
| `cd8_fc_nonLA_gvax_nivo_d21_PDAC_deriv001.yaml` | `gvax_nivo_neoadjuvant` | `cd8_pct_baseline_li2022` + `cd8_pct_nonLA_gvax_nivo_d21` |
| `cd8gzmb_fc_nonLA_gvax_d21_PDAC_deriv001.yaml` | `gvax_neoadjuvant` | `cd8gzmb_pct_baseline_li2022` + `cd8gzmb_pct_nonLA_gvax_d21` |
| `cd8gzmb_fc_nonLA_gvax_nivo_d21_PDAC_deriv001.yaml` | `gvax_nivo_neoadjuvant` | `cd8gzmb_pct_baseline_li2022` + `cd8gzmb_pct_nonLA_gvax_nivo_d21` |

**Why excluded.** Each is `post / pre` per patient, read off Figure 2F, a
LINEAR-axis scatter whose reading error is additive and roughly uniform. Dividing
turns that into a `1/pre` relative error, and several baselines are close to the
detection limit: for the GVAX arm the pre values are 3.32, 2.24, 0.82, 3.16, 0.56
and one below detection, so at the target's own stated 0.25 percentage-point
reading error the propagated error accounts for 44% of the observed log-variance,
and 174% at the top of its stated range. The GZMB baselines are 0.14 to 0.88
percent, where one patient's baseline is smaller than the reading error.

Division also biases rather than merely adding noise. `pre` is a denominator, so
downward noise inflates the ratio without bound while upward noise only compresses
it; by Jensen the fold change is biased upward, and the bias grows as `pre`
approaches zero. With n=6 the upper quartile is essentially one patient, and it is
one of the two with the smallest baselines, in the direction the bias pushes.

None of this reaches `V`. `bootstrap_V` resamples the MODEL's cloud at the cohort
size, so it prices sampling error and carries no per-patient measurement error at
all. Measured against an honest bootstrap of the six patients, `V`'s own band on
these rows was 2 to 4 times too tight.

**Why nothing is lost.** A fold change is a function of two levels, and both are
already rows. The within-patient pairing is carried by block `li2022` in
`cohorts.yaml`, whose strata declare the 6 and 10 patient overlaps, so
`bootstrap_V` draws the same simulated patients for a pre row and a post row. The
ratio was the only thing that needed per-patient linkage, and it is the only thing
removed. `cd8gzmb_pct_nonLA_{gvax,gvax_nivo}_d21` were written for this change;
the other three replacements already existed.

**Effect on the fit.** The full corpus put eight chains in three clusters up to
9.9 apart, `mu_c` R-hat 2.42 median and 6.06 max. With the fold changes out the
chains sit 2 to 3 apart at R-hat ~1.14, and `n_eff` of 15 to 21 from 12,000 draws
says what remains is a mixing problem rather than distinct modes.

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
