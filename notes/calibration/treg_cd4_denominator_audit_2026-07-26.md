# Treg / CD4 denominator audit — 2026-07-26

## Why this came up

In the clean flat SBI run (`figures/sbi_flat_clean`, 30k sims, no vary policy), the
two `treg_fraction_cd4` targets came out as the top two misfit drivers by a wide
margin — influence 1392 and 1375 out of 5566 total, with third place at 364. The
whole Treg family is 57% of joint influence off 15% of the observables.

Both targets compute the identical model expression, `Treg / (Treg + Th + Th_exh)`,
so their posterior-predictive columns are byte-identical. They assert different
observed values for it: Liudahl 2021 says 0.5044, Hiraoka 2006 says 0.3400. One
expression, two contradictory claims, each entering the likelihood at full weight.
That is how you get top-of-table influence while both targets nominally "cover" —
the predictive is wide enough to contain both, but the fit is being pulled apart.

## What the data actually says

Liudahl's CD4 subsets come from a chromogen-based mIHC panel. Figure 1C gives the
gating verbatim:

| population | gate |
|---|---|
| Tregs | CD45+ CD3+ CD8− Foxp3+ GATA3− RORγt− T-bet− |
| Th0   | CD45+ CD3+ CD8− Foxp3− GATA3− RORγt− T-bet− |
| Th1   | CD45+ CD3+ CD8− Foxp3− GATA3− RORγt− T-bet+ |
| Th2   | CD45+ CD3+ CD8− Foxp3− GATA3+ RORγt− T-bet− |
| Th17  | CD45+ CD3+ CD8− Foxp3− GATA3− RORγt+ T-bet− |

Functional markers (Ki67, GzmB, PD-1, EOMES, ICOS) are a **separate layer** applied
on top of the lineage call, not part of it.

Two consequences. **Th0 is a residual bucket** — CD4 cells negative for every
lineage transcription factor, defined by what they are not. And because PD-1 sits
outside the gate, a Th0 cell may be PD-1+; "Th0" carries no claim about exhaustion
state.

Median densities in their PDAC cohort (n=113, cells/mm²): Th0 77, Th1 3, Th2 7,
Th17 1, Treg 14. Th0 is roughly 75% of non-Treg CD4.

## The finding: the two axes are orthogonal

Liudahl splits CD4 by **polarization** (T-bet / GATA3 / RORγt). The model splits CD4
by **exhaustion** (`V_T.Th` vs `V_T.Th_exh`). These are different cuts of the same
population, and neither maps onto the other.

The model has no polarization axis anywhere — nothing distinguishes a T-bet+ from a
GATA3+ helper cell. `V_T.Th` is generic helper T. So excluding Th0 from a denominator
removes 75% of precisely the cells `V_T.Th` represents. Both Liudahl-derived targets
do exactly that, and both are wrong to.

`treg_fraction_cd4_PDAC_deriv001.yaml` says so in its own `distribution_code`:

```
# Fraction = Treg / (Treg + Th1 + Th2 + Th17); Th0 is excluded
# (bystander CD4+ with no model equivalent — V_T.Th = activated effectors only).
```

The parenthetical is the error. `V_T.Th` is not "activated effectors only" — it has
no polarization semantics at all, and it is fed partly by `k_Th_seed`, an
antigen-independent immunosurveillance homing term (`Th_module.m:268`) whose whole
purpose is a baseline CD4 floor. `cd4_helper_density_PDAC_deriv001.yaml` repeats the
same exclusion in its `mapping_rationale`.

## Per-target verdicts

| target | source | verdict |
|---|---|---|
| `treg_fraction_cd4` | Liudahl 2021 | **re-derive** — drop the Th0 exclusion; 0.5044 → 14/102 ≈ 0.137 |
| `cd4_helper_density` | Liudahl 2021 | **re-derive** — drop the Th0 exclusion; 14.04 → Th0+Th1+Th2+Th17 ≈ 88 |
| `treg_fraction_cd4_hiraoka2006` | Hiraoka 2006 | **correct as written** — Treg over all CD4+ is the right denominator |
| `treg_fraction_baseline` | Kiryu 2021 | denominator is fine (CD3+ ↔ `CD8_total_T + Th + Th_exh + Treg`); the real defect is `assumed_cv_fraction = 1.0` |
| `treg_density_baseline` | Liudahl 2021 | fine — a density has no denominator |
| `treg_pct_nonLA_*` | Li 2022 | fine — `nucleated_total_T` against non-LA mIHC |
| `treg_fraction_gvax_nivo_d21` | Li 2022 | separate defect: its rationale says the measurement is from **LA** ROIs while the observable is bulk `V_T`, and it divides by `total_immune` where the rationale describes all nucleated cells. Sibling non-LA target reads 0.01555 against this one's 0.07442 |
| `cd8_treg_ratio_golesworthy2022` | Golesworthy 2022 | code correct, prose stale (rationale says `V_T.CD8 + CD8_exh`, code uses `CD8_total_T`, which is right for IHC) |

## What does not get fixed

After re-derivation the two `treg_fraction_cd4` targets converge on the same
expression *and* the same denominator, and still disagree: Liudahl's own panel gives
14/102 = 0.137 while Hiraoka reports 0.346. That is a genuine 2.5× cross-cohort
disagreement — different cohorts, fifteen years apart, different assays — and no
remapping resolves it. It should be surfaced for adjudication, not silently averaged.

## Rejected: adding a `V_T.Th0` species

Considered and dropped. The proposal was to split the helper pool, route `k_Th_seed`
into the new species, and move the Davidson-2007-anchored `k_Th_to_Treg` conversion
onto it. It fails on the evidence above: Th0 is an assay gate on a polarization axis
the model does not otherwise represent, so the species would exist to match a
staining definition rather than a mechanism. Cost would have been a `MODEL_VERSION`
bump and a full resim for no biological gain.

## Side finding worth its own thread — Th-derived IFNγ is over-sourced

`cytokine_tcell_module.m:297`:

```matlab
set(reaction, 'ReactionRate', 'k_IFNg_Thsec*V_T.Th');
% IFNg secretion from Th cells in tumor (tumor-reactive Th1 cells)
```

The entire helper pool secretes IFNγ at a Th1 rate, but Liudahl puts T-bet+ cells at
3 of 88 non-Treg CD4 — about 3%. So Th-derived IFNγ is plausibly over-sourced by an
order of magnitude or more. IFNγ drives M1 polarization, and M1 is over-predicted in
both treatment arms in the clean run (`m1_m2_ratio` 5× over at gvax_nivo,
`m1tam_pct` over in both). Cheap test: scale `k_IFNg_Thsec` and watch M1.

This is the real argument for a polarization axis, if one is ever wanted. It concerns
cytokine sourcing, not cell counting.

## Plan

1. Re-derive `treg_fraction_cd4_PDAC_deriv001.yaml` without the Th0 exclusion.
2. Re-derive `cd4_helper_density_PDAC_deriv001.yaml` the same way.
3. Leave `treg_fraction_cd4_hiraoka2006` unchanged.
4. Fix Kiryu's assumed CV (separate from any mapping question).
5. Fix the Li LA target — region and denominator.
6. Refresh the stale Golesworthy rationale.
7. Re-run inference against the existing 30k pool. Target re-derivation changes
   `x_obs` only; the pool is keyed on priors and model, so **no resimulation and no
   `MODEL_VERSION` bump**.
8. Separately: the IFNγ / M1 thread above.

## Process note

Three positions were argued before this one — exclude Hiraoka, then re-derive
Liudahl, then split the model. The first two rested on an inline comment in a target
YAML and the third on an inferred reading of `V_T.Th`. Only this one rests on the
paper's gating table. Read the panel definition before adjudicating a denominator.
