
## Excluded 2026-07-14 — per-clone vs total-repertoire mismatch (Treg fraction of CD4)

- `circulating_treg_fraction_cd4_baseline_PDAC_deriv001.yaml` (Tang 2014, blood)
- `tdln_treg_fraction_cd4_baseline_PDAC_deriv001.yaml` (Hiraoka 2006, TDLN)

Both compute `100 * Treg / (Treg + Th + nCD4)`. The three species are on THREE DIFFERENT
SCALES in this model, so the fraction is not a meaningful quantity:

- `nCD4` is **per-clone** — `Treg_module.m:19` initializes it as `params.nCD4_C.Value /
  params.nCD4_div.Value`, and thymic output enters at `Q_nCD4_thym / div_Treg`.
- `Treg` is an **aggregate over self-antigen clones** — priming is scaled by `n_CD4_clones`
  (`params.n_clones_slf`: "Number of self-antigen-specific CD4 T cell clones").
- `Th` is a **single expanded tumor-antigen-specific clone**, and it numerically DOMINATES the
  denominator (1.06e6 vs nCD4 2529), so the realized observable is essentially `Treg / Th`.

Realized vs observed at diagnosis: model 0.0267% vs Tang 2014's 5.755% — a 216x "miss" that is
entirely an artifact of the scale mismatch, NOT a model defect. The TDLN target happened to land
inside the 90% CI in the 2026-07-13 SBI run, but for the same incoherent reason.

There is no defensible scalar that reconciles the three scales, because the model does not
represent the total peripheral CD4 repertoire or the total (non-self-antigen) Treg pool at all —
it is a tumor-antigen-focused QSP-IO model. Re-derive only if the observable can be expressed in
quantities the model actually carries.

CONTRAST: the sibling target `circulating_cd8_count_baseline` WAS fixable and is retained. Total
blood CD8 is dominated by the naive pool, which is cleanly per-clone, so multiplying by the
`nCD8_div` diversity (Robins 2009, the model's own `div_CD8`) recovers a total-repertoire count:
2042 cells/clone x 1.11e6 clones = 2.27e9 -> 453 cell/uL vs an observed 357 cell/uL (1.27x).
