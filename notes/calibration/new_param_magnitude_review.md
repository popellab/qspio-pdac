# New-parameter magnitude review (pre-SBI, feature/tla-compartment)

Vetting of the parameters added on this branch vs `main`, before the fresh
stage-2 fit. 41 new prior rows; 16 are already submodel-anchored (data-backed,
not reviewed here). This doc covers the 24 un-anchored ones plus two
documented-but-unanchored DC params. Each was checked for: role (which
reaction/rule it governs), value consistency (prior CSV median vs
`parameters_PDAC.m` default), order-of-magnitude plausibility vs biology, and
whether it should be re-centered / re-σ'd / anchored. Literature was verified
against real sources (no fabricated citations); where no anchor exists it is
labelled estimated with a bounds argument.

Done 2026-06-29 via six parallel realism reviews (caps / IL-2-Tpex /
Th-seed-DC-recruit / CXCR3-CXCL9 / misc / TLA-estimates).

## Bottom line

The cluster is largely sound — **no IMPLAUSIBLE params**, and the one scary-looking
outlier (`k_CXCR3_NK_rec` 5 OOM above its siblings) is a units artifact, not an
error. There are **two value mismatches / near-bugs** worth fixing before the run
(`rho_pex_max`, and a 10.8× wrong comment on `cDC2_recruit_target_T`), **two
SUSPECT magnitudes** to nudge (`rho_Thexh_max`, my `f_epitope_spread` upper tail),
**one prior too narrow** (`k_CD137_deact`), and **provenance hygiene** on the DC
recruit params. Everything else is keep-as-is.

## Prioritized action list

**Tier 1 — value/σ changes that affect SBI sampling (recommend before the run):**
1. **`rho_pex_max`** — CSV median is **3.22e7** but `parameters_PDAC.m` default is
   **1e7**; SBI samples the CSV (unshadowed, `derivedFrom={}`), so it runs at
   3.22e7. That maps to a ~354/mm² Tpex-subset saturation ceiling, which *exceeds
   total CD8 TIL* in every PDAC cohort (median ~138, mean ~198/mm²) and sits 6.4×
   above the anchored `rho_CD8_max`. Inverted ordering (reservoir cap > parent
   cap). **Re-center CSV → 1e7** (= `.m` default, ~110/mm², still non-binding).
   High value: this cap sits on the CD8 self-renewal/reflux path implicated in the
   cd8_fc + cd4_pct/cd8_pct over-dispersion work.
2. **`rho_Thexh_max`** — 8.5e6 (~94/mm²) sits 1.7× above the functional-Th ceiling
   `rho_Th_max` (5e6); its note claims "= rho_Th_max scale" but the value disagrees.
   Same (milder) reservoir-cap > parent-cap inversion, on the CD4 side of the same
   bistability. **Re-center → 5e6.**
3. **`f_epitope_spread`** (new, mine) — median 4 is defensible (Thomas 2004 verified;
   ~2–5× repertoire broadening is the literature zone), but σ=0.7 lets the 95% tail
   reach f≈16 → ~14–17× broadening, beyond observed. **Tighten σ → 0.5** (and/or
   re-center 4→3) to keep the credible band ≤ ~10×. Note coupling: if SBI pushes
   `EC50_P1_mature` so `H_P1_spread`→1, effective broadening → full (1+f), making
   the tail more load-bearing.
4. **`k_CD137_deact`** — 0.05/day ("durable CD137+") with σ=0.5 cannot reach the
   transient-CD137 regime (measured 4-1BB surface kinetics imply ~0.2–1/day once
   agonist is removed); +3σ only gets to ~0.22/day. **Widen σ → ~0.8–1.0** so SBI
   can explore faster reversion. Bonus: a higher `k_CD137_deact` pulls the Arm-C
   within-TLA activated-fraction asymptote (currently ~0.93) toward the ~75%
   Heumann target — the right lever rather than touching `k_CD137_act`.

**Tier 2 — provenance / documentation fixes (no sampling change, but correctness):**
5. **`cDC1_recruit_target_T`** — value 5.4e5 is right (back-solves to Plesca 2022
   PDAC cDC1 9.84/mm²), but `derivedFrom` cites Lavin 2017 (lung, %-of-CD45, not
   density) and Hegde 2020 (a cDC *paucity* paper — contradicts an upward
   re-center). **Re-attribute to Plesca 2022** (the actual realized-density anchor);
   keep Hegde only as qualitative "cDC1 rare in PDAC."
6. **`cDC2_recruit_target_T`** — value 2e5 is right, but the inline comment
   `= 0.8 * 2.7e6` is a **10.8× documentation bug** (0.8×2.7e6 = 2.16e6 ≠ 2e5).
   **Delete/fix the comment, re-attribute to Plesca 2022.** The cDC1>cDC2 recruit
   ordering (2.7:1) correctly mirrors the PDAC observable (9.84:2.98) — do *not*
   "fix" the ordering.
7. **`k_pex_death`** — anchor is real and verified (Miller 2019 Fig 3f, Annexin-V
   41% progenitor vs 72% terminal), but the note derives 0.06 from the *absolute*
   0.4 fraction; the literal *ratio* 41/72≈0.57 gives 0.085. σ=0.5 spans both.
   **Fix the note arithmetic; optional re-center 0.06→0.085.**
8. **`k_Th_seed`** — active at 1e5 while the analogous CD8 seed is now `=0` AND
   commented out (Teff_module:320). Likely intentional (route-2 Th-bistability fix)
   but reads as an un-flagged asymmetry. **Add a comment confirming intent; label
   "estimated — observable-anchored via cd4_helper_density."** No value change.

**Tier 3 — optional refinement (defensible as-is):**
9. **`kappa_IL2_Treg`** — 1.0 is a neutral midpoint; Tregs are CD25-hi and arguably
   out-compete effectors per cell, motivating >1. Optional re-center to ~1.5–2 or a
   submodel anchor on relative Treg-vs-Teff IL-2 uptake. Not blocking.

**Provenance flag (awareness, no action now):** `k_CXCR3_NK_rec` (4.5e4) is correct
— it's at exact parity with the baseline `k_NK_rec` (4.5e4, identical `null→V_T.NK`
reaction skeleton; the absolute `cell/(mL·day)` unit is why it's numerically huge
vs the `1/(mL·day)` transfer-route constants). But `k_NK_rec` itself is an
un-anchored placeholder ("pending submodel extraction"), so both NK rates rest on
an estimate. Anchor `k_NK_rec` if NK density ever becomes load-bearing; keep
`k_CXCR3_NK_rec` pinned to it.

## Full table

| param | value + units | verdict | recommendation |
|---|---|---|---|
| rho_Treg_max | 1.3e6 cell/mL | PLAUSIBLE | KEEP |
| rho_Mac_max | 1e7 cell/mL | PLAUSIBLE | KEEP |
| rho_pex_max | CSV 3.22e7 / .m 1e7 | SUSPECT | RE-CENTER → 1e7 |
| rho_Thexh_max | 8.5e6 cell/mL | SUSPECT (mild) | RE-CENTER → 5e6 |
| w_IL2_help | 5.0 dimensionless | PLAUSIBLE | KEEP |
| kappa_IL2_Treg | 1.0 dimensionless | PLAUSIBLE | KEEP (opt. →1.5–2) |
| k_pex_diff | 0.1 /day | PLAUSIBLE | KEEP |
| k_pex_death | 0.06 /day | PLAUSIBLE (anchor verified) | KEEP; fix note (opt. →0.085) |
| k_pex_reflux | 0.005 /day | PLAUSIBLE | KEEP |
| CXCL9_50_Trec | 1.0 nM | PLAUSIBLE | KEEP |
| k_CXCR3_rec | 0.1 1/(mL·day) | PLAUSIBLE | KEEP |
| k_CXCR3_NK_rec | 4.5e4 cell/(mL·day) | PLAUSIBLE (units, not error) | KEEP; anchor k_NK_rec if needed |
| k_CXCR3_Th_rec | 0.1 1/(mL·day) | PLAUSIBLE | KEEP |
| p1_II_50 | 1e-11 M | PLAUSIBLE | KEEP |
| v_T_search_volume | 1e-4 mm³/day | PLAUSIBLE | KEEP |
| f_epitope_spread | 4 dimensionless | PLAUSIBLE med / SUSPECT tail | TIGHTEN σ → 0.5 (opt. →3) |
| CXCL13_50_TLA | 2e-4 nM | PLAUSIBLE (phenomenological) | KEEP wide; do NOT anchor to ELISA |
| k_TLA_seq | 0.5 /day | PLAUSIBLE | KEEP (partial submodel anchor) |
| k_TLA_release | 0.1 /day | PLAUSIBLE | KEEP |
| k_CD137_deact | 0.05 /day | SUSPECT (prior too narrow) | WIDEN σ → 0.8–1.0 |
| f_act_base | 0.0015 dimensionless | PLAUSIBLE | KEEP |
| cDC1_recruit_target_T | 5.4e5 cell/mL | PLAUSIBLE (provenance wrong) | KEEP value; re-attribute → Plesca 2022 |
| cDC2_recruit_target_T | 2e5 cell/mL | PLAUSIBLE (comment bug) | KEEP value; fix comment + re-attribute |
| k_Th_seed | 1e5 cell/(mL·day) | SUSPECT (asymmetry/unanchored) | KEEP value; confirm intent in comment |
| k_Th_reflux | 0.01 /day | PLAUSIBLE | KEEP |

## Verified literature anchors found (real sources)

- CD8 TIL density PDAC: mean ~198/mm², median 138, IQR 93–242 (Modern Pathology
  2019, s41379-019-0291-z) — yardstick for the cap densities.
- `k_pex_death`: Miller 2019 Nat Immunol (10.1038/s41590-019-0312-6), Fig 3f
  Annexin-V 41% (progenitor) vs 72% (terminal) — verified.
- DC recruit anchors: Plesca 2022 Cancers (10.3390/cancers14051216), PDAC mIHC
  cDC1 9.84±1.16/mm², cDC2 2.98/mm² — the *real* anchor for both DC recruit params
  (not the cited Lavin/Hegde).
- `f_epitope_spread`: Thomas 2004 J Exp Med (PMID 15289501) — GVAX cross-priming to
  new mesothelin epitopes (HLA-mismatched lines) = bona fide spreading; qualitative,
  no fold number. No quantitative repertoire-broadening anchor exists → stays a wide
  SBI knob.
- `v_T_search_volume`: Halle 2016 (PMID 26872694) CTL kill capacity 2–16
  cells/CTL/day → ~5e-5–4e-4 mm³/day; 1e-4 is mid-band.
- CXCL9 serum levels (healthy ~0.03–0.13 ng/mL) confirm `CXCL9_50_Trec`=1 nM
  (~12 ng/mL) is an effective near-vessel/bulk-referenced EC50, not serum-scale.

## Notes

- All other CSV↔.m medians match exactly (no further mismatches).
- The two reservoir-cap fixes (`rho_pex_max`, `rho_Thexh_max`) restore the
  invariant "reservoir ceiling ≤ parent functional-pool ceiling" across both CD8
  and CD4 lineages, collapsing the cap cluster to a clean ~1e6–1e7 band — directly
  relevant to the over-dispersion the cd8_fc work traced to self-renewal/reflux.
- Implementation note: `rho_pex_max`/`rho_Thexh_max`/`f_epitope_spread`/
  `k_CD137_deact` are all CSV-only (not in `submodel_priors.yaml`), so editing the
  CSV median/σ takes effect directly — no submodel regen needed. Tier-2 doc fixes
  touch `parameters_PDAC.m` comments/`derivedFrom` only (no codegen impact).
