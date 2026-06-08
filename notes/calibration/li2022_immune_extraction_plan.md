# SUPERSEDED (2026-06-07): the Li 2022 treated immune panel is ALREADY extracted

This plan was written on the wrong assumption that only cd8_fc / cd8gzmb were mined from
Li 2022. In fact the full treated immune panel already exists in `calibration_targets/
gvax_neoadjuvant/` and `gvax_nivo_neoadjuvant/` and is in the 61-target calibration:
CD8% , CD8-exhausted% , CD8+GZMB+ fold , CD4% , Treg% (+treg_fraction) , M1-TAM% , M2-TAM% ,
and `m1_m2_ratio_gvax_nivo_d21` (obs 0.296, Li 2022). The model PASSES almost all of them
(IN); the only consistent miss is `cd8_fc` (both arms), = the anchored-weak priming result.

Genuine remaining gaps are minimal and low-value: NK (no treated target), an explicit
gvax-arm M1:M2 ratio (derivable from m1tam%/m2tam%), and a CD8:Treg ratio (derivable from
cd8%/treg%). None are untapped data. CONCLUSION: no productive immune extraction remains;
do NOT re-extract Tier 1 — it exists. The plan below is retained only for the LA-vs-non-LA
mapping notes and source-figure references.

---

# Li/Zheng 2022 immune extraction plan (neoadjuvant GVAX ± nivo)

Source: Li et al., *Cancer Cell* 2022 (Zotero `YFZ3QZXN`), "Multi-omic analyses of changes
in the TME of PDAC following neoadjuvant treatment with anti-PD-1 therapy", NCT02451982.

This is the productive real-data direction identified by the 2026-06-07 scouting pass: the
model is genuinely too cold on immune activation (cd8_fc real-data miss), and this paper has
the paired/cross-sectional mIHC to constrain it. Tumour-burden data does NOT exist in this
setting (see worklist scouting section) — this plan is immune only.

## Trial structure and what maps to the model

Resectable PDAC, randomized, one treatment cycle then resection at ~2 weeks (= the model's
day-21 treated endpoint), evolve_to_diagnosis initialization:

- **Arm A = GVAX only** → scenario `gvax_neoadjuvant_zheng2022` (n = 6–9 depending on panel)
- **Arm B = GVAX + nivolumab** → scenario `gvax_nivo_neoadjuvant_zheng2022` (n = 10)

**Critical mapping rule — non-LA only.** The paper splits each resected tumour into lymphoid
aggregates (LAs, intratumoral tertiary lymphoid structures) and non-LA tumour areas. The
model's bulk-tumour compartment `V_T` corresponds to **non-LA** areas; the model has no LA/TLS
compartment, so LA-specific densities (Figs 2A, 2D, 2G, 2P–2R, CD137+, EOMES+/PD-1+ in LA) are
NOT extractable as V_T targets. Use only non-LA panels.

## Mappable populations (non-LA → model V_T species)

| Li 2022 population | model species | status |
|---|---|---|
| CD8+ (pan, all subsets) | `V_T.CD8 + V_T.CD8_exh` | DONE (`cd8_fc`) — do not re-extract |
| CD8+GZMB+ (cytotoxic effector) | `V_T.CD8` (effector) | DONE (`cd8gzmb_fc`) — do not re-extract |
| CD8+PD-1+ / CD8+EOMES+ (exhausted) | `V_T.CD8_exh` | NEW — exhausted-CD8 target |
| CD4+ (total) | `V_T.Th + V_T.Treg` | NEW |
| Treg | `V_T.Treg` | NEW |
| CD4+PD-1+ (exhausted CD4) | `V_T.Th_exh` | NEW (if quantified non-LA) |
| Th1 / Th2 / Th17 | `V_T.Th` (no subset split in model) | partial — Th total only; skip subset ratios |
| M1-like TAM | `V_T.Mac_M1` | NEW — macrophage arm |
| M2-like TAM | `V_T.Mac_M2` | NEW — macrophage arm |
| NK | `V_T.NK` | NEW |
| TAN (CD66b+ neutrophil), mast, CSF1R+ myeloid | — | not in model — skip |

Not available even here: **MDSC** (0 hits; the paper's myeloid is neutrophils/TANs) and
**IFNγ concentration** (RNA signatures only). So `mdsc_expands` and `ifng_rises` stay
mechanistic priors — they cannot be upgraded from this paper.

## Target types to extract (per arm)

Three observable types, all computable by the cal-target framework at t=21 of the treated
scenario. Listed most-robust first.

1. **Treated-state ratios at d21** — `V_T.Mac_M1 / V_T.Mac_M2`, `V_T.CD8 / V_T.Treg`,
   `(V_T.CD8+V_T.CD8_exh) / (V_T.Th+V_T.Treg)` (CD8:CD4). Dimensionless, so they sidestep the
   2D-mIHC-density → 3D-model-density unit problem entirely. Highest priority — robust, and
   directly test the treated immune *composition* (incl. the known-sore macrophage arm).
   Source: ratios of the Fig 2B / Fig 3B non-LA post-treatment densities.

2. **Absolute post-treatment d21 densities** (non-LA, cross-sectional) → `V_T.X` density at
   t=21. Directly constrains the treated endpoint (no baseline cancellation). Source: **Fig 2B**
   (T-cell subtypes, arm A n=9 vs arm B n=10) and **Fig 3B** (M1/M2 TAM, non-LA). Express as
   "% of nucleated cells" (dimensionless) following the existing baseline-target precedent, so
   the model computes `cells_X / total_nucleated` — confirm the figure y-axis unit during
   digitization.

3. **Paired pre/post fold-changes** (non-LA) → `V_T.X(21) / V_T.X(0)`, same design as cd8_fc.
   Source: **Fig S2F** (arm A, n=6) and **Fig S2G** (arm B, n=10) — "density of all immune cell
   subtypes in the paired pre- vs post-treatment non-LA tumour areas." Complements the absolute
   targets by cancelling per-patient baseline variation.

## Proposed target list (prioritized)

Tier 1 (robust, high value):
- `m1_m2_ratio_d21_gvax` and `_gvax_nivo` — M1:M2 TAM ratio at d21 (Fig 3B non-LA). Treated
  analog of the baseline `m1_m2_ratio`; tests whether the macrophage arm repolarizes.
- `cd8_treg_ratio_d21_gvax` and `_gvax_nivo` — CD8:Treg at d21 (Fig 2B non-LA).
- `treg_density_d21_gvax` and `_gvax_nivo` — absolute Treg (Fig 2B).
- `m2tam_density_d21_gvax_nivo` — absolute M2 TAM at d21 (Fig 3B).

Tier 2 (new axis, fold or absolute):
- `cd8exh_fc` / `cd8exh_density_d21` (arm A, B) — CD8+PD-1+ or CD8+EOMES+ → `V_T.CD8_exh`.
- `cd4_fc` / `cd4_density_d21` (arm A, B) — total CD4 → `V_T.Th + V_T.Treg`.
- `treg_fc` (arm A, B) — paired Treg fold (Fig S2F/G).

Tier 3 (lower model fidelity):
- `nk_density_d21` / `nk_fc` → `V_T.NK`.
- Th total (sum the Th1/Th2/Th17 panels) → `V_T.Th`; skip the Th1:Th2 ratio (no model split).

## Caveats / preconditions before extracting

- **Per-patient vs summary.** Fig 2F (CD8, CD8+GZMB+) shows per-patient connecting lines →
  per-patient fold + bootstrap CI (what cd8_fc used). Fig S2F/S2G captions say "mean ± SD" —
  if they are summary bars without per-patient points, the fold becomes a ratio-of-means with
  propagated SD, not a per-patient ratio. Render the panel and check before committing
  (digitization is yours via WPD; I compute SD/CI afterward).
- **Units.** mIHC density is cells/mm² or % of nucleated cells in ROI. Prefer % of nucleated
  (dimensionless) and follow the existing baseline-target mapping; ratios (Tier 1) avoid the
  issue entirely. Keep raw paper-unit values in the target `inputs` and convert in
  `distribution_code` (validator gotcha — see CLAUDE.md).
- **Small n** (arm A 6–9, arm B 10) → wide bootstrap CIs, same as cd8_fc [2.70, 8.85]. These
  will be soft real-data constraints, not tight ones — that's fine and honest.
- **Do not double-count** pan-CD8 (`cd8_fc`) or CD8+GZMB+ (`cd8gzmb_fc`). Exhausted CD8
  (`CD8_exh`) is the complement and is genuinely new.
- **Index_values** must be `[21.0]` day (treated endpoint) per the CLAUDE.md temporal-observable
  gotcha, else the observable evaluates at t=0.

## Workflow

1. You digitize the non-LA panels (Fig 2B, Fig 3B, Fig S2F/S2G) in WebPlotDigitizer →
   per-population pre/post (or post-only) values per arm.
2. I compute medians + bootstrap/propagated CI95 and draft the `CalibrationTarget` YAMLs
   (or route via `mcp__maple__extract_target` for full provenance).
3. Validate against `model_structure.json`, drop into `calibration_targets/<scenario>/`.
4. Re-fit and re-check coverage — these real treated-immune targets will pin how cold the
   model's treatment response actually is (cd8_fc already says: too cold).

Which panels do you want to digitize first? Tier 1 (the ratios + Treg/M2 density) is the
cheapest high-value start and directly tests the macrophage and Treg treated response.
