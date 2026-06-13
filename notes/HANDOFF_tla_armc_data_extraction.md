# HANDOFF: TLA / Arm-C data extraction (state 2026-06-13)

Picks up after the TLA compartment build. Branch `feature/tla-compartment` (parked,
v1.2 — module built + stable). Goal of this phase: extract **(A)** submodel targets
for the new TLA params and **(B)** Heumann Arm-C calibration targets. PRCC was
deprioritized in favor of extraction.

Cross-refs: `notes/HANDOFF_tla_compartment_and_armc_targets.md` (design + v1.2 status),
`notes/data-extraction/heumann2023_within_tla_composition.md` (the full per-arm data).

## Track A — submodel targets (INPUTS READY, extraction not yet run)

Four rows added/updated in `notes/reconciliation_targets.csv` (submodel mode →
`calibration_targets/submodel_targets/`):

- `cd137_activation_kinetics` → **CD137_50, k_CD137_act, k_CD137_deact** (one 4-1BB
  agonist dose-response + on/off timecourse: EC50 + induction rate + decay rate)
- `k_CXCL13_deg` (CXCL13 clearance half-life)
- `k_CXCL13_sec` (per-DC CXCL13 secretion; pins absolute CXCL13 scale)
- `k_TLA_decay` (TLS regression rate)

Run with `scripts/staged_extraction.py` (`TARGET_KIND="submodel"`): lit search →
assess → … → promote. Not started.

**Param anchoring accounting (all 13 new TLA params):**
- submodel-anchored (6): CD137_50, k_CD137_act, k_CD137_deact, k_CXCL13_sec, k_CXCL13_deg, k_TLA_decay
- candidate to add (2): k_TLA_seq, k_TLA_release — CD8 residence partition, anchorable
  to **Li 2022 LA-vs-non-LA CD8** split (needs the Li LA panels we skipped + LA area
  fraction). NOT yet authored.
- pinned by full-model cal target (2): f_act_base (Arm A/B Fig 5b), k_TLA_egress (Fig 5d)
- intrinsically Bin-B / model-internal (3): CXCL13_50_TLA (scale-center, parked
  `feature/binb-structural-ec50s`), k_CXCL13_ff (feedback gain), k_TLA_form (formation gain)

## Track B — Heumann Arm-C cal targets (SOURCE DATA IN HAND, YAMLs not authored)

Source files (gitignored, on disk in `calibration_targets/gvax_nivo_urelumab_neoadjuvant/`):
`Source_Data.xlsx` (per-figure), `Supplementary_Data_1_patient_level.xlsx` (per-patient
mIHC), `Supplementary_Information.pdf`, `Heumann_2023_NatCommun.pdf`, etc. Pulled from
Springer ESM (MOESM1–6). **No digitization needed** — raw per-patient values are in the
spreadsheets.

**Critical mapping:** the paper reports CD137+/GZMB+ under TWO denominators —
- Fig 3b/3c = "% of **all cells** in ROI" (headline 3.72/0.183/27.9) → needs a full TLA
  cell census the model lacks; **NOT mappable**.
- Fig 5b/5c = "% of **CD8+ cells**" → **maps cleanly** to `CD8_TLA_act/(CD8_TLA+CD8_TLA_act)`.

**v1-mappable cal targets to author (2 observables, 3-arm where available):**
- **Fig 5b** CD8+CD137+ / CD8+ in TLA → `CD8_TLA_act/(CD8_TLA+CD8_TLA_act)`:
  Arm A mean 10.1 / med 1.5 / sd 23.4 (n7) — *bimodal, one 63% outlier, use median 1.5 + wide CI*;
  Arm B 0.6 / 0.6 / 0.5 (n8); Arm C 77.0 / 82.7 / 16.6 (n8).
  Scenarios: `gvax_neoadjuvant_zheng2022` (A), `gvax_nivo_neoadjuvant_zheng2022` (B),
  `gvax_nivo_urelumab_neoadjuvant_heumann2023` (C). Anchors f_act_base (A/B) + asymptote (C).
- **Fig 5d** CD8+CD137+ vicinity (% of all LA cells) → egress proxy: A 0, B 0, C 2.7/2.7/0.8 (n8). Soft.

Fig 5 = mean ± SD → CI95 = mean ± 1.96·SD/√n. Index `index_values: [14.0]`, `index_unit: day`
(resection ~day 14, NOT 21 — Heumann time-to-surgery medians 12.5–14 d). Treatment scenario,
so index_values MUST be populated (CLAUDE.md gotcha).

**Phase-2 — data-ready, mechanism-pending (DO NOT author until the mechanism exists; a target
with no model observable can't run):** Treg ↑ (A 5.9 / B 7.3 / **C 14.1**), M1 TAM ↓ (4.5/4.4/**0.8**),
M2 TAM ↓, CD8+PD-1+, CD8+TIGIT+ (C 6.0), CD8/CD4 lineage fractions, GZMB. All per-patient in the
data note. These are the counter-regulation + exhaustion targets for the Phase-2 TLA build
(TLA Treg/TAM/exhaustion pools — see TLA handoff "decision 5: counter-regulation = Phase 2").

**Validation freebie:** general CD8 in TLA is flat B→C (34.1 vs 34.2) — confirms the urelumab
effect is activation-STATE, not number (the load-bearing design assumption).

## Provenance
Heumann 2023 Nat Commun 14:3650, NCT02451982 / J1568, DOI 10.1038/s41467-023-39196-9,
PMID 37339979, PMCID PMC10281953. Zotero key HUXA9ZTY (main PDF only attached; supplement
not attachable via the read-only Zotero MCP → kept in the cal-targets folder instead).
Arms A=Cy-GVAX (eff n=16), B=+nivo (14), C=+nivo+urelumab (10); mIHC subset n≈7–10/arm/panel.
Single neoadjuvant priming dose ~2 wk pre-resection (the mIHC readout); multi-dose adjuvant
is post-resection (MRD line, on hold).

## Next actions
1. Author the 2 v1 cal observables → 4 YAMLs (Fig 5b ×3 arms + Fig 5d ×Arm C) in
   `calibration_targets/gvax_nivo_urelumab_neoadjuvant/` (and the A/B Fig 5b in their arm folders).
2. Optionally add the residence-partition submodel row (k_TLA_seq/release via Li 2022 LA panels).
3. Run `staged_extraction.py` (submodel) on the 4 reconciliation rows.
4. Phase-2 cal targets deferred until the Treg/TAM/exhaustion TLA mechanism is built.
