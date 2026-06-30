# Heumann 2023 — within-TLA immune composition (Arm-C extraction source)

Source: Heumann et al. 2023 Nat Commun 14:3650 (NCT02451982 / J1568), Supplementary
Data 1 (per-patient mIHC) joined to the Efficacy Cohort sheet for arm assignment.
Files (gitignored, on disk in this folder): `Supplementary_Data_1_patient_level.xlsx`
(per-patient), `Source_Data.xlsx` (per-figure), `Supplementary_Information.pdf`.
Arms: A = Cy-GVAX, B = Cy-GVAX+nivo, C = Cy-GVAX+nivo+urelumab. Single neoadjuvant
priming dose ~2 wks pre-resection. Fig 5 panels are mean ± SD; n varies by panel
(different patients had evaluable ROIs).

## Per-arm within-TLA composition (mean / median / SD, n)

| within-TLA observable | Arm A | Arm B | Arm C | maps to |
|---|---|---|---|---|
| **CD8+CD137+ / CD8+** (Fig 5b) | 10.1 / 1.5 / 23.4 (n7) | 0.6 / 0.6 / 0.5 (n8) | **77.0 / 82.7 / 16.6 (n8)** | `CD8_TLA_act/(CD8_TLA+CD8_TLA_act)` — **v1 primary** |
| **CD8+CD137+ vicinity** (Fig 5d) | 0 (n7) | 0 (n8) | **2.7 / 2.7 / 0.8 (n8)** | egress to bulk — **v1 soft** |
| CD8+GZMB+ / CD8+ (Fig 5c) | 10.3 / 9.9 / 6.8 (n10) | 6.5 / 4.4 / 5.5 (n10) | 8.0 / 8.2 / 2.4 (n8) | invariance; needs GZMB state (Phase-2) |
| % CD8 in TLA (of all TLA cells) | 23.7 / 22.6 / 8.4 (n9) | 34.1 / 33.9 / 10.4 (n10) | 34.2 / 34.0 / 7.7 (n9) | general CD8 **flat B→C** (the "number doesn't change" evidence); needs full TLA census |
| % CD4 in TLA | 22.6 / 21.1 / 7.2 (n9) | 32.8 / 31.4 / 8.0 (n10) | 28.5 / 26.8 / 9.2 (n9) | Phase-2 (no TLA CD4) |
| **% Tregs in TLA** | 5.9 / 5.3 / 1.7 (n9) | 7.3 / 8.7 / 3.3 (n10) | **14.1 / 16.8 / 7.0 (n9)** | **Treg-up counter-reg** (Phase-2) |
| **% M1-like TAM in TLA** | 4.5 / 5.3 / 1.8 (n9) | 4.4 / 4.0 / 1.9 (n10) | **0.8 / 0.6 / 0.8 (n9)** | **M1 TAM-down** (Phase-2) |
| **% M2-like TAM in TLA** | 2.0 / 1.6 / 1.1 (n9) | 2.5 / 2.7 / 1.0 (n10) | **1.4 / 0.6 / 2.7 (n9)** | **M2 TAM-down** (Phase-2) |
| % CD8+PD-1+ in TLA | 5.9 / 5.1 / 3.0 (n9) | 2.8 / 2.5 / 1.7 (n10) | 4.9 / 5.0 / 2.2 (n8) | PD-1 (B↓ vs A, C↑ vs B); Phase-2 exhaustion |
| % CD8+TIGIT+ in TLA | -- | -- | 6.0 / 5.4 / 2.3 (n8) | Phase-2 exhaustion |
| CD8+CD137+ (% all cells, Fig 3b) | 3.7 / 0.4 / 9.1 (n7) | 0.2 / 0.2 / 0.1 (n8) | 27.9 / 27.2 / 5.8 (n8) | headline; needs full TLA census |
| CD8+GZMB+ (% all cells, Fig 3c) | 2.3 / 2.1 / 1.3 (n10) | 2.1 / 1.7 / 1.6 (n10) | 3.1 / 2.6 / 1.7 (n8) | Phase-2 |
| CD8+CD137+GZMB+ (% all, Fig 3d) | 0.1 / 0.0 / 0.3 (n7) | 0.0 (n8) | 2.4 / 2.3 / 1.3 (n8) | Phase-2 double-positive |

## What maps to the current (v1) TLA mechanism

- **CD8+CD137+ / CD8+** (Fig 5b) → the activation-state conversion fraction. Primary.
- **CD8+CD137+ vicinity** (Fig 5d) → egress fraction. Soft secondary.

Everything else is **data-ready but mechanism-pending** (Phase-2): the counter-regulation
panel (Treg ↑, M1/M2 TAM ↓ in Arm C — all clear signals), the exhaustion markers
(PD-1+, TIGIT+), and the lineage fractions (CD8/CD4 % of all TLA cells, which also need a
full TLA cell census the model lacks). The `% of CD8 in TLA` row is the key validation
that general within-TLA CD8 NUMBER is flat B→C (34.1 vs 34.2) — the finding the whole
activation-state design rests on.

## Anchoring note

Fig 5 = mean ± SD. For cal targets, CI95 from mean ± 1.96·SD/√n. Arm A Fig 5b is bimodal
(one 63% outlier among ~0–3%) — median 1.5% is the robust center; honest wide CI.
