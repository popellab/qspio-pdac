# HANDOFF: TLA / Arm-C data extraction (state 2026-06-13)

Picks up after the TLA compartment build. Branch `feature/tla-compartment` (parked,
v1.2 — module built + stable). Goal of this phase: extract **(A)** submodel targets
for the new TLA params and **(B)** Heumann Arm-C calibration targets. PRCC was
deprioritized in favor of extraction.

Cross-refs: `notes/HANDOFF_tla_compartment_and_armc_targets.md` (design + v1.2 status),
`notes/data-extraction/heumann2023_within_tla_composition.md` (the full per-arm data).

## Track A — submodel targets (INPUTS READY, extraction not yet run)

**ALL 13 new TLA params now have a submodel-anchor row** in
`notes/reconciliation_targets.csv` (submodel mode → `calibration_targets/submodel_targets/`).
The earlier 6-anchored / 2-candidate / 2-cal-pinned / 3-Bin-B split was too conservative:
an isolated in-vitro/ex-vivo measurement beats a noisy full-model observable or SBI's
degenerate joint, so every param that has *any* credible isolated anchor gets one.

Rows (9 params across the first two; 4 standalone):

- `cd137_activation_kinetics` → **CD137_50, k_CD137_act, k_CD137_deact, f_act_base**
  (one 4-1BB agonist dose-response + on/off timecourse: EC50 + induction rate + decay
  rate + the **zero-agonist control-arm baseline fraction** = f_act_base, all from the
  *same* experiment — f_act_base no longer deferred to the Arm A/B full-model targets)
- `tla_residence_partition` → **k_TLA_seq, k_TLA_release, k_TLA_egress** (CD8 TLS
  transit kinetics: Li 2022 LA-vs-non-LA partition + intravital dwell-time/efflux;
  k_TLA_egress no longer deferred to Fig 5d — dwell-time is a cleaner anchor, Fig 5d
  retained as downstream validation)
- `k_TLA_form` (TLS neogenesis rate — identified jointly with k_TLA_decay from a
  prevalence/timing timecourse; Li 2022 0/19→present-by-d14 bounds it)
- `k_TLA_decay` (TLS regression half-life — breaks the form/decay degeneracy)
- `k_CXCL13_sec` (per-DC CXCL13 secretion; pins absolute CXCL13 scale)
- `k_CXCL13_deg` (CXCL13 clearance half-life; with sec, sets the scale)
- `k_CXCL13_ff` (per-T-cell CXCL13 feed-forward secretion — same measurement family
  as k_CXCL13_sec, lymphocyte source)
- `CXCL13_50_TLA` (CXCL13 chemotaxis/organizer EC50 — identifiable **once** sec+deg
  pin the absolute scale; literature chemotaxis EC50 then anchors it directly)

Run with `scripts/staged_extraction.py` (`TARGET_KIND="submodel"`): lit search →
assess → … → promote. Not started.

**Anchoring-strategy notes (degeneracies the extraction must respect):**
- CXCL13 axis: only the ratio (scale / EC50) gates niche formation. Anchor
  k_CXCL13_sec + k_CXCL13_deg first (absolute scale), *then* CXCL13_50_TLA via a
  chemotaxis EC50. Anchoring the scale is what makes the EC50 identifiable.
- TLA dynamics: k_TLA_form and k_TLA_decay are jointly identified from a single
  prevalence timecourse (rise-time + asymptote). Anchor k_TLA_decay separately (TLS
  regression half-life) to break the degeneracy.
- f_act_base + k_TLA_egress were the two params previously leaning on full-model cal
  targets; both now have a cleaner in-vitro/ex-vivo anchor in-hand from the same
  experiments as their row-mates. The full-model targets (Fig 5b Arm A/B, Fig 5d)
  become validation rather than the primary constraint.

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

**STATUS 2026-06-13: Fig 5b ×3 arms AUTHORED + validated (schema PASS, code/value reproduce).**
- `calibration_targets/gvax_neoadjuvant/cd8cd137_pct_inTLA_gvax_d21_PDAC_deriv001.yaml` (Arm A)
- `calibration_targets/gvax_nivo_neoadjuvant/cd8cd137_pct_inTLA_gvax_nivo_d21_PDAC_deriv001.yaml` (Arm B)
- `calibration_targets/gvax_nivo_urelumab_neoadjuvant/cd8cd137_pct_inTLA_urelumab_d21_PDAC_deriv001.yaml` (Arm C)
- index_values **[21.0]** (NOT 14 — dose at day 7, resection day 21 = 14 d post-dose; matches
  the existing Arm A/B mIHC targets). Per-patient values exact from `Source_Data.xlsx` Fig 5 sheet.
- **Fig 5d DROPPED as a cal target.** The model egress reaction `V_T.CD8_TLA_act -> V_T.CD8`
  (tla_module.m) relabels egressed cells to GENERIC bulk CD8 and drops the CD137+ tag, so there
  is NO "CD137+ in vicinity" model observable. Authoring it would require adding a CD137+ bulk
  pool (a Phase-1.5 model change). k_TLA_egress is instead anchored by the dwell-time submodel
  row (`tla_residence_partition` in reconciliation_targets.csv). Revisit if a CD137+ bulk pool is added.

**v1-mappable cal targets (Fig 5b, 3-arm — now authored):**
- **Fig 5b** CD8+CD137+ / CD8+ in TLA → `CD8_TLA_act/(CD8_TLA+CD8_TLA_act)`:
  Arm A mean 10.1 / med 1.5 / sd 23.4 (n7) — *bimodal, one 63% outlier, use median 1.5 + wide CI*;
  Arm B 0.6 / 0.6 / 0.5 (n8); Arm C 77.0 / 82.7 / 16.6 (n8).
  Scenarios: `gvax_neoadjuvant_zheng2022` (A), `gvax_nivo_neoadjuvant_zheng2022` (B),
  `gvax_nivo_urelumab_neoadjuvant_heumann2023` (C). These three-arm fractions jointly
  constrain the whole CD137 activation-state cascade — do NOT think of any one arm as
  pinning one param (the submodel rows carry the per-param anchoring; these cal targets
  are the in-vivo joint check on top).
- **Fig 5d** CD8+CD137+ vicinity (% of all LA cells) → bulk CD137+ readout near the
  aggregate: A 0, B 0, C 2.7/2.7/0.8 (n8). Soft secondary / validation.

Fig 5 = mean ± SD → CI95 = mean ± 1.96·SD/√n. Index `index_values: [14.0]`, `index_unit: day`
(resection ~day 14, NOT 21 — Heumann time-to-surgery medians 12.5–14 d). Treatment scenario,
so index_values MUST be populated (CLAUDE.md gotcha).

**Phase-2 — data-ready, mechanism-pending (DO NOT author until the mechanism exists; a target
with no model observable can't run):** Treg ↑ (A 5.9 / B 7.3 / **C 14.1**), M1 TAM ↓ (4.5/4.4/**0.8**),
M2 TAM ↓, CD8+PD-1+, CD8+TIGIT+ (C 6.0), CD8/CD4 lineage fractions, GZMB. All per-patient in the
data note. These are the counter-regulation + exhaustion targets for the Phase-2 TLA build
(TLA Treg/TAM/exhaustion pools — see TLA handoff "decision 5: counter-regulation = Phase 2").

**Validation freebie:** general CD8 in TLA is flat B→C (34.1 vs 34.2) — confirms the urelumab
effect is activation-STATE, not number (the load-bearing design assumption). Now promoted to
an actual cross-arm cal target — see Track C.

## Track C — TLA-FORMATION cal targets (the v1 observable I under-counted)

The v1 mechanism's central observable is **not** CD137 — it's the `TLA` niche fraction
(does/when an aggregate forms) and the CD8 partition into it. Heumann's Fig 5b/5d are the
urelumab-specific slice; the formation axis has **independent human-PDAC sources** that
constrain `k_TLA_form` / `k_TLA_decay` / the seq-release partition in vivo. Earlier drafts
mis-filed these as `tests/qualitative_bounds.yaml` entries — WRONG vehicle. We don't run a
qual-bounds workflow for SBI; the right vehicle is **mechanistic-prior cal targets**
(`epistemic_basis: mechanistic`, `primary_data_source: null`, wide lognormal CI, tag
`mechanistic_prior`) for unquantified invariants, or ordinary empirical cal targets where a
real anchor exists. There is a whole `calibration_targets/mechanistic/` tree already.

**Framework capabilities verified (code, not assumption):**
- **Cross-arm / cross-scenario targets EXIST and work.** Schema = `cross_scenario_target_id`
  (`calibration_targets/cross_scenario/tumor_diameter_fold_d90_gvax_vs_untreated.yaml`).
  Each `observable.inputs` entry names `{role, scenario, input_kind: test_statistic,
  test_statistic_id}`; `observable.code: def compute(inputs, ureg)` combines them at the SAME
  θ (e.g. a ratio); joint-NaN carries through. The note's own rationale — "the ratio removes
  the shared baseline nuisance and isolates the treatment effect" — is exactly why cross-arm
  is the right shape for "number flat, state changes."
- **Mechanistic-prior path verified:** `calibration_targets/mechanistic/...` (e.g.
  `cd8_density_declines_untreated_*`, `cdc2_exceeds_cdc1_gvax_*`) + the cross_scenario one all
  carry `epistemic_basis: mechanistic` / null source / wide CI.

**v1 cal targets to add (beyond Track B's Fig 5b/5d):**
| target | form | basis / source | status |
|---|---|---|---|
| CD8-number invariance Arm B→C (≈1.0) | **cross_scenario** ratio, `timeseries` inputs | Heumann % CD8 in TLA per-patient, **data-derived CI** | **DONE 2026-06-13** |
| TLA forms under GVAX (response rate) | `response_rate` aggregation | **Lutz 2014 verified: 33/39 = 85% at 2 wk; 0% unvaccinated** (CIR 2(7):616, PMID 24942756, DOI 10.1158/2326-6066.CIR-14-0027) | **DONE — parked in excluded/, → HIERARCHICAL stage** |
| TLS+ ⇒ higher intratumoral CD8 / CD8:Treg | population/subgroup correlation | pan-cohort review, no clean quantification | DEFERRED → hierarchical stage (also a population quantity; partly redundant with seq/release anchors + invariance target) |

**Population-aggregation → HIERARCHICAL SBI stage (verified gap).** `response_rate` aggregation
is schema-valid in maple (`observable.py`) but **NOT consumed by the per-θ joint-NPE likelihood**
— no handling in `qsp_hpc`, `qsp_inference`, or `workflows/` (grep-verified). A prevalence is a
population quantity, so it belongs to the **hierarchical SBI stage** (`hierarchical_sbi_workflow.py`,
infers population μ+ω), not the per-θ NPE. The formation target is therefore filed under
`calibration_targets/gvax_neoadjuvant/excluded/` (matching the only other `response_rate` target,
`m2_predominance_rate`), which the loader's top-level `glob("*.yaml")` does NOT pick up — so it
can't pollute the per-θ run. Promote it into the hierarchical workflow when that stage gains
population-aggregation support. The TLS+⇒CD8 enrichment is the same shape (subgroup comparison) →
also deferred to the hierarchical stage rather than forced into a per-θ form.

**Formation target DONE:** `calibration_targets/gvax_neoadjuvant/excluded/tla_formation_rate_gvax_d21_PDAC_deriv001.yaml` (in `excluded/` — see population-aggregation note below).
Lutz number verified in-source (PubMed abstract): *"vaccine-induced intratumoral tertiary
lymphoid aggregates in 33 of 39 patients 2 weeks after vaccine treatment"*, *"not seen in...
unvaccinated patients."* `response_rate` aggregation: per-VP observable = the niche fraction **`TLA` directly**
(logged as `param:TLA`, a rate-rule state — params ARE logged with the `param:` prefix and
resolved by the worker's `param:{s}` fallback), classified "formed" at TLA>=0.5 (robust —
switch-like niche is bimodal ~0.9 vs ~0), population rate target = 33/39, Beta(34,7) →
median 0.835 CI95 [0.702, 0.927]. Using `TLA` directly (not a downstream CD8 readout)
isolates the formation cascade (CXCL13 → niche), the quantity Lutz constrains. The
untreated-0% comparator is NOT authored — structurally guaranteed (no GVAX → no CXCL13
source → niche never forms). Schema PASS; observable/threshold/distribution verified.
**CAVEAT:** `response_rate` aggregation has only `excluded/` precedents in-repo — verify the SBI
workflow evaluates population-aggregation targets before relying on it as an active constraint.

**Invariance target DONE:** `calibration_targets/cross_scenario/cd8_intla_number_invariance_nivo_vs_urelumab.yaml`.
Observable = `(CD8_TLA+CD8_TLA_act)` count ratio C/B at day 21, via `input_kind: timeseries`
(NO throwaway within-scenario targets — composer pulls species straight from each arm's sim
output at the same theta). `epistemic_basis: literature`. CI95 **[0.807, 1.275]** is the
unpaired bootstrap of the ratio of arm means from real per-patient values (n=10 B, n=9 C,
`Supplementary_Data_1` mIHC sheet) — NOT a hand-picked CI. It is conservatively wide because
the data is unpaired while the model ratio is paired within-θ. Schema/loader/code paths all
verified. Note: this is NOT a structural freebie — urelumab gives activated cells an extra
exit (egress), so the target genuinely constrains the egress/release balance (which is why
the Fig 5d / CD137+-bulk-pool idea is moot: egress is already constrained here).

**Wiring fix (required, DONE):** `workflows/run_config.py` Arm C scenario
(`gvax_nivo_urelumab_neoadjuvant_heumann2023`) now includes
`calibration_targets/gvax_nivo_urelumab_neoadjuvant` in its cal-target dirs (was pointing only
at gvax_nivo → the new Arm C Fig 5b target would have been orphaned). Stale "model has no
within-TLA compartment" comment corrected. The cross_scenario target still must be added to
`cfg.cross_scenario_targets` at run time (defaults to []).

**Phase-2 / known-MISS (do NOT author as a hittable v1 target — record so we don't lose it):**
baseline **~15–21% spontaneous intratumoral TLS** in untreated PDAC (Hiraoka 2015, Br J
Cancer PMID 25942397; 2023 cohort 80/380 surgery-alone, 21/136 neoadjuvant). v1's ONLY
CXCL13 source is the GVAX depot, so baseline `TLA ≈ 0` by construction — the model cannot make
spontaneous TLS. This is the Phase-2 "spontaneous neogenesis driver" gap, not a calibration
miss to chase (memory rule: don't drop a target that's the signal for a planned fix).

**Mapping caveat:** patient *prevalence* (% of patients with any TLS) ≠ the model's per-VP
continuous `TLA(t)`. A deterministic VP has one trajectory; prevalence is a population stat.
So the formation targets read most naturally as temporal/cross-arm assertions ("under GVAX
TLA crosses presence by ~day 14; untreated stays ~0"), not absolute-fraction point targets.

**PREREQUISITE BUILD (blocks all of Track C):** every cross_scenario input must be a
registered **test statistic** in its scenario (`scenarios/test_statistics/*.csv`, 3-arg
Pint signature). The new TLA observables — `TLA` niche fraction and within-TLA CD8
count/fraction — have NO test statistics yet. Order: (1) define those per-arm test
statistics, (2) then the cross_scenario / mechanistic YAMLs can reference them.

## Provenance
Heumann 2023 Nat Commun 14:3650, NCT02451982 / J1568, DOI 10.1038/s41467-023-39196-9,
PMID 37339979, PMCID PMC10281953. Zotero key HUXA9ZTY (main PDF only attached; supplement
not attachable via the read-only Zotero MCP → kept in the cal-targets folder instead).
Arms A=Cy-GVAX (eff n=16), B=+nivo (14), C=+nivo+urelumab (10); mIHC subset n≈7–10/arm/panel.
Single neoadjuvant priming dose ~2 wk pre-resection (the mIHC readout); multi-dose adjuvant
is post-resection (MRD line, on hold).

## Next actions
1. **Prerequisite build (Track C):** define test statistics for the new TLA observables
   (`TLA` niche fraction; within-TLA CD8 count/fraction) per arm in
   `scenarios/test_statistics/*.csv`. Blocks every cross_scenario/mechanistic target below.
2. Author Track B Fig 5b/5d YAMLs (Fig 5b ×3 arms + Fig 5d ×Arm C) in
   `calibration_targets/gvax_nivo_urelumab_neoadjuvant/` (+ A/B Fig 5b in their arm folders).
3. Author Track C cal targets: cross_scenario CD8-number invariance (Arm B→C ratio ≈1);
   GVAX TLA-formation target (verify Lutz 2014 / Li 2022 "present by day N, n/N tumors"
   numbers FIRST); mechanistic-prior TLS+⇒CD8-enrichment. Record the baseline-prevalence
   Phase-2 known-miss but do NOT author it as hittable.
4. Run `staged_extraction.py` (`TARGET_KIND="submodel"`) on the 8 TLA reconciliation rows
   (covering all 13 params). Respect the degeneracy ordering: CXCL13 sec+deg → CXCL13_50_TLA;
   k_TLA_decay → k_TLA_form.
5. Phase-2 cal targets deferred until the Treg/TAM/exhaustion TLA mechanism is built.
