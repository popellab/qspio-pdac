# Handoff: scoping the `cd8_fc` under-prediction (the kill/priming arm)

**Date:** 2026-06-02
**Author context:** follow-on to the C_cap0 carrying-capacity redesign (PR #221,
merged to `main`). That fix made tumor shrinkage *reachable* (the prior could not
go below fold=1 before); but `tumor_fold` still does not pass and `cd8_fc` is the binding
treatment-response gap.
**Prereq state:** `main` carries C_cap0 + clinical-VDT `k_C1_growth=0.008` +
organoid exclusion + retrained restriction classifier. The 4-scenario filtered
SBI verification run is in `figures/sbi_multi/` (model_version
`multi_scenario_v5_qual_migration`).

---

## ✅ RESOLVED (2026-06-02) — accept the near-miss; no fixable driver. Do NOT redo this scoping.

Investigated end-to-end the same day. Outcome: **cd8_fc ~5.1× is correct behavior
given the priming biology; accept the near-miss.** Evidence chain (full detail in
`notes/model/treatment_response_gain_trace.md` § "POST-C_cap0 RE-INVESTIGATION"):

1. **Prime hypothesis refuted** — GVAX→cDC1 paths already exist in `gvax_module.m`
   (`f_mAPC_mcDC1_fate=0.3` moDC route + `cDC1_Ag_transfer_LN` Ferris cross-licensing).
   Not a missing mechanism.
2. **Kill arm is unblocked post-C_cap0** — Treg:CD8 flipped 13:1 → ~0.4:1 at t=21,
   `k_C_Tcell_eff` now competitive with de-inflated growth. The gain-trace's
   "Treg-wall / two-front structural" verdict was pre-C_cap0 and is obsolete.
3. **No free asymmetric driver** — cloud-split (n=125) + counterfactual sweeps up to
   9–100× are flat on cd8_fc (incl. all the vaccine-priming levers this handoff
   proposed). cd8_fc is drive-limited but the drive levers are submodel-anchored.
4. **The priming anchors point the OTHER way** — `n_T_expansion_burst` (Butz1998) and
   `k_T_activation_per_APC` (Bousso2003) are acute-mouse upper bounds; data says PDAC
   priming is *weaker*, not stronger. Raising them = tuning against evidence.
5. **Reachable, soft target** — obs reachable in 8.6% of prior; gvax-mono CI95
   [1.58, 54.3] (n=10, below-detection patient). p≈0.088 near-miss.

**Only legitimate future move:** a *data*-side multi-source replacement of the cd8_fc
target (independent PDAC neoadjuvant paired pan-CD8 fold), NOT a model change.
**Method bug fixed:** `trace_at_posterior_overlay.py` now interpolates to `--t-end-days`
(was reading scenario `stop_time`=t30 for these day-21 targets).

The candidate directions, diagnostics, and lever inventory below are retained for the
record but were all explored and found non-actionable.

---

## TL;DR (read first)

The GVAX/nivo day-21 **CD8 fold-change** target (`cd8_fc_nonLA_gvax_d21`,
`cd8_fc_nonLA_gvax_nivo_d21`) is **under-predicted**: obs ≈ 6× (Li 2022), model
posterior 90% CI tops out at ~5.1–5.3× (p ≈ 0.08, marginally OUTSIDE). The model
cannot expand intratumoral CD8 enough under therapy. This is the **kill/priming
arm** the C_cap0 handoff explicitly deferred ("revisit only AFTER growth is
fixed") — and it is now both *unblocked* (growth no longer outruns kill ~5×) and
the *binding* remaining gap. **Critically, it is coupled to the residual
`tumor_fold` gap**: more CD8 expansion → more kill → lower `tumor_fold`.
`tumor_fold` is itself **also not passing** — it's a marginal near-miss (obs in
the ~5th-percentile lower tail, p≈0.07–0.10). C_cap0 made shrinkage *reachable*
(the old prior could not go below 1.0 at all), but the model's **central
prediction is still mild growth** (raw single-target PP median ≈1.47 gvax_nivo /
1.12 gvax; only ~8% of draws have fold<1). So `tumor_fold` and `cd8_fc` are one
problem: **boosting CD8 expansion under GVAX/nivo is the front that pushes the
median fold below 1 and lifts the cd8_fc upper tail to ~6×.** This is a scoped
mechanistic sprint on the **CD8 priming → trafficking → in-tumor-proliferation
cascade**, NOT a growth or carrying-capacity change. **Do NOT touch the
growth/C_cap0 machinery (it's validated and merged).**

---

## Why this is the front now

The C_cap0 verification run (4-scenario, filtered, +PPC) made tumor shrinkage
*reachable* — but the model still centrally predicts growth. **Neither
`tumor_fold` nor `cd8_fc` passes.** Misspec verdict (joint-valid set):

| target (arm) | obs | posterior 90% CI | post median | misspec p | verdict |
|---|---|---|---|---|---|
| `tumor_fold` (gvax_nivo) | 0.837 | [0.851, 1.458] | 1.10 | 0.100 | OUTSIDE (near-miss) |
| `tumor_fold` (gvax) | 0.915 | [0.958, 1.459] | 1.12 | 0.069 | OUTSIDE (near-miss) |
| `cd8_fc` (gvax_nivo) | 5.98 | [0.946, 5.12] | 1.32 | 0.088 | OUTSIDE (under-pred) |
| `cd8_fc` (gvax) | 6.63 | [1.029, 5.34] | 1.34 | 0.082 | OUTSIDE (under-pred) |

⚠️ **Read the `tumor_fold` numbers carefully — two distributions differ:**
- The table above is the **joint-valid** subset (n≈319, draws valid across all
  targets) — what the misspec check uses. Median ~1.10.
- The **raw single-target** posterior-predictive (n≈388, this target finite) is
  **heavier and growth-centered**: median **1.47** (gvax_nivo) / 1.12 (gvax),
  p5≈0.90, p95≈2.43; only **~8% of draws have fold<1 (any shrinkage)** and obs
  sits at the **~5th percentile**. The joint filter drops high-growth draws (they
  fail other targets), which flatters the joint-valid median — the raw median
  (~1.47) is the fairer central tendency.
- The PP histogram **spans ~13 orders of magnitude** (min ~4.5e-25 to max ~3.3).
  The extreme low tail (<~1e-11, ~1% of draws) is **sub-physical / numerical
  artifact** — below the eradication-event floor (`C→0.01 cell` ⇒ fold ≳ 1e-11).
  Genuine shrinkage draws are fold ∈ (0.01, 1), ~7% of the mass. (Worth a quick
  sanity check on the test-stat floor, but it doesn't change the headline.)

So C_cap0's win is *"shrinkage is now reachable in the lower tail"* (impossible
before — the prior couldn't go below 1.0), NOT *"the model now predicts
shrinkage."* The central tendency is still mild growth. `cd8_fc` is the deeper
gap: obs is *above* the posterior upper tail — the model's CD8 fold-expansion
ceiling (~5.1–5.3×) is below the observed ~6×. Both `cd8_fc` arms are
**influential** on the joint posterior (influence p = 0.013 / 0.016), so they're
informative, not inert. Closing `cd8_fc` (more CD8 → more kill) is what should
pull the `tumor_fold` *median* below 1, not just its tail.

**The coupling (why one fix serves both):** `cd8_fc` measures CD8 expansion;
`tumor_fold` measures tumor shrinkage; the kill reaction links them
(`k_C_CD8 · effector-CD8 · …`). A change that raises post-therapy CD8 raises kill,
which pushes `tumor_fold` down toward 0.84. Treat them as one objective.

---

## The observable (what `cd8_fc` is, and its caveats)

- **Definition** (`calibration_targets/gvax_nivo_neoadjuvant/cd8_fc_nonLA_gvax_nivo_d21_PDAC_deriv001.yaml`):
  `fold = (V_T.CD8 + V_T.CD8_exh)[t=21d] / (V_T.CD8 + V_T.CD8_exh)[t=0]`.
  Pan-CD8 (functional + exhausted), non-lymphoid-aggregate tumor area, paired
  pre→post.
- **Source:** Li et al. *Cancer Cell* 2022, Fig 2F, NCT02451982 Arm B, **n=10
  paired**, OS subgroups pooled. Median fold **5.98×** (gvax_nivo) / **6.63×**
  (gvax mono); bootstrap **CI95 ≈ [2.70, 8.85]** (wide).
- **Caveats that bound how hard to chase this:**
  - **Single-source, n=10.** 2026-05-18 multi-source review found no independent
    PDAC neoadjuvant paired pan-CD8 fold to replicate it. The CI95 reflects
    within-sample bootstrap only, not cross-cohort epistemic uncertainty.
  - One patient with a below-detection pre value yields ~82× and drags the
    median/upper-CI up. The central estimate is soft.
  - Implication: the goal is to get the posterior **upper tail to cover ~6×**
    (it's at 5.1–5.3 now — close), NOT to center the model at 6×. A modest
    mechanistic gain likely suffices. Don't over-fit a single n=10 number.

---

## The CD8-expansion cascade (the mechanism map)

All in `core/modules/Teff_module.m` unless noted. Post-therapy CD8 in V_T is the
net of:

1. **LN priming / clonal expansion** (`:196`):
   `k_T_activation_per_APC · V_LN.mcDC1 · H_<antigen> · V_LN.nCD8 ·
   n_T_expansion_burst · n_CD8_clones`.
   → CD8 priming is gated by **`V_LN.mcDC1`** (cross-presenting cDC1), antigen
   Hill, naive CD8 pool, burst size, clone count.
2. **Trafficking into tumor:** `q_CD8_T_in` (blood→V_T transport).
3. **In-tumor proliferation** (logistic, antigen-gated, PD-1-suppressed):
   `k_CD8_T_pro · CD8 · (1 − CD8/rho_CD8_max) · …`. `rho_CD8_max` is the
   **local proliferation carrying capacity** (a ceiling on intratumoral CD8).
4. **Loss:** `k_CD8_death`; exhaustion `k_CD8_basal_exh` (chronic antigen),
   `k_C_CD8_exh` (cancer-contact), `k_Treg_CD8_exh`, `k_stiff_CD8_exh`; then
   `CD8_exh` decays via `k_cell_clear`. (Note: `CD8_exh` is *in* the numerator —
   exhaustion relabels, doesn't immediately remove, so it inflates the pan-CD8
   fold somewhat.)

### ⚠️ Prime structural hypothesis to test first — GVAX routes to cDC2, but CD8 priming reads cDC1
Per `CLAUDE.md` (APC module): **GVAX-matured APCs route to `V_LN.mcDC2`**
(GM-CSF recruits cDC2/moDCs), while **CD8 priming (`H_mAPC`) reads `V_LN.mcDC1`**.
If GVAX's maturation boost lands on the cDC2 (CD4/Treg) arm and only reaches the
cDC1 (CD8) arm indirectly (DAMP/antigen→cDC1 maturation, IL-12, CD4 help), then
the **CD8-priming drive under GVAX may be structurally weak** — which would
directly explain a sub-6× fold ceiling. **VERIFY before acting** (per
`feedback_grep_before_claiming_missing`): grep `core/modules/APC_module.m` +
`core/modules/gvax_module.m` for the actual maturation-routing reactions and
confirm whether any GVAX→cDC1 path exists. This is the highest-value hypothesis;
it is NOT yet confirmed.

---

## Lever inventory (anchored vs free)

| param | role | anchor status | posterior (this run) |
|---|---|---|---|
| `q_CD8_T_in` | trafficking | **FREE** — excluded (Boissonnas mouse OT1, widened CSV σ_log=2.0) | med 2.3e-4, q95 3.8e-3 (wide) |
| `k_CD8_T_pro` | in-tumor prolif | submodel-anchored | med 0.094, q95 0.187 |
| `rho_CD8_max` | prolif ceiling | submodel-anchored | med 3.1e7, q95 7.1e7 |
| `k_T_activation_per_APC` | LN priming rate | submodel-anchored | med 3.4e-6 |
| `n_T_expansion_burst` | clonal burst size | submodel-anchored | med 1087, q95 3289 |
| `k_CD8_death` | death | submodel-anchored | med 0.053 |
| `k_CD8_basal_exh`, `k_C_CD8_exh` | exhaustion | submodel-anchored | 0.058 / 0.028 |

**Reading:** the SBI already pushed the *free* lever (`q_CD8_T_in`) and the
loosely-bounded ones (`k_CD8_T_pro`, `rho_CD8_max`, `n_T_expansion_burst`) toward
their upper tails and still capped at ~5.1–5.3×. That is the signature of a
**structural ceiling**, not a prior-width problem — consistent with the
GVAX→cDC2 routing hypothesis (the priming *input* to the cascade is the limiter,
not the downstream rates). Per `feedback_submodel_targets_are_data`, do **not**
loosen the anchored CD8 submodel targets to force the fold; question the
mechanism instead.

---

## First diagnostic to run (the entry point)

**Decompose the fold shortfall** at a representative posterior draw (use
`scripts/trace_at_posterior_overlay.py` against the merged-main model; for local
single-θ traces use the worktree C_cap0 binary, NOT primary's stale Jun-1
binary). Run the gvax_nivo scenario to t=21 and read the CD8 trajectory + its
source/sink fluxes:

1. **Baseline vs ceiling:** is `V_T.CD8(t=0)` already a large fraction of
   `rho_CD8_max`? If baseline ≈ ceiling, the fold is denominator/ceiling-limited
   (raising `rho_CD8_max` is the lever). If baseline ≪ ceiling, expansion *drive*
   is the limiter (priming/trafficking).
2. **Priming input:** trace `V_LN.mcDC1` vs `V_LN.mcDC2` over 0–21d under GVAX.
   If GVAX inflates mcDC2 but not mcDC1, the CD8-priming term barely moves → the
   structural hypothesis is confirmed.
3. **Flux attribution at the fold ceiling:** compare the magnitudes of the
   priming/trafficking *influx* vs death+exhaustion *efflux* near t=21. Is the
   fold capped by weak influx or by fast efflux (exhaustion/death eating it)?
4. **Re-run the kill-factor gain probe** (`scripts/cascade_gain.py`) now that
   growth is de-inflated: does a CD8/kill boost now propagate to `tumor_fold`
   (the φ=−0.345 co-reachability that was blocked under inflated growth)? The
   gain probe + trace doc are in `notes/model/treatment_response_gain_trace.md`
   (§ "The gain probe").

That decomposition pins which of {ceiling, priming input, trafficking, efflux}
binds → then pick the candidate direction.

---

## Candidate directions (NOT yet decided — diagnostic first)

1. **Add/strengthen a GVAX→cDC1 maturation path** (if step 2 confirms GVAX only
   feeds cDC2). Biologically defensible: GM-CSF + DAMPs from dying tumor also
   license cDC1 cross-presentation; current routing may over-segregate the two
   DC arms. Would need a new/edited reaction in `APC_module.m`, a calibration
   anchor, and parity.
2. **Nivo-specific PD-1 release on CD8 *proliferation*** (not just killing).
   `k_CD8_T_pro` is "PD-1-suppressed"; confirm nivo actually de-represses it in
   the gvax_nivo arm. If the proliferation Hill doesn't see the anti-PD1, the
   nivo arm can't expand CD8 beyond the gvax arm (note obs gvax 6.63 ≥ gvax_nivo
   5.98 — the arms are similar, so this may be minor).
3. **Exhaustion efflux too fast** under chronic antigen — if step 3 shows
   efflux-limited, the exhaustion rates (anchored) may be mis-anchored for the
   acute-therapy window; question the data, don't just widen.
4. **`rho_CD8_max` too low** — only if step 1 shows ceiling-limited; but it's
   anchored, so re-examine the anchor rather than free-tune.

---

## ⚠️ Dead-ends / guardrails

- **Do NOT touch growth / C_cap0 / `k_C1_growth`** — validated and merged; the
  treatment arm is now growth-decoupled.
- **Do NOT loosen anchored CD8 submodel targets** to force the fold
  (`feedback_submodel_targets_are_data`). Legit moves: question/replace the data,
  add mechanism, or widen only genuinely-free priors.
- **Don't over-fit the n=10 single-source number** — target the posterior *upper
  tail* covering ~6×, not centering there. The CI95 [2.7, 8.9] is wide.
- **Verify the GVAX→cDC2 routing claim by grepping the modules** before asserting
  "missing GVAX→cDC1 path" (`feedback_grep_before_claiming_missing`).
- `CD8_exh` is in the pan-CD8 numerator — a "fix" that merely converts CD8→CD8_exh
  faster would *raise* the fold without raising *functional* CD8 or kill. Cross-
  check against `tumor_fold` and the GZMB+ fold target so the fix is real.

## Validation gates (when implementing)

1. MATLAB edit → SimBiology dim-check via `evolve_to_diagnosis` first
   (`feedback_simbio_dim_check_first`).
2. `make refresh-cpp` + `make parity` (the t=0.17 transient + GVAX-depot failures
   are pre-existing; anything else is yours).
3. If a CD8/APC param set changes, **the restriction classifier may need
   re-checking** (`probe_drift.py` — note it currently bitrots on a `dt_days`→
   `min_cadence_hours` API drift; fix or run the train recipe in
   `tests/fixtures/restriction_classifier/README.md`).
4. Fresh 4-scenario filtered SBI → confirm `cd8_fc` upper tail covers ~6× AND
   `tumor_fold` obs moves inside the 90% CI (the coupling payoff), with no
   regression on the baseline TME / GZMB targets.

---

## References
- Verification run: `figures/sbi_multi/` (PPC grid `ppc_grid_2026-06-02.png`,
  `predictive_summary.csv`, `posterior_samples.csv`).
- Targets: `calibration_targets/{gvax_neoadjuvant,gvax_nivo_neoadjuvant}/cd8_fc_*`.
- Mechanism: `core/modules/Teff_module.m` (CD8 cascade), `core/modules/APC_module.m`
  + `core/modules/gvax_module.m` (DC maturation routing — verify cDC1 vs cDC2).
- Growth context (now resolved): `notes/HANDOFF_growth_carrying_capacity_redesign.md`,
  `notes/model/treatment_response_gain_trace.md`, PR #221.
- Memory: `feedback_grep_before_claiming_missing`, `feedback_submodel_targets_are_data`,
  `feedback_simbio_dim_check_first`, `project_ccap0_carrying_capacity_floor`.
