# CD8 retention anchoring — scope

**Branch:** `feature/cd8-retention-anchoring` · started 2026-07-15

## Why this exists

The CD8 density deficit is a centering problem, not a missing mechanism (the
prior-predictive cloud reaches the observed 61/mm²; the median sits low). Traced on
**real joint draws from the composed prior** (not the param_all.xml CSV defaults — that
mistake reversed an earlier conclusion, see `feedback_trace_on_composed_prior_not_csv`),
two facts frame the retention side:

1. Death and exhaustion are **co-equal sinks** at the real operating point (median death
   share 53% of the death+exhaustion budget, range 9–87% across draws). Not death-dominant.
2. Cutting the four exhaustion routes ×0.1 moves CD8 **2–5×** on representative draws (one
   diverges — CD8 kills the tumor before diagnosis). Exhaustion is a strong, therapy-relevant
   lever: PD-1 (`k_C_CD8_exh`), Treg (`k_Treg_CD8_exh`), TGFβ, stiffness (`k_stiff_CD8_exh`)
   all act through it.

So the retention axis is real and it's the axis immunotherapy works on. Two anchoring gaps
sit on it.

## Gap 1 — `k_CD8_death` is anchored to the wrong phenotype

`k_CD8_death` is topologically "pure homeostatic effector death" (`V_T.CD8 → null`), kept
distinct from exhaustion (`V_T.CD8 → V_T.CD8_pex`). Its numbers:

- CSV/template default: **0.10/day** — De Boer & Perelson 1995, a generic 1995 lymphocyte
  turnover rate, no tumor context.
- Submodel target (`k_CD8_death_PDAC_deriv001`): **Akondy 2017**, YFV-specific *memory* CD8 in
  healthy human *blood*, → **0.0074/day** (t½ ≈ 94 d). The target's own notes flag it a *lower
  bound*, `tme_compatibility: low` — wrong phenotype and wrong tissue.
- Composed-prior median (what the SBI actually runs): **0.051/day** — a compromise between the
  two.

`k_CD8_death` is not in a partial-pooling group, so the composed marginal is essentially
CSV-prior × Akondy-target. The problem is that **the two disagree by 5.2σ** and the composed
value is stuck between them, at the high end of the biologically plausible band:

- CSV prior center 0.10 = **too high** — De Boer & Perelson 1995 is a *generic* activated-T-cell
  turnover that lumps death + AICD + (what this model now routes separately as) exhaustion. Since
  the QSP topology split exhaustion into the `→ CD8_pex` routes, the residual "pure death" should
  be *lower* than a lumped 1995 rate.
- Akondy target 0.0074 = **too low** — it's *memory* CD8 in blood; functional effectors are more
  activated and shorter-lived than memory (effector t½ ≈ weeks vs memory ≈ months). The target's
  own notes call it a lower bound.
- The biologically defensible band for functional-effector homeostatic death is roughly
  **0.02–0.05/day** (t½ ≈ 14–35 d). The composed **0.051 sits at the top of that band**, dragged
  up by the too-high CSV center.

Because the CD8 pool is roughly death+exhaustion balanced, that 0.02–0.05 band *itself* spans a
~2× CD8 effect — and the prior currently centers at the unfavorable (high) end. Re-centering to a
biologically justified functional-effector value (~0.02–0.03, t½ ≈ 25–35 d) would raise CD8
(helps centering) and shift dominance onto the anchored, therapy-responsive exhaustion routes
(`k_C_CD8_exh`, `k_Treg_CD8_exh`, `k_CD8_basal_exh`, `k_stiff_CD8_exh` all have targets).

**This is a biological re-anchoring, not fit-tuning** (cf. `feedback_no_prior_tuning`): the
justification is that 0.10 double-counts exhaustion the model now routes separately, and 0.0074
is the wrong phenotype (memory). The clean fix is a *functional-effector* CD8 death anchor:

- **Miller 2019 reuse — REJECTED.** Checked the digitized data: Miller has only `prog`/`term`
  *exhausted* subsets (both PD-1+), no functional non-exhausted effector. Reusing it for
  `k_CD8_death` repeats the phenotype mismatch. Miller anchors the *exhausted* side (Gap 2).
- **Candidate sources for a functional-effector death anchor:** general effector-CD8 lifespan
  (not memory, not exhausted) or intravital TIL survival/dwell (Cazaux 2019 CAR-T; Halle 2016).
- **Fallback if no clean source:** set the CSV prior center to the mid-band homeostatic value
  (~0.025, t½ ≈ 28 d) with a note that De Boer's 0.10 predates the exhaustion split — a
  defensible mechanistic-prior center, then verify on real draws that it doesn't destabilize
  tumor-reaches-diagnosis.

## Gap 2 — Tpex lineage kinetics (extraction in flight)

The progenitor-exhausted (Tpex) reservoir barely refluxes to functional effector at baseline
(`k_pex_reflux = 0.005/day`, ~3% of its exit flux; ~97% commits to terminal/death), inverting
the Siddiqui/Miller biology where stem-like progenitors self-renew and feed effectors. Its
three fate rates (`k_pex_diff`, `k_pex_death`, `k_pex_reflux`) had no submodel anchor. Extraction
is scaffolded (`scripts/staged_extraction_tpex.py`, work dir `work/staged_extraction_tpex/`):

- **`pex_lineage_dynamics`** (k_pex_diff + k_pex_death): a joint two-state differential-growth
  model fit to **Miller 2019** (Fig 4d-e adoptive transfer = primary k_pex_diff anchor; Fig 3f
  Annexin + anchored terminal death → absolute k_pex_death; Fig 4a longitudinal cross-check;
  Ki67/BrdU proliferation deconfounder). Cleverly breaks the diff/death degeneracy that killed
  the earlier separate rows. **Status: litsearch + assess done, Miller 2019 PDF downloaded,
  BLOCKED on figure digitization** (Fig 4d-e critical; 3f/3c/3d/4a helpful).
- **`k_pex_reflux`**: baseline (agonist-off) progenitor→effector conversion from **Siddiqui
  2019**. May be Bin-B (gain) if no clean baseline rate exists.

**Design question the extraction does NOT resolve:** self-renewal (`p_pex_renew`) was deleted
2026-06-17 for a numerical runaway (it self-ignited to the niche cap independent of inflow). The
extraction anchors the current no-self-renewal topology (r_P/r_E enter only as fitting
nuisances). Whether to restore a bounded self-renewal term is a separate modeling call.

**If self-renewal is restored, how to cap it:** the retired term ran away because its cap was a
self-filling *target*. Mirror the `k_CD8_T_pro` reformulation — a saturating-in-density renewal
`k_renew·pex/(1 + pex/(rho_pex_max·V_T))` with `k_renew` < total pex drain, so the pool stays
inflow-limited and cannot decouple from its exhaustion drivers. But if the Siddiqui reflux
anchor lands well above 0.005, the reservoir may feed effectors adequately *without* a separate
renewal term — decide after that anchor.

## Next actions

- **#2 (Tpex):** digitize Miller 2019 Fig 4d-e (+ optional 3f/3c/3d/4a) into
  `work/staged_extraction_tpex/pex_lineage_dynamics/digitized/Miller2019/` → `STAGE=extract`
  completes `pex_lineage_dynamics`. Handle `k_pex_reflux` (Siddiqui 2019) or park it Bin-B.
- **#1 (death):** search for an intratumoral-effector-death source; if found, queue it as a
  submodel target (same pipeline) to replace the Akondy memory anchor. If none, adopt the
  topological default above.
