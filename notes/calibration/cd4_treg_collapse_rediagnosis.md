# cd4_pct re-diagnosis: a near-cancellation Treg knife-edge, not a knob crash

2026-06-17. The Tpex keystone (v8, `feature/tla-compartment`) pushed the
`cd4_pct_nonLA` / `treg_density` family out of band. This note corrects an earlier
draft of the diagnosis. The first pass said "the joint posterior was free to crash
the Treg knobs once Tpex relieved the CD8-suppression load." Three traces refute the
*mechanism* (the knobs barely moved, and they're already submodel-anchored) while
confirming the *symptom* (Treg fell). The real root is a near-cancellation
scale-degeneracy in the Treg level — the same disease CD8 had before Tpex.

## The symptom (robust, from the 337-draw NPE predictive — not the 20-draw trace)

| observable | obs | v7 (area-fix) | v8 (tpex) | v8/v7 |
|---|---|---|---|---|
| treg_density_baseline | 13.85 | 19.4 (covered) | 2.0 | **0.10** |
| treg_fraction_baseline | 0.0515 | 0.70 (13× high) | 0.094 | improved |
| cd4_pct_gvax_d21 | 0.0549 | 0.018 | 0.0031 | **0.17** |
| treg_pct_gvax_d21 | 0.0059 | 0.0076 (covered) | 0.00098 | 0.13 |
| cd4_pct_gvax_nivo_d21 | 0.0785 | 0.018 | 0.0032 | 0.18 |

So the robust drop is ~6–10×, not the 48×/242× the noisy overlay trace reported
(the Treg cloud is 4 decades wide, so its overlay *median* is unstable — the
predictive medians above are the trustworthy numbers). It's a **fraction-vs-density
squeeze**: v7 matched the absolute Treg density (19 vs 14) but had Treg as ~99% of
CD4 (`treg_fraction_cd4` 0.99 vs obs 0.44) and `treg_fraction_baseline` 13× high; v8
*improved* the fractions by crashing the absolute density 10×, which broke
`cd4_pct`, `treg_density`, and `treg_pct` together.

## Denominator coupling is refuted (unchanged from the first pass)

`nucleated_total_T` grew only 1.66× v7→v8; CD8 (reservoir included) is <2% of it
(CAF + cancer dominate, as expected for desmoplastic PDAC). Removing the entire
`CD8_pex` reservoir from the denominator moves `cd4_pct` ~2%. Editing the
denominator / `CD8_total_T` aggregate would do nothing. The miss is a numerator
(Treg) collapse.

## What it is NOT: the Treg knobs did not move, and they're already anchored

Every Treg birth/death/conversion rate constant moved <25% v7→v8 in the posterior
median (`k_Treg_pro` 0.94×, `k_Treg_death` 1.04×, `k_Treg_pro_tumor` 0.86×,
`rho_Treg_max` 0.75×, `k_Th_to_Treg` 0.94×, `q_Treg_T_in` 1.06×, `k_apCAF_Treg`
1.06×). And the Th→Treg *production drivers* all **rose** in v8 (TGFβ 0.71→1.46,
apCAF 9.3e6→1.2e7, ArgI 3.5→5.3) — production is *stronger*, not relieved. A
"posterior crashed the knobs / relieved the load" story can't produce a 10× density
drop from <25% knob moves and stronger production.

Both net-rate knobs are also **already submodel-anchored** (this corrects the first
draft, which claimed they were unanchored — that grep hit the wrong path):
- `k_Treg_pro_tumor` ← Ki67+ intratumoral Treg fraction (`k_Treg_pro_tumor_PDAC_deriv001`,
  Szeponik 2021), composed marginal lognormal median 0.131, CV 0.55.
- `k_Treg_death` ← human Treg deuterium-labeling disappearance rate
  (`k_Treg_death_PDAC_deriv001`, Vukmanovic-Stejic), composed marginal gamma median
  0.074, CV 0.32.

So "add submodel targets for the Treg knobs" is already done and is **not** the fix.

## What it IS: the Treg level rides a near-cancellation knife-edge

The in-tumor Treg level is governed by the net logistic growth rate
`k_Treg_pro_tumor − k_Treg_death` against the `rho_Treg_max` cap. Two facts make the
level scale-degenerate:

1. **The cap is not binding.** `rho_Treg_max` moved only 0.75× but `treg_density`
   moved 10×. If the carrying cap set the level, density would track the cap. It
   doesn't — Treg sits in the sub-cap, drain-balance regime where the level is
   `influx/(L−P)` with `L−P ≈ 0`. Exactly the `E_ss = influx/(L−P)` pathology CD8
   had before Tpex; `rho_Treg_max` is the inactive analog of the pre-Tpex
   `rho_CD8_max`.

2. **The net rate is the unconstrained difference of two anchored rates.** Anchoring
   the minuends does not anchor a small difference near cancellation:

   ```
   k_Treg_pro_tumor = 0.131 ± 0.073   (anchored, CV 0.55)
   k_Treg_death     = 0.074 ± 0.024   (anchored, CV 0.32)
   net              = 0.057 ± 0.077   (CV 1.34, sign-uncertain, 1σ = [−0.019, 0.134])
   ```

   The net rate's uncertainty exceeds its mean. v7's NPE landed net = 0.029 (Treg
   near target); v8's landed net = 0.0078 (Treg 10× lower). **Both sit comfortably
   inside the anchored band** — the per-knob data cannot distinguish them. When Tpex
   removed the CD8 targets' demand on the Treg pool, the joint posterior was free to
   slide along this degenerate net-rate direction (and trimmed the `V_C.Treg`
   trafficking supply 0.58× and the Th substrate 0.32× besides). On the knife-edge
   that slide moves the level ~10×.

The companion target `treg_pct_nonLA` regressed in lockstep (gvax + nivo), which is
the same crash seen from the Treg side.

## Where the fix lives (corrected)

NOT the denominator, NOT the Tpex reservoir, and NOT "anchor the Treg knobs" (done,
and ineffective because the *difference* is what's free). The level is unidentified
because nothing structural pins it. Two in-family moves, mirroring the CD8 fix:

1. **Anchor the output, not the inputs.** A baseline intratumoral Treg-density
   submodel target (or up-weighting the existing `treg_density_baseline` full-model
   target) constrains the level directly, sidestepping the degenerate net-rate
   difference. Cheapest; doesn't de-degenerate the structure but pins the result.

2. **Make `rho_Treg_max` actually bind (the Tpex-style niche fix).** Give Treg a
   carrying capacity that sets the level by saturation rather than by a
   near-zero net-growth balance — the same move that took CD8 off its knife-edge via
   `rho_pex_max`. This genuinely de-degenerates the compartment. Heavier, and it
   inherits the Tpex "too static" caveat: a hard cap would resist Cy/treatment Treg
   depletion, so the niche must bind at baseline yet stay depletable (the Tpex
   phase-2 lesson — make the niche responsive).

See `notes/calibration/treg_niche_anchor_scope.md` for the biological grounding of
the niche fix and the anchoring scope.

## Update 2026-06-17 — the full CD4 picture is THREE items, not one

A prior-predictive reachability check (`local_prior_pc_smoke.py`) and two
localization traces, run after Proposal 1 landed, showed the Treg-level fix is
necessary but not sufficient. The CD4 family has three roots:

**(1) Treg level — fixed.** Proposal 1 (remove tumoral death so `rho_Treg_max`
binds) + a re-scope of the `rho_Treg_max` submodel anchor. The old anchor fit the
cap to the cohort MAX Treg density (Brouwer ~175 cells/mm^2 -> composed median
2.57e7), on the "densest tumor = saturated" assumption. That is correct only for an
inert ceiling; once the cap BINDS, every patient sits at the cap, so anchoring it to
the max forced the typical Treg ~12-16x high (`treg_pct` 0% reachable, the whole
prior-predictive ~14x above observed). Fix: the cap now anchors the MEDIAN observed
density (Brouwer 36.5 cells/mm^2 -> composed median 8.95e6), with the median->q75
inter-tumor spread setting the prior width so the tail still reaches the densest
tumors. Biological basis: the Treg niche capacity varies per tumor, so the cohort
density distribution IS the cohort capacity distribution. A first attempt to fix this
by editing the CSV center (1e7 -> 1e6) was a no-op — `rho_Treg_max` is
submodel-shadowed, so the CSV is overridden by the composed marginal. The real fix
lives in the submodel target (`rho_Treg_max_PDAC_deriv001`).

**(2) Th deficit at the MHC-II gate — partially fixed.** `treg_fraction_cd4` is
pegged at ~1.0 (Treg ~= 100% of CD4). A chain trace localized it UPSTREAM: the LN
Th pool `V_LN.Th` is ~1.5 cells despite a healthy naive pool (`nCD4` ~105) and
CD4-priming APCs (`mcDC2` ~7550). The break is at activation — `H_P1_II` (the
MHC-II antigen gate) sits at ~0.01 because the EC50 `p1_II_50` (a self-admitted
placeholder, 1e-9 M) was ~80x above the endosomal antigen `V_e.P1` (~1.2e-11 M).
Re-centered `p1_II_50` 1e-9 -> 1e-11. Sweep confirms the lever: gate-open raises
`aTh` ~34x and `V_T.Th` ~12x.

**(3) Th/Treg niche asymmetry — the real binding constraint, NOT yet fixed.** The
gate fix is ~450x short. Even with `H_P1_II` fully open (0.78) and `rho_Treg_max`
re-centered, Th-lineage tops out ~2e4 while Treg sits ~4.5e6, so
`treg_fraction_cd4` stays ~1.0. Root cause: Treg has tumor-local **self-renewal to
a niche cap** (fills to millions autonomously), Th has **no tumor amplification**
— it is death-limited from LN supply and saturates in the thousands regardless of
the activation gate. This asymmetry forces `treg_fraction_cd4` -> 1. The fix is a
tumor-local Th proliferation/niche comparable to Treg's (biologically defensible:
intratumoral Th1/Tfh proliferate in situ, less than Treg but not zero). This is
the next structural item for the CD4 composition; the two re-centers above are
prerequisites (open the gate + right Treg level) but do not close it alone.

On submodel anchoring of the re-centered params: `rho_Treg_max` IS submodel-anchored
(`rho_Treg_max_PDAC_deriv001`, Brouwer2022) — re-scoped from the cohort-max to the
median operating density now that the cap binds (see item 1). The full-model
`treg_density` target then does the sharp per-scenario pinning, same division of
labor as CD8 `rho_pex_max`. `p1_II_50` is a
biochemical EC50 with a queued extraction, but anchoring only adds value if the
pMHC-II-threshold -> `V_e.P1`-molarity mapping is tractable; otherwise it stays a
scale-center identified by the full-model `cd4_pct` / `treg_fraction_cd4` targets.

## Caveat

The overlay-trace medians are noisy (Treg p05–p95 spans ~4 decades); the robust
numbers in this note are the 337-draw NPE predictive medians. The net-rate
degeneracy (0.057 ± 0.077) is computed from the *composed submodel marginals* and is
the structural claim; the v7/v8 net-rate values (0.029, 0.0078) are posterior
medians. Confirm the niche-binding direction with a trace before any model edit, per
`feedback_trace_before_proposing_fix`.
