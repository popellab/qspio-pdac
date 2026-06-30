# CD8 baseline-deficit keystone: the Tpex reservoir (BUILT + VALIDATED)

2026-06-16. The Tpex reservoir was built, parity-checked, and validated end-to-end
against a 30k SBI run. **The baseline CD8 deficit is fixed.** This note keeps the
original investigation narrative below for the reasoning trail; the outcome is up
top. Commits: `f843bf6` (model), `0bca602` (observables/aggregate), `5aeebbb`
(classifier retrain), all on `feature/tla-compartment`.

## Outcome

What we built (gateway exhaustion topology): effector CD8 now exhaust into a
self-renewing progenitor-exhausted pool `V_T.CD8_pex` (TCF1+, Tpex) instead of
straight to terminal `CD8_exh`. The reservoir self-renews logistically against a
niche carrying capacity (`rho_pex_max`, Jansen 2019), differentiates to terminal
(`k_pex_diff`), dies slower than terminal (`k_pex_death` ~0.4x, Miller 2019), and
refluxes to the effector pool both constitutively (`k_pex_reflux`, homeostatic)
and under anti-PD-1 (`k_reinvig`, moved onto the progenitor since terminal cells
aren't reinvigoratable). The counted CD8 is the `CD8_total_T` aggregate
(effector + terminal + progenitor); every total-CD8 observable routes through it.

Why it works: the **niche capacity — not a near-cancellation drain balance — now
sets the in-tumor CD8 setpoint.** That takes the count off the P~L knife-edge that
made the old baseline both ~1000x too low and SBI-unidentifiable. Cloud trace at
diagnosis: counted CD8 lifted ~425x (8e4 -> 3.4e7, fraction ~0.085 vs obs ~0.08),
de-stiffened from a ~4400x swing under a 4x drain sweep to ~flat, and the reflux
kept the effector pool physical (~1.6e6) and off its own knife-edge.

30k SBI run (PPC, restriction-classifier on, no theta-eval): **85% global coverage
(55/65 observables in the 90% band). Every CD8/CD4 level target is now covered** —
cd8_density (x3), cd8_pct_nonLA (gvax + nivo), cd8_exhausted_fraction, cd4_pct,
total_TIL — all the things that were ~1000x off and unreachable before.

The honest cost — de-stiffening made CD8 too *static*: by pinning the count to the
niche capacity, the pool resists *dynamics*. Three targets newly miss, all the same
failure mode: `cd8_fc` under GVAX and nivo (data ~6x expansion, model ~1.3-2x — and
cd8_fc had been *closed* in the prior structural-outlier loop, so Tpex re-broke it),
`exhaustion_worsens_untreated` (p=0.0), and `cd8_density_declines_untreated`. We
traded "too volatile / collapsing" for "too stable." The level is right; the
treatment/time response is now under-responsive. The other PPC misses
(`tumor_fold_gvax`, `PDAC_IL10`, `m1_m2_ratio`, `ecm_stability`, `mdsc_expands`)
are pre-existing and unrelated to Tpex.

## Next: phase-2 (restore the dynamics)

The dynamic misses are exactly the deferred phase-2 work: make the reflux
(`k_reinvig`) and/or the niche capacity therapy- and inflammation-responsive so the
~6x `cd8_fc` expansion and the untreated erosion come back without re-collapsing the
baseline level. Concrete target: pull `cd8_fc` back to ~6x. Also reconcile the
`k_reinvig` submodel anchor (`k_reinvig_PDAC_deriv001`) to the explicit-Tpex
topology — its competition identity assumed the old lumped-pool model.

**Second phase-2 item — a Treg knife-edge (2026-06-17).** The `cd4_pct_nonLA` /
`treg_density` family fell out of band (robust NPE predictive: Treg ~10x lower v7→v8;
the "48x/242x" was a wide-cloud overlay-median artifact). Traced: NOT denominator
coupling (CD8 is <2% of the stroma-dominated denominator), and NOT a Treg-knob crash
— every Treg rate constant moved <25% and both net-rate knobs (`k_Treg_pro_tumor`,
`k_Treg_death`) are already submodel-anchored. The real root is a near-cancellation
scale-degeneracy: the Treg level rides `k_Treg_pro_tumor − k_Treg_death` = 0.057 ±
0.077 (sign-uncertain) with `rho_Treg_max` not binding — the same `E_ss=influx/(L−P)`
knife-edge CD8 had pre-Tpex. Tpex freed the joint posterior to slide along the
degenerate net-rate direction. Fix = anchor the Treg *level* (density target) or make
`rho_Treg_max` bind (Tpex-style niche). Full write-up:
`notes/calibration/cd4_treg_collapse_rediagnosis.md`.

---

(original investigation narrative follows)

## Where this started

After the `a_TLA` fix (CD8 sequestration scaled by the TLA area fraction instead
of the saturating niche dial — committed 886e47e), the within-TLA and urelumab
targets went green and `cd8_pct_nonLA` improved a lot, but it's still just OUTSIDE
the 90% band: posterior median ~6.5e-5 vs observed ~0.08, so the *typical* model
draw has almost no bulk CD8, with a wide tail that nearly reaches the data
(q95 ~0.065). Same story for `cd8_density_baseline` and `cd4_pct_nonLA`. So the
residual is a CD8/CD4 absolute-count deficit, and it's reachable in the tail —
an identifiability problem, not a hard structural wall.

## What it is (and isn't)

It is *not* the denominator. We checked the composition of `nucleated_total_T` at
GVAX d21: CAF ~49% and cancer ~38% dominate (biologically right for desmoplastic
PDAC), TAMs are only ~5.6%. TAMs are over-abundant (M2 fraction runs 4-6x high),
but they're far too small a slice to drag the CD8 fraction down — fixing them
shrinks the denominator ~4%. The low CD8 fraction is a numerator problem: the
model makes ~1000x too few CD8 in absolute terms.

It is the known keystone — the same over-suppressed-effector root behind the
`tumor_fold` issue (see `structural_outlier_worklist.md`). In-tumor CD8 is
drain-dominated: proliferation ~0.144/day against a drain stack (death + four
exhaustion routes) that nearly cancels it, net rate ~-0.02/day. So the pool sits
on a near-perfect cancellation, which is why it's scale-degenerate — tiny
net-rate changes swing the count by orders of magnitude (`E_ss = influx/(L-P)`,
the denominator near zero).

## The drain knockout (the clarifying experiment)

Zeroing the *dominant* drain (Treg-mediated exhaustion) in a trace does almost
nothing — CD8 rises ~1.1x. Zeroing *all four* exhaustion routes makes CD8 explode
~21,000x and fill the `rho_CD8_max` cap. So the drains are redundant: any one
keeps CD8 down, and you only escape by removing the whole stack. There is no
"lower a couple of drains" lever — the response is a cliff, not a slope. That,
plus the anchored magnitude knobs and the not-binding carrying cap, is why the
prior lever survey declared this "not a hands-off cheap win."

## The reframe that opened the door

The observable counts `CD8 + CD8_exh` (both pools). So the four exhaustion routes
are mostly *internal transfers* (effector -> exhausted) that don't delete counted
cells — they reduce the count only because exhausted cells stop proliferating and
then die (`k_CD8_exh_death`). The real losses are the two death terms. That points
the structural fix at the *fate of the exhausted pool*, not the exhaustion rates.

## What the toy models said

A minimal ODE sandbox (`/tmp/cd8_struct_probe.py`, `/tmp/cd8_resident_toy.py`)
compared three structures on level, cliff-robustness, and checkpoint response:

- **Resident T_RM floor** (a decoupled pool fed by trafficking, not by the
  effector steady state): sets a stable minimum and fixes the baseline absolute
  miss, but it lives in both numerator and denominator of the fold, so it shrinks
  `cd8_fc` (already a near-miss). Must be decoupled-supply (an effector-fed pool
  inherits the cliff) and sized to dominate the baseline. Sound but partial.

- **Persistent exhausted** (slow `k_CD8_exh_death`, ~5-day -> ~70-day half-life):
  lifts the counted CD8 ~4x and modestly tames the cliff. Cheap — it's a
  parameter, re-anchorable to PDAC T_RM persistence — but ~4x doesn't close a big
  deficit and it barely helps identifiability. A reasonable down-payment.

- **Tpex / progenitor-exhausted compartment** (split the exhausted pool into a
  self-renewing TCF1+ progenitor that replenishes effectors, plus terminal
  exhausted): lifts the level ~10x, best tames the cliff (because the
  self-renewing reservoir has its own positive growth, decoupled from the
  effector net-rate race — it attacks the actual root of the scale-degeneracy),
  and responds to a checkpoint boost (raising the Tpex->effector replenishment
  rate, which is what anti-PD-1 and CD137 agonists do). It hits the count, the
  identifiability, and the therapy mechanism in one move.

## Biology

This is grounded in PDAC specifically, not extrapolated. CD8 T_RM are a real,
substantial, prognostically-favorable population in PDAC: Carstens et al. (Cancer
Immunol Res 2023, PMC10068448) found large CD103+CD39+ T_RM populations that
co-express PD-1/TIGIT and are functionally reversible with dual blockade; a
165-patient cohort tied the intratumoral CD8+CD103+ fraction to better DFS/OS.
The persistent-but-PD-1+ phenotype is exactly the "durable resident, not
drain-free" picture the toy needs. The progenitor/terminal exhausted split (Tpex
= TCF1+, the checkpoint-responsive reservoir) is the standard exhaustion-biology
framing and is what makes the Tpex idea more than a count fudge.

## Recommendation

Tpex is the compelling structural direction — it's the only one that serves the
CD8 count, the identifiability root, and the checkpoint-response mechanism the
nivo/urelumab work depends on. Persistent-exhausted is a cheap first probe or a
complement. The resident floor is a fallback for the absolute targets if Tpex
proves too heavy.

This is gated structural work, not a calibration tweak — and it's deliberately
deferred. The `a_TLA` fix was the right-sized win for this session; the residual
CD8 deficit is the keystone and deserves its own scoped sprint. Before any model
edit, the open task is to anchor the Tpex self-renewal rate and progenitor
fraction (what fraction of tumor-exhausted CD8 are TCF1+, and their turnover) so
the realistic lift is known rather than the illustrative ~10x.

## Rabbit holes already ruled out (don't re-walk)

Magnitude knobs (`k_CD8_T_pro`, exhaustion rates) are submodel-anchored — CSV
edits are no-ops. `rho_CD8_max` is not binding (headroom unfilled). `q_CD8_T_in`
trafficking is symmetric (scales baseline and treated together) and out of range
for a 1000x gap. Single-drain removal is a no-op (redundant stack). The IL-2
division-destiny channel (`f_IL2_synaptic`) was already fixed for `cd8_fc`. The
denominator / TAM-abundance is too small a share to matter.
