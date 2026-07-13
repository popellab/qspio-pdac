# Virtual population: what the joint diagnostics found

2026-07-13. Top-down VPop over the existing 30k simulation pool (θ-hash `aea87f17`,
model `multi_scenario_v5_qual_migration`), weighted to the 46 across-patient calibration
targets.

Code: `workflows/run_vpop.py` (driver) and `qsp_inference.vpop` — `fit_prevalence_weights`
plus the `diagnostics` module (`greedy_core`, `conflict_ranking`, `ess_scaling`,
`self_target_control`, `duplicate_observables`, `paired_effect_sizes`).

No new simulation and no emulator. The SBI training pool **is** a plausible-patient cloud:
30k θ draws, already simulated, every observable stored. Prevalence weighting needs one
cloud fitted once — unlike the hierarchical scheme, which needs a fresh cohort simulated per
training draw, and which is the whole reason the GBM emulator exists.

---

## 1. The headline: nivolumab is inert in the model

Median per-patient nivo/gvax ratio at d21, model vs data:

| readout | MODEL | OBSERVED |
|---|---|---|
| treg_pct | **1.0003** | **2.64** |
| cd8exh_pct | 0.918 | **1.92** |
| cd4_pct | **1.0004** | **1.43** |
| m2tam_pct | **1.0001** | **0.75** |
| cd8_pct | 1.017 | 1.018 |
| m1tam_pct | 1.000 | 1.000 |

Across the cloud, the gvax and gvax+nivo columns correlate at **r = 0.995–0.9999** for CD4%,
CD8%, CD8_fc, CD8exh%, m1tam, m2tam and treg%. **The model cannot tell the two arms apart.**

The data say adding nivolumab multiplies Tregs by 2.6x, exhausted CD8 by 1.9x and CD4 by
1.4x, and cuts M2 TAMs to 0.75x. The model returns 1.000 for every one of them.

This is a direct simulator-vs-data effect-size comparison with **no weighting anywhere in
it**, so it is immune to every methodological trap in §4. It is the most important result
here, and it likely sits underneath the long-running d21 composition tension: if the
anti-PD-1 arm produces no differential TME response, then every gvax+nivo target is a
near-duplicate of its gvax counterpart, and wherever the data say the arms differ, **no
amount of calibration can satisfy both**.

Now the top structural question: why does nivo move nothing? `k_reinvig` too weak; the
exhausted-CD8 reflux not reaching the composition readouts; or PD-1 occupancy never
propagating to the polarization arm.

---

## 2. A virtual population exists over 23 of the 46 observables

ESS **1,291 of 20,838**, every core observable fitted to TV <= 0.05. That is a usable
cohort, and it is shippable provided the 23 excluded targets are **named** rather than
quietly dropped.

## 3. The 23 blockers, by kind

*All numbers in this section are at `n_bins=2` (a median split per observable — the
coarsest, most conservative constraint). The driver defaults to `n_bins=5`, which matches
distributional shape more finely, costs ESS, and shifts some labels: at 5 bins
`cd8cd137_urelumab` becomes genuinely `unreachable` (solo TV 0.19) rather than merely
costly. The `kind` of a blocker is therefore a function of how hard you ask — worth stating
whenever these are quoted.*

`conflict = ESS(core+i) / (ESS_core * ESS_i / N)` — the joint cost relative to what the
observable's own difficulty predicts under independent tilting. Below 1 = it fights the core
beyond its own difficulty.

**Coupling defects — fit perfectly alone, cannot coexist with the core.** The model's
*wiring* is wrong, not its level. These are the interesting ones:

| conflict | solo ESS | observable |
|---|---|---|
| 0.60 | 85% | `total_til_density` |
| 0.66 | 89% | `PDAC_VT_IL6_tumor_tissue_diagnosis` |

**Costly — reachable, but only in a thin corner of the cloud.** `m2tam_pct` is the worst of
both worlds: costly *and* the strongest conflict of any blocker.

| conflict | solo ESS | observable |
|---|---|---|
| 0.53 | 12.7% | `m2tam_pct_nonLA_gvax_nivo_d21` |
| 0.64 | 18.9% | `m2tam_pct_nonLA_gvax_d21` |
| 1.16 | 14.6% | `m1_m2_ratio` (baseline) |
| 1.56 | 13.6% | `cd8cd137_pct_inTLA_gvax_d21` |
| 1.56 | 7.8% | `th_exhausted_fraction` |
| 1.66 / 1.70 | ~24% | `cd8_pct` (gvax / gvax+nivo) |
| 9.98 | **0.1%** | `cd8cd137_pct_inTLA_urelumab_d21` |

The remaining 13 are mixed (conflict ~0.8–1.6, solo ESS 30–70%): the CD8 axis
(`cd8_density_baseline`, `cd8_fc`, `cd8exh_pct`, `cd8_treg_ratio`, `cd8gzmb_fc`), plus
`collagen1`, `cdc1_density`, `nk_fraction`, VEGF, CCL2, `treg_pct_gvax`.

So the coupling story is the **macrophage / infiltrate / IL-6 block**: M2 TAM fraction at
d21, total TIL density, and tissue IL-6 are what the model cannot reconcile with the rest of
the TME. Consistent with the standing "macrophage arm is abundance, not polarization"
finding.

**Nothing is truly unreachable.** All 46 fit *alone* (solo TV 0.000–0.004), including
`cd8cd137_urelumab`. They block on joint cost, not on the model's inability to produce the
value.

---

## 4. Method: four traps, each of which produced a confident false conclusion

This is why the diagnostics are library functions now and not ad-hoc scripts. Every one of
these was believed, written down, and then retracted during this analysis.

1. **"Empty intersection" is meaningless.** Counting cloud members inside the observed IQR of
   *all* 46 observables gives zero — but so would a perfect model with a perfect population,
   since a real patient sits in any one observable's IQR only ~50% of the time and
   0.5^46 ~ 1e-14. Combinatorics, not misspecification. Deliberately **not** implemented.

2. **Raw ESS collapse is not evidence of misspecification.** Matching many marginals by
   importance weighting costs ESS *multiplicatively* even for a perfect model. The
   discriminator is how ESS scales with cloud size (`ess_scaling`): a roughly constant ESS
   *fraction* means ESS grows with N and a bigger cloud buys you out of it; ESS *absolutely*
   flat in N means the weights are locked onto a fixed handful of draws and more simulation
   will not find more of them.

3. **Observable ORDER changes the answer by ~100x.** An arbitrary 24-observable subset gave
   ESS 12; the greedily-chosen 23 gave ESS 1,291. Always report the set (`greedy_core`).

4. **ESS collapse with a *perfect* fit means the SOLVER is broken, not the model.** This one
   cost the most. `build_quantile_constraints` digitized the observed sample naively, so
   values tied AT a bin edge all landed on one side. Bootstrap samples off a coarse published
   summary often carry an atom at their own median, which skewed that target from 0.500 to
   0.444. Two observables the model treats as the same variable (a readout in two arms it
   cannot distinguish) then received **contradictory targets at the same threshold** — 44.4%
   below *and* 50% below. The dual has no solution, so the optimiser exploited floating-point
   noise between the two columns, weights blew up to 54x uniform, and ESS collapsed *while TV
   distance still looked perfect*. It reads exactly like a joint conflict.
   Fixed with a mid-rank ECDF. On the m1tam gvax/gvax+nivo pair — previously the strongest
   apparent conflict of all 1,035 pairs — ESS went **5,675 (27%) -> 20,612 (98.9%)**.
   **Retracted: "m1tam is the sharpest coupling defect."** It is not a blocker at all.
   Run `duplicate_observables` FIRST; that is the guard.

A fifth, smaller trap, now handled inside `greedy_core`: **an unreachable observable costs no
ESS**, because the weights correctly stay uniform rather than straining toward data they
cannot represent. Selecting a core on ESS alone would happily admit it with a fit of TV ~1.
Hence the `max_tv` gate, and hence `conflict_ranking` classifies unreachability by *fit*,
never by ESS.

## 5. Controls

- **Self-target control** (`self_target_control`): feed the cloud its own marginals — ESS
  fraction 64%, TV 0.000. The machinery is sound. If this ever comes back low, nothing else
  here is valid.
- **The restriction classifier accepts 100% of the pool.** Those θ were already drawn through
  it at simulation time, so the plausibility filter is a **no-op** on a pool-derived cloud.
  Not a bug, but it is doing no work and should not be claimed as a step.

## 6. What is NOT the fix

- **Wider priors.** A more generous proposal cannot manufacture a joint region the model's
  structure forbids. (The §6.1 ω-prior work is still correct and still needed for support —
  it is simply not what is blocking here.)
- **More simulation.** ESS is flat in N on the blocker-containing sets.
- **The deferred joint-output extraction.** That supplies the *data's* correlation structure;
  the observed *marginals* are already jointly unreachable. The deferral stands.
