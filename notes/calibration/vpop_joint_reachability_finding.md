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

> **All numbers below use shrunk targets** (`n_obs=` supplied). Matching the observed
> proportions *exactly* over-fits their sampling noise and produces false blockers — see
> §4, trap 6. Earlier drafts of this note did exactly that; the retractions are recorded.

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
it**. It is therefore immune to every methodological trap in §4 — which matters, because
those traps killed several other findings in this note and left this one standing. **It is
the most solid result here.**

If the anti-PD-1 arm produces no differential TME response, then every gvax+nivo target is a
near-duplicate of its gvax counterpart, and wherever the data say the arms differ, **no
amount of calibration can satisfy both**. That plausibly sits underneath the long-running
d21 composition tension.

Now the top structural question: why does nivo move nothing? `k_reinvig` too weak; the
exhausted-CD8 reflux not reaching the composition readouts; or PD-1 occupancy never
propagating to the polarization arm.

---

## 2. A virtual population exists over 30 of the 46 observables

ESS **1,007 of 20,838** (4.8%), every core observable fitted to TV <= 0.05. Shippable,
provided the 16 excluded targets are **named** rather than quietly dropped.

### 2.1 How to read these numbers: use tau^2, not ESS

**Raw ESS is not comparable across observable sets**, because the achievable ESS depends on
the constraint count and on the observed sample sizes. The statistic to quote is `tau^2`:
the **model-discrepancy variance in observable space**, estimated by method of moments from
the residuals — the part of the model-vs-data gap that sampling noise alone *cannot*
explain. It needs no null simulation.

| set | ESS | tau^2 |
|---|---|---|
| **core** (30 obs) | 1,007 | **0.031** |
| **blockers** (16 obs) | 11 | **0.162** |
| all 46 | 21 | 0.077 |

Reference points from synthetic data: a **perfect** model gives `tau^2 = 0.000`; a
deliberately badly-misspecified one gives `0.066`.

So the whole-model discrepancy (0.077) is *worse than a deliberately broken synthetic
model*, and `tau^2` separates the core (0.031, mild) from the blockers (0.162, severe) by 5x
— **independently confirming the core/blocker split**, since `tau^2` knows nothing about the
greedy stopping rule that produced it.

## 3. The 16 blockers

*At `n_bins=2` with shrunk targets. `conflict = ESS(core+i) / (ESS_core * ESS_i / N)` — the
joint cost relative to what the observable's own difficulty predicts under independent
tilting.*

| conflict | n | solo ESS | kind | observable |
|---|---|---|---|---|
| 0.87 | 113 | 83% | mixed | `treg_fraction_cd4` |
| 1.10 | 113 | 51% | mixed | `cd4_helper_density` |
| 1.25 | 36 | 39% | mixed | `vegf_tissue_concentration` |
| 1.33 | 21 | 38% | mixed | `nk_fraction_baseline` |
| 1.38 | **702** | 46% | mixed | `cd8_density_baseline_pooled` |
| 1.53 | 166 | 31% | mixed | `cd8_treg_ratio_golesworthy2022` |
| 1.69 | 30 | 16% | costly | `m1_m2_ratio` (baseline) |
| 1.77 | 9 | 36% | mixed | `treg_pct_nonLA_gvax_d21` |
| 1.82 | 10 | 36% | mixed | `cd8gzmb_fc_nonLA_gvax_nivo_d21` |
| 2.21 | 9 | 24% | costly | `m2tam_pct_nonLA_gvax_d21` |
| 2.32 | 11 | 10% | costly | `th_exhausted_fraction` |
| 2.44 | 10 | 30% | mixed | `cd8_pct_nonLA_gvax_nivo_d21` |
| 2.47 | 9 | 31% | mixed | `cd8_pct_nonLA_gvax_d21` |
| 2.47 | 10 | 16% | costly | `m2tam_pct_nonLA_gvax_nivo_d21` |
| 2.63 | 7 | 18% | costly | `cd8cd137_pct_inTLA_gvax_d21` |
| 20.7 | 8 | **0.1%** | costly | `cd8cd137_pct_inTLA_urelumab_d21` |

**No coupling defects survive.** Every conflict is >= 0.87 and every blocker is `mixed` or
`costly` — the model reaches these only in a thin corner of the cloud, rather than being
*mis-wired* against the rest of the TME. An earlier draft reported `total_til_density` and
tissue IL-6 as pure coupling defects; both were artifacts (§4, trap 6).

The surviving set is the **CD8 axis** (`cd8_density_baseline` — the best-measured target we
have at n=702 — plus `cd8_treg_ratio`, `cd8_pct` in both arms, `cd8gzmb_fc`, `cd8cd137`,
`th_exhausted_fraction`), the **macrophage abundance axis** (`m2tam_pct` in both arms,
`m1_m2_ratio`), and the **Treg/CD4 readouts**. Consistent with the standing "macrophage arm
is abundance, not polarization" finding.

`cd8cd137_pct_inTLA_urelumab_d21` stands alone: solo ESS 0.1%, conflict 20.7. The model
barely reaches it under any weighting.

---

## 4. Method: six traps, each of which produced a confident false conclusion

Every one of these was believed, written down, and then retracted during this analysis. They
are why the diagnostics are library functions with tests rather than ad-hoc scripts.

1. **"Empty intersection" is meaningless.** Cloud members inside the observed IQR of *all* 46
   observables: zero — but so would a perfect model with a perfect population give, since a
   real patient sits in any one observable's IQR only ~50% of the time and 0.5^46 ~ 1e-14.
   Combinatorics, not misspecification. Deliberately **not** implemented.

2. **Raw ESS collapse is not evidence of misspecification.** Matching many marginals costs
   ESS *multiplicatively* even for a perfect model. Discriminate with `ess_scaling` (constant
   ESS *fraction* = ordinary importance-sampling cost, a bigger cloud fixes it; ESS
   *absolutely flat* in N = genuinely unreachable) — or better, just read `tau^2`.

3. **Observable ORDER changes the answer by ~100x.** An arbitrary 24-observable subset gave
   ESS 12; a greedily-chosen set of the same size gave ~1,300. Always report the set.

4. **ESS collapse with a *perfect* fit means the SOLVER is broken.** `build_quantile_constraints`
   digitized the observed sample naively, so values tied AT a bin edge all landed one side.
   Bootstrap samples off a coarse published summary often carry an atom at their own median,
   skewing that target from 0.500 to 0.444 — so two observables the model treats as the same
   variable received **contradictory targets at the same threshold**. The dual had no
   solution; the optimiser exploited floating-point noise between the columns; weights blew
   up 54x and ESS collapsed *while TV distance still looked perfect*.
   Fixed with a mid-rank ECDF. **Retracted: "m1tam is the sharpest coupling defect."**
   Run `duplicate_observables` FIRST; that is the guard.

5. **An unreachable observable costs no ESS**, because the weights correctly stay uniform
   rather than straining toward data they cannot represent. Selecting a core on ESS alone
   would admit it with a fit of TV ~1. Hence `greedy_core`'s `max_tv` gate, and hence
   `conflict_ranking` judges unreachability by *fit*, never by ESS.

6. **Exact moment matching over-fits the targets' sampling noise — and manufactures false
   blockers.** A proportion measured on 6 patients is known to about +/-20%. Forcing the
   weighted cloud to reproduce it *precisely* tilts an already-correct cloud toward that
   noise and burns ESS for the privilege: with 46 observables at a median n of 11, exact
   matching burns ~97% of the cloud reproducing noise. **The strong n-dependence this
   produces is a property of the estimator, not of virtual populations.**

   Given the real per-target n we now shrink each target toward the model's own marginal,
   `p* = p_model + s*(p_hat - p_model)` with `s = tau^2/(tau^2 + v)` and `v = p(1-p)/n`. A
   perfect model gives `tau^2 = 0` -> `s = 0` -> **no tilt at any n** (ESS stays ~100% of the
   cloud at n=6, where exact matching gives 1.1%). A displaced model gives `s -> 1` and tilts
   as hard as before, so misspecification is still caught. `n` then plays its proper role: it
   sets how much you TRUST a discrepancy, not how big the cohort is. (Same `SEM + tau^2`
   structure the submodel error models already use, one level up.)

   **Retracted: 9 of the 23 previously-reported blockers**, including *both* claimed coupling
   defects — `total_til_density` (n=113) and tissue IL-6 (n=12) — plus `collagen1` (n=8),
   `cd8_fc` (n=6), `cdc1_density`, CCL2, `m1_m2_ratio_gvax_nivo`. The core grew 23 -> 30.
   **Also retracted: the "perfect-model null" of ~3%**, which was itself computed under exact
   matching and is an artifact of it. `tau^2` supersedes it.

## 5. Controls

- **Self-target control**: feed the cloud its own marginals — weights return ~uniform. If
  this ever comes back low, nothing else here is valid.
- **The restriction classifier accepts 100% of the pool.** Those θ were already drawn through
  it at simulation time, so the plausibility filter is a **no-op** on a pool-derived cloud.
  Not a bug, but it does no work and should not be claimed as a step.

## 6. What is NOT the fix

- **Wider priors.** A more generous proposal cannot manufacture a joint region the model's
  structure forbids. (The ω-prior work in `unit_panel_spread_design.md` §6.1 is still correct
  and still needed for support — it is simply not what is blocking here.)
- **More simulation.** Re-verified under shrinkage, all 46 observables:

  | cloud N | 2,500 | 5,000 | 10,000 | 20,838 |
  |---|---|---|---|---|
  | ESS | 18.8 | 17.3 | 21.1 | 20.8 |

  An 8x bigger cloud buys nothing. The weights are locked onto a fixed handful of draws.
- **Bigger published sample sizes.** Tempting — half the targets have n <= 11 — but with
  `tau^2 = 0.077` the shrinkage factor `s` is already ~1, so the model is being asked to
  reach data it genuinely cannot reach. Higher n would raise the ceiling we are nowhere near.
- **The deferred joint-output extraction.** That supplies the *data's* correlation structure;
  the observed *marginals* are already jointly unreachable. The deferral stands.

---

## 7. Reproducing this

```bash
python -m workflows.run_vpop --diagnose
```

Artifacts land in `figures/vpop/`: `virtual_patients.csv`, `prevalence_weights.csv`,
`vpop_blockers.csv`, `vpop_core_trajectory.csv`, `vpop_ess_scaling.csv`,
`duplicate_observables.csv`, `vpop_parameter_shift.csv`, `vpop_fit_by_observable.csv`.

Bound to the pool at θ-hash `aea87f17` / model `multi_scenario_v5_qual_migration`. A model
change re-simulates the pool and every number here must be regenerated. **Pass the real
per-target `n_obs`** (from the calibration df `sample_size`) or you will re-create trap 6.

## 8. Where this stops, and what to pick up

**Diagnostics: done and merged.** Library functions with tests.

**Tracing: not started.** Nothing here has been traced through the model. We know *what* is
broken and not *why*. In priority order:

1. **Why does nivolumab move nothing?** (§1 — the top question, and the only finding immune
   to all six traps.) Start with a single-θ `qsp_sim` trace of gvax vs gvax+nivo **at the same
   θ**, and diff the species trajectories. If they are identical, the nivo dose/PK is not
   landing. If they diverge upstream but converge downstream, the propagation is the defect —
   check whether the CD8_exh -> CD8 reflux reaches the *percentage* readouts (i.e. look at the
   denominator).

2. **`m2tam_pct` and `m1_m2_ratio`** (§3, the worst `costly` blockers). Check the percentage
   *denominator* before touching the polarization rates — consistent with the standing
   "macrophage arm is abundance, not polarization" finding.

3. **`cd8_density_baseline_pooled`** — at n=702 this is the best-measured target in the whole
   set, and the model still cannot fit it alongside the core (conflict 1.38, solo ESS 46%). It
   is the single most trustworthy blocker.
