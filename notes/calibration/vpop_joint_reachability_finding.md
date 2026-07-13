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

### 2.1 How to read any ESS number here: the perfect-model null

**Raw ESS is uninterpretable on its own**, and quoting it without the null invites a false
alarm. A model that reproduces the population *exactly* still cannot reach ESS = N: the
observed targets are estimated from a finite sample, so they carry sampling noise, the weights
must tilt to match it, and the tilt costs ESS.

The scale is easy to underestimate. Our **median published sample size is 11 patients**
(range 6–702). With 46 observables at that n, a **perfect** model lands at ESS ~647 — about
**3% of the cloud**. So "ESS is only 3%" is not, by itself, a finding.

`misspecification_ratio` compares the measured `D^2 = N/ESS - 1` against that Monte-Carlo null
(observed data drawn from the cloud itself at each target's real n). ~1 means indistinguishable
from a perfect model; >> 1 means the cloud's marginals are genuinely displaced.

| set | measured ESS | perfect-model null | ratio |
|---|---|---|---|
| **core** (23 obs) | 1,291 | 4,372 | **4x** |
| **blockers** (23 obs) | 10 | 2,243 | **260x** |
| all 46 | 18 | 647 | 37x |

The core sits within 4x of what a perfect model could do. The blockers are **260x** off. This
**independently confirms the core/blocker split** — it is reproduced by a statistic that knows
nothing about the greedy stopping rule that produced the split, so it is not an artefact of it.

Quote the ratio, not the bare ESS: ESS is not comparable across observable sets, because the
null itself moves with the constraint count and the observed sample sizes.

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
- **More simulation.** Re-verified *after* the trap-4 solver fix, on all 46 observables at
  `n_bins=2`:

  | cloud N | 2,500 | 5,000 | 10,000 | 20,838 |
  |---|---|---|---|---|
  | ESS | 14.8 | 14.6 | 18.1 | 18.2 |
  | ESS fraction | 0.59% | 0.29% | 0.18% | 0.09% |

  An 8x bigger cloud buys 23% more ESS. Absolutely flat, fraction falling as 1/N: the weights
  are locked onto a fixed handful of draws and more simulation finds no more of them.
- **The deferred joint-output extraction.** That supplies the *data's* correlation structure;
  the observed *marginals* are already jointly unreachable. The deferral stands.

---

## 7. Reproducing this

```bash
python -m workflows.run_vpop --diagnose          # full run + diagnostics
python -m workflows.run_vpop --n-bins 2          # the setting used in §3
```

Artifacts land in `figures/vpop/`:

| file | what |
|---|---|
| `virtual_patients.csv` | 2,000 θ resampled in proportion to prevalence |
| `prevalence_weights.csv` | the weight per cloud member |
| `vpop_blockers.csv` | the §3 table: conflict, solo ESS, solo TV, kind |
| `vpop_core_trajectory.csv` | ESS after each greedy addition |
| `vpop_ess_scaling.csv` | the §6 discriminator |
| `duplicate_observables.csv` | the collinearity guard (run this first) |
| `vpop_parameter_shift.csv` | VPop σ / prior σ per parameter — which parameters the data actually constrained |
| `vpop_fit_by_observable.csv` | per-observable TV distance and support |

Bound to the pool at θ-hash `aea87f17` / model `multi_scenario_v5_qual_migration`. A model
change re-simulates the pool and every number here must be regenerated.

## 8. Where this stops, and what to pick up

**Diagnostics: done and merged** (qsp-inference#49, pdac#243, pdac#244). They are library
functions with tests, not scripts.

**Tracing: not started.** Nothing below has been traced through the model. We know *what* is
broken and not *why*. In priority order:

1. **Why does nivolumab move nothing?** (§1 — the top question.) The model returns a
   nivo/gvax ratio of 1.000 for treg_pct, cd4_pct and m2tam_pct where the data say 2.64,
   1.43 and 0.75. Candidate entry points: `k_reinvig` too weak to matter at d21; the
   CD8_exh -> CD8 reflux firing but not propagating to the *composition* readouts (which are
   percentages — check the denominator); or PD-1 occupancy never reaching the macrophage
   polarization arm at all. Start with a single-θ `qsp_sim` trace of the gvax vs gvax+nivo
   scenarios at the same θ and diff the species trajectories — if they are identical, the
   nivo dose/PK is not landing; if they differ upstream but converge downstream, the
   propagation is the defect.

2. **The two coupling defects** (§3): `total_til_density` and tissue IL-6 both fit *perfectly*
   alone (solo ESS 85% / 89%) yet cannot coexist with the core. That is a wiring problem, not
   a level problem. IL-6 is iCAF-secreted and drives macrophage polarization; TIL density
   couples to macrophage abundance — so this is very likely the same macrophage/infiltrate
   block as (1) and may resolve with it.

3. **`m2tam_pct`** is worst on both axes (costly *and* the strongest conflict). Consistent
   with the standing "macrophage arm is abundance, not polarization" finding — check the
   percentage *denominator* before the polarization rates.

**Do not** re-run the blocker ranking without also quoting `n_bins` (§3 caveat), and **do**
run `duplicate_observables` before trusting any joint number (§4, trap 4).
