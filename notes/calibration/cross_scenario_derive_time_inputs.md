---
status: design (ready to implement)
date: 2026-06-16
author: Joel + Claude
refines: cross_scenario_observable_spike.md (this resolves that note's open
  "timeseries-input HPC plumbing" sub-task — the part it left as "the next
  sub-task" because run_hpc doesn't ferry sim_dfs back)
---

# Cross-scenario targets: compute their inputs at derive time

## What a cross-scenario target is actually for

The joint NPE runs every scenario on the *same* θ draws and trains on the
concatenation of all per-scenario observables. So the moment a quantity is a
column in the training x, the NPE already conditions on it — and on every
relationship it has with the other columns. Conditioning the posterior on
`gvax_fold` and `untreated_fold` at their observed values *already* pins their
ratio; there is no separate "and the ratio is 0.92" left to add. The NPE does
the combining for free.

That's the lens that decides whether a cross-scenario target earns its place in
the likelihood. The only question is: **are this target's constituent quantities
already in the training x?**

- If yes, a cross-scenario likelihood term is redundant. The constituents are
  already conditioned on, so their combination is too. Worse, if the cross
  target's "data" was synthesized from those same constituents (as a mechanistic
  ratio-of-priors usually is), injecting it as a likelihood term double-counts
  the same belief. Whatever value such a relationship has is as a
  posterior-predictive *diagnostic* — "did the fit respect this rail?" — not as a
  measurement fed back into the fit.

- If no — if the constituents are deliberately kept *out* of x — then the cross
  target is the only channel for that observation, and the NPE genuinely cannot
  reconstruct it. This is the one case where a cross-scenario likelihood term is
  legitimate and non-redundant.

Our one genuine cross target is exactly the second case.
`cd8_intla_number_invariance_nivo_vs_urelumab` encodes Heumann's finding that
adding urelumab changes CD8 *activation state*, not within-TLA CD8 *number*: the
day-21 ratio of within-TLA CD8 count (`V_T.CD8_TLA + V_T.CD8_TLA_act`) between
the urelumab arm and the gvax+nivo arm is ~1.0. We specifically do **not** want
the absolute within-TLA count in x as a standalone constraint — the unmodeled
B-cell denominator only cancels in the ratio, so a standalone count target would
pull the fit toward a number we don't actually trust. Because the count is held
out of x by design, the invariance ratio is real, non-redundant information, and
the cross target is the only way to inject it.

## Why the existing machinery doesn't fit, and what replaces it

The current schema offers two input kinds, and the conceptual frame above
explains why both are wrong for us:

- **`test_statistic`** points the cross input at a per-scenario test stat and
  reads it out of that scenario's `x_raw`. By construction it reuses a column
  that's *already in x* — which is precisely the redundant case. This mechanism
  can't carry information the NPE doesn't already have; the only "cross target"
  it can express is one the NPE already owns. It should not exist as a likelihood
  input.

- **`timeseries`** hands the composer the raw trajectory so it can compute its
  own input. Self-contained and not borrowed from another YAML — conceptually the
  right shape — but it asks `sbi_runner` to ship full per-sim `sim_df`s back from
  the HPC fan-out, which is why it was deferred and never ran.

The replacement is a single kind, **`cross_input`**: a per-scenario scalar the
cross target defines for itself, computed at derive time into a channel reserved
for cross targets that never enters the NPE x. Self-contained like `timeseries`
(nothing borrowed), but computed at the source like a test stat (nothing
ferried).

The realization that makes it cheap: a cross target's per-scenario input —
`CD8_TLA + CD8_TLA_act` at day 21 — is just another scalar-from-trajectory
observable. The same worker pass that derives the regular test stats can compute
it, in the same row-group loop, while the trajectory is still in hand and before
`discard_trajectories` drops it.

What the worker *can't* do is the reduction — the C/B ratio. The derive worker is
scenario-local: the gvax+nivo sims and the urelumab sims come from separate
worker invocations (different nodes, different times), so no single worker sees
both arms at one θ. The two arms first coexist back in `sbi_runner`, after every
scenario's matrix is gathered and re-aligned on `sample_index` (scenarios drop
different draws to NaN, so they're intersected to a shared sample set before any
cross-arm math). That's the first place "row i of nivo" and "row i of urelumab"
mean the same draw, so that's where the reduction lives. The split follows data
locality exactly: per-arm scalar on the worker, cross-arm reduction downstream.

## What changes, and where — append-then-strip (Option B)

Two architectures get the same end state (per-arm scalar computed at derive
time, never in the NPE training x). The one we built reuses the existing
test-stats transport instead of building a parallel channel:

- **Option A — separate cross_inputs channel.** The derive worker writes a new
  `chunk_*_cross_inputs.csv`, and it rides a new path back: `ScenarioResult`
  gains a `cross_inputs` field, `run_hpc` returns it, `download_test_stats_fused`
  pulls it through the fused remote-combine tarball, `MultiScenarioRunner`
  gathers it. Heavy, Rockfish-bound, touches battle-tested transport code.

- **Option B — append-then-strip (chosen).** A cross input is *just a test stat*
  (a scalar-from-trajectory observable). Append the per-arm rows to each
  scenario's test-stats CSV; they derive by the exact same machinery, ride the
  **existing** test-stats matrix transport into `x_raw`, and "keep off the NPE x"
  becomes a strip in `sbi_runner`. No new channel, no transport surgery.

Same insight that made the runtime pintless: don't build a parallel mechanism
when the existing one already carries it.

**1. Schema — `maple/.../core/calibration/cross_scenario_target.py`.** Replace
the two input kinds with one `cross_input`. Each `observable.inputs[]` entry
owns its per-arm observable: `observable_code` (a
`compute_test_statistic(time, species_dict)` returning one scalar — the exact
per-scenario test-stat contract) plus `required_species`. The top-level
`observable.code` is a pure pintless reduction `compute(inputs) -> float` over
the per-arm scalars. Self-contained: no reference to any other target. (The
runtime is pintless throughout — no per-input `units`, no `ureg`.)

**2. Loader — `qsp_hpc/calibration/cross_scenario_loader.py`.** Serialize each
input as `{role, scenario, observable_code, required_species}`; reject the
retired `input_kind`/`test_statistic_id` fields loudly.

**3. Derive helper — `qsp_hpc/batch/cross_scenario_derive.py` (new).**
`build_cross_input_test_stats_df(cross_df, scenario)` reshapes every per-arm
input referencing that scenario into a `test_stats_df`-style frame
(`test_statistic_id = {target}::{role}`, `required_species`,
`model_output_code`). A cross input is exactly a scalar-from-trajectory
observable, so the existing `build_test_stat_registry` /
`compute_test_statistics_batch` compute it — no new compute path.

**4. CppSimulator — `qsp_hpc/simulation/cpp_simulator.py`.** New
`cross_input_test_stats_df` param; the rows are concatenated onto the scenario's
test-stats CSV before it's written. Appending rows changes the CSV content, so
the content-derived `test_stats_hash` invalidates the derive cache
automatically — no separate hashing. After `run_all` the `{target}::{role}`
columns are already in `x_raw` + `observable_names` via the normal transport.

**5. Compose — `qsp_hpc/batch/cross_scenario_worker.py`.** Pintless reduction
over a per-scenario `cross_inputs` channel: `scenario_meta[scen]['cross_inputs']`
is `{key -> 1d array}`, the composer reads `{target}::{role}` per input and
calls `compute(inputs)`. The `x_raw`/`timeseries`/`_parse_unit`/Pint branches
are gone (this was the last Pint user in `qsp_hpc`; `utils/unit_registry.py` is
deleted).

**pdac-build glue — `workflows/sbi_runner.py`.** Load `cross_df` once before
Phase 1; pass each scenario its `build_cross_input_test_stats_df(...)` rows via
`cross_input_test_stats_df=`. Post-gather (Phase 3), split the
`{target}::{role}` columns out of `x_raw`/`observable_names`/`target_df` into
`scenario_meta[scen]['cross_inputs']` (exact key membership, not a `::`
substring), so the rest of the per-scenario pipeline never sees them. Rebase
those arrays by the same `order` in the alignment block. Then the compose block
calls `compute_cross_scenario_statistics(scenario_meta, cross_df)` and splices
the `_cross_scenario` virtual scenario through the joint NaN filter / noise /
copula unchanged. `run_config` defaults `cross_scenario_targets` to the
`calibration_targets/cross_scenario` dir. The invariance YAML is rewritten so
each input carries the within-TLA-number-at-d21 `observable_code` and the
reduction is `inputs['urelumab'] / inputs['nivo']` (with a zero-denominator
guard).

Zero changes to `ScenarioResult` / `run_hpc` / `download_test_stats_fused` /
`MultiScenarioRunner` — the cross inputs ride the test-stats transport.

The one tradeoff vs Option A: the `{target}::{role}` columns sit in `x_raw`
transiently and must be reliably stripped before the joint NaN filter (done by
exact key set, so a real observable id can't be mistaken for one).

## The existing test_statistic target

`tumor_diameter_fold_d90_gvax_vs_untreated.yaml` is the lone live user of the
`test_statistic` kind. By the frame above it's the redundant case: both its
constituents (`tumor_diameter_fold_d90_gvax_mechanistic`,
`tumor_diameter_fold_d90_untreated`) are standalone per-scenario targets already
in x, and its own empirical_data was synthesized by composing those two priors.
So as a likelihood term it adds nothing the NPE doesn't already condition on, and
it re-asserts a belief that's already in the fit through its constituents. Its CI
is even wider than either constituent's, so it isn't tightening anything either.

Recommendation: **remove it.** The "GVAX shouldn't grow faster than untreated at
the same θ" rail it encodes is still worth having, but as a posterior-predictive
diagnostic computed from the two fold columns already in x — not as a likelihood
target. Removal is clean: cross targets are wired only through
`cfg.cross_scenario_targets` (empty by default), so the file isn't active in any
current run; deleting it touches nothing live. If we want the rail back later, it
belongs in the audit's predictive-uncertainty section, not in the calibration
target set.

With both legacy kinds gone, `cross_input` is the only cross-scenario input kind,
and it's the only one that's statistically legitimate: a cross-scenario target
earns its place in the likelihood exactly when its constituents are held out of
x, which is what `cross_input` does and what `test_statistic` (reuse a column
already in x) structurally cannot.

## Status

Implemented (Option B). maple schema + loader + derive helper + pintless
composer + CppSimulator append are committed on `feature/cross-input-kind` in
maple and qsp-hpc-tools (qsp_hpc is now Pint-free on the runtime path). pdac-build
glue, the rewritten invariance YAML, the tumor-fold removal, and the
`run_config` default are on `feature/tla-compartment`. Unit + end-to-end derive→
compose tests pass; the full pipeline is exercised by the next HPC SBI run (the
ratio should appear as a `_cross_scenario` observable in the predictive summary).
