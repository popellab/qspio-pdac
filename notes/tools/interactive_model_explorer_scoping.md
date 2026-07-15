# Interactive model explorer — scoping

A local web tool that renders the QSP model as an interactive diagram, lets you slide
parameters, re-simulates via the compiled `qsp_sim` (with caching), and shows calibration-target
readouts + Hill-function saturation live. Two audiences: **debugging first** (chokepoints,
oversaturated Hill gates, "how far off is each target"), presentation/reviewer view layered on later.

## Verdict

Very feasible. The backend loop — theta → XML → `qsp_sim` → observable values, with a
theta-hashed cache — is already built and battle-tested. This is a UI + a thin server over
existing infrastructure, not a rebuild.

## The one real constraint: latency

A single sim is **~5–15 s**, dominated by evolve-to-diagnosis (~10–15 s per
`notes/model/initialization_to_calibration_review.md:16`; local prior-PC smoke ≈ 5 s/sim end-to-end).

Implications:
- Interaction model is **"adjust → release → wait a few s → watch it update,"** not 60fps drag.
- **Caching makes repeats instant** — revisiting any previously-seen parameter state is a cache hit.
- For a demo-smooth 1–2 parameter sweep, **precompute a grid** offline and the frontend interpolates.
- `--dump-state`/`--initial-state` amortizes evolve, but only for params that don't change the
  diagnosis burn-in. Most QSP params DO shift the evolved steady state, so treat full re-evolve as
  the common case; don't over-promise the state-cache shortcut.

## Backend — two options

Both reuse `resources/cpp/param_all.xml` (template), `ParamXMLRenderer`
(`qsp-hpc-tools/qsp_hpc/cpp/param_xml.py`) for theta→XML, and the compiled binary
`cpp/sim/build/qsp_sim`.

**Option A — wrap `CppSimulator` (batch layer).**
`CppSimulator.simulate_with_parameters(theta[1,n], pool_suffix=...)` returns a pyarrow table with
`ts:<target_id>` columns = calibration-target values, and caches to
`{pool}_{suffix}_{hash8}/test_stats.parquet` keyed on `sha256(theta.tobytes()) + target-YAML hashes`.
`run_ppc_clinical.build_simulator()` is a ready-made factory. Single row (`n=1`) is valid.
- Pro: target readouts + caching for free.
- Con: it hides trajectories and rule columns — we need those for the Hill-saturation strip and
  the diagram overlay.

**Option B — call `qsp_sim` directly (recommended for the interactive tool).**
Render XML with `ParamXMLRenderer`, shell out to `qsp_sim` with `--csv-out` + `--rules-out`
(+ `--species-out`), parse the trajectory, and compute target values with the existing observable
wrapper (`qsp_hpc/calibration/yaml_loader.py::_generate_wrapper_code` →
`compute_test_statistic(time, species_dict)`, which `np.interp`s the observable to `index_values[0]`).
Roll a thin theta-hash → work-dir cache.
- Pro: **one run yields everything** — trajectories, Hill values (they come out as `rules` columns,
  time-resolved!), and target values. Full control of the cache. Leanest for a live tool.
- Con: re-implements a little of what `CppSimulator` does (but every piece is importable).

**Recommendation: Option B.** The Hill-saturation and diagram-overlay features need the raw
trajectory + rule columns, which A doesn't surface.

### Invocation (baseline, from the runbook §3)
```
cpp/sim/build/qsp_sim \
  --param <rendered.xml> \
  --scenario scenarios/<scenario>.yaml \
  --drug-metadata resources/cpp/drug_metadata.yaml \
  --evolve-to-diagnosis resources/cpp/healthy_state.yaml \
  --csv-out out.csv --rules-out rules.txt --species-out species.txt \
  --t-end-days <T> --min-cadence-hours 12
```
One invocation = one scenario. A multi-scenario view = one invocation per scenario (or
`MultiScenarioRunner.simulate_with_parameters_all`, which primes the same caches).

## Gotchas to bake in (found during scoping)

1. **Baseline theta must overlay `submodel_priors.yaml` medians, not raw CSV/XML defaults.**
   `param_all.xml` holds CSV defaults, which are NOT the SBI operating point. For an SBI-faithful
   baseline, overlay `notes/calibration/submodel_priors.yaml` medians. **Underflow trap:** for tiny
   lognormals (mu ≈ −23) `marginal.median` reads `0.0`; use `exp(mu)` or the sim CVODE-crashes in evolve.
2. **Priors-CSV name set must match the XML template leaves** or `ParamXMLRenderer` raises
   `ParamNotFoundError`. There's a discrepancy: `parameters/pdac_priors.csv` (262 rows) vs the
   snapshot `figures/sbi_stage2_current/delta_analysis/input/pdac_priors.csv` (177 rows). The live CSV
   reportedly has ~40 rows not in the C++ template. **First build step: resolve which name set the
   template accepts** (render the median vector, confirm no ParamNotFoundError).
3. Params that shift the evolve change the diagnosis snapshot → baseline readouts move. That's the
   intended counterfactual, not a bug.
4. `--dt-days` is dead; use `--min-cadence-hours`. A 1-day baseline at the default 4 h cadence can emit
   zero CSV rows — use `12`.

## Diagram — two paths (open decision)

- **Auto-generate from `model_structure.json`** (177 species, 329 reactions with
  reactants/products/`rate_law`/`parameters`, 521 params, 50 `H_*` values+descriptions). Complete and
  never drifts from the model, but 329 edges is a hairball — needs compartment-collapsing + focus/context
  filtering.
- **Reuse the curated schematic** `core/visualization/qsp_schematic.d2` +
  `core/visualization/elk-renderer/render_schematic.mjs` (elkjs → SVG/drawio). Clean and readable, but
  hand-maintained and only a curated subset; wiring live values onto its named nodes is the work.
- Hill formula bodies (for tooltips) live readably in `cpp/qsp/ode/ODE_system.cpp` as `AUX_VAR_H_*`;
  current **values** come straight out of each sim's `rules` columns.

## Frontend panels (debugging-first MVP)

1. **Sliders** — curated set (~8–12: PRCC top-tier or the param under debug). Ranges from
   `submodel_priors.yaml` (`exp(mu ± 2σ)`) with `pdac_priors.csv` fallback.
2. **Calibration-target readout** — one row per target: sim value vs `empirical_data.median` + `ci95`,
   colored by log-z `(ln sim − ln median)/((ln hi − ln lo)/(2·1.96))`, green if inside CI, sorted by |z|.
   This is the live "how far off" dashboard.
3. **Hill-saturation strip** — each `H_*` current value (0–1) from the rules columns at the target time;
   flag >0.95 (dead/oversaturated gate). Directly surfaces the chokepoint use-case.
4. **(v1) Diagram overlay** — live species values / flux magnitudes on nodes/edges.
5. **Scenario selector** — baseline / gvax_neoadjuvant / gvax_nivo_neoadjuvant / longterm.

## Recommended first vertical slice

1. Resolve the priors-CSV ↔ template name match; build the baseline theta (submodel-median overlay,
   `exp(mu)`).
2. Backend: FastAPI, one warm process, `POST /simulate {overrides, scenario}` → render → `qsp_sim`
   (`--csv-out --rules-out`) → theta-hash cache → parse → target ts via the yaml_loader wrapper →
   return `{targets:[{id, sim, median, ci, z}], hills:[{name, value}], traj:{species…}}`.
3. Frontend: sliders (~10 params) + colored target table + Hill strip. Static schematic SVG as a v0
   backdrop; live node coloring in v1.
4. Validate the loop end-to-end: move `k_Treg_pro`, watch `cd4_pct` move, confirm an instant cache hit
   on revisit.

## Key file references

- Binary + CLI: `cpp/sim/build/qsp_sim`; argparser in
  `.venv/.../qsp_codegen/cpp/src/qsp_sim_main.cpp`; wrapper `qsp-hpc-tools/qsp_hpc/cpp/runner.py`.
- theta→XML: `qsp-hpc-tools/qsp_hpc/cpp/param_xml.py` (`ParamXMLRenderer`); template
  `resources/cpp/param_all.xml`.
- Batch/cache: `qsp-hpc-tools/qsp_hpc/simulation/cpp_simulator.py`
  (`simulate_with_parameters`, `_resolve_ppc_context`); factory `workflows/run_ppc_clinical.py::build_simulator`.
- Observable → test stat: `qsp-hpc-tools/qsp_hpc/calibration/yaml_loader.py` (`_generate_wrapper_code`).
- Model graph + Hill values: `model_structure.json`; formulas `cpp/qsp/ode/ODE_system.cpp` (`AUX_VAR_H_*`).
- Slider ranges: `parameters/pdac_priors.csv`, `notes/calibration/submodel_priors.yaml`.
- Curated schematic: `core/visualization/qsp_schematic.d2`, `core/visualization/elk-renderer/`.
