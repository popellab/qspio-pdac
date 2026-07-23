"""Reusable construction of the fused QSP simulator stack.

Extracted from ``sbi_runner.run_inference`` (which was a ~500-line monolith)
so the same prior + per-scenario ``CppSimulator`` + ``MultiScenarioRunner``
wiring can be reused outside the SBI training loop — notably the re-centering
experiment and any notebook that wants to inject arbitrary theta via
``MultiScenarioRunner.simulate_with_parameters_all``.

The four builders mirror the original construction byte-for-byte:

    build_prior(cfg)            → composite/CSV prior in log space (+ population ω)
    build_job_manager(cfg)      → HPCJobManager with --*-branch overrides applied
    build_simulators(cfg, ...)  → {scenario: CppSimulator} + cross-scenario rows
    build_msr(sims, ...)        → MultiScenarioRunner over the sims dict

``build_fused_stack(cfg)`` composes all four for the common single call the
notebook wants. ``run_ppc_clinical.build_simulator`` is deliberately NOT routed
through here — it uses a local backend + a pinned training-snapshot priors CSV,
a genuinely different construction.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd

from qsp_hpc.batch.hpc_job_manager import HPCJobManager
from qsp_hpc.simulation.cpp_simulator import CppSimulator
from qsp_hpc.simulation.multi_scenario_runner import MultiScenarioRunner
from qsp_inference.priors.copula_prior import load_composite_prior_log


# ============================================================================
# CSV-only prior (skip_submodel_sync path)
# ============================================================================
def _load_csv_only_prior_log(csv_path):
    """CSV-only equivalent of load_composite_prior_log: independent normals
    in log-space for every parameter in the CSV, no copula correlations.

    Used when ``cfg.skip_submodel_sync=True`` — pdac_priors.csv as-is.
    """
    import csv as csv_mod
    from qsp_inference.priors.copula_prior import GaussianCopulaPrior
    from scipy import stats

    csv_params = []
    with open(csv_path, "r", encoding="utf-8") as f:
        reader = csv_mod.DictReader(f)
        for row in reader:
            csv_params.append(
                {
                    "name": row["name"],
                    "mu": float(row["dist_param1"]),
                    "sigma": float(row["dist_param2"]),
                }
            )
    param_names = [p["name"] for p in csv_params]
    marginals = [stats.norm(loc=p["mu"], scale=p["sigma"]) for p in csv_params]
    R = np.eye(len(param_names))
    prior = GaussianCopulaPrior(marginals=marginals, correlation=R, param_names=param_names)
    return prior, param_names


def _check_submodel_priors_freshness(
    *,
    yaml_path: Path,
    submodel_dir: Path,
    priors_csv: Path,
    strict: bool,
) -> None:
    """Warn (or abort) if `submodel_priors.yaml` is stale.

    Compares the per-component fingerprint manifest stored in the YAML
    header against a freshly-recomputed manifest from the current tree.
    Drift means the static composite prior the runner is about to consume
    no longer reflects the current submodel target / prior CSV / config.
    """
    try:
        from qsp_inference.submodel.freshness import (
            check_submodel_priors_freshness,
            load_stored_freshness,
        )
    except ImportError:
        # Older qsp-inference without freshness support — skip silently
        # rather than gate launches on a version bump.
        return

    if not yaml_path.exists():
        return  # downstream loader will raise its own error

    stored = load_stored_freshness(yaml_path)
    if not stored:
        msg = (
            f"  [submodel-freshness] {yaml_path} has no freshness header "
            f"(pre-fingerprint vintage). Cannot verify staleness — "
            f"regenerate with `python scripts/regen_submodel_priors.py "
            f"--rebuild-all` to add fingerprints."
        )
        if strict:
            raise SystemExit(msg + "\n  --strict-submodel-freshness set; aborting.")
        print(msg)
        return

    report = check_submodel_priors_freshness(yaml_path, submodel_dir, priors_csv)
    if report.is_fresh():
        n = len(stored)
        print(f"  [submodel-freshness] OK ({n} component fingerprints match current tree).")
        return

    print("  [submodel-freshness] STALE:")
    for line in report.format().splitlines():
        print(f"    {line}")
    print(
        "    Regenerate with `python scripts/regen_submodel_priors.py "
        "--invalidate <PARAM> [<PARAM> ...]` for the affected parameters, "
        "or `--rebuild-all` for a clean slate."
    )
    if strict:
        raise SystemExit(
            "  --strict-submodel-freshness set; aborting before consuming a stale composite prior."
        )


def _load_vary_policy(policy_path) -> list:
    """Read the top-level ``vary:`` list of param names from a policy YAML."""
    from ruamel.yaml import YAML

    yaml = YAML()
    with open(policy_path) as f:
        data = yaml.load(f)
    vary = list(data.get("vary") or [])
    if not vary:
        raise ValueError(f"vary policy {policy_path} has no non-empty `vary:` list")
    return vary


def _apply_vary_policy_overlay(prior_log, param_names, policy_path, submodel_priors_yaml):
    """σ-overlay for cloud generation (#256): pin every param outside the vary
    policy to its center μ, override σ from the population block where declared.

    Keeps center μ for all params. Params in the ``vary:`` list keep their
    center σ (or the population σ if they declare an observed_distribution);
    everything else is pinned (σ→~0, copula-decoupled). Declaration status does
    NOT force a param to vary — the vary/pin call is purely the policy, and
    "pins win over population" in the overlay so a pinned declared param (e.g.
    a reference constant that happens to carry an observed_distribution) stays
    pinned.
    """
    from qsp_inference.priors.copula_prior import (
        compose_overlay_prior,
        load_copula_prior_log,
    )

    vary = set(_load_vary_policy(policy_path))
    missing = vary - set(param_names)
    if missing:
        print(f"  ⚠ vary policy names not in prior ({len(missing)}): {sorted(missing)}")
    pin_params = [p for p in param_names if p not in vary]

    # Population σ from the block, where present. Its log-space marginals are
    # normals, so .std() is exactly the population σ.
    population_sigma: dict = {}
    try:
        pop_prior, pop_names = load_copula_prior_log(submodel_priors_yaml, block="population")
        population_sigma = {
            nm: float(pop_prior._marginals[i].std()) for i, nm in enumerate(pop_names)
        }
    except KeyError:
        pass

    overlaid, names = compose_overlay_prior(
        prior_log, population_sigma=population_sigma, pin_params=pin_params
    )
    n_vary = len(param_names) - len(pin_params)
    n_pop_applied = sum(1 for nm in population_sigma if nm in vary)
    print(
        f"  σ-overlay (vary policy): {n_vary} varying, {len(pin_params)} pinned, "
        f"{n_pop_applied} population-σ override(s)"
    )
    return overlaid, names


# ============================================================================
# 1. PRIOR
# ============================================================================
@dataclass
class BuiltPrior:
    """The composite (or CSV-only) prior in log space, plus the optional
    population ω block and the *effective* submodel_priors.yaml path (None when
    skip_submodel_sync drops it from the pool key)."""

    prior_log: object
    param_names: list
    population_prior_log: Optional[object]
    population_param_names: Optional[list]
    submodel_priors_yaml: Optional[str]


def build_prior(cfg) -> BuiltPrior:
    """Load the prior the way sbi_runner does: composite (submodel YAML + CSV)
    by default, CSV-only when ``cfg.skip_submodel_sync``, plus the population ω
    block when ``cfg.hierarchical`` and the YAML carries a ``population`` block.

    Mirrors sbi_runner lines 725-752 exactly, including the freshness check and
    stdout prints, so the composed prior is identical to a training run's.
    """
    PRIORS_CSV = cfg.priors_csv
    population_prior_log = None
    population_param_names = None

    if cfg.skip_submodel_sync:
        print("  [skip_submodel_sync=True] CSV-only prior; submodel_priors.yaml ignored.")
        prior_log_full, prior_param_names = _load_csv_only_prior_log(PRIORS_CSV)
        # Drop submodel_priors_yaml from the simulator pool key so a CSV-only
        # run doesn't share a pool with composite-prior runs.
        submodel_priors_yaml = None
    else:
        submodel_priors_yaml = cfg.submodel_priors_yaml
        _check_submodel_priors_freshness(
            yaml_path=Path(submodel_priors_yaml),
            submodel_dir=Path('calibration_targets/submodel_targets'),
            priors_csv=Path(PRIORS_CSV),
            strict=cfg.strict_submodel_freshness,
        )
        prior_log_full, prior_param_names = load_composite_prior_log(submodel_priors_yaml, PRIORS_CSV)
        if getattr(cfg, "vary_policy", None):
            prior_log_full, prior_param_names = _apply_vary_policy_overlay(
                prior_log_full, prior_param_names, cfg.vary_policy, submodel_priors_yaml
            )
        if getattr(cfg, "derived_yaml", None):
            # Derived params (power-law children of anchored parents) applied
            # AFTER the overlay, so a derived child tracks its post-overlay
            # parents and is itself neither pinned nor population-widened. This
            # keeps the embedding prior consistent with the cloud (the theta pool
            # applies the same derived_yaml).
            from qsp_inference.priors.copula_prior import (
                apply_derived_priors,
                load_derived_specs,
            )
            prior_log_full = apply_derived_priors(
                prior_log_full, load_derived_specs(cfg.derived_yaml)
            )
        if cfg.hierarchical:
            from qsp_inference.priors.copula_prior import load_copula_prior_log
            try:
                population_prior_log, population_param_names = load_copula_prior_log(
                    submodel_priors_yaml, block="population"
                )
                print(f"  Population ω block: {len(population_param_names)} param(s)")
            except KeyError:
                print("  Population ω block: absent (submodel_priors.yaml built "
                      "without the population pass; ω rides center-scale spread)")
    print(f"  Prior: {len(prior_param_names)} params (QSP)")

    return BuiltPrior(
        prior_log=prior_log_full,
        param_names=prior_param_names,
        population_prior_log=population_prior_log,
        population_param_names=population_param_names,
        submodel_priors_yaml=submodel_priors_yaml,
    )


# ============================================================================
# 2. JOB MANAGER (HPC transport + branch overrides)
# ============================================================================
def build_job_manager(cfg) -> HPCJobManager:
    """Construct the shared HPCJobManager and apply any --cpp-branch /
    --tools-branch / --codegen-branch / --cpp-jobs-per-chunk overrides
    in-place on its loaded credentials (sbi_runner lines 888-916)."""
    job_manager = HPCJobManager(verbose=True)

    # Branch overrides applied in-place on the loaded credentials. Same
    # pattern as scripts/smoke_sbi_hpc.py in qsp-hpc-tools.
    if cfg.cpp_branch:
        job_manager.config.cpp_branch = cfg.cpp_branch
    if cfg.tools_branch:
        src = job_manager.config.qsp_hpc_tools_source
        if '.git' in src:
            head, _sep, _tail = src.partition('.git')
            job_manager.config.qsp_hpc_tools_source = f'{head}.git@{cfg.tools_branch}'
        else:
            job_manager.config.qsp_hpc_tools_source = f'{src}@{cfg.tools_branch}'
    if cfg.codegen_branch:
        src = job_manager.config.cpp_codegen_source
        if '.git' in src:
            head, _sep, _tail = src.partition('.git')
            job_manager.config.cpp_codegen_source = f'{head}.git@{cfg.codegen_branch}'
        else:
            job_manager.config.cpp_codegen_source = f'{src}@{cfg.codegen_branch}'
    if cfg.cpp_branch or cfg.tools_branch or cfg.codegen_branch:
        print(
            f'  Overriding refs: cpp_branch={job_manager.config.cpp_branch}, '
            f'qsp_hpc_tools_source={job_manager.config.qsp_hpc_tools_source}, '
            f'cpp_codegen_source={job_manager.config.cpp_codegen_source}'
        )
    if cfg.cpp_jobs_per_chunk is not None:
        job_manager.config.jobs_per_chunk = cfg.cpp_jobs_per_chunk
        print(f'  jobs_per_chunk override: {cfg.cpp_jobs_per_chunk}')

    return job_manager


# ============================================================================
# 3. PER-SCENARIO SIMULATORS
# ============================================================================
@dataclass
class BuiltSimulators:
    """The per-scenario CppSimulators plus the cross-scenario target frame and
    per-scenario cross-input rows the downstream compose step consumes."""

    sims: dict
    job_manager: HPCJobManager
    cross_df: Optional[pd.DataFrame]
    cross_rows_by_scen: dict


def build_simulators(
    cfg,
    *,
    prior_param_names,
    submodel_priors_yaml,
    num_total_simulations: Optional[int] = None,
    job_manager: Optional[HPCJobManager] = None,
) -> BuiltSimulators:
    """Build one CppSimulator per scenario over the shared job_manager, mirroring
    sbi_runner lines 918-1010 (cross-scenario target load + per-scenario loop +
    the param-order invariant check).

    Args:
        prior_param_names: the composite prior's param order — checked against
            every simulator's ``param_names`` and the CSV row order.
        submodel_priors_yaml: the *effective* yaml (None under skip_submodel_sync),
            as returned by ``build_prior``.
        num_total_simulations: theta-pool sizing hint; defaults to
            ``cfg.num_total_simulations``.
        job_manager: reuse an existing manager; a fresh one (with branch
            overrides) is built when None.
    """
    if num_total_simulations is None:
        num_total_simulations = cfg.num_total_simulations
    if job_manager is None:
        job_manager = build_job_manager(cfg)

    PRIORS_CSV = cfg.priors_csv
    SCENARIOS = cfg.scenarios
    SCENARIOS_DIR = cfg.scenarios_dir
    scenario_names = list(SCENARIOS.keys())

    Path('cache').mkdir(exist_ok=True)

    from maple.core.calibration import load_calibration_targets

    # Cross-scenario targets (loaded once). Used to (a) append each scenario's
    # per-arm cross-input rows so they derive in-band, and (b) compose the
    # cross-arm reduction after sample_index alignment.
    cross_scenario_dirs = list(cfg.cross_scenario_targets or [])
    cross_df = None
    cross_rows_by_scen: dict = {}
    if cross_scenario_dirs:
        from qsp_hpc.batch.cross_scenario_derive import build_cross_input_test_stats_df
        from maple.core.calibration import load_cross_scenario_targets

        cross_dfs = [load_cross_scenario_targets(d) for d in cross_scenario_dirs]
        cross_df = pd.concat(cross_dfs, ignore_index=True)
        print(
            f"  Cross-scenario targets: {len(cross_df)} from "
            f"{len(cross_scenario_dirs)} dir(s)"
        )
    else:
        from qsp_hpc.batch.cross_scenario_derive import build_cross_input_test_stats_df

    # Build all CppSimulators (fast — no HPC calls).
    sims = {}
    for scen_name in scenario_names:
        scen_cfg = SCENARIOS[scen_name]
        scenario_yaml = scen_cfg.get(
            'scenario_yaml', f'{SCENARIOS_DIR}/{scen_name}.yaml'
        )
        # Per-arm cross-input rows for cross targets referencing this
        # scenario (None when none do → no-op append).
        cross_rows = (
            build_cross_input_test_stats_df(cross_df, scen_name)
            if cross_df is not None
            else None
        )
        cross_rows_by_scen[scen_name] = cross_rows
        sims[scen_name] = CppSimulator(
            priors_csv=PRIORS_CSV,
            binary_path=cfg.cpp_binary_path,
            template_xml=cfg.cpp_template_xml,
            subtree=cfg.cpp_subtree,
            model_version=cfg.model_version,
            scenario=scen_name,
            submodel_priors_yaml=submodel_priors_yaml,
            scenario_yaml=scenario_yaml,
            drug_metadata_yaml=cfg.cpp_drug_metadata_yaml,
            healthy_state_yaml=cfg.cpp_healthy_state_yaml,
            test_stats_df=load_calibration_targets(scen_cfg['calibration_targets']),
            cross_input_test_stats_df=cross_rows,
            model_structure_file=cfg.model_structure_file,
            job_manager=job_manager,
            t_end_days=cfg.cpp_t_end_days,
            min_cadence_hours=4.0,
            seed=cfg.seed,
            # Size the theta pool to the request — CppSimulator defaults
            # to 100k which mis-matches any NUM_TOTAL_SIMULATIONS > 100k
            # and blows up inside theta_for_indices with IndexError.
            theta_pool_size=max(num_total_simulations, 100_000),
            restriction_classifier_dir=cfg.restriction_classifier_dir,
            restriction_threshold=cfg.restriction_threshold,
            classifier_feature_fills=cfg.classifier_feature_fills or None,
            # σ-overlay vary/pin policy (#256): draws the training cloud θ from
            # the overlay prior (pins the tail, applies population σ where
            # declared) instead of the plain center composite. Threaded into
            # the theta pool so the policy actually reaches the cloud, not just
            # the Python-side embedding prior in build_prior.
            vary_policy=getattr(cfg, "vary_policy", None),
            # Derived-parameter policy: power-law children of anchored parents,
            # injected into the composite copula prior. Threaded into the theta
            # pool (folded into the pool hash) so it reaches the cloud θ, matching
            # the embedding prior in build_prior.
            derived_yaml=getattr(cfg, "derived_yaml", None),
            # qsp-hpc-tools #90 replaced the LMDB evolve cache (which
            # deadlocked on NFS write-locks at fan-out >~50, #86) with
            # append-only QSEP shards — each task writes its own shard,
            # no shared mutable store, no fcntl locks. NFS-safe by
            # construction, so the persistent theta-keyed cache is back
            # on: cross-run θ reuse skips the ~84% evolve_to_diagnosis
            # burn-in, and #90 Phase 2 fusion shares it within a run.
            evolve_cache=True,
            verbose=True,
        )

    # Param-order invariant: simulator.param_names, prior_param_names,
    # and priors_df['name'] must agree (all read the same priors CSV in
    # row order). A divergence here scrambles every NPE training column
    # against its label silently — guard the run before sbatch gets
    # involved. Cheap (just list equality), runs once per workflow.
    _csv_names = list(pd.read_csv(PRIORS_CSV)['name'])
    for _scen, _sim in sims.items():
        if list(_sim.param_names) != _csv_names:
            raise RuntimeError(
                f"param_names order mismatch: sims['{_scen}'].param_names "
                f"diverges from {PRIORS_CSV} row order. Likely cause: "
                f"simulator and runner reading different priors files."
            )
    if list(prior_param_names) != _csv_names:
        raise RuntimeError(
            f"param_names order mismatch: prior_param_names diverges from "
            f"{PRIORS_CSV} row order. Likely cause: composite-prior loader "
            f"received a different CSV than the simulator did."
        )

    return BuiltSimulators(
        sims=sims,
        job_manager=job_manager,
        cross_df=cross_df,
        cross_rows_by_scen=cross_rows_by_scen,
    )


# ============================================================================
# 4. FUSED MULTI-SCENARIO RUNNER
# ============================================================================
def build_msr(sims: dict, *, discard_trajectories: bool = False) -> MultiScenarioRunner:
    """Wrap the per-scenario sims in a MultiScenarioRunner (sbi_runner 1039).

    The runner hoists one upload of the shared (sample_index, theta) CSV and
    submits each scenario with skip_setup after the first, exposing the fused
    ``simulate_with_parameters_all`` inject-theta path.
    """
    return MultiScenarioRunner(sims, discard_trajectories=discard_trajectories)


# ============================================================================
# Convenience: build the whole stack in one call (for notebooks / experiments)
# ============================================================================
@dataclass
class FusedStack:
    prior: BuiltPrior
    sims: dict
    msr: MultiScenarioRunner
    job_manager: HPCJobManager
    cross_df: Optional[pd.DataFrame]
    cross_rows_by_scen: dict

    @property
    def param_names(self) -> list:
        return self.prior.param_names


def build_fused_stack(cfg, *, num_total_simulations: Optional[int] = None) -> FusedStack:
    """One call → prior + per-scenario sims + fused MSR, ready to inject theta.

    This is the notebook entry point. It does NOT run the freshness-gated aux
    sidecar, prune stale pools, or check the processed-tensor cache — those are
    training-loop concerns that sbi_runner keeps inline. For a re-centering
    experiment you want exactly this: load the composed prior, then push
    arbitrary theta through ``stack.msr.simulate_with_parameters_all``.
    """
    prior = build_prior(cfg)
    built = build_simulators(
        cfg,
        prior_param_names=prior.param_names,
        submodel_priors_yaml=prior.submodel_priors_yaml,
        num_total_simulations=num_total_simulations,
    )
    msr = build_msr(built.sims, discard_trajectories=cfg.discard_trajectories)
    return FusedStack(
        prior=prior,
        sims=built.sims,
        msr=msr,
        job_manager=built.job_manager,
        cross_df=built.cross_df,
        cross_rows_by_scen=built.cross_rows_by_scen,
    )
