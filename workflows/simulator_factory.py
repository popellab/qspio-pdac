"""Reusable construction of the fused QSP simulator stack.

Extracted from ``sbi_runner.run_inference`` (which was a ~500-line monolith)
so the same prior + per-scenario ``CppSimulator`` + ``MultiScenarioRunner``
wiring can be reused outside the SBI training loop — notably the re-centering
experiment and any notebook that wants to inject arbitrary theta via
``MultiScenarioRunner.simulate_with_parameters_all``.

The four builders mirror the original construction byte-for-byte:

    build_prior(cfg)            → PriorPair (π, π̃) in log space (+ population ω)
    build_job_manager(cfg)      → HPCJobManager with --*-branch overrides applied
    build_simulators(cfg, ...)  → {scenario: CppSimulator} + cross-scenario rows
    build_msr(sims, ...)        → MultiScenarioRunner over the sims dict

``build_prior`` is a thin ``RunConfig → PriorSpec → build_prior_pair`` adapter.
The distribution construction (composite/CSV-only, σ-overlay, derived children,
tempering, alignment) and its identity live in
:mod:`qsp_inference.priors.inference_prior`, and the theta pool the simulators
draw from is built from the *same* ``PriorSpec`` in
:meth:`qsp_hpc.simulation.cpp_simulator.CppSimulator._build_pool_spec`. That is
the point of routing through one spec: the cloud and the density it is scored
against can no longer be composed by two different code paths.

``build_fused_stack(cfg)`` composes all four for the common single call the
notebook wants. ``run_ppc_clinical.build_simulator`` is deliberately NOT routed
through here — it uses a local backend + a pinned training-snapshot priors CSV,
a genuinely different construction.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import pandas as pd

from qsp_hpc.batch.hpc_job_manager import HPCJobManager
from qsp_hpc.simulation.cpp_simulator import CppSimulator
from qsp_hpc.simulation.multi_scenario_runner import MultiScenarioRunner
from qsp_inference.priors import PriorPair, PriorSpec, build_prior_pair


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


# ============================================================================
# 1. PRIOR
# ============================================================================
def spec_from_cfg(cfg) -> PriorSpec:
    """Map a ``RunConfig`` onto the ``PriorSpec`` qsp-inference owns.

    ``skip_submodel_sync`` selects the CSV-only path by dropping the submodel
    YAML (``PriorSpec`` reads ``submodel_priors_yaml=None`` as CSV-only). The
    vary policy, derived policy and proposal temperature pass straight through;
    ``PriorSpec.__post_init__`` enforces that each of them requires the composite
    prior, which is the same refusal the old inline ``build_prior`` made by hand.

    This is the single mapping the whole run keys on: the embedding prior here
    and the theta pool in ``CppSimulator._build_pool_spec`` are built from
    ``PriorSpec`` objects that must agree field-for-field, so both must derive
    from the same ``RunConfig`` fields in the same way. Keep the two in step.
    """
    return PriorSpec(
        priors_csv=str(cfg.priors_csv),
        submodel_priors_yaml=(
            None if cfg.skip_submodel_sync else str(cfg.submodel_priors_yaml)
        ),
        vary_policy=(str(cfg.vary_policy) if getattr(cfg, "vary_policy", None) else None),
        derived_yaml=(str(cfg.derived_yaml) if getattr(cfg, "derived_yaml", None) else None),
        proposal_temperature=float(getattr(cfg, "proposal_temperature", 1.0)),
    )


def build_prior(cfg) -> PriorPair:
    """Build ``(π, π̃)`` the way the run reports and trains under.

    A thin adapter: ``RunConfig → PriorSpec → build_prior_pair``. Everything
    that used to live here — the CSV-only sampler, the σ-overlay, the derived
    substitution, the tempering-last composition and the proposal/prior
    alignment check — now lives in
    :func:`qsp_inference.priors.build_prior_pair`, so it cannot drift from the
    theta pool, which is built from the same :class:`PriorSpec`.

    The one thing that stays here is pdac-specific: the composite path is gated
    on a freshness check of ``submodel_priors.yaml`` against the current
    ``calibration_targets/submodel_targets`` tree, so a launch consuming a stale
    composite prior warns (or, under ``--strict-submodel-freshness``, aborts).
    The population ω block is loaded only in the hierarchical mode that consumes
    it.
    """
    spec = spec_from_cfg(cfg)
    if spec.is_composite:
        _check_submodel_priors_freshness(
            yaml_path=Path(spec.submodel_priors_yaml),
            submodel_dir=Path('calibration_targets/submodel_targets'),
            priors_csv=Path(spec.priors_csv),
            strict=cfg.strict_submodel_freshness,
        )
    else:
        print("  [skip_submodel_sync=True] CSV-only prior; submodel_priors.yaml ignored.")
    return build_prior_pair(
        spec,
        load_population=bool(getattr(cfg, "hierarchical", False)),
        verbose=True,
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
            read from ``build_prior(cfg).spec.submodel_priors_yaml``.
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
            # Training proposal temperature. This is the site that makes the
            # decoupling real: the cloud θ must be drawn from π̃, not π, or the
            # importance weights computed at report time would be correcting a
            # change of measure that never happened. Folded into the pool hash
            # and the simulator config hash upstream, and inert at T=1.0 so no
            # existing cached pool or simulation is invalidated.
            proposal_temperature=float(getattr(cfg, "proposal_temperature", 1.0)),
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
    prior: PriorPair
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
        submodel_priors_yaml=prior.spec.submodel_priors_yaml,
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
