"""SBI run configuration — the heavy-import-free half of sbi_runner.

Split out so importers that only need ``RunConfig`` (e.g. CI smoke tests
checking field defaults) don't have to pay for ``torch``, ``sbi``,
``matplotlib``, etc. ``workflows.sbi_runner`` re-exports the symbols
defined here for backward compatibility.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional


DEFAULT_SCENARIOS = {
    'baseline_no_treatment': {
        'calibration_targets': ['calibration_targets/baseline_no_treatment'],
        # scenario_yaml auto-derives to f'{cfg.scenarios_dir}/{scen_name}.yaml'
        # if omitted (which is the convention in pdac-build/scenarios/).
    },
    'clinical_progression': {
        # Literature dir + mechanistic-prior dir (qsp-hpc-tools >= a97c2c0
        # accepts a list of cal-target dirs and unions YAMLs by basename
        # with collision detection).
        'calibration_targets': [
            'calibration_targets/clinical_progression',
            'calibration_targets/mechanistic/clinical_progression',
        ],
    },
    'gvax_neoadjuvant_zheng2022': {
        'calibration_targets': [
            'calibration_targets/gvax_neoadjuvant',
            'calibration_targets/mechanistic/gvax_neoadjuvant',
        ],
    },
    'gvax_nivo_neoadjuvant_zheng2022': {
        'calibration_targets': [
            'calibration_targets/gvax_nivo_neoadjuvant',
            'calibration_targets/mechanistic/gvax_nivo_neoadjuvant',
        ],
    },
    # Arm C of Heumann 2023 (GVAX + nivo + urelumab/CD137 agonist), neoadjuvant
    # day-21 resection. Carries ONLY its own genuine Arm-C measurement: the
    # within-TLA CD8+CD137+ fraction (cd8cd137_pct_inTLA_urelumab_d21). The model
    # HAS a within-TLA compartment (tla_module.m); urelumab is a within-TLA CD8
    # activation-STATE conversion, so this target anchors the CD137 effect.
    #
    # It deliberately does NOT inherit the gvax_nivo bulk d21 panel. That panel is
    # Li 2022 (GVAX+nivo, Arms A/B only — Li has no urelumab arm), and Heumann
    # reports no bulk-tumor mIHC composition for any arm. Reusing the Li 2022
    # Arm-B bulk targets here would (1) double-count the same measurements that
    # already constrain the gvax_nivo scenario in the joint likelihood, and
    # (2) wrongly score the Arm-B no-urelumab within-TLA value (0.6%) against the
    # urelumab simulation, which by construction drives that fraction high (it was
    # 0% joint-reachable). Bulk-TME parameters stay constrained globally via the
    # shared theta across baseline/gvax/gvax_nivo; Arm C just adds the urelumab
    # fingerprint on top.
    'gvax_nivo_urelumab_neoadjuvant_heumann2023': {
        'calibration_targets': [
            'calibration_targets/gvax_nivo_urelumab_neoadjuvant',
        ],
    },
}

# Default paths into pdac-build's in-repo C++ tree (post-PR-#46). The local
# binary + template feed the binary-aware config_hash CppSimulator computes;
# the actual sims run on HPC via job_manager. Build the local binary with
# `make refresh-cpp` (writes cpp/sim/build/qsp_sim).
# Override on a per-environment basis via RunConfig.cpp_* fields or
# --config-json. The legacy --SPQSP_PDAC sibling-checkout layout is gone.
_PDAC_BUILD_ROOT = Path(__file__).resolve().parent.parent


@dataclass
class RunConfig:
    """Configuration for a single SBI inference run.

    All fields default to the historical sbi_workflow.py values, so
    `run_inference(RunConfig())` reproduces the original script's behavior.

    Sweep axes (most common overrides):
        seed, npe_hidden_features, npe_num_transforms,
        num_total_simulations, n_train_subsample.
    """
    # --- sweep axes ---
    seed: int = 2025
    # Density estimator. 'maf' (default) won the 2026-06-07 estimator grid: on the
    # information-limited PDAC map (~8 of 235 params identifiable) a small MAF beats
    # the old NSF-192/9 and a linear-Gaussian control on the held-out log-density
    # scoring rule, recovers more params, has positive contraction, and is the only
    # estimator that trains without the epoch-3 overfit. See
    # notes/calibration/npe_training_diagnostics.md. 'nsf' kept for comparison.
    npe_model: str = 'maf'
    npe_hidden_features: int = 64
    npe_num_transforms: int = 3
    num_total_simulations: int = 5000
    n_train_subsample: Optional[int] = None  # None = use all valid train rows

    # --- seeds (don't change casually) ---
    # Each RNG source is independently seeded so reseed-stability audits and
    # noise/cohort ablations can vary one source at a time. Set distinct
    # defaults so different sources don't accidentally share an RNG stream.
    #   seed                  — CppSimulator (theta pool / aux draws) and
    #                            catch-all np.random global seed
    #   cache_sampling_seed   — sim-pool subsampling for training rows
    #   split_seed            — train/test split shuffling
    #   npe_seed              — NPE training init + posterior sampling +
    #                            PPC subsample
    #   noise_seed            — observation-noise injection
    #   cohort_seed           — cohort RE shift (uses cohort_seed for train,
    #                            cohort_seed+1 for test)
    cache_sampling_seed: int = 2025
    split_seed: int = 2027
    npe_seed: int = 2031
    noise_seed: int = 2029
    cohort_seed: int = 2033

    # --- NPE training ---
    npe_num_bins: int = 10
    npe_training_batch_size: int = 128
    npe_max_epochs: int = 500
    # If set, skip training and load a pretrained density_estimator.pt from
    # this directory. Expects density_estimator.pt + learning_curve.csv +
    # metrics.json (written by workflows/delta/train_npe_delta.py).
    pretrained_dir: Optional[Path] = None
    # If True, offload NPE posterior sampling (test-obs + observed-data) to
    # Delta GPU in a single batched round-trip via workflows/delta/
    # run_delta_sampling.sh. Requires pretrained_dir to be set.
    sample_on_delta: bool = False
    # If True, run step 5 + 5b (test-set posterior sampling, R² recovery, SBC
    # ECDF, local calibration). Produces recovery.png, sbc_ecdf_*.png,
    # local_calibration.csv, posterior_summary.csv — used by parameter_audit /
    # promote_sbi_stage2 selectors but NOT by misspec_audit. Default False
    # (skipped) for fast misspec-focused iteration. Incompatible with
    # sample_on_delta=True (delta path bundles steps 5 + 6).
    eval_npe_theta_space: bool = False
    # If True, cache the post–step-2 processed tensors (theta/x train+test,
    # copula-transformed observed, etc.) to cache/sbi_processed/<key>.pkl
    # so subsequent runs with the same model_version / scenarios / tier /
    # subsample / seeds skip the ~3-4 min sim rehydration. Incompatible
    # with misspec_detection_mode and run_posterior_predictive (those
    # paths need scenario_meta['simulator'] which isn't cached).
    cache_processed_tensors: bool = False
    # If True, stop after step 2 + artifact writing; skip training, diagnostics,
    # posterior sampling, etc. Intended for the sweep driver to stage
    # artifacts for Delta GPU training. Exits with a small metrics dict.
    stage_artifacts_only: bool = False

    # --- null-shuffle diagnostic ---
    # When True, permute x_train rows relative to theta_train just before
    # NPE.append_simulations(). Destroys all true (theta, x) coupling, so the
    # trained NPE has zero likelihood signal — any contraction or shift in the
    # resulting local_calibration.csv is a per-param artifact floor for this
    # architecture / N / hyperparameter set. Pair with a real run on the same
    # pool to subtract the floor: real_contraction - null_contraction. See
    # 2026-05-01 GMCSF phantom-contraction investigation. CLI: --null-shuffle.
    null_shuffle: bool = False
    null_shuffle_seed: int = 9999

    # --- model + priors ---
    model_version: str = 'multi_scenario_v5_qual_migration'  # bumped 2026-04-27 after qual→cal migration + new mechanistic targets — fresh pool desired.
    model_description: str = 'PDAC multi-scenario SBI: joint inference across N scenarios'
    model_script: str = 'immune_oncology_model_PDAC'  # legacy MATLAB tag; kept for run metadata only
    priors_csv: str = 'parameters/pdac_priors.csv'
    model_structure_file: str = 'model_structure.json'
    submodel_priors_yaml: str = 'notes/calibration/submodel_priors.yaml'
    # If True, build the prior from priors_csv only (independent normals per
    # parameter, no copula correlations from submodel_priors.yaml). The
    # simulator pool key drops submodel_priors_yaml in this mode, so the pool
    # cache is keyed solely on the CSV. Useful when iterating on stage-2
    # wiring or running smoke tests against deliberately wide priors that
    # shouldn't be tightened by the static composite. CLI: --skip-submodel-sync.
    # Default flipped to False on 2026-05-04 — composite prior is the
    # standard debugging mode; CSV-only is opt-in.
    skip_submodel_sync: bool = False
    # When True, abort the run if `submodel_priors.yaml` has stale
    # per-component fingerprints (or no fingerprint header at all).
    # Default False: warn loudly and continue, since freshness drift is
    # not always intentional but also shouldn't block exploratory runs.
    # CLI: --strict-submodel-freshness. Has no effect when
    # `skip_submodel_sync=True` since the composite prior is unused then.
    strict_submodel_freshness: bool = False

    # --- VPop σ-overlay vary/pin policy (#256) ---
    # Path to a vary/pin policy YAML (a top-level ``vary:`` list of param names).
    # When set (and not skip_submodel_sync), build_prior applies a σ-overlay to
    # the composite center prior for cloud generation: every param NOT in the
    # vary list is pinned to its center μ (σ→~0, copula-decoupled), and params
    # with a population ``observed_distribution`` get their population σ. Reduces
    # VPop over-dispersion from the ~200-param tail riding a guessed CSV σ.
    # None → no overlay (every param rides center-scale spread). CLI: --vary-policy.
    vary_policy: Optional[str] = None

    # When set, build_prior replaces the listed params by power-law children of
    # their parents (derived priors): value_d = coeff * prod parent^power,
    # coeff ~ LogNormal(log_coeff, sigma_coeff). Applied AFTER the σ-overlay, so a
    # derived child tracks its post-overlay parents and is itself neither pinned
    # nor population-widened. The defensible home for no-data params that are
    # structural children of an anchored parent (e.g. k_CD8_T_vac_pro = f *
    # k_CD8_T_pro). None → no derived params. CLI: --derived-yaml.
    derived_yaml: Optional[str] = None

    # --- training proposal (decoupled from the reporting prior) ---
    # Temperature T of the training proposal π̃ = π^(1/T). Every log-space
    # marginal of the composite prior is normal, so this is exactly σ → √T·σ
    # with the copula correlation untouched: one knob, derived FROM π rather
    # than hand-set beside it.
    #
    # The proposal's job is computational (cover the region the posterior might
    # occupy, keep the flow trained there); the prior's job is scientific (what
    # the literature says, what a virtual population is drawn from). Conflating
    # them is what forces a modeller to widen a prior for coverage and then find
    # the population over-dispersed. Training draws θ from π̃; reported
    # posteriors are carried back to π by importance weights π/π̃
    # (qsp_inference.inference.importance).
    #
    # T = 1.0 makes π̃ the *same object* as π: no reweighting, no change to the
    # pool hash or the simulator config hash, byte-identical runs. Leave it at 1
    # until the weighted-SBC gate has passed on the path.
    #
    # Applies only to the composite prior. skip_submodel_sync builds uniform and
    # beta marginals in places, where σ·√T has no meaning, so that combination
    # is refused rather than silently approximated. CLI: --proposal-temperature.
    proposal_temperature: float = 1.0

    # --- scenarios ---
    scenarios: dict = field(default_factory=lambda: dict(DEFAULT_SCENARIOS))
    # Where per-scenario YAMLs live (used to auto-derive the scenario_yaml
    # path when a scenario dict in `scenarios` doesn't set one explicitly).
    scenarios_dir: str = 'scenarios'

    # --- auxiliary parameters (measurement-bridging, jointly inferred) ---
    # Path to auxiliary_config.yaml declaring hierarchical groups for
    # measurement-bridging parameters (serum:tumor ratios, cross-species
    # translation factors, IHC-to-concentration conversions). Members are
    # auto-discovered by walking each scenario's calibration_target dirs at
    # workflow start. Empty / missing config + no member declarations is a
    # no-op (preserves pre-aux runner behavior).
    auxiliary_config_path: str = 'auxiliary_config.yaml'

    # --- cross-scenario calibration targets ---
    # List of directories holding CrossScenarioCalibrationTarget YAMLs
    # (sibling schema in maple). Each target's per-arm inputs are
    # self-contained observables; the runner appends them to each scenario's
    # test stats so they derive in-band ({target}::{role}), strips them out of
    # the NPE training x after gather, and composes the cross-arm reduction
    # into one virtual "_cross_scenario" block that flows through the joint
    # NaN filter, noise injection, copula transform, and concatenation
    # alongside real scenarios. Empty disables the whole path.
    cross_scenario_targets: list = field(
        default_factory=lambda: ['calibration_targets/cross_scenario']
    )

    # --- C++ backend (qsp_sim) ---
    # qsp_sim binary + template XML on the local filesystem. Used for the
    # binary-aware config_hash CppSimulator computes; the actual sims run
    # on HPC via job_manager. Build with `make refresh-cpp` (writes
    # cpp/sim/build/qsp_sim from the in-repo cpp/qsp/ode/ codegen + the
    # in-repo resources/cpp/param_all.xml template).
    cpp_binary_path: str = str(_PDAC_BUILD_ROOT / 'cpp/sim/build/qsp_sim')
    cpp_template_xml: str = str(_PDAC_BUILD_ROOT / 'resources/cpp/param_all.xml')
    cpp_subtree: str = 'QSP'
    # Resource YAMLs that are constant across scenarios. Live alongside the
    # in-repo C++ template under resources/cpp/.
    cpp_drug_metadata_yaml: str = str(_PDAC_BUILD_ROOT / 'resources/cpp/drug_metadata.yaml')
    cpp_healthy_state_yaml: str = str(_PDAC_BUILD_ROOT / 'resources/cpp/healthy_state.yaml')
    # qsp_sim reads stop_time from the scenario YAML when present and
    # overrides --t-end-days, so this is a fallback only.
    # min_cadence_hours bounds the output sampling cadence (not the
    # integrator step, which CV_ONE_STEP chooses adaptively).
    cpp_t_end_days: float = 1.0
    cpp_min_cadence_hours: float = 12.0

    # --- Classifier-based prior restriction ---
    # Path to a RestrictionClassifier serialization dir (classifier.pkl +
    # metadata.json). When set, the theta pool is rejection-sampled against
    # the classifier so only thetas with p(valid) >= restriction_threshold
    # are drawn. Produced by workflows/restrict_prior_train.py. Yields a
    # different pool cache key → does NOT collide with unrestricted pools.
    restriction_classifier_dir: Optional[str] = 'tests/fixtures/restriction_classifier'
    restriction_threshold: float = 0.7
    # Fills for classifier features missing from the live priors CSV (e.g. a
    # parameter the classifier was trained on but has since been retired).
    # Threaded into theta_pool via accept_named so a drifted prior can still
    # use the existing classifier. ``IFNg_50: 1000.0`` covers the 2026-04
    # retirement of the IFNg_50 Hill EC50. ``phi_col_ref: 0.12`` and
    # ``rho_collagen: 0.025`` cover the 2026-04 move of those structural
    # anchors out of the priors (issue #93) — values match
    # parameters_PDAC.m defaults.
    classifier_feature_fills: dict = field(default_factory=lambda: {
        "IFNg_50": 1000.0,
        "phi_col_ref": 0.12,
        "rho_collagen": 0.025,
        # alpha_Treg_cap → rho_Treg_apCAF_extra → retired entirely
        # (2026-05-01): the apCAF→Treg-cap pathway was removed after a
        # counterfactual SBI showed the data prefers it off. The
        # restriction classifier was trained at α=2 (cap-pathway
        # active), so it expects this feature in its input vector.
        # Fill at the legacy α=2.0 to keep the classifier usable
        # without retraining; the value is structurally inert now
        # (the parameter doesn't exist in the model) and only
        # threads through the classifier's prior-rejection step.
        "alpha_Treg_cap": 2.0,
        # apCAF_50_Tcap retired alongside the cap pathway in #128.
        # Same logic — classifier was trained with it as a feature;
        # fill at legacy default (5e6) keeps the classifier usable
        # without retraining.
        "apCAF_50_Tcap": 5e6,
        # APC0_cDC{1,2}_T renamed → cDC{1,2}_recruit_target_T on
        # 2026-05-02 (semantic rename: parameter is a recruitment-target
        # density, not a realized density — see notes/model/
        # cdc1_homeostasis_vs_recruitment.md). Classifier was trained
        # against the old names; fill at legacy default values keeps
        # it usable until next regen.
        "APC0_cDC1_T": 5e4,
        "APC0_cDC2_T": 2e5,
        # k_Th_act retired 2026-05-18 (Th_module.m refactored to mass-action
        # k_T_activation_per_APC, parity with CD8). Classifier trained with
        # k_Th_act as a feature; fill at legacy default (10.0) to keep it
        # usable until next regen. Structurally inert — parameter no longer
        # exists in the model.
        "k_Th_act": 10.0,
        # IL10_50 split 2026-05-23 into IL10_50_M2 / IL10_50_APC / IL10_50_Treg
        # (see core/modules/macrophage_module.m). Classifier was trained with
        # the legacy single IL10_50 as a feature; fill at the legacy default
        # (8.0 pM, identical to the new IL10_50_M2 prior median) keeps the
        # classifier usable until next regen. Structurally inert — the legacy
        # parameter no longer exists in the model.
        "IL10_50": 8.0,
        # p_pex_renew retired 2026-06-17: the Tpex reservoir self-renewal was
        # reformulated from a generative source (which self-ignited the reservoir
        # to the niche cap, decoupling exhaustion) to inflow-sourced + niche-capped
        # (see Teff_module.m). Classifier was trained with p_pex_renew as a feature;
        # fill at the legacy default (0.3) keeps the fixture usable until next regen.
        # Structurally inert — the parameter no longer exists in the model.
        "p_pex_renew": 0.3,
        # alpha_Th_cap + CD8_50_Tcap retired 2026-06-22 (route-2 Th cap fix):
        # the CD8-inflammation Hill on the Th carrying cap was dead (H_CD8~1 in
        # 94% of draws) and only inflated the data-anchored rho_Th_max cap, so
        # the Hill was retired and the cap is now rho_Th_max*V_T. Classifier was
        # trained with both as features; fill at legacy defaults (alpha_Th_cap=5,
        # CD8_50_Tcap=1e5) to keep the fixture usable until next regen.
        # Structurally inert — neither parameter exists in the model anymore.
        "alpha_Th_cap": 5.0,
        "CD8_50_Tcap": 1e5,
        # f_IL2_synaptic + IL2_50_Treg retired 2026-06-22 (IL2_niche QSS
        # reformulation): the bulk V_LN.IL2 pool was removed and IL-2 is now a
        # local QSS niche concentration. The bulk->niche enhancement factor and
        # the bulk-consumption Treg EC50 were orphaned (replaced by V_niche and
        # kappa_IL2_Treg). Classifier was trained with both as features; fill at
        # legacy defaults (f_IL2_synaptic=3000, IL2_50_Treg=0.01) to keep the
        # fixture usable until next regen. Structurally inert — neither parameter
        # exists in the model anymore. (The new niche params w_IL2_help,
        # kappa_IL2_Treg, V_niche are outside the classifier's feature_order and
        # are simply ignored until retraining.)
        "f_IL2_synaptic": 3000.0,
        "IL2_50_Treg": 0.01,
        # q_CD8_T_in pinned 2026-06-23 (transport-identifiability fix): the tumor
        # CD8 door coefficient is an anatomically-derived product
        # (k_CD8_mig*rho_adh*gamma_T) whose subcomponents are all fixed, yet the
        # composite was varied freely at sigma=2.0. That single degenerate
        # direction made cd8_density uninformative (prior predictive spanned
        # 0.6-298 cells/mm^2, so the obs at 62 was only ~0.7sigma above the prior
        # median -> flat likelihood -> posterior=prior, leaving CD8 cold no matter
        # the data; verified by a direct q_CD8_T_in leverage trace + the
        # iqr_ratio~1.06 / posterior=prior diagnostic). Pinned at its derived
        # value (5.8e-5) and removed from the priors CSV so infiltration
        # variability must come from the modeled door gates (H_vasc,
        # 1-H_CXCL12_Texcl) and the supply chain, not a free anatomic coefficient.
        # NOT retired from the model -- still lives in param_all.xml at 5.8e-5;
        # the classifier was trained with it as a feature, so fill at the pinned
        # value to keep the fixture usable until next regen.
        "q_CD8_T_in": 5.8e-5,
        # k_CD8_seed pinned ~0 2026-06-23 (seed-removal experiment): the cancer-gated
        # immunosurveillance floor (k_CD8_seed*V_T*gate) was the DOMINANT tumor CD8
        # influx (~2e5 cell/day vs door ~0.04) and treatment-blind, so it (a) decoupled
        # the tumor from the circulating pool -- cd8_density never constrained the
        # trafficking chain, leaving the pool unconstrained -- and (b) made the treated
        # CD8 fold ~1.3x vs observed 6.6x. Pinned to ~0 (1 cell/mL/day, negligible vs
        # the ~1.2e6/day turnover) and removed from the priors CSV so cd8_density MUST
        # be refilled by the (now revived) treatment-responsive CXCR3 recruitment drawing
        # on a pool that SBI is free to raise (k_T_activation_per_APC cv=3.0,
        # Q_nCD8_thym, k_CXCR3_rec all loose/free). Paired with the CXCL9_50_Trec
        # recenter (Loetscher transwell EC50 excluded -- model CXCL9 runs ~4000x below
        # biochemical scale, CXCL13 precedent).
        # RETIRED FROM THE MODEL 2026-07-13 (was: "NOT retired; lives in param_all.xml").
        # The pin above superseded it, and 7c0366d's supply-chain fix removed the collapse
        # branch it existed to patch, so the parameter and its (already commented-out)
        # reaction are gone from parameters_PDAC.m / Teff_module.m / the SBML / the C++.
        # This fill is retained ONLY to keep the restriction-classifier fixture's feature
        # vector intact -- same treatment as alpha_Th_cap / CD8_50_Tcap above, which are
        # likewise fully retired from the model. Drop on the next classifier regen.
        "k_CD8_seed": 1.0,
    })

    # --- HPC disk hygiene (qsp-hpc-tools #disk-hygiene) ---
    # discard_trajectories: each SLURM array task unlinks its raw trajectory
    # chunk parquet after a successful inline-derive. For an SBI run only the
    # test stats are consumed downstream, and the trajectories are ~the whole
    # pool size — keeping them just fills the data-apopel1 allocation quota.
    # CLI opt-out: --keep-trajectories.
    discard_trajectories: bool = True
    # prune_pools: before the run, delete simulation-pool dirs older than
    # pool_retention_days from the HPC allocation. The config hash churns
    # run-to-run so old pools are never reused — without this they pile up
    # until a run dies on `Disk quota exceeded`. CLI opt-out: --no-prune-pools.
    prune_pools: bool = True
    pool_retention_days: float = 2.0

    # --- execution ---
    max_tasks: int = 35
    # Default flipped to True on 2026-05-04 — section 7 (PPC + misspec
    # verdict) is the canonical debugging output; CLI opt-out is
    # --no-posterior-predictive.
    run_posterior_predictive: bool = True
    # When True, the PPC step also dumps per-sim burn-in trajectories
    # under ``SAVE_DIR/evolve_trajectories/<scenario>/`` and renders one
    # ``cal_target_trajectories_<scenario>.png`` per scenario showing
    # each observable's posterior path from healthy → diagnosis with
    # the observed value (95% CI) overlaid at t=0. Costs an extra full
    # PPC round of fresh sims (the suffix-pool cache is bypassed for
    # trajectory-enabled calls) — opt-in.
    save_evolve_trajectories: bool = False
    # Sampling interval (model-time days) for the burn-in trajectory
    # dump. ``None`` lets the C++ side use the evolve spec's step_days
    # (1 day for PDAC, ~7300 rows per sim — chunky). 14 is a reasonable
    # biweekly default.
    evolve_trajectory_dt_days: float | None = 14.0
    # PPC simulator backend. 'hpc' (default) runs the posterior-predictive
    # sims as ONE fused HPC array via
    # ``MultiScenarioRunner.simulate_with_parameters_all(backend='hpc')`` —
    # one evolve_to_diagnosis per theta shared across scenarios, matching the
    # training fan-out. 'local' keeps the per-scenario local loop (the only
    # mode that supports save_evolve_trajectories, since burn-in dumps need
    # the full per-sim evolve the fused array doesn't expose).
    ppc_backend: str = 'hpc'
    misspec_detection_mode: bool = False
    llm_elicited_targets_csv: str = 'notes/inference/llm_elicitation/llm_elicited_consensus.csv'

    # --- cohort random-effect (workflows/cohort_random_effect.py) ---
    # Per-cohort additive Gaussian shift in copula-Gaussian space, applied
    # at training-data assembly time. Each calibration target carries a
    # primary_data_source.source_tag which becomes its cohort_id; observables
    # in the same cohort share δ_c per training row, with δ_c ~ N(0, τ).
    # Absorbs inter-cohort heterogeneity (e.g., Liudahl vs Golesworthy
    # systematic offsets in PDAC TIL/Treg measurements) as a nuisance, so
    # the QSP θ posterior doesn't have to compromise across cohorts.
    # Default 0.5 (per project_cohort_random_effect.md): the standard
    # inference setting. Use --tau-cohort 0.0 for diagnostic mode (surface
    # cohort spread as misspec) and ≥0.7 to crank latitude further.
    # Empirical 2026-05-05: at τ=0.5 the misfit driver list strips out
    # cohort-spread red herrings (apc_maturation_ratio, stromal_fraction,
    # cdc2_density_baseline) and surfaces the genuine structural tensions
    # (cd8_density_baseline + golesworthy, mycaf/apcaf/icaf composition).
    tau_cohort: float = 0.5

    # --- hierarchical (population μ + ω) inference ---
    # When True, sbi_runner dispatches to workflows.hierarchical_runner instead
    # of the flat p(θ|x) pipeline. Rather than infer one θ from per-patient
    # observables, it infers population hyperparameters φ = (μ, ω) per QSP
    # parameter from COHORT SUMMARIES [median, IQR] of the observables, and
    # generates virtual patients θ ~ LogNormal(μ, ω) with calibrated diversity.
    #
    #   hyperprior:  μ_j ~ Normal(prior_log_median_j, τ_μ)         (log-space center)
    #                ω_j ~ LogNormal(log(prior_log_sigma_j), τ_ω)  (population spread)
    #   patient:     θ_j = exp(Normal(μ_j, ω_j))
    #   summary x:   [median(observables), IQR(observables)] per scenario, concat
    #   NPE learns:  p(μ, log ω | x_summary)
    #
    # The observed IQR half of x is read from each target's population `samples`
    # array (maple population_spread=across_patient) via build_bootstrap_samples
    # — the honest across-patient spread — falling back to a CI95-derived IQR only
    # for targets that declare no samples. Cohort simulation uses the SAME fused
    # simulator as the flat path (MultiScenarioRunner.simulate_with_parameters_all):
    # each cohort patient θ is one row, evolved once and run under every scenario.
    hierarchical: bool = False
    n_cohort: int = 10                 # patients per cohort
    n_training_cohorts: int = 2500     # number of (φ, x_summary) training pairs
    tau_mu: float = 0.5                # hyperprior slack on μ (log-space)
    tau_omega: float = 0.5             # hyperprior slack on ω (log-scale of sigma)
    hierarchical_min_patients: int = 3  # min finite patients/cohort for a valid summary

    # --- reparameterized hierarchical spread (eigenbasis) ---
    # When True (and hierarchical), the population SPREAD is inferred in the
    # eigenbasis of the simulator's cohort-ω Fisher information rather than
    # per-parameter. Per-parameter ω is structurally non-identifiable from
    # cohort [median, IQR] (only ~3/262 recover); the identifiable spread lives
    # in ~15 combination directions. We keep μ per-parameter but model
    #   log θ ~ Normal(m, V diag(σ_u²) Vᵀ)
    # inferring σ_u only along the top-K eigen-directions (n_eigen_directions)
    # and marginalizing the sloppy complement over its prior spread (redrawn
    # per-cohort, not inferred), so virtual patients stay full-rank and
    # correlated and the top-K posterior integrates out sloppy uncertainty.
    # The data Fisher G + operating point are precomputed offline into
    # eigenbasis.npz by scripts/compute_eigenbasis.py; the runner eigendecomposes G
    # in its live population-prior metric at load time (so π sets the geometry).
    # See notes/calibration/reparameterized_hierarchical_spec.md.
    reparameterize: bool = False
    eigenbasis_path: Optional[str] = None   # path to eigenbasis.npz (data Fisher G + provenance)
    n_eigen_directions: int = 15            # top-K inferred spread directions

    # --- emulator + per-target-n cohort summaries ---
    # When True (and hierarchical), cohort observables come from a θ→observable
    # surrogate (emulators.joblib) instead of the C++ simulator, and each target's
    # [median, IQR] is computed from a subsample of its REAL published sample size
    # (n = 6…962) rather than a single global n_cohort. This is the honest
    # per-target-n treatment: high-n targets constrain ω tightly, low-n loosely.
    # Only affordable because the surrogate is cheap — a per-cohort pool of
    # max(sample_size) patients is emulated, then subsampled per target. The
    # surrogate's approximation error is quantified per observable (resid/within →
    # IQR-inflation "MC error" budget) and carried into the run log + saved CSV.
    # Build the artifact with scripts/compute_emulator.py.
    emulate: bool = False
    emulator_path: Optional[str] = None     # path to emulators.joblib
    per_target_n_cap: int = 1000            # cap on the per-cohort patient pool
    per_target_n_default: int = 100         # fallback n for center_only targets

    # --- population VPC backend (hierarchical spread-axis conflict check) ---
    # Which forward model pushes the posterior virtual population to a per-patient
    # observable cloud for the population VPC (center + spread conflict at the
    # (median, IQR) level; hierarchical_runner §10). The IQR arm is the SPREAD
    # axis — over/under-dispersion of ω — that the flat prediction discrepancy
    # cannot see. Decoupled from ppc_backend so you can train on the emulator and
    # confirm the VPC on real HPC sims.
    #   None      auto: 'emulator' when --emulate (free, DESCRIPTIVE until the
    #             emulator error budget inflates the null), else 'off' (no extra
    #             sims by default).
    #   'emulator' θ→obs surrogate cloud (needs an emulator bundle).
    #   'local'   real C++ forward model, per-sim.
    #   'hpc'     real C++ forward model, VPop submitted as a fused HPC array.
    #   'off'     skip the population VPC.
    vpc_backend: Optional[str] = None

    # --- observed-distribution anchor grid ---
    # Probability levels the hierarchical summary conditions on per observable
    # (the cohort quantiles, the observed conditioning vector, and the VPC). The
    # default {0.25, 0.5, 0.75} is median + IQR expressed as quantile VALUES; a
    # richer grid (e.g. (0.1, 0.25, 0.5, 0.75, 0.9)) carries more of the reported
    # shape when the source distribution supports it. Each target's grid is
    # further clipped to what its biological n can resolve. None = default.
    summary_anchor_quantiles: Optional[tuple] = None

    # --- target-ablation diagnostic ---
    # Drop matching observables from the training tensor after step 2 loads
    # them from the cached simulation pool. Each entry is a regex matched
    # against the (scenario-prefixed) observable name; matching columns are
    # removed from x_train, x_test, x_train_raw, obs_*, target_df, and each
    # scenario_meta entry before NPE training. Lets us test "if this target
    # were absent, would the posterior shift?" without re-simulating the
    # training pool. PPC still runs locally on the new posterior θ, so the
    # downstream predictive_summary / misspec_verdicts reflect the ablation.
    # Empty default = no-op. List of regexes; an observable is dropped if
    # *any* regex matches.
    drop_observables: list = field(default_factory=list)

    # --- sequential (TSNPE) refinement ---
    # When > 0, run that many truncated-sequential-NPE rounds AFTER the initial
    # prior-pool round. Each round: threshold the current posterior at x_obs to a
    # high-posterior-density region (sbi get_density_thresholder at
    # tsnpe_quantile), sample sequential_sims_per_round proposals from the prior
    # restricted to that region, simulate them via the fused HPC array
    # (MultiScenarioRunner.simulate_with_parameters_all), process them with the
    # FIXED round-0 copula quantiles, append, and retrain the NPE with the
    # standard (first-round) loss — the TSNPE recipe (Deistler et al. 2022), which
    # avoids SNPE-C leakage. Focuses simulation budget where the data actually is,
    # so out-of-support observables (e.g. cdc1_density) stop being conditioned in
    # the flow's extrapolation regime. Cross-scenario observables are excluded
    # from the sequential x (their per-arm cross-inputs aren't recoverable from the
    # fused PPC sim path); '^_cross_scenario/' is auto-added to drop_observables so
    # round 0 trains on the same column set and dims stay consistent across rounds.
    sequential_rounds: int = 0
    sequential_sims_per_round: int = 0
    tsnpe_quantile: float = 1e-4  # HPR threshold for get_density_thresholder

    # --- diagnostics ---
    n_plot_params: int = 20
    n_posterior_sims: int = 500

    # --- output ---
    save_dir: Optional[Path] = None  # auto-derived from scenarios + tier if None

    # --- HPC branch overrides (laptop-side, applied after HPCJobManager
    # loads credentials.yaml; None = use whatever credentials set) ---
    # cpp_branch pins the SPQSP_PDAC branch qsp_sim is built from on HPC
    # (cred default: cpp-sweep-binary-io). tools_branch pins the
    # qsp-hpc-tools pip install ref (cred default whatever the
    # @<ref> suffix on package.qsp_hpc_tools_source is). codegen_branch
    # pins the qsp-codegen pip install ref (cred default whatever the
    # @<ref> suffix on cpp.codegen_source is) — the runner pip-upgrades
    # qsp-codegen into the HPC venv on every cpp build via
    # ensure_cpp_binary, so this lets you point at an unmerged
    # qsp-codegen feature branch without rebuilding credentials.yaml.
    # Useful when the feature branches aren't yet merged to credentials
    # defaults.
    cpp_branch: Optional[str] = None
    tools_branch: Optional[str] = None
    codegen_branch: Optional[str] = None
    # Sims per SLURM array task. None = credentials default (currently
    # 20). For N=10k runs, 100 is about right: 100 array tasks × ~100s
    # compute/task works well within Rockfish shared's ~48-concurrent
    # cap while keeping per-task overhead (venv activate, upload, etc)
    # amortized. Too small (<20) spends more time on overhead than work;
    # too large (>500) underfills the partition.
    cpp_jobs_per_chunk: Optional[int] = None
