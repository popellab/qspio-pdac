"""Hierarchical (population μ + ω) inference dispatched from ``sbi_runner``.

The flat runner infers one θ from per-patient observables. This infers
population hyperparameters φ = (μ, ω) per QSP parameter from COHORT SUMMARIES
[median, IQR] of the observables, then generates virtual patients
θ ~ LogNormal(μ, ω) with calibrated diversity.

It reuses the flat runner's already-built machinery — the composite prior, the
per-scenario ``CppSimulator`` pool, and the ``MultiScenarioRunner`` fused
simulator — and diverges only in how θ is drawn (cohorts from a hyperprior)
and how the NPE is conditioned (cohort summaries, not a single x).

Two things distinguish this from the standalone ``hierarchical_sbi_workflow.py``:

1. **Fused cohort simulation.** Cohort patients are simulated through
   ``MultiScenarioRunner.simulate_with_parameters_all`` — a user-supplied θ
   matrix, one ``evolve_to_diagnosis`` per patient shared across every
   scenario — so the same fused path the flat runner uses carries the
   hierarchical cohorts. Multi-scenario summaries are concatenated the way the
   flat path concatenates observables.

2. **Honest observed IQR.** The observed spread half of the conditioning vector
   is read from each target's across-patient ``samples`` array
   (``population_spread: across_patient``) via ``build_bootstrap_samples`` —
   the real inter-patient variability — instead of the standalone's
   CI95-derived IQR, which is center (measurement) uncertainty and shrinks with
   √n. Targets that declare no samples (``center_only``) fall back to the
   CI95-derived IQR.

Entry point: :func:`run_hierarchical_inference`, called by
``sbi_runner.run_inference`` when ``cfg.hierarchical`` is set, right after the
``sims`` dict + ``MultiScenarioRunner`` are constructed.
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Mapping

import numpy as np
import pandas as pd
import torch

from sbi.inference import NPE
from sbi.neural_nets import posterior_nn
from sbi.utils import MultipleIndependent

from qsp_inference.inference import (
    sbi_recovery,
    sbi_z_score_contraction,
    save_diagnostics,
)
from qsp_inference.inference.gaussian_copula_transform import (
    compute_quantiles_from_array,
    transform_to_normal_from_array,
)

from workflows.observation_bootstrap import build_bootstrap_samples

# Quartile z-multiplier: Φ⁻¹(0.75). Q1/Q3 = median · exp(∓ _Z_Q · σ_log).
_Z_Q = 0.67448975329236258
_Z_95 = 1.959963984540054


def _hyperprior_center_from_prior(prior_log_full, n_draws: int = 20_000, *, seed: int):
    """Per-parameter log-space marginal (mean, std) of the composite prior.

    The composite prior is a log-space Gaussian copula (submodel posteriors +
    independent CSV lognormals). We take its per-parameter marginal mean and std
    as the hyperprior center — μ_j centered on the marginal mean, ω_j centered
    on the marginal std — so the hierarchical center inherits the same
    submodel-shadowed marginals the flat runner uses, rather than the raw CSV
    lognormal params. Sampling (rather than reaching into copula internals)
    keeps this robust to the prior's internal representation.
    """
    torch.manual_seed(seed)
    with torch.no_grad():
        log_draws = prior_log_full.sample((n_draws,)).cpu().numpy()
    center = log_draws.mean(axis=0)          # μ center, log-space
    spread = log_draws.std(axis=0)           # ω center (population spread)
    spread = np.clip(spread, 1e-3, None)     # guard degenerate (pinned) params
    return center.astype(np.float64), spread.astype(np.float64)


def _build_hyperprior(csv_mu, csv_sigma, tau_mu, tau_omega):
    """φ = (μ, log ω) hyperprior as an sbi MultipleIndependent.

    μ_j ~ Normal(csv_mu_j, τ_μ); ω_j ~ LogNormal(log csv_sigma_j, τ_ω). Returns
    the sampling hyperprior (μ then ω, ω in original space) plus a wider NPE
    prior in φ-space (μ, log ω both Normal) for the flow's support.
    """
    num_params = len(csv_mu)
    mu_dists = [
        torch.distributions.Normal(torch.tensor([float(csv_mu[j])]), torch.tensor([tau_mu]))
        for j in range(num_params)
    ]
    omega_dists = [
        torch.distributions.LogNormal(
            torch.tensor([float(np.log(csv_sigma[j]))]), torch.tensor([tau_omega])
        )
        for j in range(num_params)
    ]
    hyperprior = MultipleIndependent(mu_dists + omega_dists)

    # NPE prior lives in φ = (μ, log ω) space, both Normal, widened ×3 for
    # flow flexibility beyond the hyperprior's support.
    phi_mu_prior = [
        torch.distributions.Normal(torch.tensor([float(csv_mu[j])]), torch.tensor([tau_mu * 3]))
        for j in range(num_params)
    ]
    phi_log_omega_prior = [
        torch.distributions.Normal(
            torch.tensor([float(np.log(csv_sigma[j]))]), torch.tensor([tau_omega * 3])
        )
        for j in range(num_params)
    ]
    npe_prior = MultipleIndependent(phi_mu_prior + phi_log_omega_prior)
    return hyperprior, npe_prior, phi_mu_prior


def _draw_cohort_theta(mu_all, omega_all, n_cohort, rng):
    """θ = exp(Normal(μ, ω)) for every patient in every cohort.

    ``mu_all``/``omega_all`` are (n_cohorts, n_params). Returns
    ``theta_flat`` (n_cohorts·n_cohort, n_params) in original (exp) space,
    cohort-major so a later ``reshape(n_cohorts, n_cohort, -1)`` recovers the
    cohort structure.
    """
    n_cohorts, n_params = mu_all.shape
    mu_exp = np.repeat(mu_all[:, None, :], n_cohort, axis=1)       # (C, K, P)
    omega_exp = np.repeat(omega_all[:, None, :], n_cohort, axis=1)
    log_theta = rng.normal(mu_exp, omega_exp)                      # (C, K, P)
    theta_flat = np.exp(log_theta).reshape(-1, n_params)
    return theta_flat


def _restriction_resample(theta_flat, mu_all, omega_all, n_cohort, accept, rng, *,
                          max_rounds=6):
    """Rejection-resample classifier-rejected patients from their own cohort.

    The hyperprior reaches stiff parameter tails that the flat prior's
    restriction classifier would reject; the explicit-θ fused sim path doesn't
    apply that classifier, so ~2/3 of hyperprior patients are non-viable. Here
    each rejected patient is redrawn from its cohort's LogNormal(μ, ω) and
    re-scored, for a bounded number of rounds — so each cohort ends up with
    ``n_cohort`` patients from the classifier-truncated (viable) region. This
    truncates the virtual-patient distribution to viable θ (a deliberate
    population-model choice) and slashes the wasted-sim / NaN rate.

    Residual rejects after ``max_rounds`` are left in place (they simulate and
    fail → NaN → dropped by the cohort validity filter), so termination is
    guaranteed. Returns (theta_flat, n_accepted).
    """
    n_cohorts = mu_all.shape[0]
    cohort_of_row = np.repeat(np.arange(n_cohorts), n_cohort)
    keep = np.asarray(accept(theta_flat), dtype=bool)
    for _ in range(max_rounds):
        bad = ~keep
        if not bad.any():
            break
        c = cohort_of_row[bad]
        theta_flat[bad] = np.exp(rng.normal(mu_all[c], omega_all[c]))
        keep[bad] = np.asarray(accept(theta_flat[bad]), dtype=bool)
    return theta_flat, int(keep.sum())


def _build_accept_fn(cfg, param_names):
    """Return an ``accept(theta)->bool mask`` from the restriction classifier,
    or None when no classifier is configured.
    """
    clf_dir = getattr(cfg, "restriction_classifier_dir", None)
    if clf_dir is None:
        return None
    from qsp_inference.inference.restriction import RestrictionClassifier

    clf = RestrictionClassifier.load(clf_dir)
    tau = float(cfg.restriction_threshold)
    fills = cfg.classifier_feature_fills or None
    names = list(param_names)
    if names == list(clf.feature_order):
        return lambda th: clf.accept(th, threshold=tau)
    return lambda th: clf.accept_named(th, names, fills=fills, threshold=tau)


def _observed_iqr(obs_names, cal_dirs, medians, ci95_lo, ci95_hi):
    """Per-observable observed IQR, from the population ``samples`` when present.

    Preference order per observable:
      1. across-patient ``samples`` array (population_spread=across_patient) →
         empirical Q3−Q1. This is the honest inter-patient spread.
      2. CI95-derived IQR under a lognormal (or Gaussian fallback) assumption —
         only for targets that declare no samples (center_only / analytic).

    Returns (iqr_array, n_from_samples).
    """
    samples = build_bootstrap_samples(obs_names, cal_dirs, verbose=False)
    iqr = np.zeros(len(obs_names), dtype=np.float64)
    n_from_samples = 0
    for i in range(len(obs_names)):
        s = samples[i]
        if s is not None:
            arr = np.asarray(s, dtype=np.float64)
            arr = arr[np.isfinite(arr)]
            if arr.size >= 4:
                iqr[i] = np.percentile(arr, 75) - np.percentile(arr, 25)
                n_from_samples += 1
                continue
        # CI95 fallback.
        med, lo, hi = medians[i], ci95_lo[i], ci95_hi[i]
        if med > 0 and lo > 0 and hi > 0:
            sigma_log = (np.log(hi) - np.log(lo)) / (2 * _Z_95)
            mu_log = np.log(med)
            iqr[i] = np.exp(mu_log + _Z_Q * sigma_log) - np.exp(mu_log - _Z_Q * sigma_log)
        else:
            sigma = (hi - lo) / (2 * _Z_95)
            iqr[i] = 2 * _Z_Q * sigma
    return iqr, n_from_samples


def _cohort_summaries(x_flat, n_cohorts, n_cohort, n_obs, min_patients):
    """[median, IQR] per cohort from a flat (cohorts·patients, obs) matrix.

    NaN-robust: nanmedian / nanpercentile over each cohort's patients. Returns
    (summary (n_cohorts, 2·n_obs), valid_mask (n_cohorts,)).
    """
    x = x_flat.reshape(n_cohorts, n_cohort, n_obs).astype(np.float64)
    x[np.isinf(x)] = np.nan
    finite_per_patient = np.isfinite(x).all(axis=2)          # (C, K)
    valid = finite_per_patient.sum(axis=1) >= min_patients   # (C,)
    with np.errstate(all="ignore"):
        med = np.nanmedian(x, axis=1)                        # (C, obs)
        q75 = np.nanpercentile(x, 75, axis=1)
        q25 = np.nanpercentile(x, 25, axis=1)
    summary = np.hstack([med, q75 - q25])                    # (C, 2·obs)
    return summary, valid


def run_hierarchical_inference(
    cfg,
    *,
    sims: Mapping,
    msr,
    job_manager,
    prior_log_full,
    prior_param_names,
    scenario_names,
    save_dir: Path,
    aux_prior=None,
    aux_units_by_name=None,
) -> dict:
    """Population (μ, ω) NPE + virtual-patient generation over fused cohorts.

    Called by ``sbi_runner.run_inference`` when ``cfg.hierarchical``. Uses the
    already-built ``sims`` / ``msr`` (fused simulator) and composite prior.
    Returns a metrics dict analogous to the flat path's.
    """
    SCENARIOS = cfg.scenarios
    N_COHORT = int(cfg.n_cohort)
    N_TRAINING_COHORTS = int(cfg.n_training_cohorts)
    MIN_PATIENTS = int(cfg.hierarchical_min_patients)
    SEED = int(cfg.seed)
    CACHE_SAMPLING_SEED = int(cfg.cache_sampling_seed)
    SPLIT_SEED = int(cfg.split_seed)
    NPE_SEED = int(cfg.npe_seed)
    N_POSTERIOR_SIMS = int(cfg.n_posterior_sims)
    PPC_BACKEND = cfg.ppc_backend

    save_dir = Path(save_dir)
    save_dir.mkdir(parents=True, exist_ok=True)
    diagnostics_dir = save_dir / "diagnostics"

    param_names = list(prior_param_names)
    num_params = len(param_names)

    print("=" * 80)
    print("HIERARCHICAL SBI — population (μ, ω) from cohort summaries")
    print("=" * 80)
    print(f"  Scenarios: {scenario_names}")
    print(f"  Params: {num_params}  → φ-space: {2 * num_params}D (μ + log ω)")
    print(f"  Cohorts: {N_TRAINING_COHORTS} × {N_COHORT} patients "
          f"= {N_TRAINING_COHORTS * N_COHORT} sims/scenario")

    # ---- 1. hyperprior ------------------------------------------------------
    csv_mu, csv_sigma = _hyperprior_center_from_prior(prior_log_full, seed=SEED)
    hyperprior, npe_prior, phi_mu_prior = _build_hyperprior(
        csv_mu, csv_sigma, cfg.tau_mu, cfg.tau_omega
    )
    print(f"  Hyperprior center from composite prior marginals "
          f"(μ∈[{csv_mu.min():.2f},{csv_mu.max():.2f}], "
          f"σ∈[{csv_sigma.min():.3g},{csv_sigma.max():.3g}])")

    # ---- 2. draw cohorts + patient θ ---------------------------------------
    rng = np.random.default_rng(SEED)
    torch.manual_seed(SEED)
    with torch.no_grad():
        phi_all = hyperprior.sample((N_TRAINING_COHORTS,)).cpu().numpy()
    mu_all = phi_all[:, :num_params]
    omega_all = phi_all[:, num_params:]
    theta_flat = _draw_cohort_theta(mu_all, omega_all, N_COHORT, rng)
    n_total = theta_flat.shape[0]
    print(f"  Patient θ matrix: {theta_flat.shape} (cohort-major)")

    # Restriction-classifier filter: the explicit-θ fused sim path does not
    # apply the classifier the flat prior pool uses, so the hyperprior's stiff
    # tails would otherwise flood the integrator with non-viable patients.
    # Rejection-resample rejected patients from their own cohort so each cohort
    # is drawn from the viable (classifier-accepted) region.
    accept_fn = _build_accept_fn(cfg, param_names)
    n_accept_frac = None
    if accept_fn is not None:
        theta_flat, n_acc = _restriction_resample(
            theta_flat, mu_all, omega_all, N_COHORT, accept_fn, rng
        )
        n_accept_frac = n_acc / n_total
        print(f"  Restriction filter: {n_acc}/{n_total} patients viable "
              f"({n_accept_frac:.1%}) after resampling (τ={cfg.restriction_threshold})")

    # Auxiliary (measurement-bridge) draws, one per patient sim. These are
    # nuisances in the forward model (e.g. R_total_to_free_IL10 maps the free
    # V_T.IL10 pool to the assayed homogenate total) — an observable that reads
    # an aux param returns NaN if it isn't supplied. Drawn per-patient from the
    # aux prior and marginalized into the cohort spread (not inferred as a
    # hyperparameter). The flat path threads the same draws via
    # attach_auxiliary_samples / aux_by_sample_index.
    aux_by_sample_index = None
    if aux_prior is not None:
        aux_records = aux_prior.sample_as_records(n_total, seed=CACHE_SAMPLING_SEED)
        aux_by_sample_index = {i: rec for i, rec in enumerate(aux_records)}
        print(f"  Auxiliary draws: {len(aux_by_sample_index)} patients × "
              f"{len(aux_records[0]) if aux_records else 0} member(s)")

    # ---- 3. fused cohort simulation across every scenario ------------------
    # One evolve_to_diagnosis per patient, shared across scenarios.
    print(f"  Simulating cohorts (fused, backend={PPC_BACKEND})…")
    t0 = time.time()
    per_scen = msr.simulate_with_parameters_all(
        theta_flat, backend=PPC_BACKEND, pool_suffix="hierarchical_training",
        aux_by_sample_index=aux_by_sample_index, auxiliary_units=aux_units_by_name,
    )
    print(f"  Simulation complete in {time.time() - t0:.0f}s")

    # ---- 4. per-scenario cohort summaries + observed vector ----------------
    summary_parts = []          # training summaries per scenario
    obs_parts = []              # observed [median, IQR] per scenario
    valid_all = np.ones(N_TRAINING_COHORTS, dtype=bool)
    summary_names: list[str] = []
    scen_obs_counts: dict[str, int] = {}
    total_from_samples = 0
    total_obs = 0

    for scen_name in scenario_names:
        sim = sims[scen_name]
        theta_out, table = per_scen[scen_name]
        df = table.to_pandas() if hasattr(table, "to_pandas") else pd.DataFrame(table)
        # ts:<id> observable columns only. Cross-scenario per-arm inputs ride as
        # ts:<target>::<role> and are NOT standalone observables (the flat path
        # strips them too) — exclude anything with the '::' role separator.
        ts_cols = [c for c in df.columns if c.startswith("ts:") and "::" not in c]
        obs_names = [c[len("ts:"):] for c in ts_cols]
        x_flat = df[ts_cols].to_numpy(dtype=np.float64)
        n_obs = len(obs_names)

        summary, valid = _cohort_summaries(
            x_flat, N_TRAINING_COHORTS, N_COHORT, n_obs, MIN_PATIENTS
        )
        summary_parts.append(summary)
        valid_all &= valid

        # Observed conditioning vector for this scenario.
        target_df = pd.read_csv(sim.test_stats_csv)
        target_df = target_df.set_index("test_statistic_id").reindex(obs_names).reset_index()
        medians = target_df["median"].to_numpy(dtype=np.float64)
        ci_lo = target_df["ci95_lower"].to_numpy(dtype=np.float64)
        ci_hi = target_df["ci95_upper"].to_numpy(dtype=np.float64)
        cal_dirs = SCENARIOS.get(scen_name, {}).get("calibration_targets", [])
        iqr, n_samp = _observed_iqr(obs_names, cal_dirs, medians, ci_lo, ci_hi)
        obs_parts.append(np.hstack([medians, iqr]))

        summary_names += [f"{scen_name}/med_{n}" for n in obs_names]
        summary_names += [f"{scen_name}/iqr_{n}" for n in obs_names]
        scen_obs_counts[scen_name] = n_obs
        total_from_samples += n_samp
        total_obs += n_obs
        print(f"    {scen_name}: {n_obs} obs, observed IQR from samples "
              f"{n_samp}/{n_obs} (rest CI95 fallback)")

    x_summary = np.hstack(summary_parts)          # (C, Σ 2·obs)
    obs_vector = np.hstack(obs_parts)             # (Σ 2·obs,)
    phi_np = np.hstack([mu_all, np.log(omega_all)])  # (C, 2·P) — log ω for NPE
    print(f"  Summary dim: {x_summary.shape[1]}  "
          f"(observed IQR from population samples: {total_from_samples}/{total_obs})")

    # Filter to cohorts with valid summaries.
    finite = np.isfinite(x_summary).all(axis=1) & np.isfinite(phi_np).all(axis=1)
    keep = valid_all & finite
    x_summary = x_summary[keep]
    phi_np = phi_np[keep]
    print(f"  Valid cohorts: {keep.sum()}/{N_TRAINING_COHORTS}")
    if keep.sum() < 50:
        raise RuntimeError(
            f"Only {keep.sum()} valid cohorts — too few to train. Check the "
            f"simulator output / min-patients threshold."
        )

    # ---- 5. copula transform + train NPE -----------------------------------
    n_total = x_summary.shape[0]
    n_test = max(1, int(n_total * 0.1))
    rng_split = np.random.default_rng(SPLIT_SEED)
    idx = rng_split.permutation(n_total)
    test_idx, train_idx = idx[:n_test], idx[n_test:]

    quantiles = compute_quantiles_from_array(x_summary[train_idx])
    x_train_t = transform_to_normal_from_array(x_summary[train_idx], quantiles)
    x_test_t = transform_to_normal_from_array(x_summary[test_idx], quantiles)
    phi_train_np, phi_test_np = phi_np[train_idx], phi_np[test_idx]

    tr_ok = np.isfinite(x_train_t).all(axis=1) & np.isfinite(phi_train_np).all(axis=1)
    te_ok = np.isfinite(x_test_t).all(axis=1) & np.isfinite(phi_test_np).all(axis=1)
    phi_train = torch.tensor(phi_train_np[tr_ok], dtype=torch.float32)
    phi_test = torch.tensor(phi_test_np[te_ok], dtype=torch.float32)
    x_train = torch.tensor(x_train_t[tr_ok], dtype=torch.float32)
    x_test = torch.tensor(x_test_t[te_ok], dtype=torch.float32)
    print(f"  Train: {phi_train.shape[0]}  Test: {phi_test.shape[0]}")

    torch.manual_seed(NPE_SEED)
    density_estimator = posterior_nn(
        model=cfg.npe_model if getattr(cfg, "npe_model", None) else "nsf",
        hidden_features=cfg.npe_hidden_features,
        num_transforms=cfg.npe_num_transforms,
        num_bins=cfg.npe_num_bins,
    )
    inference = NPE(prior=npe_prior, density_estimator=density_estimator)
    inference.append_simulations(phi_train, x_train)
    estimator = inference.train(
        training_batch_size=cfg.npe_training_batch_size,
        max_num_epochs=cfg.npe_max_epochs,
    )
    posterior = inference.build_posterior()
    n_epochs = int(len(inference.summary["training_loss"]))
    best_val_loss = float(np.min(inference.summary["validation_loss"]))
    n_nn_params = int(sum(p.numel() for p in estimator.parameters()))
    print(f"  Trained: {n_epochs} epochs, best val loss {best_val_loss:.3f}")

    # ---- 6. evaluate φ recovery (μ / ω separately) -------------------------
    with torch.no_grad():
        eval_samples = posterior.posterior_estimator.sample(
            torch.Size([200]), condition=x_test
        )
    _, _, r2_mu = sbi_recovery(
        eval_samples[:, :, :num_params], phi_test[:, :num_params], param_names, plot=False
    )
    _, _, r2_omega = sbi_recovery(
        eval_samples[:, :, num_params:], phi_test[:, num_params:], param_names, plot=False
    )
    r2_mu_arr = np.array([r2_mu[n] for n in param_names])
    r2_omega_arr = np.array([r2_omega[n] for n in param_names])
    print(f"  μ recovery median R² = {np.nanmedian(r2_mu_arr):.3f}   "
          f"ω recovery median R² = {np.nanmedian(r2_omega_arr):.3f}")

    npe_prior_var = torch.var(MultipleIndependent(phi_mu_prior).sample((2000,)), dim=0).numpy()
    _, _, z_scores_mu, contractions_mu = sbi_z_score_contraction(
        eval_samples[:, :, :num_params], phi_test[:, :num_params],
        MultipleIndependent(phi_mu_prior), param_names, prior_var=npe_prior_var,
    )
    median_contraction_mu = float(np.median(contractions_mu))

    # ---- 7. posterior at observed data -------------------------------------
    obs_t = transform_to_normal_from_array(obs_vector[None, :], quantiles)[0]
    obs_tensor = torch.tensor(obs_t, dtype=torch.float32).unsqueeze(0)
    with torch.no_grad():
        post_phi = posterior.posterior_estimator.sample(
            torch.Size([2000]), condition=obs_tensor
        ).squeeze(1).cpu().numpy()
    post_mu = post_phi[:, :num_params]
    post_omega = np.exp(post_phi[:, num_params:])

    # ---- 8. virtual patient generation -------------------------------------
    rng_vp = np.random.default_rng(SEED + 100)
    vp_idx = rng_vp.choice(post_mu.shape[0], size=N_POSTERIOR_SIMS,
                           replace=N_POSTERIOR_SIMS > post_mu.shape[0])
    vp_theta = np.exp(rng_vp.normal(post_mu[vp_idx], post_omega[vp_idx]))
    print(f"  Virtual patients: {vp_theta.shape}")

    # ---- 9. save -----------------------------------------------------------
    pd.DataFrame(post_mu, columns=[f"mu_{n}" for n in param_names]).join(
        pd.DataFrame(post_omega, columns=[f"omega_{n}" for n in param_names])
    ).to_csv(save_dir / "posterior_hyperparameters.csv", index=False)
    pd.DataFrame(vp_theta, columns=param_names).to_csv(
        save_dir / "virtual_patient_parameters.csv", index=False
    )
    pd.DataFrame({"summary_dim": summary_names, "obs_value": obs_vector}).to_csv(
        save_dir / "observed_conditioning_vector.csv", index=False
    )

    r2_combined = {}
    for n in param_names:
        r2_combined[f"mu_{n}"] = float(r2_mu[n])
        r2_combined[f"omega_{n}"] = float(r2_omega[n])
    save_diagnostics(
        diagnostics_dir,
        r2_values=r2_combined,
        z_scores=z_scores_mu,
        contractions=contractions_mu,
        param_names=[f"μ_{n}" for n in param_names],
        ppc_df=None,
        training_metadata={
            "mode": "hierarchical",
            "scenarios": list(scenario_names),
            "n_training_cohorts": N_TRAINING_COHORTS,
            "n_cohort": N_COHORT,
            "n_valid_cohorts": int(keep.sum()),
            "n_params": num_params,
            "n_summary_dim": int(x_summary.shape[1]),
            "n_obs_iqr_from_samples": int(total_from_samples),
            "n_obs_total": int(total_obs),
            "tau_mu": cfg.tau_mu,
            "tau_omega": cfg.tau_omega,
            "median_r2_mu": float(np.nanmedian(r2_mu_arr)),
            "median_r2_omega": float(np.nanmedian(r2_omega_arr)),
            "median_contraction_mu": median_contraction_mu,
        },
    )

    metrics = {
        "save_dir": str(save_dir),
        "mode": "hierarchical",
        "scenarios": list(scenario_names),
        "n_params": num_params,
        "n_hyperparams": 2 * num_params,
        "n_summary_dim": int(x_summary.shape[1]),
        "n_valid_cohorts": int(keep.sum()),
        "n_train": int(phi_train.shape[0]),
        "n_test": int(phi_test.shape[0]),
        "n_epochs": n_epochs,
        "best_val_loss": best_val_loss,
        "n_nn_params": n_nn_params,
        "median_r2_mu": float(np.nanmedian(r2_mu_arr)),
        "median_r2_omega": float(np.nanmedian(r2_omega_arr)),
        "median_contraction_mu": median_contraction_mu,
        "n_obs_iqr_from_samples": int(total_from_samples),
        "n_obs_total": int(total_obs),
        "restriction_viable_frac": n_accept_frac,
        "seed": SEED,
    }
    with open(save_dir / "run_metrics.json", "w") as f:
        json.dump(metrics, f, indent=2)
    print(f"  Saved → {save_dir}")
    print("=" * 80)
    print("HIERARCHICAL SBI COMPLETE")
    print("=" * 80)
    return metrics
