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
from collections import Counter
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
    sbi_calibration_ecdf,
    save_diagnostics,
    weighted_pit,
    weighted_sbc,
    expected_coverage,
    quantile_vpc,
    inflate_cloud,
)
from qsp_inference.inference.gaussian_copula_transform import (
    compute_quantiles_from_array,
    transform_to_normal_from_array,
)
from qsp_inference.legacy.eigenbasis import (
    prior_covariance,
    prior_metric_eigenbasis,
)

from workflows.summary_anchors import observed_anchors, cohort_quantiles
from workflows.omega_prior import (
    build_omega_center,
    load_population_n,
    write_provenance,
)

# Default observed-distribution anchor grid: the {0.25, 0.5, 0.75} quartiles,
# i.e. median + IQR expressed as quantile VALUES. Overridable per run
# (cfg.summary_anchor_quantiles) to condition on a richer grid (deciles) when the
# reported distribution supports it.
_DEFAULT_ANCHOR_Q = (0.25, 0.5, 0.75)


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


def _population_sigma_map(
    pop_prior_log, pop_param_names, *, n_draws: int = 20_000, seed: int,
) -> dict[str, float]:
    """Population-scale log-sd per parameter, from submodel_priors' `population` block.

    This is the level-4 (data) input to :func:`omega_prior.build_omega_center`. It is
    NOT applied as a hard override — the caller shrinks it toward the class prior by
    its biological n, so a 6-donor panel pulls ω rather than pinning it.
    """
    if pop_prior_log is None or not pop_param_names:
        return {}
    torch.manual_seed(seed)
    with torch.no_grad():
        pop_draws = pop_prior_log.sample((n_draws,)).cpu().numpy()
    pop_sigma = np.clip(pop_draws.std(axis=0), 1e-3, None)
    return {name: float(pop_sigma[k]) for k, name in enumerate(pop_param_names)}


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
    return hyperprior, npe_prior, phi_mu_prior, phi_log_omega_prior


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


def _anchors_to_summary(scen_name, obs_names, anchors):
    """Observed conditioning values + summary-dim names from per-observable
    anchors, in observable-then-anchor order (matching
    :func:`qsp_inference.targets.cohort_quantiles`).

    Returns ``(obs_values, names, p_levels)``: ``obs_values`` the concatenated
    observed ``Q(p)``; ``names`` the ``{scen}/q{pp}_{obs}`` summary-dim labels;
    ``p_levels`` the per-observable anchor grids (fed to the cohort reducers).
    """
    obs_values, names, p_levels = [], [], []
    for on, a in zip(obs_names, anchors):
        obs_values.append(np.asarray(a.values, dtype=np.float64))
        p_levels.append(a.p_levels)
        names += [f"{scen_name}/q{int(round(p * 100)):02d}_{on}" for p in a.p_levels]
    return np.concatenate(obs_values), names, p_levels


def _per_target_n_summary(cube, sample_size, min_patients, rng, anchor_p_levels):
    """Per-cohort ``Q(p)`` at each observable's anchor levels, with a PER-TARGET
    subsample size. The per-target-n generalization of
    :func:`qsp_inference.targets.cohort_quantiles` from ``[median, IQR]`` to the
    quantile-anchor summary.

    ``cube`` is (n_cohorts, n_pool, n_obs). For each observable j, draw an
    INDEPENDENT random subsample of ``sample_size[j]`` patients per cohort from
    the shared cohort pool (capped at n_pool, floored at 4 so tail quantiles are
    defined), then take that subsample's ``Q(p)`` at ``anchor_p_levels[j]``. This
    is the honest per-target-n treatment: a target published at n=10 gets a noisy
    summary, one at n=962 a tight one, exactly as the real observed summary was
    measured.

    Independent per-target subsamples (rather than nested prefixes) mirror the
    generative story that each published target came from a different patient
    cohort drawn from the same population. NaN-robust. Returns
    (summary (C, sum_j len(anchor_j)), valid (C,)) in observable-then-anchor
    order (matching ``cohort_quantiles``).
    """
    C, npool, nobs = cube.shape
    cube = cube.astype(np.float64)
    cube[np.isinf(cube)] = np.nan
    finite_per_patient = np.isfinite(cube).all(axis=2)          # (C, n_pool)
    valid = finite_per_patient.sum(axis=1) >= min_patients      # (C,)
    cols = []
    for j in range(nobs):
        nj = int(min(max(int(sample_size[j]), 4), npool))
        if nj >= npool:
            sub = cube[:, :, j]
        else:
            # independent random nj-subsample per cohort (argpartition = O(n_pool))
            order = np.argpartition(rng.random((C, npool)), nj - 1, axis=1)[:, :nj]
            sub = np.take_along_axis(cube[:, :, j], order, axis=1)   # (C, nj)
        ps = np.asarray(anchor_p_levels[j], dtype=np.float64)
        with np.errstate(all="ignore"):
            q = np.nanpercentile(sub, ps * 100.0, axis=1)           # (len(ps), C)
        cols.append(np.atleast_2d(q).T)                            # (C, len(ps))
    return np.hstack(cols), valid


# ---------------------------------------------------------------------------
# Reparameterized-spread helpers (cfg.reparameterize). Rotate the population
# spread into the simulator's cohort-ω eigenbasis so it is inferred along the
# ~15 identifiable combination directions instead of per-parameter. See
# notes/calibration/reparameterized_hierarchical_spec.md.
# ---------------------------------------------------------------------------

def _load_eigenbasis_gram(path, param_names):
    """Load ``eigenbasis.npz`` and reindex the data Fisher ``G`` to ``param_names``.

    The artifact stores the observation-precision-weighted sensitivity Fisher
    ``G = Σ_i J_iᵀ Σ_obs⁻¹ J_i`` (pool-based, prior-independent). The prior-metric
    eigenbasis itself is built at load time from the runner's *live* π, so the
    anchored prior — not the wide proposal pool — sets the population geometry
    (redesign 3c part B). Returns ``G`` permuted (rows *and* columns) to the
    runner's parameter order.
    """
    d = np.load(path, allow_pickle=True)
    art_names = list(d["param_names"])
    if set(art_names) != set(param_names) or len(art_names) != len(param_names):
        extra = sorted(set(art_names) - set(param_names))[:5]
        missing = sorted(set(param_names) - set(art_names))[:5]
        raise ValueError(
            f"eigenbasis {path} param set does not match the runner "
            f"({len(art_names)} vs {len(param_names)} params; "
            f"artifact-only e.g. {extra}, runner-only e.g. {missing}). "
            f"Recompute scripts/compute_eigenbasis.py against the current pool."
        )
    if "gram" not in d:
        raise ValueError(
            f"eigenbasis {path} predates the prior-metric build (no 'gram' key). "
            f"Recompute scripts/compute_eigenbasis.py."
        )
    pos = {n: i for i, n in enumerate(art_names)}
    row_idx = [pos[n] for n in param_names]          # permute to runner order
    return np.asarray(d["gram"], dtype=np.float64)[np.ix_(row_idx, row_idx)]


def _population_prior_cov(prior_log_full, omega_rescale, *, n_draws=20_000, seed):
    """Population-prior covariance Γ = Cov_π[log θ] at the ω spread scale.

    The metric for the eigenbasis. Correlations come from the runner's actual
    composite prior (submodel posteriors + copula + derived priors); marginals are
    rescaled from the flat-prior *center* width to the *population* ω via
    ``omega_rescale`` (= csv_sigma / center_sigma, the Option-A ω override), because
    the between-patient spread — not the epistemic width about a center — is what
    the population geometry must reflect. Whitening ``G`` by this Γ ranks directions
    by data information per unit of population variance.
    """
    torch.manual_seed(seed)
    with torch.no_grad():
        log_draws = prior_log_full.sample((n_draws,)).cpu().numpy()
    dev = log_draws - log_draws.mean(axis=0)
    dev = dev * np.asarray(omega_rescale, dtype=np.float64)[None, :]
    return prior_covariance(dev)


def _build_hyperprior_reparam(csv_mu, sigma_u_prior, K, tau_mu, tau_omega):
    """φ = (μ per-param, log σ_u per-direction) hyperprior + wider NPE prior.

    μ_j ~ Normal(csv_mu_j, τ_μ) for all P params; σ_u,k ~ LogNormal(log
    σ_u_prior,k, τ_ω) for the top-K directions. Mirrors ``_build_hyperprior``'s
    (sample, npe, mu-list, logomega-list) return contract, but the ω block is K
    directions rather than P parameters.
    """
    P = len(csv_mu)
    mu_dists = [
        torch.distributions.Normal(torch.tensor([float(csv_mu[j])]), torch.tensor([tau_mu]))
        for j in range(P)
    ]
    sigma_u_dists = [
        torch.distributions.LogNormal(
            torch.tensor([float(np.log(sigma_u_prior[k]))]), torch.tensor([tau_omega])
        )
        for k in range(K)
    ]
    hyperprior = MultipleIndependent(mu_dists + sigma_u_dists)
    phi_mu_prior = [
        torch.distributions.Normal(torch.tensor([float(csv_mu[j])]), torch.tensor([tau_mu * 3]))
        for j in range(P)
    ]
    phi_log_sigma_u_prior = [
        torch.distributions.Normal(
            torch.tensor([float(np.log(sigma_u_prior[k]))]), torch.tensor([tau_omega * 3])
        )
        for k in range(K)
    ]
    npe_prior = MultipleIndependent(phi_mu_prior + phi_log_sigma_u_prior)
    return hyperprior, npe_prior, phi_mu_prior, phi_log_sigma_u_prior


def _draw_logtheta_reparam(mu_all, sigma_u_all, V, n_cohort, rng):
    """θ = exp(m + V (σ_u ⊙ z)) for every patient in every cohort.

    ``mu_all`` (n_cohorts, P) is the per-cohort parameter center; ``sigma_u_all``
    (n_cohorts, P) is the per-cohort per-DIRECTION spread (inferred top-K +
    frozen rest). Returns theta_flat (n_cohorts·n_cohort, P), cohort-major.
    """
    n_cohorts, P = mu_all.shape
    z = rng.standard_normal((n_cohorts, n_cohort, P))
    u = sigma_u_all[:, None, :] * z                      # (C, K, P) scaled eigen-coords
    log_theta = mu_all[:, None, :] + u @ V.T             # rotate to parameter space
    return np.exp(log_theta).reshape(-1, P)


def _restriction_resample_reparam(theta_flat, mu_all, sigma_u_all, V, n_cohort,
                                  accept, rng, *, max_rounds=6):
    """Rejection-resample rejected patients in the eigenbasis parameterization.

    Reparam analog of ``_restriction_resample``: each rejected patient is
    redrawn from its cohort's (m, σ_u) via the V-rotation and re-scored.
    """
    n_cohorts, P = mu_all.shape
    cohort_of_row = np.repeat(np.arange(n_cohorts), n_cohort)
    keep = np.asarray(accept(theta_flat), dtype=bool)
    for _ in range(max_rounds):
        bad = ~keep
        if not bad.any():
            break
        c = cohort_of_row[bad]
        z = rng.standard_normal((int(bad.sum()), P))
        theta_flat[bad] = np.exp(mu_all[c] + (sigma_u_all[c] * z) @ V.T)
        keep[bad] = np.asarray(accept(theta_flat[bad]), dtype=bool)
    return theta_flat, int(keep.sum())


def _emulate_training_summaries(
    cfg, emus, *, mu_all, sigma_u_all, omega_all, V, reparam, accept_fn,
    n_draw, scenario_names, SCENARIOS, param_names, min_patients, rng,
    anchor_quantiles=_DEFAULT_ANCHOR_Q,
):
    """Per-target-n cohort summaries via the θ→observable emulator (no C++ sim).

    Replaces the fused-simulator training block when ``cfg.emulate``. For each
    cohort we draw a large patient pool (``n_draw`` = max per-target n, capped),
    emulate every scenario's observables, and summarize each target at its OWN
    published sample size (:func:`_per_target_n_summary`). Cohorts are processed
    in batches to bound memory (n_draw can be ~1000). Auxiliary draws are NOT
    threaded — the emulator learned θ→obs marginalizing over the pool's aux, so
    aux-dependent observables carry that variance as surrogate error (reported in
    the budget), not as an explicit input.

    Returns (x_summary, obs_vector, summary_names, valid_all, scen_obs_counts,
    total_from_samples, total_obs).
    """
    from maple.core.calibration import load_calibration_targets

    n_cohorts = mu_all.shape[0]
    # ~750k patients/batch: peak ≈ batch·n_draw·P·8 bytes ×2 (θ + log θ) ≈ 3 GB.
    batch = max(1, min(n_cohorts, int(750_000 // max(n_draw, 1))))

    # Observed quantile anchors per scenario FIRST — they fix the per-observable
    # p-levels the cohort reducer must match (observed_distribution → samples →
    # ci95). See workflows/summary_anchors.py.
    obs_anchors, plevels_by_scen = {}, {}
    total_from_samples, total_obs = 0, 0
    for scen in scenario_names:
        emu = emus[scen]
        obs_names = list(emu.obs_names)
        cal_dirs = SCENARIOS[scen]["calibration_targets"]
        cal = (load_calibration_targets(list(cal_dirs))
               .set_index("test_statistic_id").reindex(obs_names).reset_index())
        medians = cal["median"].to_numpy(dtype=np.float64)
        ci_lo = cal["ci95_lower"].to_numpy(dtype=np.float64)
        ci_hi = cal["ci95_upper"].to_numpy(dtype=np.float64)
        # Observed at each target's REAL published n — the same per-target-n the
        # emulator summaries subsample at (_per_target_n_summary), so the
        # conditioning vector matches the training finite-sample law and the grid
        # is clipped to what each n resolves.
        anchors, n_samp = observed_anchors(
            obs_names, cal_dirs, medians, ci_lo, ci_hi,
            n=[int(v) for v in emu.sample_size], quantiles=anchor_quantiles,
            seed=int(cfg.seed),
        )
        obs_anchors[scen] = (obs_names, anchors)
        plevels_by_scen[scen] = [a.p_levels for a in anchors]
        total_from_samples += n_samp
        total_obs += len(obs_names)

    summ_by_scen = {s: [] for s in scenario_names}
    valid_all = np.ones(n_cohorts, dtype=bool)

    for c0 in range(0, n_cohorts, batch):
        c1 = min(c0 + batch, n_cohorts)
        nb = c1 - c0
        mu_b = mu_all[c0:c1]
        if reparam:
            sig_b = sigma_u_all[c0:c1]
            theta_b = _draw_logtheta_reparam(mu_b, sig_b, V, n_draw, rng)
            if accept_fn is not None:
                theta_b, _ = _restriction_resample_reparam(
                    theta_b, mu_b, sig_b, V, n_draw, accept_fn, rng)
        else:
            om_b = omega_all[c0:c1]
            theta_b = _draw_cohort_theta(mu_b, om_b, n_draw, rng)
            if accept_fn is not None:
                theta_b, _ = _restriction_resample(
                    theta_b, mu_b, om_b, n_draw, accept_fn, rng)
        log_theta = np.log(np.clip(theta_b, 1e-300, None))
        valid_b = np.ones(nb, dtype=bool)
        for scen in scenario_names:
            emu = emus[scen]
            raw = emu.predict(log_theta, param_names)             # (nb·n_draw, n_obs)
            cube = raw.reshape(nb, n_draw, len(emu.obs_names))
            summ, val = _per_target_n_summary(
                cube, emu.sample_size, min_patients, rng, plevels_by_scen[scen]
            )
            summ_by_scen[scen].append(summ)
            valid_b &= val
        valid_all[c0:c1] = valid_b

    # Assemble training summaries + observed vector in scenario order.
    summary_parts, obs_parts, summary_names = [], [], []
    scen_obs_counts = {}
    for scen in scenario_names:
        obs_names, anchors = obs_anchors[scen]
        summary_parts.append(np.vstack(summ_by_scen[scen]))
        obs_vals, names, _ = _anchors_to_summary(scen, obs_names, anchors)
        obs_parts.append(obs_vals)
        summary_names += names
        scen_obs_counts[scen] = len(obs_names)
        n_samp = sum(1 for a in anchors if a.source == "samples")
        print(f"    {scen}: {len(obs_names)} obs (emulated), observed anchors from "
              f"samples {n_samp}/{len(obs_names)} (rest ci95 fallback)")

    x_summary = np.hstack(summary_parts)
    obs_vector = np.hstack(obs_parts)
    return (x_summary, obs_vector, summary_names, valid_all,
            scen_obs_counts, total_from_samples, total_obs)


def _vpop_observable_cloud(
    vp_theta, *, backend, scenario_names, SCENARIOS, param_names,
    msr, emus, default_cohort_n, anchor_quantiles=_DEFAULT_ANCHOR_Q,
    seed=0, aux_by_sample_index=None, aux_units=None,
):
    """Push the posterior virtual population through the forward model to a
    per-individual observable cloud, with the observed quantile anchors and
    per-target n needed by :func:`qsp_inference.inference.quantile_vpc`.

    This is the hierarchical VPC's *spread* axis: resampling cohorts from this
    cloud and locating the observed tail anchors tells over- vs under-dispersion
    of ω, which the fixed-effects prediction discrepancy cannot see.

    backend:
      ``'emulator'`` — θ→obs GBM surrogate (free; needs ``emus``). The surrogate's
        per-observable approximation error (``resid_sd``, asinh space) is folded
        into the cloud via :func:`qsp_inference.inference.inflate_cloud`, so the
        VPC null carries it and a spread miss must exceed the surrogate error to be
        flagged (redesign step 3c). Without that inflation deterministic surrogate
        error would be scored as a spread miss and produce a false
        ``structural-spread`` label, so the un-inflated emulator verdict was
        descriptive only; with it, it is a real verdict.
      ``'local'`` / ``'hpc'`` — the real C++ forward model via
        ``msr.simulate_with_parameters_all`` (``'hpc'`` submits the VPop as a
        fused array). Surrogate-free, so no budget inflation is applied.

    Returns ``(cloud, anchors, obs_names, cohort_sizes)`` where ``anchors`` is
    per-observable ``[(p, observed_value), ...]``; columns are concatenated across
    scenarios in ``scenario_names`` order. The emulator null is error-budget-
    inflated (3c), so its verdict is real, not descriptive-only.
    """
    from maple.core.calibration import load_calibration_targets

    if backend == "emulator":
        log_vp = np.log(np.clip(vp_theta, 1e-300, None))
        # 4th slot: the surrogate error budget (resid_sd, asinh_scale) in asinh
        # space, aligned to obs_names — folded into the cloud below so the VPC null
        # is honest about approximation error. None for the real forward model,
        # which carries no surrogate error.
        per_scen_obs = {
            scen: (list(emus[scen].obs_names),
                   emus[scen].predict(log_vp, param_names),
                   np.asarray(emus[scen].sample_size, dtype=int),
                   (np.asarray(emus[scen].resid_sd, dtype=np.float64),
                    np.asarray(emus[scen].asinh_scale, dtype=np.float64)))
            for scen in scenario_names
        }
    else:
        per_scen = msr.simulate_with_parameters_all(
            vp_theta, backend=backend, pool_suffix="vpop_ppc",
            aux_by_sample_index=aux_by_sample_index, auxiliary_units=aux_units,
        )
        per_scen_obs = {}
        for scen in scenario_names:
            _, table = per_scen[scen]
            df = table.to_pandas() if hasattr(table, "to_pandas") else pd.DataFrame(table)
            ts_cols = [c for c in df.columns if c.startswith("ts:") and "::" not in c]
            onames = [c[len("ts:"):] for c in ts_cols]
            per_scen_obs[scen] = (onames, df[ts_cols].to_numpy(dtype=np.float64), None, None)

    cloud_parts, anchor_parts, name_parts, n_parts = [], [], [], []
    for scen in scenario_names:
        onames, X, emu_n, noise_budget = per_scen_obs[scen]
        if noise_budget is not None:
            # Fold the surrogate error budget into the emulator cloud: inject the
            # held-out residual SD in asinh space (where it was measured), widening
            # the null so the VPC is conservative wrt surrogate error.
            resid_sd, asinh_scale = noise_budget
            X = inflate_cloud(X, resid_sd, asinh_scale=asinh_scale, seed=seed + 700)
        cal_dirs = SCENARIOS.get(scen, {}).get("calibration_targets", [])
        cal = (load_calibration_targets(list(cal_dirs))
               .set_index("test_statistic_id").reindex(onames).reset_index())
        medians = cal["median"].to_numpy(dtype=np.float64)
        ci_lo = cal["ci95_lower"].to_numpy(dtype=np.float64)
        ci_hi = cal["ci95_upper"].to_numpy(dtype=np.float64)
        # Per-target n first (the VPC null's cohort size), then observe at that n
        # so the observed anchors and the null share a finite-sample law.
        if emu_n is not None:                       # emulator carries per-target n
            ncoh = np.asarray(emu_n, dtype=np.float64)
        elif "sample_size" in cal:                  # real sim: per-target published n
            raw = cal["sample_size"].to_numpy(dtype=np.float64)
            ncoh = np.where(np.isfinite(raw) & (raw >= 2), raw, default_cohort_n)
        else:
            ncoh = np.full(len(onames), default_cohort_n, dtype=np.float64)
        ncoh = np.clip(np.asarray(ncoh, dtype=int), 2, None)
        anchors, _ = observed_anchors(
            onames, cal_dirs, medians, ci_lo, ci_hi,
            n=[int(v) for v in ncoh], quantiles=anchor_quantiles, seed=seed,
        )
        cloud_parts.append(X)
        anchor_parts += [a.as_pairs() for a in anchors]
        name_parts += [f"{scen}/{n}" for n in onames]
        n_parts.append(ncoh)

    # descriptive=False: the emulator null is now error-budget-inflated (3c), so
    # its verdict is real, not descriptive-only; the real-sim path never was.
    return (np.hstack(cloud_parts), anchor_parts,
            name_parts, np.hstack(n_parts), False)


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
    population_prior_log=None,
    population_param_names=None,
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
    # Observed-distribution anchor grid the cohort summary / conditioning vector /
    # VPC all condition on. Default {0.25, 0.5, 0.75} = median + IQR as quantile
    # values; a richer grid (deciles) carries more of the reported shape.
    ANCHOR_Q = tuple(getattr(cfg, "summary_anchor_quantiles", None) or _DEFAULT_ANCHOR_Q)

    save_dir = Path(save_dir)
    save_dir.mkdir(parents=True, exist_ok=True)
    diagnostics_dir = save_dir / "diagnostics"

    param_names = list(prior_param_names)
    num_params = len(param_names)

    # The NPE infers φ = (μ, log ω) for every parameter. infer_idx / infer_names
    # are the full param list; they carry the non-reparameterized ω-block
    # bookkeeping (recovery/SBC) below. (They once indexed a PRCC-tier subset of
    # the inferred hyperparameters; that subset is retired.)
    infer_idx = list(range(num_params))
    n_infer = len(infer_idx)
    infer_names = [param_names[i] for i in infer_idx]

    # μ center still comes from the composite prior's log-marginals. ω does NOT:
    # that marginal std is the flat-SBI prior width (epistemic uncertainty about a
    # CENTER), and reusing it as between-patient spread over-disperses the virtual
    # population — rho_CD8_max's σ=1.5 is scale-degeneracy slack, not 180% CV. ω
    # gets its own layered source (global default → role → explicit → data, the
    # last SHRUNK by its n rather than substituted). See workflows/omega_prior.py
    # and notes/calibration/unit_panel_spread_design.md §6.1.
    csv_mu, center_sigma = _hyperprior_center_from_prior(prior_log_full, seed=SEED)
    population_sigma = _population_sigma_map(
        population_prior_log, population_param_names, seed=SEED + 7,
    )
    csv_sigma, omega_prov = build_omega_center(
        param_names,
        population_sigma=population_sigma,
        population_n=load_population_n(),
    )
    # The reparameterized path rescales each parameter's prior deviation before
    # projecting onto the eigenbasis, so it needs ω relative to the composite spread.
    omega_rescale = csv_sigma / center_sigma
    n_pop_omega = sum(1 for e in omega_prov if e.level == "data_shrunk")
    by_level = Counter(e.level for e in omega_prov)
    print(f"  ω prior: {dict(by_level)} "
          f"(σ∈[{csv_sigma.min():.3g},{csv_sigma.max():.3g}], "
          f"was [{center_sigma.min():.3g},{center_sigma.max():.3g}] off the flat prior)")
    if n_pop_omega:
        print(f"  Population ω: {n_pop_omega} param(s) pulled toward data (n-weighted)")
    write_provenance(omega_prov, save_dir / "omega_prior_provenance.csv")

    # Reparameterized spread: infer σ_u along the top-K eigen-directions rather
    # than per-parameter ω. Keeps μ per-param. `n_omega`/`omega_names` unify the
    # ω-block bookkeeping (recovery/SBC) across both parameterizations.
    REPARAM = bool(getattr(cfg, "reparameterize", False))
    V = sigma_u_prior = dir_labels = None
    K = 0
    if REPARAM:
        eb_path = getattr(cfg, "eigenbasis_path", None)
        if eb_path is None:
            raise ValueError(
                "--reparameterize requires --eigenbasis-path (run "
                "scripts/compute_eigenbasis.py first)."
            )
        # Data Fisher from the pool (prior-independent); the population geometry
        # comes from the LIVE π below, not the wide proposal pool.
        G_data = _load_eigenbasis_gram(eb_path, param_names)
        Gamma_pop = _population_prior_cov(prior_log_full, omega_rescale, seed=SEED)
        _eb = prior_metric_eigenbasis(
            G_data, Gamma_pop, n_directions=int(cfg.n_eigen_directions)
        )
        # V is the draw matrix W = L·Ṽ: θ = exp(μ + V(σ_u⊙z)); σ_u=1 on all
        # directions reproduces Γ_pop exactly, so the anchored population spread is
        # the reference and the inferred top-K deviate only where the data pulls.
        V = _eb.draw_matrix
        sigma_u_prior = _eb.sigma_u_prior
        K = _eb.n_directions
        dir_labels = [f"dir{k:02d}" for k in range(K)]
        n_omega = K
        omega_names = dir_labels
        _sp = _eb.eigenvalues / max(_eb.eigenvalues[0], 1e-12)
        print(f"  Eigenbasis: prior-metric (active subspace under π); "
              f"top-{K} of {num_params} dirs inferred")
        print(f"    whitened spectrum (top {min(K, 8)}, eig/max): "
              + " ".join(f"{s:.2g}" for s in _sp[:min(K, 8)]))
    else:
        n_omega = n_infer
        omega_names = infer_names

    print("=" * 80)
    print("HIERARCHICAL SBI — population (μ, ω) from cohort summaries")
    print("=" * 80)
    print(f"  Scenarios: {scenario_names}")
    if REPARAM:
        print(f"  Params: {num_params}  → φ-space: {n_infer + K}D "
              f"({n_infer} μ + {K} eigen-direction log σ_u; {num_params - K} "
              f"sloppy dirs marginalized over their prior)")
        print(f"  Reparameterize: eigenbasis {cfg.eigenbasis_path}")
    else:
        print(f"  Params: {num_params}  → φ-space: {2 * num_params}D (μ + log ω)")
    print(f"  Cohorts: {N_TRAINING_COHORTS} × {N_COHORT} patients "
          f"= {N_TRAINING_COHORTS * N_COHORT} sims/scenario")

    # ---- 1. hyperprior ------------------------------------------------------
    # csv_mu / csv_sigma (population-ω-overridden) were computed above.
    if REPARAM:
        hyperprior, npe_prior, phi_mu_prior, phi_omega_prior = _build_hyperprior_reparam(
            csv_mu, sigma_u_prior, K, cfg.tau_mu, cfg.tau_omega
        )
        # μ block subset to inferred params; the K direction spreads stay full.
        if n_infer < num_params:
            phi_mu_prior = [phi_mu_prior[i] for i in infer_idx]
            npe_prior = MultipleIndependent(phi_mu_prior + phi_omega_prior)
        print(f"  Hyperprior: μ from prior marginals "
              f"(μ∈[{csv_mu.min():.2f},{csv_mu.max():.2f}]); σ_u prior "
              f"(top-{K} dirs)∈[{sigma_u_prior[:K].min():.3g},{sigma_u_prior[:K].max():.3g}]")
    else:
        hyperprior, npe_prior, phi_mu_prior, phi_omega_prior = _build_hyperprior(
            csv_mu, csv_sigma, cfg.tau_mu, cfg.tau_omega
        )
        # Restrict the NPE prior to the inferred subset (μ then log ω blocks).
        if n_infer < num_params:
            phi_mu_prior = [phi_mu_prior[i] for i in infer_idx]
            phi_omega_prior = [phi_omega_prior[i] for i in infer_idx]
            npe_prior = MultipleIndependent(phi_mu_prior + phi_omega_prior)
        print(f"  Hyperprior center from composite prior marginals "
              f"(μ∈[{csv_mu.min():.2f},{csv_mu.max():.2f}], "
              f"σ∈[{csv_sigma.min():.3g},{csv_sigma.max():.3g}])")

    # ---- 2. draw cohorts + patient θ ---------------------------------------
    rng = np.random.default_rng(SEED)
    torch.manual_seed(SEED)
    with torch.no_grad():
        phi_all = hyperprior.sample((N_TRAINING_COHORTS,)).cpu().numpy()
    mu_all = phi_all[:, :num_params]
    omega_all = None
    sigma_u_all = None
    if REPARAM:
        # ω block: top-K direction spreads inferred (from the hyperprior); the
        # sloppy complement is NOT pinned — it is redrawn per-cohort from the
        # SAME prior LogNormal(log σ_u_prior, τ_ω) and left out of φ. So the
        # sloppy-spread uncertainty is marginalized into the cohort summaries
        # (the NPE integrates it out) rather than conditioned on a point, and
        # cohorts keep full 262-dim correlated spread.
        sigma_u_all = np.empty((N_TRAINING_COHORTS, num_params))       # (C, P dirs)
        sigma_u_all[:, :K] = phi_all[:, num_params:]                  # top-K inferred
        sigma_u_all[:, K:] = np.exp(rng.normal(
            np.log(sigma_u_prior[K:]), cfg.tau_omega,
            size=(N_TRAINING_COHORTS, num_params - K)))               # sloppy ~ prior
    else:
        omega_all = phi_all[:, num_params:]

    # Restriction-classifier filter: the explicit-θ path does not apply the
    # classifier the flat prior pool uses, so the hyperprior's stiff tails would
    # otherwise flood the (real or surrogate) forward model with non-viable
    # patients. Rejected patients are redrawn from their own cohort's (μ, spread).
    accept_fn = _build_accept_fn(cfg, param_names)
    n_accept_frac = None   # set by the fused-sim path; None under --emulate

    # ---- 2b. training summaries: emulator (per-target-n) OR fused sim -------
    emus = None   # bound here so the population-VPC section (§10) can reuse it
    EMULATE = bool(getattr(cfg, "emulate", False)) and getattr(cfg, "emulator_path", None)
    if EMULATE:
        from workflows.emulator import load_emulators
        emus = load_emulators(cfg.emulator_path)["emulators"]
        missing = [s for s in scenario_names if s not in emus]
        if missing:
            raise ValueError(
                f"emulator bundle {cfg.emulator_path} is missing scenarios "
                f"{missing} — rebuild with scripts/compute_emulator.py."
            )
        n_draw = min(int(cfg.per_target_n_cap),
                     max(int(emus[s].sample_size.max()) for s in scenario_names))
        print(f"  EMULATE: cohort sims REPLACED by θ→obs surrogate; per-target-n "
              f"pool = {n_draw} patients/cohort (cap {cfg.per_target_n_cap})")
        # Surrogate-error budget ("MC error"): saved next to the posterior + the
        # worst offenders logged so consumers know which ω's are surrogate-limited.
        from workflows.emulator import emulator_budget_df
        budget = emulator_budget_df(emus)
        budget.to_csv(save_dir / "emulator_error_budget.csv", index=False)
        _med_infl = float(np.median(budget["iqr_inflation_pct"]))
        _hi = budget[budget["iqr_inflation_pct"] >= 20]
        print(f"  Emulator error budget → {save_dir / 'emulator_error_budget.csv'} "
              f"(median IQR-inflation {_med_infl:.1f}%; {len(_hi)}/{len(budget)} "
              f"obs ≥20% = surrogate-limited)")
        for _, r in budget.head(6).iterrows():
            print(f"      {r['scenario'][:22]:22s} {r['observable'][:30]:30s} "
                  f"n={r['n']:>4} R²={r['r2']:.2f} IQR+{r['iqr_inflation_pct']:.0f}%"
                  f"{'  [center-only]' if r['center_only'] else ''}")
        t0 = time.time()
        (x_summary, obs_vector, summary_names, valid_all,
         scen_obs_counts, total_from_samples, total_obs) = _emulate_training_summaries(
            cfg, emus, mu_all=mu_all, sigma_u_all=sigma_u_all, omega_all=omega_all,
            V=(V if REPARAM else None), reparam=REPARAM, accept_fn=accept_fn,
            n_draw=n_draw, scenario_names=scenario_names, SCENARIOS=SCENARIOS,
            param_names=param_names, min_patients=MIN_PATIENTS, rng=rng,
            anchor_quantiles=ANCHOR_Q,
        )
        print(f"  Emulated {N_TRAINING_COHORTS} cohorts × {n_draw} patients in "
              f"{time.time() - t0:.0f}s (per-target-n subsampled)")
    else:
        if REPARAM:
            theta_flat = _draw_logtheta_reparam(mu_all, sigma_u_all, V, N_COHORT, rng)
        else:
            theta_flat = _draw_cohort_theta(mu_all, omega_all, N_COHORT, rng)
        n_total = theta_flat.shape[0]
        print(f"  Patient θ matrix: {theta_flat.shape} (cohort-major)")

        if accept_fn is not None:
            if REPARAM:
                theta_flat, n_acc = _restriction_resample_reparam(
                    theta_flat, mu_all, sigma_u_all, V, N_COHORT, accept_fn, rng
                )
            else:
                theta_flat, n_acc = _restriction_resample(
                    theta_flat, mu_all, omega_all, N_COHORT, accept_fn, rng
                )
            n_accept_frac = n_acc / n_total
            print(f"  Restriction filter: {n_acc}/{n_total} patients viable "
                  f"({n_accept_frac:.1%}) after resampling "
                  f"(τ={cfg.restriction_threshold})")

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

        # ---- 3. fused cohort simulation across every scenario --------------
        # One evolve_to_diagnosis per patient, shared across scenarios.
        print(f"  Simulating cohorts (fused, backend={PPC_BACKEND})…")
        t0 = time.time()
        per_scen = msr.simulate_with_parameters_all(
            theta_flat, backend=PPC_BACKEND, pool_suffix="hierarchical_training",
            aux_by_sample_index=aux_by_sample_index, auxiliary_units=aux_units_by_name,
        )
        print(f"  Simulation complete in {time.time() - t0:.0f}s")

        # ---- 4. per-scenario cohort summaries + observed vector -----------
        summary_parts = []          # training summaries per scenario
        obs_parts = []              # observed [median, IQR] per scenario
        valid_all = np.ones(N_TRAINING_COHORTS, dtype=bool)
        summary_names = []
        scen_obs_counts = {}
        total_from_samples = 0
        total_obs = 0

        for scen_name in scenario_names:
            sim = sims[scen_name]
            theta_out, table = per_scen[scen_name]
            df = table.to_pandas() if hasattr(table, "to_pandas") else pd.DataFrame(table)
            # ts:<id> observable columns only. Cross-scenario per-arm inputs ride
            # as ts:<target>::<role> and are NOT standalone observables (the flat
            # path strips them too) — exclude anything with the '::' role sep.
            ts_cols = [c for c in df.columns if c.startswith("ts:") and "::" not in c]
            obs_names = [c[len("ts:"):] for c in ts_cols]
            x_flat = df[ts_cols].to_numpy(dtype=np.float64)
            n_obs = len(obs_names)

            # Observed quantile anchors first (fix the per-observable p-levels),
            # then the matching cohort quantiles.
            target_df = pd.read_csv(sim.test_stats_csv)
            target_df = target_df.set_index("test_statistic_id").reindex(obs_names).reset_index()
            medians = target_df["median"].to_numpy(dtype=np.float64)
            ci_lo = target_df["ci95_lower"].to_numpy(dtype=np.float64)
            ci_hi = target_df["ci95_upper"].to_numpy(dtype=np.float64)
            cal_dirs = SCENARIOS.get(scen_name, {}).get("calibration_targets", [])
            # Observed at the training cohort size (fused path summarizes every
            # target over N_COHORT patients), so the conditioning vector shares
            # the training summaries' finite-sample law.
            anchors, n_samp = observed_anchors(
                obs_names, cal_dirs, medians, ci_lo, ci_hi,
                n=N_COHORT, quantiles=ANCHOR_Q, seed=SEED,
            )
            p_levels = [a.p_levels for a in anchors]

            summary, valid = cohort_quantiles(
                x_flat, N_TRAINING_COHORTS, N_COHORT, p_levels, MIN_PATIENTS
            )
            summary_parts.append(summary)
            valid_all &= valid

            obs_vals, names, _ = _anchors_to_summary(scen_name, obs_names, anchors)
            obs_parts.append(obs_vals)
            summary_names += names
            scen_obs_counts[scen_name] = n_obs
            total_from_samples += n_samp
            total_obs += n_obs
            print(f"    {scen_name}: {n_obs} obs, observed anchors from samples "
                  f"{n_samp}/{n_obs} (rest ci95 fallback)")

        x_summary = np.hstack(summary_parts)      # (C, Σ anchors)
        obs_vector = np.hstack(obs_parts)         # (Σ 2·obs,)
    if REPARAM:
        # φ = (μ_infer, log σ_u_topK). σ_u_all[:, :K] holds the inferred spreads.
        phi_np = np.hstack([mu_all[:, infer_idx], np.log(sigma_u_all[:, :K])])
        phi_full = np.hstack([mu_all, np.log(sigma_u_all)])   # (C, P + P dirs)
    else:
        # φ = (μ, log ω); subset to inferred columns (μ block, then log ω block).
        phi_cols = infer_idx + [num_params + i for i in infer_idx]
        phi_np = np.hstack([mu_all, np.log(omega_all)])[:, phi_cols]  # (C, 2·n_infer)
        phi_full = np.hstack([mu_all, np.log(omega_all)])
    print(f"  Summary dim: {x_summary.shape[1]}  "
          f"(observed IQR from population samples: {total_from_samples}/{total_obs})")

    # Filter to cohorts with valid summaries.
    finite = np.isfinite(x_summary).all(axis=1) & np.isfinite(phi_np).all(axis=1)
    keep = valid_all & finite
    x_summary = x_summary[keep]
    phi_np = phi_np[keep]
    print(f"  Valid cohorts: {keep.sum()}/{N_TRAINING_COHORTS}")

    # Debug dump: raw (untransformed) summaries + FULL φ (all params, μ then
    # log ω) for offline identifiability analysis — a flexible regressor's
    # ceiling on ω recovery, independent of the NPE flow. Small (~few MB).
    # phi_full: [μ (P), log ω (P)] per-param, or [μ (P), log σ_u (P dirs)] in
    # reparam mode. `reparameterized` flags which so offline analysis reads the
    # ω-block columns correctly (directions vs params).
    np.savez(
        save_dir / "cohort_arrays.npz",
        x_summary=x_summary,
        phi_full=phi_full[keep],
        summary_names=np.array(summary_names, dtype=object),
        param_names=np.array(param_names, dtype=object),
        reparameterized=np.array(REPARAM),
    )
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
        eval_samples[:, :, :n_infer], phi_test[:, :n_infer], infer_names, plot=False
    )
    # ω block: per-direction (reparam) or per-param. Width = n_omega.
    _, _, r2_omega = sbi_recovery(
        eval_samples[:, :, n_infer:], phi_test[:, n_infer:], omega_names, plot=False
    )
    r2_mu_arr = np.array([r2_mu[n] for n in infer_names])
    r2_omega_arr = np.array([r2_omega[n] for n in omega_names])
    _omega_kind = "σ_u(dir)" if REPARAM else "ω"
    print(f"  μ recovery median R² = {np.nanmedian(r2_mu_arr):.3f}   "
          f"{_omega_kind} recovery median R² = {np.nanmedian(r2_omega_arr):.3f}")

    npe_prior_var = torch.var(MultipleIndependent(phi_mu_prior).sample((2000,)), dim=0).numpy()
    _, _, z_scores_mu, contractions_mu = sbi_z_score_contraction(
        eval_samples[:, :, :n_infer], phi_test[:, :n_infer],
        MultipleIndependent(phi_mu_prior), infer_names, prior_var=npe_prior_var,
    )
    median_contraction_mu = float(np.median(contractions_mu))

    # ---- 6b. SBC rank calibration on the held-out cohorts ------------------
    # eval_samples: [n_draw, n_test, 2*n_infer]; phi_test: [n_test, 2*n_infer].
    # Ranks uniform -> calibrated; ∩/∪ ecdf-difference -> over/under-confident.
    # This is the arbiter for "honest non-identifiability (post≈prior, flat
    # ranks) vs collapsed flow / delta-prior overconfidence (∩/∪ ranks)".
    _omega_prefix = "logsigma_" if REPARAM else "logomega_"
    phi_labels = [f"mu_{n}" for n in infer_names] + \
                 [f"{_omega_prefix}{n}" for n in omega_names]
    _, _, ranks_phi, ks_phi = sbi_calibration_ecdf(
        eval_samples, phi_test, phi_labels, plot=False,
    )
    ks_p = np.array([ks_phi[n]["ks_p_value"] for n in phi_labels])
    n_miscal_mu = int((ks_p[:n_infer] < 0.05).sum())
    n_miscal_omega = int((ks_p[n_infer:] < 0.05).sum())
    print(f"  SBC miscalibrated (KS p<0.05): μ {n_miscal_mu}/{n_infer}   "
          f"{_omega_prefix.rstrip('_')} {n_miscal_omega}/{n_omega}")
    pd.DataFrame({
        "hyperparameter": phi_labels,
        "ks_p_value": ks_p,
        "miscalibrated": ks_p < 0.05,
    }).to_csv(save_dir / "sbc_ks.csv", index=False)
    # ranks_phi: (n_test, 2*n_infer) in [0,1], columns in phi_labels order.
    np.save(save_dir / "sbc_ranks.npy", ranks_phi)
    try:
        import matplotlib
        matplotlib.use("Agg")
        worst = np.argsort(ks_p)[:min(12, len(phi_labels))].tolist()
        fig_sbc, _, _, _ = sbi_calibration_ecdf(
            eval_samples, phi_test, phi_labels,
            param_indices=worst, difference=True,
        )
        fig_sbc.suptitle("Hierarchical SBC ECDF-difference (12 worst KS)")
        fig_sbc.savefig(save_dir / "sbc_ecdf_hier.png", dpi=150,
                        bbox_inches="tight")
    except Exception as _e:  # plotting is best-effort; CSV/npy are the record
        print(f"  (SBC ecdf plot skipped: {_e})")

    # ---- 6c. Honest calibration gate: weighted SBC + joint TARP over φ ------
    # §6b's rank-ECDF is the estimator check — it ranks φ_test in *unweighted*
    # draws and can pass while the reported posterior is wrong (see CLAUDE.md /
    # the redesign's "validate the full shipped path" caveat). This is the
    # arbiter: rank each held-out cohort's truth φ* (drawn from the hyperprior
    # we report under) inside the NPE draws — per-parameter (weighted SBC, with
    # a pass/fail gate) and jointly (expected coverage / TARP, which catches a
    # wrong (μ,ω) correlation structure the marginals miss). The held-out
    # cohorts are the synthetic-truth SBC that validates this path vs a real NPE.
    #
    # Weights are uniform here because the hyperprior and the NPE prior are the
    # same object (no hyper-level tempering); a hyper-proposal/reporting split
    # would slot π/π̃ weights in at exactly this point, the way the flat path
    # uses _reporting_weights.
    _es = eval_samples.detach().cpu().numpy()        # (L, n_test, 2·n_infer)
    _phi_star = phi_test.detach().cpu().numpy()      # (n_test, 2·n_infer)
    if _es.shape[1] >= 2:
        _pit_rows = np.stack([
            weighted_pit(_es[:, i, :], _phi_star[i]) for i in range(_es.shape[1])
        ])                                           # (n_test, 2·n_infer)
        _ess = np.full(_es.shape[1], float(_es.shape[0]))
        _sbc = weighted_sbc(
            _pit_rows, param_names=phi_labels, ess=_ess, theta_star=_phi_star
        )
        _gate = _sbc.gate()
        print("\n  " + _gate.summary().replace("\n", "\n  "))
        _sbc.table().to_csv(save_dir / "weighted_sbc.csv", index=False)
        _cov = expected_coverage(np.transpose(_es, (1, 0, 2)), _phi_star)
        print("  " + _cov.summary())
        pd.DataFrame({"alpha": _cov.alpha, "ecp": _cov.ecp}).to_csv(
            save_dir / "expected_coverage_tarp.csv", index=False
        )
    else:
        _gate = _cov = None
        print(f"  (calibration gate skipped: only {_es.shape[1]} held-out "
              f"cohort(s); need ≥2)")

    # ---- 7. posterior at observed data -------------------------------------
    obs_t = transform_to_normal_from_array(obs_vector[None, :], quantiles)[0]
    obs_tensor = torch.tensor(obs_t, dtype=torch.float32).unsqueeze(0)
    with torch.no_grad():
        post_phi = posterior.posterior_estimator.sample(
            torch.Size([2000]), condition=obs_tensor
        ).squeeze(1).cpu().numpy()
    n_draw = post_phi.shape[0]
    # Embed the inferred μ back into full param space; non-inferred params ride
    # the hyperprior center (μ=csv_mu), so VPs stay 262-dim.
    post_mu = np.tile(csv_mu, (n_draw, 1))
    post_mu[:, infer_idx] = post_phi[:, :n_infer]
    post_omega = None
    post_sigma_u = None
    if REPARAM:
        # Reassemble the per-direction spread: inferred top-K posterior + sloppy
        # complement drawn from its prior (marginalized, matching training), so
        # the VP population reflects sloppy-spread uncertainty rather than a point.
        post_sigma_u = np.empty((n_draw, num_params))          # (n_draw, P dirs)
        post_sigma_u[:, :K] = np.exp(post_phi[:, n_infer:])
        post_sigma_u[:, K:] = np.exp(rng.normal(
            np.log(sigma_u_prior[K:]), cfg.tau_omega,
            size=(n_draw, num_params - K)))
    else:
        # Non-inferred ω rides the hyperprior center (ω=csv_sigma).
        post_omega = np.tile(csv_sigma, (n_draw, 1))
        post_omega[:, infer_idx] = np.exp(post_phi[:, n_infer:])

    # ---- 8. virtual patient generation -------------------------------------
    rng_vp = np.random.default_rng(SEED + 100)
    vp_idx = rng_vp.choice(post_mu.shape[0], size=N_POSTERIOR_SIMS,
                           replace=N_POSTERIOR_SIMS > post_mu.shape[0])
    if REPARAM:
        # θ = exp(m + V (σ_u ⊙ z)) — correlated by construction.
        z_vp = rng_vp.standard_normal(post_mu[vp_idx].shape)
        vp_theta = np.exp(post_mu[vp_idx] + (post_sigma_u[vp_idx] * z_vp) @ V.T)
    else:
        vp_theta = np.exp(rng_vp.normal(post_mu[vp_idx], post_omega[vp_idx]))
    print(f"  Virtual patients: {vp_theta.shape}")

    # ---- 9. save -----------------------------------------------------------
    if REPARAM:
        pd.DataFrame(post_mu, columns=[f"mu_{n}" for n in param_names]).join(
            pd.DataFrame(post_sigma_u[:, :K], columns=[f"sigma_u_{d}" for d in dir_labels])
        ).to_csv(save_dir / "posterior_hyperparameters.csv", index=False)
        # Realized VP parameter covariance (log-space) so the mechanistic
        # correlation structure (e.g. MDSC recruit↔death) is inspectable.
        vp_logcov = np.cov(np.log(vp_theta).T)
        pd.DataFrame(vp_logcov, index=param_names, columns=param_names).to_csv(
            save_dir / "virtual_patient_covariance.csv"
        )
    else:
        pd.DataFrame(post_mu, columns=[f"mu_{n}" for n in param_names]).join(
            pd.DataFrame(post_omega, columns=[f"omega_{n}" for n in param_names])
        ).to_csv(save_dir / "posterior_hyperparameters.csv", index=False)
    pd.DataFrame(vp_theta, columns=param_names).to_csv(
        save_dir / "virtual_patient_parameters.csv", index=False
    )
    pd.DataFrame({"summary_dim": summary_names, "obs_value": obs_vector}).to_csv(
        save_dir / "observed_conditioning_vector.csv", index=False
    )

    # ---- 10. population VPC — center + spread conflict at (median, IQR) -----
    # Push the posterior virtual population through the forward model to a
    # per-individual observable cloud, resample cohorts, and locate the observed
    # (median, IQR). The IQR arm is the SPREAD axis — over/under-dispersion of ω
    # — that the flat prediction discrepancy is structurally blind to. Backend
    # is a dedicated knob decoupled from --ppc-backend: default emulator when
    # --emulate (free; its null is inflated by the emulator error budget (3c) so
    # the verdict is real, not descriptive), else off (no extra sims unless
    # asked); 'local'/'hpc' run the real forward model for a surrogate-free verdict.
    VPC_BACKEND = getattr(cfg, "vpc_backend", None)
    if VPC_BACKEND is None:
        VPC_BACKEND = "emulator" if EMULATE else "off"
    if VPC_BACKEND == "emulator" and emus is None:
        if getattr(cfg, "emulator_path", None):
            from workflows.emulator import load_emulators
            emus = load_emulators(cfg.emulator_path)["emulators"]
        else:
            print("  (population VPC: vpc_backend='emulator' needs an emulator "
                  "bundle (--emulator-path); skipping)")
            VPC_BACKEND = "off"

    vpc_backend_used = VPC_BACKEND
    n_vpc_over_disp = n_vpc_under_disp = None
    if VPC_BACKEND != "off":
        print(f"\n  Population VPC: {vp_theta.shape[0]} virtual patients → "
              f"observables via the {VPC_BACKEND} forward model…")
        try:
            # Real-sim path draws per-patient auxiliary nuisances like training,
            # so aux-dependent observables don't NaN out; the emulator ignores aux.
            vpc_aux = None
            if VPC_BACKEND != "emulator" and aux_prior is not None:
                _recs = aux_prior.sample_as_records(
                    vp_theta.shape[0], seed=CACHE_SAMPLING_SEED + 1
                )
                vpc_aux = {i: rec for i, rec in enumerate(_recs)}
            (cloud, vpc_anchors, vpc_names, vpc_n) = _vpop_observable_cloud(
                vp_theta, backend=VPC_BACKEND, scenario_names=scenario_names,
                SCENARIOS=SCENARIOS, param_names=param_names, msr=msr, emus=emus,
                default_cohort_n=N_COHORT, anchor_quantiles=ANCHOR_Q,
                seed=SEED + 300, aux_by_sample_index=vpc_aux,
                aux_units=aux_units_by_name,
            )
            vpc = quantile_vpc(
                cloud, vpc_anchors, cohort_size=vpc_n,
                observable_names=vpc_names, seed=SEED + 200,
            )
            vpc.to_csv(save_dir / "population_vpc.csv", index=False)
            # spread_verdict is per observable (repeated across its anchor rows);
            # dedup to count observables. 'under' = observed tail spread below the
            # predictive ⇒ model OVER-dispersed (ω too wide); 'over' ⇒ under-
            # dispersed (ω too narrow).
            _sv = vpc.drop_duplicates("observable").set_index("observable")["spread_verdict"]
            n_vpc_over_disp = int((_sv == "under").sum())
            n_vpc_under_disp = int((_sv == "over").sum())
            n_ok = int((_sv == "ok").sum())
            _tag = ("  [emulator null error-budget-inflated (3c)]"
                    if VPC_BACKEND == "emulator" else "  [surrogate-free]")
            print(f"  Population VPC → {save_dir / 'population_vpc.csv'}{_tag}")
            print(f"    spread: {n_vpc_over_disp} over-dispersed (ω too wide), "
                  f"{n_vpc_under_disp} under-dispersed (ω too narrow), {n_ok} ok")
        except Exception as _e:   # diagnostic addendum; never blocks the VPop save
            print(f"  (population VPC skipped: {_e})")
            vpc_backend_used = f"{VPC_BACKEND}:failed"

    r2_combined = {f"mu_{n}": float(r2_mu[n]) for n in infer_names}
    _r2_omega_prefix = "sigma_u_" if REPARAM else "omega_"
    for n in omega_names:
        r2_combined[f"{_r2_omega_prefix}{n}"] = float(r2_omega[n])
    save_diagnostics(
        diagnostics_dir,
        r2_values=r2_combined,
        z_scores=z_scores_mu,
        contractions=contractions_mu,
        param_names=[f"μ_{n}" for n in infer_names],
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
        "n_infer": n_infer,
        "reparameterize": REPARAM,
        "n_eigen_directions": K if REPARAM else None,
        "n_hyperparams": n_infer + n_omega,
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
        "n_sbc_miscal_mu": n_miscal_mu,
        "n_sbc_miscal_omega": n_miscal_omega,
        # Honest end-to-end calibration gate (§6c): the arbiter for whether this
        # shipped hierarchical path recovers known φ*. None if too few held-out
        # cohorts to run the gate.
        "sbc_gate_verdict": (
            None if _gate is None
            else "inconclusive" if _gate.inconclusive
            else "passed" if _gate.passed else "failed"
        ),
        "sbc_gate_n_failing": (None if _gate is None else len(_gate.failing)),
        "tarp_verdict": (_cov.verdict if _cov is not None else None),
        "tarp_atc": (float(_cov.atc) if _cov is not None else None),
        # Population VPC spread axis (§10): how many observables the VPop is
        # over-/under-dispersed on. The emulator null is error-budget-inflated (3c),
        # so the verdict is real for every backend.
        "vpc_backend": vpc_backend_used,
        "n_vpc_over_dispersed": n_vpc_over_disp,
        "n_vpc_under_dispersed": n_vpc_under_disp,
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
