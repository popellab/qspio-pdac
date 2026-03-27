#!/usr/bin/env python3
"""Test NPE inference on the CAF ODE component in isolation.

Uses maple's build_target_likelihoods to get properly-resolved forward
functions, then evaluates them with numpy (not JAX) for speed.
"""

import csv
import time
from collections import defaultdict, deque
from pathlib import Path

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parent.parent
SUBMODEL_DIR = ROOT / "calibration_targets" / "submodel_targets"
PRIORS_CSV = ROOT / "parameters" / "pdac_priors.csv"


def find_ode_component():
    """Find the CAF component containing the ODE targets."""
    from maple.core.calibration.submodel_target import SubmodelTarget
    from maple.core.calibration.parameter_groups import load_parameter_groups

    groups_config = load_parameter_groups(SUBMODEL_DIR / "parameter_groups.yaml")
    group_edges = defaultdict(set)
    if groups_config:
        for g in groups_config.groups:
            members = {m.name for m in g.members}
            for m in members:
                group_edges[m] |= members

    # Load all targets
    targets = {}
    for yf in sorted(SUBMODEL_DIR.glob("*_deriv*.yaml")):
        try:
            data = yaml.safe_load(open(yf))
            if not data or "calibration" not in data:
                continue
            target = SubmodelTarget.model_validate(data)
            params = {p.name for p in target.calibration.parameters if not p.nuisance}
            targets[target.target_id] = {"target": target, "params": params, "path": yf}
        except Exception as e:
            print(f"  Skip {yf.name}: {e}")

    # Build param -> target edges
    param_to_tids = defaultdict(list)
    for tid, t in targets.items():
        for p in t["params"]:
            param_to_tids[p].append(tid)

    all_params = set()
    for t in targets.values():
        all_params |= t["params"]
    for members in group_edges.values():
        all_params |= members

    # BFS connected components
    visited = set()
    for start_p in sorted(all_params):
        if start_p in visited:
            continue
        comp_params, comp_tids = set(), set()
        q = deque([start_p])
        while q:
            p = q.popleft()
            if p in visited:
                continue
            visited.add(p)
            comp_params.add(p)
            for tid in param_to_tids.get(p, []):
                comp_tids.add(tid)
                for p2 in targets[tid]["params"]:
                    if p2 not in visited:
                        q.append(p2)
            for p2 in group_edges.get(p, set()):
                if p2 not in visited:
                    q.append(p2)

        has_ode = any(
            targets[tid]["target"].calibration.forward_model.type == "custom_ode"
            for tid in comp_tids
        )
        if has_ode:
            comp_targets = [targets[tid]["target"] for tid in sorted(comp_tids)]
            return comp_params, comp_targets, groups_config

    raise RuntimeError("No ODE component found")


def main():
    from maple.core.calibration.submodel_inference import (
        build_numpy_forward_fns,
        build_target_likelihoods,
        load_priors_from_csv,
    )

    # Find the ODE component
    comp_params, comp_targets, groups_config = find_ode_component()
    qsp_params = sorted(comp_params)

    print(f"CAF ODE component: {len(qsp_params)} params, {len(comp_targets)} targets")
    print(f"Params: {qsp_params}")
    print(f"Targets: {[t.target_id for t in comp_targets]}")
    print()

    # Load priors
    csv_priors = load_priors_from_csv(PRIORS_CSV)
    comp_prior_specs = {k: v for k, v in csv_priors.items() if k in comp_params}

    # Build numpy forward functions (fast, no JAX)
    print("Building numpy forward functions...")
    t0 = time.perf_counter()
    obs_names = []
    obs_medians = []
    forward_fns = []

    # Build bootstrap medians from maple's pipeline (runs once)
    # and numpy forward fns — both are ordered 1:1 with error model entries
    target_likelihoods = build_target_likelihoods(comp_targets, comp_prior_specs)

    for target, tl in zip(comp_targets, target_likelihoods):
        np_fns = build_numpy_forward_fns(target)
        for fn, yaml_entry, likelihood_entry in zip(
            np_fns, target.calibration.error_model, tl.entries
        ):
            obs_names.append(f"{target.target_id}__{yaml_entry.name}")
            obs_medians.append(float(likelihood_entry.fit.median))
            forward_fns.append(fn)

    t_build = time.perf_counter() - t0
    print(f"  Built in {t_build:.1f}s")

    n_obs = len(forward_fns)
    print(f"  {n_obs} observables")
    print()

    # Collect nuisance param specs
    nuisance_specs = {}
    for t in comp_targets:
        for p in t.calibration.parameters:
            if p.nuisance and p.prior:
                nuisance_specs[p.name] = {"mu": p.prior.mu, "sigma": p.prior.sigma}

    # ── Step 1: Prior-predictive simulation ──
    N = 10000
    rng = np.random.default_rng(42)

    print(f"Step 1: Sampling {N} prior draws...")
    theta = np.zeros((N, len(qsp_params)))
    for j, pname in enumerate(qsp_params):
        spec = comp_prior_specs.get(pname)
        if spec:
            theta[:, j] = rng.lognormal(spec.mu, spec.sigma, N)
        else:
            theta[:, j] = rng.lognormal(0, 1, N)

    print(f"Step 2: Simulating {N} draws x {n_obs} observables...")

    try:
        from tqdm import trange
        sim_iter = trange(N, desc="Simulating", unit="sim")
    except ImportError:
        sim_iter = range(N)

    x = np.full((N, n_obs), np.nan)
    fail_counts = defaultdict(int)

    for i in sim_iter:
        # Build param dict for this draw
        param_dict = {pname: float(theta[i, j]) for j, pname in enumerate(qsp_params)}
        for nname, nspec in nuisance_specs.items():
            param_dict[nname] = float(rng.lognormal(nspec["mu"], nspec["sigma"]))

        for obs_idx, fn in enumerate(forward_fns):
            try:
                val = fn(param_dict)
                x[i, obs_idx] = float(val)
            except Exception as e:
                fail_counts[obs_idx] += 1
                if i < 1 and fail_counts[obs_idx] <= 1:
                    print(f"  WARNING obs {obs_idx} ({obs_names[obs_idx]}): {e}")

    # Summary
    print(f"\n  Per-observable validity:")
    good_obs = []
    for obs_idx, name in enumerate(obs_names):
        col = x[:, obs_idx]
        n_ok = int(np.sum(np.isfinite(col)))
        status = "OK" if n_ok > N * 0.5 else "SKIP"
        if n_ok > N * 0.5:
            good_obs.append(obs_idx)
        fails = fail_counts.get(obs_idx, 0)
        print(f"    [{status}] {name:<55} {n_ok}/{N} ({100*n_ok/N:.0f}%) fails={fails}")

    print(f"\n  Usable observables: {len(good_obs)}/{n_obs}")

    # Filter to good observables only
    x_good = x[:, good_obs]
    obs_names_good = [obs_names[i] for i in good_obs]
    obs_medians_good = [obs_medians[i] for i in good_obs]

    # Filter valid rows (all good observables finite and positive)
    valid = np.all(np.isfinite(x_good) & (x_good > 0), axis=1)
    n_valid = int(np.sum(valid))
    theta_valid = theta[valid]
    x_valid = x_good[valid]
    print(f"  Valid rows: {n_valid}/{N} ({100*n_valid/N:.0f}%)")

    if n_valid < 100:
        print("ERROR: Not enough valid simulations. Check forward models.")
        return

    # ── Step 3: Train NPE ──
    n_good = len(good_obs)
    print(f"\nStep 3: Training NPE ({len(qsp_params)} params, {n_good} obs, {n_valid} sims)...")

    import torch
    from sbi.inference import NPE

    log_theta = np.log(theta_valid).astype(np.float32)
    log_x = np.log(x_valid).astype(np.float32)

    # Train/test split (90/10) — test set used for SBC
    n_test = max(500, n_valid // 10)
    n_train = n_valid - n_test
    idx = rng.permutation(n_valid)
    train_idx, test_idx = idx[:n_train], idx[n_train:]

    log_theta_train = log_theta[train_idx]
    log_x_train = log_x[train_idx]
    log_theta_test = log_theta[test_idx]
    log_x_test = log_x[test_idx]

    print(f"  Train: {n_train}, Test: {n_test}")

    # Standardize observables (fit on training set)
    x_mean = np.mean(log_x_train, axis=0)
    x_std = np.std(log_x_train, axis=0)
    x_std = np.where(x_std < 1e-6, 1.0, x_std)
    x_train_normed = (log_x_train - x_mean) / x_std
    x_test_normed = (log_x_test - x_mean) / x_std

    theta_tensor = torch.as_tensor(log_theta_train)
    x_tensor = torch.as_tensor(x_train_normed)

    # Prior in log-space: diagonal Gaussian matching the CSV lognormal priors
    prior_mus = []
    prior_sigmas = []
    for pname in qsp_params:
        spec = comp_prior_specs.get(pname)
        if spec:
            prior_mus.append(spec.mu)
            prior_sigmas.append(spec.sigma)
        else:
            prior_mus.append(0.0)
            prior_sigmas.append(1.0)
    prior_dist = torch.distributions.Independent(
        torch.distributions.Normal(
            torch.tensor(prior_mus, dtype=torch.float32),
            torch.tensor(prior_sigmas, dtype=torch.float32),
        ),
        1,
    )

    t0 = time.perf_counter()
    inference = NPE(prior=prior_dist)
    inference.append_simulations(theta_tensor, x_tensor)
    density_estimator = inference.train(
        training_batch_size=min(256, n_train // 4),
        show_train_summary=True,
    )
    posterior = inference.build_posterior(density_estimator)
    t_train = time.perf_counter() - t0
    print(f"  NPE trained in {t_train:.1f}s")

    # ── Step 4: Sample posterior ──
    print("\nStep 4: Conditioning on observed data...")
    obs_arr = np.array(obs_medians_good, dtype=np.float64)
    log_obs = np.log(obs_arr).astype(np.float32)
    obs_normed = (log_obs - x_mean) / x_std
    obs_tensor = torch.as_tensor(obs_normed)

    print(f"  x_obs (log, normed): min={obs_normed.min():.2f}, max={obs_normed.max():.2f}")

    n_post = 4000
    log_post = posterior.sample((n_post,), x=obs_tensor).numpy()
    post_samples = np.exp(log_post)

    # ── Results ──
    print(f"\n{'='*70}")
    print("RESULTS")
    print(f"{'='*70}")
    print(f"{'Parameter':<30} {'Prior Med':>10} {'Post Med':>10} {'Post CV':>8} {'Contr':>8}")
    print("-" * 70)
    for j, pname in enumerate(qsp_params):
        spec = comp_prior_specs.get(pname)
        prior_med = np.exp(spec.mu) if spec else float("nan")
        prior_sig = spec.sigma if spec else 1.0
        post_med = np.median(post_samples[:, j])
        post_std_log = np.std(np.log(post_samples[:, j]))
        post_cv = np.std(post_samples[:, j]) / np.mean(post_samples[:, j])
        contraction = 1.0 - post_std_log / prior_sig if prior_sig > 0 else 0
        print(
            f"{pname:<30} {prior_med:>10.4g} {post_med:>10.4g} "
            f"{post_cv:>8.2f} {contraction:>7.0%}"
        )

    # ── Step 5: Diagnostics ──

    # 5a: Simulation-Based Calibration (SBC) on test set
    print(f"\n{'='*70}")
    print("DIAGNOSTICS")
    print(f"{'='*70}")
    print(f"\n--- SBC on {n_test} held-out test simulations ---")
    print("(Rank should be ~uniform if NPE is well-calibrated)\n")

    n_sbc_posterior = 200  # posterior samples per test point
    n_sbc = min(n_test, 500)  # cap for speed
    ranks = np.zeros((n_sbc, len(qsp_params)), dtype=int)

    try:
        from tqdm import trange
        sbc_iter = trange(n_sbc, desc="SBC", unit="test")
    except ImportError:
        sbc_iter = range(n_sbc)

    for k in sbc_iter:
        x_k = torch.as_tensor(x_test_normed[k:k+1])
        theta_true_k = log_theta_test[k]  # true log-theta for this test point

        # Draw posterior samples given this test x
        post_k = posterior.sample((n_sbc_posterior,), x=x_k).numpy()  # (n_sbc_posterior, n_params)

        # Rank: how many posterior samples are below the true value?
        for j in range(len(qsp_params)):
            ranks[k, j] = int(np.sum(post_k[:, j] < theta_true_k[j]))

    # SBC summary: check uniformity via chi-squared
    from scipy.stats import kstest

    print(f"{'Parameter':<30} {'KS p-val':>10} {'Mean Rank':>10} {'Status':>8}")
    print("-" * 62)
    n_sbc_ok = 0
    for j, pname in enumerate(qsp_params):
        # KS test: ranks should be uniform on [0, n_sbc_posterior]
        normalized_ranks = ranks[:, j] / n_sbc_posterior
        ks_stat, ks_p = kstest(normalized_ranks, "uniform")
        mean_rank = np.mean(ranks[:, j])
        expected_mean = n_sbc_posterior / 2
        status = "OK" if ks_p > 0.01 else "FAIL"
        if ks_p > 0.01:
            n_sbc_ok += 1
        print(f"{pname:<30} {ks_p:>10.4f} {mean_rank:>10.1f} {status:>8}")

    print(f"\nSBC: {n_sbc_ok}/{len(qsp_params)} params well-calibrated (KS p > 0.01)")

    # 5b: Posterior predictive check
    print(f"\n--- Posterior predictive check ---")
    print("(Simulating 200 posterior draws through the forward model)\n")

    n_ppc = 200
    ppc_draws = post_samples[rng.choice(len(post_samples), n_ppc, replace=False)]
    x_ppc = np.full((n_ppc, len(good_obs)), np.nan)

    try:
        from tqdm import trange
        ppc_iter = trange(n_ppc, desc="PPC", unit="sim")
    except ImportError:
        ppc_iter = range(n_ppc)

    for i in ppc_iter:
        param_dict = {pname: float(ppc_draws[i, j]) for j, pname in enumerate(qsp_params)}
        for nname, nspec in nuisance_specs.items():
            param_dict[nname] = float(rng.lognormal(nspec["mu"], nspec["sigma"]))
        for obs_idx, fn_idx in enumerate(good_obs):
            try:
                x_ppc[i, obs_idx] = float(forward_fns[fn_idx](param_dict))
            except Exception:
                pass

    obs_arr = np.array(obs_medians_good, dtype=np.float64)
    print(f"{'Observable':<55} {'Obs':>10} {'PPC Med':>10} {'PPC 95%':>20} {'Cover?':>7}")
    print("-" * 105)
    n_covered = 0
    for obs_idx in range(len(good_obs)):
        col = x_ppc[:, obs_idx]
        valid_col = col[np.isfinite(col)]
        if len(valid_col) < 10:
            continue
        ppc_med = np.median(valid_col)
        ppc_lo = np.percentile(valid_col, 2.5)
        ppc_hi = np.percentile(valid_col, 97.5)
        obs_val = obs_arr[obs_idx]
        covered = "YES" if ppc_lo <= obs_val <= ppc_hi else "no"
        if covered == "YES":
            n_covered += 1
        name = obs_names_good[obs_idx][-50:]
        print(
            f"{name:<55} {obs_val:>10.4g} {ppc_med:>10.4g} "
            f"[{ppc_lo:>8.4g}, {ppc_hi:>8.4g}] {covered:>7}"
        )

    print(f"\nPPC coverage: {n_covered}/{len(good_obs)} observables covered by 95% CI")


if __name__ == "__main__":
    main()
