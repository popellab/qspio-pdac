"""
Automated ABC-SMC prior re-centering.

Each iteration is one honest SMC step:
  1. Fit the VPop prevalence weights on the current cloud (importance weights that
     reweight the prior-predictive cloud to the observed population).
  2. Moment-match every parameter's prior to the VPop-weighted log-theta
     (damped center step + sigma floor so the population spread is preserved).
  3. Persist the updated priors to submodel_priors.yaml (+ mirror to the CSV so the
     pool config-hash bumps and a fresh pool is generated).
  4. Re-simulate on HPC (sbi_runner), then loop on the fresh cloud.

The weighted cloud IS the target theta-distribution, so moment-matching the prior
to it and re-simulating is textbook ABC-SMC / importance-sampling refocusing --
no double-counting, because each step re-simulates from the refocused prior.

Run:  PYTHONPATH=. .venv/bin/python -m workflows.recenter_smc --iters 4
Writes a trajectory to figures/recenter_smc/trajectory.csv and leaves
submodel_priors.yaml + pdac_priors.csv at the final (best) iterate.
"""
from __future__ import annotations
import argparse
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from workflows.run_vpop import load_cloud, select_observables, DEFAULT_CLASSIFIER, MODEL_VERSION
from workflows.run_config import DEFAULT_SCENARIOS as SCENARIOS
from workflows.emulator import _theta_hash, _num_rows, _mtime, _pool_parquets
from qsp_inference.vpop import fit_prevalence_weights
from qsp_inference.inference.restriction import RestrictionClassifier

YAML_PATH = Path("notes/calibration/submodel_priors.yaml")
CSV_PATH = Path("parameters/pdac_priors.csv")
OUT = Path("figures/recenter_smc")
N_BINS, RIDGE, THRESH = 5, 1e-3, 0.5
CPP_BRANCH = "feature/cd8-crowd"


def newest_pool_hash() -> str:
    pools = _pool_parquets("baseline_no_treatment", MODEL_VERSION)
    return _theta_hash(max(pools, key=_mtime))


def fit_cloud(anchor_hash: str):
    """Load the pinned cloud, restriction-filter, fit VPop weights."""
    theta, param_names, obs_frames = load_cloud(list(SCENARIOS), anchor_theta_hash=anchor_hash)
    sim_obs, obs_names, observed, n_obs = select_observables(list(SCENARIOS), obs_frames)
    finite = np.isfinite(sim_obs).all(axis=1)
    clf = RestrictionClassifier.load(DEFAULT_CLASSIFIER)
    accept = np.asarray(clf.accept_named(theta, param_names, threshold=THRESH), bool)
    keep = finite & accept
    sim_c, theta_c = sim_obs[keep], theta[keep]
    res = fit_prevalence_weights(sim_c, observed, obs_names, n_obs=n_obs, n_bins=N_BINS, ridge=RIDGE)
    w = np.asarray(res.weights, float); w = w / w.sum()
    ess = 1.0 / np.sum(w * w)
    return theta_c, param_names, w, ess, float(res.tau2)


def moment_match(theta_c, w, eta, sigma_floor, max_shift):
    """Damped log-space moment-match of the prior to the VPop-weighted theta.

    Everything is in log-space, with the (restriction-filtered) cloud as the
    current prior's realization: ``mu0`` = unweighted cloud log-mean is the
    current center. The data-induced displacement is ``wmean - mu0`` (weighted
    minus unweighted); we damp and clip it, then apply it to ``mu0``. Returns
    the new log-center, new log-sigma, the base center, and the shift in
    prior-sigma units (for gating which params to actually write).
    """
    L = np.log(np.clip(theta_c, 1e-300, None))
    mu0, sd0 = L.mean(0), L.std(0)
    wmean = (w[:, None] * L).sum(0)
    wvar = (w[:, None] * (L - wmean) ** 2).sum(0)
    wstd = np.sqrt(np.maximum(wvar, 0))
    shift = eta * (wmean - mu0)
    lim = max_shift * np.where(sd0 > 0, sd0, np.inf)   # safety clip
    shift = np.clip(shift, -lim, lim)
    mu_new = mu0 + shift
    sd_new = np.maximum(eta * wstd + (1 - eta) * sd0, sigma_floor * sd0)
    shift_sigma = shift / np.where(sd0 > 0, sd0, np.inf)
    return mu0, mu_new, sd_new, shift_sigma


def apply_update(param_names, mu0, mu_new, sd_new, shift_sigma, min_shift_sigma=0.15):
    """Rewrite the marginals of params that move >= ``min_shift_sigma`` prior-σ as
    lognormal(mu_new, sd_new) -- in the yaml if covered there, and always in the
    CSV (which bumps the pool config-hash). Params below threshold are left
    untouched, preserving their original distribution family. All values are
    log-space cloud moments, so no per-family marginal parsing is needed."""
    doc = yaml.safe_load(YAML_PATH.read_text())
    yaml_params = {p["name"]: p for p in doc.get("parameters", [])}
    csv = pd.read_csv(CSV_PATH)
    csv_idx = {n: i for i, n in enumerate(csv[csv.columns[0]])}

    moved = []
    for j, name in enumerate(param_names):
        if not np.isfinite(shift_sigma[j]) or abs(shift_sigma[j]) < min_shift_sigma:
            continue
        mu, sig = float(mu_new[j]), float(sd_new[j])
        median = math.exp(mu)
        cv = math.sqrt(max(math.exp(sig ** 2) - 1.0, 0.0))
        marg = {"distribution": "lognormal", "mu": round(mu, 6), "sigma": round(sig, 6),
                "median": float(f"{median:.6g}"), "cv": round(cv, 6)}
        if name in yaml_params:
            yaml_params[name]["marginal"] = marg
        if name in csv_idx:
            i = csv_idx[name]
            csv.loc[i, "median"] = float(f"{median:.6g}")
            csv.loc[i, "distribution"] = "lognormal"
            csv.loc[i, "dist_param1"] = round(mu, 6)
            csv.loc[i, "dist_param2"] = round(sig, 6)
        moved.append((name, math.exp(mu0[j]), median, shift_sigma[j]))

    YAML_PATH.write_text(yaml.safe_dump(doc, sort_keys=False))
    csv.to_csv(CSV_PATH, index=False)
    return moved


def resim(n_sims, log_path, retries=2):
    """Run sbi_runner; retry on failure (transient HPC combine/download races are
    common in a long loop). Returns 0 on eventual success."""
    rc = 1
    for attempt in range(retries + 1):
        mode = "w" if attempt == 0 else "a"
        with open(log_path, mode) as lf:
            if attempt:
                lf.write(f"\n===== resim retry {attempt} (prev rc={rc}) =====\n")
            r = subprocess.run(
                [sys.executable, "-m", "workflows.sbi_runner",
                 "--cpp-branch", CPP_BRANCH, "--num-total-simulations", str(n_sims)],
                stdout=lf, stderr=subprocess.STDOUT,
            )
        rc = r.returncode
        if rc == 0:
            return 0
        print(f"    resim attempt {attempt} failed (rc={rc}); "
              f"{'retrying' if attempt < retries else 'giving up'}", flush=True)
    return rc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--iters", type=int, default=4)
    ap.add_argument("--n-sims", type=int, default=10000)
    ap.add_argument("--eta", type=float, default=0.7)
    ap.add_argument("--sigma-floor", type=float, default=0.8)
    ap.add_argument("--max-shift", type=float, default=1.0, help="per-iter clip in prior-sigma")
    ap.add_argument("--min-shift", type=float, default=0.15,
                    help="only move params shifting >= this many prior-sigma (denoise; ~SE at ESS~50)")
    ap.add_argument("--start-hash", default=None, help="pin the starting pool (default: newest baseline)")
    args = ap.parse_args()

    OUT.mkdir(parents=True, exist_ok=True)
    traj = []
    anchor = args.start_hash or newest_pool_hash()

    for it in range(args.iters + 1):
        theta_c, param_names, w, ess, tau2 = fit_cloud(anchor)
        n = len(theta_c)
        print(f"[iter {it}] pool {anchor}  N={n}  ESS={ess:.0f} ({ess/n:.2%})  tau2={tau2:.4f}", flush=True)
        traj.append(dict(iter=it, hash=anchor, N=n, ess=ess, ess_frac=ess / n, tau2=tau2))
        pd.DataFrame(traj).to_csv(OUT / "trajectory.csv", index=False)

        if it == args.iters:
            break

        mu0, mu_new, sd_new, shift_sigma = moment_match(theta_c, w, args.eta, args.sigma_floor, args.max_shift)
        moved = apply_update(param_names, mu0, mu_new, sd_new, shift_sigma, args.min_shift)
        print(f"[iter {it}] moved {len(moved)} params; top: "
              + ", ".join(f"{nm}({new/old:.2f}x)" for nm, old, new, ss in
                          sorted(moved, key=lambda t: -abs(t[3]))[:6]), flush=True)

        rc = resim(args.n_sims, OUT / f"resim_iter{it}.log")
        if rc != 0:
            print(f"[iter {it}] sbi_runner FAILED (rc={rc}); stopping. See {OUT}/resim_iter{it}.log", flush=True)
            break
        anchor = newest_pool_hash()

    print("\n== trajectory ==", flush=True)
    print(pd.DataFrame(traj).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
