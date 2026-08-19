"""
Population Monte Carlo (adaptive importance sampling) prior re-centering.

Where ``recenter_smc`` regenerated a full 10k cloud from an updated file-based
prior every step (throwing the previous cloud away), PMC:

  * ACCUMULATES every cloud into a growing pool and reweights the *union* to the
    observed target each step -- so past sims are reused, not discarded, and the
    weighted estimate sharpens as the pool grows;
  * fits the next proposal as a full multivariate log-normal N(mu, Sigma) to the
    VPop-weighted pooled cloud (Ledoit-Wolf-shrunk covariance), so ALL parameter
    cross-correlations are captured -- the degeneracy the 65-param yaml copula
    misses -- with no yaml-copula surgery;
  * only adds a small REJUVENATION batch each step (inject theta directly to the
    simulator, recenter_experiment-style), sampled from the correlated proposal to
    explore the data-consistent ridge.

--validate : no HPC. Union-fit the historical clouds and report ESS/tau2 + the
             proposal fit, to confirm accumulation helps before spending sims.
--run      : the full PMC loop (rejuvenation batches on HPC).
"""
from __future__ import annotations
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from workflows.run_vpop import load_cloud, select_observables, DEFAULT_CLASSIFIER
from workflows.run_config import DEFAULT_SCENARIOS as SCENARIOS, RunConfig
from qsp_inference.legacy import fit_prevalence_weights
from qsp_inference.inference.restriction import RestrictionClassifier

OUT = Path("figures/recenter_pmc")
N_BINS, RIDGE, THRESH = 5, 1e-3, 0.5
CPP_BRANCH = "feature/cd8-crowd"
_CLF = None


def _clf():
    global _CLF
    if _CLF is None:
        _CLF = RestrictionClassifier.load(DEFAULT_CLASSIFIER)
    return _CLF


# ----------------------------------------------------------------------------
# Accumulate: union of clouds (each a fused set pinned by its baseline theta-hash)
# ----------------------------------------------------------------------------
def load_union(hashes):
    """Concatenate theta + per-scenario observable frames across pinned clouds.

    Returns (theta [Ntot,P], param_names, {scen: obs_df [Ntot, n_ts]}). Frames are
    row-aligned to theta because within each cloud theta and obs share row order,
    and the clouds are concatenated in the same order for both.
    """
    theta_chunks, obs_chunks, param_names, ref_scen_cols = [], {s: [] for s in SCENARIOS}, None, {}
    for h in hashes:
        theta_h, pn_h, obs_frames_h = load_cloud(list(SCENARIOS), anchor_theta_hash=h)
        if param_names is None:
            param_names = pn_h
        elif pn_h != param_names:
            pos = {n: i for i, n in enumerate(pn_h)}
            theta_h = theta_h[:, [pos[n] for n in param_names]]
        theta_chunks.append(theta_h)
        for s in SCENARIOS:
            cols = list(obs_frames_h[s].columns)
            if s not in ref_scen_cols:
                ref_scen_cols[s] = cols
            elif cols != ref_scen_cols[s]:
                raise ValueError(f"{s}: ts column mismatch across pools "
                                 f"({cols[:3]}... vs {ref_scen_cols[s][:3]}...)")
            obs_chunks[s].append(obs_frames_h[s].reset_index(drop=True))
    theta = np.vstack(theta_chunks)
    obs_frames = {s: pd.concat(obs_chunks[s], ignore_index=True) for s in SCENARIOS}
    return theta, param_names, obs_frames


def fit_pool(theta, param_names, obs_frames):
    """Restriction+finite filter, then VPop prevalence-weight the pooled cloud."""
    sim_obs, obs_names, observed, n_obs = select_observables(list(SCENARIOS), obs_frames)
    finite = np.isfinite(sim_obs).all(axis=1)
    accept = np.asarray(_clf().accept_named(theta, param_names, threshold=THRESH), bool)
    keep = finite & accept
    sim_c, theta_c = sim_obs[keep], theta[keep]
    res = fit_prevalence_weights(sim_c, observed, obs_names, n_obs=n_obs, n_bins=N_BINS, ridge=RIDGE)
    w = np.asarray(res.weights, float); w = w / w.sum()
    ess = 1.0 / np.sum(w * w)
    return theta_c, w, ess, float(res.tau2)


# ----------------------------------------------------------------------------
# Propose: weighted multivariate log-normal with shrunk covariance
# ----------------------------------------------------------------------------
def fit_proposal(theta_c, w, prev_mu, prev_cov, damp=0.5, shrink=0.4):
    """Weighted mean + Ledoit-Wolf-style shrunk weighted covariance of log-theta,
    damped toward the previous proposal. Returns (mu, cov), cov PD."""
    L = np.log(np.clip(theta_c, 1e-300, None))
    mu_w = (w[:, None] * L).sum(0)
    D = L - mu_w
    cov_w = (w[:, None, None] * (D[:, :, None] * D[:, None, :])).sum(0)
    cov_w = 0.5 * (cov_w + cov_w.T)
    # shrink toward its own diagonal (keeps strong correlations, drops noisy ones)
    cov_s = (1 - shrink) * cov_w + shrink * np.diag(np.diag(cov_w))
    if prev_mu is None:
        mu, cov = mu_w, cov_s
    else:
        mu = damp * prev_mu + (1 - damp) * mu_w
        cov = damp * prev_cov + (1 - damp) * cov_s
    # PD safeguard: floor eigenvalues
    ev, V = np.linalg.eigh(0.5 * (cov + cov.T))
    ev = np.clip(ev, 1e-8, None)
    cov = (V * ev) @ V.T
    return mu, cov


def sample_proposal(mu, cov, n, rng):
    return np.exp(rng.multivariate_normal(mu, cov, size=n))


# ----------------------------------------------------------------------------
# Rejuvenate: inject theta directly, read observables back in-memory
# ----------------------------------------------------------------------------
def inject_batch(theta_prop, cfg, msr, param_names, ref_scen_cols, suffix):
    per_scen = msr.simulate_with_parameters_all(theta_prop, backend="hpc", pool_suffix=suffix)
    theta_out = None
    obs_frames = {}
    for s in SCENARIOS:
        theta_s, table = per_scen[s]
        df = table.to_pandas() if hasattr(table, "to_pandas") else pd.DataFrame(table)
        ts_cols = [c for c in df.columns if c.startswith("ts:")]
        if ts_cols != ref_scen_cols[s]:
            raise ValueError(f"{s}: injected ts columns differ from historical pool "
                             f"({ts_cols[:3]}... vs {ref_scen_cols[s][:3]}...) -- misalignment guard")
        obs_frames[s] = df[ts_cols].reset_index(drop=True)
        if theta_out is None:
            theta_out = np.asarray(theta_s, float)
    return theta_out, obs_frames


def read_trajectory_hashes():
    t = pd.read_csv("figures/recenter_smc/trajectory.csv")
    return list(t["hash"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--validate", action="store_true", help="no HPC: union-fit + proposal report")
    ap.add_argument("--run", action="store_true", help="full PMC loop with rejuvenation batches")
    ap.add_argument("--iters", type=int, default=4)
    ap.add_argument("--batch", type=int, default=2500, help="rejuvenation batch size / step")
    ap.add_argument("--damp", type=float, default=0.5)
    ap.add_argument("--shrink", type=float, default=0.4)
    ap.add_argument("--hashes", nargs="*", default=None, help="starting pool hashes (default: recenter_smc trajectory)")
    ap.add_argument("--seed", type=int, default=2025)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    hashes = args.hashes or read_trajectory_hashes()

    if args.validate:
        print(f"Union of {len(hashes)} clouds: {hashes}")
        theta, pn, obs = load_union(hashes)
        print(f"  pooled theta rows: {len(theta)}")
        theta_c, w, ess, tau2 = fit_pool(theta, pn, obs)
        print(f"  union fit: N={len(theta_c)}  ESS={ess:.0f} ({ess/len(theta_c):.2%})  tau2={tau2:.4f}")
        mu, cov = fit_proposal(theta_c, w, None, None, args.damp, args.shrink)
        corr = cov / np.sqrt(np.outer(np.diag(cov), np.diag(cov)))
        off = corr[np.triu_indices_from(corr, 1)]
        strong = np.sum(np.abs(off) > 0.3)
        print(f"  proposal cov: {cov.shape}  |corr|>0.3 pairs: {strong}  max|corr|={np.abs(off).max():.3f}")
        return

    print("full --run loop not yet enabled in this checkpoint")


if __name__ == "__main__":
    main()
