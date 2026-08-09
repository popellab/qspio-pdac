"""Plot the fitted VPop marginals against the observed patient distributions.

For each across-patient observable, overlays three things on one axis:

  * the **unweighted cloud** (the prior-predictive / plausible-patient ensemble),
  * the **VPop-fitted** marginal (the SAME cloud, reweighted by prevalence weights),
  * the **observed** across-patient samples (the distribution we are trying to match).

Reading it: where the fitted (weighted) curve slides off the cloud and onto the
observed samples, prevalence weighting did its job. Where the observed samples sit
past the edge of the cloud, the fit is *support-deficient* — no reweighting can reach
a patient the cloud never simulated, and the fitted curve just piles up against the
nearest edge. That is a signal to widen the population prior, not to push the solver.

    python -m workflows.plot_vpop_marginals
    python -m workflows.plot_vpop_marginals --n-bins 4 --top 24 --out figures/vpop
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from qsp_inference.legacy import fit_prevalence_weights
from workflows.run_vpop import DEFAULT_CLASSIFIER, load_cloud, select_observables
from workflows.run_config import DEFAULT_SCENARIOS as SCENARIOS


def _weighted_quantile(x: np.ndarray, q: float, w: np.ndarray) -> float:
    order = np.argsort(x)
    x, w = x[order], w[order]
    cw = np.cumsum(w)
    cw /= cw[-1]
    return float(np.interp(q, cw, x))


def _panel(ax, model: np.ndarray, weights: np.ndarray, obs: np.ndarray, title: str) -> None:
    model = np.asarray(model, float)
    obs = np.asarray(obs, float)
    good = np.isfinite(model)
    model, w = model[good], weights[good]
    obs = obs[np.isfinite(obs)]
    if len(model) < 50 or len(obs) < 2:
        ax.set_visible(False)
        return
    w = w / w.sum()

    # A shared log-spaced grid covering both cloud and data, so a data distribution
    # that sits off the edge of the cloud is visibly off the edge.
    lo = min(np.quantile(model, 0.001), obs.min())
    hi = max(np.quantile(model, 0.999), obs.max())
    positive = lo > 0 and hi > 0
    if positive:
        edges = np.logspace(np.log10(lo), np.log10(hi), 40)
    else:
        edges = np.linspace(lo, hi, 40)

    ax.hist(model, bins=edges, weights=np.full(len(model), 1 / len(model)),
            color="0.75", alpha=0.7, label="cloud (unweighted)")
    ax.hist(model, bins=edges, weights=w, histtype="step", color="C0", lw=1.8,
            label="VPop (weighted)")

    # Observed samples: a normalised histogram plus its median, on the same axis.
    ax.hist(obs, bins=edges, weights=np.full(len(obs), 1 / len(obs)),
            color="C3", alpha=0.35, label=f"observed (n={len(obs)})")
    ax.axvline(np.median(obs), color="C3", lw=1.5, ls="--")

    # Where did the weighting move the model median?
    m_prior = float(np.median(model))
    m_vpop = _weighted_quantile(model, 0.5, w)
    ax.axvline(m_prior, color="0.4", lw=1.0, ls=":")
    ax.axvline(m_vpop, color="C0", lw=1.3, ls="-")

    if positive:
        ax.set_xscale("log")
    ax.set_title(title, fontsize=8)
    ax.tick_params(labelsize=6)
    ax.set_yticks([])


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n-bins", type=int, default=5)
    ap.add_argument("--ridge", type=float, default=1e-3)
    ap.add_argument("--classifier-dir", default=DEFAULT_CLASSIFIER)
    ap.add_argument("--restriction-threshold", type=float, default=0.5)
    ap.add_argument("--top", type=int, default=0,
                    help="only plot the N worst-centered observables (0 = all)")
    ap.add_argument("--out", default="figures/vpop")
    ap.add_argument("--anchor-theta-hash", default="newest",
                    help="pool θ-hash, or 'newest' (default) for the freshest by mtime")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    scenarios = list(SCENARIOS)

    anchor = args.anchor_theta_hash
    if anchor == "newest":
        from workflows.emulator import newest_pool_hash
        from workflows.run_vpop import MODEL_VERSION
        anchor = newest_pool_hash("baseline_no_treatment", MODEL_VERSION)
        print(f"--anchor-theta-hash newest → {anchor}")
    theta, param_names, obs_frames = load_cloud(scenarios, anchor_theta_hash=anchor)
    sim_obs, obs_names, observed, n_obs = select_observables(scenarios, obs_frames)

    finite = np.isfinite(sim_obs).all(axis=1)
    keep = finite.copy()
    if args.classifier_dir:
        from qsp_inference.inference.restriction import RestrictionClassifier

        clf = RestrictionClassifier.load(args.classifier_dir)
        accept = clf.accept_named(theta, param_names, threshold=args.restriction_threshold)
        keep &= np.asarray(accept, dtype=bool)
    print(f"\nCloud: {len(theta)} sims → {keep.sum()} plausible")

    sim_c = sim_obs[keep]
    res = fit_prevalence_weights(
        sim_c, observed, obs_names, n_bins=args.n_bins, ridge=args.ridge, n_obs=n_obs
    )
    print(res.summary())
    w = res.weights

    # Order panels worst-centered first (biggest |log(model median / obs median)|),
    # the same ordering as the marginal_centering table, so the interesting misfits lead.
    order = sorted(
        range(len(obs_names)),
        key=lambda k: -abs(
            np.log(
                max(np.median(sim_c[np.isfinite(sim_c[:, k]), k]), 1e-12)
                / max(np.median(observed[obs_names[k]]), 1e-12)
            )
        ),
    )
    if args.top:
        order = order[: args.top]

    n = len(order)
    ncol = 4
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4 * ncol, 2.4 * nrow))
    axes = np.atleast_1d(axes).ravel()
    for ax in axes[n:]:
        ax.set_visible(False)

    for ax, k in zip(axes, order):
        scen, obs_id = obs_names[k].split("/", 1)
        ratio = np.median(sim_c[np.isfinite(sim_c[:, k]), k]) / max(np.median(observed[obs_names[k]]), 1e-12)
        _panel(ax, sim_c[:, k], w, observed[obs_names[k]],
               f"{obs_id[:38]}\n{scen.split('_')[0]}  ·  model/obs = {ratio:.2g}")

    handles, labels = axes[0].get_legend_handles_labels()
    fig.suptitle(
        "VPop fitted marginals vs observed   ·   "
        "grey = cloud (what the model can produce),  blue = weighted VPop,  red = observed",
        y=0.996, fontsize=11,
    )
    fig.text(
        0.5, 0.982,
        f"ESS {res.ess:.0f}/{len(sim_c)} → the blue curve is ~{res.ess:.0f} effective "
        f"patients (spiky, don't over-read its shape); read grey-vs-red.   τ²={res.tau2:.3f}",
        ha="center", fontsize=8.5, color="0.3",
    )
    fig.legend(handles, labels, loc="lower center", ncol=4, fontsize=9,
               frameon=False, bbox_to_anchor=(0.5, 0.988))
    fig.tight_layout(rect=(0, 0, 1, 0.972))
    path = out / "vpop_marginals.png"
    fig.savefig(path, dpi=130)
    print(f"\nWrote → {path}")


if __name__ == "__main__":
    main()
