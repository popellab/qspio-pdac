"""Posterior predictive check on the corpus rows, eq:post read forwards.

Every z table elsewhere evaluates tau at a POINT, the MAP or the posterior mean,
so it prices the model's miss and not its uncertainty. eq:post says
``T_hat_B ~ N(tau_B(phi), V_B)``, which is a distribution over what a source
could have printed. This draws it.

  per row     the predictive interval, and the Bayesian p-value
              p = P(T_rep >= T_obs) under the posterior predictive
  overall     those p-values should be Uniform(0, 1). Mass at 0 or 1 is a row
              the model cannot produce; a spike at 0.5 means V is too wide to
              discriminate, which is its own finding and not a pass

The prior predictive runs on the same rows from the same code, so "how far did
the corpus move this row" is a difference of two columns rather than an
argument.

V^boot is frozen at (mu_0, omega_0) and does not track sampled omega, so the
predictive spread carries the prior's width assumption. That is eq:V's property,
not this check's.

    python ppc.py --fit levels_08e_122 --mu-basis basis_w_k16_122.npz --draws 300
"""
from __future__ import annotations

import argparse
import glob
from pathlib import Path

import numpy as np

import probe
from taubatch import prior_draws, tau_draws


def _tau_of(p, phi):
    from qsp_inference.vpop.predict import tau_all
    mu, omega, a, b, beta_free, log_R = phi
    q = p.problem
    return np.concatenate([np.asarray(t, float) for t in tau_all(
        mu, omega, a, b, beta_free, q.plans, q.specs_by_cohort, q.refs, q.mech,
        log_R=log_R, designs=q.designs, mass_table=q.mass_table)])


def _draw_sites(p, cs, n_draws, rng):
    """``n_draws`` posterior draws, pooled over chains and thinned evenly."""
    from qsp_inference.vpop.fit import site_spec
    names = [n for n, _, _ in site_spec(p.prior)]
    pooled = {n: np.concatenate([np.asarray(c[n], float) for c in cs])
              for n in names if n in cs[0].files}
    total = len(next(iter(pooled.values())))
    ix = np.linspace(0, total - 1, min(n_draws, total)).astype(int)
    return [{k: v[i] for k, v in pooled.items()} for i in ix], total


def _replicate(p, site_draws, obs, rng, chunk=25):
    """``(S, R)`` tau and one T_rep per draw, drawn with V_B's own Cholesky."""
    sizes = [len(np.asarray(y, float)) for y in p.observed]
    taus = tau_draws(p, site_draws, chunk=chunk)
    reps = np.empty_like(taus)
    for s, t in enumerate(taus):
        # eq:post is a normal per block, so the replicate is tau + L z with L
        # the block's own Cholesky. Blockwise, because V is not diagonal.
        off = 0
        for k, L in zip(sizes, p.cov.chol):
            L = np.asarray(L, float)
            reps[s, off:off + k] = t[off:off + k] + L @ rng.standard_normal(k)
            off += k
    return taus, reps


def _report(name, tau, rep, obs, labels, stat):
    p_val = (rep >= obs[None, :]).mean(axis=0)
    lo, hi = np.percentile(rep, [5, 95], axis=0)
    inside = (obs >= lo) & (obs <= hi)
    print("\n  ######## %s predictive, %d draws, %d rows" % (name, len(rep), len(obs)))
    print("    rows inside the 90%% interval: %d of %d (%.0f%%), nominal 90%%"
          % (int(inside.sum()), len(obs), 100.0 * inside.mean()))
    # Uniformity is the calibration statement. Report the tails and the middle
    # separately: they fail for opposite reasons.
    ext = (p_val < 0.05) | (p_val > 0.95)
    mid = (p_val > 0.4) & (p_val < 0.6)
    print("    p-values: %d extreme (<0.05 or >0.95, expect %.0f), "
          "%d in [0.4, 0.6] (expect %.0f)"
          % (int(ext.sum()), 0.10 * len(obs), int(mid.sum()), 0.20 * len(obs)))
    print("    tau spread / predictive spread, median %.2f  "
          "(near 0 = V dominates and the row cannot discriminate)"
          % float(np.median(tau.std(axis=0) / np.maximum(rep.std(axis=0), 1e-12))))
    return p_val, lo, hi


def _plot(out, obs, labels, stat, r_post, r_pri, p_post, p_pri):
    """Four panels, each answering a question the numbers answer separately."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n = len(obs)
    fig, ax = plt.subplots(2, 2, figsize=(14.5, 10.5))
    C_PO, C_PR = "#1a5fb4", "#b0b0b0"

    # A. coverage against nominal. The diagonal is what calibration means, and
    # it is the whole curve rather than the single 90% number.
    q = np.linspace(0.02, 0.98, 49)
    for rep, c, lab in ((r_post, C_PO, "posterior"), (r_pri, C_PR, "prior")):
        cov = []
        for t in q:
            lo, hi = np.percentile(rep, [50 * (1 - t), 50 * (1 + t)], axis=0)
            cov.append(float(((obs >= lo) & (obs <= hi)).mean()))
        ax[0, 0].plot(q, cov, color=c, lw=1.8, label=lab)
    ax[0, 0].plot([0, 1], [0, 1], color="0.3", lw=1, ls="--", label="nominal")
    ax[0, 0].set_xlabel("nominal central interval")
    ax[0, 0].set_ylabel("rows covered")
    ax[0, 0].set_title("A. coverage, %d rows" % n)
    ax[0, 0].legend(fontsize=8)

    # B. the p-values themselves. Uniform is the null; a pile at the ends is a
    # row the model cannot make, a pile in the middle is V too wide to tell.
    bins = np.linspace(0, 1, 21)
    ax[0, 1].hist(p_pri, bins=bins, histtype="stepfilled", color=C_PR,
                  alpha=0.55, label="prior")
    ax[0, 1].hist(p_post, bins=bins, histtype="step", lw=1.9, color=C_PO,
                  label="posterior")
    ax[0, 1].axhline(n / 20.0, color="0.3", lw=1, ls="--", label="uniform")
    ax[0, 1].set_xlabel("posterior predictive p-value")
    ax[0, 1].set_ylabel("rows")
    ax[0, 1].set_title("B. p-values")
    ax[0, 1].legend(fontsize=8)

    # C. PIT ECDF against uniform, with a DKW simultaneous 95% band. Reads the
    # same evidence as B without the binning choice.
    eps = np.sqrt(np.log(2 / 0.05) / (2.0 * n))
    g = np.linspace(0, 1, 400)
    for pv, c, lab in ((p_post, C_PO, "posterior"), (p_pri, C_PR, "prior")):
        e = np.searchsorted(np.sort(pv), g, side="right") / n
        ax[1, 0].plot(g, e - g, color=c, lw=1.8, label=lab)
    ax[1, 0].fill_between(g, -eps, eps, color="0.85", zorder=0,
                          label="95% simultaneous (DKW)")
    ax[1, 0].axhline(0, color="0.3", lw=1)
    ax[1, 0].set_xlabel("p")
    ax[1, 0].set_ylabel("ECDF(p) - p")
    ax[1, 0].set_title("C. PIT calibration")
    ax[1, 0].legend(fontsize=8)

    # D. per row, where the datum sits in its own predictive, in sd. One axis
    # for 122 rows on incompatible scales only works standardised.
    zs = (obs - r_post.mean(axis=0)) / np.maximum(r_post.std(axis=0), 1e-12)
    order = np.argsort(zs)
    kinds = sorted(set(stat))
    cmap = plt.get_cmap("tab10")
    col = {k: cmap(i % 10) for i, k in enumerate(kinds)}
    for k in kinds:
        m = np.array([stat[i] == k for i in order])
        ax[1, 1].scatter(np.arange(n)[m], zs[order][m], s=13,
                         color=col[k], label=k)
    for t in (-1.96, 1.96):
        ax[1, 1].axhline(t, color="0.5", lw=0.9, ls=":")
    ax[1, 1].axhline(0, color="0.3", lw=1)
    ax[1, 1].set_xlabel("rows, sorted")
    ax[1, 1].set_ylabel("(observed - predictive mean) / predictive sd")
    ax[1, 1].set_title("D. standardised residual, by statistic")
    ax[1, 1].legend(fontsize=8, ncol=2)

    for a in ax.ravel():
        for sp in ("top", "right"):
            a.spines[sp].set_visible(False)
    fig.suptitle("posterior predictive check, %d rows, %d posterior draws"
                 % (n, len(r_post)), fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(out, dpi=130)
    print("  wrote %s" % out)


def run(p, fit, n_draws, top, plot=None):
    cs = [np.load(q, allow_pickle=True)
          for q in sorted(glob.glob(str(fit / "chain_*.npz")))]
    if not cs:
        raise SystemExit("no chains in %s" % fit)
    obs = np.concatenate([np.asarray(y, float) for y in p.observed])
    labels = [str(x) for x in p.labels]
    stat = [str(s) for s in p.stat]
    rng = np.random.default_rng(0)

    post, total = _draw_sites(p, cs, n_draws, rng)
    print("  %d chains, %d pooled draws, thinned to %d" % (len(cs), total, len(post)))
    t_post, r_post = _replicate(p, post, obs, rng)
    p_post, lo, hi = _report("posterior", t_post, r_post, obs, labels, stat)

    print("\n  drawing the prior predictive on the same rows")
    pri = prior_draws(p, min(n_draws, 200))
    t_pri, r_pri = _replicate(p, pri, obs, rng)
    p_pri, plo, phi_ = _report("prior", t_pri, r_pri, obs, labels, stat)

    print("\n  ######## the %d rows the posterior predicts worst" % top)
    print("  %-46s %9s %9s %9s %7s %7s"
          % ("row", "observed", "pp 5%", "pp 95%", "p", "p prior"))
    for i in np.argsort(-np.abs(p_post - 0.5))[:top]:
        print("  %-46s %9.4g %9.4g %9.4g %7.3f %7.3f"
              % (labels[i][:46], obs[i], lo[i], hi[i], p_post[i], p_pri[i]))

    # A row the corpus never moved is a row the fit did not use, whatever its z.
    moved = np.abs(p_post - p_pri)
    print("\n  ######## the %d rows the corpus moved most, prior -> posterior" % top)
    print("  %-46s %7s %7s %9s" % ("row", "p prior", "p post", "|change|"))
    for i in np.argsort(-moved)[:top]:
        print("  %-46s %7.3f %7.3f %9.3f"
              % (labels[i][:46], p_pri[i], p_post[i], moved[i]))

    if plot is not None:
        np.savez_compressed(str(plot) + ".npz", obs=obs, rep_post=r_post,
                            rep_pri=r_pri, tau_post=t_post, tau_pri=t_pri,
                            p_post=p_post, p_pri=p_pri,
                            labels=np.array(labels, dtype=object),
                            stat=np.array(stat, dtype=object))
        _plot(plot, obs, labels, stat, r_post, r_pri, p_post, p_pri)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fit", default="levels_08e_122")
    ap.add_argument("--mu-basis", default="basis_w_k16_122.npz")
    ap.add_argument("--draws", type=int, default=300)
    ap.add_argument("--n-cloud", type=int, default=250)
    ap.add_argument("--top", type=int, default=15)
    ap.add_argument("--plot", default=None,
                    help="write the figure here, and the draws beside it as "
                         ".npz so the panels can be redrawn without refitting")
    # A gated fit has to be read through a gated build: tau weights itself off
    # mech.w_fn, so without these the rows would be the unweighted ones and the
    # check would be against a model the chains were not sampled from.
    # A pinned fit has no a, b_free or log_R sites, so a build that
    # expects them cannot rebuild phi from its chains at all. Same
    # class of mismatch as --eligibility: the latent space has to be
    # the one the sampler wrote.
    ap.add_argument("--pinned", action="store_true")
    ap.add_argument("--eligibility", action="store_true")
    ap.add_argument("--gate", type=Path, default=None)
    a = ap.parse_args()
    kw = dict(pinned=a.pinned, fix_s=True, fix_omega=("initial_tumour_diameter",),
              mu_basis=probe.VPOP / a.mu_basis,
              eligibility=a.eligibility, gate=a.gate)
    fit = probe.VPOP / a.fit
    print("######## smoke, n_cloud=%d" % probe.SMOKE_CLOUD)
    try:
        run(probe.load(n_cloud=probe.SMOKE_CLOUD, **kw), fit, 8, 3)
    except Exception as exc:
        raise SystemExit("smoke pass failed at n_cloud=%d: %s: %s"
                         % (probe.SMOKE_CLOUD, type(exc).__name__, exc))
    print("\n######## real, n_cloud=%d" % a.n_cloud)
    out = None if a.plot is None else (probe.VPOP / a.plot)
    run(probe.load(n_cloud=a.n_cloud, **kw), fit, a.draws, a.top, out)


if __name__ == "__main__":
    main()
