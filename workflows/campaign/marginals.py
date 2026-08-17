"""Prior against posterior, per parameter, for the centres the corpus moved most.

The comparison has one trap in it. A ``mu_basis`` fit samples ``c`` and reports
``mu = mu_0 + L_sigma_1 B c`` (fit.py:576), which holds the complement of the
span at zero. Read against the full stage-1 prior, every one of the 271
coordinates would look narrowed, and 255 of those directions were never sampled
-- the narrowing would be the basis, not the corpus. So the reference here is the
prior RESTRICTED TO THE SAME SPAN: ``c ~ N(0, I_k)`` pushed through the same map.
The full prior marginal is drawn too, as a thin line, because the gap between the
two is worth seeing: it is what the basis asserts rather than fits.

``M = L_sigma_1 B`` is recovered from the draws by least squares rather than
rebuilt, since ``mu`` is exactly affine in ``mu_c``. The residual is asserted at
machine precision, so a fit whose ``mu`` is not this map fails loudly instead of
being compared against a reference that does not apply to it.

Ranking is the Gaussian KL from the span prior to the posterior, which orders on
shift and narrowing together; either alone misses half of what identification
looks like.

    python marginals.py wnfull_diam --top 12
    python marginals.py wnfull_diam wnfull_none --top 12   # gated and its twin

Paths are relative to VPOP_DIR, or absolute.
"""
import argparse
from pathlib import Path

import numpy as np

import probe


def _load(fit_dir: Path):
    ps = sorted(fit_dir.glob("chain_*.npz"))
    if not ps:
        raise SystemExit("%s: no chain_*.npz" % fit_dir)
    cs = [np.load(q, allow_pickle=True) for q in ps]
    need = ("mu", "mu_c", "prior_mu_0")
    missing = [k for k in need if k not in cs[0].files]
    if missing:
        raise SystemExit(
            "%s carries no %s. Only a mu_basis fit written by a build that "
            "stores its prior can be read here." % (fit_dir, ", ".join(missing)))
    n = min(len(np.asarray(c["mu"])) for c in cs)
    mu = np.concatenate([np.asarray(c["mu"], float)[:n] for c in cs])
    mc = np.concatenate([np.asarray(c["mu_c"], float)[:n] for c in cs])
    d = dict(mu=mu, mu_c=mc,
             mu_0=np.asarray(cs[0]["prior_mu_0"], float),
             n_chains=len(ps), n_draws=n)
    d["sd_1"] = (np.asarray(cs[0]["prior_sd_1"], float)
                 if "prior_sd_1" in cs[0].files else None)
    d["names"] = ([str(x) for x in np.asarray(cs[0]["param_names"])]
                  if "param_names" in cs[0].files
                  else ["mu[%d]" % i for i in range(mu.shape[1])])
    return d


def _span_map(mu, mu_c, mu_0):
    """``M`` with ``mu = mu_0 + mu_c M``, checked rather than assumed."""
    Y = mu - mu_0
    M, _, rank, _ = np.linalg.lstsq(mu_c, Y, rcond=None)
    scale = max(np.abs(Y).max(), 1e-30)
    rel = np.abs(mu_c @ M - Y).max() / scale
    if rel > 1e-8:
        raise SystemExit(
            "mu is not affine in mu_c (relative residual %.3g). This fit does "
            "not report mu_0 + L_sigma_1 B c, so the span prior below would be "
            "the wrong reference." % rel)
    if rank < mu_c.shape[1]:
        raise SystemExit("mu_c is rank %d of %d columns; the span prior would "
                         "be degenerate" % (rank, mu_c.shape[1]))
    return M, rel


def _rank(post, prior):
    """Gaussian KL(posterior || span prior), per coordinate."""
    mq, sq = post.mean(0), post.std(0)
    mp, sp = prior.mean(0), prior.std(0)
    ok = sp > 0
    sp = np.where(ok, sp, 1.0)
    sq = np.maximum(sq, 1e-300)
    kl = np.log(sp / sq) + (sq ** 2 + (mq - mp) ** 2) / (2 * sp ** 2) - 0.5
    return np.where(ok, kl, 0.0), mq, sq, mp, sp


def run(fit_dir: Path, top: int, out: Path | None, seed: int):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    d = _load(fit_dir)
    M, rel = _span_map(d["mu"], d["mu_c"], d["mu_0"])
    rng = np.random.default_rng(seed)
    c = rng.standard_normal((d["mu"].shape[0], d["mu_c"].shape[1]))
    prior = d["mu_0"] + c @ M

    kl, mq, sq, mp, sp = _rank(d["mu"], prior)
    order = np.argsort(-kl)[:top]

    print("\n=== %s, %d chains x %d draws, span k=%d of %d parameters ==="
          % (fit_dir.name, d["n_chains"], d["n_draws"], d["mu_c"].shape[1],
             d["mu"].shape[1]))
    print("    mu is affine in mu_c to %.1e relative; span prior is exact" % rel)
    # The span sd is a fraction of the real prior sd, so a big shift in span sd
    # can still be a small move in the units anyone reasons about. Both are
    # printed because reading only the first overstates what the corpus did.
    print("    %-30s %6s %8s %8s %8s %8s"
          % ("parameter", "KL", "shift", "shift", "sd post", "sd span"))
    print("    %-30s %6s %8s %8s %8s %8s"
          % ("", "", "(span)", "(full)", "/sd span", "/sd full"))
    for i in order:
        if d["sd_1"] is not None and d["sd_1"][i] > 0:
            frac = sp[i] / d["sd_1"][i]
            full = "%8.2f" % frac
            sh_full = "%8.2f" % ((mq[i] - mp[i]) / d["sd_1"][i])
        else:
            full, sh_full = "     n/a", "     n/a"
        print("    %-30s %6.2f %8.2f %s %8.2f %s"
              % (d["names"][i][:30], kl[i], (mq[i] - mp[i]) / sp[i], sh_full,
                 sq[i] / sp[i], full))

    ncol = 3
    nrow = int(np.ceil(len(order) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.0 * ncol, 2.5 * nrow))
    axes = np.atleast_1d(axes).ravel()
    for ax, i in zip(axes, order):
        lo = min(prior[:, i].min(), d["mu"][:, i].min())
        hi = max(prior[:, i].max(), d["mu"][:, i].max())
        bins = np.linspace(lo, hi, 60)
        ax.hist(prior[:, i], bins=bins, color="0.75", label="prior (in span)")
        ax.hist(d["mu"][:, i], bins=bins, histtype="step", lw=1.6,
                color="tab:blue", label="posterior")
        if d["sd_1"] is not None and d["sd_1"][i] > 0:
            xs = np.linspace(lo, hi, 200)
            g = np.exp(-0.5 * ((xs - d["mu_0"][i]) / d["sd_1"][i]) ** 2)
            ax.plot(xs, g * ax.get_ylim()[1] * 0.9, color="0.35", lw=0.9,
                    ls=":", label="prior (full, unscaled)")
        ax.axvline(d["mu_0"][i], color="k", lw=0.8, ls="--")
        sh_full = ("   (%+.2f full sd)" % ((mq[i] - mp[i]) / d["sd_1"][i])
                   if d["sd_1"] is not None and d["sd_1"][i] > 0 else "")
        ax.set_title("%s\nshift %+.2f span sd%s   sd %.2fx"
                     % (d["names"][i][:32], (mq[i] - mp[i]) / sp[i], sh_full,
                        sq[i] / sp[i]), fontsize=7.5, loc="left")
        ax.tick_params(labelsize=7)
        ax.set_yticks([])
    for ax in axes[len(order):]:
        ax.axis("off")
    axes[0].legend(fontsize=6.5, loc="upper right", framealpha=0.9)
    fig.suptitle("%s  --  centres the corpus moved most  (dashed = prior centre)"
                 % fit_dir.name, fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    if out is None:
        out = fit_dir / "marginals_mu.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=140)
    print("    wrote %s" % out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fits", nargs="+")
    ap.add_argument("--top", type=int, default=12)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    for f in a.fits:
        p = Path(f)
        run(p if p.is_absolute() else probe.VPOP / f, a.top,
            None if a.out is None else Path(a.out), a.seed)


if __name__ == "__main__":
    main()
