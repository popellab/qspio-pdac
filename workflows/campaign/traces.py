"""Chain traces for the coordinates that are worst and the ones that are not.

R-hat says a coordinate disagrees; it does not say how. A trace separates the
cases that call for different fixes: chains on parallel plateaus are exploring
different basins, a chain drifting through the window has not finished warming
up, and one chain flat while the others move is a stuck chain rather than a hard
posterior.

Coordinates are chosen by R-hat, not by name, and the best few are drawn
alongside the worst so the panel carries its own control: a fit where the good
traces look no better than the bad ones is failing everywhere, which reads very
differently from a fit with a handful of bad coordinates.

    python traces.py wnfull_diam --site mu --top 6

Paths are relative to VPOP_DIR, or absolute. Reads any chain directory carrying
the sites, whether it came from vpop_fit or from alt_sampler.
"""
import argparse
from pathlib import Path

import numpy as np

import probe


def _load(fit_dir: Path):
    ps = sorted(fit_dir.glob("chain_*.npz"))
    if len(ps) < 2:
        raise SystemExit("%s: need at least 2 chains, found %d" % (fit_dir, len(ps)))
    cs = [np.load(q, allow_pickle=True) for q in ps]
    n = min(len(np.asarray(c[list(c.files)[0]])) for c in cs)
    return cs, n


def _names(cs, site, width):
    """Parameter names if the writer left any, else positional labels."""
    if "param_names" in cs[0].files:
        nm = [str(x) for x in np.asarray(cs[0]["param_names"])]
        if len(nm) == width:
            return nm
    return ["%s[%d]" % (site, i) for i in range(width)]


def run(fit_dir: Path, site: str, top: int, out: Path | None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from numpyro.diagnostics import effective_sample_size, split_gelman_rubin

    cs, n_draws = _load(fit_dir)
    if site not in cs[0].files:
        raise SystemExit("%s carries no site %r; it has %s"
                         % (fit_dir, site, sorted(cs[0].files)))
    # Ragged chains are ordinary here: walnuts stops each one on its own.
    x = np.stack([np.asarray(c[site], float)[:n_draws] for c in cs])
    x = x.reshape(x.shape[0], x.shape[1], -1)
    rh = np.asarray(split_gelman_rubin(x), float).ravel()
    ne = np.asarray(effective_sample_size(x), float).ravel()
    names = _names(cs, site, x.shape[-1])

    order = np.argsort(-rh)
    worst = order[:top]
    best = order[-min(top, 3):][::-1]
    pick = list(worst) + list(best)
    kinds = ["worst"] * len(worst) + ["best"] * len(best)

    print("\n=== %s, site %s, %d chains x %d draws ==="
          % (fit_dir.name, site, x.shape[0], n_draws))
    print("    R-hat: median %.3f  max %.3f   |   past 1.01/1.05/1.10: %d/%d/%d of %d"
          % (np.median(rh), rh.max(), int((rh > 1.01).sum()),
             int((rh > 1.05).sum()), int((rh > 1.10).sum()), rh.size))
    for k, i in zip(kinds, pick):
        print("    %-5s %-38s R-hat %6.3f  n_eff %8.1f"
              % (k, names[i][:38], rh[i], ne[i]))

    rows = len(pick)
    fig, axes = plt.subplots(rows, 1, figsize=(11, 1.7 * rows), sharex=True)
    axes = np.atleast_1d(axes)
    for ax, k, i in zip(axes, kinds, pick):
        for c in range(x.shape[0]):
            ax.plot(x[c, :, i], lw=0.6, alpha=0.8)
        ax.set_ylabel(names[i][:26], fontsize=7)
        ax.tick_params(labelsize=7)
        ax.set_title("%s   R-hat %.3f   n_eff %.0f" % (k, rh[i], ne[i]),
                     fontsize=7, loc="left")
    axes[-1].set_xlabel("draw")
    fig.suptitle("%s  --  %s  (%d chains)" % (fit_dir.name, site, x.shape[0]),
                 fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    if out is None:
        out = fit_dir / ("traces_%s.png" % site)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=140)
    print("    wrote %s" % out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fits", nargs="+")
    ap.add_argument("--site", default="mu_c",
                    help="mu_c, mu, omega, a, b_free, u_free, log_R")
    ap.add_argument("--top", type=int, default=6)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    for f in a.fits:
        d = Path(f)
        run(d if d.is_absolute() else probe.VPOP / f, a.site, a.top,
            None if a.out is None else Path(a.out))


if __name__ == "__main__":
    main()
