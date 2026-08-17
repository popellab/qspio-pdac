"""Two fits on one axis, per parameter. What one configuration did to the other.

``marginals.py`` and ``widths.py`` each read a fit against its own prior. This
reads two fits against EACH OTHER, which is the question a paired run asks:
wnfull_diam against wnfull_none is what eq:elig did, pindisc_* against
wnfull_diam is what eq:disc was absorbing.

Ranking is separation, ``|mean_A - mean_B|`` over the pooled posterior sd, so it
finds coordinates the two fits disagree about rather than coordinates either one
moved from its prior. Those are different sets: a parameter both fits pull hard
and identically is not evidence about the difference between them.

The first panel is the whole distribution of that separation, because the tail
is only readable against it. A handful of coordinates past 1 sd with a median
near 0 is a local effect; a median near 1 is a different posterior.

    python compare.py wnfull_diam wnfull_none --site mu --top 11
    python compare.py pindisc_pinned wnfull_diam --site omega

Paths are relative to VPOP_DIR, or absolute. Chains are truncated to the
shortest, which walnuts makes ordinary.
"""
import argparse
from pathlib import Path

import numpy as np

import probe


def _load(fit_dir: Path, site: str):
    ps = sorted(fit_dir.glob("chain_*.npz"))
    if not ps:
        raise SystemExit("%s: no chain_*.npz" % fit_dir)
    cs = [np.load(q, allow_pickle=True) for q in ps]
    if site not in cs[0].files:
        raise SystemExit("%s carries no site %r; it has %s"
                         % (fit_dir, site, sorted(cs[0].files)))
    n = min(len(np.asarray(c[site])) for c in cs)
    x = np.concatenate([np.asarray(c[site], float)[:n] for c in cs])
    x = x.reshape(x.shape[0], -1)
    names = ([str(v) for v in np.asarray(cs[0]["param_names"])]
             if "param_names" in cs[0].files else None)
    if names is None or len(names) != x.shape[1]:
        names = ["%s[%d]" % (site, i) for i in range(x.shape[1])]
    return x, names, len(ps), n


def run(a_dir: Path, b_dir: Path, site: str, top: int, out: Path | None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    A, names, na, da = _load(a_dir, site)
    B, nb_names, nb, db = _load(b_dir, site)
    if A.shape[1] != B.shape[1]:
        raise SystemExit(
            "%s has %d coordinates at %r and %s has %d. These are not the same "
            "model and the per-parameter comparison below would be aligning "
            "different quantities."
            % (a_dir.name, A.shape[1], site, b_dir.name, B.shape[1]))
    if names != nb_names:
        raise SystemExit(
            "the two fits disagree about parameter names at %r, so position i "
            "is not the same parameter in both" % site)

    ma, mb = A.mean(0), B.mean(0)
    # Pooled, so a coordinate one fit collapsed does not divide by a width the
    # other never had.
    sp = np.sqrt(0.5 * (A.var(0) + B.var(0)))
    live = sp > 0
    sep = np.zeros_like(ma)
    sep[live] = np.abs(ma - mb)[live] / sp[live]
    order = [i for i in np.argsort(-sep) if live[i]][:top]

    print("\n=== %s vs %s, site %s ===" % (a_dir.name, b_dir.name, site))
    print("    %s: %d chains x %d draws   |   %s: %d chains x %d draws"
          % (a_dir.name, na, da, b_dir.name, nb, db))
    print("    separation |mean A - mean B| / pooled sd, over %d live coordinates:"
          % int(live.sum()))
    print("      median %.3f   p90 %.3f   max %.3f   past 1 sd: %d   past 2: %d"
          % (np.median(sep[live]), np.percentile(sep[live], 90), sep.max(),
             int((sep > 1).sum()), int((sep > 2).sum())))
    print("    %-34s %9s %11s %11s" % ("parameter", "sep (sd)", a_dir.name[:11],
                                       b_dir.name[:11]))
    for i in order:
        print("    %-34s %9.2f %11.4g %11.4g" % (names[i][:34], sep[i], ma[i], mb[i]))

    ncol = 3
    nrow = int(np.ceil((len(order) + 1) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 2.6 * nrow))
    axes = np.atleast_1d(axes).ravel()

    ax = axes[0]
    ax.hist(sep[live], bins=45, color="tab:purple", alpha=0.85)
    ax.axvline(1.0, color="k", lw=1.0, ls="--")
    ax.set_title("separation, all %d live coordinates\nmedian %.2f, past 1 sd: %d"
                 % (int(live.sum()), np.median(sep[live]), int((sep > 1).sum())),
                 fontsize=7.5, loc="left")
    ax.set_xlabel("|mean A - mean B| / pooled sd", fontsize=7)
    ax.tick_params(labelsize=7)

    for ax, i in zip(axes[1:], order):
        lo = min(A[:, i].min(), B[:, i].min())
        hi = max(A[:, i].max(), B[:, i].max())
        bins = np.linspace(lo, hi, 55)
        ax.hist(A[:, i], bins=bins, color="tab:blue", alpha=0.45, label=a_dir.name)
        ax.hist(B[:, i], bins=bins, histtype="step", lw=1.7, color="tab:orange",
                label=b_dir.name)
        ax.set_title("%s\nseparation %.2f sd" % (names[i][:32], sep[i]),
                     fontsize=7.5, loc="left")
        ax.tick_params(labelsize=7)
        ax.set_yticks([])
    for ax in axes[len(order) + 1:]:
        ax.axis("off")
    axes[1].legend(fontsize=6.5, loc="upper right", framealpha=0.9)
    fig.suptitle("%s  vs  %s   --   site %s, ranked by disagreement"
                 % (a_dir.name, b_dir.name, site), fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    if out is None:
        out = a_dir / ("compare_%s_%s.png" % (b_dir.name, site))
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=140)
    print("    wrote %s" % out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fit_a")
    ap.add_argument("fit_b")
    ap.add_argument("--site", default="mu")
    ap.add_argument("--top", type=int, default=11)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    pa, pb = Path(a.fit_a), Path(a.fit_b)
    run(pa if pa.is_absolute() else probe.VPOP / a.fit_a,
        pb if pb.is_absolute() else probe.VPOP / a.fit_b,
        a.site, a.top, None if a.out is None else Path(a.out))


if __name__ == "__main__":
    main()
