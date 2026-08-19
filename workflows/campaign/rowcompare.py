"""Two fits' posterior predictives on the same readouts, from saved ppc runs.

The parameter-space companion is ``compare.py``. This one asks the question a
reader of the corpus cares about: not "did the coefficient move" but "did the
prediction of this printed number move, and did it move toward the source or
away". A configuration can shift many parameters and predict the same rows, and
that is a different finding from one that changes what the model says.

Ranking is separation in units of the pooled predictive sd. The sign convention
on ``closer`` is fixed and worth reading off: positive means A sits nearer the
observed value than B does, in A's own predictive sd.

Recomputes nothing -- ``ppc.py --plot`` writes its draws beside the figure.

    python rowcompare.py ppc_wnfull_diam.png.npz ppc_wnfull_none.png.npz --top 12

Paths are relative to VPOP_DIR, or absolute.
"""
import argparse
from pathlib import Path

import numpy as np

import probe


def _load(p: Path):
    d = np.load(p, allow_pickle=True)
    return (np.asarray(d["rep_post"], float), np.asarray(d["obs"], float),
            [str(x) for x in d["labels"]], [str(x) for x in d["stat"]])


def run(pa: Path, pb: Path, top: int, out: Path | None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    A, obs_a, lab, stat = _load(pa)
    B, obs_b, lab_b, _ = _load(pb)
    if lab != lab_b:
        raise SystemExit(
            "the two ppc files are over different rows (%d vs %d), so row i is "
            "not the same readout in both" % (len(lab), len(lab_b)))
    if not np.allclose(obs_a, obs_b):
        raise SystemExit("the two ppc files disagree about the observed values")

    ma, mb = A.mean(0), B.mean(0)
    sa, sb = A.std(0), B.std(0)
    sp = np.sqrt(0.5 * (sa ** 2 + sb ** 2))
    live = sp > 0
    sep = np.zeros_like(ma)
    sep[live] = np.abs(ma - mb)[live] / sp[live]
    # Positive: A is nearer the observed value than B, in A's own predictive sd.
    closer = np.zeros_like(ma)
    ok = sa > 0
    closer[ok] = (np.abs(mb - obs_a) - np.abs(ma - obs_a))[ok] / sa[ok]
    order = [i for i in np.argsort(-sep) if live[i]][:top]

    na, nb = pa.name.replace(".png.npz", ""), pb.name.replace(".png.npz", "")
    print("\n=== %s vs %s, %d rows ===" % (na, nb, len(lab)))
    print("    separation over %d live rows: median %.3f  p90 %.3f  max %.3f"
          % (int(live.sum()), np.median(sep[live]),
             np.percentile(sep[live], 90), sep.max()))
    print("    A nearer the source on %d of %d rows; mean gain %+.3f A-sd"
          % (int((closer > 0).sum()), closer.size, closer[ok].mean()))
    print("    predictive width A/B: median %.3f" % np.median(sa[ok] / sb[ok]))
    print("    %-44s %6s %9s %9s" % ("row", "stat", "sep (sd)", "closer"))
    for i in order:
        print("    %-44s %6s %9.2f %+9.2f"
              % (lab[i][:44], stat[i], sep[i], closer[i]))

    ncol = 3
    nrow = int(np.ceil((len(order) + 1) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.4 * ncol, 2.7 * nrow))
    axes = np.atleast_1d(axes).ravel()

    ax = axes[0]
    ax.hist(closer[ok], bins=45, color="tab:purple", alpha=0.85)
    ax.axvline(0.0, color="k", lw=1.0, ls="--")
    ax.set_title("does A predict the source better?\n%d of %d rows positive, "
                 "mean %+.3f sd"
                 % (int((closer > 0).sum()), closer.size, closer[ok].mean()),
                 fontsize=7.5, loc="left")
    ax.set_xlabel("(|B - obs| - |A - obs|) / sd A", fontsize=7)
    ax.tick_params(labelsize=7)

    for ax, i in zip(axes[1:], order):
        lo = min(A[:, i].min(), B[:, i].min(), obs_a[i])
        hi = max(A[:, i].max(), B[:, i].max(), obs_a[i])
        pad = 0.05 * (hi - lo + 1e-12)
        bins = np.linspace(lo - pad, hi + pad, 50)
        ax.hist(A[:, i], bins=bins, color="tab:blue", alpha=0.45, label=na)
        ax.hist(B[:, i], bins=bins, histtype="step", lw=1.7, color="tab:orange",
                label=nb)
        ax.axvline(obs_a[i], color="crimson", lw=1.8, label="observed")
        ax.set_title("%s\n%s   sep %.2f sd   closer %+.2f"
                     % (lab[i][:40], stat[i], sep[i], closer[i]),
                     fontsize=7, loc="left")
        ax.tick_params(labelsize=7)
        ax.set_yticks([])
    for ax in axes[len(order) + 1:]:
        ax.axis("off")
    axes[1].legend(fontsize=6.5, loc="upper right", framealpha=0.9)
    fig.suptitle("%s  vs  %s   --   posterior predictive per readout" % (na, nb),
                 fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    if out is None:
        out = pa.parent / ("rowcompare_%s_%s.png" % (na, nb))
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=140)
    print("    wrote %s" % out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("npz_a")
    ap.add_argument("npz_b")
    ap.add_argument("--top", type=int, default=11)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    pa, pb = Path(a.npz_a), Path(a.npz_b)
    run(pa if pa.is_absolute() else probe.VPOP / a.npz_a,
        pb if pb.is_absolute() else probe.VPOP / a.npz_b,
        a.top, None if a.out is None else Path(a.out))


if __name__ == "__main__":
    main()
