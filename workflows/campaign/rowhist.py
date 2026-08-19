"""Prior against posterior predictive, per readout, from a saved ppc run.

``ppc.py`` writes its draws beside its figure, so this recomputes nothing: it
reads ``<plot>.npz`` and draws the two predictive distributions per row with the
observed value on top. What ``ppc.py`` shows in aggregate (coverage, PIT) this
shows one row at a time, which is what says WHICH readouts the corpus moved.

The band drawn is ``rep``, the replicated predictive -- tau plus the row's own
measurement noise -- because that is what the observed value is a draw from
under the model. ``tau`` is drawn as a tick so the split between "the model is
uncertain about the cohort statistic" and "the cohort is small" stays visible.

Ranking is by how far the posterior moved from the prior predictive, in prior
predictive sd. Rows the corpus said nothing about sit at zero.

    python rowhist.py ppc_wnfull_diam.png.npz --top 12
    python rowhist.py ppc_wnfull_diam.png.npz --stat sd se --top 9

Paths are relative to VPOP_DIR, or absolute.
"""
import argparse
from pathlib import Path

import numpy as np

import probe


def run(npz: Path, top: int, stats: tuple, out: Path | None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    d = np.load(npz, allow_pickle=True)
    obs = np.asarray(d["obs"], float)
    labels = [str(x) for x in d["labels"]]
    stat = [str(x) for x in d["stat"]]
    keep = np.array([(not stats) or (s in stats) for s in stat])
    if not keep.any():
        raise SystemExit("no rows with stat in %s; the file has %s"
                         % (list(stats), sorted(set(stat))))

    pri, post = np.asarray(d["rep_pri"], float), np.asarray(d["rep_post"], float)
    t_pri, t_post = np.asarray(d["tau_pri"], float), np.asarray(d["tau_post"], float)
    sd_pri = np.maximum(pri.std(0), 1e-300)
    moved = np.abs(post.mean(0) - pri.mean(0)) / sd_pri
    shrunk = post.std(0) / sd_pri

    order = [i for i in np.argsort(-moved) if keep[i]][:top]
    print("\n=== %s, %d rows, %d draws ===" % (npz.name, len(labels), pri.shape[0]))
    print("    %-44s %6s %8s %8s %8s"
          % ("row", "stat", "moved", "sd post", "obs z"))
    print("    %-44s %6s %8s %8s %8s"
          % ("", "", "(pri sd)", "/sd pri", "(post)"))
    for i in order:
        z = (obs[i] - post[:, i].mean()) / max(post[:, i].std(), 1e-300)
        print("    %-44s %6s %8.2f %8.2f %8.2f"
              % (labels[i][:44], stat[i], moved[i], shrunk[i], z))

    ncol = 3
    nrow = int(np.ceil(len(order) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 2.6 * nrow))
    axes = np.atleast_1d(axes).ravel()
    for ax, i in zip(axes, order):
        lo = min(pri[:, i].min(), post[:, i].min(), obs[i])
        hi = max(pri[:, i].max(), post[:, i].max(), obs[i])
        pad = 0.05 * (hi - lo + 1e-12)
        bins = np.linspace(lo - pad, hi + pad, 45)
        ax.hist(pri[:, i], bins=bins, color="0.78", label="prior predictive")
        ax.hist(post[:, i], bins=bins, histtype="step", lw=1.6,
                color="tab:blue", label="posterior predictive")
        y = ax.get_ylim()[1]
        ax.plot([t_post[:, i].mean()], [y * 0.06], marker="|", ms=11,
                color="tab:blue", label=r"$\tau$ (no meas. noise)")
        ax.axvline(obs[i], color="crimson", lw=1.8, label="observed")
        z = (obs[i] - post[:, i].mean()) / max(post[:, i].std(), 1e-300)
        ax.set_title("%s\n%s   moved %.2f pri sd   sd %.2fx   obs z %+.2f"
                     % (labels[i][:40], stat[i], moved[i], shrunk[i], z),
                     fontsize=7, loc="left")
        ax.tick_params(labelsize=7)
        ax.set_yticks([])
    for ax in axes[len(order):]:
        ax.axis("off")
    axes[0].legend(fontsize=6.5, loc="upper right", framealpha=0.9)
    fig.suptitle("%s  --  readouts the corpus moved most" % npz.name, fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    if out is None:
        out = npz.parent / (npz.name.replace(".png.npz", "") + "_rows.png")
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=140)
    print("    wrote %s" % out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("npz")
    ap.add_argument("--top", type=int, default=12)
    ap.add_argument("--stat", nargs="*", default=(),
                    help="restrict to these statistics, e.g. sd se")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    p = Path(a.npz)
    run(p if p.is_absolute() else probe.VPOP / a.npz, a.top, tuple(a.stat),
        None if a.out is None else Path(a.out))


if __name__ == "__main__":
    main()
