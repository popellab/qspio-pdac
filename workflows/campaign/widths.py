"""Prior against posterior population width, per parameter. The VPop's spread.

The centres' figure is ``marginals.py``; this is its counterpart on ``omega``,
and the two answer different questions. A narrow posterior on ``mu`` says the
corpus located the median patient. Only ``omega`` says how far virtual patients
sit from each other, and eq:vpop draws them from it.

Under ``fix_s`` eq:omegaassumed reduces to ``omega_j = omega_0_j exp(u_j - ubar)``
with ``u ~ N(0, tau_u)``, so both sides are available from the stored draws: the
posterior is ``omega`` itself and the prior is that map applied to fresh ``u``.
The identity is asserted against the stored ``u_free`` rather than assumed, so a
fit built some other way fails here instead of being compared against a prior
that is not its own.

The statistic on each panel is the pooling factor population_model names,
``1 - sd(u_j)/tau_u``: near 0 means the corpus said nothing about that width and
the posterior spread is the prior's. It is the honest headline for a VPop, and
it is not what a narrow ``mu`` posterior implies.

``--tau-u`` must be the value the FIT used. vpop_config.yaml can override the
module constant, and dividing by the wrong one prints a pooling factor against a
tau nobody sampled (vpop_fit.py:1948).

    python widths.py wnfull_diam --tau-u 0.30 --top 11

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
    need = ("omega", "u_free", "prior_omega_0")
    missing = [k for k in need if k not in cs[0].files]
    if missing:
        raise SystemExit(
            "%s carries no %s. This reads a fix_omega + fix_s fit written by a "
            "build that stores its prior." % (fit_dir, ", ".join(missing)))
    n = min(len(np.asarray(c["omega"])) for c in cs)
    om = np.concatenate([np.asarray(c["omega"], float)[:n] for c in cs])
    u = np.concatenate([np.asarray(c["u_free"], float)[:n] for c in cs])
    names = ([str(x) for x in np.asarray(cs[0]["param_names"])]
             if "param_names" in cs[0].files
             else ["omega[%d]" % i for i in range(om.shape[1])])
    return om, u, np.asarray(cs[0]["prior_omega_0"], float), names, len(ps), n


def _free(om, u):
    """The coordinates u acts on, identified by which widths actually move.

    A held width comes back as omega_0 through float arithmetic, not bit for
    bit: on the pdac fits it carries a spread around 1e-14. The threshold is
    relative and far below any real width, so it separates the held one without
    a name and without trusting an exact zero.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = np.nanstd(np.log(np.maximum(om, 1e-300)), axis=0)
    moves = rel > 1e-10
    if int(moves.sum()) != u.shape[1]:
        raise SystemExit(
            "%d widths move but u_free has %d entries; this fit's omega is not "
            "omega_0 exp(u - ubar) on the moving set"
            % (int(moves.sum()), u.shape[1]))
    return moves


def run(fit_dir: Path, tau_u: float, top: int, out: Path | None, seed: int):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    om, u, om0, names, n_ch, n_dr = _load(fit_dir)
    free = _free(om, u)
    lhs = np.log(om[:, free] / om0[free])
    rhs = u - u.mean(1, keepdims=True)
    err = np.abs(lhs - rhs).max()
    if err > 1e-8:
        raise SystemExit(
            "omega is not omega_0 exp(u - ubar) (max error %.3g). Either s is "
            "free in this fit or the width map changed; the prior drawn below "
            "would not be this fit's." % err)

    rng = np.random.default_rng(seed)
    up = rng.normal(0.0, tau_u, size=u.shape)
    prior = om0[free] * np.exp(up - up.mean(1, keepdims=True))
    post = om[:, free]
    fn = [n for n, f in zip(names, free) if f]

    pool = 1.0 - u.std(0) / tau_u
    order = np.argsort(-pool)[:top]

    print("\n=== %s, %d chains x %d draws, %d free widths, tau_u %.3g ==="
          % (fit_dir.name, n_ch, n_dr, int(free.sum()), tau_u))
    print("    omega = omega_0 exp(u - ubar) holds to %.1e" % err)
    print("    pooling 1 - sd(u)/tau_u:  median %.3f  p90 %.3f  max %.3f"
          % (np.median(pool), np.percentile(pool, 90), pool.max()))
    print("    past 0.2: %d of %d widths. Near 0 is the corpus saying nothing."
          % (int((pool > 0.2).sum()), pool.size))
    print("    %-34s %9s %9s %9s" % ("parameter", "pooling", "med w/w0", "sd(u)"))
    for i in order:
        print("    %-34s %9.3f %9.3f %9.3f"
              % (fn[i][:34], pool[i], np.median(post[:, i] / om0[free][i]),
                 u[:, i].std()))

    ncol = 3
    nrow = int(np.ceil((len(order) + 1) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 2.6 * nrow))
    axes = np.atleast_1d(axes).ravel()

    ax = axes[0]
    ax.hist(pool, bins=40, color="tab:purple", alpha=0.85)
    ax.axvline(0.0, color="k", lw=1.0, ls="--")
    ax.set_title("pooling factor, all %d free widths\nmedian %.3f, past 0.2: %d"
                 % (pool.size, np.median(pool), int((pool > 0.2).sum())),
                 fontsize=7.5, loc="left")
    ax.set_xlabel(r"$1 - \mathrm{sd}(u_j)/\tau_u$", fontsize=7)
    ax.tick_params(labelsize=7)

    for ax, i in zip(axes[1:], order):
        rp, rq = prior[:, i] / om0[free][i], post[:, i] / om0[free][i]
        lo, hi = min(rp.min(), rq.min()), max(rp.max(), rq.max())
        bins = np.linspace(lo, hi, 50)
        ax.hist(rp, bins=bins, color="0.78", label="prior")
        ax.hist(rq, bins=bins, histtype="step", lw=1.6, color="tab:red",
                label="posterior")
        ax.axvline(1.0, color="k", lw=0.8, ls="--")
        ax.set_title("%s\npooling %.3f   median %.2fx prior width"
                     % (fn[i][:32], pool[i], np.median(rq)),
                     fontsize=7.5, loc="left")
        ax.set_xlabel(r"$\omega_j/\omega_{0,j}$", fontsize=7)
        ax.tick_params(labelsize=7)
        ax.set_yticks([])
    for ax in axes[len(order) + 1:]:
        ax.axis("off")
    axes[1].legend(fontsize=6.5, loc="upper right", framealpha=0.9)
    fig.suptitle("%s  --  population widths, the widths the corpus moved most"
                 % fit_dir.name, fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    if out is None:
        out = fit_dir / "widths_omega.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=140)
    print("    wrote %s" % out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fits", nargs="+")
    ap.add_argument("--tau-u", type=float, required=True,
                    help="the value the FIT used, not the module default")
    ap.add_argument("--top", type=int, default=11)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    for f in a.fits:
        p = Path(f)
        run(p if p.is_absolute() else probe.VPOP / f, a.tau_u, a.top,
            None if a.out is None else Path(a.out), a.seed)


if __name__ == "__main__":
    main()
