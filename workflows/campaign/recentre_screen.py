"""Which parameters could move the corpus, and by how much, without a refit.

``basis_w_k16.npz`` carries ``A = d tau / d mu_raw``, ``(K, P)`` in the rows' own
units. Under eq:muprior ``mu_raw ~ N(0, I)``, so one unit of a column is one prior
sd of that parameter. That makes a re-centring proposal arithmetic rather than a
refit: moving parameter ``j`` by ``t`` prior sd predicts ``tau -> tau + t A[:, j]``,
and the whitened residual falls to ``z - t w_j`` with ``w_j = L^-1 A[:, j]``.

The step that helps most is then ``t* = <z, w>/<w, w>`` and the reduction it buys
is ``<z, w>^2/<w, w>``. So every one of the 271 parameters can be ranked by the
best it could possibly do, in seconds, and a proposal to move one of them is
scored against that ceiling instead of argued about.

Three things this is not. ``A`` is linearised at the plug-in, so a step of several
prior sd is outside where it is accurate and the reported reduction is an
optimistic bound. A single parameter is a rank-one move; the corpus is missed in
many directions at once and no single column will close it. And a reduction in
``sum z^2`` is not evidence that a change is biologically right, only that it is
reachable, which is exactly the half a modeller cannot get by hand.

    python recentre_screen.py --fit chains8_08e/map_off --chains 0 1 2
    python recentre_screen.py --fit chains8_08e/map_off --chains 0 1 2 \\
        --propose k_CD8_exh_death:+1.5 k_Treg_pro:-2
"""
import argparse
import fnmatch
import glob
from pathlib import Path

import numpy as np

import probe
from residuals import _groups, _phi_hat, _z


def whiten(p, M):
    """``L^-1 M`` block by block, so a column of A lands in the same space as z."""
    import jax.numpy as jnp
    from jax.scipy.linalg import solve_triangular

    out, at = [], 0
    for L in p.cov.chol:
        k = np.asarray(L).shape[0]
        out.append(np.asarray(solve_triangular(
            jnp.asarray(L), jnp.asarray(M[at:at + k]), lower=True), float))
        at += k
    return np.concatenate(out)


def screen(z, W, names, reach, groups, top):
    """Every parameter ranked by the most a single re-centring could buy."""
    num = W.T @ z                       # <z, w_j>
    den = (W ** 2).sum(axis=0)          # <w_j, w_j>
    ok = den > 1e-12
    gain = np.where(ok, num ** 2 / np.maximum(den, 1e-300), 0.0)
    step = np.where(ok, num / np.maximum(den, 1e-300), 0.0)

    total = float((z ** 2).sum())
    print("\n  sum z^2 = %.1f over %d rows. The best a single parameter can buy:"
          % (total, len(z)))
    print("  %-30s %9s %9s %9s %9s %9s"
          % ("parameter", "step sd", "drop", "left", "in basis", "fc drop"))
    for j in np.argsort(-gain)[:top]:
        m = groups["*_fc_*"]
        wj = W[:, j]
        d_fc = 0.0
        if m.any():
            n2, d2 = float(wj[m] @ z[m]), float((wj[m] ** 2).sum())
            # The same rank-one move, scored on the group alone at the step the
            # WHOLE corpus chose: a parameter that helps overall by wrecking the
            # fold changes has to be visible here.
            d_fc = 2 * step[j] * n2 - step[j] ** 2 * d2
        print("  %-30s %+9.2f %9.1f %9.1f %9.2f %+9.1f"
              % (names[j][:30], step[j], gain[j], total - gain[j],
                 reach[j], d_fc))
    return gain, step


def score(props, z, W, names, groups):
    """Named proposals, scored at the step the proposer asked for."""
    at = {n: j for j, n in enumerate(names)}
    print("\n  proposals, scored at the step asked for")
    print("  %-30s %9s %9s %9s %9s"
          % ("parameter:step", "drop", "left", "fc drop", "best step"))
    total = float((z ** 2).sum())
    for spec in props:
        name, _, t = spec.rpartition(":")
        if name not in at:
            print("  %-30s  not one of the %d parameters" % (spec[:30], len(names)))
            continue
        j, t = at[name], float(t)
        w = W[:, j]
        n2, d2 = float(w @ z), float((w ** 2).sum())
        drop = 2 * t * n2 - t ** 2 * d2
        m = groups["*_fc_*"]
        d_fc = (2 * t * float(w[m] @ z[m]) - t ** 2 * float((w[m] ** 2).sum())
                if m.any() else 0.0)
        print("  %-30s %+9.1f %9.1f %+9.1f %+9.2f"
              % (spec[:30], drop, total - drop, d_fc,
                 n2 / d2 if d2 > 1e-12 else np.nan))


def main(p, fit, keep, basis, props, top, group):
    cs = [np.load(q, allow_pickle=True)
          for q in sorted(glob.glob(str(fit / "chain_*.npz")))]
    if not cs:
        raise SystemExit("no chains in %s" % fit)
    keep = list(range(len(cs))) if not keep else keep
    print("%s: %d chains, using %s" % (fit.name, len(cs), keep))

    d = np.load(basis, allow_pickle=True)
    A = np.asarray(d["A"], float)
    names = [str(x) for x in np.asarray(d["param_names"])]
    B = np.asarray(d["B"], float)
    z = _z(p, _phi_hat(p.prior, cs, keep), p.observed)
    if A.shape[0] != len(z):
        raise SystemExit("A has %d rows and the corpus has %d"
                         % (A.shape[0], len(z)))

    # How much of e_j the basis can actually reach. A parameter outside the span
    # is one the fit cannot move at all, whatever the screen says it would buy.
    reach = np.linalg.norm(B, axis=1)
    W = whiten(p, A)

    tgt, _, _, _ = _groups(p)
    groups = {g: np.asarray([fnmatch.fnmatch(t, g) for t in tgt])
              for g in group}

    gain, step = screen(z, W, names, reach, groups, top)
    out_of_span = [names[j] for j in np.argsort(-gain)[:top] if reach[j] < 0.05]
    if out_of_span:
        print("\n  of the top %d, outside the basis the fit samples (reach < 0.05), "
              "so unreachable by this fit even in principle:\n    %s"
              % (top, ", ".join(out_of_span)))
    if props:
        score(props, z, W, names, groups)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--fit", required=True)
    ap.add_argument("--chains", nargs="*", type=int, default=())
    ap.add_argument("--basis", type=Path,
                    default=probe.VPOP / "basis_w_k16.npz")
    ap.add_argument("--propose", nargs="*", default=(),
                    help="name:step_in_prior_sd, e.g. k_CD8_exh_death:+1.5")
    ap.add_argument("--top", type=int, default=30)
    ap.add_argument("--group", nargs="*",
                    default=("*_fc_*", "treg_fraction_baseline*"))
    ap.add_argument("--fix-omega", nargs="*", default=("initial_tumour_diameter",))
    ap.add_argument("--n-cloud", type=int, default=250)
    a = ap.parse_args()
    kw = dict(pinned=False, fix_s=True, mu_basis=a.basis,
              fix_omega=tuple(a.fix_omega))
    args = (probe.VPOP / a.fit, list(a.chains), a.basis, tuple(a.propose),
            a.top, tuple(a.group))
    print("######## smoke, n_cloud=%d" % probe.SMOKE_CLOUD)
    try:
        main(probe.load(n_cloud=probe.SMOKE_CLOUD, **kw), *args)
    except Exception as exc:
        raise SystemExit("smoke pass failed at n_cloud=%d: %s: %s"
                         % (probe.SMOKE_CLOUD, type(exc).__name__, exc))
    print("\n######## real, n_cloud=%d" % a.n_cloud)
    main(probe.load(n_cloud=a.n_cloud, **kw), *args)
