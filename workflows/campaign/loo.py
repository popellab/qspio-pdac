"""PSIS leave-one-out on the fitted corpus, by row or by block.

The posterior predictive check is in-sample: the rows it scores are the rows the
fit used. This is the held-out version, without refitting, by importance
reweighting the posterior against each unit's own likelihood.

``--unit rows`` is the default and conditions each row on its block-mates. That
is not a shortcut around V's structure, it is the question worth asking: given
the rest of the corpus, is this row predicted. ``--unit blocks`` holds a whole
cohort out, which is the cleaner factorisation and is hopeless on this corpus:
one block carries 53 of the 122 rows, so holding it out removes 43% of the
evidence at once and 16 of 23 blocks came back with Pareto k > 0.7.

Reports per unit: elpd_loo, the in-sample lppd it is measured against, p_loo as
their difference, and the Pareto k. k > 0.7 means the importance approximation
failed there and only a refit answers it -- reported, never silently smoothed
over.

    python loo.py --fit levels_08e_122 --mu-basis basis_w_k16_122.npz --draws 1000
"""
from __future__ import annotations

import argparse
import glob

from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular
from scipy.special import logsumexp

import probe
from taubatch import tau_draws

try:
    from arviz import psislw as _az_psislw
    HAVE_AZ = True
except Exception:
    HAVE_AZ = False


def _gpdfit(x):
    """Zhang and Stephens (2009) empirical Bayes fit, x sorted ascending."""
    prior_bs, prior_k = 3.0, 10.0
    n = len(x)
    m = 30 + int(n ** 0.5)
    b = 1.0 - np.sqrt(m / (np.arange(1, m + 1, dtype=float) - 0.5))
    b /= prior_bs * x[int(n / 4 + 0.5) - 1]
    b += 1.0 / x[-1]
    k = np.log1p(-b[:, None] * x).mean(axis=1)
    L = n * (np.log(-b / k) - k - 1.0)
    w = 1.0 / np.exp(L - L[:, None]).sum(axis=1)
    ok = w >= 10 * np.finfo(float).eps
    w, b = w[ok], b[ok]
    w /= w.sum()
    b_post = np.sum(b * w)
    k_post = np.log1p(-b_post * x).mean()
    sigma = -k_post / b_post
    k_post = (n * k_post + prior_k * 0.5) / (n + prior_k)
    return k_post, sigma


def _gpinv(p, k, sigma):
    if sigma <= 0:
        return np.full_like(p, np.nan)
    if abs(k) < 1e-8:
        return -np.log1p(-p) * sigma
    return np.expm1(-k * np.log1p(-p)) * sigma / k


def psislw(lw):
    """Pareto-smoothed log weights and the shape k. Vehtari et al."""
    S = len(lw)
    lw = lw - lw.max()
    cut = int(min(0.2 * S, 3.0 * np.sqrt(S)))
    if cut < 5:
        return lw - logsumexp(lw), np.inf
    order = np.argsort(lw)
    tail = order[-cut:]
    cutoff = lw[order[-cut - 1]]
    x = np.exp(lw[tail]) - np.exp(cutoff)
    srt = np.argsort(x)
    k, sigma = _gpdfit(x[srt])
    q = (np.arange(cut, dtype=float) + 0.5) / cut
    smoothed = np.log(_gpinv(q, k, sigma) + np.exp(cutoff))
    smoothed = np.minimum(smoothed, lw.max())
    out = lw.copy()
    out[tail[srt]] = smoothed
    return out - logsumexp(out), float(k)


def _row_loglik(p, taus):
    """``(S, R)`` log p(y_i | y_-i, phi_s), the within-block Gaussian conditional.

    Block-level LOO was unusable here: one block carries 53 of the 122 rows, so
    holding it out removes 43% of the corpus at once and no importance
    reweighting bridges that (16 of 23 blocks came back with Pareto k > 0.7).
    Conditioning a row on its block-mates is the smaller perturbation and is the
    question worth asking anyway -- given the rest of the corpus, is this row
    predicted.

    Via the precision matrix, since V does not move with phi and inverts once:
    with r = y - tau, the conditional residual is (P r)_i / P_ii and the
    conditional variance is 1 / P_ii. Checked against brute-force conditioning.
    """
    sizes = [len(np.asarray(y, float)) for y in p.observed]
    Ps, dPs = [], []
    for L in p.cov.chol:
        L = np.asarray(L, float)
        Vb = L @ L.T
        P = np.linalg.inv(Vb)
        Ps.append(P)
        dPs.append(np.diag(P).copy())
    out = np.empty((len(taus), sum(sizes)))
    for s, t in enumerate(taus):
        off = 0
        for y, P, dP, k in zip(p.observed, Ps, dPs, sizes):
            r = np.asarray(y, float) - t[off:off + k]
            Pr = P @ r
            out[s, off:off + k] = (0.5 * np.log(dP) - 0.5 * np.log(2 * np.pi)
                                   - 0.5 * Pr * Pr / dP)
            off += k
    return out


def _block_loglik(p, taus):
    """``(S, B)`` log p(T_B | phi_s), the constant included."""
    sizes = [len(np.asarray(y, float)) for y in p.observed]
    out = np.empty((len(taus), len(sizes)))
    for s, t in enumerate(taus):
        off = 0
        for j, (y, L, k) in enumerate(zip(p.observed, p.cov.chol, sizes)):
            L = np.asarray(L, float)
            r = np.asarray(y, float) - t[off:off + k]
            z = solve_triangular(L, r, lower=True)
            out[s, j] = (-0.5 * float(z @ z)
                         - float(np.log(np.diag(L)).sum())
                         - 0.5 * k * np.log(2 * np.pi))
            off += k
    return out


def run(p, fit, n_draws, top, unit="rows"):
    import jax.numpy as jnp

    from qsp_inference.vpop.fit import phi_from_sites, site_spec
    from qsp_inference.vpop.predict import tau_all

    cs = [np.load(q, allow_pickle=True)
          for q in sorted(glob.glob(str(fit / "chain_*.npz")))]
    if not cs:
        raise SystemExit("no chains in %s" % fit)
    names = [n for n, _, _ in site_spec(p.prior)]
    pooled = {n: np.concatenate([np.asarray(c[n], float) for c in cs])
              for n in names if n in cs[0].files}
    total = len(next(iter(pooled.values())))
    ix = np.linspace(0, total - 1, min(n_draws, total)).astype(int)
    print("  %d chains, %d pooled draws, thinned to %d" % (len(cs), total, len(ix)))

    q = p.problem
    taus = tau_draws(p, [{k: v[i] for k, v in pooled.items()} for i in ix])

    if unit == "rows":
        ll = _row_loglik(p, taus)
        labels = [str(x) for x in p.labels]
        sizes = [1] * ll.shape[1]
    else:
        ll = _block_loglik(p, taus)
        # the cohorts each plan carries, in the blocks' own order
        labels = [str(cid) for plan in q.plans for cid in plan.cohort_ids]
        sizes = [len(np.asarray(y, float)) for y in p.observed]
        if len(labels) != ll.shape[1]:
            labels = ["block %d (%d rows)" % (j, n) for j, n in enumerate(sizes)]
    S, B = ll.shape
    print("\n  unit = %s, %d units, %d draws" % (unit, B, S))

    # arviz's psislw is the public, tested one; the local implementation is the
    # fallback and is checked against it below rather than trusted blind.
    elpd, khat, lppd = np.empty(B), np.empty(B), np.empty(B)
    if HAVE_AZ:
        lw_all, k_all = _az_psislw(-ll.T)          # (B, S) observations x draws
        lw_all, k_all = np.asarray(lw_all), np.asarray(k_all).ravel()
    for j in range(B):
        if HAVE_AZ:
            lw, k = lw_all[j], float(k_all[j])
        else:
            lw, k = psislw(-ll[:, j])
        elpd[j] = logsumexp(lw + ll[:, j])
        khat[j] = k
        lppd[j] = logsumexp(ll[:, j]) - np.log(S)
    p_loo = lppd - elpd

    if HAVE_AZ:
        # the two paths must agree, or one of them is wrong and both are being
        # quoted as if they were the same quantity
        mine = np.array([psislw(-ll[:, j])[1] for j in range(B)])
        d = np.nanmax(np.abs(mine - khat))
        print("  psis: arviz, local gpdfit agrees to %.3f on k" % d)

    print("\n  elpd_loo %.1f   lppd %.1f   p_loo %.1f   over %d %s"
          % (elpd.sum(), lppd.sum(), p_loo.sum(), B, unit))
    bad = khat > 0.7
    print("  Pareto k: %d of %d over 0.7 (the approximation failed there), "
          "max %.2f" % (int(bad.sum()), B, float(np.nanmax(khat))))
    if bad.any():
        print("    " + ", ".join("%s (k=%.2f)" % (labels[j], khat[j])
                                 for j in np.where(bad)[0]))

    print("\n  the %d %s predicted worst out of sample" % (top, unit))
    print("  %-44s %5s %10s %10s %8s %6s"
          % (unit[:-1] if unit.endswith("s") else unit, "n", "elpd_loo", "lppd", "p_loo", "k"))
    for j in np.argsort(elpd)[:top]:
        print("  %-44s %5d %10.2f %10.2f %8.2f %6.2f"
              % (labels[j][:44], sizes[j], elpd[j], lppd[j], p_loo[j], khat[j]))

    print("\n  the %d %s whose fit flatters them most (lppd - elpd_loo)" % (top, unit))
    print("  %-44s %5s %10s %10s %8s %6s"
          % (unit[:-1] if unit.endswith("s") else unit, "n", "elpd_loo", "lppd", "p_loo", "k"))
    for j in np.argsort(-p_loo)[:top]:
        print("  %-44s %5d %10.2f %10.2f %8.2f %6.2f"
              % (labels[j][:44], sizes[j], elpd[j], lppd[j], p_loo[j], khat[j]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fit", default="levels_08e_122")
    ap.add_argument("--mu-basis", default="basis_w_k16_122.npz")
    ap.add_argument("--draws", type=int, default=1000)
    ap.add_argument("--n-cloud", type=int, default=250)
    ap.add_argument("--top", type=int, default=12)
    ap.add_argument("--unit", choices=("rows", "blocks"), default="rows",
                    help="rows conditions each row on its block-mates via the "
                         "Gaussian conditional; blocks holds a whole cohort out, "
                         "which one 53-row block makes hopeless here")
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
    print("psis: %s" % ("arviz psislw, cross-checked" if HAVE_AZ else "self-contained"))
    print("######## smoke, n_cloud=%d" % probe.SMOKE_CLOUD)
    try:
        run(probe.load(n_cloud=probe.SMOKE_CLOUD, **kw), fit, 60, 3, a.unit)
    except Exception as exc:
        raise SystemExit("smoke pass failed at n_cloud=%d: %s: %s"
                         % (probe.SMOKE_CLOUD, type(exc).__name__, exc))
    print("\n######## real, n_cloud=%d" % a.n_cloud)
    run(probe.load(n_cloud=a.n_cloud, **kw), fit, a.draws, a.top, a.unit)


if __name__ == "__main__":
    main()
