"""The subspace the corpus constrains, as an orthonormal basis for mu_raw.

``rank.py`` measures sensitivity per PARAMETER, scaled by each one's marginal
prior sd. That is the right question for "can this parameter move a row" and the
wrong coordinate for a basis, in two ways. The model samples ``mu_raw`` and
``mu = mu_0 + L_Sigma_1 mu_raw``, so the sensitivity the sampler moves along is
``J L_Sigma_1``, which agrees with the marginal scaling only when Sigma_1 is
diagonal. And eq:obs weighs a residual by ``V^-1``, not by the row sds alone, so
the decomposition belongs in the whitened metric: that is what makes the dropped
directions orthogonal to the retained ones and the truncation unbiased at first
order. See :func:`whiten`.

    python basis.py --k 20 --out basis_k20.npz

Writes ``B`` (P, k) with orthonormal columns, the spectrum, and the provenance a
fit records alongside it.
"""
import argparse
from pathlib import Path

import numpy as np

import probe

SITES = ("mu", "omega", "a", "b", "log_R")


def whiten(A, chol):
    """``L_V^-1 A``, block by block. The metric eq:obs actually reads.

    Scaling by each row's sd whitens only V's DIAGONAL, and V's blocks are far
    from diagonal: its off-diagonals mix rows of one readout, which is why the
    ridge is applied in correlation form and why a block runs to 68 rows.

    The distinction decides whether truncation is unbiased. Fitting inside a span
    while holding its complement at mu_0 is omitted-variable bias, and the bias
    term carries ``A_par' W A_perp`` for the likelihood's own metric ``W = V^-1``.
    With ``S = L_V^-1 A = U Sigma V'`` and ``B = V_k``, the retained image is
    ``U_k Sigma_k`` and the dropped one ``U_>k Sigma_>k``, whose columns are
    orthonormal, so that product is zero and the retained directions cannot
    absorb what the dropped ones would have explained. Take the SVD in any other
    metric and the cancellation is approximate: under row-sd scaling it holds
    only to the extent V is diagonal.

    V here is the measurement covariance WITHOUT truncation_V. Whitening by a
    matrix that already contains the term the basis determines would be circular.
    """
    from scipy.linalg import solve_triangular

    A = np.asarray(A, dtype=float)
    out, i = [], 0
    for Lb in chol:
        Lb = np.asarray(Lb, dtype=float)
        n = Lb.shape[0]
        out.append(solve_triangular(Lb, A[i:i + n], lower=True))
        i += n
    if i != A.shape[0]:
        raise SystemExit("V's blocks total %d rows against the Jacobian's %d"
                         % (i, A.shape[0]))
    return np.vstack(out)


def build(p, k: int, out: Path, fit_dir=None, hold=()):
    import jax
    import jax.numpy as jnp

    names = [str(n) for n in p.parts["param_names"]]
    L = np.asarray(p.prior.L_sigma_1)

    if fit_dir is not None:
        cs = [np.load(q, allow_pickle=True) for q in sorted(fit_dir.glob("chain_*.npz"))]
        pt = {s: np.concatenate([np.asarray(c[s], float) for c in cs],
                                axis=0).mean(axis=0) for s in SITES}
        mu, om = jnp.asarray(pt["mu"]), jnp.asarray(pt["omega"])
        kw = dict(a=jnp.asarray(pt["a"]), b=jnp.asarray(pt["b"]),
                  log_R=jnp.asarray(pt["log_R"]))
        at = fit_dir.name
    else:
        mu, om = jnp.asarray(p.prior.mu_0), jnp.asarray(p.prior.omega_0)
        kw = dict(log_R=jnp.asarray(p.prior.log_R_0))
        at = "prior"
    print("=== basis at %s, k = %d ===" % (at, k))

    J = np.asarray(jax.jacrev(lambda m: p.tau(m, om, **kw))(mu))
    # A is d tau / d mu_raw in the rows' OWN units, which is what truncation_V
    # adds to V. S is A whitened by V, which is what the basis decomposes.
    A = np.nan_to_num(J @ L, nan=0.0, posinf=0.0, neginf=0.0)
    S = whiten(A, p.cov.chol)

    # A basis built on sensitivity alone selects the cheapest absorber first,
    # because leverage is exactly what makes a parameter a good one. On pdac
    # initial_tumour_diameter is the case: it is the gate, it moves every
    # patient's readout time, nothing in the corpus measures tumour size, and an
    # unpinned fit made it the 4th most identified parameter of 271. Held here,
    # its column is removed before the decomposition and a zero row is put back
    # afterwards, so no direction can travel along it and B stays orthonormal.
    hold_ix = []
    if hold:
        unknown = sorted(set(hold) - set(names))
        if unknown:
            raise SystemExit("--hold names that are not parameters: %s"
                             % ", ".join(unknown))
        hold_ix = sorted(names.index(h) for h in hold)
        print("  holding %d out of the span: %s"
              % (len(hold_ix), ", ".join(names[j] for j in hold_ix)))
        # Only defensible when Sigma_1 leaves the held row uncorrelated, since
        # mu_raw[j] = 0 is mu_j = mu_0[j] only then. Same condition fix_mu checks.
        C = L @ L.T
        for j in hold_ix:
            off = np.abs(np.delete(C[j], j)).max(initial=0.0)
            if off > 1e-10 * abs(C[j, j]):
                raise SystemExit(
                    "%s is correlated in Sigma_1 (largest off-diagonal %.3g "
                    "against variance %.3g), so zeroing its mu_raw row is not "
                    "holding its centre. Hold it through the corpus instead."
                    % (names[j], off, C[j, j]))
        S = np.delete(S, hold_ix, axis=1)

    U, sv, Vt = np.linalg.svd(S, full_matrices=False)
    cum = np.cumsum(sv ** 2) / (sv ** 2).sum()
    print("  S %s  sigma_1 %.4f  sigma_k %.4f  sigma_k/sigma_1 %.3e"
          % (S.shape, sv[0], sv[k - 1], sv[k - 1] / sv[0]))
    for c in (0.90, 0.95, 0.99):
        print("  directions for %.0f%% of the variance: %d"
              % (100 * c, int(np.searchsorted(cum, c) + 1)))
    print("  k = %d captures %.4f of the variance" % (k, cum[k - 1]))

    B = np.ascontiguousarray(Vt[:k].T)          # (P - |hold|, k)
    for j in hold_ix:                           # zero rows back, in order
        B = np.insert(B, j, 0.0, axis=0)
    off = np.abs(B.T @ B - np.eye(k)).max()
    print("  orthonormality: max |B'B - I| = %.3e" % off)
    if off > 1e-8:
        raise SystemExit("basis is not orthonormal; the fit will refuse it")

    # Which parameters the leading directions actually move, for the write-up.
    print("\n  %-5s %10s  %s" % ("dir", "sigma", "heaviest parameters"))
    for j in range(min(8, k)):
        top = np.argsort(-np.abs(B[:, j]))[:4]
        print("  %-5d %10.4f  %s" % (j + 1, sv[j],
              ", ".join("%s %+.2f" % (names[t][:20], B[t, j]) for t in top)))

    # Reach: how much of each parameter the span can move, so a reader can see
    # which coordinates are effectively frozen even though none is named.
    reach = np.sqrt((B ** 2).sum(axis=1))
    order = np.argsort(-reach)
    print("\n  parameters best covered by the span:")
    for t in order[:8]:
        print("    %-40s %.3f" % (names[t][:40], reach[t]))
    print("  median reach %.3f, below 0.05 for %d of %d parameters"
          % (np.median(reach), int((reach < 0.05).sum()), len(reach)))

    # Dropped variance, the number the truncation term is worth.
    drop = 1.0 - cum[k - 1]
    print("\n  the basis drops %.4f of the sensitivity variance; truncation_V "
          "carries it into V" % drop)

    np.savez(out, B=B, A=A, singular_values=sv, cumulative_variance=cum,
             param_names=np.array(names, dtype=object), k=k, at=at,
             reach=reach, held=np.array([names[j] for j in hold_ix],
                                        dtype=object))
    print("\nwrote %s" % out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--k", type=int, default=20)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--fit", type=Path, default=None)
    ap.add_argument("--hold", default="",
                    help="comma-separated parameters kept OUT of the span, for "
                         "the same reason --fix-mu exists: a quantity the corpus "
                         "is not entitled to infer. Sensitivity alone would "
                         "select them first, since leverage is what makes an "
                         "absorber cheap.")
    a = ap.parse_args()
    hold = tuple(n.strip() for n in a.hold.split(",") if n.strip())
    out = a.out if a.out.is_absolute() else probe.VPOP / a.out
    fit = None if a.fit is None else (
        a.fit if a.fit.is_absolute() else probe.VPOP / a.fit)
    # smoke would write the file twice, the first time from a 24-member cloud, so
    # this one runs once at the real size rather than through probe.smoke.
    build(probe.load(), a.k, out, fit, hold)
