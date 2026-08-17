"""Whitened residuals at a fitted point, against a null the model generated.

z_B = L_B^-1 (y_B - tau_B(phi_hat)). Under the model at the true phi these are
standard normal exactly, so a synthetic fit gives a CALIBRATED null rather than
an assumed one, and the real corpus is read against it rather than against
N(0, 1) on faith.

Fitting phi_hat costs a little of that spread, the same amount in both, so the
comparison stands.

    python residuals.py --fit mlong_08e/map_off --chains 0 1 2
    python residuals.py --fit synth_08e/prior          # the null
    python residuals.py --fit synth_08e/consensus
"""
import argparse
import glob
from pathlib import Path

import numpy as np

import probe


def _phi_hat(prior, cs, keep):
    """Posterior mean of every sampled site, mapped through phi_from_sites."""
    import jax.numpy as jnp

    from qsp_inference.vpop.fit import phi_from_sites, site_spec

    sites = {}
    for n, _, _ in site_spec(prior):
        x = np.concatenate([np.asarray(cs[i][n], float) for i in keep])
        sites[n] = jnp.asarray(x.mean(axis=0))
    return phi_from_sites(sites, prior)


def _z(p, phi, observed):
    """Whitened residual per row, in the order probe.labels uses."""
    import jax
    import jax.numpy as jnp

    from qsp_inference.vpop.predict import tau_all

    mu, omega, a, b, beta_free, log_R = phi
    q = p.problem
    taus = tau_all(mu, omega, a, b, beta_free, q.plans, q.specs_by_cohort,
                   q.refs, q.mech, log_R=log_R, designs=q.designs,
                   mass_table=q.mass_table)
    out = []
    for y, t, L in zip(observed, taus, p.cov.chol):
        r = jnp.asarray(y) - t
        out.append(np.asarray(jax.scipy.linalg.solve_triangular(
            jnp.asarray(L), r, lower=True), float))
    return np.concatenate(out)


def _groups(p):
    """Per-row target, cohort, scale and eq:disc design row."""
    tgt, coh, scale, zrow = [], [], [], []
    ix = {r: i for i, r in enumerate(p.problem.mech.readouts)}
    for plan in p.problem.plans:
        for cid in plan.cohort_ids:
            for sp in p.problem.specs_by_cohort[cid]:
                tgt.append(sp.target_id)
                coh.append(cid)
                scale.append(sp.scale)
                zrow.append(ix[sp.target_id])
    return (np.asarray(tgt), np.asarray(coh), np.asarray(scale),
            np.asarray(zrow, int))


def _by(name, key, z, top=8):
    """Groups ranked by mean z^2, which is what a chi-square would weigh."""
    ks = sorted(set(key), key=lambda k: -float((z[key == k] ** 2).mean()))
    print("  %-46s %5s %8s %8s %8s" % ("by " + name, "n", "mean z", "mean z2",
                                       "|z|>2"))
    for k in ks[:top]:
        m = key == k
        print("  %-46s %5d %8.2f %8.1f %8d"
              % (str(k)[:46], int(m.sum()), z[m].mean(),
                 float((z[m] ** 2).mean()), int((np.abs(z[m]) > 2).sum())))
    if len(ks) > top:
        rest = np.isin(key, ks[top:])
        print("  %-46s %5d %8.2f %8.1f %8d"
              % ("(the other %d)" % (len(ks) - top), int(rest.sum()),
                 z[rest].mean(), float((z[rest] ** 2).mean()),
                 int((np.abs(z[rest]) > 2).sum())))


def _report(tag, z, p):
    n = z.size
    print("\n%s  (%d rows)" % (tag, n))
    print("  mean %+.3f   sd %.3f   |z|>2 %d (expect %.0f)   |z|>3 %d (expect %.1f)"
          % (z.mean(), z.std(ddof=1), int((np.abs(z) > 2).sum()), 0.0455 * n,
             int((np.abs(z) > 3).sum()), 0.0027 * n))
    print("  quantiles 5/25/50/75/95: %s"
          % np.array2string(np.quantile(z, [.05, .25, .5, .75, .95]), precision=2))
    print("  sum z^2 = %.1f against %d rows" % (float((z ** 2).sum()), n))

    stat = np.asarray(p.stat)
    print("  %-14s %5s %8s %8s %8s" % ("by stat", "n", "mean", "sd", "|z|>2"))
    for s in sorted(set(stat)):
        m = stat == s
        print("  %-14s %5d %8.2f %8.2f %8d"
              % (s, int(m.sum()), z[m].mean(), z[m].std(ddof=1) if m.sum() > 1
                 else np.nan, int((np.abs(z[m]) > 2).sum())))

    tgt, coh, scale, zrow = _groups(p)
    _by("target", tgt, z)
    _by("cohort", coh, z)
    _by("scale", scale, z, top=6)
    # eq:disc is indexed by the Z_a design, so misfit that lines up with an
    # assay is a measurement-model problem and misfit that lines up with a
    # target is not. Columns are labelled where the fit saved them.
    Za = np.asarray(p.problem.mech.Z_a, float)
    lab = getattr(p, "_z_columns", None)
    sig = np.asarray(["+".join(
        (lab[j] if lab is not None and j < len(lab) else "z%d" % j)
        for j in np.nonzero(Za[r])[0]) or "(none)" for r in zrow])
    _by("eq:disc design", sig, z)

    o = np.argsort(-np.abs(z))[:10]
    print("  worst rows:")
    for j in o:
        print("    %+7.2f  %-56s n=%d" % (z[j], p.labels[j][:56], p.n[j]))


def main(p, fit, keep, truth_too, arm, seed, consensus_dir):
    cs = [np.load(q, allow_pickle=True)
          for q in sorted(glob.glob(str(fit / "chain_*.npz")))]
    if not cs:
        raise SystemExit("no chains in %s" % fit)
    keep = list(range(len(cs))) if not keep else keep
    print("%s: %d chains, using %s" % (fit.name, len(cs), keep))
    if "z_columns" in cs[0].files:
        p._z_columns = [str(x) for x in np.asarray(cs[0]["z_columns"])]

    # probe.load carries the REAL corpus. A synthetic fit was made against rows
    # the model generated, so those are regenerated here from the same call that
    # made them rather than compared against data it never saw.
    observed = p.observed
    if arm is not None:
        from synthetic import _truth_and_data
        _t, observed = _truth_and_data(p, arm, seed, consensus_dir)
        print("regenerated the %s arm's rows at seed %d" % (arm, seed))

    _report("at the fitted phi", _z(p, _phi_hat(p.prior, cs, keep), observed), p)

    # A synthetic fit knows its own phi*, so the same rows at the truth are the
    # null this is read against.
    if truth_too and "truth_mu_c" in cs[0].files:
        import jax.numpy as jnp

        from qsp_inference.vpop.fit import phi_from_sites, site_spec
        sites = {n: jnp.asarray(np.asarray(cs[0]["truth_" + n], float))
                 for n, _, _ in site_spec(p.prior)}
        _report("at phi* (the null: exactly N(0,1) before fitting)",
                _z(p, phi_from_sites(sites, p.prior), observed), p)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--fit", required=True)
    ap.add_argument("--chains", nargs="*", type=int, default=())
    ap.add_argument("--mu-basis", type=Path, default=None)
    ap.add_argument("--fix-omega", nargs="*", default=("initial_tumour_diameter",))
    ap.add_argument("--n-cloud", type=int, default=250)
    ap.add_argument("--no-truth", action="store_true")
    ap.add_argument("--arm", default=None,
                    choices=("prior", "consensus", "draw"),
                    help="regenerate this synthetic arm's rows instead of the corpus")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--consensus-dir", default=None)
    # A gated fit has to be read through a gated build: tau weights itself off
    # mech.w_fn, so without these the residuals would be taken against the
    # unweighted rows, which is not the model the chains were sampled from.
    ap.add_argument("--eligibility", action="store_true")
    ap.add_argument("--gate", type=Path, default=None)
    a = ap.parse_args()
    kw = dict(pinned=False, fix_s=True, mu_basis=a.mu_basis,
              fix_omega=tuple(a.fix_omega),
              eligibility=a.eligibility, gate=a.gate)
    # probe.smoke passes n_cloud itself, so it cannot also take one here.
    args = (probe.VPOP / a.fit, list(a.chains), not a.no_truth, a.arm, a.seed,
            a.consensus_dir)
    print("######## smoke, n_cloud=%d" % probe.SMOKE_CLOUD)
    try:
        main(probe.load(n_cloud=probe.SMOKE_CLOUD, **kw), *args)
    except Exception as exc:
        raise SystemExit("smoke pass failed at n_cloud=%d: %s: %s"
                         % (probe.SMOKE_CLOUD, type(exc).__name__, exc))
    print("\n######## real, n_cloud=%d" % a.n_cloud)
    main(probe.load(n_cloud=a.n_cloud, **kw), *args)
