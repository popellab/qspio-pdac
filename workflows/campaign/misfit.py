"""Where the corpus and the forward model disagree, in units a modeller can act on.

``residuals.py`` says how badly each row misses, in sd. This says what the miss
IS: the number the source printed against the number the model expects, on the
row's own scale, plus the two things that decide whether the model can be talked
out of it.

  rows    observed, tau, and the gap, for the worst rows and for a named group
  disc    the fitted eq:disc coefficients against their priors. A column pushed
          several sigma out is the discrepancy model already at its limit, so
          the remaining miss is not something widening eq:disc will absorb.
  beta    how far each species' beta reaches. beta multiplies species upstream
          of h_r, so a readout built as a ratio of one species across two
          scenarios is invariant to it. Measured rather than read off the code.

    python misfit.py --fit mlong_08e/map_off --chains 0 1 2
    python misfit.py --fit mlong_08e/map_off --chains 4 6 7 --group '*_fc_*'
"""
import argparse
import fnmatch
import glob
from pathlib import Path

import numpy as np

import probe
from residuals import _groups, _phi_hat, _z


def _tau(p, phi):
    """tau for every row, concatenated in labels order."""
    import jax.numpy as jnp

    from qsp_inference.vpop.predict import tau_all

    mu, omega, a, b, beta_free, log_R = phi
    q = p.problem
    taus = tau_all(mu, omega, a, b, beta_free, q.plans, q.specs_by_cohort,
                   q.refs, q.mech, log_R=log_R, designs=q.designs,
                   mass_table=q.mass_table)
    return np.concatenate([np.asarray(t, float) for t in taus])


def _ordered_specs(p):
    """The row specs in the blocks' order. ``p.specs`` is the flat list."""
    return [sp for pl in p.problem.plans for cid in pl.cohort_ids
            for sp in p.problem.specs_by_cohort[cid]]


def _natural(specs, v):
    """Undo the row's scale, so a gap reads in the units the source printed."""
    out = np.empty_like(v)
    for i, (x, sp) in enumerate(zip(v, specs)):
        if sp.scale == "log":
            out[i] = np.exp(x)
        elif sp.scale == "logit":
            out[i] = 1.0 / (1.0 + np.exp(-x))
        else:                       # asinh, whose scale_ref is per row
            out[i] = np.sinh(x) * sp.scale_ref
    return out


def rows(p, phi, z, group):
    """observed vs tau per row. The worst ten, then the named group in full."""
    t = _tau(p, phi)
    y = np.concatenate([np.asarray(o, float) for o in p.observed])
    tgt, _, scale, _ = _groups(p)
    specs = _ordered_specs(p)
    yn, tn = _natural(specs, y), _natural(specs, t)

    # V's own row sd, carried back to the source's units. On an asinh or log row
    # that is a multiplicative band, which is the only way to read an error bar
    # against a fold change. It is the discount the fit actually applies.
    sd = np.asarray(p.sd, float)
    band_lo = _natural(specs, y - sd)
    band_hi = _natural(specs, y + sd)

    def table(ix, title):
        print("\n  %s" % title)
        print("  %-40s %6s %5s %9s %9s %6s %18s %6s"
              % ("row", "scale", "n", "observed", "tau", "ratio",
                 "observed +/- 1 sd of V", "z"))
        for i in ix:
            r = tn[i] / yn[i] if yn[i] != 0 else np.nan
            print("  %-40s %6s %5d %9.3g %9.3g %6.2f %18s %+6.2f"
                  % (p.labels[i][:40], scale[i], p.n[i], yn[i], tn[i], r,
                     "[%.3g, %.3g]" % (band_lo[i], band_hi[i]), z[i]))

    table(np.argsort(-np.abs(z))[:10], "the ten worst rows, model over observed")
    if group:
        ix = [i for i in range(len(z))
              if any(fnmatch.fnmatch(tgt[i], g) for g in group)]
        if not ix:
            print("\n  %s matched no rows" % list(group))
        else:
            table(ix, "%s, %d rows" % (" ".join(group), len(ix)))


def emu(p, z, group):
    """How much of the miss is the surrogate rather than the mechanism.

    ``E_means`` is ``mean(tau_emu - tau_sim)`` over held-out pool patients the
    emulator did not train on, and the fit reports it without subtracting it: the
    offset is left for eq:disc to absorb. So the residual a simulator-faithful
    ``tau`` would have leaves is ``z + dbar/sd``, and the difference between the
    two columns is the surrogate's contribution to the miss.

    Measured at the plug-in, where ``V`` is frozen and eq:disc is the identity.
    The chains do not sit there, so this bounds the surrogate's contribution at
    ``phi_0`` and not at the fitted point. Closing that gap needs simulator runs
    at the fitted cloud, which is a campaign and not a report.
    """
    if p.E_means is None:
        print("\n  no pool was passed, so there is no dbar")
        return
    dbar = np.concatenate([np.asarray(m, float) for m in p.E_means])
    sd = np.asarray(p.sd, float)
    tgt, _, _, _ = _groups(p)
    corr = z + dbar / sd

    print("\n  dbar = mean(tau_emu - tau_sim) at the plug-in, %d rows" % len(dbar))
    print("  %-46s %8s %8s %8s %8s"
          % ("group", "n", "sum z2", "sum z2'", "med d/sd"))

    def line(name, m):
        print("  %-46s %8d %8.1f %8.1f %8.2f"
              % (name[:46], int(m.sum()), float((z[m] ** 2).sum()),
                 float((corr[m] ** 2).sum()),
                 float(np.median(dbar[m] / sd[m]))))

    line("every row", np.ones(len(z), bool))
    for g in group:
        m = np.asarray([fnmatch.fnmatch(t, g) for t in tgt])
        if m.any():
            line(g, m)

    ix = np.argsort(-np.abs(dbar / sd))[:10]
    print("\n  the ten rows the surrogate offsets most")
    print("  %-46s %8s %8s %8s" % ("row", "dbar/sd", "z", "z'"))
    for i in ix:
        print("  %-46s %+8.2f %+8.2f %+8.2f"
              % (p.labels[i][:46], dbar[i] / sd[i], z[i], corr[i]))


def readout_bias(p, phi):
    """The surrogate against the simulator on the same pool patients, per readout.

    ``dbar`` is the offset carried to the reported statistics, which is what the
    likelihood sees. This is the offset on the readout itself, which is what a
    modeller fixes. A readout whose two sides agree here cannot be the reason its
    rows miss.
    """
    import vpop_fit as vf

    x_e, x_s, n = vf.pool_readouts(
        probe.VPOP / "score_2026-08d", p.problem.mech, p.parts, width=1.0,
        meta_path=probe.VPOP / "score_2026-08d" / "pool_meta.json")
    x_e, x_s = np.asarray(x_e, float), np.asarray(x_s, float)
    d = x_e - x_s
    names = list(p.problem.mech.readouts)
    print("\n  emulator minus simulator on the readout, %d held-out patients" % n)
    print("  %-46s %9s %9s %9s %9s"
          % ("readout", "mean", "median", "sd", "|mean|/sd"))
    rank = np.argsort(-np.abs(d.mean(axis=0)) / np.maximum(d.std(axis=0), 1e-12))
    for j in rank[:15]:
        print("  %-46s %+9.4f %+9.4f %9.4f %9.2f"
              % (names[j][:46], d[:, j].mean(), np.median(d[:, j]),
                 d[:, j].std(), abs(d[:, j].mean()) / max(d[:, j].std(), 1e-12)))
    return x_e, x_s, d, names


def disc(p, cs, keep):
    """The fitted a and b against the widths eq:disc allows them."""
    cols = getattr(p, "_z_columns", None)
    for site, sd, dim in (("a", float(p.prior.sigma_a), int(p.prior.dim_a)),
                          ("b_free", float(p.prior.sigma_b), None)):
        if site not in cs[0].files:
            continue
        x = np.concatenate([np.asarray(cs[i][site], float) for i in keep])
        m, s = x.mean(axis=0), x.std(axis=0)
        free = (np.asarray(p.prior.free_b_columns, int)
                if site == "b_free" else np.arange(dim))
        print("\n  %s, prior N(0, %.3f)" % (site, sd))
        print("  %-46s %9s %9s %9s" % ("column", "mean", "post sd", "prior sd"))
        for j, c in enumerate(free):
            name = cols[c] if cols is not None and c < len(cols) else "z%d" % c
            print("  %-46s %+9.3f %9.3f %+9.2f"
                  % (name[:46], m[j], s[j], m[j] / sd))


def beta_reach(p, phi, z, group):
    """d tau / d beta_q per row, so beta's reach is measured and not assumed.

    A one-sided difference at the fitted point, not a gradient: the question is
    how far a beta of the size eq:disc would need moves each row, and the map is
    smooth enough that the two agree.
    """
    import jax.numpy as jnp

    mu, omega, a, b, beta_free, log_R = phi
    nb = int(p.problem.mech.beta_species.shape[0])
    if nb == 0:
        print("\n  no species carries a free beta in this build")
        return
    base = _tau(p, phi)
    tgt, _, _, _ = _groups(p)
    sel = np.asarray([any(fnmatch.fnmatch(t, g) for g in group) for t in tgt]) \
        if group else np.zeros(len(base), bool)
    step = 0.1
    print("\n  d tau / d beta at step %.2f, %d species, %d rows"
          % (step, nb, len(base)))
    print("  %6s %10s %10s %10s %10s"
          % ("species", "max |d|", "rows >0.01", "group max", "group med"))
    rank = []
    for q in range(nb):
        bf = jnp.asarray(np.asarray(beta_free, float)).at[q].add(step)
        d = _tau(p, (mu, omega, a, b, bf, log_R)) - base
        rank.append((float(np.abs(d).max()), q, d))
    for mx, q, d in sorted(rank, reverse=True)[:12]:
        g = np.abs(d[sel]) if sel.any() else np.zeros(1)
        print("  %6d %10.4f %10d %10.4f %10.4f"
              % (int(p.problem.mech.beta_species[q]), mx,
                 int((np.abs(d) > 0.01).sum()), g.max(), np.median(g)))
    if sel.any():
        allmax = max(float(np.abs(d[sel]).max()) for _, _, d in rank)
        # The group's miss is in whitened units and the move is on the row's
        # scale, so the comparison that matters is the move against the row sd.
        sd = np.asarray(p.sd, float)[sel]
        print("  the largest any species moves a group row: %.4f, or %.2f sd "
              "against a miss of %.2f sd"
              % (allmax, allmax / np.median(sd), np.abs(z[sel]).max()))


def main(p, fit, keep, group, do):
    cs = [np.load(q, allow_pickle=True)
          for q in sorted(glob.glob(str(fit / "chain_*.npz")))]
    if not cs:
        raise SystemExit("no chains in %s" % fit)
    keep = list(range(len(cs))) if not keep else keep
    print("%s: %d chains, using %s" % (fit.name, len(cs), keep))
    if "z_columns" in cs[0].files:
        p._z_columns = [str(x) for x in np.asarray(cs[0]["z_columns"])]

    phi = _phi_hat(p.prior, cs, keep)
    z = _z(p, phi, p.observed)
    if "rows" in do:
        rows(p, phi, z, group)
    if "disc" in do:
        disc(p, cs, keep)
    if "emu" in do:
        emu(p, z, group)
    if "readout" in do:
        readout_bias(p, phi)
    if "beta" in do:
        beta_reach(p, phi, z, group)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--fit", required=True)
    ap.add_argument("--chains", nargs="*", type=int, default=())
    ap.add_argument("--group", nargs="*", default=("*_fc_*",),
                    help="globs over target_id, reported in full")
    ap.add_argument("--do", nargs="*",
                    default=("rows", "disc", "emu", "readout", "beta"))
    ap.add_argument("--mu-basis", type=Path, default=None)
    ap.add_argument("--fix-omega", nargs="*", default=("initial_tumour_diameter",))
    ap.add_argument("--n-cloud", type=int, default=250)
    a = ap.parse_args()
    kw = dict(pinned=False, fix_s=True, mu_basis=a.mu_basis,
              fix_omega=tuple(a.fix_omega))
    args = (probe.VPOP / a.fit, list(a.chains), tuple(a.group), tuple(a.do))
    print("######## smoke, n_cloud=%d" % probe.SMOKE_CLOUD)
    try:
        main(probe.load(n_cloud=probe.SMOKE_CLOUD, **kw), *args)
    except Exception as exc:
        raise SystemExit("smoke pass failed at n_cloud=%d: %s: %s"
                         % (probe.SMOKE_CLOUD, type(exc).__name__, exc))
    print("\n######## real, n_cloud=%d" % a.n_cloud)
    main(probe.load(n_cloud=a.n_cloud, **kw), *args)
