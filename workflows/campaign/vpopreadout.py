"""The virtual population in readout space, against the spread the sources printed.

``rowhist.py`` shows the predictive on a cohort SUMMARY, whose width is roughly
phi uncertainty plus omega/sqrt(n) and which tightens as data accumulates. This
shows individual virtual patients, whose spread is omega itself. They are
different objects and only the second is what eq:vpop draws from, so only the
second answers "how far apart are patients".

Targets reporting three or more quantiles trace their own between-patient
distribution, so those are the ones plotted: the reported quantiles go on as
ticks and the cloud goes behind them. A VPop far wider than the ticks is
over-dispersed, narrower is over-confident, and neither is visible in a PPC on
the median.

Both arms are weighted by their own ``w`` when the build is gated, because under
eq:elig the population that gets diagnosed is the weighted one and comparing a
weighted arm against an unweighted one would show the gate rather than the fit.

``--selection`` asks the other question, and it is the one no corpus row can
answer: the weighted cloud against the unweighted one AT THE SAME posterior phi.
Every row is already conditioned on diagnosis, so a gated and an ungated fit can
predict this corpus identically while disagreeing entirely about the population
the cohorts were drawn from. That disagreement is what ships into any downstream
use of the VPop, and this is where to see its size.

    python vpopreadout.py --fit wnfull_diam --eligibility --gate GATE.npz \\
        --mu-basis basis_w_k16_122.npz --n-cloud 250 --draws 60 --top 9
    python vpopreadout.py --fit wnfull_diam --eligibility --gate GATE.npz \\
        --mu-basis basis_w_k16_122.npz --selection --out sel.png
"""
import argparse
from pathlib import Path

import numpy as np

import probe


def _phi_posterior(fit_dir: Path, prior, k, rng):
    """``k`` draws of phi from the chains, as site dicts."""
    import jax.numpy as jnp

    from qsp_inference.vpop.fit import phi_from_sites, site_spec

    ps = sorted(fit_dir.glob("chain_*.npz"))
    if not ps:
        raise SystemExit("%s: no chain_*.npz" % fit_dir)
    cs = [np.load(q, allow_pickle=True) for q in ps]
    names = [n for n, _, _ in site_spec(prior)]
    missing = [n for n in names if n not in cs[0].files]
    if missing:
        raise SystemExit(
            "%s carries no %s. The fit and this build disagree about what the "
            "latent space is, so phi cannot be rebuilt from it."
            % (fit_dir, ", ".join(missing)))
    n = min(len(np.asarray(c[names[0]])) for c in cs)
    draws = {nm: np.concatenate([np.asarray(c[nm], float)[:n] for c in cs])
             for nm in names}
    total = draws[names[0]].shape[0]
    pick = rng.choice(total, size=min(k, total), replace=False)
    return [phi_from_sites({nm: jnp.asarray(draws[nm][i]) for nm in names},
                           prior) for i in pick]


def _phi_prior(prior, problem, chol, k, seed):
    """``k`` draws of phi from eq:pop's prior, through the model itself."""
    import jax
    import numpyro
    import jax.numpy as jnp

    from qsp_inference.vpop.fit import phi_from_sites, population_model, site_spec

    names = [n for n, _, _ in site_spec(prior)]
    pred = numpyro.infer.Predictive(population_model, num_samples=k,
                                    return_sites=names)
    s = pred(jax.random.PRNGKey(seed), prior, problem, chol, None)
    return [phi_from_sites({nm: jnp.asarray(s[nm][i]) for nm in names}, prior)
            for i in range(k)]


def _cloud(p, phi, spec, cols, col_ix):
    """One draw's virtual patients on ``spec``'s own scale, with their weights."""
    import jax.numpy as jnp

    from qsp_inference.vpop.predict import (cohort_cloud, natural_cloud,
                                            patient_cloud, readout_cloud)
    from qsp_inference.vpop.rows import to_scale

    mu, omega, a, b, beta_free, log_R = phi
    x = readout_cloud(mu, omega, beta_free, p.mech, log_R)
    xc = cohort_cloud(x, cols, a, b, p.problem.refs, p.mech)
    nat = natural_cloud(xc, p.mech, cols=cols)
    v = to_scale(nat[:, col_ix], spec, jnp)
    w = None
    if p.mech.w_fn is not None:
        w = p.mech.w_fn(patient_cloud(mu, omega, p.mech))
        w = w / jnp.sum(w)
    return np.asarray(v), (None if w is None else np.asarray(w))


def _targets(p, min_q):
    """``target_id -> (cohort, [quantile specs])`` for the ones that trace a shape."""
    out = {}
    for cid, specs in p.problem.specs_by_cohort.items():
        by_t = {}
        for s in specs:
            if s.stat == "quantile" and s.p is not None:
                by_t.setdefault(s.target_id, []).append(s)
        for t, ss in by_t.items():
            if len(ss) >= min_q:
                out[t] = (cid, sorted(ss, key=lambda s: s.p))
    return out


def run(p, fit_dir: Path, draws: int, top: int, min_q: int, out: Path,
        seed: int, selection: bool = False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from qsp_inference.vpop.predict import cohort_columns
    from qsp_inference.vpop.rows import to_scale

    tg = _targets(p, min_q)
    if not tg:
        raise SystemExit("no target reports %d or more quantiles" % min_q)
    cols_of = cohort_columns(p.problem.specs_by_cohort, p.mech.readouts)

    rng = np.random.default_rng(seed)
    if selection and p.mech.w_fn is None:
        raise SystemExit(
            "--selection compares the weighted cloud against the unweighted "
            "one, and this build has no w_fn: pass --eligibility --gate. "
            "Without them both arms would be the same unweighted cloud.")
    post_phi = _phi_posterior(fit_dir, p.prior, draws, rng)
    if selection:
        print("  %d phi from the chains; both arms at those phi" % draws)
        pri_phi = None
    else:
        print("  drawing %d phi from the chains and %d from the prior"
              % (draws, draws))
        pri_phi = _phi_prior(p.prior, p.problem, p.cov.chol, draws, seed)

    lab_q = "diagnosed" if selection else "posterior"
    lab_p = "population" if selection else "prior"
    names = sorted(tg)[:top]
    print("\n=== %s: %d targets tracing 3+ quantiles, n_cloud %d ==="
          % (fit_dir.name, len(tg), p.mech.zL.shape[0]))
    print("    %-42s %7s %9s %9s %9s"
          % ("target", "n q", "obs IQR", lab_q[:9] + " IQR", lab_p[:9] + " IQR"))

    ncol = 3
    nrow = int(np.ceil(len(names) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.4 * ncol, 2.8 * nrow))
    axes = np.atleast_1d(axes).ravel()

    for ax, t in zip(axes, names):
        cid, ss = tg[t]
        cols = cols_of[cid]
        col_ix = list(cols).index(p.mech.readouts.index(t))
        spec = ss[0]
        # The cloud is put on spec's scale once; the ticks are scaled each on
        # their own. Those agree only if the target's rows share a coordinate.
        odd = [s for s in ss
               if (s.scale, s.scale_ref) != (spec.scale, spec.scale_ref)]
        if odd:
            raise SystemExit(
                "%s reports quantiles on more than one scale (%s), so there is "
                "no single axis to draw them on"
                % (t, sorted({s.scale for s in ss})))

        def pool(phis, weighted=True):
            vs, ws = [], []
            for ph in phis:
                v, w = _cloud(p, ph, spec, cols, col_ix)
                if w is None or not weighted:
                    w = np.full(v.shape, 1.0 / v.size)
                vs.append(v)
                ws.append(w)
            v = np.concatenate(vs)
            w = np.concatenate(ws)
            return v, w / w.sum()

        if selection:
            # eq:elig's own claim, which no corpus row can see: every row is
            # already conditioned on diagnosis, so the DIAGNOSED cloud is what
            # the fit was tuned on and the unweighted one is the population it
            # says that cloud was drawn from. The gap between them is the
            # selection effect, and it is the part of a gated fit that ships
            # into every downstream use of the VPop.
            vq, wq = pool(post_phi, weighted=True)
            vp, wp = pool(post_phi, weighted=False)
        else:
            vq, wq = pool(post_phi)
            vp, wp = pool(pri_phi)
        # spec.value is the number the source PRINTED, in its own units; the
        # cloud above is on spec.scale, which is where hard_row lands too. The
        # link is monotone, so scaling the printed quantile and taking the
        # cloud's quantile after scaling agree.
        obs = np.array([float(to_scale(s.value, s, np)) for s in ss], float)
        ps = np.array([s.p for s in ss], float)

        def wq_(v, w, q):
            o = np.argsort(v)
            c = np.cumsum(w[o])
            return np.interp(q, c / c[-1], v[o])

        oi = (np.interp(0.75, ps, obs) - np.interp(0.25, ps, obs)
              if ps.min() <= 0.25 and ps.max() >= 0.75 else np.nan)
        pi_ = wq_(vq, wq, 0.75) - wq_(vq, wq, 0.25)
        ri = wq_(vp, wp, 0.75) - wq_(vp, wp, 0.25)
        print("    %-42s %7d %9.3f %9.3f %9.3f"
              % (t[:42], len(ss), oi, pi_, ri))

        lo = min(np.percentile(vp, 0.5), np.percentile(vq, 0.5), obs.min())
        hi = max(np.percentile(vp, 99.5), np.percentile(vq, 99.5), obs.max())
        pad = 0.05 * (hi - lo + 1e-12)
        bins = np.linspace(lo - pad, hi + pad, 60)
        ax.hist(vp, bins=bins, weights=wp, color="0.80",
                label="%s VPop" % lab_p)
        ax.hist(vq, bins=bins, weights=wq, histtype="step", lw=1.7,
                color="tab:green", label="%s VPop" % lab_q)
        for v, pp in zip(obs, ps):
            ax.axvline(v, color="crimson", lw=1.4)
            ax.text(v, ax.get_ylim()[1] * 0.97, "%.2f" % pp, fontsize=5.5,
                    color="crimson", ha="center", va="top", rotation=90)
        ax.set_title("%s\nIQR: obs %.3g, %s %.3g, %s %.3g"
                     % (t[:40], oi, lab_q[:4], pi_, lab_p[:4], ri),
                     fontsize=7, loc="left")
        ax.set_xlabel("%s scale" % spec.scale, fontsize=7)
        ax.tick_params(labelsize=7)
        ax.set_yticks([])
    for ax in axes[len(names):]:
        ax.axis("off")
    axes[0].legend(fontsize=6.5, loc="upper right", framealpha=0.9)
    fig.suptitle("%s  --  %s" % (fit_dir.name,
                 "the diagnosed cloud against the population it is drawn from, "
                 "at the same phi (red = reported quantiles)" if selection else
                 "virtual patients against the reported quantiles "
                 "(red, labelled by p)"), fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=140)
    print("    wrote %s" % out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fit", required=True)
    ap.add_argument("--mu-basis", default="basis_w_k16_122.npz")
    ap.add_argument("--n-cloud", type=int, default=250)
    ap.add_argument("--draws", type=int, default=60)
    ap.add_argument("--top", type=int, default=9)
    ap.add_argument("--min-quantiles", type=int, default=3)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--selection", action="store_true",
                    help="plot the weighted (diagnosed) cloud against the "
                         "unweighted one at the SAME posterior phi, instead of "
                         "posterior against prior. Needs --eligibility.")
    ap.add_argument("--eligibility", action="store_true")
    ap.add_argument("--gate", type=Path, default=None)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    kw = dict(pinned=False, fix_s=True, fix_omega=("initial_tumour_diameter",),
              mu_basis=probe.VPOP / a.mu_basis,
              eligibility=a.eligibility, gate=a.gate)
    fit = probe.VPOP / a.fit
    print("######## smoke, n_cloud=%d" % probe.SMOKE_CLOUD)
    run(probe.load(n_cloud=probe.SMOKE_CLOUD, **kw), fit, 4, 3,
        a.min_quantiles, Path(str(a.out) + ".smoke.png"), a.seed, a.selection)
    print("\n######## real, n_cloud=%d" % a.n_cloud)
    run(probe.load(n_cloud=a.n_cloud, **kw), fit, a.draws, a.top,
        a.min_quantiles, Path(a.out), a.seed, a.selection)


if __name__ == "__main__":
    main()
