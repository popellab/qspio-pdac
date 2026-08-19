"""Every row against the model's expectation of it, ranked, and per target.

``log r`` is the printed number over the prediction on the row's own comparison
scale, so it reads as a factor for a log row and as a shift for asinh or logit.
The per-target half splits location rows from width rows: a target whose centre
sits right and whose width does not is a different defect from one where both
move.

With ``--fit`` the prediction is taken at a fit's posterior mean instead of the
prior, and three columns decide how much a residual there is worth. ``disc`` is
what eq:disc absorbed, in the row's own sd, so a row the model reaches only
through the discrepancy is not a row the model reaches. ``chain`` is the spread
of the prediction across chains, on the same scale: where it approaches the
residual, the fit has not converged enough for that row to mean anything.

    python corpus_audit.py                       # at the prior, ungated
    python corpus_audit.py --gate gates/g.npz    # with eq:elig weights
    python corpus_audit.py --fit fixs_08e/c1     # at the posterior mean

Paths are relative to VPOP_DIR, or absolute.
"""
import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np

import probe

SITES = ("mu", "omega", "a", "b", "log_R")


def chain_means(fit_dir: Path):
    """Per-chain posterior means, and the pooled one, for every site tau needs."""
    ps = sorted(fit_dir.glob("chain_*.npz"))
    if not ps:
        raise SystemExit("no chains in %s" % fit_dir)
    cs = [np.load(p, allow_pickle=True) for p in ps]
    per = [{k: np.asarray(c[k], float).mean(axis=0) for k in SITES} for c in cs]
    pooled = {k: np.concatenate([np.asarray(c[k], float) for c in cs],
                                axis=0).mean(axis=0) for k in SITES}
    return per, pooled, len(ps)


def log_r(y, tau, scale):
    """The datum over the prediction, on the row's own comparison scale."""
    if scale in ("log", "asinh", "logit"):
        return float(y - tau)
    return float(np.log(max(abs(y), 1e-300) / max(abs(tau), 1e-300)))


def audit(p, fit_dir=None):
    from qsp_inference.vpop.rows import SCALE_STATS

    specs = [s for plan in p.problem.plans for cid in plan.cohort_ids
             for s in p.problem.specs_by_cohort[cid]]
    y = np.concatenate([np.asarray(v) for v in p.observed])
    sd = np.asarray(p.sd)
    mu0, om0 = np.asarray(p.prior.mu_0), np.asarray(p.prior.omega_0)
    tau0 = np.asarray(p.tau(mu0, om0))

    tau, disc, spread = tau0, None, None
    if fit_dir is not None:
        per, pool, n_ch = chain_means(fit_dir)
        print("=== at %s, %d chains ===" % (fit_dir.name, n_ch))
        tau = np.asarray(p.tau(pool["mu"], pool["omega"], a=pool["a"],
                               b=pool["b"], log_R=pool["log_R"]))
        bare = np.asarray(p.tau(pool["mu"], pool["omega"], log_R=pool["log_R"]))
        disc = (tau - bare) / sd
        each = np.stack([np.asarray(p.tau(c["mu"], c["omega"], a=c["a"],
                                          b=c["b"], log_R=c["log_R"]))
                         for c in per])
        spread = each.std(axis=0) / sd

    rec = []
    for i, s in enumerate(specs):
        rec.append(dict(target=s.target_id, stat=s.stat, n=int(s.n or 0),
                        scale=s.scale, y=float(y[i]), tau=float(tau[i]),
                        d0=log_r(y[i], tau0[i], s.scale),
                        d=log_r(y[i], tau[i], s.scale),
                        z=float((y[i] - tau[i]) / sd[i]),
                        disc=float(disc[i]) if disc is not None else np.nan,
                        chain=float(spread[i]) if spread is not None else np.nan,
                        is_scale=s.stat in SCALE_STATS))

    at_fit = fit_dir is not None
    key = (lambda r: -abs(r["z"])) if at_fit else (lambda r: -abs(r["d"]))
    print("=== %d rows, ranked by |%s| ===" % (len(rec), "z" if at_fit else "log r"))
    head = ["target", "stat", "n", "scale", "y", "tau", "log r", "z"]
    fmt = "%-44s %-9s %5s %6s %11s %11s %8s %8s"
    if at_fit:
        head[6:6] = ["prior r"]
        fmt = "%-44s %-9s %5s %6s %11s %11s %8s %8s %8s %7s %7s"
        head += ["disc", "chain"]
    print(fmt % tuple(head))
    for r in sorted(rec, key=key):
        cols = [r["target"][:44], r["stat"], r["n"], r["scale"], r["y"],
                r["tau"], r["d"], r["z"]]
        f = "%-44s %-9s %5d %6s %11.4g %11.4g %8.3f %8.2f"
        if at_fit:
            cols[6:6] = [r["d0"]]
            cols += [r["disc"], r["chain"]]
            f = ("%-44s %-9s %5d %6s %11.4g %11.4g %8.3f %8.3f %8.2f "
                 "%7.2f %7.2f")
        print(f % tuple(cols))

    by = defaultdict(list)
    for r in rec:
        by[r["target"]].append(r)
    print("\n=== per target: location rows vs width rows ===")
    print("%-44s %5s %9s %9s %9s %9s"
          % ("target", "rows", "loc log r", "loc |z|", "scl log r", "scl |z|"))
    out = []
    for t, rs in by.items():
        loc = [r for r in rs if not r["is_scale"]]
        scl = [r for r in rs if r["is_scale"]]
        out.append((t, len(rs),
                    np.median([r["d"] for r in loc]) if loc else np.nan,
                    max([abs(r["z"]) for r in loc]) if loc else np.nan,
                    np.median([r["d"] for r in scl]) if scl else np.nan,
                    max([abs(r["z"]) for r in scl]) if scl else np.nan))
    # at the prior the question is whether the model can reach the row at all,
    # so rank on log r; at a fit it is whether the miss is large against V.
    rank_on = (3, 5) if at_fit else (2, 4)
    def worst(v):
        return -max(abs(v[c]) if v[c] == v[c] else 0.0 for c in rank_on)
    for t, k, ld, lz, sdd, sz in sorted(out, key=worst):
        print("%-44s %5d %9.3f %9.2f %9.3f %9.2f" % (t[:44], k, ld, lz, sdd, sz))

    d = np.array([r["d"] for r in rec])
    z = np.array([r["z"] for r in rec])
    isc = np.array([r["is_scale"] for r in rec])
    print("\n=== summary ===")
    for lbl, m in (("location rows", ~isc), ("width rows", isc)):
        print("  %-14s n=%3d  median log r %+.3f  |log r|>1 in %d  >2 in %d"
              % (lbl, m.sum(), np.median(d[m]),
                 int((np.abs(d[m]) > 1).sum()), int((np.abs(d[m]) > 2).sum())))
        if at_fit:
            print("  %-14s          median |z|  %.2f   |z|>2 in %d  >4 in %d"
                  % ("", np.median(np.abs(z[m])), int((np.abs(z[m]) > 2).sum()),
                     int((np.abs(z[m]) > 4).sum())))
    if at_fit:
        dc = np.abs(np.array([r["disc"] for r in rec]))
        ch = np.abs(np.array([r["chain"] for r in rec]))
        print("  discrepancy    median |disc| %.2f sd, >0.5 in %d rows"
              % (np.median(dc), int((dc > 0.5).sum())))
        print("  chain spread   median %.2f sd, over half the residual in %d rows"
              % (np.median(ch), int((ch > 0.5 * np.abs(z)).sum())))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gate", type=Path, default=None,
                    help="a trained gate; turns eq:elig weighting on")
    ap.add_argument("--fit", type=Path, default=None,
                    help="a fit directory; predict at its posterior mean")
    a = ap.parse_args()
    fit = None if a.fit is None else (
        a.fit if a.fit.is_absolute() else probe.VPOP / a.fit)
    # smoke supplies n_cloud itself, first at SMOKE_CLOUD and then at load's
    # default, so it is not ours to pass.
    probe.smoke(audit, fit, eligibility=a.gate is not None, gate=a.gate)
