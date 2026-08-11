"""Every row against the model's expectation of it, ranked, and per target.

``log r`` is the printed number over the prediction on the row's own comparison
scale, so it reads as a factor for a log row and as a shift for asinh or logit.
The per-target half splits location rows from width rows: a target whose centre
sits right and whose width does not is a different defect from one where both
move.

    python corpus_audit.py                       # at the prior, ungated
    python corpus_audit.py --gate gates/g.npz    # with eq:elig weights
"""
import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np

import probe


def audit(p):
    from qsp_inference.vpop.rows import SCALE_STATS

    specs = [s for plan in p.problem.plans for cid in plan.cohort_ids
             for s in p.problem.specs_by_cohort[cid]]
    y = np.concatenate([np.asarray(v) for v in p.observed])
    tau = np.asarray(p.tau(np.asarray(p.prior.mu_0), np.asarray(p.prior.omega_0)))
    sd = np.asarray(p.sd)

    rec = []
    for i, s in enumerate(specs):
        if s.scale in ("log", "asinh", "logit"):
            d = float(y[i] - tau[i])
        else:
            d = float(np.log(max(abs(y[i]), 1e-300) / max(abs(tau[i]), 1e-300)))
        rec.append(dict(target=s.target_id, stat=s.stat, n=int(s.n or 0),
                        scale=s.scale, y=float(y[i]), tau=float(tau[i]), d=d,
                        z=float((y[i] - tau[i]) / sd[i]),
                        is_scale=s.stat in SCALE_STATS))

    print("=== %d rows, ranked by |log r| ===" % len(rec))
    print("%-44s %-9s %5s %6s %11s %11s %8s %8s"
          % ("target", "stat", "n", "scale", "y", "tau", "log r", "z"))
    for r in sorted(rec, key=lambda r: -abs(r["d"])):
        print("%-44s %-9s %5d %6s %11.4g %11.4g %8.3f %8.2f"
              % (r["target"][:44], r["stat"], r["n"], r["scale"],
                 r["y"], r["tau"], r["d"], r["z"]))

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
    worst = lambda v: -max(abs(v[2]) if v[2] == v[2] else 0,
                           abs(v[4]) if v[4] == v[4] else 0)
    for t, k, ld, lz, sdd, sz in sorted(out, key=worst):
        print("%-44s %5d %9.3f %9.2f %9.3f %9.2f" % (t[:44], k, ld, lz, sdd, sz))

    d = np.array([r["d"] for r in rec])
    isc = np.array([r["is_scale"] for r in rec])
    print("\n=== summary ===")
    for lbl, m in (("location rows", ~isc), ("width rows", isc)):
        print("  %-14s n=%3d  median log r %+.3f  |log r|>1 in %d  >2 in %d"
              % (lbl, m.sum(), np.median(d[m]),
                 int((np.abs(d[m]) > 1).sum()), int((np.abs(d[m]) > 2).sum())))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gate", type=Path, default=None,
                    help="a trained gate; turns eq:elig weighting on")
    a = ap.parse_args()
    # smoke supplies n_cloud itself, first at SMOKE_CLOUD and then at load's
    # default, so it is not ours to pass.
    probe.smoke(audit, eligibility=a.gate is not None, gate=a.gate)
