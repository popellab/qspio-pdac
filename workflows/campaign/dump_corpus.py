"""Write the corpus and the prior to flat files, so a fit can read them plainly.

``rows.csv``   one line per datum: which block it belongs to, what it is, what
               the source printed.
``vchol.csv``  the Cholesky of eq:V in long form, one line per nonzero.
``prior.npz``  mu_0, the prior Cholesky, omega_0 and the scalar widths.

The forward map is not here. It is an emulator and a per-observable expression
and does not go in a CSV; ``fit_min.py`` imports it in one call.
"""
import argparse
import csv
from pathlib import Path

import numpy as np

import probe


def main(p, out: Path):
    out.mkdir(parents=True, exist_ok=True)

    with open(out / "rows.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["block", "row", "cohort", "target_id", "stat", "n",
                    "observed", "sd"])
        i = 0
        for b, plan in enumerate(p.problem.plans):
            for cid in plan.cohort_ids:
                for s in p.problem.specs_by_cohort[cid]:
                    w.writerow([p.problem.block_name(plan), i, cid,
                                s.target_id, s.stat, int(s.n or 0),
                                "%.10g" % float(np.concatenate(
                                    [np.asarray(t) for t in p.observed])[i]),
                                "%.10g" % float(p.sd[i])])
                    i += 1
    print("rows.csv: %d rows, %d blocks" % (i, len(p.problem.plans)))

    with open(out / "vchol.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["block", "i", "j", "L"])
        for b, L in enumerate(p.cov.chol):
            L = np.asarray(L, float)
            for i, j in zip(*np.nonzero(np.tril(L))):
                w.writerow([b, int(i), int(j), "%.10g" % L[i, j]])
    print("vchol.csv: %d blocks, sizes %s"
          % (len(p.cov.chol), [int(np.shape(L)[0]) for L in p.cov.chol]))

    pr = p.prior
    np.savez(out / "prior.npz",
             param_names=np.asarray(p.parts["param_names"]),
             mu_0=np.asarray(pr.mu_0, float),
             L_sigma_1=np.asarray(pr.L_sigma_1, float),
             omega_0=np.asarray(pr.omega_0, float),
             mu_basis=(np.asarray(pr.mu_basis, float)
                       if pr.mu_basis is not None else np.zeros((0, 0))),
             free_omega=np.asarray(pr.free_omega, int),
             free_b_columns=np.asarray(pr.free_b_columns, int),
             tau_u=float(pr.tau_u), tau_s=float(pr.tau_s),
             sigma_a=float(pr.sigma_a), sigma_b=float(pr.sigma_b),
             dim_a=int(pr.dim_a), dim_b=int(pr.dim_b),
             log_R_0=np.asarray(pr.log_R_0, float),
             sigma_R=np.asarray(pr.sigma_R, float))
    print("prior.npz: %d parameters, mu basis %s"
          % (pr.n_params, np.shape(pr.mu_basis)))
    print("wrote to %s" % out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mu-basis", type=Path, default=None)
    ap.add_argument("--fix-omega", nargs="*", default=())
    ap.add_argument("--n-cloud", type=int, default=250)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    main(probe.load(n_cloud=a.n_cloud, pinned=False, fix_s=True,
                    mu_basis=a.mu_basis, fix_omega=tuple(a.fix_omega),
                    quiet=False),
         probe.VPOP / a.out)
