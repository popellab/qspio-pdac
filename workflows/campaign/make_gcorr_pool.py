#!/usr/bin/env python
"""Draw the theta pool for the emulator correction of eq:gcorr. Runs locally.

Unlike ``make_pool``, which draws from the prior, this draws from the region the
emulator is actually read in: the cloud at ``phi_0``, displaced by where NUTS
takes ``mu``. Both spreads are present per row, so the pool spans the union over
the posterior rather than a ball around one point.

Writes ``theta.csv`` and ``pool_meta.json`` in the format ``submit`` ships.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

# n_g = 200 covers the scale error; 50 covers the location error alone and is a
# subsample of the same pool, so one campaign answers both. eq:gcorr also takes
# E_B from these solves.
N_G = 200
SEED = 4041

# Inflation on omega_0. The correction is fitted over this width and eq:gcorr's
# outer loop is governed against it, so it is a recorded quantity rather than a
# tuning knob.
WIDTH_INFLATION = 1.5


def draw_pool(mu_0, L_sigma_1, omega_0, L_R, n_g: int, inflation: float,
              seed: int) -> np.ndarray:
    """``(n_g, P)`` raw theta from the cloud at ``phi_0``, widened both ways.

    Row ``i`` is ``mu_0 + L_sigma_1 xi_i + inflation * omega_0 * (L_R z_i)``, in
    the log domain the composite prior is fitted in, then exponentiated because
    that is what the simulator consumes.

    ``xi`` moves the whole cloud and ``z`` moves a patient within it. Only the
    second is what ``omega`` controls, so inflating ``omega`` alone would leave
    the correction fitted around a single ``mu`` that the sampler walks away
    from. Drawn per row, not once for the pool.

    The seed is deliberately not the run's CRN seed: these solves supply
    ``E_B``, and reusing the cloud rows the correction is fitted to would make
    that covariance optimistic.
    """
    mu_0 = np.asarray(mu_0, dtype=float)
    omega_0 = np.asarray(omega_0, dtype=float)
    L_sigma_1 = np.asarray(L_sigma_1, dtype=float)
    L_R = np.asarray(L_R, dtype=float)
    p = mu_0.shape[0]

    for name, arr, want in (("L_sigma_1", L_sigma_1, (p, p)),
                            ("L_R", L_R, (p, p)),
                            ("omega_0", omega_0, (p,))):
        if arr.shape != want:
            raise ValueError(f"{name} is {arr.shape}, expected {want}")

    rng = np.random.default_rng(seed)
    xi = rng.standard_normal((n_g, p))
    z = rng.standard_normal((n_g, p))

    log_theta = (mu_0[None, :]
                 + xi @ L_sigma_1.T
                 + inflation * omega_0[None, :] * (z @ L_R.T))

    theta = np.exp(log_theta)
    if not np.isfinite(theta).all():
        raise RuntimeError("pool contains non-finite parameter values")
    return theta


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=Path.cwd(),
                    help="pdac-build checkout holding parameters/ and notes/")
    ap.add_argument("--emulator-dir", type=Path, default=None)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--n-g", type=int, default=N_G)
    ap.add_argument("--inflation", type=float, default=WIDTH_INFLATION)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--mu-cov", type=Path, default=None,
                    help="npy Cholesky of the mu spread. Defaults to the "
                         "stage-1 L_sigma_1, which is round 1; pass the Laplace "
                         "factor at the MAP for round 2.")
    args = ap.parse_args()

    import jax

    jax.config.update("jax_enable_x64", True)

    # Through vpop_fit rather than rebuilt here. L_R sets the geometry of the
    # patient cloud and the emulator was trained under it, so a second route to
    # the same prior is the one failure that leaves every number plausible.
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    import vpop_fit

    emulator_dir = args.emulator_dir or args.root / "artifacts/emulator"
    mech, parts = vpop_fit.build_mechanism(args.root, emulator_dir)
    mu_0, omega_0, _ = vpop_fit.plug_in(parts)
    prior, _ = vpop_fit.build_prior(parts, mech)

    from qsp_inference.vpop.assemble import prior_cholesky

    L_R, names = prior_cholesky(parts["prior_spec"])

    L_mu = (np.load(args.mu_cov) if args.mu_cov is not None
            else np.asarray(prior.L_sigma_1))
    round_ = "laplace" if args.mu_cov is not None else "stage1"

    theta = draw_pool(mu_0, L_mu, omega_0, L_R,
                      args.n_g, args.inflation, args.seed)
    if theta.shape != (args.n_g, len(names)):
        raise RuntimeError(f"pool is {theta.shape}, expected {(args.n_g, len(names))}")

    args.out.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(theta, columns=list(names))
    df.insert(0, "sample_index", np.arange(args.n_g, dtype=np.int64))
    csv_path = args.out / "theta.csv"
    df.to_csv(csv_path, index=False)

    meta = {
        "kind": "gcorr",
        "n_total": args.n_g,
        "n_params": len(names),
        "seed": args.seed,
        "inflation": args.inflation,
        "mu_spread": round_,
        "omega_0": float(np.asarray(omega_0)[0]),
        "param_names": list(names),
    }
    (args.out / "pool_meta.json").write_text(json.dumps(meta, indent=2))
    print(f"gcorr pool  {theta.shape}  mu spread {round_}  "
          f"inflation {args.inflation}  -> {csv_path}")


if __name__ == "__main__":
    main()
