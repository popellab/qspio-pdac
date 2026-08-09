#!/usr/bin/env python
"""How many of the 271 parameters does the emulator's map actually depend on?

Sobol's advantage over iid is asymptotic in ``N`` and exponential in the
dimension: at ``P = 271`` the bound is worthless, and the only thing that can
still justify a low-discrepancy design is low EFFECTIVE dimension -- the map
depending on a handful of parameters and low-order interactions, so that Sobol's
good low-dimensional projections are what the net sees.

Measures it from the Jacobian ``d psi / d log theta`` at pool points, in the
standardised units the net reads. The participation ratio
``(sum s_j)^2 / sum s_j^2`` over per-parameter sensitivity ``s_j`` is the number
of parameters carrying the variation: near 1 means one parameter does everything,
near P means all of them matter equally.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--emulator-dir", type=Path, required=True)
    ap.add_argument("--n-points", type=int, default=256)
    args = ap.parse_args()

    # This file's own workflows/, not the corpus's. --root is a project root,
    # which for any corpus but this one holds no vpop_fit to import.
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    import jax

    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    import vpop_fit
    from vpop_fit import build_mechanism, reorder_arm

    from qsp_inference.vpop.mechanism import arm_forward, load_arm
    from qsp_inference.vpop.predict import patient_cloud

    mech, parts = build_mechanism(args.root, args.emulator_dir,
                                  n_cloud=args.n_points)
    names = list(parts["param_names"])
    mu_0, omega_0, _ = vpop_fit.plug_in(parts)
    lt = patient_cloud(mu_0, jnp.asarray(np.asarray(omega_0, dtype=float)), mech)

    arm_names = list(parts["table"].arms())
    arm = reorder_arm(load_arm(args.emulator_dir / f"emulator_{arm_names[0]}.pt"),
                      names)
    x_sd = jnp.asarray(np.asarray(arm["x_sd"], dtype=float))

    def psi(v):
        # log species: the scale the net was trained on and h_r composes in.
        return jnp.log(arm_forward(arm, v[None, :])[0])

    # Standardised inputs, so a parameter's sensitivity is per training sd and
    # the comparison across parameters is the one the net actually faces.
    J = jax.vmap(jax.jacrev(psi))(lt) * x_sd[None, None, :]
    J = np.asarray(J, dtype=float)
    J = J[np.isfinite(J).all(axis=(1, 2))]
    print(f"{len(J)} points with a finite Jacobian, {J.shape[1]} outputs, "
          f"{J.shape[2]} parameters")

    s = (J ** 2).mean(axis=(0, 1))
    s = s / s.sum()
    pr = 1.0 / (s ** 2).sum()
    order = np.argsort(-s)
    cum = np.cumsum(s[order])
    print(f"\nparticipation ratio {pr:.1f} of {len(s)} parameters")
    for k in (1, 2, 5, 10, 20, 50, 100):
        print(f"  top {k:>3}: {cum[k - 1]:>6.1%} of the sensitivity")
    for frac in (0.5, 0.9, 0.99):
        print(f"  {frac:.0%} of the sensitivity needs "
              f"{int(np.searchsorted(cum, frac) + 1)} parameters")
    print(f"\nmost influential: "
          f"{', '.join(names[j] for j in order[:8])}")

    # Per output, since a map with low effective dimension OUTPUT BY OUTPUT can
    # still touch every parameter once the outputs are pooled.
    per = (J ** 2).mean(axis=0)
    per = per / np.maximum(per.sum(axis=1, keepdims=True), 1e-300)
    prs = 1.0 / (per ** 2).sum(axis=1)
    print(f"per-output participation ratio: median {np.median(prs):.1f}   "
          f"p10 {np.percentile(prs, 10):.1f}   p90 {np.percentile(prs, 90):.1f}")


if __name__ == "__main__":
    main()
