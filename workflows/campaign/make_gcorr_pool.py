#!/usr/bin/env python
"""Draw the theta pool for the emulator correction of eq:gcorr. Runs locally.

Draws from the region the emulator is actually read in: the cloud at ``phi_0``,
hedged for where NUTS takes ``mu`` and for ``s``. Same construction as
``make_pool`` and for the same reason -- a MIXTURE of narrow clouds with an atom
at ``(mu_0, 1)``, not one wide Gaussian, since a wide Gaussian in 271 dimensions
holds no mass at its own centre and ``mu_0`` is where the correction is applied.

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

# Spread of the components' widths about omega_0, as a log-scale factor: a
# component's width is exp(log(WIDTH_SPREAD) * eta). Replaces WIDTH_INFLATION,
# which multiplied EVERY row by 1.5 and so moved the whole pool off the cloud it
# was meant to correct rather than bracketing it. The correction is fitted over
# this spread and eq:gcorr's outer loop is governed against it, so it stays a
# recorded quantity rather than a tuning knob.
WIDTH_SPREAD = 1.5

# Components, and how far their centres move as a fraction of the stage-1 spread.
# Component 0 is (mu_0, 1) exactly, so the point the correction is applied at is
# covered whatever the others do. See make_pool's N_COMPONENTS for the geometry.
N_COMPONENTS = 16
MU_SCALE = 0.25


def draw_pool(mu_0, L_sigma_1, omega_0, L_R, n_g: int, width_spread: float,
              seed: int, logit_mask=None, mu_scale: float = MU_SCALE,
              n_components: int = N_COMPONENTS) -> np.ndarray:
    """``(n_g, P)`` raw theta from the cloud at ``phi_0``, widened both ways.

    Row ``i`` belongs to component ``i % n_components``, which carries a centre
    and a width. Component 0 is ``(mu_0, 1)``. The patient is that centre
    displaced by ``w_k * omega_0 * (L_R z_i)``, through the fit's own margin,
    then exponentiated because that is what the simulator consumes.

    A mixture and not one Gaussian. ``xi`` moves the whole cloud and ``z`` moves
    a patient within it, and both spreads have to be present or the correction is
    fitted around a single ``mu`` the sampler walks away from -- but adding them
    per row makes one wide law whose mass avoids ``mu_0`` entirely. Components
    keep the hedge and cost nothing at the operating point.

    ``mu_scale`` is a fraction of the stage-1 spread, not a multiple: at 1.0 the
    displacement is the full prior, whose mass sits nowhere near ``mu_0``.

    ``apply_margins``, not ``exp``. A parameter bounded on (0, 1) has a log-odds
    omega, and exponentiating a Gaussian ignores that: the pool this replaced put
    ``Emax_Cy_Treg`` over its bound in 33.5% of rows and reached 13 for a
    per-contact probability. The fit cannot produce such a patient, so the
    correction was fitted where it is never applied.

    The seed is deliberately not the run's CRN seed: these solves supply
    ``E_B``, and reusing the cloud rows the correction is fitted to would make
    that covariance optimistic.
    """
    from qsp_inference.vpop.predict import apply_margins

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
    centres = mu_0[None, :] + mu_scale * (
        rng.standard_normal((n_components, p)) @ L_sigma_1.T)
    widths = np.exp(np.log(width_spread) * rng.standard_normal(n_components))
    centres[0] = mu_0
    widths[0] = 1.0
    component = np.arange(n_g) % n_components

    z = rng.standard_normal((n_g, p))
    theta = np.asarray(np.exp(apply_margins(
        centres[component], omega_0,
        widths[component][:, None] * (z @ L_R.T), logit_mask)))

    if not np.isfinite(theta).all():
        raise RuntimeError("pool contains non-finite parameter values")
    if (theta <= 0).any():
        raise RuntimeError("pool contains non-positive parameter values")
    if logit_mask is not None and np.asarray(logit_mask).any():
        mask = np.asarray(logit_mask, dtype=bool)
        if (theta[:, mask] >= 1.0).any():
            raise RuntimeError(
                "a logit-margin parameter left its bound; the margin cannot do "
                "that, so the mask and omega are out of step with the fit")
    return theta


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=Path.cwd(),
                    help="pdac-build checkout holding parameters/ and notes/")
    ap.add_argument("--emulator-dir", type=Path, default=None)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--n-g", type=int, default=N_G)
    ap.add_argument("--width-spread", type=float, default=WIDTH_SPREAD)
    ap.add_argument("--n-components", type=int, default=N_COMPONENTS)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--mu-scale", type=float, default=MU_SCALE,
                    help="displacement of the centres, as a fraction of the "
                         "stage-1 spread (see MU_SCALE)")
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

    names = list(parts["param_names"])

    # mech.L_R, not a second route to it. prior_cholesky is the EPISTEMIC factor
    # and eq:crn's correlation moved off it to build_omega_corr; reading it here
    # gave the pool's patients a correlation the fit does not use, which is the
    # exact failure the comment above warns about.
    L_R = np.asarray(mech.L_R, dtype=float)
    logit_mask = None if mech.logit is None else np.asarray(mech.logit, dtype=bool)

    L_mu = (np.load(args.mu_cov) if args.mu_cov is not None
            else np.asarray(prior.L_sigma_1))
    round_ = "laplace" if args.mu_cov is not None else "stage1"

    theta = draw_pool(mu_0, L_mu, omega_0, L_R,
                      args.n_g, args.width_spread, args.seed,
                      logit_mask=logit_mask, mu_scale=args.mu_scale,
                      n_components=args.n_components)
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
        "width_spread": args.width_spread,
        "n_components": args.n_components,
        "mu_scale": args.mu_scale,
        "L_R": "mech.L_R (build_omega_corr), not the epistemic factor",
        "mu_spread": round_,
        "omega_0": float(np.asarray(omega_0)[0]),
        "param_names": list(names),
    }
    (args.out / "pool_meta.json").write_text(json.dumps(meta, indent=2))
    print(f"gcorr pool  {theta.shape}  mu spread {round_}  "
          f"{args.n_components} components  width spread {args.width_spread}  "
          f"-> {csv_path}")


if __name__ == "__main__":
    main()
