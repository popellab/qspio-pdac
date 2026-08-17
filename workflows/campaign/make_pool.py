#!/usr/bin/env python
"""Draw the emulator campaign's theta pool. Runs on the simulation cluster.

The pool is a deterministic function of its inputs, so this reproduces the same
rows from the spec rather than needing them transferred. What moves is the spec
and the small files it hashes.

"The same rows" holds to about 1e-7 relative, not to the bit. GaussianCopulaPrior
returns float32 (it ends .float(), for the torch SBI path), so the mu half carries
seven significant digits and lands differently on different hosts. Measured at
6e-7 in log theta between a laptop and a compute node. That is far below any
solver tolerance and does not matter for the science, but it does mean two hosts
drawing "the same" pool produce files that differ, so compare fingerprints and
n_design rather than checksums.

A row is a PATIENT, not a draw of ``mu``. The fit calls the emulator at
``vartheta_i = mu + D_omega L_R z_i``, so the design has to carry the patient
spread and not only the uncertainty in the centre.

It carries the centre as a MIXTURE over a few ``mu``, not as a draw per row.
Ranging ``mu`` over the stage-1 prior, which this script used to do, gives a law
of covariance ``Sigma_1 + Omega`` whose mass sits nowhere near ``mu_0`` -- the
prior's own centre is the one place a high-dimensional prior draw never lands --
and ``mu_0`` is where the fit runs. See N_COMPONENTS.

The margin and the correlation come from the same functions the fit uses
(``apply_margins``, ``build_omega_corr``) rather than a copy. A pool drawn through
a copy can drift from the fit, and the failure is silent because every number
stays plausible.

Writes ``theta.csv`` (sample_index + 271 parameter columns, the format
``submit_cpp_jobs`` ships) and ``pool_meta.json`` next to it.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import jax

# Before any jax array is made. apply_margins is jax, and jax defaults to float32,
# which would build the pool at ~7 significant digits while the fit calls the
# emulator with float64 theta -- the same pool-and-fit mismatch this module exists
# to avoid, and enough to make the rows differ by ~1e-7 between two machines
# despite the docstring's claim that they do not. vpop_fit and make_gcorr_pool
# both do this already.
jax.config.update("jax_enable_x64", True)

from qsp_inference.priors.inference_prior import PriorSpec, build_prior_pair
from qsp_inference.priors.theta_pool import ThetaPoolSpec
from qsp_inference.vpop.predict import apply_margins, logit_median_coords

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from omega_prior import build_omega_center, build_omega_corr  # noqa: E402
from vpop_fit import TAU_S, print_inputs, resolve_inputs  # noqa: E402

# Campaign defaults. n_total is free: the patient half is iid, so nothing here
# needs a power of two any more.
N_TOTAL = 32768
SEED = 2025
Z_SEED = 8191   # the patient half of the design, independent of the mu half

# Rows appended past the design for scoring the emulator. Now that both halves
# are iid a random split would serve equally, but a separately seeded block keeps
# "held out" unambiguous for nothing, so it stays.
N_SCORE = 4096
SCORE_SEED = 4243

# "Widening the design is cheap and one-way" is what this used to say, and it is
# why the 2026-08b pool taught the emulator nothing about the region the fit
# reads. Width is not coverage in 271 dimensions. ``r^2 = sum_j z_j^2`` has mean
# P and spread ``sqrt(2P)``, so a Gaussian holds its mass on a shell at
# ``sqrt(P) +- 0.71`` and leaves its own interior empty; widening moves that
# shell outward, away from the evaluation point, rather than filling anything in.
# Measured on 2026-08b: pool rows at radius 16.43, p10 15.45, against
# ``sqrt(271) = 16.46``, and the fit's cloud at 6.50. Every marginal agreed. The
# two measures did not overlap.
#
# So the design is a MIXTURE of narrow clouds rather than one wide one. Component
# 0 is ``(mu_0, width 1)``, the point the fit runs at, and is therefore covered
# exactly whatever the other components do. The rest hedge for where the sampler
# takes mu, and for s.
N_COMPONENTS = 32
MU_SCALE = 0.25
MU_SEED = 6151

# The width hedge, and NOT the model's TAU_S, which is what this used to borrow.
# The two answer different questions. TAU_S is the prior on s: what the fit
# believes before it reads a row. This is how far the emulator has to stay
# accurate while the sampler moves s, and a hedge that only covers its own prior
# fails exactly when the corpus disagrees with that prior.
#
# On pdac the corpus does disagree. eq:ratio at the plug-in reports a mean
# shortfall of -0.851 log units, so the width rows pull omega toward
# exp(-0.851) = 0.43 of omega_0, which is 2.8 prior sd of s. Drawn at
# TAU_S = 0.30 the 32 components spanned 0.59 to 1.61 on pool_2026-08c, so the
# place the fit is being pulled toward sat outside the training set entirely.
#
# 0.50 spans roughly 0.42 to 2.4 over 32 draws, which covers it. Raising it
# further is not free: the components ARE the training density, so a wider hedge
# is a thinner one everywhere, and component 0 is the only width the fit is
# guaranteed exactly.
POOL_TAU_S = 0.50


def build_spec(inputs, n_total: int, seed: int) -> ThetaPoolSpec:
    """The prior the design is built from, and its fingerprint.

    No vary policy, no tempering, no restriction.

    Each omission is a decision. ``vary_policy`` pinned ~220 of 271 parameters,
    which is what stopped the emulator from ever seeing those directions move,
    and the draft requires every parameter to vary: a design that pinned one
    would leave the likelihood undefined along it rather than merely flat.
    ``proposal_temperature`` stays 1 because the widening this design needs is
    the patient spread, applied below, not a hotter prior on the centre.
    The restriction classifier is off so the design covers the whole prior and
    the solver failures come back labelled, which is what eq:elig wants.
    """
    prior = PriorSpec(
        priors_csv=str(inputs.priors_csv),
        submodel_priors_yaml=str(inputs.submodel_priors),
        derived_yaml=str(inputs.derived_priors),
        proposal_temperature=1.0,
    )
    return ThetaPoolSpec(
        prior=prior,
        seed=seed,
        n_total=n_total,
        sampler="iid",
        restriction_classifier_dir=None,
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=Path.cwd(),
                    help="pdac-build checkout holding parameters/ and notes/")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--n-total", type=int, default=N_TOTAL)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--n-score", type=int, default=N_SCORE,
                    help="rows appended past the design, drawn iid, for scoring")
    ap.add_argument("--score-seed", type=int, default=SCORE_SEED)
    ap.add_argument("--z-seed", type=int, default=Z_SEED,
                    help="seed for the patient half of the design")
    ap.add_argument("--n-components", type=int, default=N_COMPONENTS,
                    help="mixture components; component 0 is always (mu_0, 1)")
    ap.add_argument("--mu-scale", type=float, default=MU_SCALE,
                    help="displacement of the other centres, as a fraction of "
                         "the prior spread. Tight on purpose: too wide is the "
                         "failure this replaces, and the outer loop can widen it")
    ap.add_argument("--pool-tau-s", type=float, default=POOL_TAU_S,
                    help="log-sd of the components' width multipliers. Covers "
                         "where the sampler can take s, which is NOT the same as "
                         "s's own prior TAU_S: run --stage identify's width gate "
                         "first and make sure this reaches the omega it asks for")
    ap.add_argument("--mu-seed", type=int, default=MU_SEED)
    args = ap.parse_args()

    # The same manifest the fit resolves, so the pool and the fit cannot read
    # different files for the same thing.
    inputs = resolve_inputs(args.root)
    print_inputs(args.root, inputs)
    spec = build_spec(inputs, args.n_total, args.seed)
    names = list(build_prior_pair(spec.prior, verbose=False).param_names)
    P = len(names)

    args.out.mkdir(parents=True, exist_ok=True)

    # The mu half: K centres, assigned round-robin, NOT one draw per row from
    # Sigma_1. See N_COMPONENTS above for why the per-row prior draw is the bug.
    #
    # The centres are part of the law, not of the sample, so the scoring block
    # shares them and stays an independent draw: what makes it independent is its
    # own z, which is drawn iid below.
    from qsp_inference.vpop.mechanism import prior_cholesky

    L_sig, chol_names = prior_cholesky(spec.prior)
    if list(chol_names) != names:
        raise RuntimeError(
            "prior_cholesky returned a different parameter order than the prior; "
            "every matrix here is indexed by parameter and a permutation is silent"
        )
    # Read before the centres are built, because a logit-margin parameter's mu is
    # the logit of its median and the centres are displacements from mu_0 in that
    # coordinate. Root-relative, like the fit's. Called with no path these read
    # THIS checkout's role table and loadings whatever --root says, so a different
    # corpus got 0.35 everywhere and R_bp = I while the fit got its own: the pool
    # would then be drawn around a different cloud than the one it is read at.
    omega_0, omega_prov = build_omega_center(names,
                                             overrides_path=inputs.omega_roles)
    logit_mask = np.array([e.scale == "logit" for e in omega_prov])

    mu_0 = np.array([m.ppf(0.5)
                     for m in build_prior_pair(spec.prior, verbose=False)
                     .prior._marginals], dtype=float)
    # The coordinate apply_margins reads mu in, and the same helper the fit calls.
    # Drawn from the untransformed mu_0 the pool would sit at a different median
    # than the fit's operating point, which is invisible in every number downstream.
    mu_0, _ = logit_median_coords(mu_0, np.ones_like(mu_0), logit_mask)

    n_rows = args.n_total + args.n_score
    mix = np.random.default_rng(args.mu_seed)
    centres = (mu_0[None, :]
               + args.mu_scale * (mix.standard_normal((args.n_components, P))
                                  @ np.asarray(L_sig, dtype=float).T))
    widths = np.exp(args.pool_tau_s * mix.standard_normal(args.n_components))
    # The fit's own operating point, exactly, and first so it survives any
    # later change to how the rest are drawn.
    centres[0] = mu_0
    widths[0] = 1.0
    # Half the scoring block sits at component 0. It is the block E_B is measured
    # on and the block the held-out R2 is read from, and both of those questions
    # are about the operating point rather than about the hedge. Cycling the whole
    # tail through 32 components leaves 1/32 of it there: on pool_2026-08c that
    # was 512 rows, 213 after attrition, against a 200-row floor.
    component = np.arange(n_rows) % args.n_components
    if args.n_score:
        tail = np.arange(args.n_total, n_rows)
        half = args.n_total + args.n_score // 2
        component[tail] = np.where(
            tail < half, 0, tail % max(args.n_components - 1, 1) + 1)
    mu_rows = centres[component]
    width_of_row = widths[component]

    # The patient half: the elicited between-patient correlation. omega_0 and the
    # logit mask are read above, before the centres that depend on the coordinate.
    R_bp, bp_axes = build_omega_corr(names, axes_path=inputs.omega_axes,
                                     loadings_path=inputs.omega_loadings)
    L_bp = np.linalg.cholesky(R_bp)

    # iid, not Sobol. Low discrepancy is asymptotic in N and exponential in the
    # dimension, and at P = 271 the bound says nothing for any N that can be
    # simulated; the effective dimension of the map is what would have to be
    # small instead. Three things cost more than it returned. Two separately
    # scrambled sequences are not independent of each other -- scrambling
    # randomises which value lands in each stratum, not the order the sequence
    # walks them -- so pairing them coordinate-wise reached |corr| 0.99 and made
    # the patient deviation correlate -0.83 with the mu draw. n_total silently
    # degraded to an unbalanced design at any size that was not a power of two,
    # warning once on stderr and otherwise behaving normally. And the mixture
    # finishes it: a component takes every K-th row, and an arbitrary subset of a
    # low-discrepancy set is not one, so the property never reached the clouds
    # that needed it. About 80% of the design is refused by the simulator on top
    # of that, which restricts the point set and takes the guarantee with it.
    z = np.random.default_rng(args.z_seed).standard_normal((args.n_total, P))
    if args.n_score:
        z = np.concatenate([
            z, np.random.default_rng(args.score_seed).standard_normal((args.n_score, P))])
    zL = z @ L_bp.T

    # The width rides on zL rather than on omega, because it varies per row and
    # apply_margins takes one omega for the pool. Same product either way, and it
    # stays inside the logit branch's nonlinearity where it belongs.
    theta = np.asarray(np.exp(apply_margins(
        mu_rows, omega_0, zL * width_of_row[:, None], logit_mask)))

    if theta.shape != (args.n_total + args.n_score, P):
        raise RuntimeError(f"pool is {theta.shape}, expected {(args.n_total + args.n_score, P)}")
    if not np.isfinite(theta).all():
        raise RuntimeError("pool contains non-finite parameter values")
    if (theta <= 0).any():
        raise RuntimeError("pool contains non-positive parameter values")
    over = theta[:, logit_mask] >= 1.0
    if over.any():
        bad = [n for n, m in zip(names, logit_mask) if m][int(np.argmax(over.any(axis=0)))]
        raise RuntimeError(
            f"a logit-margin parameter left its bound ({bad}); the margin cannot "
            f"do that, so the mask and omega are out of step with the fit"
        )

    df = pd.DataFrame(theta, columns=names)
    df.insert(0, "sample_index", np.arange(args.n_total + args.n_score, dtype=np.int64))
    csv_path = args.out / "theta.csv"
    df.to_csv(csv_path, index=False)

    # The pool now depends on omega and the correlation as well as the prior, so
    # the fingerprint has to say so or a stale campaign looks current.
    meta = {
        "fingerprint": spec.fingerprint(),
        # n_total is every row to simulate, so submit.py needs no change. The
        # design is rows [0, n_design) and the scoring block is the tail.
        "n_total": args.n_total + args.n_score,
        "n_design": args.n_total,
        "n_score": args.n_score,
        "score_seed": args.score_seed,
        "score_draw": "iid from the same law; NOT a split of the design",
        "n_params": P,
        "seed": args.seed,
        "z_seed": args.z_seed,
        "sampler": "iid",
        "proposal_temperature": spec.prior.proposal_temperature,
        "restricted": spec.is_restricted,
        "draw": "patients: K centres, component 0 at (mu_0, 1), then omega with "
                "R_bp around each",
        "n_components": args.n_components,
        "mu_scale": args.mu_scale,
        "pool_tau_s": args.pool_tau_s,
        "mu_seed": args.mu_seed,
        "width_of_row": [float(w) for w in width_of_row],
        # mu_0 travels as a VECTOR, not as a hash, and the fit reads it as a
        # distance. omega_0 and R_bp are hashed because they are elicited and
        # change as a block; mu_0 is a stage-1 posterior and moves a little on
        # every refit, so equality would fail constantly and be ignored, which is
        # worse than not checking. What matters is whether a coordinate left the
        # pool's coverage: pdac's k_PSC_to_iCAF moved 14 log units, 28 pool-sd,
        # while the median parameter moved 0.03, and every hash here passed.
        "mu_0": [float(m) for m in np.asarray(mu_0)],
        # Per coordinate, the sd of log theta over the whole drawn pool: the
        # hedge and the patient spread together, in the coordinate mu lives in.
        # The denominator of that distance.
        "coverage_sd": [float(s) for s in np.log(theta).std(axis=0)],
        "omega_0_sha": hashlib.sha256(np.asarray(omega_0).tobytes()).hexdigest()[:16],
        # Beside the hash, because a hash cannot say WHICH WAY a width moved and
        # the two directions are not the same risk. Widening puts the fit's cloud
        # outside the pool the emulator learned, which is what the hash exists to
        # stop. Narrowing makes it a subset: the emulator still interpolates, and
        # E_B measured on the wider cloud overstates its own error, so V comes out
        # inflated rather than flattered. A width that only ever tightens should
        # not strand a pool that cost a campaign to draw.
        "omega_0": [float(w) for w in np.asarray(omega_0)],
        "R_bp_sha": hashlib.sha256(np.asarray(R_bp).tobytes()).hexdigest()[:16],
        "bp_axes": bp_axes,
        "n_logit": int(logit_mask.sum()),
        "param_names": names,
    }
    (args.out / "pool_meta.json").write_text(json.dumps(meta, indent=2))
    print(f"pool {spec.fingerprint()}  {theta.shape} "
          f"({args.n_total} design + {args.n_score} scoring)  -> {csv_path}")


if __name__ == "__main__":
    main()
