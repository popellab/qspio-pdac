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

A row is a PATIENT, not a draw of ``mu``. The draft is explicit about this under
"Where g-hat is trained": the fit calls the emulator at ``vartheta_i = mu +
D_omega L_R z_i``, the ``mu`` part ranges over the stage-1 prior and the ``z_i``
part spreads patients around it, so the values it is asked about have covariance
about ``Sigma_1 + Omega`` and the design has to be drawn from that law. Drawing
from ``Sigma_1`` alone -- which this script used to do -- trains the surrogate on
the uncertainty in the population centre and never on the spread around it, then
evaluates it on both.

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
from dataclasses import replace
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
from qsp_inference.priors.theta_pool import ThetaPoolSpec, get_theta_pool
from qsp_inference.vpop.predict import apply_margins

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from omega_prior import build_omega_center, build_omega_corr  # noqa: E402
from vpop_fit import TAU_S  # noqa: E402

# Campaign defaults. n_total is a power of two because Sobol's balance holds for
# 2**m and a truncated sequence gives up most of what the sampler is for.
N_TOTAL = 32768
SEED = 2025
Z_SEED = 8191   # the patient half of the design, independent of the mu half

# Rows appended past the design, drawn iid from the same law, for scoring the
# emulator. The draft: "Score the emulator on an independent draw from the same
# law, not on a split of the design, since a low-discrepancy sequence leaves its
# halves interleaved." A random split of a Sobol design holds out points that sit
# BETWEEN training points, so it measures interpolation between near-neighbours
# and reports an R2 the fit will not see.
#
# iid and not Sobol, for both halves. A second Sobol sequence would put scoring
# row i within a whisker of design row i -- the coordinates pair at |corr| up to
# 0.99 -- which is near-duplication and worse than the split it replaces. Low
# discrepancy buys coverage for a design; a scoring set only has to be honest.
N_SCORE = 4096
SCORE_SEED = 4243

# The draft asks for the design "widened to cover the flanks and to allow for s
# making the population wider than omega_0". s ~ N(0, TAU_S) scales every width by
# exp(s), so drawing at exp(2 TAU_S) puts the design at the +2sd population rather
# than the median one. Widening the design is cheap and one-way: a surrogate asked
# outside its training range fails silently, one asked inside a wider range is
# merely less dense.
WIDTH_FACTOR = float(np.exp(2.0 * TAU_S))


def build_spec(root: Path, n_total: int, seed: int) -> ThetaPoolSpec:
    """The mu half of the design. No vary policy, no tempering, no restriction.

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
        priors_csv=str(root / "parameters/pdac_priors.csv"),
        submodel_priors_yaml=str(root / "notes/calibration/submodel_priors.yaml"),
        derived_yaml=str(root / "parameters/derived_priors.yaml"),
        proposal_temperature=1.0,
    )
    return ThetaPoolSpec(
        prior=prior,
        seed=seed,
        n_total=n_total,
        sampler="sobol",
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
    ap.add_argument("--width-factor", type=float, default=WIDTH_FACTOR,
                    help="scale on omega_0, so the design covers a population "
                         "wider than the median one (see WIDTH_FACTOR)")
    ap.add_argument("--cache-dir", type=Path, default=None,
                    help="theta pool cache; defaults to <out>/theta_pools")
    args = ap.parse_args()

    spec = build_spec(args.root, args.n_total, args.seed)
    names = list(build_prior_pair(spec.prior, verbose=False).param_names)
    P = len(names)

    args.out.mkdir(parents=True, exist_ok=True)
    cache = args.cache_dir or (args.out / "theta_pools")

    # The mu half: one draw of the population centre per row, from Sigma_1.
    mu_pool = np.asarray(get_theta_pool(spec, cache_dir=cache))
    if mu_pool.shape != (args.n_total, P):
        raise RuntimeError(f"mu pool is {mu_pool.shape}, expected {(args.n_total, P)}")
    if not np.isfinite(mu_pool).all() or (mu_pool <= 0).any():
        raise RuntimeError("mu pool contains non-positive or non-finite values")
    mu_rows = np.log(mu_pool)

    # The scoring block's mu half: the same law, drawn iid.
    if args.n_score:
        score_spec = replace(spec, seed=args.score_seed,
                             n_total=args.n_score, sampler="iid")
        mu_score = np.asarray(get_theta_pool(score_spec, cache_dir=cache))
        if not np.isfinite(mu_score).all() or (mu_score <= 0).any():
            raise RuntimeError("scoring mu pool contains non-positive or non-finite values")
        mu_rows = np.concatenate([mu_rows, np.log(mu_score)])

    # The patient half: Omega, with the elicited between-patient correlation.
    omega_0, omega_prov = build_omega_center(names)
    logit_mask = np.array([e.scale == "logit" for e in omega_prov])
    R_bp, bp_axes = build_omega_corr(names)
    L_bp = np.linalg.cholesky(R_bp)

    # Sobol, then the rows PERMUTED. The permutation is the whole point. Two
    # scrambled Sobol sequences are not independent of each other even at
    # different seeds: scrambling randomises which value lands in each stratum but
    # not the order the sequence walks them in, so pairing row i of one with row i
    # of the other makes coordinate j of each nearly a monotone function of the
    # other. Measured at 1024 x 271: mean |corr| 0.63, max 0.99, 201 of 271
    # coordinates above 0.5. Sobol's guarantee is within one sequence across its
    # dimensions and says nothing about two separately constructed ones.
    #
    # Pairing that way made the patient deviation correlate -0.83 with the mu draw,
    # and the tight parameters came out NARROWER than the prior alone -- adding
    # patient variation cannot do that, and it is the exact failure this pool
    # exists to prevent.
    #
    # Permuting the rows leaves the point set untouched, so each half keeps its
    # stratification, and turns the pairing into a random matching. The textbook
    # alternative is one sequence over all 2P dimensions, the first P feeding the
    # copula and the second P feeding this; that needs the latents injected into
    # the prior rather than drawn inside it, so it is a change to qsp-inference.
    from scipy.stats import norm, qmc

    u = qmc.Sobol(d=P, scramble=True, seed=args.z_seed).random(args.n_total)
    z = norm.ppf(np.clip(u, 1e-12, 1 - 1e-12))
    z = z[np.random.default_rng(args.z_seed).permutation(args.n_total)]
    if args.n_score:
        z = np.concatenate([
            z, np.random.default_rng(args.score_seed).standard_normal((args.n_score, P))])
    zL = z @ L_bp.T

    theta = np.asarray(np.exp(apply_margins(
        mu_rows, omega_0 * args.width_factor, zL, logit_mask)))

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
        "sampler": spec.sampler,
        "proposal_temperature": spec.prior.proposal_temperature,
        "restricted": spec.is_restricted,
        "draw": "patients: mu ~ Sigma_1, then omega with R_bp around each",
        "width_factor": args.width_factor,
        "omega_0_sha": hashlib.sha256(np.asarray(omega_0).tobytes()).hexdigest()[:16],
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
