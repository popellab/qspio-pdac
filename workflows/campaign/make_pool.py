#!/usr/bin/env python
"""Draw the emulator campaign's theta pool. Runs on the simulation cluster.

The pool is a deterministic function of :class:`ThetaPoolSpec`, so this produces
the same rows anywhere it runs and nothing has to be transferred to get them.
What moves is the spec and the small files it hashes.

Writes ``theta.csv`` (sample_index + 271 parameter columns, the format
``submit_cpp_jobs`` ships) and ``pool_meta.json`` next to it.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from qsp_inference.priors.inference_prior import PriorSpec, build_prior_pair
from qsp_inference.priors.theta_pool import ThetaPoolSpec, get_theta_pool

# Campaign defaults. n_total is a power of two because Sobol's balance holds for
# 2**m and a truncated sequence gives up most of what the sampler is for.
N_TOTAL = 32768
SEED = 2025


def build_spec(root: Path, n_total: int, seed: int) -> ThetaPoolSpec:
    """The campaign's pool spec. No vary policy, no tempering, no restriction.

    Each omission is a decision. ``vary_policy`` pinned ~220 of 271 parameters,
    which is what stopped the emulator from ever seeing those directions move.
    ``proposal_temperature`` stays 1 so the training support is the prior itself.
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
    ap.add_argument("--cache-dir", type=Path, default=None,
                    help="theta pool cache; defaults to <out>/theta_pools")
    args = ap.parse_args()

    spec = build_spec(args.root, args.n_total, args.seed)
    names = list(build_prior_pair(spec.prior, verbose=False).param_names)

    args.out.mkdir(parents=True, exist_ok=True)
    cache = args.cache_dir or (args.out / "theta_pools")
    theta = get_theta_pool(spec, cache_dir=cache)

    if theta.shape != (args.n_total, len(names)):
        raise RuntimeError(f"pool is {theta.shape}, expected {(args.n_total, len(names))}")
    if not np.isfinite(theta).all():
        raise RuntimeError("pool contains non-finite parameter values")

    df = pd.DataFrame(theta, columns=names)
    df.insert(0, "sample_index", np.arange(args.n_total, dtype=np.int64))
    csv_path = args.out / "theta.csv"
    df.to_csv(csv_path, index=False)

    meta = {
        "fingerprint": spec.fingerprint(),
        "n_total": args.n_total,
        "n_params": len(names),
        "seed": args.seed,
        "sampler": spec.sampler,
        "proposal_temperature": spec.prior.proposal_temperature,
        "restricted": spec.is_restricted,
        "param_names": names,
    }
    (args.out / "pool_meta.json").write_text(json.dumps(meta, indent=2))
    print(f"pool {spec.fingerprint()}  {theta.shape}  -> {csv_path}")


if __name__ == "__main__":
    main()
