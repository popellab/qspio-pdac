"""Stage 1. The design the simulator runs, drawn from stage 0's prior.

The draw itself is :func:`vpop.pool.training_pool`, which is the mixture design
with its constants settled in code. This stage is the writer: it puts
``theta.csv`` and ``pool_meta.json`` where ``workflows/campaign/submit.py`` and
``reduce_species.py`` already expect them, so stages 2 and 3 need no change and
stay where they are.

**A row is a PATIENT, not a draw of mu.** The fit calls the surrogate at
``mu + D_omega L_R z``, so the design has to carry the patient spread and not
only the uncertainty in the centre.

**Width is not coverage.** ``r^2 = sum_j z_j^2`` has mean ``P`` and spread
``sqrt(2P)``, so in 271 dimensions a Gaussian holds its mass on a shell at
``sqrt(P) +- 0.71`` and leaves its own interior empty. Widening a single
component moves that shell OUTWARD, away from the point the fit evaluates at.
Measured on the pool this replaced: rows at radius 16.43 (p10 15.45) against
``sqrt(271) = 16.46``, while the fit's cloud sat at 6.50 -- fourteen shell-widths
apart, with every marginal in agreement and the centre matching to 0.002 sd. That
pool taught the surrogate nothing about the region the fit reads, and it cost a
readout IQR of ~10 log units at ``phi_0`` against the simulator's 2.8. So the
design is a mixture of narrow clouds with component 0 at ``(mu_0, 1)`` exactly.
If the sampler walks past the components, add components or widen ``MU_SCALE``;
do NOT raise a width.

``pool_meta.json`` carries ``omega_0_sha`` and ``R_bp_sha`` because the pool now
depends on the elicited widths and the between-patient correlation as well as on
the marginals, and without them a stale campaign looks current. It also carries
``mu_0`` and ``coverage_sd`` as vectors rather than hashes: ``mu_0`` is a stage-1
posterior that moves a little on every refit, so equality would fail constantly
and be ignored, which is worse than not checking. What matters is whether a
coordinate left the pool's coverage -- pdac's ``k_PSC_to_iCAF`` once moved 14 log
units, 28 pool-sd, while the median parameter moved 0.03 and every hash passed.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from campaign.config import Config
from vpop.ladder import (read_meta, sha256_array, sha256_config, stage_dir,
                         write_meta)
from campaign.stages import prior as prior_stage

__all__ = ["run", "load_meta"]


def run(cfg: Config) -> Path:
    """Draw the pool and write it where stage 2 will find it."""
    import jax

    jax.config.update("jax_enable_x64", True)

    from vpop.pool import (MU_SCALE, N_COMPONENTS, POOL_TAU_S, training_pool,
                           write_pool)

    prior = prior_stage.load(cfg)
    pmeta = read_meta(cfg, "prior")
    n_design = int(cfg.pool["n_design"])
    n_score = int(cfg.pool["n_score"])

    design = training_pool(prior, n_design=n_design, n_score=n_score,
                           seed=int(cfg.pool["seed"]))
    theta, names = design.theta, list(design.names)
    P = len(names)
    out = stage_dir(cfg, "pool")

    # vpop writes it and vpop reads it back, so the natural units the simulator
    # takes and the log units every consumer wants are one exp/log pair inside
    # the library rather than a convention this stage has to keep.
    write_pool(out / "theta.csv", design)

    meta = {
        # The DRAWN ROWS, not the prior they came from. The prior's fingerprint
        # does not move when n_design does, so a pool redrawn at twice the size
        # kept the same one -- and simulate, reduce and train all record
        # `stage:pool` and would have read `skip: current` against chunks for a
        # pool that no longer existed. Every array the right shape, every value
        # plausible, and the surrogate trained on half a design.
        "fingerprint": sha256_array(theta),
        "prior_fingerprint": pmeta["fingerprint"],
        # Every row to simulate, so stage 2 needs no special handling. The design
        # is rows [0, n_design) and the scoring block is the tail.
        "n_total": theta.shape[0],
        "n_design": n_design,
        "n_score": n_score,
        "score_draw": "iid from the same law; NOT a split of the design. Half of "
                      "it sits at component 0, the operating point.",
        "n_params": P,
        "seed": int(cfg.pool["seed"]),
        "sampler": "iid",
        "draw": f"patients: {N_COMPONENTS} centres, component 0 at (mu_0, 1), "
                f"then omega with R_bp around each",
        "n_components": N_COMPONENTS,
        "mu_scale": MU_SCALE,
        "pool_tau_s": POOL_TAU_S,
        # Which mixture component drew each row. The old meta carried
        # width_of_row instead; the component is the same statement and indexes
        # the scoring block's operating-point half, which is what gets read.
        "component": [int(c) for c in design.component],
        "mu_0": [float(m) for m in prior.mu_0],
        # Per coordinate, the sd of log theta over the whole drawn pool: the
        # hedge and the patient spread together, in the coordinate mu lives in.
        # The denominator of the distance a later stage measures mu against.
        "coverage_sd": [float(s) for s in np.log(theta).std(axis=0)],
        "omega_0_sha": pmeta["omega_0_sha"],
        # Beside the hash, because a hash cannot say WHICH WAY a width moved, and
        # the two directions are not the same risk. Widening puts the fit's cloud
        # outside the pool the surrogate learned, which is what the hash exists
        # to stop. Narrowing makes it a subset: the surrogate still interpolates,
        # and E_B measured on the wider cloud overstates its own error, so V
        # comes out inflated rather than flattered.
        "omega_0": [float(w) for w in prior.omega_0],
        "R_bp_sha": pmeta["R_bp_sha"],
        "n_logit": 0 if prior.logit is None else int(np.sum(prior.logit)),
        "param_names": names,
    }
    (out / "pool_meta.json").write_text(json.dumps(meta, indent=2))

    write_meta(cfg, "pool", {
        "fingerprint": sha256_array(theta),
        "reads": {"stage:prior": pmeta["fingerprint"],
                  "config:pool": sha256_config(cfg, "pool")},
        "n_total": theta.shape[0], "n_design": n_design, "n_score": n_score,
        "n_params": P,
    })
    radius = np.linalg.norm((np.log(theta) - prior.mu_0) / prior.omega_0, axis=1)
    print(f"pool           {theta.shape[0]} rows ({n_design} design + {n_score} "
          f"scoring), {P} parameters, {N_COMPONENTS} components")
    print(f"  radius       median {np.median(radius):.2f}, p10 "
          f"{np.percentile(radius, 10):.2f}, against sqrt(P) = {np.sqrt(P):.2f}")
    print(f"  -> {out}")
    return out


def load_meta(cfg: Config) -> dict:
    """``pool_meta.json``, which stages 3 and 4 need and which does NOT live
    beside the reduced parquets -- it sits next to ``theta.csv``. Getting that
    wrong is how a training run loses ``n_design`` and silently scores on a split
    of its own design instead of on the independent block."""
    read_meta(cfg, "pool")
    return json.loads((cfg.out / "pool" / "pool_meta.json").read_text())
