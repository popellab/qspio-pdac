"""Stage 9. The posterior. eq:post, as ArviZ ``InferenceData``.

The expensive rung, and the only one that samples. Everything it needs was
frozen by the three before it: :mod:`campaign.stages.problem` holds ``V``'s
addends and ``T-hat``, :mod:`campaign.stages.basis` holds the span, and
:mod:`campaign.stages.mechanism` rebuilds the forward map.

**``V`` is re-assembled here, and this is the one place it gains
``truncation_V``.** A reduced fit samples ``mu_c`` and holds the span's
complement at ``mu_0``. That complement was not learned, it was declared
unmeasured, so its prior variance belongs in ``V`` -- otherwise the rows pull as
though those directions were known exactly, and the fit reports the intervals of
a model that measured 271 parameters with 122 rows. Stage 7 kept ``V^boot``,
``E_B`` and ``eta`` as separate addends precisely so this could be added without
re-bootstrapping, and re-ridging an already-ridged ``V`` is not the same
operation.

**The sampler is WALNUTS and that is not a preference.** This fit is gated --
the surrogate carries a status head and eq:elig weights every row by it -- and
numpyro cannot sample a gated posterior: the step size collapses about 5000x
against its own ungated control, pinned at the depth cap, so the trajectories
are truncated and the chain is not sampling the posterior however long it runs.
:mod:`vpop.samplers` carries the measurement and the reason. The cost is about
2.6x wall clock, a third to a half of the effective sample size, and no
divergence count -- WALNUTS reports nothing per draw, so this fit carries ``lp``
and a per-chain step size and nothing else. R-hat, ESS, ``summary``, LOO and the
predictive checks are all functions of the draws and still work.

**Nothing here gates on convergence.** The run prints R-hat and ESS because a
twelve-hour job should say what happened, and stops there: whether a fit is good
enough is a reading of the whole posterior against the corpus, not a threshold
this stage is entitled to apply.
"""
from __future__ import annotations

import time
from pathlib import Path

import numpy as np

from campaign.config import Config
from campaign.stages import basis as basis_stage
from campaign.stages import problem as problem_stage
from vpop.ladder import read_meta, sha256_config, stage_dir, write_meta

__all__ = ["build", "load", "run"]


def build(cfg: Config):
    """``(spec, problem, V_chol, observed, labels, parts)``: everything to sample.

    Split from :func:`run` so the assembled problem can be inspected, or handed
    to a different sampler, without starting a chain.
    """
    import jax.numpy as jnp

    from vpop.emit import Labels
    from vpop.model.blocks import assemble_V, truncation_V

    problem, _cov, observed, parts = problem_stage.load(cfg)
    B, A, held = basis_stage.load(cfg)

    # The prior variance of the directions the span drops, in the rows' own
    # units. `held` is excluded: a coordinate the corpus is not entitled to infer
    # is ASSERTED at mu_0, not dropped for economy, and inflating V for it would
    # say the fit is uncertain about a number the model states.
    trunc = truncation_V(A, B, [len(o) for o in observed], held=held)
    cov = assemble_V(problem.plans, parts["v_boot"], parts["E"],
                     eta=parts["eta"], trunc=trunc)

    spec = problem_stage.fit_spec(cfg, parts, mu_basis=B)
    names = list(parts["prior"].names)
    design = parts["design"]
    labels = Labels(param=names, z_a=list(design.columns),
                    z_b=list(design.columns), aux=list(parts["aux"]))

    return (spec, problem, [jnp.asarray(L) for L in cov.chol],
            [jnp.asarray(o) for o in observed], labels,
            {**parts, "cov": cov, "trunc": trunc, "B": B, "held": held,
             "names": names})


def run(cfg: Config) -> Path:
    """Sample, and write the posterior with everything needed to read it."""
    import arviz as az

    from vpop.model.fit import site_spec
    from vpop.samplers import walnuts

    spec, problem, V_chol, observed, labels, parts = build(cfg)
    out = stage_dir(cfg, "fit")
    k = int(np.asarray(parts["B"]).shape[1])
    rows = sum(len(o) for o in observed)

    # How much of V the truncation term is. Printed because it is the price of
    # the reduction, and a reader comparing a rank-16 fit to a full one should
    # see it rather than infer it.
    inflate = np.concatenate([
        np.sqrt(np.diag(np.asarray(t)) / np.maximum(np.diag(np.asarray(v)), 1e-300))
        for t, v in zip(parts["trunc"], parts["cov"].V)])

    print(f"fit            {rows} rows, {k} centre directions of "
          f"{len(parts['names'])} parameters")
    print(f"  truncation   sqrt(trunc/V) per row: median "
          f"{np.median(inflate):.3f}, p90 {np.percentile(inflate, 90):.3f}")
    print(f"  sampler      WALNUTS, {cfg.fit['chains']} chains, "
          f"{cfg.fit['warmup']} warmup + {cfg.fit['samples']} draws")

    t0 = time.time()
    idata = walnuts(spec, problem, V_chol, observed,
                    chains=int(cfg.fit["chains"]),
                    warmup=int(cfg.fit["warmup"]),
                    samples=int(cfg.fit["samples"]),
                    seed=int(cfg.fit["seed"]),
                    max_doublings=int(cfg.fit["max_doublings"]),
                    labels=labels)
    wall = time.time() - t0
    idata.to_netcdf(out / "posterior.nc")

    # The run saying what happened, not a gate; see the module docstring.
    #
    # On the SAMPLED sites, which for a reduced fit means mu_c and not mu. Two
    # reasons and both matter. `mu` holds the basis's complement at zero, so
    # along every dropped direction it is a constant and R-hat is meaningless
    # there; `mu_pop` restores the complement from a FRESH normal draw per
    # sample, so its between-chain variance is mostly that draw and it would
    # report near-perfect mixing whatever the chains did. Convergence is a
    # property of the sampler's own coordinates.
    sites = [n for n, _, _ in site_spec(spec) if n in idata.posterior]
    summary = az.summary(idata, var_names=sites)
    r_hat, ess = summary["r_hat"], summary["ess_bulk"]
    worst = r_hat.idxmax()

    write_meta(cfg, "fit", {
        "fingerprint": f"{int(idata.posterior.sizes['draw'])}"
                       f"x{int(idata.posterior.sizes['chain'])}",
        "reads": {"stage:problem": read_meta(cfg, "problem")["fingerprint"],
                  "stage:basis": read_meta(cfg, "basis")["fingerprint"],
                  "config:fit": sha256_config(cfg, "fit"),
                  "config:prior": sha256_config(cfg, "prior")},
        "sampler": "walnuts", "wall_seconds": round(wall, 1),
        "chains": int(idata.posterior.sizes["chain"]),
        "draws": int(idata.posterior.sizes["draw"]),
        "basis_rank": k, "n_rows": rows,
        "r_hat_max": float(r_hat.max()), "r_hat_max_at": str(worst),
        "ess_bulk_min": float(ess.min()), "ess_bulk_min_at": str(ess.idxmin()),
        "n_above_r_hat_1_01": int((r_hat > 1.01).sum()),
        "truncation_median": float(np.median(inflate)),
        "step_size": [float(s) for s in
                      np.asarray(idata.sample_stats["step_size"])[:, 0]],
        "hold": [parts["names"][j] for j in parts["held"]],
    })

    print(f"  -> {wall / 60:.1f} min")
    print(f"  R-hat        max {r_hat.max():.4f} ({worst}), "
          f"{int((r_hat > 1.01).sum())} of {len(r_hat)} above 1.01")
    print(f"  ESS bulk     min {ess.min():.0f} ({ess.idxmin()})")
    print("  step size    " + ", ".join(
        f"{s:.3g}" for s in np.asarray(idata.sample_stats["step_size"])[:, 0]))
    print(f"  -> {out / 'posterior.nc'}")
    return out


def load(cfg: Config):
    """The posterior. ``arviz.from_netcdf`` on the frozen file."""
    import arviz as az

    read_meta(cfg, "fit")
    return az.from_netcdf(cfg.out / "fit" / "posterior.nc")
