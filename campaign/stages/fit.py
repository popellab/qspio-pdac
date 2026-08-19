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
from vpop.ladder import (Barrier, config_dep, read_meta, sha256_config, stage_dir,
                         write_meta)

__all__ = ["build", "load", "run", "fit_one", "build_metric"]


def build(cfg: Config):
    """``(spec, problem, V_chol, observed, labels, parts)``: everything to sample.

    Split from :func:`run` so the assembled problem can be inspected, or handed
    to a different sampler, without starting a chain.
    """
    import jax.numpy as jnp

    from vpop.emit import Labels
    from vpop.model.blocks import assemble_V, truncation_V

    problem, _cov, observed, parts = problem_stage.load(cfg)
    (B, A), (B_u, A_u), held = basis_stage.load(cfg)
    sizes = [len(o) for o in observed]

    # The prior variance of the directions each span drops, in the rows' own
    # units. `held` is excluded: a coordinate the corpus is not entitled to infer
    # is ASSERTED at mu_0, not dropped for economy, and inflating V for it would
    # say the fit is uncertain about a number the model states.
    #
    # Both blocks pay it. The widths were reduced too as of the u basis, and a
    # reduction whose dropped directions do not reach V reports the intervals of
    # a model that knows them exactly -- the same error for omega as for mu. The
    # two complements are independent priors, so their contributions to tau's
    # covariance add.
    #
    # B_u is augmented with the centring direction for this term only. It is not
    # dropped for economy: build_omega centres u, so that direction maps to
    # nothing and the level lives in s, which fix_s asserts at omega_0. Counting
    # it as unmeasured would inflate V for a number the model states, which is
    # exactly the distinction `held` exists to make -- expressed as a direction
    # here because it is not a coordinate.
    free = [j for j in range(B_u.shape[0]) if j not in set(held)]
    centre = np.zeros(B_u.shape[0])
    centre[free] = 1.0 / np.sqrt(len(free))
    trunc_mu = truncation_V(A, B, sizes, held=held)
    trunc_u = truncation_V(A_u, np.column_stack([B_u, centre]), sizes,
                           held=held)
    trunc = [tm + tu for tm, tu in zip(trunc_mu, trunc_u)]
    cov = assemble_V(problem.plans, parts["v_boot"], parts["E"],
                     eta=parts["eta"], trunc=trunc)

    spec = problem_stage.fit_spec(cfg, parts, mu_basis=B, u_basis=B_u)
    names = list(parts["prior"].names)
    design = parts["design"]
    labels = Labels(param=names, z_a=list(design.columns),
                    z_b=list(design.columns), aux=list(parts["aux"]))

    return (spec, problem, [jnp.asarray(L) for L in cov.chol],
            [jnp.asarray(o) for o in observed], labels,
            {**parts, "cov": cov, "trunc": trunc, "trunc_mu": trunc_mu,
             "trunc_u": trunc_u, "B": B, "B_u": B_u, "held": held,
             "names": names})


def _fit_command(cfg: Config, chains: int, absent: list[int]) -> str:
    """What to submit, with this campaign's own numbers filled in."""
    return (
        f"{len(absent)} of {chains} chains have no draws yet: {absent}.\n\n"
        f"  m=$(sbatch --parsable --time=00:30:00 --mem=16G --wrap=\"...\\\n"
        f"        -m campaign.stages.fit --metric\")\n"
        f"  sbatch --dependency=afterok:$m --array=0-{chains - 1} \\\n"
        f"      campaign/sbatch/fit_chains.sbatch\n\n"
        "The metric is built once and shared: G = prior precision + J' V^-1 J\n"
        "is a deterministic function of the plug-in, so four tasks computing it\n"
        "pay four Jacobians for one identical answer.\n\n"
        "One task per chain. Chains are independent by construction -- that is\n"
        "what makes R-hat a comparison between them -- so running four inside\n"
        "one process bought nothing but a fourfold tape: it is why the 24G\n"
        "default OOM-killed a fit that fits comfortably per chain.\n\n"
        "Then climb again to combine them and read convergence. slurm will\n"
        "chain the two:\n\n"
        f"  jid=$(sbatch --parsable --array=0-{chains - 1} \\\n"
        "          campaign/sbatch/fit_chains.sbatch)\n"
        "  STAGE=fit ... sbatch --dependency=afterok:$jid --mem=16G \\\n"
        "      campaign/sbatch/climb.sbatch\n\n"
        "R-hat is computed HERE and never in a task: a chain cannot say whether\n"
        "it agrees with the others, which is the whole of what convergence is."
    )


def build_metric(cfg: Config) -> Path:
    """The Gauss-Newton metric, ONCE, for every chain to share.

    ``G = prior precision + J' V^-1 J`` at the plug-in, linearised at the prior
    where ``V`` was frozen. It is a deterministic function of that plug-in, so
    the four chain tasks would otherwise compute four identical answers and pay
    four Jacobians for one -- and a Jacobian over this corpus is the same couple
    of minutes stage 8 spends.

    Computed against the fit's OWN V, truncation included. Stage 8's is V
    without it, deliberately, since whitening the sensitivity by a matrix that
    already holds the term being determined would be circular -- so the metric
    cannot be lifted from there.
    """
    from vpop.metric import laplace_inverse_mass

    spec, problem, V_chol, observed, _labels, _parts = build(cfg)
    out = stage_dir(cfg, "fit")
    (dense,) = laplace_inverse_mass(spec, problem, V_chol).values()
    # DENSE, not its diagonal. walnutpie takes only a diagonal metric, so vpop
    # applies this one as a change of variables instead; np.diag here kept the
    # scales and discarded the correlations among the directions the corpus
    # informs, which is where mu_c's mixing was going.
    inv = np.asarray(dense)
    path = out / "metric.npz"
    np.savez(path, inv_metric=inv)
    ev = np.linalg.eigvalsh(inv)
    print(f"metric         Gauss-Newton dense, {inv.shape[0]} coordinates, "
          f"condition {ev.max() / max(ev.min(), 1e-300):.3g}")
    off = inv - np.diag(np.diag(inv))
    scale = np.sqrt(np.outer(np.diag(inv), np.diag(inv)))
    print(f"  correlation  max |off-diagonal| {np.abs(off / scale).max():.3f}, "
          f"median {np.median(np.abs(off / scale)):.3f} -- what np.diag dropped")
    print(f"  -> {path}")
    return path


def fit_one(cfg: Config, chain: int) -> Path:
    """Sample ONE chain and write its draws. The unit of work and of a task.

    Its seed is the config's plus the chain index, so the four start from
    different jittered points around ``flat.initial`` exactly as the four-chain
    call did -- and so a chain re-run alone reproduces itself rather than the
    whole set.
    """
    from vpop.samplers import walnuts

    spec, problem, V_chol, observed, labels, parts = build(cfg)
    out = stage_dir(cfg, "fit")
    metric = out / "metric.npz"
    if not metric.exists():
        raise SystemExit(
            f"no {metric}. The chains share one metric rather than each "
            f"computing it, so it is built first:\n\n"
            f"  python -m campaign.stages.fit --metric\n\n"
            f"campaign/sbatch/fit_chains.sbatch chains the two for you.")
    with np.load(metric) as z:
        inv = z["inv_metric"]
    _report_setup(cfg, parts, observed)
    # WHICH metric, not just that one was shared: a (n, n) array is applied as a
    # change of variables and a (n,) one goes to walnutpie as a diagonal, and
    # those are different samplers. A run log that says only "shared metric"
    # cannot tell you which of the two produced its step size.
    kind = "dense, as a change of variables" if inv.ndim == 2 else "diagonal"
    print(f"  chain {chain}      seed {int(cfg.fit['seed']) + chain}, "
          f"jitter {cfg.fit['jitter']}, shared metric ({kind})")

    t0 = time.time()
    idata = walnuts(spec, problem, V_chol, observed, chains=1,
                    warmup=int(cfg.fit["warmup"]),
                    samples=int(cfg.fit["samples"]),
                    seed=int(cfg.fit["seed"]) + chain,
                    max_doublings=int(cfg.fit["max_doublings"]),
                    jitter=float(cfg.fit["jitter"]),
                    inv_metric=inv, labels=labels)
    wall = time.time() - t0
    path = out / f"chain_{chain}.nc"
    idata.to_netcdf(path)
    print(f"  -> {path}  ({wall / 60:.1f} min)")
    return path


def _report_setup(cfg: Config, parts, observed) -> float:
    """What the fit is sampling and what the reduction costs. Returns the
    median ``sqrt(trunc/V)``, which is that cost as one number."""
    k = int(np.asarray(parts["B"]).shape[1])
    rows = sum(len(o) for o in observed)
    # How much of V the truncation term is. Printed because it is the price of
    # the reduction, and a reader comparing a rank-16 fit to a full one should
    # see it rather than infer it.
    inflate = np.concatenate([
        np.sqrt(np.diag(np.asarray(t)) / np.maximum(np.diag(np.asarray(v)), 1e-300))
        for t, v in zip(parts["trunc"], parts["cov"].V)])
    # Both spans, and the split of the truncation between them. The width basis
    # is a change to WHAT IS BEING FITTED, so a log that named only the centre's
    # rank left a reader unable to tell which model produced the draws.
    k_u = int(np.asarray(parts["B_u"]).shape[1])
    print(f"fit            {rows} rows, {k} centre and {k_u} width directions "
          f"of {len(parts['names'])} parameters")
    # Each is a LIST of per-block matrices, one per plan, so the trace is summed
    # across blocks rather than taken of the list.
    share = [sum(float(np.diag(np.asarray(block)).sum()) for block in term)
             for term in (parts["trunc_mu"], parts["trunc_u"])]
    print(f"  truncation   sqrt(trunc/V) per row: median "
          f"{np.median(inflate):.3f}, p90 {np.percentile(inflate, 90):.3f}"
          f"  ({share[0] / max(sum(share), 1e-300):.0%} centre, "
          f"{share[1] / max(sum(share), 1e-300):.0%} width)")
    print(f"  sampler      WALNUTS, {cfg.fit['chains']} chains, "
          f"{cfg.fit['warmup']} warmup + {cfg.fit['samples']} draws")
    return float(np.median(inflate))


def run(cfg: Config) -> Path:
    """Combine the chains, read convergence across them, and write the posterior."""
    import arviz as az

    from vpop.model.fit import site_spec
    from vpop.sample import concat_chains
    from vpop.samplers import walnuts

    out = stage_dir(cfg, "fit")
    chains = int(cfg.fit["chains"])
    absent = [c for c in range(chains) if not (out / f"chain_{c}.nc").exists()]
    if absent:
        raise Barrier(_fit_command(cfg, chains, absent))

    spec, problem, V_chol, observed, labels, parts = build(cfg)
    truncation_median = _report_setup(cfg, parts, observed)
    k = int(np.asarray(parts["B"]).shape[1])
    rows = sum(len(o) for o in observed)

    # Concatenated along `chain`, which is what makes the R-hat below a
    # comparison BETWEEN chains rather than a statement about one.
    t0 = time.time()
    idata = concat_chains([out / f"chain_{c}.nc" for c in range(chains)])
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
                  # The sampler half, which is all this rung adds over basis.
                  **config_dep(cfg, "fit", ("chains", "warmup", "samples",
                                            "seed", "max_doublings",
                                            "jitter")),
                  "config:prior": sha256_config(cfg, "prior")},
        # The chains ran as separate jobs, so their wall clocks are in their
        # own logs; this is the combine.
        "sampler": "walnuts", "combine_seconds": round(wall, 1),
        "chains": int(idata.posterior.sizes["chain"]),
        "draws": int(idata.posterior.sizes["draw"]),
        "basis_rank": k, "n_rows": rows,
        "r_hat_max": float(r_hat.max()), "r_hat_max_at": str(worst),
        "ess_bulk_min": float(ess.min()), "ess_bulk_min_at": str(ess.idxmin()),
        "n_above_r_hat_1_01": int((r_hat > 1.01).sum()),
        "truncation_median": truncation_median,
        "step_size": [float(s) for s in
                      np.asarray(idata.sample_stats["step_size"])[:, 0]],
        "hold": [parts["names"][j] for j in parts["held"]],
    })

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


def main(argv=None) -> int:
    """``python -m campaign.stages.fit --chain <i>``, one array task.

    ``--chain`` and nothing else: the seed is the config's plus the index, so
    two tasks cannot be given the same one. Four chains at one seed look like
    four chains and are one chain four times.
    """
    import argparse

    from campaign.config import load_config

    ap = argparse.ArgumentParser(description=main.__doc__)
    ap.add_argument("--config", type=Path,
                    default=Path(__file__).resolve().parents[1] / "campaign.yaml")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--chain", type=int, help="SLURM_ARRAY_TASK_ID")
    g.add_argument("--metric", action="store_true",
                   help="build the shared metric the chains read")
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    if args.metric:
        build_metric(cfg)
        return 0
    chains = int(cfg.fit["chains"])
    if not 0 <= args.chain < chains:
        raise SystemExit(
            f"--chain {args.chain} against {chains} chains in campaign.yaml. "
            f"The array must be --array=0-{chains - 1}.")
    fit_one(cfg, args.chain)
    return 0


if __name__ == "__main__":
    import sys

    sys.exit(main())
