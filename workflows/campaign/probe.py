"""Cached problem build, and the handful of things every vpop probe needs.

``build_problem`` costs ten to twenty minutes before a probe measures anything:
a 40k-patient reference cloud, ``bootstrap_V`` at 2000 resamples over 24 plans,
the pool readouts, and ``statistic_diffs`` over 200 clouds. None of it changes
between probes at the same (emulator, pool, n_cloud), and all of it is numeric.
Only ``mech`` resists caching, since it carries jitted closures, and rebuilding
it is cheap by comparison.

So a miss calls the real ``build_problem`` and pickles everything except
``mech``; a hit rebuilds ``mech`` and reassembles around the cached arrays.
There is no second copy of the build logic, so the cache cannot drift from it.

    from probe import load
    p = load(n_cloud=250)                  # first call builds, rest are seconds
    t = p.tau(p.prior.mu_0, p.prior.omega_0)
    p.labels[i], p.sd[i], p.n[i]           # per row, in tau's own order

Cache lives under ``$VPOP_CACHE``, defaulting to the scratch vpop directory.
Delete a file there, or pass ``refresh=True``, to rebuild one entry.
"""
from __future__ import annotations

import hashlib
import os
import pickle
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional, Sequence

import jax
import numpy as np

# Before anything touches vpop.rows: the Beta kernel differences a CDF across
# cloud members, so each mass is order 1/N and float32 loses it. Every probe
# script sets this by hand at the top; setting it here is what stops the next
# one forgetting.
jax.config.update("jax_enable_x64", True)

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import vpop_fit as vf  # noqa: E402

ROOT = Path(os.environ.get("PDAC_ROOT", Path(__file__).resolve().parents[2]))
VPOP = Path(os.environ.get("VPOP_DIR", "/scratch4/apopel1/jeliaso2/vpop"))
CACHE = Path(os.environ.get("VPOP_CACHE", VPOP / "cache"))
EMULATORS = {"small": "emulator_2026-08d_small",
             "big": "emulator_2026-08d",
             "tiny": "emulator_2026-08d_tiny"}
#: bumped when the pickled payload's shape changes, so old entries are ignored
FORMAT = 3


@dataclass
class Probe:
    """A built problem plus the per-row bookkeeping probes keep re-deriving."""

    mech: Any
    parts: dict
    problem: Any
    cov: Any
    observed: list
    specs: Any
    E_means: Any
    prior: Any
    labels: list
    n: np.ndarray
    stat: list
    cohort: list
    sd: np.ndarray

    def tau(self, mu, omega, *, a=None, b=None, log_R=None, weighted=True):
        """``tau`` for every row, concatenated in ``labels`` order."""
        import jax.numpy as jnp

        from qsp_inference.vpop.predict import (patient_cloud, readout_cloud,
                                                tau_from_readouts)
        mu, omega = jnp.asarray(mu), jnp.asarray(omega)
        if log_R is None:
            log_R = jnp.asarray(self.prior.log_R_0)
        # eq:disc's two designs have their own widths, so the zeros do too
        za = jnp.zeros(self.prior.dim_a)
        zb = jnp.zeros(self.prior.dim_b)
        x = readout_cloud(mu, omega, jnp.zeros(len(self.mech.beta_species)),
                          self.mech, log_R)
        w = None
        if weighted and self.mech.w_fn is not None:
            w = self.mech.w_fn(patient_cloud(mu, omega, self.mech))
        return jnp.concatenate(tau_from_readouts(
            x, za if a is None else a, zb if b is None else b,
            self.problem.plans, self.problem.specs_by_cohort,
            self.problem.refs, self.mech, w=w,
            designs=self.problem.designs, mass_table=self.problem.mass_table))

    def loglik(self, mu, omega, **kw):
        """Sum of the block log-densities, up to the constant V makes fixed."""
        import jax
        import jax.numpy as jnp

        t = self.tau(mu, omega, **kw)
        out, i = 0.0, 0
        for yb, Lb in zip(self.observed, self.cov.chol):
            k = len(yb)
            r = jnp.asarray(yb) - t[i:i + k]
            z = jax.scipy.linalg.solve_triangular(jnp.asarray(Lb), r, lower=True)
            out = out - 0.5 * jnp.sum(z ** 2)
            i += k
        return out


#: n_cloud for a smoke run. Small enough that the whole path executes in
#: seconds, large enough that every row still has members to take a quantile of.
SMOKE_CLOUD = 24


def smoke(fn, *args, **kw):
    """Run ``fn`` against a tiny cloud first, then for real.

    A probe that dies on a typo should die in seconds, not after a build and a
    warmup. Most of what goes wrong is a name, a shape or a missing keyword, and
    all three surface at n_cloud 24 exactly as they do at 500.

    ``fn`` takes the probe as its first argument. Anything it raises on the
    smoke pass is re-raised immediately, with the cloud size it ran at, so the
    traceback is not mistaken for a result.
    """
    try:
        p = load(n_cloud=SMOKE_CLOUD, **kw)
        fn(p, *args)
    except Exception as exc:
        raise RuntimeError(
            f"smoke pass failed at n_cloud={SMOKE_CLOUD}: "
            f"{type(exc).__name__}: {exc}"
        ) from exc
    return fn(load(**kw), *args)


def _key(**kw) -> str:
    raw = repr(sorted((k, str(v)) for k, v in kw.items())).encode()
    return hashlib.sha256(raw).hexdigest()[:16]


def load(*, n_cloud: int = 250, emulator: str = "small",
         pool: str = "score_2026-08d", eligibility: bool = False,
         gate: Optional[Path] = None, pinned: bool = True,
         fix_mu: Sequence[str] = (), fix_omega: Sequence[str] = (),
         pin_b: Sequence[int] = (0,), refresh: bool = False,
         quiet: bool = True) -> Probe:
    """A built ``Probe``, from cache when the expensive half is unchanged.

    ``pinned``, ``fix_mu``, ``fix_omega`` and ``pin_b`` shape the prior only, so
    they are rebuilt every call and never widen the cache key.
    """
    emu = VPOP / EMULATORS.get(emulator, emulator)
    pool_dir = VPOP / pool
    key = _key(fmt=FORMAT, emu=emu, pool=pool_dir, n_cloud=n_cloud,
               eligibility=eligibility, gate=gate)
    path = CACHE / f"problem_{key}.pkl"

    t0 = time.time()
    mech, parts = vf.build_mechanism(ROOT, emu, n_cloud=n_cloud,
                                     eligibility=eligibility, gate=gate)
    if path.exists() and not refresh:
        with open(path, "rb") as fh:
            blob = pickle.load(fh)
        from qsp_inference.vpop.fit import Problem
        problem = Problem(mech=mech, plans=blob["plans"],
                          specs_by_cohort=blob["specs_by_cohort"],
                          refs=blob["refs"], designs=blob["designs"],
                          mass_table=blob["mass_table"])
        cov, observed = blob["cov"], blob["observed"]
        specs, E_means = blob["specs"], blob["E_means"]
        if not quiet:
            print(f"  probe: cache hit {path.name} ({time.time()-t0:.1f}s)")
    else:
        problem, cov, observed, specs, E_means = vf.build_problem(
            ROOT, mech, parts, pool_dir=pool_dir,
            pool_meta=pool_dir / "pool_meta.json")
        CACHE.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp")
        with open(tmp, "wb") as fh:
            pickle.dump({"plans": problem.plans,
                         "specs_by_cohort": problem.specs_by_cohort,
                         "refs": problem.refs, "designs": problem.designs,
                         "mass_table": problem.mass_table, "cov": cov,
                         "observed": observed, "specs": specs,
                         "E_means": E_means}, fh, protocol=4)
        tmp.replace(path)          # atomic, so a killed job leaves no half file
        if not quiet:
            print(f"  probe: built and cached {path.name} "
                  f"({time.time()-t0:.1f}s)")

    prior, _ = vf.build_prior(parts, mech, pinned=pinned, pin_b=tuple(pin_b),
                              fix_mu=tuple(fix_mu), fix_omega=tuple(fix_omega))

    labels, n, stat, cohort = [], [], [], []
    for plan in problem.plans:
        for cid in plan.cohort_ids:
            for s in problem.specs_by_cohort[cid]:
                labels.append(f"{s.target_id}/{s.stat}")
                n.append(int(s.n or 0))
                stat.append(s.stat)
                cohort.append(cid)
    sd = np.concatenate([np.sqrt((np.asarray(L) ** 2).sum(axis=1))
                         for L in cov.chol])
    return Probe(mech=mech, parts=parts, problem=problem, cov=cov,
                 observed=observed, specs=specs, E_means=E_means, prior=prior,
                 labels=labels, n=np.asarray(n), stat=stat, cohort=cohort,
                 sd=sd)


def convergence(fit_dir: Path, glob: str = "chain_*.npz") -> list:
    """``(site, k, n_eff median, n_eff min, rhat median, rhat max, past 1.05)``.

    Split R-hat and n_eff across the chains in a directory, grouped by site. A
    single chain's own summary cannot see between-chain disagreement, so this
    takes the directory rather than a file: reading one chain is how a fit gets
    called converged when it is not.

    ``mu`` and ``omega`` are deterministic functions of the sampled sites and
    are reported alongside them, since they are what the fit is for.
    """
    from numpyro.diagnostics import effective_sample_size, split_gelman_rubin

    paths = sorted(Path(fit_dir).glob(glob))
    if len(paths) < 2:
        raise ValueError(f"{fit_dir}: need at least 2 chains, found {len(paths)}")
    chains = [np.load(p, allow_pickle=True) for p in paths]

    skip = {"provenance", "n_chains", "param_names", "z_columns", "aux_order"}
    sites = [k for k in chains[0].files
             if k not in skip and not k.startswith("prior_")
             and np.asarray(chains[0][k]).ndim >= 1]

    out = []
    for site in sites:
        try:
            x = np.stack([np.asarray(c[site], dtype=float) for c in chains])
        except Exception:
            continue
        if x.ndim < 2 or x.shape[1] < 4:
            continue
        if x.ndim == 2:
            x = x[:, :, None]
        rh = np.asarray(split_gelman_rubin(x), dtype=float).ravel()
        ne = np.asarray(effective_sample_size(x), dtype=float).ravel()
        ok = np.isfinite(rh) & np.isfinite(ne)
        if not ok.any():
            continue
        rh, ne = rh[ok], ne[ok]
        out.append((site, int(ok.sum()), float(np.median(ne)), float(ne.min()),
                    float(np.median(rh)), float(rh.max()),
                    float(np.mean(rh > 1.05))))
    return out


def print_convergence(fit_dir: Path, glob: str = "chain_*.npz") -> None:
    """``convergence`` as a table, worst site last so it reads off the bottom."""
    rows = convergence(fit_dir, glob)
    n = len(sorted(Path(fit_dir).glob(glob)))
    print(f"\n{Path(fit_dir).name}: {n} chains")
    print(f"  {'site':<12} {'k':>5} {'n_eff med':>10} {'n_eff min':>10} "
          f"{'rhat med':>9} {'rhat max':>9} {'>1.05':>7}")
    for s, k, nem, nmin, rmed, rmax, frac in sorted(rows, key=lambda r: r[4]):
        flag = "  <<" if rmed > 1.05 or nem < 100 else ""
        print(f"  {s:<12} {k:>5} {nem:>10.1f} {nmin:>10.1f} {rmed:>9.3f} "
              f"{rmax:>9.3f} {frac:>6.0%}{flag}")


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(
        description="warm the problem cache, or report convergence")
    ap.add_argument("--n-cloud", type=int, nargs="+", default=[250])
    ap.add_argument("--emulator", default="small")
    ap.add_argument("--eligibility", action="store_true")
    ap.add_argument("--refresh", action="store_true")
    ap.add_argument("--converged", type=Path, nargs="+", default=None,
                    help="fit directories to report R-hat and n_eff for; "
                         "skips the cache entirely")
    a = ap.parse_args()
    if a.converged:
        for d in a.converged:
            try:
                print_convergence(d)
            except Exception as exc:
                print(f"\n{d}: {type(exc).__name__}: {exc}")
        raise SystemExit(0)
    for nc in a.n_cloud:
        p = load(n_cloud=nc, emulator=a.emulator, eligibility=a.eligibility,
                 refresh=a.refresh, quiet=False)
        print(f"  n_cloud {nc}: {len(p.labels)} rows, "
              f"{len(p.problem.plans)} blocks, sd median {np.median(p.sd):.3f}")
