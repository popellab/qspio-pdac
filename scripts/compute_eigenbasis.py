"""Precompute the simulator cohort-ω eigenbasis for reparameterized hierarchical SBI.

Per-parameter population spread ω is structurally non-identifiable from cohort
[median, IQR] summaries — only ~3 of 262 parameters recover. The identifiable
spread lives in ~15 *combination* directions (MDSC recruit/death balance,
macrophage abundance/turnover, vascular tone, IL-2/Mac coupling, CAF/stroma, DC
access). This script computes those directions once, offline, so the
hierarchical runner can rotate its spread into them (``--reparameterize``).

It is the reparameterization's analog of the PRCC-ranking CSV. The default build
is MULTI-SCENARIO and N-WEIGHTED:

1. Resolve the current θ-matched pool set across all scenarios (via
   ``workflows.emulator.resolve_current_pools``; pools from one fused run share
   their θ so a θ-hash match picks the coherent set). Each pool is real C++
   ``qsp_sim`` output (θ~prior → obs); the Jacobian is emulator-free (a weighted
   linear fit of ``asinh(obs)`` on ``log θ``).
2. Operating point = mean of the stage-2 posterior samples in log-space (shared
   across scenarios — θ is the same patient under every scenario); each scenario's
   Jacobian is fit with a Gaussian kernel weighting toward it. ``--global`` falls
   back to the pool-median fit.
3. Per scenario, build the cohort ω-Jacobian rows via the delta method
   (``M_ik = J_ik²/‖J_i‖``) whitened by the PER-TARGET finite-n IQR sampling noise
   ``SE_IQR_C·ω₀·‖J_i‖/√n_i`` (n_i = each observable's REAL published sample size,
   from ``scenario_observable_map``; cross ``::role`` columns excluded) plus the
   per-obs model floor. Stack rows across scenarios and eigendecompose ``MwᵀMw``.
4. Save ``eigenbasis.npz`` = {V (P×P orthonormal), eigenvalues, param_names,
   operating_point, sigma_u_prior_pool (reference), provenance (pools, per-scenario
   obs/n, n_weighted flag)}.

The runner reindexes V's rows to its own param order and recomputes
``sigma_u_prior`` from its actual composite prior. Recompute whenever the pool,
the stage-2 promotion, the parameter set, or the target sample sizes change.

See notes/calibration/reparameterized_hierarchical_spec.md.

Usage
-----
    python scripts/compute_eigenbasis.py                       # multi-scenario, n-weighted
    python scripts/compute_eigenbasis.py --pool <parquet>      # legacy single-baseline
    python scripts/compute_eigenbasis.py --scenarios baseline_no_treatment \
        --out figures/eigenbasis.npz --n-report 20
"""

from __future__ import annotations

import argparse
import datetime as _dt
from pathlib import Path

import numpy as np
import pandas as pd

# Reference population spread for the delta-method whitening. ω₀ cancels out of
# the direction M_ik = J_ik²/‖J_i‖ itself; it only sets the relative weight of
# IQR sampling noise vs the model floor in the row whitening. 0.4 matches the
# scratch diagnostics.
OMEGA0 = 0.4
# SE(IQR) / σ before the finite-N factor: IQR ≈ 1.349σ, SE(IQR) ≈ 1.573σ/√n
# under a Gaussian within-cohort spread. The finite-sample factor 1/√n_i is now
# applied PER TARGET from each observable's real published sample size, so
# se_iqr_i = SE_IQR_C · ω₀ · ‖J_i‖ / √n_i. (The old uniform 0.157 baked N=100 for
# every observable, over-weighting low-n treatment targets vs high-n baseline.)
SE_IQR_C = 1.573


def _operating_point(stage2_path: Path | None, pnames, med_lp):
    """Log-space operating point aligned to ``pnames``.

    Mean of the stage-2 posterior samples in log-space. Parameters absent from
    the posterior CSV (or a missing/empty file) fall back to the pool median for
    that coordinate. Returns (op_lp, n_from_posterior).
    """
    op = med_lp.copy()
    if stage2_path is None or not Path(stage2_path).exists():
        return op, 0
    ps = pd.read_csv(stage2_path)
    present = [n for n in pnames if n in ps.columns]
    if not present:
        return op, 0
    arr = np.log(np.clip(ps[present].to_numpy(float), 1e-300, None)).mean(0)
    idx = {n: i for i, n in enumerate(present)}
    for j, n in enumerate(pnames):
        if n in idx:
            op[j] = arr[idx[n]]
    return op, len(present)


def _fit_jacobian(LP, Y0, sd, center, localize):
    """Weighted linear J = d(asinh obs)/d(log θ). Returns (J, resid_std, ess, bw_mult)."""
    if not localize:
        coef, _, _, _ = np.linalg.lstsq(LP - center, Y0, rcond=None)
        resid = Y0 - (LP - center) @ coef
        return coef.T, resid.std(0), float(len(LP)), None
    d2 = (((LP - center) / sd) ** 2).sum(1)
    bw_mult = None
    for bw_mult in [0.25, 0.5, 1.0, 2.0, 4.0]:
        bw = bw_mult * np.median(d2)
        w = np.exp(-d2 / (2 * bw))
        ess = w.sum() ** 2 / (w ** 2).sum()
        if ess >= 3000:
            break
    ws = np.sqrt(w)[:, None]
    Ac = LP - center
    coef, _, _, _ = np.linalg.lstsq(Ac * ws, Y0 * ws, rcond=None)
    resid = Y0 - Ac @ coef
    return coef.T, resid.std(0), float(ess), bw_mult


def _omega_rows(J, rfloor, sample_size):
    """Whitened cohort ω-Jacobian rows for one scenario (delta method).

    Returns ``Mw`` (n_obs, P): each row ``M_i = J_i²/‖J_i‖`` whitened by
    ``√(se_iqr_i² + rfloor_i²)`` where ``se_iqr_i = SE_IQR_C·ω₀·‖J_i‖/√n_i`` uses
    the observable's REAL sample size. Stack these across scenarios and
    eigendecompose ``MwᵀMw`` for the combined ω-Fisher basis.
    """
    Jn = np.linalg.norm(J, axis=1) + 1e-12               # ‖J_i‖ per observable
    M = (J ** 2) / Jn[:, None]                            # (n_obs, P)
    n = np.clip(np.asarray(sample_size, float), 1.0, None)
    se_iqr = SE_IQR_C * OMEGA0 * Jn / np.sqrt(n)          # per-target finite-n noise
    sig = np.sqrt(se_iqr ** 2 + rfloor ** 2)             # + per-obs model floor
    return M / sig[:, None]


def _plain_rows(J, rfloor, sample_size):
    """Whitened PLAIN sensitivity rows ``J_i/sig_i`` (same whitening as
    :func:`_omega_rows`).

    Stacking these and eigendecomposing gives the principal-sensitivity Gram
    ``Σ_i J_iᵀJ_i/sig_i²``. That is the correct basis for the ROTATED,
    correlated-spread model the runner actually draws from (``θ = exp(μ + V(σ_u⊙z))``,
    observable variance ``Σ_k σ_u,k²(J_i·v_k)²``), whereas the Hadamard-square
    rows of :func:`_omega_rows` are the correct object for AXIS-ALIGNED
    per-parameter variance identifiability. Selected via ``--gram plain``.
    """
    Jn = np.linalg.norm(J, axis=1) + 1e-12
    n = np.clip(np.asarray(sample_size, float), 1.0, None)
    se_iqr = SE_IQR_C * OMEGA0 * Jn / np.sqrt(n)
    sig = np.sqrt(se_iqr ** 2 + rfloor ** 2)
    return J / sig[:, None]


def _eigendecompose(Mw):
    """Eigendecompose stacked ω-Jacobian MwᵀMw. Returns (eigenvalues, V) desc."""
    ev, V = np.linalg.eigh(Mw.T @ Mw)
    return ev[::-1], V[:, ::-1]


def _load_pool_standalone(pool_path, scenario, cal_dirs, cross_dirs, default_n):
    """Load a scenario pool's (θ, standalone-obs x) + per-obs (id, sample_size).

    Uses the authoritative :func:`scenario_observable_map` (fused-derive order)
    to name/size observables and drop cross-input ``::role`` columns — the same
    mapping the emulator uses, so the eigenbasis, emulator, and NPE all see the
    identical observable set.
    """
    from workflows.emulator import scenario_observable_map

    df = pd.read_parquet(pool_path)
    pcols = [c for c in df.columns if c.startswith("param:")]
    ts_all = sorted((c for c in df.columns if c.startswith("ts:")),
                    key=lambda c: int(c.split(":", 1)[1]))
    pnames = [c[len("param:"):] for c in pcols]

    omap = scenario_observable_map(scenario, cal_dirs, cross_dirs, default_n=default_n)
    if len(omap) != len(ts_all):
        raise ValueError(f"{scenario}: obs-map {len(omap)} != pool ts {len(ts_all)}")
    keep = [j for j in range(len(ts_all)) if not bool(omap.iloc[j]["is_cross"])]
    onames = [omap.iloc[j]["test_statistic_id"] for j in keep]
    nsamp = np.array([int(omap.iloc[j]["sample_size"]) for j in keep], dtype=int)
    keepcols = [ts_all[j] for j in keep]

    theta = df[pcols].to_numpy(float)
    x = df[keepcols].to_numpy(float)
    ok = np.isfinite(theta).all(1) & np.isfinite(x).all(1)
    return pnames, theta[ok], x[ok], onames, nsamp


def main():
    from workflows.run_config import DEFAULT_SCENARIOS, RunConfig
    from workflows.emulator import resolve_current_pools

    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pool", type=str, default=None,
                    help="Single baseline test-stats parquet (legacy single-"
                         "scenario mode). Default: multi-scenario n-weighted build "
                         "over all DEFAULT_SCENARIOS.")
    ap.add_argument("--scenarios", nargs="*", default=None,
                    help="Subset of scenarios for the multi-scenario build "
                         "(default: all DEFAULT_SCENARIOS).")
    ap.add_argument("--model-version", default=RunConfig.model_version,
                    help="Pool model_version prefix.")
    ap.add_argument("--anchor-theta-hash", default=None,
                    help="Pin the multi-scenario pool set to a θ-hash (REQUIRED "
                         "unless --pool is given). Pass 'newest' to auto-select the "
                         "freshest baseline pool by mtime.")
    ap.add_argument("--default-n", type=int, default=100,
                    help="Fallback per-target n for center_only targets (default 100).")
    ap.add_argument("--stage2", type=str,
                    default="figures/sbi_stage2_current/posterior_samples.csv",
                    help="Stage-2 posterior samples CSV for the operating point.")
    ap.add_argument("--out", type=str, default="figures/eigenbasis.npz",
                    help="Output npz path (default figures/eigenbasis.npz).")
    ap.add_argument("--global", dest="global_fit", action="store_true",
                    help="Global (unlocalized) Jacobian instead of localizing at "
                         "the stage-2 operating point.")
    ap.add_argument("--n-report", type=int, default=15,
                    help="How many top directions to print (default 15).")
    ap.add_argument("--gram", choices=["hadamard", "plain"], default="hadamard",
                    help="'hadamard' (default): eigendecompose the squared-Jacobian "
                         "Gram Σ(J⊙J)(J⊙J)ᵀ — identifiable per-parameter variances. "
                         "'plain': the sensitivity Gram Σ JᵀJ — principal-sensitivity "
                         "directions, the correct basis for the runner's rotated "
                         "correlated-spread draw.")
    args = ap.parse_args()

    cross_dirs = RunConfig().cross_scenario_targets

    # Resolve the pool set: single legacy baseline pool, or the θ-matched
    # current set across scenarios (n-weighted multi-scenario build).
    if args.pool:
        pools = {"baseline_no_treatment": str(args.pool)}
        anchor_hash = None
        cal_by_scen = {"baseline_no_treatment":
                       DEFAULT_SCENARIOS["baseline_no_treatment"]["calibration_targets"]}
    else:
        scen_names = args.scenarios or list(DEFAULT_SCENARIOS)
        anchor = args.anchor_theta_hash
        if anchor is None:
            ap.error("--anchor-theta-hash is required in multi-scenario mode "
                     "(or pass 'newest', or use --pool). No default pool selection.")
        if anchor == "newest":
            from workflows.emulator import newest_pool_hash
            anchor = newest_pool_hash("baseline_no_treatment", args.model_version)
            print(f"--anchor-theta-hash newest → {anchor}")
        pools, anchor_hash = resolve_current_pools(
            scen_names, args.model_version, anchor_theta_hash=anchor)
        cal_by_scen = {s: DEFAULT_SCENARIOS[s]["calibration_targets"] for s in scen_names}
        print(f"Anchor θ-hash: {anchor_hash}  (model_version={args.model_version})")
    for s, p in pools.items():
        print(f"  {s:45s} {p}")

    # Operating point from the anchor pool's θ + stage-2 posterior (log-θ space,
    # shared across scenarios since θ is the same patient under every scenario).
    anchor_scen = next(iter(pools))
    pnames0, theta0, _, _, _ = _load_pool_standalone(
        pools[anchor_scen], anchor_scen, cal_by_scen[anchor_scen], cross_dirs, args.default_n)
    P = len(pnames0)
    LP0 = np.log(theta0)
    med_lp = np.median(LP0, 0)
    sd = LP0.std(0) + 1e-12
    stage2 = None if args.global_fit else args.stage2
    op_lp, n_post = _operating_point(stage2, pnames0, med_lp)
    localize = (not args.global_fit) and n_post > 0
    center = op_lp if localize else med_lp
    if args.global_fit:
        print("Operating point: GLOBAL (pool median, --global)")
    elif n_post > 0:
        shift = (op_lp - med_lp) / sd
        print(f"Operating point: stage-2 posterior mean ({n_post}/{P} params; "
              f"{np.abs(shift).mean():.2f} sd off pool median, max {np.abs(shift).max():.2f})")
    else:
        print(f"Operating point: stage-2 unavailable ({args.stage2}) — global fit")

    # Per-scenario whitened ω-Jacobian rows, stacked into one combined Fisher.
    mw_parts, scen_info = [], {}
    for scen, pool_path in pools.items():
        pnames, theta, x, onames, nsamp = _load_pool_standalone(
            pool_path, scen, cal_by_scen[scen], cross_dirs, args.default_n)
        if pnames != pnames0:
            raise ValueError(f"{scen}: param order differs from anchor — priors mismatch.")
        LP = np.log(theta)
        scale = np.median(np.abs(x), 0) + 1e-12
        Y0 = np.arcsinh(x / scale)
        Y0 = Y0 - Y0.mean(0)
        J, rfloor, ess, bw_mult = _fit_jacobian(LP, Y0, sd, center, localize)
        mw = _omega_rows(J, rfloor, nsamp) if args.gram == "hadamard" \
            else _plain_rows(J, rfloor, nsamp)
        mw_parts.append(mw)
        scen_info[scen] = dict(n_obs=len(onames), ess=float(ess),
                               n_range=[int(nsamp.min()), int(nsamp.max())])
        print(f"  {scen:45s} {len(onames):>2} obs  n∈[{nsamp.min()},{nsamp.max()}]  "
              f"ESS={ess:.0f}")

    Mw = np.vstack(mw_parts)                          # (Σ n_obs, P)
    ev, V = _eigendecompose(Mw)
    evn = ev / ev.max()

    U = (LP0 - med_lp) @ V                            # eigen-coords on anchor θ
    sigma_u_prior_pool = U.std(0)

    print(f"\nCombined ω-Fisher: {Mw.shape[0]} observable rows across "
          f"{len(pools)} scenario(s), {P} params")
    print(f"Spectrum (top {args.n_report}, log10 eig/max):")
    print("  " + "  ".join(f"{np.log10(max(e, 1e-12)):+.1f}"
                           for e in evn[:args.n_report]))
    for thr in [1e-1, 1e-2, 1e-3]:
        print(f"  # dirs > {thr:g}× max: {(evn > thr).sum()}")
    print(f"\nTop {args.n_report} directions (PR≈1 axis-aligned, PR≫1 combination):")
    for kk in range(min(args.n_report, P)):
        v = V[:, kk]
        top = np.argsort(-np.abs(v))[:4]
        pr = (v ** 2).sum() ** 2 / ((v ** 2) ** 2).sum()
        print(f"  dir{kk:02d} eig={evn[kk]:.3f} PR={pr:4.1f}  σ_u_prior={sigma_u_prior_pool[kk]:.3f}  "
              + ", ".join(f"{pnames0[i]}({v[i]:+.2f})" for i in top))

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    provenance = {
        "pools": {s: str(p) for s, p in pools.items()},
        "anchor_theta_hash": anchor_hash,
        "multi_scenario": bool(not args.pool),
        "n_weighted": True,
        "gram": args.gram,
        "scenario_info": scen_info,
        "stage2_path": str(args.stage2) if localize else None,
        "localized": bool(localize),
        "n_obs_total": int(Mw.shape[0]),
        "omega0": OMEGA0,
        "se_iqr_c": SE_IQR_C,
        "created": _dt.datetime.now().isoformat(timespec="seconds"),
    }
    np.savez(
        out,
        V=V,
        eigenvalues=ev,
        param_names=np.array(pnames0, dtype=object),
        operating_point=op_lp,
        sigma_u_prior_pool=sigma_u_prior_pool,
        provenance=np.array(provenance, dtype=object),
    )
    print(f"\nSaved eigenbasis → {out}  (V {V.shape}, {P} directions, "
          f"{'multi-scenario n-weighted' if not args.pool else 'single-pool'})")


if __name__ == "__main__":
    main()
