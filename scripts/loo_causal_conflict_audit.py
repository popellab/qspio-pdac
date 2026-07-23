"""LOO causal-conflict audit: drop one cosine-conflict target, retrain NPE,
ask whether the other target's *simulated* posterior predictive median
actually moves.

Implements item (1) of qsp-inference#40. The misspec audit flags conflict
pairs (A, B) when their residual-correction directions are anti-aligned
(cos < -0.3 in the Jacobian space). But cos < 0 ≠ causal coupling — A and
B can be anti-aligned simply because they share a common upstream driver
that they pull in opposite directions.

The original v1 of this script used a Jacobian-based linearization to
predict A's shift. That was circular (the cosine flag came from the same
Jacobian) and known to flatten for fold-change targets
(feedback_fold_change_needs_asymmetric_driver). v2 (this) does the proper
thing: actually simulate the retrained posterior and compare to the old
posterior on the SAME n_overlay draws (variance-canceling control).

For each conflict pair (A, B):
1. Drop B's column from x_train; retrain NPE on the cached sims.
2. Sample n_overlay log-space thetas from the new posterior.
3. Sample n_overlay log-space thetas from the original posterior (control).
4. Simulate BOTH sets through CppSimulator for only the scenario containing
   A (not all scenarios — single-scenario sims are ~4× cheaper).
5. Compare median(x_A_new) to median(x_A_control); report Δlog.

Verdict per (drop, check) direction:
  CAUSAL_COUPLING — |Δlog xA| ≥ noise floor + 0.30 (~35%)
  AMBIGUOUS       — within band
  SPURIOUS        — |Δlog| < noise floor; misspec audit verdict can drop
                    the "conflicts with B" clause (common upstream driver).

Noise floor is derived from the control sample's own log p05–p95 spread
× noise-margin (same pattern as scripts/symmetric_driver_audit.py).

Usage:
    # Smoke (1 pair, fast, small overlay):
    python scripts/loo_causal_conflict_audit.py \\
        --run figures/sbi_diag_drop_tumor_min \\
        --max-pairs 1 --max-epochs 50 --n-overlay 5

    # Full audit (slow — NPE retrain + sims per pair):
    python scripts/loo_causal_conflict_audit.py --max-epochs 500
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parent.parent
DEFAULT_RUN = REPO / "figures" / "sbi_stage2_current"

# Verdict thresholds (issue text uses "<10%" for SPURIOUS; 0.1 log ≈ 10.5%).
SPURIOUS_DELTA_MAX = 0.10
CAUSAL_DELTA_MIN = 0.30


def _empirical_prior_from_theta_train(theta_train, sbi_param_names: list[str]):
    """Build an independent-Gaussian prior in log-space from theta_train's
    per-column moments. theta_train is the actual prior sample the SBI was
    trained on (already log-space), so this is a faithful empirical estimate
    of the original SBI prior with the right dimensionality and ordering —
    avoiding the priors_csv-snapshot-drift problem on legacy runs.

    Independent Gaussians (no copula) — sbi's accept/reject sampler only
    needs ``log_prob`` and ``sample``; independence is fine for the LOO's
    purpose (does dropping data B move A's PP median).
    """
    import torch

    theta_np = theta_train.numpy() if hasattr(theta_train, "numpy") else np.asarray(theta_train)
    mu = theta_np.mean(axis=0)
    # Use unbiased std; clamp to a tiny floor to avoid degenerate dims.
    sigma = np.clip(theta_np.std(axis=0, ddof=1), 1e-6, None)
    base = torch.distributions.Normal(
        loc=torch.tensor(mu, dtype=torch.float32),
        scale=torch.tensor(sigma, dtype=torch.float32),
    )
    # Wrap to broadcast log_prob to a scalar per row (Independent reinterprets
    # the last dim as event_dim → log_prob returns shape (N,) not (N, D)).
    prior = torch.distributions.Independent(base, 1)
    return prior, list(sbi_param_names)


def _load_prior(run_dir: Path, theta_train, sbi_param_names: list[str]):
    """Return (prior, param_names, source). Prefers the exact serialized
    prior object (artifacts/prior.pkl, written by sbi_runner) so the LOO
    retrain uses the identical prior the original NPE saw — composite-copula
    correlations included. Falls back to an independent-Gaussian moment fit
    from theta_train for runs that predate prior.pkl."""
    import torch

    pkl = run_dir / "artifacts" / "prior.pkl"
    if pkl.is_file():
        try:
            prior = torch.load(pkl, map_location="cpu", weights_only=False)
            n_dim = int(prior.event_shape[0])
            if n_dim != len(sbi_param_names):
                print(f"  WARNING: prior.pkl is {n_dim}D but SBI used "
                      f"{len(sbi_param_names)} params; falling back to empirical prior")
            else:
                return prior, list(sbi_param_names), "serialized (prior.pkl)"
        except Exception as e:  # pragma: no cover - best-effort load
            print(f"  WARNING: failed to load prior.pkl ({e}); using empirical prior")
    prior, names = _empirical_prior_from_theta_train(theta_train, sbi_param_names)
    return prior, names, "empirical (theta_train moment fit — approximate)"


def _split_observable(obs_full: str) -> tuple[str, str]:
    if "/" not in obs_full:
        raise ValueError(f"observable {obs_full!r} missing scenario prefix")
    scen, _, tid = obs_full.partition("/")
    return scen, tid


def build_simulator(scen_name: str, run_cfg: dict, priors_csv: Path, cache_dir: Path):
    from qsp_hpc.simulation.cpp_simulator import CppSimulator
    from maple.core.calibration import load_calibration_targets
    scen_cfg = run_cfg["scenarios"][scen_name]
    cal_targets = [REPO / d for d in scen_cfg["calibration_targets"]]
    scenario_yaml = REPO / "scenarios" / f"{scen_name}.yaml"
    return CppSimulator(
        priors_csv=priors_csv,
        binary_path=run_cfg["cpp_binary_path"],
        template_xml=run_cfg["cpp_template_xml"],
        subtree=run_cfg.get("cpp_subtree", "QSP"),
        model_version=f"{run_cfg.get('model_version', 'v1')}_loo_audit",
        scenario=scen_name,
        submodel_priors_yaml=REPO / run_cfg["submodel_priors_yaml"],
        scenario_yaml=scenario_yaml,
        drug_metadata_yaml=run_cfg["cpp_drug_metadata_yaml"],
        healthy_state_yaml=run_cfg["cpp_healthy_state_yaml"],
        test_stats_df=load_calibration_targets(cal_targets),
        model_structure_file=REPO / run_cfg["model_structure_file"],
        t_end_days=scen_cfg.get("t_end_days", 1.0),
        seed=run_cfg.get("seed", 2025),
        cache_dir=cache_dir,
        verbose=False,
    )


def align_theta_to_priors(
    theta_log: np.ndarray,          # shape (N, len(sbi_param_names))
    sbi_param_names: list[str],
    priors_param_names: list[str],
    prior_medians: pd.Series,        # indexed by name, value in linear space
) -> np.ndarray:
    """Convert log-space thetas in NPE order to linear-space thetas in
    priors_csv order, padding missing names with their prior median and
    dropping NPE-only extras (mirrors symmetric_driver_audit alignment)."""
    name_to_col = {n: i for i, n in enumerate(sbi_param_names)}
    out = np.empty((theta_log.shape[0], len(priors_param_names)), dtype=float)
    for j, name in enumerate(priors_param_names):
        if name in name_to_col:
            out[:, j] = np.exp(theta_log[:, name_to_col[name]])
        else:
            out[:, j] = float(prior_medians[name])
    return out


def retrain_npe_dropping_one(
    theta_train,
    x_train_full,
    obs_full_t,
    drop_idx: int,
    prior,
    npe_cfg: dict,
    max_epochs: int,
    n_posterior: int,
    npe_seed: int,
    verbose: bool = False,
):
    """Drop column drop_idx from x_train and obs, retrain NPE on the cached
    sims, sample n_posterior log-space thetas from the new posterior.
    Returns (samples_log, train_seconds)."""
    import torch
    from sbi.inference import NPE
    from sbi.neural_nets import posterior_nn

    torch.manual_seed(npe_seed)
    keep = list(range(x_train_full.shape[1]))
    keep.pop(drop_idx)
    keep_t = torch.tensor(keep, dtype=torch.long)
    x_train = x_train_full.index_select(1, keep_t).contiguous()
    obs_drop = obs_full_t.index_select(0, keep_t).contiguous()

    de = posterior_nn(
        model="nsf",
        hidden_features=npe_cfg["hidden_features"],
        num_transforms=npe_cfg["num_transforms"],
        num_bins=npe_cfg["num_bins"],
    )
    inference = NPE(prior=prior, density_estimator=de)
    inference = inference.append_simulations(theta_train, x_train)
    if verbose:
        print(f"    training NPE on {x_train.shape[0]}×{x_train.shape[1]} (dropped col {drop_idx})...")
    t0 = time.time()
    inference.train(
        training_batch_size=npe_cfg["batch_size"],
        max_num_epochs=max_epochs,
        show_train_summary=False,
    )
    posterior = inference.build_posterior()
    samples_log = posterior.sample((n_posterior,), x=obs_drop, show_progress_bars=False).numpy()
    return samples_log, time.time() - t0


def _classify(delta_log: float, noise_floor: float) -> tuple[str, str]:
    """Decision tree:

      |Δlog| ≥ floor  and  |Δlog| ≥ 0.30  -> CAUSAL_COUPLING
      |Δlog| ≥ floor  and  |Δlog| < 0.30  -> AMBIGUOUS
      |Δlog| < floor  and  floor < 0.30   -> SPURIOUS   (trustworthy null)
      |Δlog| < floor  and  floor ≥ 0.30   -> UNDERPOWERED (null but the
                                            floor was too coarse to trust)
    """
    a = abs(delta_log)
    spur_thr = max(SPURIOUS_DELTA_MAX, noise_floor)
    cleared_floor = a >= spur_thr
    if cleared_floor:
        if a >= CAUSAL_DELTA_MIN:
            return "CAUSAL_COUPLING", (
                f"|Δlog xA|={a:.3f} ≥ floor={spur_thr:.3f} and ≥ {CAUSAL_DELTA_MIN}; "
                "dropping B materially shifts A — genuine causal coupling"
            )
        return "AMBIGUOUS", (
            f"|Δlog xA|={a:.3f} cleared floor={spur_thr:.3f} but < {CAUSAL_DELTA_MIN}; "
            "modest shift — neither clearly spurious nor clearly causal"
        )
    # Null-ish result (|Δlog| under the floor). Whether it is trustworthy
    # depends on whether the floor was tight enough to have seen a real
    # (≥ CAUSAL_DELTA_MIN) effect.
    if noise_floor >= CAUSAL_DELTA_MIN:
        return "UNDERPOWERED", (
            f"|Δlog xA|={a:.3f} < floor={noise_floor:.3f}, and floor ≥ causal "
            f"threshold {CAUSAL_DELTA_MIN} — a real coupling would have been "
            f"swallowed too. Raise --n-overlay (floor ∝ 1/√N) to resolve this pair"
        )
    return "SPURIOUS", (
        f"|Δlog xA|={a:.3f} < floor={spur_thr:.3f}; dropping B left A's PP "
        f"median within sampling noise — likely common-upstream-driver artifact"
    )


def simulate_thetas(
    sim,
    theta_linear: np.ndarray,
    pool_suffix: str,
):
    """Run CppSimulator on a theta matrix (linear space, priors_csv order).
    Returns the pandas DataFrame of test stats."""
    _, table = sim.simulate_with_parameters(
        theta_linear, backend="local", pool_suffix=pool_suffix,
    )
    return table.to_pandas()


def extract_target_distribution(df: pd.DataFrame, target_id: str) -> dict:
    col = f"ts:{target_id}"
    if col not in df.columns:
        raise RuntimeError(f"target column {col!r} missing from simulator output")
    ok = df["status"] == 0 if "status" in df.columns else pd.Series([True] * len(df))
    vals = df.loc[ok, col].astype(float).dropna().values
    if len(vals) == 0:
        return {"median": np.nan, "p05": np.nan, "p95": np.nan, "n_valid": 0, "n_total": len(df)}
    return {
        "median": float(np.median(vals)),
        "p05": float(np.percentile(vals, 5)),
        "p95": float(np.percentile(vals, 95)),
        "n_valid": int(ok.sum()),
        "n_total": int(len(df)),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--run", type=Path, default=DEFAULT_RUN)
    ap.add_argument("--max-pairs", type=int, default=None,
                    help="Limit to top-N conflict pairs by |cosine_similarity|")
    ap.add_argument("--max-epochs", type=int, default=200,
                    help="NPE training epochs per LOO retrain (default 200)")
    ap.add_argument("--n-overlay", type=int, default=20,
                    help="Posterior draws per side (LOO and control) to simulate")
    ap.add_argument("--noise-margin", type=float, default=2.0,
                    help="Number of median-difference SEs for the SPURIOUS cutoff "
                         "(noise floor = noise_margin · 0.539·span/√N; default 2.0 ≈ 95%%)")
    ap.add_argument("--directions", choices=["one", "both"], default="one",
                    help="'one' = drop B check A only; 'both' = also drop A check B")
    ap.add_argument("--priors-csv", type=Path, default=None,
                    help="Override priors CSV (default: <run>/delta_analysis/input/pdac_priors.csv, "
                         "or live parameters/pdac_priors.csv if absent)")
    ap.add_argument("--cache-dir", type=Path,
                    default=REPO / "cache" / "loo_conflict_audit")
    ap.add_argument("--npe-seed", type=int, default=2026)
    ap.add_argument("--draw-seed", type=int, default=2026)
    args = ap.parse_args()

    if not args.run.exists():
        print(f"ERROR: run dir not found: {args.run}", file=sys.stderr)
        return 1

    import torch  # local import — keep --help fast

    # Artifacts
    art = args.run / "artifacts"
    theta_train = torch.load(art / "theta_train.pt", map_location="cpu", weights_only=False)
    x_train = torch.load(art / "x_train.pt", map_location="cpu", weights_only=False)
    obs = np.load(art / "obs_transformed.npy").ravel().astype(np.float32)
    obs_t = torch.from_numpy(obs)
    with open(art / "observable_names.json") as f:
        obs_names = json.load(f)
    with open(art / "param_names.json") as f:
        sbi_param_names = json.load(f)
    npe_cfg = json.loads((art / "npe_config.json").read_text())

    # Conflict pairs
    conflicts_path = args.run / "jacobian" / "target_conflicts.csv"
    if not conflicts_path.is_file():
        print(f"No conflict pairs at {conflicts_path}; nothing to audit.")
        return 0
    pairs = pd.read_csv(conflicts_path)
    pairs["abs_cos"] = pairs["cosine_similarity"].abs()
    pairs = pairs.sort_values("abs_cos", ascending=False).reset_index(drop=True)
    if args.max_pairs:
        pairs = pairs.head(args.max_pairs)

    # Original posterior (used for variance-canceling control sims)
    posterior_samples = pd.read_csv(args.run / "posterior_samples.csv")

    # Empirical prior built from theta_train (matches SBI's prior up to
    # sample noise + dimensionality). Avoids the snapshot-drift problem
    # where the live priors CSV has different params than the original SBI
    # was trained on.
    prior, priors_param_names, prior_source = _load_prior(
        args.run, theta_train, sbi_param_names
    )
    print(f"  prior: {prior_source} ({len(priors_param_names)} dims)")

    # CppSimulator still needs a real priors CSV file. Use the live one if no
    # snapshot exists; alignment helper pads/drops to handle any drift.
    if args.priors_csv is not None:
        priors_csv = args.priors_csv
    else:
        snap = args.run / "delta_analysis" / "input" / "pdac_priors.csv"
        priors_csv = snap if snap.is_file() else REPO / "parameters" / "pdac_priors.csv"
    print(f"  priors_csv (for simulator): {priors_csv}")
    priors_df = pd.read_csv(priors_csv)
    sim_priors_param_names = priors_df["name"].tolist()
    prior_medians = priors_df.set_index("name")["median"]

    # run_cfg drives simulator setup
    run_cfg = json.loads((args.run / "run_config.json").read_text())

    print(f"=== loo_causal_conflict_audit ===")
    print(f"  run:         {args.run}")
    print(f"  pairs:       {len(pairs)} (top {args.max_pairs or 'all'} by |cosine|)")
    print(f"  retrain:     max_epochs={args.max_epochs}, n_overlay={args.n_overlay}, "
          f"directions={args.directions}")
    print()

    # Pre-draw control rows from old posterior (same indices reused for all
    # pairs in a given scenario so we can warm-start the cache).
    draw_rng = np.random.default_rng(args.draw_seed)
    ctrl_idx = draw_rng.choice(len(posterior_samples), size=args.n_overlay, replace=False)
    ctrl_thetas_by_scen: dict[str, np.ndarray] = {}

    # Cache simulators per scenario
    sims: dict[str, object] = {}

    results = []
    for pi, pair in pairs.iterrows():
        A = pair["target_a"]
        B = pair["target_b"]
        cos = float(pair["cosine_similarity"])
        directions = [(B, A)]
        if args.directions == "both":
            directions.append((A, B))

        for drop_name, check_name in directions:
            print(f"[pair {pi+1}/{len(pairs)}] cos={cos:+.2f}  drop={drop_name}  check={check_name}")
            if drop_name not in obs_names:
                print(f"  skip: {drop_name} not in observable_names")
                continue
            check_scen, check_tid = _split_observable(check_name)
            if check_scen not in run_cfg["scenarios"]:
                print(f"  skip: scenario {check_scen} not in run_config")
                continue

            # 1. Retrain NPE
            drop_idx = obs_names.index(drop_name)
            new_theta_log, train_s = retrain_npe_dropping_one(
                theta_train=theta_train,
                x_train_full=x_train,
                obs_full_t=obs_t,
                drop_idx=drop_idx,
                prior=prior,
                npe_cfg=npe_cfg,
                max_epochs=args.max_epochs,
                n_posterior=args.n_overlay,
                npe_seed=args.npe_seed,
                verbose=True,
            )

            # 2. Align thetas to priors_csv order (linear space)
            new_theta_lin = align_theta_to_priors(
                new_theta_log, sbi_param_names, sim_priors_param_names, prior_medians
            )

            # 3. Build simulator (cache per scenario)
            if check_scen not in sims:
                sims[check_scen] = build_simulator(
                    check_scen, run_cfg, priors_csv, args.cache_dir
                )
            sim = sims[check_scen]

            # 4. Simulate LOO posterior
            t0 = time.time()
            df_loo = simulate_thetas(
                sim, new_theta_lin,
                pool_suffix=f"loo_drop_{drop_name.replace('/', '__')}",
            )
            sim_loo_s = time.time() - t0
            stats_loo = extract_target_distribution(df_loo, check_tid)

            # 5. Control sims from old posterior (same n_overlay draws)
            if check_scen not in ctrl_thetas_by_scen:
                ctrl_df = posterior_samples.iloc[ctrl_idx]
                ctrl_lin = np.empty((len(ctrl_df), len(sim_priors_param_names)))
                for j, name in enumerate(sim_priors_param_names):
                    if name in ctrl_df.columns:
                        ctrl_lin[:, j] = ctrl_df[name].to_numpy(dtype=float)
                    else:
                        ctrl_lin[:, j] = float(prior_medians[name])
                ctrl_thetas_by_scen[check_scen] = ctrl_lin
            t0 = time.time()
            df_ctrl = simulate_thetas(
                sim, ctrl_thetas_by_scen[check_scen],
                pool_suffix=f"loo_control_seed{args.draw_seed}",
            )
            sim_ctrl_s = time.time() - t0
            stats_ctrl = extract_target_distribution(df_ctrl, check_tid)

            # 6. Compare medians + classify against control noise floor
            if (np.isfinite(stats_loo["median"]) and stats_loo["median"] > 0
                    and np.isfinite(stats_ctrl["median"]) and stats_ctrl["median"] > 0):
                delta_log = np.log(stats_loo["median"]) - np.log(stats_ctrl["median"])
            else:
                delta_log = np.nan

            # Noise floor = sampling noise of the median COMPARISON, not the
            # intrinsic spread of the posterior predictive. The latter does
            # not shrink with N; the former does. SE of a sample median ≈
            # 1.253·σ/√N; σ ≈ log-span / 3.29 (p05–p95 = 3.29σ for normal);
            # the difference of two independent medians multiplies by √2:
            #   SE(Δlog) ≈ √2 · 1.253/3.29 · span/√N ≈ 0.539 · span/√N
            # noise_margin is then the number of SEs for the SPURIOUS cutoff
            # (default 2.0 ≈ 95%).
            if (np.isfinite(stats_ctrl["p05"]) and stats_ctrl["p05"] > 0
                    and np.isfinite(stats_ctrl["p95"]) and stats_ctrl["p95"] > 0):
                ctrl_log_span = np.log(stats_ctrl["p95"]) - np.log(stats_ctrl["p05"])
                n_eff = max(min(stats_loo["n_valid"], stats_ctrl["n_valid"]), 1)
                median_diff_se = 0.539 * ctrl_log_span / np.sqrt(n_eff)
                noise_floor = args.noise_margin * median_diff_se
            else:
                noise_floor = 0.0

            if not np.isfinite(delta_log):
                verdict, note = "INDETERMINATE", "missing or non-positive simulated medians"
            else:
                verdict, note = _classify(delta_log, noise_floor)

            print(f"  trained {train_s:.0f}s | sims loo={sim_loo_s:.0f}s ctrl={sim_ctrl_s:.0f}s "
                  f"| n_valid loo={stats_loo['n_valid']}/{stats_loo['n_total']} "
                  f"ctrl={stats_ctrl['n_valid']}/{stats_ctrl['n_total']}")
            print(f"  median_loo={stats_loo['median']:.3g}  median_ctrl={stats_ctrl['median']:.3g}  "
                  f"Δlog={delta_log:+.3f}  floor={noise_floor:.3f}  → {verdict}")
            print(f"  {note}")

            results.append({
                "target_a": A, "target_b": B,
                "cosine_similarity": cos,
                "dropped": drop_name, "checked": check_name,
                "median_loo": stats_loo["median"],
                "median_control": stats_ctrl["median"],
                "delta_log": delta_log,
                "noise_floor": noise_floor,
                "verdict": verdict, "note": note,
                "n_valid_loo": stats_loo["n_valid"],
                "n_valid_control": stats_ctrl["n_valid"],
                "train_seconds": train_s,
                "sim_loo_seconds": sim_loo_s,
                "sim_control_seconds": sim_ctrl_s,
            })

    if not results:
        print("No usable conflict pairs after filtering.")
        return 0

    out_df = pd.DataFrame(results).sort_values("delta_log", key=np.abs, ascending=False)
    out_path = args.run / "jacobian" / "loo_conflict_audit.csv"
    out_df.to_csv(out_path, index=False)

    print()
    print("=" * 70)
    print("Summary")
    print("=" * 70)
    for k, v in out_df["verdict"].value_counts().to_dict().items():
        print(f"  {k}: {v}")
    print()
    cols = ["target_a", "target_b", "cosine_similarity", "dropped", "checked",
            "delta_log", "noise_floor", "verdict"]
    print(out_df[cols].to_string(index=False, max_colwidth=70))

    if args.directions == "both":
        both_spurious = []
        for (a, b), g in out_df.groupby(["target_a", "target_b"]):
            if len(g) == 2 and (g["verdict"] == "SPURIOUS").all():
                both_spurious.append((a, b))
        if both_spurious:
            print()
            print("Pairs SPURIOUS in BOTH directions (drop 'conflicts with' clause in misspec verdict):")
            for a, b in both_spurious:
                print(f"  {a}  ↔  {b}")

    print()
    print(f"  out: {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
