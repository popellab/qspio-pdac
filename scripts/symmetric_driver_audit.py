"""Symmetric-driver audit: probe whether the named top driver actually moves
each outside-CI target under a posterior-overlay sweep.

Implements item (2) of qsp-inference#40. For every target outside the 90% PP
CI, the canonical misspec audit names a "top driver" by Jacobian magnitude.
This audit checks whether that driver — under a posterior-cloud sweep at
posterior median ± a few decades — actually moves the target *in the
direction the residual demands*. A driver that doesn't move the target
(or moves it the wrong way) is **effectively symmetric**: prior tuning
on it will not close the gap.

Per the issue update tying (2) to (4): the sweep is run across an
ensemble of joint-posterior draws (not a single posterior median), so
multimodality / θ-conditional sensitivity is visible.

Usage:
    # Audit the promoted run with default settings (top-1 driver per target,
    # 10 draws × 3 sweep multipliers per driver):
    python scripts/symmetric_driver_audit.py

    # Different run, more draws, narrower sweep:
    python scripts/symmetric_driver_audit.py \\
        --run figures/sbi_diag_drop_tumor_min \\
        --n-overlay 20 --sweep-multipliers 0.1 10

    # Limit to a subset of scenarios:
    python scripts/symmetric_driver_audit.py --scenarios baseline_no_treatment,gvax_neoadjuvant_zheng2022

Outputs (in <run>/jacobian/):
    symmetric_driver_audit.csv  — one row per (observable, driver, sweep_value)
    symmetric_driver_summary.csv — one row per (observable, driver) with verdict

Verdict per (observable, driver):
  - ``ASYMMETRIC``: at least one sweep value moved the target in the desired
    direction by ≥ asymmetric-threshold (default 0.2 log units).
  - ``SYMMETRIC``: no sweep value moves the target the desired way enough.
  - ``MIXED``: different sweep directions move it different ways (non-monotone).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parent.parent
DEFAULT_RUN = REPO / "figures" / "sbi_stage2_current"


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------

def load_outside_ci_targets(run_dir: Path) -> pd.DataFrame:
    """Targets outside 90% PP CI, with z_residual sign (residual > 0 => sim too
    high => want to DECREASE sim) and top_param from misspec_verdicts."""
    verdicts = pd.read_csv(run_dir / "jacobian" / "misspec_verdicts.csv")
    needed = {"observable", "z_residual", "top_param"}
    missing = needed - set(verdicts.columns)
    if missing:
        raise RuntimeError(f"misspec_verdicts.csv missing columns: {missing}")
    return verdicts[["observable", "z_residual", "top_param"]].copy()


def load_jacobian(run_dir: Path) -> pd.DataFrame:
    """obs × param elasticity matrix."""
    return pd.read_csv(run_dir / "jacobian" / "jacobian.csv", index_col=0)


def split_observable(obs_full: str) -> tuple[str, str]:
    """Observable in artifacts is ``<scenario>/<target_id>``. Split on first /."""
    if "/" not in obs_full:
        raise ValueError(f"observable {obs_full!r} missing scenario prefix")
    scen, _, tid = obs_full.partition("/")
    return scen, tid


def pick_top_drivers(
    jac: pd.DataFrame,
    obs_full: str,
    k: int,
    exclude: set[str] | None = None,
) -> list[str]:
    """Top-K params by absolute Jacobian for this obs row. Excludes nuisance
    sigma/translation params (heuristic on name) and any explicit exclusions."""
    if obs_full not in jac.index:
        return []
    row = jac.loc[obs_full]
    exclude = exclude or set()
    candidates = [
        (p, abs(float(v)))
        for p, v in row.items()
        if p not in exclude
        and not p.startswith("sigma_")
        and not p.startswith("translation_")
    ]
    candidates.sort(key=lambda r: r[1], reverse=True)
    return [p for p, _ in candidates[:k]]


# ---------------------------------------------------------------------------
# Simulator setup (mirrors workflows/run_ppc_clinical.py:build_simulator)
# ---------------------------------------------------------------------------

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
        model_version=f"{run_cfg.get('model_version', 'v1')}_symmetric_driver_audit",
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


# ---------------------------------------------------------------------------
# Sweep runner
# ---------------------------------------------------------------------------

@dataclass
class SweepResult:
    observable: str
    driver: str
    sweep_value: float
    sweep_mult: float
    target_median: float
    target_p05: float
    target_p95: float
    z_residual_sign: int
    n_valid: int
    n_total: int


def run_scenario_sweeps(
    scen_name: str,
    targets_in_scen: pd.DataFrame,
    drivers_per_target: dict[str, list[str]],
    posterior: pd.DataFrame,
    param_names: list[str],
    sweep_mults: list[float],
    n_overlay: int,
    run_cfg: dict,
    priors_csv: Path,
    cache_dir: Path,
    rng: np.random.Generator,
) -> list[SweepResult]:
    """For one scenario: build the union of (driver, sweep_mult) pairs needed
    by its outside-CI targets, run the sims, extract per-target observable
    distributions."""
    # Union of drivers needed in this scenario
    drivers_union: set[str] = set()
    for obs_full, drivers in drivers_per_target.items():
        scen, _ = split_observable(obs_full)
        if scen == scen_name:
            drivers_union.update(drivers)
    drivers_union &= set(param_names)  # only drivers in posterior space are sweepable

    if not drivers_union:
        return []

    # Always include ×1 as a control: it runs the SAME N draws with no
    # override, so the resulting per-target distribution is the small-sample
    # baseline we should compare ×0.1 / ×10 against. Comparing to the
    # full-posterior predictive median is wrong — it conflates the driver
    # effect with the difference between an n_overlay-draw subset and the
    # full cloud, which is exactly the noise that produced the false
    # ASYMMETRIC_WRONG_WAY verdict on k_PSC_to_apCAF in initial smoke.
    sweep_mults = sorted(set([float(m) for m in sweep_mults] + [1.0]))
    print(f"  [{scen_name}] {len(drivers_union)} unique drivers × {len(sweep_mults)} mults "
          f"(incl. ×1 control) = {len(drivers_union)*len(sweep_mults)} sweep batches")
    sim = build_simulator(scen_name, run_cfg, priors_csv, cache_dir)

    # Sample n_overlay draws (same draws across all sweep batches in this scenario)
    idx = rng.choice(len(posterior), size=min(n_overlay, len(posterior)), replace=False)
    base_theta = posterior.iloc[idx][param_names].to_numpy(dtype=float)
    # Posterior median per param (for multiplier reference)
    med = np.median(posterior[param_names].to_numpy(dtype=float), axis=0)
    param_idx = {p: i for i, p in enumerate(param_names)}

    results: list[SweepResult] = []
    for driver in sorted(drivers_union):
        d_i = param_idx[driver]
        med_val = float(med[d_i])
        if not np.isfinite(med_val) or med_val <= 0:
            print(f"    skip driver={driver}: median {med_val} non-positive")
            continue
        for mult in sweep_mults:
            theta_mod = base_theta.copy()
            theta_mod[:, d_i] = mult * med_val
            t0 = time.time()
            _, table = sim.simulate_with_parameters(
                theta_mod, backend="local",
                pool_suffix=f"symmetric_driver_{driver}_{mult:.3g}",
            )
            elapsed = time.time() - t0
            df = table.to_pandas()
            # CppSimulator status: 0 = success, non-zero = failed (CVODE crash, etc.)
            ok = df["status"] == 0 if "status" in df.columns else pd.Series([True] * len(df))
            n_valid = int(ok.sum())
            # Per-target observable extraction. Only emit (obs, driver) when
            # this driver was a candidate for that obs — the batched sim
            # produces values for every target in the scenario, but
            # reporting non-candidate (obs, driver) pairs would clutter the
            # audit with spurious driver attributions.
            for _, t in targets_in_scen.iterrows():
                if driver not in drivers_per_target.get(t["observable"], []):
                    continue
                _, target_id = split_observable(t["observable"])
                col = f"ts:{target_id}"
                if col not in df.columns:
                    print(f"      WARNING: {col} not in sim output for {scen_name}")
                    continue
                vals = df.loc[ok, col].astype(float).dropna().values
                if len(vals) == 0:
                    median = p05 = p95 = np.nan
                else:
                    median = float(np.median(vals))
                    p05 = float(np.percentile(vals, 5))
                    p95 = float(np.percentile(vals, 95))
                results.append(SweepResult(
                    observable=t["observable"],
                    driver=driver,
                    sweep_value=mult * med_val,
                    sweep_mult=mult,
                    target_median=median,
                    target_p05=p05,
                    target_p95=p95,
                    z_residual_sign=int(np.sign(t["z_residual"])),
                    n_valid=n_valid,
                    n_total=len(df),
                ))
            print(f"    driver={driver} ×{mult}: {elapsed:.1f}s, n_valid={n_valid}/{len(df)}")
    return results


# ---------------------------------------------------------------------------
# Verdict
# ---------------------------------------------------------------------------

def classify_driver(
    obs_results: pd.DataFrame,
    z_sign: int,
    asymmetric_threshold: float = 0.2,
    noise_margin: float = 0.15,
) -> tuple[str, str]:
    """Per (observable, driver) verdict.

    obs_results has one row per sweep_mult with target_median / p05 / p95.
    The ×1 row IS the control baseline — comparing ×0.1 / ×10 to the
    full-posterior predictive median conflates driver effect with the
    small-sample variance of the n_overlay-draw subset.

    z_sign > 0  -> sim too HIGH, want decrease (delta_log < 0 is desired)
    z_sign < 0  -> sim too LOW, want increase (delta_log > 0 is desired)

    A per-target noise floor is derived from the ×1 control's log p05/p95
    spread (spread × noise_margin); sweep shifts below that floor are
    discarded as small-sample variance.
    """
    desired = -z_sign  # +1 if want sim higher, -1 if want sim lower
    if desired == 0:
        return "INDETERMINATE", "z_residual=0"

    # Identify the ×1 control row
    ctrl_rows = obs_results[np.isclose(obs_results["sweep_mult"], 1.0)]
    if len(ctrl_rows) != 1:
        return "INDETERMINATE", "missing ×1 control row"
    ctrl = ctrl_rows.iloc[0]
    if not np.isfinite(ctrl["target_median"]) or ctrl["target_median"] <= 0:
        return "INDETERMINATE", "×1 control median non-positive"
    log_ctrl = np.log(float(ctrl["target_median"]))

    # Noise floor: half the log p95-p05 span of the control, scaled by
    # noise_margin. Falls back to absolute threshold floor when the
    # control distribution is degenerate (p05 or p95 non-positive).
    if (
        np.isfinite(ctrl.get("target_p05", np.nan))
        and np.isfinite(ctrl.get("target_p95", np.nan))
        and ctrl["target_p05"] > 0
        and ctrl["target_p95"] > 0
    ):
        ctrl_log_span = np.log(float(ctrl["target_p95"])) - np.log(float(ctrl["target_p05"]))
        noise_floor = float(noise_margin) * ctrl_log_span
    else:
        noise_floor = 0.0

    deltas = []
    for _, r in obs_results.iterrows():
        if np.isclose(r["sweep_mult"], 1.0):
            continue
        m = r["target_median"]
        if not np.isfinite(m) or m <= 0:
            continue
        d = np.log(float(m)) - log_ctrl
        deltas.append((r["sweep_mult"], d))
    if not deltas:
        return "INDETERMINATE", "no non-control sweep medians"

    significant = [(mult, d) for mult, d in deltas if abs(d) >= noise_floor]
    if not significant:
        return "SYMMETRIC", (
            f"no sweep value moves target above noise floor "
            f"(max |Δlog|={max(abs(d) for _,d in deltas):.2f}, floor={noise_floor:.2f}); "
            "prior tuning will not close gap"
        )

    moves_desired = [d for _, d in significant if d * desired > 0]
    moves_against = [d for _, d in significant if d * desired < 0]
    max_desired = max((abs(d) for d in moves_desired), default=0.0)
    max_against = max((abs(d) for d in moves_against), default=0.0)
    thr = max(asymmetric_threshold, noise_floor)

    if max_desired >= thr and max_against < thr:
        return "ASYMMETRIC", (
            f"max desired-direction Δlog={max_desired:.2f} ≥ thr={thr:.2f} "
            f"(noise floor={noise_floor:.2f})"
        )
    if max_against >= thr and max_desired < thr:
        return "ASYMMETRIC_WRONG_WAY", (
            f"sweep moves target the wrong way (max |Δlog|={max_against:.2f} vs thr={thr:.2f}); "
            "driver coupling has wrong sign — top-driver attribution may be a Jacobian alias"
        )
    if max_desired >= thr and max_against >= thr:
        return "MIXED", (
            f"non-monotone: desired-direction Δlog={max_desired:.2f}, "
            f"against={max_against:.2f} (thr={thr:.2f})"
        )
    return "SYMMETRIC", (
        f"no sweep value moves target ≥ thr={thr:.2f}; prior tuning will not close gap"
    )


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--run", type=Path, default=DEFAULT_RUN)
    ap.add_argument("--top-k", type=int, default=1,
                    help="Number of candidate drivers to probe per target (default: 1 = top_param only)")
    ap.add_argument("--n-overlay", type=int, default=10)
    ap.add_argument("--sweep-multipliers", nargs="+", type=float, default=[0.1, 10.0],
                    help="Sweep multipliers (relative to posterior median). ×1 is always included as a control baseline.")
    ap.add_argument("--asymmetric-threshold", type=float, default=0.2,
                    help="Min |delta log obs| in desired direction *relative to the ×1 control* to count as asymmetric (default 0.2 ≈ ±22%%)")
    ap.add_argument("--noise-margin", type=float, default=0.15,
                    help="Factor multiplied with the ×1 control's MAD to set a per-target minimum |delta| floor. Sweep shifts below the floor are treated as noise (default 0.15).")
    ap.add_argument("--scenarios", default=None,
                    help="Comma-separated scenario subset (default: all in run_config)")
    ap.add_argument("--max-targets", type=int, default=None,
                    help="Limit to top-N outside-CI targets (by |z_residual|) for faster smoke tests")
    ap.add_argument("--priors-csv", type=Path, default=None,
                    help="Override priors CSV (default: <run>/delta_analysis/input/pdac_priors.csv)")
    ap.add_argument("--cache-dir", type=Path,
                    default=REPO / "cache" / "symmetric_driver_audit")
    ap.add_argument("--seed", type=int, default=2026)
    args = ap.parse_args()

    if not args.run.exists():
        print(f"ERROR: run dir not found: {args.run}", file=sys.stderr)
        return 1

    run_cfg = json.loads((args.run / "run_config.json").read_text())
    priors_csv = args.priors_csv or (args.run / "delta_analysis" / "input" / "pdac_priors.csv")
    if not priors_csv.is_file():
        print(f"ERROR: priors CSV not found: {priors_csv}", file=sys.stderr)
        return 1

    targets = load_outside_ci_targets(args.run)
    # Scenario filter applied BEFORE max-targets so the truncation lands in
    # the scenarios actually being walked.
    all_scenarios = list(run_cfg["scenarios"].keys())
    if args.scenarios:
        wanted = set(args.scenarios.split(","))
        scenarios = [s for s in all_scenarios if s in wanted]
        targets = targets[targets["observable"].apply(
            lambda o: o.split("/", 1)[0] in wanted
        )].copy()
    else:
        scenarios = all_scenarios
    if args.max_targets:
        targets = targets.reindex(targets["z_residual"].abs().sort_values(ascending=False).index).head(args.max_targets)
    jac = load_jacobian(args.run)
    posterior = pd.read_csv(args.run / "posterior_samples.csv")
    # Align to the simulator's priors CSV order. CppSimulator requires
    # theta columns to match the priors CSV row order exactly. Posterior
    # may have drifted (different snapshot); pad missing names with their
    # prior median value and drop posterior-only extras.
    priors_df = pd.read_csv(priors_csv)
    param_names = priors_df["name"].tolist()
    priors_med = priors_df.set_index("name")["median"]
    missing = [p for p in param_names if p not in posterior.columns]
    if missing:
        print(f"  ({len(missing)} priors_csv names not in posterior; padding with prior medians)")
        for p in missing:
            posterior[p] = float(priors_med[p])
    extra = [c for c in posterior.columns if c not in set(param_names) and not c.startswith("_")]
    if extra:
        print(f"  ({len(extra)} posterior columns not in priors_csv; dropped: {extra[:3]}{'...' if len(extra)>3 else ''})")

    drivers_per_target: dict[str, list[str]] = {}
    for _, t in targets.iterrows():
        candidates = pick_top_drivers(jac, t["observable"], args.top_k)
        # Ensure misspec_verdicts.top_param appears first (canonical "top driver")
        if isinstance(t["top_param"], str) and t["top_param"]:
            candidates = [t["top_param"]] + [c for c in candidates if c != t["top_param"]]
            candidates = candidates[:args.top_k]
        drivers_per_target[t["observable"]] = candidates

    print(f"=== symmetric_driver_audit ===")
    print(f"  run:         {args.run}")
    print(f"  outside-CI:  {len(targets)} targets")
    print(f"  drivers:     top-{args.top_k} per target")
    print(f"  sweep:       ×{args.sweep_multipliers}, n_overlay={args.n_overlay}")
    print(f"  scenarios:   {scenarios}")
    print()

    rng = np.random.default_rng(args.seed)
    all_results: list[SweepResult] = []
    for scen_name in scenarios:
        scen_targets = targets[targets["observable"].str.startswith(f"{scen_name}/")].copy()
        if len(scen_targets) == 0:
            continue
        scen_drivers = {
            obs: drivers_per_target[obs] for obs in scen_targets["observable"]
        }
        print(f"--- scenario: {scen_name} ({len(scen_targets)} targets) ---")
        rs = run_scenario_sweeps(
            scen_name=scen_name,
            targets_in_scen=scen_targets,
            drivers_per_target=scen_drivers,
            posterior=posterior,
            param_names=param_names,
            sweep_mults=args.sweep_multipliers,
            n_overlay=args.n_overlay,
            run_cfg=run_cfg,
            priors_csv=priors_csv,
            cache_dir=args.cache_dir,
            rng=rng,
        )
        all_results.extend(rs)

    if not all_results:
        print("No sweep results — nothing to write.")
        return 0

    raw_df = pd.DataFrame([r.__dict__ for r in all_results])
    out_dir = args.run / "jacobian"
    raw_df.to_csv(out_dir / "symmetric_driver_audit.csv", index=False)

    summary_rows = []
    for (obs, driver), g in raw_df.groupby(["observable", "driver"]):
        z_sign = int(g["z_residual_sign"].iloc[0])
        ctrl = g[np.isclose(g["sweep_mult"], 1.0)]
        ctrl_median = float(ctrl["target_median"].iloc[0]) if len(ctrl) == 1 else np.nan
        verdict, note = classify_driver(
            g, z_sign,
            asymmetric_threshold=args.asymmetric_threshold,
            noise_margin=args.noise_margin,
        )
        summary_rows.append({
            "observable": obs,
            "driver": driver,
            "z_sign": z_sign,
            "ctrl_median": ctrl_median,
            "verdict": verdict,
            "note": note,
            "n_sweep_values": len(g),
        })
    summary = pd.DataFrame(summary_rows).sort_values(["observable", "driver"])
    summary.to_csv(out_dir / "symmetric_driver_summary.csv", index=False)

    print()
    print("=" * 70)
    print("Summary")
    print("=" * 70)
    counts = summary["verdict"].value_counts().to_dict()
    for k, v in counts.items():
        print(f"  {k}: {v}")
    print()
    print(summary.to_string(index=False, max_colwidth=80))
    # Targets where ALL probed drivers are symmetric → recommend observable-formula audit
    all_sym = summary.groupby("observable")["verdict"].apply(
        lambda s: all(v == "SYMMETRIC" for v in s)
    )
    fully_symmetric = all_sym[all_sym].index.tolist()
    if fully_symmetric:
        print()
        print("Targets with NO asymmetric driver (no observable-leverage params identified):")
        for o in fully_symmetric:
            print(f"  {o}  -> consider observable-formula audit or new mechanism")

    print()
    print(f"  raw:     {out_dir/'symmetric_driver_audit.csv'}")
    print(f"  summary: {out_dir/'symmetric_driver_summary.csv'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
