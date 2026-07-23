"""Local prior-predictive reachability smoke (~8 min for 100 draws).

Bridges the gap between the deterministic submodel-median trace and a
full HPC SBI run. Draws N samples from the composite prior, runs the
local C++ simulator on the requested scenario, and reports per-target
reachability:

    quantiles (q05, q50, q95) of the simulated observable across draws
    fraction of draws landing inside the target's empirical CI95

A target reachable at <5% from raw prior is a structural reachability
problem (per wisdom doc §11: reachability ≠ prior-PC coverage; >5%
means the posterior can pull). Same metric the HPC prior-PC log
reports, without the 30-min HPC queue + fresh-pool tax.

Usage:
    # Default: 100 draws, gvax_nivo_neoadjuvant_zheng2022, all cluster targets:
    python scripts/local_prior_pc_smoke.py

    # Quick CLI smoke (5 draws):
    python scripts/local_prior_pc_smoke.py --n-draws 5

    # Specific targets only:
    python scripts/local_prior_pc_smoke.py --targets m1_m2_ratio_gvax_nivo_d21 m2tam_pct_nonLA_gvax_nivo_d21

    # Baseline scenario:
    python scripts/local_prior_pc_smoke.py --scenario baseline_no_treatment --n-draws 100

Notes:
- Default cache dir: cache/local_prior_pc_smoke/<scenario>_<config_hash>/
- Status filter: rows with status==0 (per `feedback_qsp_loader_split`).
- Empirical_data parsing handles the nested list-of-lists schema gotcha
  (one entry per indexed sub-target).
- 40-60% NaN/reject rate is normal when restriction classifier is stale;
  retrain via `workflows/restrict_prior_train.py` for a production run.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

REPO = Path(__file__).resolve().parent.parent


def load_target_ci(yaml_path: Path) -> tuple[float | None, tuple[float, float] | None]:
    """Extract empirical_data median and ci95 from a calibration target YAML.

    Schema gotcha: median and ci95 are nested lists (one entry per indexed
    sub-target). Returns first entry; pass --targets explicitly if you need
    a specific index.
    """
    d = yaml.safe_load(yaml_path.read_text())
    em = d.get("empirical_data", {}) or {}
    med = em.get("median")
    ci = em.get("ci95")
    if isinstance(med, list) and med:
        med = med[0]
    if isinstance(ci, list) and ci and isinstance(ci[0], list):
        ci = tuple(ci[0])
    elif isinstance(ci, (list, tuple)) and len(ci) == 2:
        ci = tuple(ci)
    else:
        ci = None
    return med, ci


def discover_targets(scenario: str, target_filter: list[str] | None) -> dict[str, Path]:
    """Find calibration target YAMLs for a scenario; optionally filter by stems.

    The ``--scenario`` value is the run-config key (e.g.
    ``gvax_nivo_neoadjuvant_zheng2022``), which differs from the calibration
    target directory name (``gvax_nivo_neoadjuvant``). Resolve the actual
    target dirs from the scenario config's ``calibration_targets`` list so a
    single ``--scenario`` value drives both discovery and simulation. Fall
    back to the literal ``calibration_targets/<scenario>/`` directory for
    older callers that passed the dir name directly.
    """
    sys.path.insert(0, str(REPO))
    from workflows.run_config import DEFAULT_SCENARIOS

    scen_cfg = DEFAULT_SCENARIOS.get(scenario)
    if scen_cfg and scen_cfg.get("calibration_targets"):
        scen_dirs = [REPO / d for d in scen_cfg["calibration_targets"]]
    else:
        scen_dirs = [REPO / "calibration_targets" / scenario]

    existing = [d for d in scen_dirs if d.exists()]
    if not existing:
        searched = ", ".join(str(d.relative_to(REPO)) for d in scen_dirs)
        raise FileNotFoundError(f"no calibration target dir found (looked in: {searched})")

    targets = {}
    for scen_dir in existing:
        for yml in scen_dir.glob("*.yaml"):
            if "excluded" in yml.parts:
                continue
            stem = yml.stem.removesuffix("_PDAC_deriv001").removesuffix("_PDAC_deriv002")
            if target_filter is None or any(f in stem for f in target_filter):
                targets[stem] = yml
    return targets


def run_smoke(scenario: str, n_draws: int, seed: int, cache_dir: Path,
              pool_suffix: str) -> tuple[pd.DataFrame, list[str]]:
    """Draw n_draws from composite prior, run local CppSimulator. Returns (df, param_names)."""
    sys.path.insert(0, str(REPO))
    from workflows.run_config import RunConfig, DEFAULT_SCENARIOS
    from qsp_hpc.simulation.cpp_simulator import CppSimulator
    from maple.core.calibration import load_calibration_targets
    from qsp_inference.priors import load_composite_prior_log

    run_cfg = RunConfig()
    scen_cfg = DEFAULT_SCENARIOS[scenario]
    priors_csv = REPO / run_cfg.priors_csv
    submodel_priors_yaml = REPO / run_cfg.submodel_priors_yaml

    prior, param_names = load_composite_prior_log(
        yaml_path=submodel_priors_yaml, csv_path=priors_csv,
    )

    import torch
    torch.manual_seed(seed)
    log_theta = prior.sample((n_draws,)).numpy().astype(np.float64)
    theta = np.exp(log_theta)

    sim = CppSimulator(
        priors_csv=priors_csv,
        binary_path=run_cfg.cpp_binary_path,
        template_xml=run_cfg.cpp_template_xml,
        subtree=getattr(run_cfg, "cpp_subtree", "QSP"),
        model_version=run_cfg.model_version,
        scenario=scenario,
        submodel_priors_yaml=submodel_priors_yaml,
        scenario_yaml=REPO / f"scenarios/{scenario}.yaml",
        drug_metadata_yaml=run_cfg.cpp_drug_metadata_yaml,
        healthy_state_yaml=run_cfg.cpp_healthy_state_yaml,
        test_stats_df=load_calibration_targets([REPO / p for p in scen_cfg["calibration_targets"]]),
        model_structure_file=REPO / run_cfg.model_structure_file,
        t_end_days=scen_cfg.get("t_end_days", 21),
        min_cadence_hours=24.0,
        seed=seed,
        cache_dir=cache_dir,
        verbose=False,
    )
    _, table = sim.simulate_with_parameters(theta, pool_suffix=pool_suffix)
    df = table.to_pandas()
    return df, theta, list(param_names)


def report_reachability(df: pd.DataFrame, targets: dict[str, Path]) -> None:
    n_total = len(df)
    ok = df[df.status == 0].copy()
    n_ok = len(ok)
    print(f"\n  Status: {n_ok}/{n_total} OK "
          f"({100*n_ok/n_total:.0f}% pass rate; {100*(n_total-n_ok)/n_total:.0f}% rejected — "
          f"high rate may indicate stale restriction classifier)")

    rows = []
    print(f"\n  === Reachability table ===")
    header = f"  {'target':<55s} {'tgt_med':>9s} {'CI_lo':>9s} {'CI_hi':>9s}  {'q05':>9s} {'q50':>9s} {'q95':>9s}  {'in CI95':>9s}"
    print(header)
    print(f"  {'-'*len(header)}")
    for tname, ypath in sorted(targets.items()):
        med, ci = load_target_ci(ypath)
        col = f"ts:{tname}"
        if col not in ok.columns:
            cands = [c for c in ok.columns if c.startswith("ts:") and tname.split("_")[0] in c]
            print(f"  {tname:<55s}  NOT FOUND  (closest: {cands[:1]})")
            continue
        vals = pd.to_numeric(ok[col], errors="coerce").dropna()
        if len(vals) == 0:
            print(f"  {tname:<55s}  all NaN")
            continue
        q05, q50, q95 = np.nanpercentile(vals, [5, 50, 95])
        if med is None or ci is None:
            print(f"  {tname:<55s}  {'-':>9s} {'-':>9s} {'-':>9s}  {q05:>9.3g} {q50:>9.3g} {q95:>9.3g}  {'(no CI)':>9s}")
            rows.append({"target": tname, "q05": q05, "q50": q50, "q95": q95})
            continue
        lo, hi = ci
        in_ci = ((vals >= lo) & (vals <= hi)).sum()
        in_ci_pct = 100 * in_ci / len(vals)
        flag = "✓" if in_ci_pct >= 5 else "✗"
        print(f"  {tname:<55s} {float(med):>9.3g} {float(lo):>9.3g} {float(hi):>9.3g}  "
              f"{q05:>9.3g} {q50:>9.3g} {q95:>9.3g}  {in_ci_pct:>7.1f}% {flag}")
        rows.append({"target": tname, "target_median": float(med),
                     "ci95_lo": float(lo), "ci95_hi": float(hi),
                     "q05": q05, "q50": q50, "q95": q95,
                     "in_ci95_pct": in_ci_pct})

    if rows:
        out_csv = Path(os.environ.get("SMOKE_OUT_CSV",
                                       "/tmp/local_prior_pc_smoke_summary.csv"))
        pd.DataFrame(rows).to_csv(out_csv, index=False)
        print(f"\n  summary CSV → {out_csv}")
    print(f"\n  Flag legend: ✓ = ≥5% reachability (posterior can pull); "
          f"✗ = <5% (structural reachability problem per wisdom §11)")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--scenario", default="gvax_nivo_neoadjuvant_zheng2022",
                    help="Scenario name (default: gvax_nivo_neoadjuvant_zheng2022)")
    ap.add_argument("--n-draws", type=int, default=100,
                    help="Number of prior draws (default: 100; ~8 min wall time)")
    ap.add_argument("--seed", type=int, default=17)
    ap.add_argument("--targets", nargs="*", default=None,
                    help="Filter target YAML stems by substring match. "
                         "Omit to include all targets in the scenario.")
    ap.add_argument("--cache-dir", type=Path, default=None,
                    help="Cache directory (default: cache/local_prior_pc_smoke/)")
    ap.add_argument("--pool-suffix", default="local_pc_smoke",
                    help="Suffix appended to cache pool name (default: local_pc_smoke)")
    args = ap.parse_args()

    if args.cache_dir is None:
        args.cache_dir = REPO / "cache" / "local_prior_pc_smoke"
    args.cache_dir.mkdir(parents=True, exist_ok=True)

    print(f"=== local_prior_pc_smoke ===")
    print(f"  scenario:    {args.scenario}")
    print(f"  draws:       {args.n_draws}")
    print(f"  seed:        {args.seed}")
    print(f"  cache:       {args.cache_dir}")

    targets = discover_targets(args.scenario, args.targets)
    print(f"  targets:     {len(targets)} matched")

    print(f"\n  running sims (cached if pool exists)...")
    df, _theta, param_names = run_smoke(args.scenario, args.n_draws, args.seed,
                                        args.cache_dir, args.pool_suffix)
    print(f"  param dim:   {len(param_names)}")

    report_reachability(df, targets)
    return 0


if __name__ == "__main__":
    sys.exit(main())
