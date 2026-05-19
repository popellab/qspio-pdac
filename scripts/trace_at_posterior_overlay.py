"""Run qsp_sim across an ensemble of joint-posterior draws, optionally with a
single-parameter sweep overlaid on top.

Canonical entry for trace-based diagnostics in stage-2 (joint NPE) regimes,
per qsp-inference#40 item (4). Replaces the single-point pattern in
``scripts/trace_at_submodel_medians.py`` (still useful for submodel-only
debugging, but misleading once a joint NPE has shifted things).

Why a cloud instead of a point: in joint NPE with target conflict, the
posterior is multimodal-like — a substantial subpopulation of θ produces
near-target observable values while the median sits in the dead zone. A
single trace at the median tells you nothing about that subpopulation. The
overlay reports per-sweep observable *distributions* (p05/median/p95) so
the multimodality is visible.

Usage:
    # Posterior cloud only (no sweep), 20 draws, baseline scenario:
    python scripts/trace_at_posterior_overlay.py \\
        --observables V_T.CD8 V_T.Treg

    # 1-knob sweep at the posterior cloud (driver investigation):
    python scripts/trace_at_posterior_overlay.py \\
        --scenario gvax_neoadjuvant_zheng2022 --t-end-days 21 \\
        --sweep-param k_cDC1_Ag_transfer --sweep-values 0.1 1 10 100 \\
        --observables V_T.CD8 V_T.mcDC1 \\
        --n-overlay 30

    # Use a different promoted run:
    python scripts/trace_at_posterior_overlay.py \\
        --run figures/sbi_diag_drop_tumor_min ...

Notes:
- Submodel posterior medians are NOT overlaid by default — the joint posterior
  already conditions on those targets through the SBI fit. Pass
  ``--with-submodel-medians`` to overlay them too (matches the legacy
  trace_at_submodel_medians.py behavior for non-inferred submodel params).
- Sweep values are absolute (not multipliers). For a multiplier sweep use
  ``--sweep-multipliers 0.1 1 10 100`` which scales the median posterior value
  of ``--sweep-param``.
- For wide sweeps, qsp_sim may CVODE-crash on extreme tails; failed sims are
  logged and excluded from the distribution.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from datetime import datetime
from math import exp
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

REPO = Path(__file__).resolve().parent.parent
DEFAULT_RUN = REPO / "figures" / "sbi_stage2_current"
DEFAULT_PARAM_XML = REPO / "resources" / "cpp" / "param_all.xml"
DEFAULT_DRUG_META = REPO / "resources" / "cpp" / "drug_metadata.yaml"
DEFAULT_HEALTHY = REPO / "resources" / "cpp" / "healthy_state.yaml"
DEFAULT_SUBMODEL = REPO / "notes" / "calibration" / "submodel_priors.yaml"
DEFAULT_BINARY = REPO / "cpp" / "sim" / "build" / "qsp_sim"


# ---------------------------------------------------------------------------
# XML overlay
# ---------------------------------------------------------------------------

def _submodel_median_overrides(submodel_yaml: Path) -> dict[str, float]:
    """Per ``feedback_submodel_priors_median_underflow``: marginal.median can
    underflow to 0 for tiny lognormals — fall back to exp(mu)."""
    sm = yaml.safe_load(submodel_yaml.read_text())
    out: dict[str, float] = {}
    for entry in sm.get("parameters", []):
        name = entry["name"]
        marg = entry.get("marginal", {}) or {}
        med = marg.get("median", 0.0)
        if med == 0.0 and marg.get("distribution") == "lognormal" and "mu" in marg:
            med = exp(marg["mu"])
        if med == 0.0:
            if marg.get("distribution") == "invgamma" and "shape" in marg and "scale" in marg:
                med = marg["scale"] / (marg["shape"] + 1.0)
            else:
                continue
        out[name] = float(med)
    return out


def overlay_xml(base_xml_text: str, overrides: dict[str, float]) -> tuple[str, list[str]]:
    """Apply name->value overrides to a param XML string. Returns (new_xml,
    missing) where missing is the list of names not found in the XML."""
    missing: list[str] = []
    xml = base_xml_text
    for name, value in overrides.items():
        pat = rf"<{re.escape(name)}>.*?</{re.escape(name)}>"
        new_xml, n = re.subn(pat, f"<{name}>{value}</{name}>", xml)
        if n == 0:
            missing.append(name)
        else:
            xml = new_xml
    return xml, missing


# ---------------------------------------------------------------------------
# Sim invocation
# ---------------------------------------------------------------------------

@dataclass
class SimSpec:
    binary: Path
    scenario_yaml: Path
    drug_metadata: Path
    healthy_state: Path
    t_end_days: float
    min_cadence_hours: float


def run_qsp_sim(spec: SimSpec, param_xml: Path, csv_out: Path) -> int:
    args = [
        str(spec.binary),
        "--param", str(param_xml),
        "--scenario", str(spec.scenario_yaml),
        "--drug-metadata", str(spec.drug_metadata),
        "--evolve-to-diagnosis", str(spec.healthy_state),
        "--csv-out", str(csv_out),
        "--t-end-days", str(spec.t_end_days),
        "--min-cadence-hours", str(spec.min_cadence_hours),
    ]
    proc = subprocess.run(args, capture_output=True, text=True)
    if proc.returncode != 0:
        # Write stderr next to csv_out so the user can investigate.
        (csv_out.with_suffix(".stderr")).write_text(proc.stderr[-4000:])
    return proc.returncode


def parse_observables(csv_path: Path, observables: list[str]) -> dict[str, float]:
    if not csv_path.is_file():
        return {o: np.nan for o in observables}
    df = pd.read_csv(csv_path)
    if len(df) == 0:
        return {o: np.nan for o in observables}
    row = df.iloc[-1]
    out: dict[str, float] = {}
    for o in observables:
        if o in df.columns:
            try:
                out[o] = float(row[o])
            except Exception:
                out[o] = np.nan
        else:
            out[o] = np.nan
    return out


# ---------------------------------------------------------------------------
# Driver: posterior overlay sweep
# ---------------------------------------------------------------------------

def _run_one(args_tuple):
    """ProcessPoolExecutor worker. args_tuple = (sweep_value, draw_idx,
    overrides, base_xml_text, spec, work_dir, observables, tag)."""
    sweep_value, draw_idx, overrides, base_xml_text, spec, work_dir, observables, tag = args_tuple
    xml_text, missing = overlay_xml(base_xml_text, overrides)
    param_xml = work_dir / f"param_{tag}.xml"
    csv_out = work_dir / f"trace_{tag}.csv"
    param_xml.write_text(xml_text)
    rc = run_qsp_sim(spec, param_xml, csv_out)
    obs_values = parse_observables(csv_out, observables)
    # Clean up large per-draw CSVs after parsing; keep the XML for forensic
    # reproducibility of any individual draw.
    if csv_out.is_file():
        csv_out.unlink()
    return {
        "sweep_value": sweep_value,
        "draw_idx": draw_idx,
        "rc": rc,
        "missing_in_xml": missing,
        **obs_values,
    }


def posterior_overlay_sweep(
    run_dir: Path,
    base_xml: Path,
    spec: SimSpec,
    observables: list[str],
    n_overlay: int,
    output_dir: Path,
    sweep_param: str | None = None,
    sweep_values: list[float] | None = None,
    sweep_multipliers: list[float] | None = None,
    with_submodel_medians: bool = False,
    submodel_yaml: Path = DEFAULT_SUBMODEL,
    seed: int | None = None,
    max_workers: int = 4,
) -> pd.DataFrame:
    """Run qsp_sim across n_overlay draws of the joint posterior, optionally
    sweeping a single parameter. Returns long-format DataFrame with one row
    per (sweep_value, draw_idx) and an observable per column."""
    posterior_csv = run_dir / "posterior_samples.csv"
    if not posterior_csv.is_file():
        raise FileNotFoundError(f"posterior_samples.csv not found in {run_dir}")
    posterior = pd.read_csv(posterior_csv)
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(posterior), size=min(n_overlay, len(posterior)), replace=False)
    draws = posterior.iloc[idx].reset_index(drop=True)
    param_names = [c for c in posterior.columns if not c.startswith("_")]

    base_xml_text = base_xml.read_text()
    submodel_overrides = (
        _submodel_median_overrides(submodel_yaml) if with_submodel_medians else {}
    )

    # Resolve sweep values
    if sweep_param is not None:
        if sweep_values is None and sweep_multipliers is None:
            raise ValueError("--sweep-param given but no --sweep-values or --sweep-multipliers")
        if sweep_multipliers is not None:
            if sweep_param not in posterior.columns:
                raise ValueError(
                    f"--sweep-multipliers requires {sweep_param} in posterior_samples; "
                    "use --sweep-values for params outside the inferred set"
                )
            median_val = float(posterior[sweep_param].median())
            sweep_values_final = [m * median_val for m in sweep_multipliers]
        else:
            sweep_values_final = list(sweep_values)
    else:
        sweep_values_final = [None]  # one pass, no sweep

    output_dir.mkdir(parents=True, exist_ok=True)
    work_dir = output_dir / "work"
    work_dir.mkdir(exist_ok=True)

    jobs = []
    for sv in sweep_values_final:
        for draw_idx, row in draws.iterrows():
            overrides = {**submodel_overrides}
            for p in param_names:
                v = row[p]
                if pd.notna(v):
                    overrides[p] = float(v)
            if sweep_param is not None:
                overrides[sweep_param] = float(sv)
            tag = f"sv{sv}_d{draw_idx}" if sv is not None else f"d{draw_idx}"
            jobs.append((sv, draw_idx, overrides, base_xml_text, spec, work_dir, observables, tag))

    print(f"  Submitting {len(jobs)} sims ({len(sweep_values_final)} sweep value(s) × {len(draws)} draws)...")
    rows = []
    if max_workers > 1:
        with ProcessPoolExecutor(max_workers=max_workers) as ex:
            futs = [ex.submit(_run_one, j) for j in jobs]
            for k, fut in enumerate(as_completed(futs), 1):
                rows.append(fut.result())
                if k % max(1, len(jobs) // 20) == 0:
                    print(f"    {k}/{len(jobs)} done")
    else:
        for k, j in enumerate(jobs, 1):
            rows.append(_run_one(j))
            if k % max(1, len(jobs) // 20) == 0:
                print(f"    {k}/{len(jobs)} done")

    df = pd.DataFrame(rows).sort_values(["sweep_value", "draw_idx"]).reset_index(drop=True)
    return df


def summarize(df: pd.DataFrame, observables: list[str]) -> pd.DataFrame:
    """Per-sweep p05/median/p95 for each observable, plus n_valid."""
    summaries = []
    for sv, g in df.groupby("sweep_value", dropna=False):
        valid = g[g["rc"] == 0]
        row = {"sweep_value": sv, "n_total": len(g), "n_valid": len(valid)}
        for o in observables:
            vals = valid[o].dropna().values if o in valid.columns else np.array([])
            if len(vals) > 0:
                row[f"{o}_p05"] = float(np.percentile(vals, 5))
                row[f"{o}_median"] = float(np.median(vals))
                row[f"{o}_p95"] = float(np.percentile(vals, 95))
            else:
                row[f"{o}_p05"] = row[f"{o}_median"] = row[f"{o}_p95"] = np.nan
        summaries.append(row)
    return pd.DataFrame(summaries)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--run", type=Path, default=DEFAULT_RUN,
                    help=f"SBI run directory (default: {DEFAULT_RUN.relative_to(REPO)})")
    ap.add_argument("--scenario", default="baseline_no_treatment")
    ap.add_argument("--t-end-days", type=float, default=1.0)
    ap.add_argument("--min-cadence-hours", type=float, default=12.0)
    ap.add_argument("--observables", nargs="+", required=True,
                    help="Species/Hill columns to extract at t_end (e.g. V_T.CD8 H_TGFb_Teff)")
    ap.add_argument("--n-overlay", type=int, default=20,
                    help="Number of posterior draws to sample (default 20)")
    ap.add_argument("--sweep-param", default=None,
                    help="Parameter to sweep (must be in posterior or XML)")
    ap.add_argument("--sweep-values", nargs="*", type=float, default=None,
                    help="Absolute sweep values for --sweep-param")
    ap.add_argument("--sweep-multipliers", nargs="*", type=float, default=None,
                    help="Multipliers applied to median posterior value of --sweep-param")
    ap.add_argument("--with-submodel-medians", action="store_true",
                    help="Also overlay submodel_priors.yaml medians for non-inferred params")
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--max-workers", type=int, default=4)
    ap.add_argument("--output-dir", type=Path, default=None)
    ap.add_argument("--label", default=None)
    ap.add_argument("--base-xml", type=Path, default=DEFAULT_PARAM_XML)
    ap.add_argument("--binary", type=Path, default=DEFAULT_BINARY)
    ap.add_argument("--drug-metadata", type=Path, default=DEFAULT_DRUG_META)
    ap.add_argument("--healthy-state", type=Path, default=DEFAULT_HEALTHY)
    ap.add_argument("--submodel-yaml", type=Path, default=DEFAULT_SUBMODEL)
    args = ap.parse_args()

    if args.output_dir is None:
        suffix = f"_{args.label}" if args.label else ""
        ts = datetime.now().strftime("%Y%m%d_%H%M%S")
        args.output_dir = Path(f"/tmp/posterior_overlay_{args.scenario}_{ts}{suffix}")

    scenario_yaml = REPO / "scenarios" / f"{args.scenario}.yaml"
    if not scenario_yaml.exists():
        print(f"ERROR: scenario YAML not found: {scenario_yaml}", file=sys.stderr)
        return 1
    if not args.binary.exists():
        print(f"ERROR: qsp_sim binary not found at {args.binary}", file=sys.stderr)
        return 1
    if not args.run.exists():
        print(f"ERROR: SBI run dir not found: {args.run}", file=sys.stderr)
        return 1

    print(f"=== trace_at_posterior_overlay ===")
    print(f"  run:        {args.run.relative_to(REPO) if args.run.is_relative_to(REPO) else args.run}")
    print(f"  scenario:   {args.scenario}  (t_end={args.t_end_days}d)")
    print(f"  observables: {args.observables}")
    print(f"  n_overlay:  {args.n_overlay}")
    if args.sweep_param:
        sweep_repr = args.sweep_values if args.sweep_values is not None else f"×{args.sweep_multipliers}"
        print(f"  sweep:      {args.sweep_param} = {sweep_repr}")
    print(f"  output:     {args.output_dir}")

    spec = SimSpec(
        binary=args.binary,
        scenario_yaml=scenario_yaml,
        drug_metadata=args.drug_metadata,
        healthy_state=args.healthy_state,
        t_end_days=args.t_end_days,
        min_cadence_hours=args.min_cadence_hours,
    )
    df = posterior_overlay_sweep(
        run_dir=args.run,
        base_xml=args.base_xml,
        spec=spec,
        observables=args.observables,
        n_overlay=args.n_overlay,
        output_dir=args.output_dir,
        sweep_param=args.sweep_param,
        sweep_values=args.sweep_values,
        sweep_multipliers=args.sweep_multipliers,
        with_submodel_medians=args.with_submodel_medians,
        submodel_yaml=args.submodel_yaml,
        seed=args.seed,
        max_workers=args.max_workers,
    )
    df.to_csv(args.output_dir / "raw_observables.csv", index=False)
    summary = summarize(df, args.observables)
    summary.to_csv(args.output_dir / "sweep_summary.csv", index=False)

    n_failed = int((df["rc"] != 0).sum())
    print(f"\n  sims: {len(df)} total, {n_failed} failed (rc!=0)")
    print(f"  raw:     {args.output_dir/'raw_observables.csv'}")
    print(f"  summary: {args.output_dir/'sweep_summary.csv'}")

    # Human-readable preview
    print(f"\n  Per-sweep distribution (p05 / median / p95):")
    for _, row in summary.iterrows():
        sv = row["sweep_value"]
        sv_str = f"sweep={sv:.3g}" if pd.notna(sv) else "no-sweep"
        print(f"    {sv_str}  (n_valid={row['n_valid']}/{row['n_total']})")
        for o in args.observables:
            p05, med, p95 = row[f"{o}_p05"], row[f"{o}_median"], row[f"{o}_p95"]
            print(f"      {o:30s}  {p05:.3g} / {med:.3g} / {p95:.3g}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
