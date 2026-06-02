"""Run qsp_sim across an ensemble of joint-posterior draws — cloud trace,
counterfactual sweeps, and outcome-split localization.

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

This tool supports the three steps of the **culprit-localization recipe**
(see notes/workflows/iterative_model_debugging.md §"Localizing a misspec
culprit"):

  1. Cloud trace the mechanistic pathway — pass the upstream species/Hills
     to ``--observables``, not just the misspec'd endpoint.
  2. Outcome split — ``--split-by <observable>`` partitions the cloud into
     high/low groups by an outcome and ranks every other observable + param
     by how strongly it separates them. Localizes *where* the pathway breaks.
  3. Counterfactual sweep with controls — pass several knobs (candidates +
     a specificity control that *shouldn't* matter) to ``--sweep-param``;
     each is swept independently and tabulated. The ×1 baseline is added
     automatically.

Usage:
    # 1. Cloud trace only (no sweep), 20 draws, baseline scenario:
    python scripts/trace_at_posterior_overlay.py \\
        --observables V_T.CD8 V_T.Treg

    # 2. Outcome-split localization (which quantities separate Th survival?):
    python scripts/trace_at_posterior_overlay.py \\
        --observables V_T.Th V_LN.aTh V_LN.mcDC2 H_TGFb_Th_exh V_T.TGFb \\
        --split-by V_T.Th --n-overlay 80

    # 3. Counterfactual sweep — candidate drivers + specificity control:
    python scripts/trace_at_posterior_overlay.py \\
        --observables V_T.Th \\
        --sweep-param k_TGFb_Th_exh k_Th_pro_tumor k_Th_basal_exh \\
        --sweep-multipliers 0.1 1 10 --n-overlay 60

    # Single-knob absolute-value sweep:
    python scripts/trace_at_posterior_overlay.py \\
        --observables V_T.CD8 --sweep-param k_cDC1_Ag_transfer \\
        --sweep-values 0.1 1 10 100

Notes:
- Submodel posterior medians are NOT overlaid by default — the joint posterior
  already conditions on those targets through the SBI fit. Pass
  ``--with-submodel-medians`` to overlay them too (matches the legacy
  trace_at_submodel_medians.py behavior for non-inferred submodel params).
- ``--sweep-multipliers`` scales the median posterior value of each
  ``--sweep-param`` and is required when sweeping more than one knob.
  ``--sweep-values`` (absolute) is only valid with a single ``--sweep-param``.
- A single-knob sweep is a *conservative* probe: it moves one knob and holds
  the rest at the posterior cloud. A flat sweep does NOT prove the knob is
  irrelevant in a joint re-fit (the joint can move correlated knobs together)
  — see feedback_fold_change_needs_asymmetric_driver. Use ``--split-by`` and
  multi-knob sweeps to triangulate before concluding.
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


def parse_observables(
    csv_path: Path, observables: list[str], readout_t: float | None = None
) -> dict[str, float]:
    if not csv_path.is_file():
        return {o: np.nan for o in observables}
    df = pd.read_csv(csv_path)
    if len(df) == 0:
        return {o: np.nan for o in observables}
    # IMPORTANT: qsp_sim runs to the scenario YAML's stop_time, which is often
    # LATER than the requested --t-end-days (e.g. gvax_nivo stop_time=30 for
    # solver stability, while the day-21 targets read out at t=21). Taking the
    # last trajectory row (iloc[-1]) therefore silently reports the stop_time
    # value, not the intended readout. When readout_t is given, interpolate each
    # observable to that time on the 'Time' column instead. (readout_t=None
    # preserves the old last-row behavior for callers that want the final state.)
    use_interp = readout_t is not None and "Time" in df.columns and len(df) >= 2
    row = df.iloc[-1]
    out: dict[str, float] = {}
    for o in observables:
        if o in df.columns:
            try:
                if use_interp:
                    out[o] = float(np.interp(readout_t, df["Time"], df[o]))
                else:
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
    """ProcessPoolExecutor worker. args_tuple = (sweep_param, sweep_value,
    draw_idx, overrides, base_xml_text, spec, work_dir, observables, tag)."""
    (sweep_param, sweep_value, draw_idx, overrides, base_xml_text,
     spec, work_dir, observables, tag) = args_tuple
    xml_text, missing = overlay_xml(base_xml_text, overrides)
    param_xml = work_dir / f"param_{tag}.xml"
    csv_out = work_dir / f"trace_{tag}.csv"
    param_xml.write_text(xml_text)
    rc = run_qsp_sim(spec, param_xml, csv_out)
    # Read out at the requested t_end_days (interpolated), NOT the trajectory's
    # last row — the scenario YAML's stop_time may run past t_end_days.
    obs_values = parse_observables(csv_out, observables, readout_t=spec.t_end_days)
    # Clean up large per-draw CSVs after parsing; keep the XML for forensic
    # reproducibility of any individual draw.
    if csv_out.is_file():
        csv_out.unlink()
    return {
        "sweep_param": sweep_param if sweep_param is not None else "",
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
    sweep_params: list[str] | None = None,
    sweep_values: list[float] | None = None,
    sweep_multipliers: list[float] | None = None,
    with_submodel_medians: bool = False,
    submodel_yaml: Path = DEFAULT_SUBMODEL,
    seed: int | None = None,
    max_workers: int = 4,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Run qsp_sim across n_overlay draws of the joint posterior, optionally
    sweeping one or more parameters (each swept independently, the rest held
    at their posterior draw values). Returns ``(trace_df, draws)`` where
    trace_df is long-format with one row per (sweep_param, sweep_value,
    draw_idx) and an observable per column, and draws is the sampled θ
    (indexed 0..n-1, matching draw_idx)."""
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

    # Resolve the (sweep_param, sweep_value) pairs. Each sweep_param is swept
    # independently — the others stay at their posterior draw values.
    sweep_params = sweep_params or []
    sweep_slices: list[tuple[str | None, float | None]] = []
    if sweep_params:
        for sp in sweep_params:
            if sweep_multipliers is not None:
                if sp not in posterior.columns:
                    raise ValueError(
                        f"--sweep-multipliers requires {sp} in posterior_samples; "
                        "use --sweep-values (single param only) for params "
                        "outside the inferred set"
                    )
                median_val = float(posterior[sp].median())
                sweep_slices += [(sp, m * median_val) for m in sweep_multipliers]
            else:
                sweep_slices += [(sp, v) for v in (sweep_values or [])]
    else:
        sweep_slices = [(None, None)]  # one pass, no sweep

    output_dir.mkdir(parents=True, exist_ok=True)
    work_dir = output_dir / "work"
    work_dir.mkdir(exist_ok=True)

    jobs = []
    for sp, sv in sweep_slices:
        for draw_idx, row in draws.iterrows():
            overrides = {**submodel_overrides}
            for p in param_names:
                v = row[p]
                if pd.notna(v):
                    overrides[p] = float(v)
            if sp is not None:
                overrides[sp] = float(sv)
            tag = f"{sp}_sv{sv}_d{draw_idx}" if sp is not None else f"d{draw_idx}"
            jobs.append((sp, sv, draw_idx, overrides, base_xml_text, spec,
                         work_dir, observables, tag))

    n_slices = len(sweep_slices)
    print(f"  Submitting {len(jobs)} sims ({n_slices} sweep slice(s) × {len(draws)} draws)...")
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

    df = (pd.DataFrame(rows)
          .sort_values(["sweep_param", "sweep_value", "draw_idx"])
          .reset_index(drop=True))
    return df, draws


def summarize(df: pd.DataFrame, observables: list[str]) -> pd.DataFrame:
    """Per (sweep_param, sweep_value) p05/median/p95 for each observable."""
    summaries = []
    for (sp, sv), g in df.groupby(["sweep_param", "sweep_value"], dropna=False):
        valid = g[g["rc"] == 0]
        row = {"sweep_param": sp, "sweep_value": sv,
               "n_total": len(g), "n_valid": len(valid)}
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
# Outcome-split localization
# ---------------------------------------------------------------------------

def _log_separation(hi_vals, lo_vals) -> tuple[float, float, float] | None:
    """Geometric medians of the two groups + a log-space separation z-score
    (difference of log-means over the pooled log-SD). Returns None if either
    group has <2 finite positive values."""
    h = np.log(np.clip(np.asarray(hi_vals, dtype=float), 1e-300, None))
    l = np.log(np.clip(np.asarray(lo_vals, dtype=float), 1e-300, None))
    h = h[np.isfinite(h)]
    l = l[np.isfinite(l)]
    if len(h) < 2 or len(l) < 2:
        return None
    sd = 0.5 * (h.std() + l.std())
    z = (h.mean() - l.mean()) / sd if sd > 0 else 0.0
    return float(np.exp(np.median(h))), float(np.exp(np.median(l))), float(z)


def split_comparison(
    trace_df: pd.DataFrame,
    draws: pd.DataFrame,
    split_by: str,
    observables: list[str],
    param_names: list[str],
    threshold: float | None = None,
    quantile: float = 0.34,
) -> tuple[pd.DataFrame, int, int, str]:
    """Partition the cloud into high/low groups by the ``split_by`` observable
    and rank every other observable + parameter by how strongly it separates
    the groups (log-space z-score). Localizes *where* a pathway breaks: the
    top observables are the proximate mechanism; a flat param ranking means a
    distributed (multi-knob) effect, not a single bad parameter.

    Returns ``(comparison_df, n_high, n_low, cut_description)``."""
    valid = trace_df[trace_df["rc"] == 0].copy()
    valid = valid[np.isfinite(valid[split_by].astype(float))]
    if len(valid) < 6:
        raise ValueError(
            f"too few valid draws ({len(valid)}) to split by {split_by}"
        )
    sv = valid[split_by].to_numpy(dtype=float)
    if threshold is not None:
        hi = valid[sv >= threshold]
        lo = valid[sv < threshold]
        cut = f"threshold {threshold:g} (high ≥, low <)"
    else:
        lo_thr = float(np.quantile(sv, quantile))
        hi_thr = float(np.quantile(sv, 1.0 - quantile))
        hi = valid[sv >= hi_thr]
        lo = valid[sv <= lo_thr]
        cut = f"quantile {quantile:g} (low ≤{lo_thr:.3g}, high ≥{hi_thr:.3g})"

    hi_idx = hi["draw_idx"].to_numpy()
    lo_idx = lo["draw_idx"].to_numpy()
    rows = []
    for o in observables:
        if o == split_by:
            continue
        r = _log_separation(hi[o], lo[o])
        if r is not None:
            rows.append({"kind": "observable", "name": o,
                         "hi_median": r[0], "lo_median": r[1], "sep_z": r[2]})
    for p in param_names:
        r = _log_separation(draws.loc[hi_idx, p], draws.loc[lo_idx, p])
        if r is not None:
            rows.append({"kind": "param", "name": p,
                         "hi_median": r[0], "lo_median": r[1], "sep_z": r[2]})
    out = pd.DataFrame(rows)
    if len(out):
        out = (out.reindex(out["sep_z"].abs().sort_values(ascending=False).index)
                  .reset_index(drop=True))
    return out, len(hi), len(lo), cut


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
    ap.add_argument("--sweep-param", nargs="*", default=None,
                    help="One or more parameters to sweep; each is swept "
                         "independently (others held at posterior draws). "
                         "Pass candidate drivers + a specificity control.")
    ap.add_argument("--sweep-values", nargs="*", type=float, default=None,
                    help="Absolute sweep values (single --sweep-param only)")
    ap.add_argument("--sweep-multipliers", nargs="*", type=float, default=None,
                    help="Multipliers applied to each --sweep-param's median "
                         "posterior value; ×1 baseline is added automatically")
    ap.add_argument("--split-by", default=None,
                    help="Outcome-split mode: partition the cloud by this "
                         "observable (must be in --observables) into high/low "
                         "groups and rank what separates them. No sweep.")
    ap.add_argument("--split-threshold", type=float, default=None,
                    help="Split at this absolute value (high ≥, low <); "
                         "default is a quantile split (see --split-quantile)")
    ap.add_argument("--split-quantile", type=float, default=0.34,
                    help="Quantile for the high/low split when no "
                         "--split-threshold is given (default 0.34 = terciles)")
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

    sweep_params = args.sweep_param or []

    # --- argument validation ---
    if args.split_by is not None:
        if sweep_params:
            print("ERROR: --split-by and --sweep-param are separate recipe "
                  "steps — run --split-by first (no sweep) to pick candidate "
                  "knobs, then --sweep-param them.", file=sys.stderr)
            return 1
        if args.split_by not in args.observables:
            print(f"ERROR: --split-by {args.split_by} must be one of "
                  f"--observables {args.observables}", file=sys.stderr)
            return 1
    if sweep_params:
        if args.sweep_values is None and args.sweep_multipliers is None:
            print("ERROR: --sweep-param given but no --sweep-values or "
                  "--sweep-multipliers", file=sys.stderr)
            return 1
        if args.sweep_values is not None and len(sweep_params) > 1:
            print("ERROR: --sweep-values (absolute) only supports a single "
                  "--sweep-param; use --sweep-multipliers for multiple knobs.",
                  file=sys.stderr)
            return 1
    # Always include the ×1 baseline so every multi-knob table is self-contained.
    if args.sweep_multipliers is not None and 1.0 not in args.sweep_multipliers:
        args.sweep_multipliers = sorted(args.sweep_multipliers + [1.0])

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
    if args.split_by:
        print(f"  split-by:   {args.split_by}")
    if sweep_params:
        sweep_repr = (args.sweep_values if args.sweep_values is not None
                      else f"×{args.sweep_multipliers}")
        print(f"  sweep:      {sweep_params} = {sweep_repr}")
    print(f"  output:     {args.output_dir}")

    spec = SimSpec(
        binary=args.binary,
        scenario_yaml=scenario_yaml,
        drug_metadata=args.drug_metadata,
        healthy_state=args.healthy_state,
        t_end_days=args.t_end_days,
        min_cadence_hours=args.min_cadence_hours,
    )
    df, draws = posterior_overlay_sweep(
        run_dir=args.run,
        base_xml=args.base_xml,
        spec=spec,
        observables=args.observables,
        n_overlay=args.n_overlay,
        output_dir=args.output_dir,
        sweep_params=sweep_params,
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

    # --- outcome-split localization ---
    if args.split_by is not None:
        param_names = [c for c in draws.columns if not c.startswith("_")]
        comp, n_hi, n_lo, cut = split_comparison(
            df, draws, args.split_by, args.observables, param_names,
            threshold=args.split_threshold, quantile=args.split_quantile,
        )
        comp.to_csv(args.output_dir / "split_comparison.csv", index=False)
        print(f"\n  split by {args.split_by}: {cut}")
        print(f"  high group n={n_hi}, low group n={n_lo}")
        print(f"  comparison: {args.output_dir/'split_comparison.csv'}")
        for kind in ("observable", "param"):
            sub = comp[comp["kind"] == kind].head(10)
            if not len(sub):
                continue
            print(f"\n  top {kind}s separating high vs low {args.split_by} (|sep_z|):")
            for _, r in sub.iterrows():
                print(f"    {r['name']:30s}  high={r['hi_median']:.4g}  "
                      f"low={r['lo_median']:.4g}  sep_z={r['sep_z']:+.2f}")
        return 0

    # --- sweep / cloud preview ---
    print(f"\n  Per-sweep distribution (p05 / median / p95):")
    for _, row in summary.iterrows():
        sp, sv = row["sweep_param"], row["sweep_value"]
        if sp:
            sv_str = f"{sp}={sv:.3g}"
        else:
            sv_str = "no-sweep"
        print(f"    {sv_str}  (n_valid={row['n_valid']}/{row['n_total']})")
        for o in args.observables:
            p05, med, p95 = row[f"{o}_p05"], row[f"{o}_median"], row[f"{o}_p95"]
            print(f"      {o:30s}  {p05:.3g} / {med:.3g} / {p95:.3g}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
