"""Run a qsp_sim trace at submodel posterior medians.

DEPRECATED as the first-look trace entry once a joint NPE has been fit
— single-point traces hide multimodality and disagree with the joint
posterior median. Prefer ``scripts/trace_at_posterior_overlay.py`` for
post-stage-2 debugging (qsp-inference#40 item 4). This script remains
useful for submodel-only debugging (no joint posterior yet).

Wraps the canonical XML-overlay snippet from the iterative debugging
runbook (notes/workflows/iterative_model_debugging.md §3) so you don't
hand-write it every session. The output XML and CSV land in a
dated trace directory under /tmp by default.

Usage:
    # Baseline diagnosis snapshot (default):
    python scripts/trace_at_submodel_medians.py

    # Treatment scenario at 21d:
    python scripts/trace_at_submodel_medians.py --scenario gvax_nivo_neoadjuvant_zheng2022 --t-end-days 21

    # Inspect a specific observable / Hill set:
    python scripts/trace_at_submodel_medians.py --print V_T.Mac_M1 V_T.Mac_M2 V_T.IFNg H_IL12

    # Dump diagnosis state for re-use in single-knob sweeps:
    python scripts/trace_at_submodel_medians.py --dump-state /tmp/diag.qsth

Notes:
- Per `feedback_submodel_priors_median_underflow.md`: when a lognormal's
  median field reads 0.0 (underflow on tiny mu), falls back to exp(mu).
- Per the runbook §3 gotcha: `--min-cadence-hours` must be set explicitly
  to get >0 CSV rows for short scenarios.
"""
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
from datetime import date
from math import exp
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parent.parent
DEFAULT_PARAM_XML = REPO / "resources" / "cpp" / "param_all.xml"
DEFAULT_DRUG_META = REPO / "resources" / "cpp" / "drug_metadata.yaml"
DEFAULT_HEALTHY = REPO / "resources" / "cpp" / "healthy_state.yaml"
DEFAULT_SUBMODEL = REPO / "notes" / "calibration" / "submodel_priors.yaml"
DEFAULT_BINARY = REPO / "cpp" / "sim" / "build" / "qsp_sim"


def build_overlay_xml(submodel_yaml: Path, base_xml: Path, out_xml: Path) -> dict:
    """Overlay submodel posterior medians onto base XML. Returns stats dict."""
    sm = yaml.safe_load(submodel_yaml.read_text())
    xml = base_xml.read_text()
    overlaid = 0
    underflow_fallbacks = []
    missing_in_xml = []
    for entry in sm.get("parameters", []):
        name = entry["name"]
        marg = entry.get("marginal", {}) or {}
        med = marg.get("median", 0.0)
        if med == 0.0 and marg.get("distribution") == "lognormal" and "mu" in marg:
            med = exp(marg["mu"])
            underflow_fallbacks.append(name)
        if med == 0.0:
            # invgamma: scale/(shape+1) approx median
            if marg.get("distribution") == "invgamma" and "shape" in marg and "scale" in marg:
                med = marg["scale"] / (marg["shape"] + 1.0)
            else:
                continue
        pat = rf"<{re.escape(name)}>.*?</{re.escape(name)}>"
        new_xml, n = re.subn(pat, f"<{name}>{med}</{name}>", xml)
        if n:
            xml = new_xml
            overlaid += 1
        else:
            missing_in_xml.append(name)
    out_xml.write_text(xml)
    return {
        "overlaid": overlaid,
        "underflow_fallbacks": underflow_fallbacks,
        "missing_in_xml": missing_in_xml,
    }


def run_qsp_sim(binary: Path, param_xml: Path, scenario_yaml: Path,
                drug_metadata: Path, healthy_state: Path, csv_out: Path,
                t_end_days: float, min_cadence_hours: float,
                initial_state: Path | None = None,
                dump_state: Path | None = None,
                evolve: bool = True) -> subprocess.CompletedProcess:
    args = [str(binary), "--param", str(param_xml),
            "--scenario", str(scenario_yaml),
            "--drug-metadata", str(drug_metadata),
            "--csv-out", str(csv_out),
            "--t-end-days", str(t_end_days),
            "--min-cadence-hours", str(min_cadence_hours)]
    if initial_state is not None:
        args += ["--initial-state", str(initial_state)]
    elif evolve:
        args += ["--evolve-to-diagnosis", str(healthy_state)]
    if dump_state is not None:
        args += ["--dump-state", str(dump_state)]
    return subprocess.run(args, capture_output=True, text=True)


def summarize_csv(csv_path: Path, print_cols: list[str] | None = None,
                  default_observables: list[str] | None = None) -> None:
    import pandas as pd  # local import; pandas is heavy
    df = pd.read_csv(csv_path)
    if len(df) == 0:
        print(f"  (empty CSV — check --min-cadence-hours and scenario stop_time)")
        return
    print(f"  rows: {len(df)}  cols: {len(df.columns)}  t: {df['Time'].iloc[0]:.3g} → {df['Time'].iloc[-1]:.3g}")
    row = df.iloc[0]  # diagnosis state (or initial state for non-evolve)
    cols_to_print = print_cols or default_observables or []
    if cols_to_print:
        print(f"  diagnosis-state values (t={row['Time']:.3g}):")
        for col in cols_to_print:
            matches = [c for c in df.columns if c == col] or [c for c in df.columns if col in c]
            for c in matches[:1]:
                try:
                    print(f"    {c:35s} = {float(row[c]):.4g}")
                except Exception:
                    print(f"    {c:35s} = {row[c]}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--scenario", default="baseline_no_treatment",
                    help="Scenario name under scenarios/ (default: baseline_no_treatment)")
    ap.add_argument("--t-end-days", type=float, default=1.0,
                    help="Simulation end time after evolve (default: 1.0 for baseline; bump to 21 for treatment).")
    ap.add_argument("--min-cadence-hours", type=float, default=12.0,
                    help="Output cadence floor (default: 12). Lower → more rows; runbook §3 gotcha.")
    ap.add_argument("--output-dir", type=Path, default=None,
                    help="Where to write XML + CSV (default: /tmp/trace_<scenario>_<date>).")
    ap.add_argument("--label", default=None, help="Label appended to default output dir.")
    ap.add_argument("--submodel-yaml", type=Path, default=DEFAULT_SUBMODEL)
    ap.add_argument("--base-xml", type=Path, default=DEFAULT_PARAM_XML)
    ap.add_argument("--binary", type=Path, default=DEFAULT_BINARY)
    ap.add_argument("--drug-metadata", type=Path, default=DEFAULT_DRUG_META)
    ap.add_argument("--healthy-state", type=Path, default=DEFAULT_HEALTHY)
    ap.add_argument("--dump-state", type=Path, default=None,
                    help="Cache post-evolve state to this path for sweep re-use.")
    ap.add_argument("--initial-state", type=Path, default=None,
                    help="Skip evolve and load state from this path.")
    ap.add_argument("--print", dest="print_cols", nargs="*", default=None,
                    help="Species/Hill columns to print from diagnosis state.")
    ap.add_argument("--module", choices=["macrophage", "tcell", "fibroblast", "apc", "cytokine"],
                    default=None,
                    help="Print a curated observable set for this module instead of --print.")
    args = ap.parse_args()

    if args.output_dir is None:
        suffix = f"_{args.label}" if args.label else ""
        args.output_dir = Path(f"/tmp/trace_{args.scenario}_{date.today().isoformat()}{suffix}")
    args.output_dir.mkdir(parents=True, exist_ok=True)

    scenario_yaml = REPO / "scenarios" / f"{args.scenario}.yaml"
    if not scenario_yaml.exists():
        print(f"ERROR: scenario YAML not found: {scenario_yaml}", file=sys.stderr)
        return 1

    out_xml = args.output_dir / f"param_submodel_median_{args.scenario}.xml"
    out_csv = args.output_dir / f"trace_{args.scenario}.csv"

    print(f"=== trace_at_submodel_medians ===")
    print(f"  scenario:        {args.scenario}")
    print(f"  t_end_days:      {args.t_end_days}")
    print(f"  output dir:      {args.output_dir}")

    print(f"\n[1/2] Overlaying submodel medians onto base XML...")
    stats = build_overlay_xml(args.submodel_yaml, args.base_xml, out_xml)
    print(f"  overlaid: {stats['overlaid']} params; "
          f"underflow fallbacks (used exp(mu)): {len(stats['underflow_fallbacks'])}")
    if stats["missing_in_xml"]:
        print(f"  WARNING: {len(stats['missing_in_xml'])} submodel params not in base XML: "
              f"{stats['missing_in_xml'][:5]}{'...' if len(stats['missing_in_xml'])>5 else ''}")

    print(f"\n[2/2] Running qsp_sim...")
    proc = run_qsp_sim(
        binary=args.binary, param_xml=out_xml,
        scenario_yaml=scenario_yaml,
        drug_metadata=args.drug_metadata, healthy_state=args.healthy_state,
        csv_out=out_csv, t_end_days=args.t_end_days,
        min_cadence_hours=args.min_cadence_hours,
        initial_state=args.initial_state, dump_state=args.dump_state,
    )
    if proc.returncode != 0:
        print(f"  qsp_sim failed (rc={proc.returncode}):", file=sys.stderr)
        print(proc.stderr[-2000:], file=sys.stderr)
        return proc.returncode
    # Print last line of evolve summary if present
    for line in proc.stdout.splitlines()[-5:]:
        if "diag" in line.lower() or "evolve" in line.lower() or "Wrote" in line:
            print(f"  {line.strip()}")

    print(f"\n  csv:  {out_csv}")
    if args.dump_state:
        print(f"  state dump: {args.dump_state}")

    curated = {
        "macrophage": ["V_T.Mac_M1", "V_T.Mac_M2", "V_T.IL10", "V_T.IL12", "V_T.IL1",
                       "V_T.IFNg", "V_T.TGFb", "H_IL10_M2", "H_IL10_APC", "H_IL10_Treg", "H_IL12", "H_IL6_M2"],
        "tcell": ["V_T.CD8", "V_T.CD8_exh", "V_T.Th", "V_T.Treg", "V_T.IFNg",
                  "H_PD1_C1", "H_TGFb_Teff", "H_pore_T", "H_stiff_Texh"],
        "fibroblast": ["V_T.iCAF", "V_T.myCAF", "V_T.apCAF", "V_T.collagen",
                       "phi_collagen", "stiffness", "d_pore", "H_stiff_fib"],
        "apc": ["V_T.cDC1", "V_T.cDC2", "V_T.mcDC1", "V_T.mcDC2",
                "V_LN.mcDC1", "V_LN.mcDC2", "H_HMGB1", "H_pore_APC"],
        "cytokine": ["V_T.IL10", "V_T.IL12", "V_T.IL1", "V_T.IL6", "V_T.IFNg",
                     "V_T.TGFb", "V_T.CCL2", "V_T.CCL5", "V_T.CXCL12"],
    }
    print()
    summarize_csv(out_csv, print_cols=args.print_cols,
                  default_observables=curated.get(args.module))
    return 0


if __name__ == "__main__":
    sys.exit(main())
