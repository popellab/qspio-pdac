#!/usr/bin/env python3
"""Cascade gain probe — find the rate-limiting step in a signaling cascade.

Walks an ordered list of cascade nodes and, for each, computes the treatment
fold-change (readout time vs a pre-dose baseline time) from a single qsp_sim
trace. Vaccine/treatment-exclusive nodes that are ~0 without the perturbation
(e.g. injection-site antigen, mature APC) are flagged "induced" and scored by
how saturated they are; downstream shared nodes get a real fold-change.

The **rate-limiter** is the hand-off where a strongly-driven upstream node
produces a weak downstream response — i.e. the first stage that fails to
transmit the upstream gain. The tool names the governing parameters for that
step so you know which knobs to look at.

Usage
-----
    # run a fresh trace at composite-prior medians and analyze:
    python scripts/cascade_gain.py --cascade gvax_cd8

    # reuse an existing trace CSV (skip the sim):
    python scripts/cascade_gain.py --cascade gvax_cd8 \
        --trace-csv /tmp/trace_gvax_antigen/trace_gvax_nivo_neoadjuvant_zheng2022.csv

Add a cascade by appending to CASCADES below — name, scenario, baseline/readout
times, and an ordered list of stages (species expr + governing params).
"""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parent.parent

# --- Cascade definitions ---------------------------------------------------
# Each stage:
#   name   : human label
#   species: list of trace columns to SUM for this node's amount
#   params : governing rate constants for the hand-off INTO this node (named in
#            the rate-limiter callout)
#   sat    : optional (volume_L, ec50_nM) → report concentration / EC50 for an
#            induced antigen node so we can see if it's saturated
#   invert : True for "down is good" nodes (tumor burden) — fold reported as-is
#            but flagged so a <1 fold reads as the desired direction
CASCADES = {
    "gvax_cd8": {
        "label": "GVAX → CD8 priming",
        "scenario": "gvax_nivo_neoadjuvant_zheng2022",
        "baseline_t": 5.9,   # just before first dose (Cy day 6)
        "readout_t": 21.0,
        "t_end_days": 21,
        "stages": [
            {"name": "GVAX antigen (V_ID.P1_GVAX)", "species": ["V_ID.P1_GVAX"],
             "params": ["y_Ag_per_cell", "k_GVAX_clearance", "k_P1_deg_ID"],
             "sat": (1e-4, 0.1)},
            {"name": "injection-site mature APC (V_ID.mAPC)", "species": ["V_ID.mAPC"],
             "params": ["k_APC_mature_ID", "k_APC_recruit_ID", "K_APC_ID", "EC50_P1_mature"]},
            {"name": "LN CD8-priming DC (V_LN.mcDC1)", "species": ["V_LN.mcDC1"],
             "params": ["f_mAPC_mcDC1_fate", "k_APC_mig_ID_LN", "k_cDC1_Ag_transfer", "k_mAPC_death"]},
            {"name": "tumor CD8 effectors (V_T.CD8)", "species": ["V_T.CD8"],
             "params": ["k_T_activation_per_APC", "k_CD8_T_pro", "rho_CD8_max"]},
            {"name": "tumor burden (V_T.C1)", "species": ["V_T.C1"],
             "params": ["p_T_kill_per_contact", "v_T_search_volume", "k_C1_growth"],
             "invert": True},
        ],
    },
}

# Strong-drive threshold: a modulated node with fold below this, fed by a
# strong/saturated upstream node, is the rate-limiter.
WEAK_FOLD = 2.0
# An induced antigen node is "saturated" if conc/EC50 exceeds this.
SAT_RATIO = 3.0


def run_trace(scenario: str, t_end_days: int, label: str) -> Path:
    out_dir = Path(f"/tmp/cascade_gain_{scenario}")
    cmd = [
        sys.executable, str(REPO / "scripts" / "trace_at_submodel_medians.py"),
        "--scenario", scenario, "--t-end-days", str(t_end_days),
        "--min-cadence-hours", "6", "--output-dir", str(out_dir), "--label", label,
    ]
    print(f"  running trace: {' '.join(cmd[-6:])}")
    subprocess.run(cmd, check=True, capture_output=True, text=True)
    csvs = list(out_dir.glob("*.csv"))
    if not csvs:
        raise FileNotFoundError(f"no trace CSV under {out_dir}")
    return csvs[0]


def node_value(df: pd.DataFrame, tcol: str, species: list[str], t: float) -> float:
    i = (df[tcol] - t).abs().idxmin()
    total = 0.0
    for s in species:
        if s not in df.columns:
            raise KeyError(f"species column '{s}' not in trace ({len(df.columns)} cols)")
        total += float(df.loc[i, s])
    return total


def analyze(cascade: dict, csv_path: Path) -> None:
    df = pd.read_csv(csv_path)
    tcol = next(c for c in df.columns if c.lower() in ("time", "t", "time_day", "time_days"))
    b_t, r_t = cascade["baseline_t"], cascade["readout_t"]

    rows = []
    for st in cascade["stages"]:
        base = node_value(df, tcol, st["species"], b_t)
        treat = node_value(df, tcol, st["species"], r_t)
        induced = base < max(1e-30, 1e-6 * max(treat, 1e-30))  # ~zero at baseline
        fold = np.inf if induced else (treat / base if base > 0 else np.inf)
        sat = None
        if st.get("sat"):
            vol, ec50 = st["sat"]
            sat = (treat / vol) / ec50  # concentration / EC50 at readout
        rows.append({"st": st, "base": base, "treat": treat,
                     "induced": induced, "fold": fold, "sat": sat})

    # --- detect rate-limiter: first strong→weak hand-off -------------------
    def is_strong(r):
        if r["induced"]:
            if r["sat"] is not None:
                return r["sat"] >= SAT_RATIO
            return r["treat"] > 0  # induced & present (e.g. mAPC plateau)
        return r["fold"] >= WEAK_FOLD

    limiter = None
    for k in range(1, len(rows)):
        up, cur = rows[k - 1], rows[k]
        if is_strong(up) and (not cur["induced"]) and cur["fold"] < WEAK_FOLD:
            limiter = k
            break
    if limiter is None:  # fallback: smallest stage-gain among modulated nodes
        gains = []
        for k in range(1, len(rows)):
            up, cur = rows[k - 1], rows[k]
            if not up["induced"] and not cur["induced"] and up["fold"] > 0:
                gains.append((cur["fold"] / up["fold"], k))
        limiter = min(gains)[1] if gains else None

    # --- print -------------------------------------------------------------
    print(f"\n=== Cascade gain: {cascade['label']} ({cascade['scenario']}) ===")
    print(f"baseline t={b_t}d (pre-treatment)  →  readout t={r_t}d\n")
    hdr = f"{'stage':<42}{'baseline':>11}{'treated':>11}{'fold':>9}  note"
    print(hdr); print("─" * len(hdr))
    for k, r in enumerate(rows):
        st = r["st"]
        fold_s = "induced" if r["induced"] else f"{r['fold']:.2f}×"
        note = ""
        if r["sat"] is not None:
            note = f"{r['sat']:.0f}× EC50" + (" (saturated)" if r["sat"] >= SAT_RATIO else " (weak)")
        elif r["induced"]:
            note = "vaccine-induced"
        if st.get("invert"):
            note = (note + "  ").strip() + (" ↓ desired" if r["fold"] < 1 else " ↑ grows")
        flag = "  ⮕ RATE-LIMITER" if k == limiter else ""
        print(f"{st['name']:<42}{r['base']:>11.2e}{r['treat']:>11.2e}{fold_s:>9}  {note}{flag}")

    if limiter is not None:
        up, cur = rows[limiter - 1], rows[limiter]
        print(f"\n⮕ RATE-LIMITER: stage {limiter}→{limiter+1}  "
              f"({up['st']['name'].split('(')[0].strip()} → {cur['st']['name'].split('(')[0].strip()})")
        up_desc = (f"saturated ({up['sat']:.0f}× EC50)" if up.get("sat") and up["sat"]
                   else ("plateaued/strong" if up["induced"] else f"{up['fold']:.2f}× up"))
        print(f"   upstream is {up_desc}, but this stage moves only {cur['fold']:.2f}× "
              f"— the gain is lost here.")
        print(f"   governing params for this hand-off: {', '.join(cur['st']['params'])}")
    else:
        print("\n(no clear single rate-limiter — gain is distributed across stages)")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cascade", default="gvax_cd8", choices=sorted(CASCADES),
                    help="which cascade to probe")
    ap.add_argument("--trace-csv", default=None,
                    help="reuse an existing trace CSV instead of running a fresh sim")
    args = ap.parse_args()

    cascade = CASCADES[args.cascade]
    if args.trace_csv:
        csv_path = Path(args.trace_csv)
        if not csv_path.exists():
            print(f"trace CSV not found: {csv_path}", file=sys.stderr); return 1
        print(f"  reusing trace: {csv_path}")
    else:
        csv_path = run_trace(cascade["scenario"], cascade["t_end_days"], args.cascade)
    analyze(cascade, csv_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
