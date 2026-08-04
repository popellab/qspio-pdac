#!/usr/bin/env python
"""Species chunks -> one compact training table per arm. Runs on the cluster.

A raw chunk stores every species as a trajectory, which is ~25 kB per row and
about 3.7 GB across the campaign. The emulator needs 30 species at that arm's
readout times, so this is what makes the raw pool disposable: once it has run,
``prune_pools`` reaching those directories costs nothing.

Failed solves are KEPT, with their status, because the emulator and the eq:elig
fit read the same file and the failures are the only data eq:elig has.
"""
from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path

import numpy as np
import pandas as pd

# Closure of the 54 live targets' 35 declared symbols over the SBML assignment
# rules, including the aggregates from d35aaca. V_T and V_C are NOT here: the
# first is itself an assignment rule over these, the second a fixed compartment.
SPECIES = [
    "V_C.CD8", "V_C.nCD8", "V_T.C1", "V_T.CCL2", "V_T.CD8", "V_T.CD8_TLA",
    "V_T.CD8_TLA_act", "V_T.CD8_exh", "V_T.CD8_pex", "V_T.CD8_vic", "V_T.C_x",
    "V_T.IL10", "V_T.IL6", "V_T.MDSC", "V_T.Mac_M1", "V_T.Mac_M2", "V_T.NK",
    "V_T.Th", "V_T.Th_exh", "V_T.Treg", "V_T.VEGF", "V_T.apCAF", "V_T.cDC1",
    "V_T.cDC2", "V_T.collagen", "V_T.iCAF", "V_T.mcDC1", "V_T.mcDC2",
    "V_T.myCAF", "V_T.qPSC",
]

# One trajectory per arm serves all of that arm's readout times.
READOUT_TIMES = {
    "baseline_no_treatment": [0.0],
    "clinical_progression": [0.0],
    "gvax_neoadjuvant_zheng2022": [0.0, 21.0],
    "gvax_nivo_neoadjuvant_zheng2022": [0.0, 21.0],
    "gvax_nivo_urelumab_neoadjuvant_heumann2023": [21.0],
}
TIME_TOL_DAYS = 0.51  # the saved grid is 12 h, so the nearest point is within half a day


def _resolve(columns) -> dict[str, str]:
    """Map ``V_T.CD8`` onto whichever spelling the parquet uses."""
    have = set(columns)
    out = {}
    for s in SPECIES:
        for cand in (s, s.replace(".", "_"), s.split(".")[-1]):
            if cand in have:
                out[s] = cand
                break
    return out


def reduce_arm(chunks: list[str], times: list[float]) -> pd.DataFrame:
    frames = []
    for path in sorted(chunks):
        df = pd.read_parquet(path)
        col = _resolve(df.columns)
        missing = [s for s in SPECIES if s not in col]
        if missing:
            raise KeyError(f"{path}: species absent from the parquet: {missing}")

        params = [c for c in df.columns if c.startswith("param:")]
        out = {"sample_index": df["simulation_id"].to_numpy()
               if "simulation_id" in df else np.arange(len(df)),
               "status": df["status"].to_numpy() if "status" in df else np.zeros(len(df), int)}
        for p in params:
            out[p] = df[p].to_numpy()

        # Per row, because a failed solve can stop early and carry a short grid.
        grids = [np.asarray(t, dtype=float) for t in df["time"]]
        picks = np.full((len(df), len(times)), -1, dtype=np.int64)
        for i, g in enumerate(grids):
            if g.size == 0:
                continue
            for k, t in enumerate(times):
                j = int(np.argmin(np.abs(g - t)))
                if abs(g[j] - t) <= TIME_TOL_DAYS:
                    picks[i, k] = j

        for s in SPECIES:
            traj = df[col[s]].to_numpy(dtype=object)
            for k, t in enumerate(times):
                vals = np.full(len(df), np.nan)
                for i in range(len(df)):
                    j = picks[i, k]
                    if j >= 0:
                        v = np.asarray(traj[i], dtype=float)
                        if j < v.size:
                            vals[i] = v[j]
                out[f"sp:{s}@{t:g}"] = vals
        frames.append(pd.DataFrame(out))
    return pd.concat(frames, ignore_index=True).sort_values("sample_index")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pool-root", required=True, help="dir holding the per-arm pool dirs")
    ap.add_argument("--tag", default="vpop_emul_v1")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--arms", default=None)
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    arms = args.arms.split(",") if args.arms else list(READOUT_TIMES)
    summary = {}
    for arm in arms:
        pool = f"{args.pool_root}/{args.tag}_{arm}"
        chunks = glob.glob(f"{pool}/batch_*/chunk_*.parquet") + glob.glob(f"{pool}/batch_*.parquet")
        if not chunks:
            raise SystemExit(f"no chunks under {pool}")
        df = reduce_arm(chunks, READOUT_TIMES[arm])
        path = args.out / f"train_{arm}.parquet"
        df.to_parquet(path, index=False)

        ok = int((df["status"] == 0).sum())
        summary[arm] = {"rows": len(df), "ok": ok, "failed": len(df) - ok,
                        "survival": round(ok / max(len(df), 1), 4),
                        "columns": len(df.columns), "path": str(path)}
        print(f"{arm:44s} {len(df):6d} rows  {ok:6d} ok  "
              f"({summary[arm]['survival']:.1%})  -> {path.name}")
    (args.out / "reduce_summary.json").write_text(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
