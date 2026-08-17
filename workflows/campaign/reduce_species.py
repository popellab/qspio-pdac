#!/usr/bin/env python
"""Species chunks -> one compact training table per arm. Runs on the cluster.

A raw chunk stores every species as a trajectory, which is ~25 kB per row and
about 3.7 GB across the campaign. The emulator needs 30 species at that arm's
readout times, so this is what makes the raw pool disposable: once it has run,
``prune_pools`` reaching those directories costs nothing.

Failures are KEPT, with their status code, so a later join against the pool has a
row for every draw and so the rejected/failed split survives to where it can be
counted. ``status`` distinguishes a theta the evolve hook rejected as not a
diagnosable patient from one the solver could not integrate; see
``qsp_hpc.cpp.batch_runner.STATUS_LABELS``.

The first of those is a selection effect on the modelled population and has no
representation in the fit today. It is not eq:elig: that one weights a patient by
a reported readout falling in a cohort's enrolment interval, and a rejected theta
has no readout to weight.
"""
from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path

import numpy as np
import pandas as pd

from qsp_hpc.cpp.batch_runner import STATUS_LABELS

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

# Volume doubling time, emitted per arm that carries the target rather than left
# for h_r. It reads each patient's FIRST and LAST timepoint, and the last is
# patient-dependent: 52% of solved clinical_progression runs stop before day 30,
# so no fixed second readout time can express it. Computed here, where the whole
# trajectory is still in hand.
#
# Pre-composing it does not give up what eq:disc puts between g and h_r: the
# doubling time is a log-ratio of C1 at two times, so a per-species bias cancels
# identically and beta could never have reached it.
# Emitted only for the arm that carries the target. Uniform emission was tried and
# is wrong: the doubling time is NaN for a shrinking tumour, ``train_emulator``
# drops any row with a non-finite target, and so emitting it everywhere cost the
# urelumab arm 21% of its rows -- the responders, which is exactly the wrong fifth
# to lose. ``build_extra_fn`` carries it in a channel beside ``g_fn``'s fixed-width
# block, so the state vector does not have to be uniform across arms.
VDT_ARMS = {"clinical_progression"}
VDT_NAME = "tumor_doubling_time"
VDT_SPECIES = "V_T.C1"


def _resolve(columns) -> dict[str, str]:
    """Map ``V_T.CD8`` onto whichever spelling the parquet uses.

    The chunks write compartment-qualified dotted names, so the first candidate
    hits. The fallbacks stay because the bare name is ambiguous across
    compartments (``CD8`` exists in V_C, V_T, V_P and V_LN) and silently
    resolving to the wrong one is the failure this has to not have.
    """
    have = set(columns)
    out = {}
    for s in SPECIES:
        for cand in (s, s.replace(".", "_")):
            if cand in have:
                out[s] = cand
                break
        else:
            bare = s.split(".")[-1]
            hits = [c for c in have if c.split(".")[-1] == bare or c == bare]
            if len(hits) == 1:
                out[s] = hits[0]
            elif len(hits) > 1:
                raise KeyError(
                    f"{s} is not present under its qualified name and {bare!r} is "
                    f"ambiguous across {sorted(hits)}. Guessing here would sum the "
                    f"wrong compartment and return a plausible number."
                )
    return out


def doubling_time(grids, traj) -> np.ndarray:
    """log(2) over the exponential growth rate between each row's first and last point.

    NaN where the tumour did not grow, matching the target: a doubling time is
    undefined for a shrinking tumour, and that is an eligibility fact rather than
    a defect. NaN also where a row carries fewer than two points.
    """
    out = np.full(len(grids), np.nan)
    for i, (t, c) in enumerate(zip(grids, traj)):
        t = np.asarray(t, dtype=float)
        c = np.asarray(c, dtype=float)
        if t.size < 2 or c.size < 2 or t[-1] <= t[0] or c[0] <= 0 or c[-1] <= 0:
            continue
        rate = (np.log(c[-1]) - np.log(c[0])) / (t[-1] - t[0])
        if rate > 0:
            out[i] = np.log(2.0) / rate
    return out


def reduce_arm(chunks: list[str], times: list[float], emit_vdt: bool) -> pd.DataFrame:
    frames = []
    for path in sorted(chunks):
        df = pd.read_parquet(path)
        col = _resolve(df.columns)
        missing = [s for s in SPECIES if s not in col]
        if missing:
            raise KeyError(f"{path}: species absent from the parquet: {missing}")

        params = [c for c in df.columns if c.startswith("param:")]
        # sample_index, not simulation_id: both are present and they agree today,
        # but only sample_index is the row's position in the shared theta pool,
        # which is what a later join has to key on.
        if "sample_index" not in df:
            raise KeyError(f"{path}: no sample_index column; cannot join back to the pool")
        out = {"sample_index": df["sample_index"].to_numpy(),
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
        if emit_vdt:
            vdt_col = doubling_time(grids, df[col[VDT_SPECIES]].to_numpy(dtype=object))
            for t in times:
                out[f"sp:{VDT_NAME}@{t:g}"] = vdt_col
        frames.append(pd.DataFrame(out))
    return pd.concat(frames, ignore_index=True).sort_values("sample_index")


def check_complete(arm: str, sample_index, expected, pool="the pool dir", *,
                   allow_incomplete: bool = False) -> None:
    """Refuse a reduced arm whose rows are not the pool's, one draw for one row.

    A surplus and a shortfall are OPPOSITE faults and the count alone cannot
    tell them apart. Reporting a surplus as ``0 draws absent`` sends you looking
    for a failed array task that does not exist -- which is what it did on
    2026-08-17, when a smoke run and the full array had shared a tag and draws
    0-511 were reduced twice.

    ``allow_incomplete`` covers a GAP, which is a held or failed task and leaves
    no other trace than a shorter table. It must never cover a duplicate: the
    same draw counted twice reweights the training set toward whichever prefix
    the extra batch happened to cover, and every column still looks ordinary.
    """
    if expected is None or len(sample_index) == expected:
        return
    n = len(sample_index)
    idx = sample_index
    n_dup = int(idx.duplicated().sum())
    if n_dup:
        dups = sorted(idx[idx.duplicated()].unique().tolist())
        head = ", ".join(map(str, dups[:8])) + ("..." if len(dups) > 8 else "")
        raise SystemExit(
            f"{arm}: {n} rows, expected {expected}. {n_dup} duplicated draws "
            f"({head}). Two batches under one tag: list {pool}/batch_*/ and "
            f"move the older one aside, then reduce again. --allow-incomplete "
            f"does not cover this.")

    gaps = sorted(set(range(expected)) - set(idx.tolist()))
    head = ", ".join(map(str, gaps[:8])) + ("..." if len(gaps) > 8 else "")
    msg = (f"{arm}: {n} rows, expected {expected}. {len(gaps)} draws absent "
           f"({head}). A held or failed array task leaves no other trace than "
           f"this.")
    if not allow_incomplete:
        raise SystemExit(msg + "\n  Re-run those tasks, or pass "
                               "--allow-incomplete to accept the gap.")
    print("  WARNING " + msg)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pool-root", required=True, help="dir holding the per-arm pool dirs")
    ap.add_argument("--tag", default="vpop_emul_v1")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--arms", default=None)
    ap.add_argument("--pool-meta", default=None,
                    help="pool_meta.json; rows are checked against its n_total")
    ap.add_argument("--allow-incomplete", action="store_true",
                    help="proceed despite missing draws, having been told which")
    args = ap.parse_args()

    # A held or failed array task leaves its chunk absent, and the reduce that
    # follows looks entirely normal: fewer rows, no error, no gap anywhere a
    # reader would see. So the expected count is checked rather than inferred.
    expected = None
    if args.pool_meta:
        expected = int(json.loads(Path(args.pool_meta).read_text())["n_total"])

    args.out.mkdir(parents=True, exist_ok=True)
    arms = args.arms.split(",") if args.arms else list(READOUT_TIMES)
    summary = {}
    for arm in arms:
        pool = f"{args.pool_root}/{args.tag}_{arm}"
        chunks = glob.glob(f"{pool}/batch_*/chunk_*.parquet") + glob.glob(f"{pool}/batch_*.parquet")
        if not chunks:
            raise SystemExit(f"no chunks under {pool}")
        df = reduce_arm(chunks, READOUT_TIMES[arm], arm in VDT_ARMS)

        check_complete(arm, df["sample_index"], expected, pool,
                       allow_incomplete=args.allow_incomplete)

        path = args.out / f"train_{arm}.parquet"
        df.to_parquet(path, index=False)

        ok = int((df["status"] == 0).sum())
        counts = {STATUS_LABELS.get(int(s), f"status_{int(s)}"): int(n)
                  for s, n in df["status"].value_counts().items()}
        rejected = sum(n for s, n in counts.items() if s.startswith("rejected"))
        summary[arm] = {"rows": len(df), "ok": ok, "failed": len(df) - ok,
                        "survival": round(ok / max(len(df), 1), 4),
                        # A rejected theta is not an integration failure, and one
                        # survival number cannot say which of the two a run hit.
                        "rejected": rejected,
                        "status_counts": counts,
                        "columns": len(df.columns), "path": str(path)}
        print(f"{arm:44s} {len(df):6d} rows  {ok:6d} ok  "
              f"({summary[arm]['survival']:.1%})  -> {path.name}")
        print(f"{'':44s} {'':6s}        " + "  ".join(
            f"{k} {v}" for k, v in sorted(counts.items()) if k != "ok"))
    (args.out / "reduce_summary.json").write_text(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
