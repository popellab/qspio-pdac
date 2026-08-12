"""What the pool's cells actually are, per patient, from the stored species.

Two questions the mechanism panel raised, both answerable without simulating
anything, because the score pool stores species at t=0 and t=21.

  tla     how much of the day-21 CD8 sits in the TLA pools that CD8_total_T
          excludes. If most of the GVAX response is sequestered there, the
          non-LA readout is right and the model over-sequesters; if the pools
          are empty, the d21 CD8 miss is not about TLA membership.
  denom   nucleated_total_T decomposed by species, and the share contributed by
          V_T.C_x, the dead-cancer pool an mIHC DAPI denominator would not count.

At the pool's draw law, not at the fitted point.

    python pool_composition.py --pool /path/score_2026-08d --do tla denom
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

# nucleated_total_T, as aggregate_observables_module.m finally assembles it.
CD8_TOTAL = ["V_T.CD8", "V_T.CD8_exh", "V_T.CD8_pex", "V_T.CD8_vic"]
NUCLEATED = (["V_T.C1", "V_T.C_x"] + CD8_TOTAL
             + ["V_T.Th", "V_T.Th_exh", "V_T.Treg",
                "V_T.Mac_M1", "V_T.Mac_M2", "V_T.MDSC",
                "V_T.cDC1", "V_T.cDC2", "V_T.mcDC1", "V_T.mcDC2",
                "V_T.qPSC", "V_T.iCAF", "V_T.myCAF", "V_T.apCAF"])
TLA = ["V_T.CD8_TLA", "V_T.CD8_TLA_act"]


def _read(path: Path, names, t: int):
    """Columns ``sp:<name>@<t>``, solved patients only.

    Most of the pool did not solve: the species columns are about 38% finite,
    so summing across all rows returns NaN for every statistic.
    """
    have = set(pq.ParquetFile(path).schema_arrow.names)
    cols, missing = {}, []
    for n in names:
        c = "sp:%s@%d" % (n, t)
        (cols.setdefault(n, c) if c in have else missing.append(n))
    tab = pq.read_table(path, columns=list(cols.values()))
    sp = {n: np.asarray(tab[c], dtype=float) for n, c in cols.items()}
    ok = np.all([np.isfinite(v) for v in sp.values()], axis=0)
    print("  %d of %d patients solved (%.1f%%)"
          % (int(ok.sum()), len(ok), 100.0 * float(ok.mean())))
    return {n: v[ok] for n, v in sp.items()}, missing


def _pct(x, qs=(5, 25, 50, 75, 95)):
    return "  ".join("p%-2d %-11.4g" % (q, np.percentile(x, q)) for q in qs)


def tla(pool: Path, arm: str) -> None:
    f = pool / ("train_%s.parquet" % arm)
    sp, missing = _read(f, CD8_TOTAL + TLA, 21)
    if missing:
        print("  missing from the pool: %s" % ", ".join(missing))
    counted = sum(sp[n] for n in CD8_TOTAL if n in sp)
    seq = sum(sp[n] for n in TLA if n in sp)
    print("\n  %s, day 21, %d patients" % (arm, len(counted)))
    print("  CD8_total_T (counted by the readout)   %s" % _pct(counted))
    print("  CD8_TLA + CD8_TLA_act (excluded)       %s" % _pct(seq))
    share = seq / np.clip(counted + seq, 1e-30, None)
    print("  excluded share of all CD8              %s" % _pct(share))
    print("  patients with over half their CD8 in TLA: %.1f%%"
          % (100.0 * float((share > 0.5).mean())))


def denom(pool: Path, arm: str, t: int) -> None:
    f = pool / ("train_%s.parquet" % arm)
    sp, missing = _read(f, NUCLEATED, t)
    if missing:
        print("  missing from the pool: %s" % ", ".join(missing))
    tot = sum(sp.values())
    print("\n  %s, t=%d, %d patients" % (arm, t, len(tot)))
    print("  nucleated_total_T                      %s" % _pct(tot))
    print("\n  %-16s %9s %9s   median share" % ("species", "median", "p95"))
    rows = sorted(sp.items(), key=lambda kv: -float(np.median(kv[1])))
    for n, v in rows:
        print("  %-16s %9.4g %9.4g   %6.2f%%"
              % (n, np.median(v), np.percentile(v, 95),
                 100.0 * float(np.median(v / np.clip(tot, 1e-30, None)))))
    cx = sp.get("V_T.C_x")
    if cx is not None:
        print("\n  V_T.C_x share of the denominator       %s"
              % _pct(cx / np.clip(tot, 1e-30, None)))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pool", type=Path, required=True)
    ap.add_argument("--arm", default="gvax_neoadjuvant_zheng2022")
    ap.add_argument("--baseline-arm", default="baseline_no_treatment")
    ap.add_argument("--do", nargs="+", default=["tla", "denom"])
    a = ap.parse_args()
    if "tla" in a.do:
        print("######## TLA sequestration")
        tla(a.pool, a.arm)
    if "denom" in a.do:
        print("\n######## nucleated_total_T composition")
        denom(a.pool, a.baseline_arm, 0)
        denom(a.pool, a.arm, 21)


if __name__ == "__main__":
    main()
