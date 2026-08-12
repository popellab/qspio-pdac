#!/usr/bin/env python3
"""The prior the model is actually run at, in one table, with its provenance.

`parameters_PDAC.m` carries SimBiology defaults that the calibration does not
use. The live centre is a composite: `parameters/pdac_priors.csv` is the base,
`notes/calibration/submodel_priors.yaml` SHADOWS a row wherever a stage-1
posterior exists for it, and `parameters/derived_priors.yaml` supplies the
power-law children. Reading a magnitude off the `.m` file is therefore wrong for
most parameters, and wrong by more than a rounding: `k_CD8_T_pro` is 0.05 in the
CSV and 0.1196 once shadowed.

Emits `name,median,cv_or_sigma,units,source`, so a reader can see at a glance
which layer set each number.

    python scripts/dump_prior_table.py --out /tmp/prior_table.csv
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parent.parent


def load(csv_path: Path, submodel_path: Path, derived_path: Path):
    rows = {}
    order = []
    with csv_path.open() as fh:
        for r in csv.DictReader(fh):
            name = r["name"]
            order.append(name)
            # dist_param2 means whatever the declared distribution says it
            # means. Labelling it sigma_log unconditionally turned the three
            # beta parameters into lognormals of absurd width: f_apCAF_of_total
            # is Beta(2, 18), bounded in (0, 1), and was rendered as
            # LogNormal(0.1, sigma_log=18), which puts 45% of its mass above 1.
            # A reader then correctly concludes the CAF caps go negative.
            dist = (r.get("distribution") or "").strip().lower()
            p1, p2 = r.get("dist_param1") or "", r.get("dist_param2") or ""
            if dist == "beta":
                spread, kind = ("%s/%s" % (p1, p2) if p1 and p2 else ""), "beta_a_b"
            elif dist == "lognormal":
                spread, kind = p2, ("sigma_log" if p2 else "")
            else:
                spread, kind = p2, (dist if p2 else "")
            rows[name] = {
                "name": name,
                "median": r.get("median", ""),
                "spread": spread,
                "spread_kind": kind,
                "units": r.get("units", ""),
                "source": "csv",
            }

    doc = yaml.safe_load(submodel_path.read_text())
    # The file leads with a metadata block; the marginals are the list beside it.
    entries = doc.get("parameters") if isinstance(doc, dict) else doc
    if entries is None:
        for v in (doc.values() if isinstance(doc, dict) else []):
            if isinstance(v, list) and v and isinstance(v[0], dict) and "marginal" in v[0]:
                entries = v
                break
    n_shadow = 0
    for e in entries or []:
        name = e.get("name")
        m = e.get("marginal") or {}
        if name is None or "median" not in m:
            continue
        if name not in rows:
            rows[name] = {"name": name, "units": "", "median": "", "spread": "",
                          "spread_kind": ""}
            order.append(name)
        rows[name].update({
            "median": "%.6g" % float(m["median"]),
            "spread": ("%.4g" % float(m["cv"])) if "cv" in m else "",
            "spread_kind": "cv" if "cv" in m else "",
            "source": "submodel_posterior",
        })
        n_shadow += 1

    dv = yaml.safe_load(derived_path.read_text()) or {}
    n_derived = 0
    for name in (dv.get("parameters") or {}):
        if name not in rows:
            rows[name] = {"name": name, "units": "", "median": "", "spread": "",
                          "spread_kind": ""}
            order.append(name)
        rows[name]["source"] = "derived"
        n_derived += 1

    print(f"{len(order)} parameters: {n_shadow} shadowed by a stage-1 posterior, "
          f"{n_derived} derived, {len(order) - n_shadow - n_derived} straight "
          f"from the CSV", file=sys.stderr)
    return [rows[n] for n in order]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", type=Path, default=REPO / "parameters/pdac_priors.csv")
    ap.add_argument("--submodel", type=Path,
                    default=REPO / "notes/calibration/submodel_priors.yaml")
    ap.add_argument("--derived", type=Path,
                    default=REPO / "parameters/derived_priors.yaml")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()

    rows = load(a.csv, a.submodel, a.derived)
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["name", "median", "spread",
                                           "spread_kind", "units", "source"])
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
