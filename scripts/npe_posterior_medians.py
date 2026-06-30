#!/usr/bin/env python3
"""Export joint NPE posterior medians as {"medians": {name: value, ...}} JSON.

This is the JOINT posterior — the NPE calibration result written by the SBI
workflow (sbi_runner) — and is distinct from the per-component submodel medians
in ``scripts/submodel_medians.py``. It is the final overlay layer the cascade
median simulation applies on top of the base CSV priors and the submodel shadow.

Input is a run directory's posterior artifact:
  - ``posterior_summary.csv`` — param-indexed, with a ``50%`` (median) column; or
  - ``posterior_samples.csv`` — one column per parameter, one row per draw, in
    which case the per-column median is computed.

Default input is the latest local run dir (``figures/sbi_multi/``). Point
``--input`` at ``figures/sbi_stage2_current/posterior_samples.csv`` to use the
promoted run instead.

    python scripts/npe_posterior_medians.py --out-json /tmp/npe_medians.json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parent.parent
DEFAULT_INPUT = REPO / "figures" / "sbi_multi" / "posterior_summary.csv"


def load_npe_medians(path: Path) -> dict[str, float]:
    """Return {param_name: median} from a posterior summary or samples CSV."""
    df = pd.read_csv(path)
    if "50%" in df.columns:
        # summary form: first column holds the parameter name
        names = df.iloc[:, 0].astype(str)
        return {n: float(v) for n, v in zip(names, df["50%"])}
    # samples form: each column is a parameter, each row a draw
    med = df.median(axis=0, numeric_only=True)
    return {str(k): float(v) for k, v in med.items()}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", type=Path, default=DEFAULT_INPUT,
                    help="posterior_summary.csv or posterior_samples.csv "
                         "(default: figures/sbi_multi/posterior_summary.csv)")
    ap.add_argument("--out-json", type=Path, required=True,
                    help="output JSON path, written as {\"medians\": {name: value}}")
    args = ap.parse_args()

    if not args.input.is_file():
        print(f"posterior artifact not found: {args.input}", file=sys.stderr)
        return 1

    medians = load_npe_medians(args.input)
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps({"medians": medians}, indent=2))
    print(f"wrote {len(medians)} NPE posterior medians to {args.out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
