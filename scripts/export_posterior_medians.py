#!/usr/bin/env python3
"""Export submodel posterior medians to parameters/posterior_medians.json."""

import json
from pathlib import Path

from qsp_inference.audit.report import export_posterior_medians

ROOT = Path(__file__).resolve().parent.parent
CACHE_DIR = ROOT / "calibration_targets" / "submodel_targets" / ".compare_cache"
OUTPUT = ROOT / "parameters" / "posterior_medians.json"

if __name__ == "__main__":
    if not CACHE_DIR.exists():
        print(f"No cache found at {CACHE_DIR}. Run parameter audit first.")
        raise SystemExit(1)

    data = export_posterior_medians(CACHE_DIR)
    OUTPUT.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    print(f"Wrote {data['_meta']['n_params']} posterior medians to {OUTPUT.name}")
    print(f"  source_hash: {data['_meta']['source_hash']}")
