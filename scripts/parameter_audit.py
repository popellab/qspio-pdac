#!/usr/bin/env python3
"""PDAC parameter coverage audit."""

import sys
from pathlib import Path

from qsp_inference.audit.report import AuditConfig, run_audit

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_OUTPUT = ROOT / "notes" / "calibration" / "parameter_audit_report.md"

if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="PDAC parameter coverage audit")
    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT,
    )
    parser.add_argument(
        "--invalidate",
        nargs="+",
        metavar="PARAM",
        help="Invalidate cached components containing these parameters",
    )
    args = parser.parse_args()

    config = AuditConfig(project_root=ROOT)
    report = run_audit(config, output=args.output, invalidate_params=args.invalidate)

    if not args.output:
        print(report)