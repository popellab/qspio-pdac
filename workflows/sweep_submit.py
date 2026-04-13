#!/usr/bin/env python3
"""Generate sweep configs + sbatch scripts and (optionally) submit to SLURM.

Reads a YAML sweep spec, expands the Cartesian product of axes, writes one
RunConfig JSON + one sbatch script per cell, and submits via `sbatch`.

Spec format:

    sweep_name: seed_flow_nsims_27cell
    output_dir: sweep_runs                    # parent dir (relative to project root)
    fixed:                                    # applied to every cell
      prcc_tier: null
      run_posterior_predictive: false
    axes:                                     # Cartesian product
      - name: seed
        values: [2025, 2029, 2033]
      - name: flow
        values:
          - {npe_hidden_features: 128, npe_num_transforms: 7}
          - {npe_hidden_features: 192, npe_num_transforms: 9}
          - {npe_hidden_features: 256, npe_num_transforms: 11}
      - name: num_total_simulations
        values: [2000, 3500, 5000]
    sbatch:                                   # optional; overrides defaults
      partition: shared
      time: "03:00:00"
      cpus_per_task: 4
      mem: "32G"

Usage:
    python workflows/sweep_submit.py sweep_specs/seed_flow_nsims.yaml
    python workflows/sweep_submit.py sweep_specs/... --dry-run
    python workflows/sweep_submit.py sweep_specs/... --no-submit   # write files only
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import shutil
import subprocess
import sys
from dataclasses import asdict
from pathlib import Path
from typing import Any

import yaml

_ROOT = Path(__file__).resolve().parent.parent
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from workflows.sbi_runner import RunConfig  # noqa: E402


# Default Rockfish-friendly sbatch parameters. Override via `sbatch:` in spec.
DEFAULT_SBATCH = {
    "partition": "shared",
    "time": "03:00:00",
    "cpus_per_task": 4,
    "mem": "32G",
}


SBATCH_TEMPLATE = """#!/bin/bash
#SBATCH --job-name=sbi-{job_hash}
#SBATCH --partition={partition}
#SBATCH --time={time}
#SBATCH --cpus-per-task={cpus_per_task}
#SBATCH --mem={mem}
#SBATCH --output={log_dir}/{job_hash}-%j.out
#SBATCH --error={log_dir}/{job_hash}-%j.err

set -euo pipefail

cd {project_root}
source {venv_activate}

python -m workflows.sweep_run_one {config_json}
"""


def _cell_hash(overrides: dict) -> str:
    """Deterministic 8-char hash of a cell's overrides (excluding save_dir)."""
    canon = {k: v for k, v in overrides.items() if k != "save_dir"}
    payload = json.dumps(canon, sort_keys=True, default=str).encode()
    return hashlib.md5(payload).hexdigest()[:8]


def _validate_runconfig_keys(overrides: dict, axis_name: str) -> None:
    valid = set(asdict(RunConfig()).keys())
    bad = [k for k in overrides if k not in valid]
    if bad:
        raise ValueError(f"Axis {axis_name!r} introduces unknown RunConfig keys: {bad}")


def expand_cells(spec: dict) -> list[dict]:
    """Cartesian product of axes, merged with fixed overrides."""
    fixed = dict(spec.get("fixed", {}) or {})
    _validate_runconfig_keys(fixed, "fixed")
    axes = spec.get("axes", []) or []

    # Normalize axis values: scalar → {axis.name: value}; dict → merge as-is.
    expanded: list[list[dict]] = []
    for ax in axes:
        name = ax["name"]
        entries = []
        for val in ax["values"]:
            if isinstance(val, dict):
                _validate_runconfig_keys(val, name)
                entries.append(dict(val))
            else:
                _validate_runconfig_keys({name: val}, name)
                entries.append({name: val})
        expanded.append(entries)

    cells = []
    for combo in itertools.product(*expanded):
        merged = dict(fixed)
        for entry in combo:
            merged.update(entry)
        cells.append(merged)
    return cells


def write_cell(
    cell: dict,
    sweep_dir: Path,
    sbatch_params: dict,
    project_root: Path,
    venv_activate: str,
) -> tuple[str, Path, Path]:
    job_hash = _cell_hash(cell)
    cfg = dict(cell)
    save_dir = sweep_dir / "runs" / job_hash
    cfg["save_dir"] = str(save_dir)

    cfg_path = sweep_dir / "configs" / f"{job_hash}.json"
    cfg_path.write_text(json.dumps(cfg, indent=2, default=str))

    sbatch_path = sweep_dir / "sbatch" / f"{job_hash}.sbatch"
    sbatch_path.write_text(
        SBATCH_TEMPLATE.format(
            job_hash=job_hash,
            log_dir=sweep_dir / "logs",
            project_root=project_root,
            venv_activate=venv_activate,
            config_json=cfg_path,
            **sbatch_params,
        )
    )
    return job_hash, cfg_path, sbatch_path


def submit(sbatch_path: Path) -> str:
    """Submit an sbatch; return the job id."""
    result = subprocess.run(
        ["sbatch", str(sbatch_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    # "Submitted batch job 12345"
    return result.stdout.strip().split()[-1]


def main() -> None:
    parser = argparse.ArgumentParser(description="Submit an SBI sweep to SLURM")
    parser.add_argument("spec_yaml", type=Path)
    parser.add_argument(
        "--project-root",
        default=None,
        help="Project root on the cluster (defaults to local repo root).",
    )
    parser.add_argument(
        "--venv-activate",
        default="$HOME/.venv/hpc-qsp/bin/activate",
        help="Path to `source`-able venv activate script on the cluster.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Write nothing; just print the cell plan.",
    )
    parser.add_argument(
        "--no-submit",
        action="store_true",
        help="Write configs + sbatch scripts but do not call `sbatch`.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Delete sweep_dir if it already exists.",
    )
    args = parser.parse_args()

    spec = yaml.safe_load(args.spec_yaml.read_text())
    sweep_name = spec["sweep_name"]
    output_root = Path(spec.get("output_dir", "sweep_runs"))
    sweep_dir = output_root / sweep_name

    sbatch_params = dict(DEFAULT_SBATCH)
    sbatch_params.update(spec.get("sbatch", {}) or {})

    cells = expand_cells(spec)
    print(f"Sweep '{sweep_name}': {len(cells)} cells")

    if args.dry_run:
        for cell in cells:
            print(f"  {_cell_hash(cell)}: {cell}")
        return

    if sweep_dir.exists():
        if args.overwrite:
            shutil.rmtree(sweep_dir)
        else:
            print(f"ERROR: {sweep_dir} exists. Pass --overwrite or pick a new sweep_name.")
            sys.exit(1)

    for sub in ("configs", "sbatch", "logs", "runs"):
        (sweep_dir / sub).mkdir(parents=True)

    project_root = Path(args.project_root).resolve() if args.project_root else _ROOT

    manifest: list[dict[str, Any]] = []
    job_ids: dict[str, str] = {}
    for cell in cells:
        job_hash, cfg_path, sbatch_path = write_cell(
            cell, sweep_dir, sbatch_params, project_root, args.venv_activate
        )
        entry = {
            "job_hash": job_hash,
            "overrides": cell,
            "config_json": str(cfg_path),
            "sbatch_path": str(sbatch_path),
        }
        if not args.no_submit:
            try:
                job_id = submit(sbatch_path)
                entry["job_id"] = job_id
                job_ids[job_hash] = job_id
                print(f"  {job_hash}: job {job_id}")
            except subprocess.CalledProcessError as exc:
                entry["submit_error"] = exc.stderr
                print(f"  {job_hash}: SUBMIT FAILED — {exc.stderr.strip()}")
            except FileNotFoundError:
                # No `sbatch` on this machine (running locally).
                print(
                    f"  {job_hash}: WROTE (no sbatch on PATH — run --no-submit to suppress this)"
                )
                entry["submit_error"] = "sbatch not found"
        manifest.append(entry)

    manifest_path = sweep_dir / "manifest.json"
    manifest_path.write_text(
        json.dumps(
            {
                "sweep_name": sweep_name,
                "n_cells": len(cells),
                "spec": spec,
                "project_root": str(project_root),
                "venv_activate": args.venv_activate,
                "cells": manifest,
            },
            indent=2,
            default=str,
        )
    )
    print(f"Wrote manifest: {manifest_path}")

    if args.no_submit:
        print(f"\nTo submit on the cluster:")
        print(f"  for f in {sweep_dir}/sbatch/*.sbatch; do sbatch $f; done")


if __name__ == "__main__":
    main()