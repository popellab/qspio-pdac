#!/usr/bin/env python3
"""Single-job entry point for SBI sweep cells.

Usage:
    python -m workflows.sweep_run_one path/to/config.json

The config JSON is a RunConfig field dict (produced by sweep_submit.py).
"""
import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

_ROOT = Path(__file__).resolve().parent.parent
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))


def _upgrade_deps_from_main() -> None:
    """Upgrade qsp-hpc-tools and qsp-inference to latest main before running.

    Sweep cells run in long-lived array jobs — this keeps each cell in sync
    with whatever's merged to main at cell start time. Mirrors the
    `ensure_hpc_venv()` auto-upgrade the MATLAB-side venv gets on each workflow
    submission. Set SKIP_SWEEP_UPGRADE=1 to disable (e.g., for local debugging).
    """
    if os.environ.get("SKIP_SWEEP_UPGRADE") == "1":
        print("[sweep_run_one] SKIP_SWEEP_UPGRADE=1, skipping dependency refresh")
        return
    sources = [
        "git+ssh://git@github.com/jeliason/qsp-hpc-tools.git@main",
        "git+ssh://git@github.com/jeliason/qsp-inference.git@main",
    ]
    cmd = ["uv", "pip", "install", "--quiet", "--upgrade", "--python", sys.executable] + sources
    print(f"[sweep_run_one] Upgrading deps from main: {' '.join(sources)}")
    try:
        subprocess.run(cmd, check=True)
        print("[sweep_run_one] Deps refreshed")
    except subprocess.CalledProcessError as exc:
        print(f"[sweep_run_one] WARNING: dep upgrade failed ({exc}); continuing with current venv")
    except FileNotFoundError:
        # uv isn't on PATH — skip silently (e.g., local dev without uv shim)
        print("[sweep_run_one] WARNING: `uv` not on PATH; skipping dep refresh")


_upgrade_deps_from_main()


from workflows.sbi_runner import RunConfig, run_inference  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser(description="Run a single SBI sweep cell")
    parser.add_argument("config_json", type=Path)
    args = parser.parse_args()

    data = json.loads(args.config_json.read_text())
    if data.get("save_dir"):
        data["save_dir"] = Path(data["save_dir"])
    cfg = RunConfig(**data)

    print(f"[sweep_run_one] cfg={args.config_json}")
    print(f"[sweep_run_one] save_dir={cfg.save_dir}")
    metrics = run_inference(cfg)
    print(
        f"[sweep_run_one] DONE best_val_loss={metrics['best_val_loss']:.3f} "
        f"n_train={metrics['n_train']} n_epochs={metrics['n_epochs']}"
    )


if __name__ == "__main__":
    main()