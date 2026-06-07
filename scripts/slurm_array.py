#!/usr/bin/env python3
"""slurm_array.py — fire-and-collect one-off SLURM array jobs on a remote cluster.

The recurring pattern this automates: you have a local script that does one unit of
work indexed by an integer (cell 0, 1, 2, ...). You want to run it as a SLURM array
on an HPC login node, staging the script plus a few input files, sourcing a venv,
and pulling the per-task outputs back when it's done — without hand-rolling rsync +
heredoc-sbatch + squeue-polling every time.

Mental model
------------
    local script + input files  --rsync-->  remote working dir
                                            +  generated sbatch array
                                 --ssh-->    sbatch (one task per index)
                                 --poll-->   squeue until clear
                                 <-rsync--   fetch output dirs back

The array task runs (by default)  ``python <script> $SLURM_ARRAY_TASK_ID``  inside
the remote working dir, with the venv activated. Your script is responsible for
reading its index from argv[1] and writing per-task outputs into a subdir (e.g.
``out/cell_<i>.csv``) that you list under --fetch.

Examples
--------
# Submit a 6-cell array, wait to completion, pull ./out back:
python scripts/slurm_array.py \
    --script /tmp/npe_grid_array.py --array 0-5 \
    --stage figures/sbi_multi_nkpin_30k_empnoise/artifacts \
    --remote-dir npe_grid_run \
    --venv ~/pdac-build-git/.venv \
    --fetch out --watch

# Submit only (print the job id), collect later:
python scripts/slurm_array.py --script run.py --array 0-99 --remote-dir myrun --no-watch
python scripts/slurm_array.py --collect 25401847 --remote-dir myrun --fetch out

# GPU array, custom command, cap to 4 concurrent:
python scripts/slurm_array.py --script train.py --array '0-31%4' \
    --remote-dir sweep --venv ~/envs/torch --partition a100 --gres gpu:1 \
    --cmd 'python {script} --cell {idx} --epochs 50' --watch

Defaults are tuned to a JHU-Rockfish setup (ssh alias ``hpc``, ``shared`` partition),
but --host/--venv/--partition make it cluster-agnostic.
"""
from __future__ import annotations

import argparse
import shlex
import subprocess
import sys
import time
from pathlib import Path
from textwrap import dedent

SBATCH_TEMPLATE = """#!/bin/bash
#SBATCH --job-name={name}
#SBATCH --partition={partition}
#SBATCH --time={time}
#SBATCH --cpus-per-task={cpus}
#SBATCH --mem={mem}
#SBATCH --array={array}{onepernode}{gres}
#SBATCH --output={remote_dir}/logs/%A_%a.out
#SBATCH --error={remote_dir}/logs/%A_%a.err

set -euo pipefail
cd {remote_dir}
{activate}{modules}{pre}
echo "[task $SLURM_ARRAY_TASK_ID] host=$(hostname) $(date)"
{cmd}
"""


def sh(args: list[str], **kw) -> subprocess.CompletedProcess:
    """Run a local command, echoing it."""
    print("  $", " ".join(shlex.quote(a) for a in args))
    return subprocess.run(args, text=True, **kw)


def ssh(host: str, remote_cmd: str, capture=False, check=True) -> str:
    args = ["ssh", "-o", "ConnectTimeout=15", host, remote_cmd]
    r = sh(args, capture_output=capture, check=check)
    return (r.stdout or "").strip() if capture else ""


def rsync(src: str, dst: str) -> None:
    # remote rsync may be old (Rockfish 3.1.3); avoid --mkpath, pre-create dirs.
    sh(["rsync", "-az", src, dst], check=True)


def submit(a) -> str:
    remote_dir = a.remote_dir
    script_base = Path(a.script).name

    # build sbatch (pure-local; needed for dry-run too)
    cmd = a.cmd.format(script=script_base, idx="$SLURM_ARRAY_TASK_ID",
                       args=" ".join(a.script_args))
    activate = f"source {a.venv.rstrip('/')}/bin/activate\n" if a.venv else ""
    modules = "".join(f"module load {m}\n" for m in a.module)
    pre = "".join(line + "\n" for line in a.pre)
    sbatch_txt = SBATCH_TEMPLATE.format(
        name=a.name, partition=a.partition, time=a.time, cpus=a.cpus, mem=a.mem,
        array=a.array,
        onepernode="\n#SBATCH --ntasks-per-node=1" if a.one_per_node else "",
        gres=f"\n#SBATCH --gres={a.gres}" if a.gres else "",
        remote_dir=remote_dir, activate=activate, modules=modules, pre=pre, cmd=cmd,
    )
    if a.dry_run:
        print("\n--- generated sbatch (dry-run, nothing staged or submitted) ---\n")
        print(sbatch_txt)
        print(f"--- would stage: {a.script} + {a.stage} -> {a.host}:{remote_dir}/ ---")
        return ""

    # remote dirs + stage script/inputs
    ssh(a.host, f"mkdir -p {shlex.quote(remote_dir)}/logs "
                + " ".join(shlex.quote(f'{remote_dir}/{f}') for f in a.fetch))
    rsync(a.script, f"{a.host}:{remote_dir}/")
    for pth in a.stage:
        rsync(pth.rstrip("/"), f"{a.host}:{remote_dir}/")

    # write sbatch remotely + submit
    local_sbatch = Path("/tmp") / f"_slurm_array_{a.name}.sbatch"
    local_sbatch.write_text(sbatch_txt)
    rsync(str(local_sbatch), f"{a.host}:{remote_dir}/run.sbatch")
    out = ssh(a.host, f"cd {shlex.quote(remote_dir)} && sbatch run.sbatch", capture=True)
    print(" ", out)
    jobid = out.strip().split()[-1]
    print(f"\nSubmitted array job {jobid} ({a.array}) on {a.host}:{a.partition}")
    return jobid


def watch(a, jobid: str) -> None:
    print(f"\nWatching job {jobid} (poll every {a.poll}s)...")
    while True:
        active = ssh(a.host,
                     f"squeue -j {jobid} -h -t PENDING,RUNNING 2>/dev/null | wc -l",
                     capture=True)
        if active and active.strip() == "0":
            break
        time.sleep(a.poll)
    print(f"\nJob {jobid} complete.")
    print(ssh(a.host,
              f"sacct -j {jobid} --format=JobID%18,State,Elapsed,ExitCode -n "
              f"2>/dev/null | grep -vE '\\.batch|\\.extern' || true",
              capture=True))


def fetch(a, jobid: str) -> None:
    if not a.fetch:
        return
    dest = Path(a.results_dir) / (f"{a.name}_{jobid}" if jobid else a.name)
    dest.mkdir(parents=True, exist_ok=True)
    for sub in a.fetch:
        rsync(f"{a.host}:{a.remote_dir}/{sub}/", f"{dest}/{sub}/")
    # also pull logs for debugging
    rsync(f"{a.host}:{a.remote_dir}/logs/", f"{dest}/logs/")
    print(f"\nFetched outputs -> {dest}/")
    for sub in a.fetch:
        files = sorted((dest / sub).glob("*"))
        print(f"  {sub}/: {len(files)} file(s)")


def main() -> None:
    p = argparse.ArgumentParser(
        description="Fire-and-collect one-off SLURM array jobs on a remote cluster.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=dedent(__doc__.split("Examples")[1]))
    # connection / location
    p.add_argument("--host", default="hpc", help="ssh alias of the login node (default: hpc)")
    p.add_argument("--remote-dir", required=True,
                   help="remote working dir (home-relative or absolute)")
    p.add_argument("--venv", default=None,
                   help="remote venv dir to `source <venv>/bin/activate`")
    p.add_argument("--module", action="append", default=[],
                   help="`module load` this (repeatable)")
    p.add_argument("--pre", action="append", default=[],
                   help="arbitrary shell line to run before the command (repeatable)")
    # job definition
    p.add_argument("--script", help="local script to stage + run per task")
    p.add_argument("script_args", nargs="*",
                   help="extra args appended to the command (after the index)")
    p.add_argument("--array", help="SLURM array spec, e.g. '0-5' or '0-31%%4'")
    p.add_argument("--stage", action="append", default=[],
                   help="local file/dir to upload into the remote dir (repeatable)")
    p.add_argument("--cmd", default="python {script} {idx} {args}",
                   help="command template; {script} {idx} {args} are substituted")
    p.add_argument("--name", default="array", help="job name")
    # sbatch resources
    p.add_argument("--partition", default="shared")
    p.add_argument("--time", default="00:30:00")
    p.add_argument("--cpus", default="4")
    p.add_argument("--mem", default="16G")
    p.add_argument("--gres", default=None, help="e.g. gpu:1")
    p.add_argument("--one-per-node", action="store_true",
                   help="add --ntasks-per-node=1 (dodge co-located-sibling issues)")
    # outputs / lifecycle
    p.add_argument("--fetch", action="append", default=[],
                   help="remote subdir to rsync back when done (repeatable)")
    p.add_argument("--results-dir", default="slurm_array_runs",
                   help="local dir to land fetched outputs under")
    p.add_argument("--watch", dest="watch", action="store_true", default=True,
                   help="poll to completion then fetch (default)")
    p.add_argument("--no-watch", dest="watch", action="store_false",
                   help="submit and exit; collect later with --collect")
    p.add_argument("--poll", type=int, default=20, help="watch poll interval (s)")
    p.add_argument("--collect", metavar="JOBID",
                   help="skip submit; just watch+fetch an already-submitted job id")
    p.add_argument("--dry-run", action="store_true",
                   help="print the generated sbatch and stop")
    a = p.parse_args()

    if a.collect:
        watch(a, a.collect)
        fetch(a, a.collect)
        return

    if not (a.script and a.array):
        p.error("--script and --array are required (unless --collect)")

    jobid = submit(a)
    if a.dry_run or not jobid:
        return
    if a.watch:
        watch(a, jobid)
        fetch(a, jobid)
    else:
        print(f"\nNot watching. Collect later with:\n"
              f"  python {sys.argv[0]} --collect {jobid} --host {a.host} "
              f"--remote-dir {a.remote_dir} "
              + " ".join(f'--fetch {f}' for f in a.fetch))


if __name__ == "__main__":
    main()
