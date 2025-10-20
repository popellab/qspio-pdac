#!/usr/bin/env python3
"""
Show logs from HPC batch jobs.

This utility fetches and displays logs from HPC SLURM array jobs.
Useful for monitoring job progress or debugging failures.

Usage:
    # Show latest simulation logs
    python metadata/logs_show.py

    # Show latest derivation logs
    python metadata/logs_show.py --type derive

    # Show specific job and array task
    python metadata/logs_show.py --job 12345 --task 3

    # Show error logs only
    python metadata/logs_show.py --errors

    # Show last 100 lines instead of 50
    python metadata/logs_show.py --lines 100

    # Show logs for specific project
    python metadata/logs_show.py --project pdac_2025
"""

import argparse
import sys
from pathlib import Path
from typing import Optional, Literal

# Add project root to path
project_root = Path(__file__).parent.parent
sys.path.insert(0, str(project_root))

from core.batch.hpc_job_manager import HPCJobManager


def show_logs(
    job_id: Optional[str] = None,
    array_task_id: Optional[int] = None,
    log_type: Literal['sim', 'derive'] = 'sim',
    errors_only: bool = False,
    lines: int = 50,
    project: str = 'pdac_2025'
):
    """
    Show logs from HPC batch jobs.

    Args:
        job_id: SLURM job ID (if None, shows latest logs)
        array_task_id: Array task ID (if None, shows first/latest task)
        log_type: Type of logs to show ('sim' for simulation, 'derive' for derivation)
        errors_only: If True, only show .err logs; if False, show both .out and .err
        lines: Number of lines to show from end of log (default: 50)
        project: Project name (default: 'pdac_2025')
    """
    print(f"📋 Fetching HPC logs...")
    print(f"   Project: {project}")
    print(f"   Log type: {log_type}")

    # Initialize job manager
    job_manager = HPCJobManager()

    # Build log directory path
    log_dir = f"{job_manager.config.remote_project_path}/projects/{project}/batch_jobs/logs"

    # Determine log file pattern
    if log_type == 'sim':
        pattern = 'qsp_batch'
    else:  # derive
        pattern = 'qsp_derive'

    # If job_id not provided, find the latest log file
    if job_id is None:
        print(f"   → Finding latest {pattern} logs...")

        # List log files sorted by modification time
        list_cmd = f'''
            cd "{log_dir}" 2>/dev/null || exit 1
            ls -t {pattern}_*.out 2>/dev/null | head -1
        '''
        status, output = job_manager._ssh_exec(list_cmd)

        if status != 0 or not output.strip():
            print(f"   ✗ No {pattern} logs found in {log_dir}")
            return

        latest_log = output.strip()
        # Extract job ID and array task ID from filename
        # Format: qsp_batch_12345_6.out or qsp_derive_12345_6.out
        parts = latest_log.replace('.out', '').split('_')
        if len(parts) >= 3:
            job_id = parts[-2]
            array_task_id = int(parts[-1]) if array_task_id is None else array_task_id
            print(f"   ✓ Found: Job {job_id}, Task {array_task_id}")
        else:
            print(f"   ✗ Could not parse job ID from: {latest_log}")
            return
    else:
        print(f"   Job ID: {job_id}")
        if array_task_id is not None:
            print(f"   Array task: {array_task_id}")
        else:
            print(f"   Array task: (will show first available)")

    # Determine which task to show if not specified
    if array_task_id is None:
        # Find first available task for this job
        list_cmd = f'''
            cd "{log_dir}" 2>/dev/null || exit 1
            ls {pattern}_{job_id}_*.out 2>/dev/null | head -1
        '''
        status, output = job_manager._ssh_exec(list_cmd)

        if status != 0 or not output.strip():
            print(f"   ✗ No logs found for job {job_id}")
            return

        log_file = output.strip()
        parts = log_file.replace('.out', '').split('_')
        if len(parts) >= 1:
            array_task_id = int(parts[-1])
            print(f"   → Using task {array_task_id}")
        else:
            print(f"   ✗ Could not parse task ID from: {log_file}")
            return

    # Build log file paths
    out_log = f"{pattern}_{job_id}_{array_task_id}.out"
    err_log = f"{pattern}_{job_id}_{array_task_id}.err"

    # Show stdout log (unless errors_only)
    if not errors_only:
        print(f"\n{'='*80}")
        print(f"📄 STDOUT: {out_log}")
        print(f"{'='*80}")

        tail_cmd = f'''
            cd "{log_dir}" 2>/dev/null || exit 1
            if [ -f "{out_log}" ]; then
                tail -{lines} "{out_log}"
            else
                echo "(Log file not found)"
            fi
        '''
        status, output = job_manager._ssh_exec(tail_cmd)

        if status == 0:
            print(output)
        else:
            print("   ✗ Failed to fetch stdout log")

    # Show stderr log
    print(f"\n{'='*80}")
    print(f"📄 STDERR: {err_log}")
    print(f"{'='*80}")

    tail_cmd = f'''
        cd "{log_dir}" 2>/dev/null || exit 1
        if [ -f "{err_log}" ]; then
            if [ -s "{err_log}" ]; then
                tail -{lines} "{err_log}"
            else
                echo "(Empty - no errors)"
            fi
        else
            echo "(Log file not found)"
        fi
    '''
    status, output = job_manager._ssh_exec(tail_cmd)

    if status == 0:
        print(output)
    else:
        print("   ✗ Failed to fetch stderr log")

    # Show summary of all tasks for this job
    print(f"\n{'='*80}")
    print(f"📊 All tasks for job {job_id}:")
    print(f"{'='*80}")

    summary_cmd = f'''
        cd "{log_dir}" 2>/dev/null || exit 1
        echo "Available tasks:"
        ls {pattern}_{job_id}_*.out 2>/dev/null | sed 's/.*_{job_id}_//;s/.out$//' | sort -n | head -20
        echo ""
        echo "Task count: $(ls {pattern}_{job_id}_*.out 2>/dev/null | wc -l)"
    '''
    status, output = job_manager._ssh_exec(summary_cmd)

    if status == 0:
        print(output)


def list_recent_jobs(
    log_type: Literal['sim', 'derive'] = 'sim',
    n_jobs: int = 5,
    project: str = 'pdac_2025'
):
    """
    List recent jobs of a given type.

    Args:
        log_type: Type of logs ('sim' or 'derive')
        n_jobs: Number of recent jobs to show
        project: Project name
    """
    print(f"📋 Recent {log_type} jobs on HPC")
    print(f"   Project: {project}")

    job_manager = HPCJobManager()
    log_dir = f"{job_manager.config.remote_project_path}/projects/{project}/batch_jobs/logs"

    pattern = 'qsp_batch' if log_type == 'sim' else 'qsp_derive'

    list_cmd = f'''
        cd "{log_dir}" 2>/dev/null || exit 1
        ls -lt {pattern}_*.out 2>/dev/null | head -{n_jobs}
    '''
    status, output = job_manager._ssh_exec(list_cmd)

    if status == 0 and output.strip():
        print(f"\n{output}")

        # Extract job IDs
        print("\nTo view logs for a specific job, use:")
        for line in output.strip().split('\n'):
            parts = line.split()
            if len(parts) >= 9:
                filename = parts[8]
                # Extract job ID from filename
                file_parts = filename.replace('.out', '').split('_')
                if len(file_parts) >= 3:
                    job_id = file_parts[-2]
                    print(f"  python metadata/logs_show.py --job {job_id} --type {log_type}")
    else:
        print(f"   ✗ No {pattern} logs found")


def main():
    """Main entry point."""
    parser = argparse.ArgumentParser(
        description='Show logs from HPC batch jobs',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='''
Examples:
  # Show latest simulation logs
  python metadata/logs_show.py

  # Show latest derivation logs
  python metadata/logs_show.py --type derive

  # Show specific job and task
  python metadata/logs_show.py --job 12345 --task 3

  # Show error logs only
  python metadata/logs_show.py --errors

  # Show last 100 lines
  python metadata/logs_show.py --lines 100

  # List recent jobs
  python metadata/logs_show.py --list
        '''
    )

    parser.add_argument(
        '--job',
        type=str,
        help='SLURM job ID (if not provided, shows latest job)'
    )

    parser.add_argument(
        '--task',
        type=int,
        help='Array task ID (if not provided, shows first available task)'
    )

    parser.add_argument(
        '--type',
        choices=['sim', 'derive'],
        default='sim',
        help='Type of logs to show (sim=simulation, derive=derivation)'
    )

    parser.add_argument(
        '--errors',
        action='store_true',
        help='Show only error logs (.err files)'
    )

    parser.add_argument(
        '--lines',
        type=int,
        default=50,
        help='Number of lines to show from end of log (default: 50)'
    )

    parser.add_argument(
        '--project',
        type=str,
        default='pdac_2025',
        help='Project name (default: pdac_2025)'
    )

    parser.add_argument(
        '--list',
        action='store_true',
        help='List recent jobs instead of showing logs'
    )

    parser.add_argument(
        '--n-jobs',
        type=int,
        default=5,
        help='Number of recent jobs to list (default: 5)'
    )

    args = parser.parse_args()

    try:
        if args.list:
            list_recent_jobs(
                log_type=args.type,
                n_jobs=args.n_jobs,
                project=args.project
            )
        else:
            show_logs(
                job_id=args.job,
                array_task_id=args.task,
                log_type=args.type,
                errors_only=args.errors,
                lines=args.lines,
                project=args.project
            )
    except Exception as e:
        print(f"\n❌ Error: {e}")
        sys.exit(1)


if __name__ == '__main__':
    main()
