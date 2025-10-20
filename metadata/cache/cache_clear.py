#!/usr/bin/env python3
"""
Clear simulation pools.

This utility allows you to delete simulation pools from the cache directory.
You can clear specific versions, all pools, or keep only the latest pools.

Usage:
    # Clear specific version
    python metadata/cache_clear.py --version baseline_gvax

    # Clear all pools (with confirmation)
    python metadata/cache_clear.py --all

    # Clear all except most recent pool
    python metadata/cache_clear.py --keep-latest

    # Dry run (show what would be deleted)
    python metadata/cache_clear.py --version baseline_gvax --dry-run
"""

import argparse
import shutil
from pathlib import Path
from datetime import datetime
from metadata.simulation.simulation_pool import SimulationPoolManager


def format_size(num_bytes: int) -> str:
    """Format byte size as human-readable string."""
    for unit in ['B', 'KB', 'MB', 'GB']:
        if num_bytes < 1024.0:
            return f"{num_bytes:.1f} {unit}"
        num_bytes /= 1024.0
    return f"{num_bytes:.1f} TB"


def get_pool_size(pool_dir: Path) -> int:
    """Calculate total size of pool directory in bytes."""
    return sum(f.stat().st_size for f in pool_dir.rglob('*') if f.is_file())


def main():
    parser = argparse.ArgumentParser(
        description='Clear simulation pools',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  Clear specific version:
    python metadata/cache_clear.py --version baseline_gvax

  Clear all pools:
    python metadata/cache_clear.py --all

  Clear all except latest:
    python metadata/cache_clear.py --keep-latest

  Dry run:
    python metadata/cache_clear.py --version baseline_gvax --dry-run
        """
    )
    parser.add_argument(
        '--cache-dir',
        type=str,
        default='projects/pdac_2025/cache/sbi_simulations',
        help='Cache directory containing simulation pools (default: projects/pdac_2025/cache/sbi_simulations)'
    )
    parser.add_argument(
        '--version',
        type=str,
        help='Model version to clear (e.g., baseline_gvax)'
    )
    parser.add_argument(
        '--all',
        action='store_true',
        help='Clear all simulation pools'
    )
    parser.add_argument(
        '--keep-latest',
        action='store_true',
        help='Clear all pools except the most recently updated'
    )
    parser.add_argument(
        '--dry-run',
        action='store_true',
        help='Show what would be deleted without actually deleting'
    )
    parser.add_argument(
        '--yes',
        action='store_true',
        help='Skip confirmation prompt'
    )
    args = parser.parse_args()

    cache_dir = Path(args.cache_dir)

    if not cache_dir.exists():
        print(f"Cache directory not found: {cache_dir}")
        return

    # List all pools
    pools = SimulationPoolManager.list_pools(cache_dir)

    if not pools:
        print(f"No simulation pools found in: {cache_dir}")
        return

    # Determine which pools to delete
    pools_to_delete = []

    if args.version:
        # Clear specific version
        for pool in pools:
            if pool['model_version'] == args.version:
                pools_to_delete.append(pool)

        if not pools_to_delete:
            print(f"No pools found with version: {args.version}")
            print(f"\nAvailable versions:")
            for pool in pools:
                print(f"  - {pool['model_version']}")
            return

    elif args.all:
        # Clear all pools
        pools_to_delete = pools

    elif args.keep_latest:
        # Clear all except most recently updated
        if len(pools) <= 1:
            print("Only one pool exists, nothing to clear.")
            return

        # Sort by last_updated timestamp
        sorted_pools = sorted(
            pools,
            key=lambda p: datetime.fromisoformat(p['last_updated'].replace('Z', '+00:00')),
            reverse=True
        )
        # Keep the first (most recent), delete the rest
        pools_to_delete = sorted_pools[1:]

    else:
        parser.error("Must specify --version, --all, or --keep-latest")

    # Display what will be deleted
    print("=" * 80)
    print(f"Pools to delete: {len(pools_to_delete)}")
    print("=" * 80)

    total_size = 0
    total_sims = 0

    for pool in pools_to_delete:
        pool_dir = Path(pool['pool_dir'])
        pool_size = get_pool_size(pool_dir)
        total_size += pool_size
        total_sims += pool['total_simulations']

        print(f"\n{pool['model_version']}")
        print(f"  Description: {pool['model_description']}")
        print(f"  Pool name: {pool['pool_name']}")
        print(f"  Simulations: {pool['total_simulations']}")
        print(f"  Batches: {pool['n_batches']}")
        print(f"  Size: {format_size(pool_size)}")
        print(f"  Path: {pool_dir}")

    print("\n" + "=" * 80)
    print(f"Total:")
    print(f"  Pools: {len(pools_to_delete)}")
    print(f"  Simulations: {total_sims}")
    print(f"  Disk space: {format_size(total_size)}")
    print("=" * 80)

    if args.dry_run:
        print("\n[DRY RUN] No files were deleted.")
        return

    # Confirm deletion
    if not args.yes:
        response = input("\nAre you sure you want to delete these pools? (yes/no): ")
        if response.lower() not in ['yes', 'y']:
            print("Cancelled.")
            return

    # Delete pools
    print("\nDeleting pools...")
    for pool in pools_to_delete:
        pool_dir = Path(pool['pool_dir'])
        try:
            shutil.rmtree(pool_dir)
            print(f"  ✓ Deleted: {pool['pool_name']}")
        except Exception as e:
            print(f"  ✗ Failed to delete {pool['pool_name']}: {e}")

    print(f"\n✅ Successfully deleted {len(pools_to_delete)} pool(s)")
    print(f"   Freed {format_size(total_size)} of disk space")


if __name__ == '__main__':
    main()
