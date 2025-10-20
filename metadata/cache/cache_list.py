#!/usr/bin/env python3
"""
List available simulation pools.

This utility displays all simulation pools in the cache directory,
showing version information, total simulations, and batch details.

Usage:
    python metadata/cache_list.py
    python metadata/cache_list.py --cache-dir custom/cache/path
"""

import argparse
from pathlib import Path
from metadata.simulation.simulation_pool import SimulationPoolManager


def format_size(num_bytes: int) -> str:
    """Format byte size as human-readable string."""
    for unit in ['B', 'KB', 'MB', 'GB']:
        if num_bytes < 1024.0:
            return f"{num_bytes:.1f} {unit}"
        num_bytes /= 1024.0
    return f"{num_bytes:.1f} TB"


def main():
    parser = argparse.ArgumentParser(
        description='List available simulation pools',
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        '--cache-dir',
        type=str,
        default='projects/pdac_2025/cache/sbi_simulations',
        help='Cache directory containing simulation pools (default: projects/pdac_2025/cache/sbi_simulations)'
    )
    parser.add_argument(
        '--detailed',
        action='store_true',
        help='Show detailed information including batch-level details'
    )
    args = parser.parse_args()

    cache_dir = Path(args.cache_dir)

    if not cache_dir.exists():
        print(f"Cache directory not found: {cache_dir}")
        print("No simulation pools available.")
        return

    # List all pools
    pools = SimulationPoolManager.list_pools(cache_dir)

    if not pools:
        print(f"No simulation pools found in: {cache_dir}")
        return

    print("=" * 80)
    print(f"Simulation Pools in {cache_dir}")
    print("=" * 80)
    print(f"Found {len(pools)} pool(s)\n")

    for i, pool in enumerate(pools, 1):
        print(f"{i}. {pool['model_version']}")
        print(f"   Description: {pool['model_description']}")
        print(f"   Pool name: {pool['pool_name']}")
        print(f"   Created: {pool['created']}")
        print(f"   Last updated: {pool['last_updated']}")
        print(f"   Configuration:")
        print(f"     - Parameters: {pool['n_params']}")
        print(f"     - Observables: {pool['n_observables']}")
        print(f"     - Config hash: {pool['config_hash']}")
        print(f"   Simulations:")
        print(f"     - Total: {pool['total_simulations']}")
        print(f"     - Batches: {pool['n_batches']}")

        # Calculate total disk usage
        pool_dir = Path(pool['pool_dir'])
        total_size = sum(f.stat().st_size for f in pool_dir.rglob('*.mat'))
        print(f"     - Disk usage: {format_size(total_size)}")

        # Show detailed batch information if requested
        if args.detailed and pool['n_batches'] > 0:
            print(f"   Batch details:")
            # Load manifest for batch info
            import json
            manifest_file = pool_dir / 'manifest.json'
            with open(manifest_file, 'r') as f:
                manifest = json.load(f)

            for j, batch in enumerate(manifest['batches'], 1):
                batch_file = pool_dir / batch['file']
                batch_size = batch_file.stat().st_size if batch_file.exists() else 0
                print(f"     {j}. {batch['file']}")
                print(f"        - Simulations: {batch['n_sims']}")
                print(f"        - Seed: {batch['seed']}")
                print(f"        - Timestamp: {batch['timestamp']}")
                print(f"        - Size: {format_size(batch_size)}")

        print()

    # Summary statistics
    total_sims = sum(p['total_simulations'] for p in pools)
    total_batches = sum(p['n_batches'] for p in pools)
    print("=" * 80)
    print(f"Summary:")
    print(f"  Total pools: {len(pools)}")
    print(f"  Total simulations: {total_sims}")
    print(f"  Total batches: {total_batches}")
    print("=" * 80)


if __name__ == '__main__':
    main()
