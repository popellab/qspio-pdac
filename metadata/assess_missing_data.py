#!/usr/bin/env python3
"""
Missing Data Assessment Utility

Analyzes patterns of missing data (NaNs) in simulation outputs to help
diagnose data quality issues before training SBI/BayesFlow models.

Usage:
    from metadata.assess_missing_data import assess_missing_data

    # After workflow.simulate()
    sims_and_params = workflow.simulate(100)
    assess_missing_data(sims_and_params['sim_data'])

    # Or from command line
    python metadata/assess_missing_data.py --data path/to/sim_data.npy
"""

import numpy as np
import sys
from pathlib import Path
from typing import Union, Optional, Dict, Any


def assess_missing_data(
    sim_data: np.ndarray,
    observable_names: Optional[list] = None,
    show_samples: int = 5,
    verbose: bool = True
) -> Dict[str, Any]:
    """
    Assess patterns of missing data (NaNs) in simulation outputs.

    Analyzes:
    - Overall missing data percentage
    - Missing data by row (simulations with NaNs)
    - Missing data by column (observables with NaNs)
    - Patterns (complete rows, random missing, structured missing)

    Args:
        sim_data: Simulation data array of shape (n_sims, n_observables)
        observable_names: Optional list of observable names for display
        show_samples: Number of example rows to show (default: 5)
        verbose: If True, print detailed report (default: True)

    Returns:
        Dictionary with missing data statistics
    """
    n_sims, n_obs = sim_data.shape

    # Create mask of missing values
    is_nan = np.isnan(sim_data)

    # Overall statistics
    n_total = sim_data.size
    n_missing = np.sum(is_nan)
    pct_missing = 100 * n_missing / n_total

    # Row-wise statistics (by simulation)
    nan_per_row = np.sum(is_nan, axis=1)
    rows_with_nan = np.sum(nan_per_row > 0)
    rows_all_nan = np.sum(nan_per_row == n_obs)
    rows_partial_nan = rows_with_nan - rows_all_nan

    # Column-wise statistics (by observable)
    nan_per_col = np.sum(is_nan, axis=0)
    cols_with_nan = np.sum(nan_per_col > 0)
    cols_all_nan = np.sum(nan_per_col == n_sims)
    cols_partial_nan = cols_with_nan - cols_all_nan

    # Pattern detection
    # 1. Complete rows pattern: rows are either all valid or all NaN
    complete_row_pattern = rows_partial_nan == 0

    # 2. Random pattern: no strong correlation between columns
    if n_missing > 0 and not complete_row_pattern:
        # Compute correlation of NaN patterns between columns
        if cols_with_nan > 1:
            nan_cols = is_nan[:, nan_per_col > 0]
            if nan_cols.shape[1] > 1:
                corr_matrix = np.corrcoef(nan_cols.T)
                # Average absolute correlation (excluding diagonal)
                mask = ~np.eye(corr_matrix.shape[0], dtype=bool)
                avg_corr = np.mean(np.abs(corr_matrix[mask]))
                structured_pattern = avg_corr > 0.5  # High correlation = structured
            else:
                structured_pattern = False
        else:
            structured_pattern = False
    else:
        structured_pattern = False

    # Build statistics dict
    stats = {
        'n_sims': n_sims,
        'n_obs': n_obs,
        'n_total': n_total,
        'n_missing': n_missing,
        'pct_missing': pct_missing,
        'rows_with_nan': rows_with_nan,
        'rows_all_nan': rows_all_nan,
        'rows_partial_nan': rows_partial_nan,
        'cols_with_nan': cols_with_nan,
        'cols_all_nan': cols_all_nan,
        'cols_partial_nan': cols_partial_nan,
        'nan_per_row': nan_per_row,
        'nan_per_col': nan_per_col,
        'complete_row_pattern': complete_row_pattern,
        'structured_pattern': structured_pattern
    }

    if verbose:
        print("\n" + "="*80)
        print("🔍 MISSING DATA ASSESSMENT")
        print("="*80)

        print(f"\n📊 Overall Statistics:")
        print(f"   Data shape: {n_sims} simulations × {n_obs} observables")
        print(f"   Total values: {n_total:,}")
        print(f"   Missing values: {n_missing:,} ({pct_missing:.2f}%)")

        if n_missing == 0:
            print(f"\n   ✅ No missing data detected!")
            return stats

        print(f"\n📋 Missing Data by Simulation (Rows):")
        print(f"   Simulations with any NaNs: {rows_with_nan}/{n_sims} ({100*rows_with_nan/n_sims:.1f}%)")
        print(f"   Simulations completely missing: {rows_all_nan} ({100*rows_all_nan/n_sims:.1f}%)")
        print(f"   Simulations partially missing: {rows_partial_nan} ({100*rows_partial_nan/n_sims:.1f}%)")

        # Show distribution of NaNs per row
        if rows_with_nan > 0:
            unique_counts = np.unique(nan_per_row[nan_per_row > 0])
            print(f"\n   Distribution of NaNs per simulation:")
            for count in unique_counts[:10]:  # Show up to 10 unique counts
                n_rows = np.sum(nan_per_row == count)
                print(f"     {count} NaN(s): {n_rows} simulations")
            if len(unique_counts) > 10:
                print(f"     ... ({len(unique_counts) - 10} more unique counts)")

        print(f"\n📊 Missing Data by Observable (Columns):")
        print(f"   Observables with any NaNs: {cols_with_nan}/{n_obs} ({100*cols_with_nan/n_obs:.1f}%)")
        print(f"   Observables completely missing: {cols_all_nan} ({100*cols_all_nan/n_obs:.1f}%)")
        print(f"   Observables partially missing: {cols_partial_nan} ({100*cols_partial_nan/n_obs:.1f}%)")

        # Show NaN counts per column
        if cols_with_nan > 0:
            print(f"\n   NaN counts by observable:")
            for i in range(n_obs):
                if nan_per_col[i] > 0:
                    obs_name = observable_names[i] if observable_names else f"Observable {i}"
                    print(f"     {obs_name}: {nan_per_col[i]}/{n_sims} ({100*nan_per_col[i]/n_sims:.1f}%)")

        print(f"\n🔎 Pattern Analysis:")
        if complete_row_pattern:
            print(f"   ✓ Complete row pattern detected")
            print(f"     → Simulations are either fully valid or fully missing")
            print(f"     → This suggests simulation failures (not numerical issues)")
            print(f"     → Solution: Filter out failed simulations entirely")
        elif structured_pattern:
            print(f"   ⚠️  Structured missing pattern detected")
            print(f"     → NaN patterns are correlated across observables")
            print(f"     → This suggests systematic issues in certain conditions")
            print(f"     → Solution: Investigate which parameter combinations cause NaNs")
        else:
            print(f"   ⚠️  Random/scattered missing pattern detected")
            print(f"     → NaNs appear randomly across observables")
            print(f"     → This suggests numerical instability in specific observables")
            print(f"     → Solution: Check observable computation functions")

        # Show example rows with NaNs
        if rows_with_nan > 0 and show_samples > 0:
            print(f"\n📝 Example Simulations with Missing Data (showing first {show_samples}):")
            rows_with_nan_idx = np.where(nan_per_row > 0)[0]
            for i, row_idx in enumerate(rows_with_nan_idx[:show_samples]):
                nan_count = nan_per_row[row_idx]
                print(f"\n   Simulation {row_idx}: {nan_count}/{n_obs} NaNs")

                if observable_names:
                    nan_obs_idx = np.where(is_nan[row_idx, :])[0]
                    if len(nan_obs_idx) <= 10:  # Show all if <= 10
                        nan_obs_names = [observable_names[i] for i in nan_obs_idx]
                        print(f"     Missing: {', '.join(nan_obs_names)}")
                    else:  # Show first 5 and last 2
                        first_names = [observable_names[i] for i in nan_obs_idx[:5]]
                        last_names = [observable_names[i] for i in nan_obs_idx[-2:]]
                        print(f"     Missing: {', '.join(first_names)}, ..., {', '.join(last_names)}")

        print(f"\n💡 Recommendations:")
        if complete_row_pattern and rows_all_nan == rows_with_nan:
            print(f"   1. Filter out {rows_all_nan} failed simulations before training")
            print(f"   2. This will leave {n_sims - rows_all_nan} valid simulations")
            print(f"   3. Consider investigating why {100*rows_all_nan/n_sims:.1f}% of simulations fail")
        elif rows_partial_nan > 0:
            print(f"   1. Investigate observable computation functions for numerical issues")
            print(f"   2. Consider filtering simulations with partial NaNs (may lose data)")
            print(f"   3. Or impute missing values if pattern is understood")

        if cols_with_nan > 0:
            print(f"   4. Review test statistic functions for observables with high NaN rates")
            print(f"   5. Consider removing observables that are unreliable")

        print("\n" + "="*80 + "\n")

    return stats


def load_and_assess(
    data_file: Union[str, Path],
    observable_names: Optional[list] = None,
    show_samples: int = 5
):
    """
    Load simulation data from file and assess missing data.

    Args:
        data_file: Path to .npy or .csv file with simulation data
        observable_names: Optional list of observable names
        show_samples: Number of example rows to show
    """
    data_file = Path(data_file)

    if not data_file.exists():
        raise FileNotFoundError(f"Data file not found: {data_file}")

    print(f"Loading data from: {data_file}")

    if data_file.suffix == '.npy':
        sim_data = np.load(data_file)
    elif data_file.suffix == '.csv':
        sim_data = np.loadtxt(data_file, delimiter=',', ndmin=2)
    else:
        raise ValueError(f"Unsupported file format: {data_file.suffix}")

    print(f"Loaded array with shape: {sim_data.shape}")

    return assess_missing_data(sim_data, observable_names, show_samples)


def main():
    """Command-line interface."""
    import argparse

    parser = argparse.ArgumentParser(
        description='Assess missing data patterns in simulation outputs',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='''
Examples:
  # Assess data from numpy file
  python metadata/assess_missing_data.py --data sim_data.npy

  # Assess data from CSV
  python metadata/assess_missing_data.py --data test_stats.csv

  # Show more example rows
  python metadata/assess_missing_data.py --data sim_data.npy --samples 10
        '''
    )

    parser.add_argument(
        '--data',
        type=str,
        required=True,
        help='Path to simulation data file (.npy or .csv)'
    )

    parser.add_argument(
        '--samples',
        type=int,
        default=5,
        help='Number of example rows to show (default: 5)'
    )

    args = parser.parse_args()

    try:
        load_and_assess(args.data, show_samples=args.samples)
    except Exception as e:
        print(f"\n❌ Error: {e}")
        sys.exit(1)


if __name__ == '__main__':
    main()
