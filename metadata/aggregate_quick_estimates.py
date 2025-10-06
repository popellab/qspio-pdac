#!/usr/bin/env python3
"""
Aggregate quick parameter estimates from LLM batch results.

Reads an extraction input CSV to identify parameters and their definition hashes,
finds all quick estimate YAML files for each parameter/hash combination,
averages the estimates and ranges, and writes to a CSV file.

Usage:
    python metadata/aggregate_quick_estimates.py extraction_input.csv quick_estimates_dir output_dir

Example:
    python metadata/aggregate_quick_estimates.py \
        ../qsp-llm-workflows/batch_jobs/input_data/pdac_extraction_input_8bafb50f.csv \
        ../qsp-metadata-storage/quick-estimates \
        projects/pdac_2025/cache/
"""

import sys
import csv
import yaml
import re
import numpy as np
from pathlib import Path
from typing import Dict, List, Tuple, Optional
from collections import defaultdict
from scipy import stats


def parse_range_string(range_str: str) -> Optional[Tuple[float, float]]:
    """
    Parse range string like '[1e-3, 1e-1]' or '[0.1, 10]' to tuple of floats.

    Args:
        range_str: String representation of range

    Returns:
        Tuple of (min, max) or None if parsing fails
    """
    if not range_str or range_str.strip() == '':
        return None

    # Remove brackets and whitespace
    range_str = range_str.strip().strip('[](){}')

    # Split by comma
    parts = range_str.split(',')
    if len(parts) != 2:
        return None

    try:
        min_val = float(parts[0].strip())
        max_val = float(parts[1].strip())
        return (min_val, max_val)
    except (ValueError, AttributeError):
        return None


def extract_estimate_from_yaml(yaml_file: Path) -> Optional[Dict]:
    """
    Extract parameter estimate from quick estimate YAML file.

    Args:
        yaml_file: Path to YAML file

    Returns:
        Dict with 'value', 'range', 'units', or None if extraction fails
    """
    try:
        with open(yaml_file, 'r', encoding='utf-8') as f:
            data = yaml.safe_load(f)

        # Quick estimates have parameter_estimate field (singular)
        if 'parameter_estimate' not in data:
            return None

        estimate = data['parameter_estimate']

        # Extract value and range
        value = estimate.get('value')
        range_list = estimate.get('range')
        units = estimate.get('units', '') or data.get('parameter_units', '')

        if value is None:
            return None

        # Parse value (might be string with scientific notation)
        if isinstance(value, str):
            try:
                value = float(value)
            except ValueError:
                return None

        # Parse range (should be a list [min, max])
        range_tuple = None
        if range_list and isinstance(range_list, list) and len(range_list) == 2:
            try:
                range_tuple = (float(range_list[0]), float(range_list[1]))
            except (ValueError, TypeError):
                pass

        return {
            'value': value,
            'range': range_tuple,
            'units': units
        }
    except Exception as e:
        print(f"Warning: Could not parse {yaml_file.name}: {e}")
        return None


def find_quick_estimates(param_name: str, cancer_type: str, definition_hash: str,
                         estimates_dir: Path) -> List[Path]:
    """
    Find all quick estimate YAML files for a given parameter/hash.

    Pattern: {param_name}_{cancer_type}_{definition_hash}_deriv*.yaml

    Args:
        param_name: Parameter name
        cancer_type: Cancer type
        definition_hash: Definition/context hash
        estimates_dir: Directory containing YAML files

    Returns:
        List of matching YAML file paths
    """
    pattern = f"{param_name}_{cancer_type}_{definition_hash}_deriv*.yaml"
    return list(estimates_dir.glob(pattern))


def aggregate_estimates(estimates: List[Dict]) -> Dict:
    """
    Aggregate multiple parameter estimates by averaging.

    For positive-only parameters (detected automatically), uses lognormal
    statistics to compute geometric mean and asymmetric confidence intervals.

    Args:
        estimates: List of estimate dicts with 'value', 'range', 'units'

    Returns:
        Dict with mean_value, std_dev, ci_95, union_range, units
    """
    if not estimates:
        return None

    # Extract values
    values = np.array([e['value'] for e in estimates])
    ranges = [e['range'] for e in estimates if e['range'] is not None]
    units = estimates[0]['units']  # Use first non-empty units
    for e in estimates:
        if e['units']:
            units = e['units']
            break

    # Check if all values are positive (use lognormal approach)
    use_lognormal = np.all(values > 0)

    if use_lognormal and len(values) > 1:
        # Transform to log space
        log_values = np.log(values)

        # Compute mean and std in log space
        log_mean = np.mean(log_values)
        log_std = np.std(log_values, ddof=1)

        # Geometric mean (median of lognormal)
        mean_value = np.exp(log_mean)

        # Geometric standard deviation
        std_dev = np.exp(log_std)

        # 95% CI in log space
        log_ci = stats.t.interval(0.95, len(log_values) - 1,
                                  loc=log_mean,
                                  scale=stats.sem(log_values))

        # Transform back to original space (asymmetric CI)
        ci_95 = (np.exp(log_ci[0]), np.exp(log_ci[1]))

    elif use_lognormal and len(values) == 1:
        # Single positive value
        mean_value = values[0]
        std_dev = 1.0  # Geometric SD = 1 means no variation
        ci_95 = (mean_value, mean_value)

    else:
        # Normal statistics (for parameters that can be negative/zero)
        mean_value = np.mean(values)
        std_dev = np.std(values, ddof=1) if len(values) > 1 else 0.0

        if len(values) > 1:
            ci = stats.t.interval(0.95, len(values) - 1,
                                 loc=mean_value,
                                 scale=stats.sem(values))
            ci_95 = (ci[0], ci[1])
        else:
            ci_95 = (mean_value, mean_value)

    # Compute union range (min of mins, max of maxes)
    union_range = None
    if ranges:
        min_vals = [r[0] for r in ranges]
        max_vals = [r[1] for r in ranges]
        union_range = (min(min_vals), max(max_vals))

    return {
        'mean_value': mean_value,
        'std_dev': std_dev,
        'ci_95': ci_95,
        'union_range': union_range,
        'units': units,
        'is_lognormal': use_lognormal,
        'raw_values': values.tolist()
    }


def format_value(value: float) -> str:
    """Format value for CSV output."""
    if abs(value) < 1e-3 or abs(value) > 1e3:
        return f"{value:.1e}"
    else:
        return f"{value:.4g}"


def format_range(range_tuple: Optional[Tuple[float, float]]) -> str:
    """Format range tuple for CSV output."""
    if range_tuple is None:
        return ""

    min_val, max_val = range_tuple
    min_str = format_value(min_val)
    max_str = format_value(max_val)
    return f"[{min_str}, {max_str}]"


def main():
    if len(sys.argv) != 4:
        print("Usage: aggregate_quick_estimates.py extraction_input.csv quick_estimates_dir output_dir")
        print()
        print("Arguments:")
        print("  extraction_input.csv  - Input CSV with parameter names and definition hashes")
        print("  quick_estimates_dir   - Directory containing quick estimate YAML files")
        print("  output_dir            - Directory for output CSV")
        print()
        print("Example:")
        print("  python aggregate_quick_estimates.py \\")
        print("    ../qsp-llm-workflows/batch_jobs/input_data/pdac_extraction_input_8bafb50f.csv \\")
        print("    ../qsp-metadata-storage/quick-estimates \\")
        print("    projects/pdac_2025/cache/")
        sys.exit(1)

    extraction_csv = Path(sys.argv[1])
    estimates_dir = Path(sys.argv[2])
    output_dir = Path(sys.argv[3])

    # Validate inputs
    if not extraction_csv.exists():
        print(f"Error: Extraction CSV not found: {extraction_csv}")
        sys.exit(1)

    if not estimates_dir.exists():
        print(f"Error: Estimates directory not found: {estimates_dir}")
        sys.exit(1)

    # Extract hash from extraction CSV filename
    # Pattern: {cancer_type}_extraction_input_{hash}.csv
    match = re.search(r'extraction_input_([a-f0-9]+)\.csv', extraction_csv.name)
    if not match:
        print(f"Error: Could not extract hash from filename: {extraction_csv.name}")
        sys.exit(1)

    extraction_hash = match.group(1)

    # Create output directory
    output_dir.mkdir(parents=True, exist_ok=True)

    # Output CSV filename
    output_csv = output_dir / f"pdac_quick_estimates_{extraction_hash}.csv"

    print(f"Reading extraction CSV: {extraction_csv.name}")
    print(f"Looking for estimates in: {estimates_dir}")
    print(f"Output will be written to: {output_csv}")
    print()

    # Read extraction CSV
    aggregated_results = []
    total_params = 0
    found_params = 0

    with open(extraction_csv, 'r', encoding='utf-8') as f:
        reader = csv.DictReader(f)

        for row in reader:
            total_params += 1
            param_name = row['parameter_name']
            cancer_type = row['cancer_type']
            definition_hash = row['definition_hash']

            # Find all quick estimate files for this parameter
            yaml_files = find_quick_estimates(param_name, cancer_type, definition_hash, estimates_dir)

            if not yaml_files:
                print(f"  ⚠ No estimates found for {param_name} (hash: {definition_hash})")
                continue

            # Extract estimates from each file
            estimates = []
            for yaml_file in yaml_files:
                estimate = extract_estimate_from_yaml(yaml_file)
                if estimate:
                    estimates.append(estimate)

            if not estimates:
                print(f"  ⚠ Could not parse estimates for {param_name}")
                continue

            # Aggregate estimates
            agg_result = aggregate_estimates(estimates)

            if agg_result is None:
                continue

            found_params += 1
            dist_type = "(lognormal)" if agg_result.get('is_lognormal') else "(normal)"
            if agg_result.get('is_lognormal'):
                # For lognormal, report geometric mean and geometric SD
                print(f"  ✓ {param_name}: {len(estimates)} estimate(s) → {format_value(agg_result['mean_value'])} ×÷ {format_value(agg_result['std_dev'])} {agg_result['units']} {dist_type}")
            else:
                print(f"  ✓ {param_name}: {len(estimates)} estimate(s) → {format_value(agg_result['mean_value'])} ± {format_value(agg_result['std_dev'])} {agg_result['units']} {dist_type}")

            # Add to results
            aggregated_results.append({
                'name': param_name,
                'mean': agg_result['mean_value'],
                'std_dev': agg_result['std_dev'],
                'ci_95': agg_result['ci_95'],
                'units': agg_result['units'],
                'range': agg_result['union_range'],
                'num_estimates': len(estimates),
                'raw_values': agg_result['raw_values']
            })

    # Write output CSV
    if aggregated_results:
        with open(output_csv, 'w', newline='', encoding='utf-8') as f:
            writer = csv.writer(f)
            writer.writerow(['name', 'value', 'std_dev', 'ci_95_lower', 'ci_95_upper', 'units', 'range', 'n', 'raw_estimates'])

            for result in aggregated_results:
                ci_lower = format_value(result['ci_95'][0]) if result['ci_95'] else ''
                ci_upper = format_value(result['ci_95'][1]) if result['ci_95'] else ''

                # Format raw values as comma-separated list
                raw_estimates_str = ', '.join([format_value(v) for v in result['raw_values']])

                writer.writerow([
                    result['name'],
                    format_value(result['mean']),
                    format_value(result['std_dev']),
                    ci_lower,
                    ci_upper,
                    result['units'],
                    format_range(result['range']),
                    result['num_estimates'],
                    raw_estimates_str
                ])

        print()
        print("=" * 70)
        print("SUCCESS")
        print("=" * 70)
        print(f"Output file: {output_csv}")
        print(f"Parameters with estimates: {found_params}/{total_params}")
        print(f"Total estimates aggregated: {sum(r['num_estimates'] for r in aggregated_results)}")
    else:
        print()
        print("No estimates found to aggregate")
        sys.exit(1)


if __name__ == "__main__":
    main()
