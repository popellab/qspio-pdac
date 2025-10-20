#!/usr/bin/env python3
"""
Generate SBI priors from parameter list and model baseline values.

Takes a list of parameter names, instantiates the model to get baseline values,
infers appropriate distribution types, and generates distribution parameters
based on a specified coefficient of variation (CV).

Output CSV format:
    name, expected_value, units, distribution, dist_param1, dist_param2

Distribution types:
    - lognormal: For positive parameters (most common)
        dist_param1=μ (log mean), dist_param2=σ (log std)
        expected_value=exp(μ + σ²/2)
        CV relationship: σ = sqrt(ln(1 + CV²))

    - normal: For parameters that can be negative
        dist_param1=mean, dist_param2=std
        expected_value=mean

    - uniform: For bounded parameters (if needed)
        dist_param1=lower, dist_param2=upper
        expected_value=(lower + upper)/2

    - beta: For parameters in [0,1] (if needed)
        dist_param1=alpha, dist_param2=beta
        expected_value=alpha/(alpha+beta)

Usage:
    python metadata/generate_sbi_priors.py param_list.txt model_name output.csv [--cv CV]

Example:
    python metadata/generate_sbi_priors.py \\
        projects/pdac_2025/cache/pdac_baseline_params.txt \\
        immune_oncology_model_PDAC \\
        projects/pdac_2025/cache/pdac_sbi_priors.csv \\
        --cv 2.0
"""

import sys
import csv
import argparse
import numpy as np
import tempfile
import subprocess
from pathlib import Path
from typing import Dict, Tuple, Optional


def generate_lognormal_from_cv(baseline_value: float, cv: float) -> Tuple[float, float]:
    """
    Generate lognormal distribution parameters from baseline value and CV.

    For a lognormal distribution with target expected value E[X] = baseline_value and CV:
        CV = sqrt(exp(σ²) - 1)
        => σ = sqrt(ln(1 + CV²))
        => μ = ln(E[X]) - σ²/2

    Args:
        baseline_value: Target expected value (must be positive)
        cv: Coefficient of variation (e.g., 2.0 for 200%)

    Returns:
        Tuple of (mu, sigma) for lognormal distribution
    """
    if baseline_value <= 0:
        raise ValueError(f"Baseline value must be positive for lognormal: {baseline_value}")

    # Calculate sigma from CV
    sigma = np.sqrt(np.log(1 + cv**2))

    # Calculate mu to achieve target expected value
    mu = np.log(baseline_value) - sigma**2 / 2

    return (mu, sigma)


def generate_normal_from_cv(baseline_value: float, cv: float) -> Tuple[float, float]:
    """
    Generate normal distribution parameters from baseline value and CV.

    Args:
        baseline_value: Target expected value
        cv: Coefficient of variation (std/mean)

    Returns:
        Tuple of (mean, std) for normal distribution
    """
    mean = baseline_value
    std = abs(baseline_value * cv)
    return (mean, std)


def infer_distribution_type(param_name: str, baseline_value: float) -> str:
    """
    Infer appropriate distribution type for a parameter.

    Rules:
        - Most parameters: lognormal (default for positive values)
        - Parameters that can be negative: normal
        - Fractions/probabilities in [0,1]: beta (but typically use lognormal truncated)
        - Known bounded parameters: uniform

    Args:
        param_name: Parameter name
        baseline_value: Baseline value

    Returns:
        Distribution type: 'lognormal', 'normal', 'uniform', or 'beta'
    """
    # Most biological parameters are positive and multiplicatively uncertain
    # Use lognormal as default
    if baseline_value > 0:
        return 'lognormal'

    # If baseline is zero or negative, use normal
    # (though biological parameters are rarely negative)
    return 'normal'


def format_scientific(value: float) -> str:
    """Format value in scientific notation."""
    return f"{value:.2e}"


def export_baseline_values_from_model(model_name: str) -> Dict[str, Tuple[float, str]]:
    """
    Export baseline parameter values from MATLAB model.

    Args:
        model_name: Name of MATLAB model function

    Returns:
        Dict mapping parameter names to (value, units) tuples
    """
    print(f"Exporting baseline values from model: {model_name}")

    # Create temp file for baseline values
    with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False) as tmp:
        baseline_csv = tmp.name

    try:
        # Call MATLAB to export baseline values
        matlab_cmd = (
            f"export_baseline_parameters('{model_name}', '{baseline_csv}'); "
            f"exit;"
        )

        result = subprocess.run(
            ['matlab', '-batch', matlab_cmd],
            capture_output=True,
            text=True
        )

        if result.returncode != 0:
            print(f"Error: Failed to export baseline values from MATLAB")
            print(f"STDERR: {result.stderr}")
            sys.exit(1)

        # Read baseline values
        baseline_values = {}
        with open(baseline_csv, 'r', encoding='utf-8') as f:
            reader = csv.DictReader(f)
            for row in reader:
                param_name = row['parameter_id']
                value = float(row['baseline_value'])
                units = row['units']
                baseline_values[param_name] = (value, units)

        print(f"  ✓ Loaded {len(baseline_values)} baseline parameter values")
        return baseline_values

    finally:
        # Clean up temp file
        Path(baseline_csv).unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(
        description='Generate SBI priors from parameter list and model baseline values.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Generate priors with 200% CV (default):
  python generate_sbi_priors.py \\
    projects/pdac_2025/cache/pdac_baseline_params.txt \\
    immune_oncology_model_PDAC \\
    projects/pdac_2025/cache/pdac_sbi_priors.csv

  # Generate priors with 100% CV:
  python generate_sbi_priors.py \\
    projects/pdac_2025/cache/pdac_baseline_params.txt \\
    immune_oncology_model_PDAC \\
    projects/pdac_2025/cache/pdac_sbi_priors.csv \\
    --cv 1.0
        """
    )

    parser.add_argument('param_list', type=Path,
                        help='Text file with parameter names (one per line)')
    parser.add_argument('model_name', type=str,
                        help='MATLAB model function name (e.g., immune_oncology_model_PDAC)')
    parser.add_argument('output_csv', type=Path,
                        help='Output CSV file path')
    parser.add_argument('--cv', type=float, default=2.0, metavar='CV',
                        help='Coefficient of variation for priors (default: 2.0 = 200%%)')

    args = parser.parse_args()

    param_list_file = args.param_list
    model_name = args.model_name
    output_csv = args.output_csv
    cv = args.cv

    # Validate inputs
    if not param_list_file.exists():
        print(f"Error: Parameter list file not found: {param_list_file}")
        sys.exit(1)

    if cv <= 0:
        print(f"Error: CV must be positive, got {cv}")
        sys.exit(1)

    print("=" * 70)
    print("GENERATING SBI PRIORS")
    print("=" * 70)
    print(f"Parameter list: {param_list_file}")
    print(f"Model: {model_name}")
    print(f"Output: {output_csv}")
    print(f"CV: {cv} ({cv*100:.0f}%)")
    print()

    # Read parameter names
    param_names = []
    with open(param_list_file, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith('#'):
                param_names.append(line)

    print(f"Loaded {len(param_names)} parameter names")
    print()

    # Export baseline values from model
    baseline_values = export_baseline_values_from_model(model_name)
    print()

    # Generate priors for each parameter
    results = []
    skipped = []

    print("Generating priors:")
    for param_name in param_names:
        if param_name not in baseline_values:
            print(f"  ⚠ {param_name}: Not found in model (skipping)")
            skipped.append(param_name)
            continue

        baseline_val, units = baseline_values[param_name]

        # Infer distribution type
        dist_type = infer_distribution_type(param_name, baseline_val)

        try:
            if dist_type == 'lognormal':
                mu, sigma = generate_lognormal_from_cv(baseline_val, cv)
                expected_val = np.exp(mu + sigma**2 / 2)
                dist_param1 = mu
                dist_param2 = sigma

                print(f"  ✓ {param_name}: lognormal(μ={mu:.2f}, σ={sigma:.2f}) | baseline={format_scientific(baseline_val)}")

            elif dist_type == 'normal':
                mean, std = generate_normal_from_cv(baseline_val, cv)
                expected_val = mean
                dist_param1 = mean
                dist_param2 = std

                print(f"  ✓ {param_name}: normal(μ={mean:.2e}, σ={std:.2e}) | baseline={format_scientific(baseline_val)}")

            else:
                print(f"  ⚠ {param_name}: Distribution type '{dist_type}' not yet implemented (skipping)")
                skipped.append(param_name)
                continue

            results.append({
                'name': param_name,
                'expected_value': expected_val,
                'units': units,
                'distribution': dist_type,
                'dist_param1': dist_param1,
                'dist_param2': dist_param2
            })

        except ValueError as e:
            print(f"  ⚠ {param_name}: {e} (skipping)")
            skipped.append(param_name)
            continue

    # Write output CSV
    print()
    if results:
        # Create output directory if needed
        output_csv.parent.mkdir(parents=True, exist_ok=True)

        with open(output_csv, 'w', newline='', encoding='utf-8') as f:
            writer = csv.writer(f)
            writer.writerow(['name', 'expected_value', 'units', 'distribution', 'dist_param1', 'dist_param2'])

            for result in results:
                writer.writerow([
                    result['name'],
                    format_scientific(result['expected_value']),
                    result['units'],
                    result['distribution'],
                    format_scientific(result['dist_param1']),
                    format_scientific(result['dist_param2'])
                ])

        print("=" * 70)
        print("SUCCESS")
        print("=" * 70)
        print(f"Output file: {output_csv}")
        print(f"Parameters with priors: {len(results)}/{len(param_names)}")
        if skipped:
            print(f"Skipped parameters: {len(skipped)}")
            for param in skipped:
                print(f"  - {param}")
        print()
        print("Distribution summary:")
        dist_counts = {}
        for r in results:
            dist = r['distribution']
            dist_counts[dist] = dist_counts.get(dist, 0) + 1
        for dist, count in sorted(dist_counts.items()):
            print(f"  {dist}: {count}")
        print()
        print(f"CV used: {cv} ({cv*100:.0f}%)")
        print(f"For lognormal distributions: σ = {np.sqrt(np.log(1 + cv**2)):.3f}")
    else:
        print("No priors generated")
        sys.exit(1)


if __name__ == "__main__":
    main()
