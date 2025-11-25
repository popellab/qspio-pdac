#!/usr/bin/env python3
"""
Add appropriate lower and upper bounds to prior CSV files.

For log-normal distributions, bounds are set to capture ~99.9% of probability mass
while applying biological/physical constraints.
"""

import pandas as pd
import numpy as np
from pathlib import Path

def calculate_lognormal_bounds(mu, sigma, param_type):
    """
    Calculate reasonable bounds for a log-normal distribution.

    Uses ±4 sigma in log-space (captures ~99.99%) with type-specific constraints.
    """
    # Calculate statistical bounds (99.99% coverage)
    lower = np.exp(mu - 4 * sigma)
    upper = np.exp(mu + 4 * sigma)

    # Apply type-specific constraints (check most specific first!)
    # Check secretion rates BEFORE general rates
    if 'sec' in param_type or '_sec' in param_type:
        # Secretion rates: extremely small (molecules per cell per day)
        lower = max(lower, 1e-20)
        upper = min(upper, 1e-3)
    elif ('cell' in param_type and 'day' in param_type) or 'rec' in param_type or 'recruit' in param_type or 'encounter' in param_type:
        # Recruitment/encounter rates with cell counts: can be very large
        # Units like cell/(milliliter*day)
        lower = max(lower, 1e-3)
        upper = min(upper, 1e10)
    elif 'cell' in param_type and ('milliliter' in param_type or 'liter' in param_type):
        # Cell concentrations (cell/milliliter, cell/liter): can be very large
        lower = max(lower, 1.0)
        upper = min(upper, 1e10)
    elif 'rate' in param_type or 'k_' in param_type:
        # General rates (1/day): typically 0.0001 to 100 per day
        lower = max(lower, 1e-6)
        upper = min(upper, 1e2)
    elif 'diameter' in param_type:
        # Tumor diameter (cm): 0.1 cm (1mm) to 10 cm
        lower = max(lower, 0.1)
        upper = min(upper, 10.0)
    elif 'cell' in param_type and 'concentration' not in param_type:
        # Cell counts: at least 1 cell, max 1e10
        lower = max(lower, 1.0)
        upper = min(upper, 1e10)
    elif 'dimensionless' in param_type or 'clone' in param_type:
        # Dimensionless numbers: at least 1, max 10000
        lower = max(lower, 1.0)
        upper = min(upper, 1e4)
    elif 'concentration' in param_type or 'molarity' in param_type:
        # Concentrations: very wide range
        lower = max(lower, 1e-12)
        upper = min(upper, 1e6)
    else:
        # General: just prevent extreme values
        lower = max(lower, 1e-12)
        upper = min(upper, 1e12)

    return lower, upper

def add_bounds_to_prior_csv(csv_path):
    """Add lower and upper bounds to a prior CSV file."""
    print(f"\nProcessing: {csv_path}")

    # Read CSV
    df = pd.read_csv(csv_path)

    # Process each parameter
    bounds_added = 0
    for idx, row in df.iterrows():
        # Always recalculate bounds (overwrite mode)

        if row['distribution'] == 'lognormal':
            mu = row['dist_param1']
            sigma = row['dist_param2']
            param_type = f"{row['name']}_{row['units']}"

            lower, upper = calculate_lognormal_bounds(mu, sigma, param_type)

            df.at[idx, 'lower_bound'] = f"{lower:.2e}"
            df.at[idx, 'upper_bound'] = f"{upper:.2e}"
            bounds_added += 1

            print(f"  {row['name']:35s}: [{lower:.2e}, {upper:.2e}]")

    # Save updated CSV
    df.to_csv(csv_path, index=False)
    print(f"✓ Added bounds to {bounds_added} parameters")

    return bounds_added

# Process all prior CSV files
prior_dir = Path('scenarios/priors')
csv_files = list(prior_dir.glob('*.csv'))

print("="*80)
print("ADDING BOUNDS TO PRIOR CSV FILES")
print("="*80)

total_bounds = 0
for csv_file in csv_files:
    total_bounds += add_bounds_to_prior_csv(csv_file)

print(f"\n{'='*80}")
print(f"✓ Complete! Added bounds to {total_bounds} total parameters across {len(csv_files)} files")
print("="*80)
