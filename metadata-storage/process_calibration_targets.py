#!/usr/bin/env python3
"""Process YAML calibration targets into a test statistics CSV file.

This script reads all YAML files in metadata-storage/calibration_targets/
and converts them into a CSV format compatible with the SBI workflow.
"""

import csv
import sys
import textwrap
from pathlib import Path
import yaml


def indent_measurement_code(code, indent_level=1):
    """Indent measurement code for nesting inside wrapper function.

    Args:
        code: Python code string to indent
        indent_level: Number of indentation levels (4 spaces each)

    Returns:
        Indented code string
    """
    indent = '    ' * indent_level
    lines = code.split('\n')
    # Only indent non-empty lines
    return '\n'.join(indent + line if line.strip() else '' for line in lines)


def parse_yaml_to_csv_row(yaml_path):
    """Parse a single calibration target YAML and return CSV row dict."""
    with open(yaml_path, 'r') as f:
        data = yaml.safe_load(f)

    # Extract calibration target estimates
    estimates = data.get('calibration_target_estimates', {})
    median = estimates.get('median', '')
    iqr = estimates.get('iqr', '')
    units = estimates.get('units', '')

    # Extract test statistic ID
    test_stat_id = data.get('calibration_target_id', '')

    # Extract measurement species and code
    measurements = data.get('scenario', {}).get('measurements', [])
    if measurements:
        measurement = measurements[0]
        species_list = measurement.get('measurement_species', [])
        required_species = ','.join(species_list)
        measurement_code = measurement.get('measurement_code', '').strip()
        measurement_constants = measurement.get('measurement_constants', [])

        # Wrap measurement function to evaluate at t=0 (diagnosis/resection state)
        # The simulation workflow uses evolve_to_diagnosis, so t=0 represents the
        # diagnosis/resection timepoint where baseline measurements are taken

        # Indent the inner measurement function
        indented_measurement = indent_measurement_code(measurement_code)

        # Build constants dict from YAML (if any)
        constants_repr = repr({c['name']: c['value'] for c in measurement_constants} if measurement_constants else {})

        # Build the wrapper function
        model_output_code = textwrap.dedent(f'''\
def compute_test_statistic(time, species_dict, ureg):
    """Evaluate measurement at t=0 (diagnosis/resection timepoint).

    The simulation uses evolve_to_diagnosis, so t=0 represents diagnosis.
    Baseline measurements (at resection, before treatment) are taken at this timepoint.
    """
    import numpy as np

    # Constants from YAML measurement_constants
    constants = {constants_repr}

    # Inner measurement function (from YAML)
{indented_measurement}

    # Call measurement function to get time series
    result = compute_measurement(time, species_dict, ureg, constants)

    # Extract value at t=0 (diagnosis/resection)
    target_t = 0.0 * ureg.day
    if hasattr(result, 'magnitude'):
        # Pint quantity
        scalar_value = np.interp(target_t.magnitude, time.magnitude, result.magnitude)
        return scalar_value * result.units
    else:
        # Plain numpy array
        return np.interp(target_t.magnitude, time.magnitude, result)
''')
    else:
        required_species = ''
        model_output_code = ''

    # Convert units to pint-style output_unit format
    # Common conversions from literature units to pint format
    unit_mapping = {
        'day': 'day',
        'days': 'day',
        'cells/mm^2': 'cell / millimeter**2',
        'cells/mm^3': 'cell / millimeter**3',
        'pg/mL': 'picogram / milliliter',
        'pg/mg': 'picogram / milligram',
        'dimensionless': 'dimensionless',
        'fraction': 'dimensionless',
        '1/day': '1 / day',
        'cm^3': 'centimeter**3',
    }

    # Try to map the units, or use as-is if not in mapping
    output_unit = unit_mapping.get(units, units)

    return {
        'test_statistic_id': test_stat_id,
        'output_unit': output_unit,
        'median': median,
        'iqr': iqr,
        'units': units,
        'required_species': required_species,
        'model_output_code': model_output_code,
    }


def main():
    """Main entry point."""
    # Find all YAML files
    cal_targets_dir = Path('metadata-storage/calibration_targets')
    yaml_files = sorted(cal_targets_dir.glob('*.yaml')) + sorted(cal_targets_dir.glob('*.yml'))

    if not yaml_files:
        print(f"No YAML files found in {cal_targets_dir}", file=sys.stderr)
        sys.exit(1)

    print(f"Found {len(yaml_files)} YAML files", file=sys.stderr)

    # Parse all YAML files
    rows = []
    for yaml_path in yaml_files:
        try:
            row = parse_yaml_to_csv_row(yaml_path)
            rows.append(row)
            print(f"  ✓ {yaml_path.name}", file=sys.stderr)
        except Exception as e:
            print(f"  ✗ {yaml_path.name}: {e}", file=sys.stderr)

    # Sort by test_statistic_id for consistent output
    rows.sort(key=lambda x: x['test_statistic_id'])

    # Write CSV to file
    fieldnames = ['test_statistic_id', 'output_unit', 'median', 'iqr',
                  'units', 'required_species', 'model_output_code']

    output_file = Path('metadata-storage/calibration_targets_derived.csv')
    with open(output_file, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(f"\n✓ Processed {len(rows)} calibration targets", file=sys.stderr)
    print(f"✓ Written to: {output_file}", file=sys.stderr)


if __name__ == '__main__':
    main()
