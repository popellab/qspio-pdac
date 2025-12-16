#!/usr/bin/env python3
"""Extract test statistics from metadata YAML files to CSV.

Usage:
    python scripts/extract_test_statistics.py                    # Approved stats only
    python scripts/extract_test_statistics.py --include-review   # Include to-review stats
    python scripts/extract_test_statistics.py -o custom.csv      # Custom output path
"""

import argparse
import csv
from pathlib import Path
import yaml


def find_test_statistic_files(metadata_dir: Path, include_review: bool = False) -> list[Path]:
    """Find all test statistic YAML files.

    Args:
        metadata_dir: Path to metadata-storage directory
        include_review: If True, also include files in to-review subdirectories

    Returns:
        List of paths to YAML files
    """
    files = []

    # Approved test statistics
    approved_dir = metadata_dir / "test_statistics"
    if approved_dir.exists():
        files.extend(approved_dir.glob("*.yaml"))

    # To-review test statistics
    if include_review:
        review_dir = metadata_dir / "to-review"
        if review_dir.exists():
            # Search all subdirectories that contain test_statistic in the name
            for subdir in review_dir.iterdir():
                if subdir.is_dir() and "test_statistic" in subdir.name:
                    files.extend(subdir.glob("*.yaml"))

    return sorted(files)


def extract_test_statistic(yaml_path: Path) -> dict | None:
    """Extract key fields from a test statistic YAML file.

    Args:
        yaml_path: Path to YAML file

    Returns:
        Dictionary with extracted fields, or None if parsing fails
    """
    try:
        with open(yaml_path, 'r') as f:
            data = yaml.safe_load(f)

        if data is None:
            return None

        # Extract key fields
        test_stat_id = data.get('test_statistic_id', '')
        cancer_type = data.get('cancer_type', '')

        # Get estimates from test_statistic_estimates section
        estimates = data.get('test_statistic_estimates', {})
        median = estimates.get('median')
        iqr = estimates.get('iqr')
        ci95 = estimates.get('ci95', [None, None])
        units = estimates.get('units', '')

        # Handle ci95 as list
        ci95_low = ci95[0] if ci95 and len(ci95) > 0 else None
        ci95_high = ci95[1] if ci95 and len(ci95) > 1 else None

        # Determine source (approved vs to-review)
        if 'to-review' in str(yaml_path):
            status = 'to-review'
            # Extract review batch from path
            review_batch = yaml_path.parent.name
        else:
            status = 'approved'
            review_batch = ''

        # Get validation confidence if available
        validation = data.get('validation_weights', {})
        overall_confidence = validation.get('overall_confidence', {}).get('value')

        # Get model_output_code and output_unit (top-level fields)
        model_code = data.get('model_output_code', '')
        output_unit = data.get('output_unit', '')

        # Get required_species and derived_species_description from YAML
        required_species = data.get('required_species', [])
        if isinstance(required_species, list):
            required_species = ','.join(required_species)
        derived_species_description = data.get('derived_species_description', '')

        return {
            'test_statistic_id': test_stat_id,
            'cancer_type': cancer_type,
            'output_unit': output_unit,
            'median': median,
            'iqr': iqr,
            'ci95_low': ci95_low,
            'ci95_high': ci95_high,
            'units': units,
            'required_species': required_species,
            'derived_species_description': derived_species_description,
            'model_output_code': model_code,
            'overall_confidence': overall_confidence,
            'status': status,
            'review_batch': review_batch,
            'file': yaml_path.name,
        }

    except Exception as e:
        print(f"Warning: Failed to parse {yaml_path}: {e}")
        return None


def main():
    parser = argparse.ArgumentParser(
        description="Extract test statistics metadata to CSV"
    )
    parser.add_argument(
        '--include-review', '-r',
        action='store_true',
        help='Include test statistics in to-review folders'
    )
    parser.add_argument(
        '--output', '-o',
        type=str,
        default=None,
        help='Output CSV path (default: test_statistics_summary.csv in current dir)'
    )
    parser.add_argument(
        '--metadata-dir', '-d',
        type=str,
        default=None,
        help='Path to metadata-storage directory'
    )

    args = parser.parse_args()

    # Find metadata directory
    if args.metadata_dir:
        metadata_dir = Path(args.metadata_dir)
    else:
        # Try to find it relative to script location
        script_dir = Path(__file__).parent
        repo_root = script_dir.parent
        metadata_dir = repo_root / "metadata-storage"

        if not metadata_dir.exists():
            # Try current working directory
            metadata_dir = Path.cwd() / "metadata-storage"

    if not metadata_dir.exists():
        print(f"Error: metadata-storage directory not found at {metadata_dir}")
        return 1

    # Set output path
    if args.output:
        output_path = Path(args.output)
    else:
        output_path = Path.cwd() / "test_statistics_summary.csv"

    # Find all YAML files
    yaml_files = find_test_statistic_files(metadata_dir, args.include_review)

    if not yaml_files:
        print("No test statistic files found")
        return 1

    print(f"Found {len(yaml_files)} test statistic file(s)")

    # Extract data from each file
    records = []
    for yaml_path in yaml_files:
        record = extract_test_statistic(yaml_path)
        if record:
            records.append(record)

    if not records:
        print("No valid records extracted")
        return 1

    # Sort by status (approved first) then by test_statistic_id
    records.sort(key=lambda x: (x['status'] != 'approved', x['test_statistic_id']))

    # Write to CSV
    fieldnames = [
        'test_statistic_id', 'output_unit', 'median', 'iqr', 'units', 'required_species',
        'model_output_code'
    ]

    with open(output_path, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(records)

    print(f"Wrote {len(records)} records to {output_path}")

    # Print summary
    approved = sum(1 for r in records if r['status'] == 'approved')
    review = sum(1 for r in records if r['status'] == 'to-review')
    print(f"  Approved: {approved}")
    if args.include_review:
        print(f"  To-review: {review}")

    return 0


if __name__ == '__main__':
    exit(main())
