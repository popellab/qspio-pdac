#!/usr/bin/env python3
"""
Generate complete test statistic input CSV from LLM-generated partial CSV.

This script takes a partial CSV (with test_statistic_id, required_species, derived_species_description)
from an LLM and auto-fills the remaining fields by loading:
- model_context from metadata/model_context.txt
- scenario_context from scenarios/{scenario_id}.yaml
- context_hash (auto-generated from model + scenario)

Usage:
    python metadata/generate_test_statistic_csv.py <partial_csv> <scenario_id> -o <output_dir>

Example:
    python metadata/generate_test_statistic_csv.py scratch/partial_test_statistics.csv baseline_no_treatment

Output:
    Complete test statistic input CSV ready for batch creation
"""

import argparse
import hashlib
import sys
from pathlib import Path
import pandas as pd
import yaml


def load_model_context(metadata_dir: Path) -> str:
    """Load model context from model_context.txt."""
    model_context_file = metadata_dir / "model_context.txt"

    if not model_context_file.exists():
        raise FileNotFoundError(f"Model context file not found: {model_context_file}")

    with open(model_context_file, 'r', encoding='utf-8') as f:
        return f.read().strip()


def load_scenario(scenarios_dir: Path, scenario_id: str) -> dict:
    """Load scenario from YAML file."""
    scenario_file = scenarios_dir / f"{scenario_id}.yaml"

    if not scenario_file.exists():
        raise FileNotFoundError(f"Scenario file not found: {scenario_file}")

    with open(scenario_file, 'r', encoding='utf-8') as f:
        return yaml.safe_load(f)


def generate_context_hash(model_context: str, scenario_context: str) -> str:
    """Generate context hash from model + scenario context."""
    context_str = f"{model_context}_{scenario_context}"
    return hashlib.md5(context_str.encode()).hexdigest()[:8]


def main():
    parser = argparse.ArgumentParser(
        description="Generate complete test statistic CSV from LLM partial CSV",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__
    )

    parser.add_argument(
        "partial_csv",
        type=Path,
        help="Partial CSV from LLM with test_statistic_id, required_species, derived_species_description"
    )

    parser.add_argument(
        "scenario_id",
        type=str,
        help="Scenario ID (e.g., gvax_entinostat_combo, gvax_monotherapy, nivolumab_monotherapy)"
    )

    parser.add_argument(
        "-o", "--output",
        type=Path,
        default=None,
        help="Output directory for complete CSV (default: ../qsp-llm-workflows/batch_jobs/input_data/)"
    )

    args = parser.parse_args()

    # Determine paths
    script_dir = Path(__file__).parent
    project_dir = script_dir.parent
    metadata_dir = project_dir / "metadata"
    scenarios_dir = project_dir / "projects" / "pdac_2025" / "scenarios"

    # Set default output directory if not specified
    if args.output is None:
        args.output = project_dir.parent / "qsp-llm-workflows" / "batch_jobs" / "input_data"

    # Validate input file
    if not args.partial_csv.exists():
        print(f"Error: Partial CSV not found: {args.partial_csv}")
        sys.exit(1)

    # Load partial CSV
    print(f"Loading partial CSV: {args.partial_csv}")
    try:
        df = pd.read_csv(args.partial_csv)
    except Exception as e:
        print(f"Error reading CSV: {e}")
        sys.exit(1)

    # Validate required columns
    required_columns = ['test_statistic_id', 'required_species', 'derived_species_description']
    missing_columns = [col for col in required_columns if col not in df.columns]
    if missing_columns:
        print(f"Error: Missing required columns: {missing_columns}")
        print(f"Expected columns: {required_columns}")
        sys.exit(1)

    # Load model context
    print(f"Loading model context from: {metadata_dir / 'model_context.txt'}")
    try:
        model_context = load_model_context(metadata_dir)
    except FileNotFoundError as e:
        print(f"Error: {e}")
        sys.exit(1)

    # Load scenario
    print(f"Loading scenario: {args.scenario_id}")
    try:
        scenario = load_scenario(scenarios_dir, args.scenario_id)
    except FileNotFoundError as e:
        print(f"Error: {e}")
        print(f"\nAvailable scenarios:")
        for scenario_file in sorted(scenarios_dir.glob("*.yaml")):
            if scenario_file.name != "README.md":
                print(f"  - {scenario_file.stem}")
        sys.exit(1)

    scenario_context = scenario['scenario_context'].strip()
    cancer_type = scenario.get('indication', 'unknown')

    # Generate context hash
    context_hash = generate_context_hash(model_context, scenario_context)
    print(f"Generated context hash: {context_hash}")

    # Add auto-generated columns
    df['cancer_type'] = cancer_type
    df['model_context'] = model_context
    df['scenario_context'] = scenario_context
    df['context_hash'] = context_hash

    # Reorder columns to match expected format
    column_order = [
        'test_statistic_id',
        'cancer_type',
        'model_context',
        'scenario_context',
        'required_species',
        'derived_species_description',
        'context_hash'
    ]
    df = df[column_order]

    # Generate output filename
    args.output.mkdir(parents=True, exist_ok=True)
    output_file = args.output / f"test_statistic_input_{args.scenario_id}_{context_hash}.csv"

    # Save complete CSV
    df.to_csv(output_file, index=False)
    print(f"\n✓ Complete test statistic CSV saved: {output_file}")
    print(f"  - {len(df)} test statistics")
    print(f"  - Scenario: {args.scenario_id}")
    print(f"  - Context hash: {context_hash}")
    print(f"\nNext steps:")
    print(f"  1. Review the CSV: {output_file}")
    print(f"  2. Create batch: python scripts/create_test_statistic_batch.py {output_file}")
    print(f"  3. Upload batch: python scripts/upload_batch.py batch_jobs/test_statistic_requests.jsonl")


if __name__ == "__main__":
    main()
