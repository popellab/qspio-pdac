#!/usr/bin/env python3
"""
Generate complete test statistic input CSV from LLM-generated partial CSV.

This script takes a partial CSV (with test_statistic_id, required_species, derived_species_description)
from an LLM and auto-fills the remaining fields by loading:
- model_context from metadata/model_context.txt
- scenario_context from scenarios/{scenario_id}.yaml
- context_hash (auto-generated from model + scenario)

Usage:
    python metadata/data/generate_test_statistic_csv.py <partial_csv> <scenario_id> -o <output_dir>

Example:
    python metadata/data/generate_test_statistic_csv.py scratch/partial_test_statistics.csv baseline_no_treatment

Output:
    Complete test statistic input CSV ready for batch creation
"""

import argparse
import hashlib
from pathlib import Path
import pandas as pd
import yaml


def _load_text_file(file_path: Path) -> str:
    """Load and return text file contents."""
    if not file_path.exists():
        raise FileNotFoundError(f"File not found: {file_path}")
    return file_path.read_text(encoding='utf-8').strip()


def _load_yaml_safe(file_path: Path) -> dict:
    """Safely load YAML file with error handling."""
    if not file_path.exists():
        raise FileNotFoundError(f"File not found: {file_path}")
    with open(file_path, 'r', encoding='utf-8') as f:
        return yaml.safe_load(f)


def generate_context_hash(model_context: str, scenario_context: str) -> str:
    """Generate context hash from model + scenario context."""
    context_str = f"{model_context}_{scenario_context}"
    return hashlib.md5(context_str.encode()).hexdigest()[:8]


def main():
    parser = argparse.ArgumentParser(
        description="Generate complete test statistic CSV from LLM partial CSV",
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "partial_csv",
        type=Path,
        help="Partial CSV from LLM with test_statistic_id, required_species, derived_species_description"
    )
    parser.add_argument(
        "scenario_id",
        type=str,
        help="Scenario ID (e.g., gvax_entinostat_combo, gvax_monotherapy)"
    )
    parser.add_argument(
        "-o", "--output",
        type=Path,
        default=None,
        help="Output directory (default: ../qsp-llm-workflows/batch_jobs/input_data/)"
    )
    args = parser.parse_args()

    # Determine paths
    project_dir = Path(__file__).resolve().parent.parent.parent
    metadata_dir = project_dir / "metadata"
    scenarios_dir = project_dir / "projects" / "pdac_2025" / "scenarios"
    output_dir = args.output or project_dir.parent / "qsp-llm-workflows" / "batch_jobs" / "input_data"

    # Load and validate partial CSV
    if not args.partial_csv.exists():
        raise FileNotFoundError(f"Partial CSV not found: {args.partial_csv}")

    df = pd.read_csv(args.partial_csv)

    required_columns = ['test_statistic_id', 'required_species', 'derived_species_description']
    missing_columns = [col for col in required_columns if col not in df.columns]
    if missing_columns:
        raise ValueError(f"Missing required columns: {missing_columns}")

    # Load model context and scenario
    model_context = _load_text_file(metadata_dir / 'model/model_context.txt')

    try:
        scenario = _load_yaml_safe(scenarios_dir / f"{args.scenario_id}.yaml")
    except FileNotFoundError:
        available = [f.stem for f in sorted(scenarios_dir.glob("*.yaml"))]
        raise FileNotFoundError(
            f"Scenario '{args.scenario_id}' not found.\n"
            f"Available scenarios: {', '.join(available)}"
        )

    scenario_context = scenario['scenario_context'].strip()
    cancer_type = scenario.get('indication', 'unknown')
    context_hash = generate_context_hash(model_context, scenario_context)

    # Add auto-generated columns and reorder
    df['cancer_type'] = cancer_type
    df['model_context'] = model_context
    df['scenario_context'] = scenario_context
    df['context_hash'] = context_hash

    df = df[[
        'test_statistic_id',
        'cancer_type',
        'model_context',
        'scenario_context',
        'required_species',
        'derived_species_description',
        'context_hash'
    ]]

    # Save output
    output_dir.mkdir(parents=True, exist_ok=True)
    output_file = output_dir / f"test_statistic_input_{args.scenario_id}_{context_hash}.csv"
    df.to_csv(output_file, index=False)

    print(f"✓ Saved: {output_file}")
    print(f"  {len(df)} test statistics, scenario: {args.scenario_id}, hash: {context_hash}")


if __name__ == "__main__":
    main()
