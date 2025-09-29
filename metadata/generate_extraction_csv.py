#!/usr/bin/env python3
"""
Generate extraction CSV for LLM parameter extraction workflow.

This is the main interface script for generating extraction_input.csv after
making model changes. It performs two steps:
1. Export model definitions from SimBiology to YAML
2. Generate extraction CSV with full model context

Usage:
    python metadata/generate_extraction_csv.py <project_repo> <model_script> -o <output_dir>

Example:
    python metadata/generate_extraction_csv.py . core/base/immune_oncology_model_core.m -o output/

Output:
    - YAML definitions: <output_dir>/definitions/parameter_definitions/*.yaml
    - Extraction CSV: <output_dir>/extraction_input.csv
"""

import sys
import json
import yaml
from pathlib import Path
import pandas as pd
import argparse

# Add metadata directory to path for imports
sys.path.insert(0, str(Path(__file__).parent))

from export_model_definitions import ModelDefinitionExporter


def generate_extraction_csv(yaml_defs_dir: Path, output_csv: Path):
    """
    Generate extraction CSV from parameter definition YAMLs.

    Args:
        yaml_defs_dir: Directory containing parameter_definitions/*.yaml files
        output_csv: Output path for extraction_input.csv
    """
    defs_dir = yaml_defs_dir / "parameter_definitions"

    if not defs_dir.exists():
        raise FileNotFoundError(f"Parameter definitions directory not found: {defs_dir}")

    # Collect parameter data
    csv_data = []
    for yaml_file in sorted(defs_dir.glob("*.yaml")):
        with open(yaml_file) as f:
            data = yaml.safe_load(f)

        param_def = data["parameter_definition"]
        param_name = param_def["name"]

        # Extract hash from filename (format: name_hash.yaml)
        filename_parts = yaml_file.stem.split("_")
        param_hash = filename_parts[-1]

        # Get model context as JSON string for CSV
        model_context = param_def.get("model_context", {})
        model_context_json = json.dumps(model_context, separators=(',', ':'))

        csv_data.append({
            "cancer_type": "CORE",  # Can be overridden per project
            "parameter_name": param_name,
            "definition_hash": param_hash,
            "parameter_units": param_def.get("units", ""),
            "parameter_description": param_def.get("description", ""),
            "model_context": model_context_json
        })

    # Create DataFrame and save
    df = pd.DataFrame(csv_data)
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output_csv, index=False)

    return df


def main():
    """Main interface for extraction CSV generation."""
    parser = argparse.ArgumentParser(
        description="Generate extraction CSV for LLM parameter extraction workflow",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Generate for core model
  python metadata/generate_extraction_csv.py . core/base/immune_oncology_model_core.m -o output/

  # Generate for project model
  python metadata/generate_extraction_csv.py ~/qspio-pdac model/PKPD_nivo_ipi.m -o extraction/
        """
    )

    parser.add_argument("project_repo", help="Path to project repository")
    parser.add_argument("model_script", help="Model script path (relative to project repo)")
    parser.add_argument("-o", "--output", required=True,
                       help="Output directory for definitions and CSV")
    parser.add_argument("--cancer-type", default="CORE",
                       help="Cancer type identifier (default: CORE)")

    args = parser.parse_args()

    output_path = Path(args.output)

    print("=" * 70)
    print("EXTRACTION CSV GENERATION")
    print("=" * 70)
    print(f"Project:      {args.project_repo}")
    print(f"Model:        {args.model_script}")
    print(f"Output:       {output_path}")
    print(f"Cancer type:  {args.cancer_type}")
    print()

    # Step 1: Export model definitions to YAML
    print("Step 1: Exporting model definitions from SimBiology...")
    print("-" * 70)

    exporter = ModelDefinitionExporter(args.project_repo, args.model_script)
    param_defs = exporter.export_definitions(str(output_path / "definitions"))

    print(f"✅ Exported {len(param_defs)} parameter definitions")
    print()

    # Step 2: Generate extraction CSV
    print("Step 2: Generating extraction CSV...")
    print("-" * 70)

    csv_path = output_path / "extraction_input.csv"
    df = generate_extraction_csv(output_path / "definitions", csv_path)

    # Override cancer_type if specified
    if args.cancer_type != "CORE":
        df["cancer_type"] = args.cancer_type
        df.to_csv(csv_path, index=False)

    print(f"✅ Generated extraction CSV: {csv_path}")
    print(f"   - {len(df)} parameters")
    print(f"   - Columns: {', '.join(df.columns)}")
    print()

    # Summary
    print("=" * 70)
    print("SUCCESS")
    print("=" * 70)
    print(f"Output files:")
    print(f"  - YAML definitions: {output_path / 'definitions' / 'parameter_definitions'}/")
    print(f"  - Extraction CSV:   {csv_path}")
    print()
    print("Next steps:")
    print("  1. Review the extraction CSV")
    print("  2. Use it as input to LLM parameter extraction workflow")
    print("  3. Extracted data will be matched by definition_hash")


if __name__ == "__main__":
    main()