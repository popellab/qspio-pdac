#!/usr/bin/env python3
"""
Generate extraction CSV for LLM parameter extraction workflow.

This is the main interface script for generating extraction_input.csv after
making model changes. It supports:
1. Export model definitions from SimBiology
2. Compare with qsp-metadata-storage to identify parameter status
3. Filter parameters by status (new, changed, missing extraction)
4. Interactive selection of parameters to extract
5. Generate extraction CSV with full model context

Usage:
    python metadata/generate_extraction_csv.py <cancer_type> <model_script> -o <output_dir> [options]

Example:
    python metadata/generate_extraction_csv.py PDAC projects/pdac_2025/immune_oncology_model_PDAC.m \\
        -o ../qsp-llm-workflows/batch_jobs/input_data/ --filter-file scratch/pdac_module_params.txt --all

Output:
    - Extraction CSV: <output_dir>/<cancer_type>_extraction_input_<hash>.csv
"""

import sys
import json
import hashlib
from pathlib import Path
from typing import Dict, Set, List, Any
import pandas as pd
import argparse

# Add metadata directory to path for imports
sys.path.insert(0, str(Path(__file__).parent))

from export_model_definitions import ModelDefinitionExporter
from storage_query import ParameterStorage
from interactive_select import select_parameters_interactive


def generate_extraction_csv(param_definitions: dict):
    """
    Generate extraction CSV from parameter definitions.

    Args:
        param_definitions: Dict mapping parameter name -> {definition, hash, filename}

    Returns:
        Tuple of (DataFrame, content_hash)
    """
    # Collect parameter data and definition hashes
    csv_data = []
    definition_hashes = []

    for param_name, info in param_definitions.items():
        param_def = info["definition"]["parameter_definition"]
        param_hash = info["hash"]
        definition_hashes.append(param_hash)

        # Get model context as JSON string for CSV
        model_context = param_def.get("model_context", {})
        model_context_json = json.dumps(model_context, separators=(',', ':'))

        csv_data.append({
            "cancer_type": "CORE",  # Will be overridden per project
            "parameter_name": param_name,
            "definition_hash": param_hash,
            "parameter_units": param_def.get("units", ""),
            "parameter_description": param_def.get("description", ""),
            "model_context": model_context_json
        })

    # Create DataFrame
    df = pd.DataFrame(csv_data)

    # Compute hash of all definition hashes combined
    combined_hash_input = "".join(sorted(definition_hashes))
    content_hash = hashlib.sha256(combined_hash_input.encode()).hexdigest()[:8]

    return df, content_hash


def load_parameter_scope(params_str: str = None,
                         filter_file: Path = None) -> Set[str]:
    """
    Load parameter names from --params or --filter-file.

    Args:
        params_str: Comma-separated parameter names
        filter_file: Path to file with one parameter name per line

    Returns:
        Set of parameter names
    """
    if filter_file:
        with open(filter_file) as f:
            return {line.strip() for line in f if line.strip()}
    elif params_str:
        return {p.strip() for p in params_str.split(",")}
    return set()


def filter_by_scope(param_defs: Dict[str, Any], scope: Set[str]) -> Dict[str, Any]:
    """
    Filter parameter definitions to only those in scope.

    Args:
        param_defs: Dict mapping parameter name -> definition info
        scope: Set of parameter names to keep

    Returns:
        Filtered parameter definitions dict
    """
    filtered = {k: v for k, v in param_defs.items() if k in scope}

    # Log which scoped parameters were found vs. not found
    found = set(filtered.keys())
    not_found = scope - found

    if not_found:
        print(f"⚠ Warning: {len(not_found)} scoped parameters not found in model:")
        for param in sorted(not_found):
            print(f"    - {param}")
        print()

    return filtered


def apply_status_filters(categories: Dict[str, List], flags: Dict[str, bool]) -> List[Dict]:
    """
    Apply status filter flags to get candidate list.

    Args:
        categories: Categories dict from ParameterStorage.categorize_parameters()
        flags: Dict with keys: "new", "changed", "missing", "all"

    Returns:
        List of candidate parameter entries
    """
    if flags["all"]:
        statuses = ["new", "changed", "missing", "current"]
    else:
        statuses = [s for s in ["new", "changed", "missing"] if flags[s]]

    return [item for status in statuses for item in categories[status]]


def main():
    """Main interface for extraction CSV generation."""
    parser = argparse.ArgumentParser(
        description="Generate extraction CSV for LLM parameter extraction workflow",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Generate for all new and changed parameters with interactive selection
  python metadata/generate_extraction_csv.py PDAC projects/pdac_2025/immune_oncology_model_PDAC.m \\
    -o ../qsp-llm-workflows/batch_jobs/input_data/ --new --changed --select

  # Generate for specific parameter list (non-interactive)
  python metadata/generate_extraction_csv.py PDAC projects/pdac_2025/immune_oncology_model_PDAC.m \\
    -o ../qsp-llm-workflows/batch_jobs/input_data/ --filter-file scratch/pdac_module_params.txt --all

  # Generate for all parameters
  python metadata/generate_extraction_csv.py core core/base/immune_oncology_model_core.m \\
    -o ../qsp-llm-workflows/batch_jobs/input_data/ --all
        """
    )

    # Required arguments
    parser.add_argument("cancer_type", help="Cancer type identifier (e.g., core, pdac, nsclc)")
    parser.add_argument("model_script", help="Model script path (relative to current directory)")
    parser.add_argument("-o", "--output", required=True,
                       help="Output directory for extraction CSV")

    # Parameter scoping
    parser.add_argument("--params", help="Comma-separated parameter names to include")
    parser.add_argument("--filter-file", type=Path,
                       help="File with parameter names (one per line) to scope extraction")

    # Status filters (at least one required)
    parser.add_argument("--new", action="store_true",
                       help="Include new parameters (not in storage)")
    parser.add_argument("--changed", action="store_true",
                       help="Include parameters with changed context")
    parser.add_argument("--missing-extraction", action="store_true",
                       help="Include parameters with only legacy file")
    parser.add_argument("--all", action="store_true",
                       help="Include all parameters (no status filtering)")

    # Storage location and type
    parser.add_argument("--storage-repo", type=Path, default="../qsp-metadata-storage",
                       help="Path to qsp-metadata-storage repository (default: ../qsp-metadata-storage)")
    parser.add_argument("--estimate-type", required=True, choices=["parameter_estimates", "quick_estimates"],
                       help="Type of estimates to check in storage (required)")

    # Interactive selection
    parser.add_argument("--select", action="store_true",
                       help="Enable interactive parameter selection")

    # Debug output
    parser.add_argument("--debug", action="store_true",
                       help="Enable debug output (includes species descriptions)")

    args = parser.parse_args()

    # Validate: at least one filter required
    if not (args.new or args.changed or args.missing_extraction or args.all):
        parser.error("At least one filter required: --new, --changed, --missing-extraction, or --all")

    output_path = Path(args.output)

    print("=" * 70)
    print("EXTRACTION CSV GENERATION")
    print("=" * 70)
    print(f"Cancer type:  {args.cancer_type}")
    print(f"Model:        {args.model_script}")
    print(f"Output:       {output_path}")
    print()

    # Step 1: Export model definitions from SimBiology
    print("Step 1: Exporting model definitions from SimBiology...")
    print("-" * 70)

    exporter = ModelDefinitionExporter(".", args.model_script)
    param_defs = exporter.export_definitions()

    print(f"✓ Exported {len(param_defs)} parameters from model")
    print()

    # Step 2: Apply parameter scope (if specified)
    if args.params or args.filter_file:
        print("Step 2: Applying parameter scope...")
        print("-" * 70)

        scope = load_parameter_scope(args.params, args.filter_file)
        param_defs = filter_by_scope(param_defs, scope)

        print(f"✓ Scoped to {len(param_defs)} parameters")
        print()

        step_num = 3
    else:
        step_num = 2

    # Step 3 (or 2): Query storage and categorize
    print(f"Step {step_num}: Checking storage ({args.storage_repo}/{args.estimate_type})...")
    print("-" * 70)

    try:
        storage = ParameterStorage(args.storage_repo, args.estimate_type)
        categories = storage.categorize_parameters(param_defs)

        print(f"  New: {len(categories['new'])}")
        print(f"  Changed context: {len(categories['changed'])}")
        print(f"  Missing extraction: {len(categories['missing'])}")
        print(f"  Current: {len(categories['current'])}")
        print()

        step_num += 1

        # Step 4 (or 3): Apply status filters
        print(f"Step {step_num}: Applying status filters...")
        print("-" * 70)

        filter_flags = {
            "new": args.new,
            "changed": args.changed,
            "missing": args.missing_extraction,
            "all": args.all
        }
        candidates = apply_status_filters(categories, filter_flags)

        print(f"✓ Found {len(candidates)} candidates")
        print()

        if not candidates:
            print("No candidates match filters. Exiting.")
            return

        step_num += 1

        # Step 5 (or 4): Interactive selection (if requested)
        if args.select:
            print(f"Step {step_num}: Interactive selection...")
            print("-" * 70)
            print()

            selected = select_parameters_interactive(candidates)

            if not selected:
                print("\nNo parameters selected. Exiting.")
                return

            print()
            step_num += 1
        else:
            selected = candidates

    except FileNotFoundError as e:
        print(f"Error: {e}")
        print("\nStorage check failed. Cannot proceed with status filtering.")
        return

    # Final step: Generate CSV from selected parameters
    print(f"Step {step_num}: Generating extraction CSV...")
    print("-" * 70)

    # Build param_defs dict from selected entries
    selected_defs = {p["name"]: p["info"] for p in selected}

    # Print parameter descriptions and context (debug mode only)
    if args.debug:
        print("\nParameter descriptions and model context:")
        print("=" * 70)
        for param_name, info in selected_defs.items():
            param_def = info["definition"]["parameter_definition"]
            description = param_def.get("description", "")
            model_context = param_def.get("model_context", {})

            print(f"\n{param_name}:")
            print(f"  Description: {description}")

            # Print derived from parameters
            derived_from_context = model_context.get("derived_from_context", [])
            if derived_from_context:
                print("  Derived from:")
                for param in derived_from_context:
                    param_desc = param.get("description", "")
                    print(f"    - {param['name']}: {param_desc}")

            # Print other parameters from reactions/rules
            reactions_and_rules = model_context.get("reactions_and_rules", [])
            other_params_set = set()
            other_species_set = set()

            for context in reactions_and_rules:
                for param in context.get("other_parameters", []):
                    other_params_set.add((param["name"], param.get("description", "")))
                for species in context.get("other_species", []):
                    other_species_set.add((species["name"], species.get("description", "")))

            if other_params_set:
                print("  Related parameters:")
                for name, desc in sorted(other_params_set):
                    print(f"    - {name}: {desc}")

            if other_species_set:
                print("  Related species:")
                for name, desc in sorted(other_species_set):
                    print(f"    - {name}: {desc}")

        print("\n" + "=" * 70)
        print()

    df, content_hash = generate_extraction_csv(selected_defs)
    df["cancer_type"] = args.cancer_type.upper()

    # Create final filename with cancer type and hash
    csv_filename = f"{args.cancer_type.lower()}_extraction_input_{content_hash}.csv"
    csv_path = output_path / csv_filename
    output_path.mkdir(parents=True, exist_ok=True)
    df.to_csv(csv_path, index=False)

    print(f"✓ Generated extraction CSV: {csv_path.name}")
    print()

    # Summary
    print("=" * 70)
    print("SUCCESS")
    print("=" * 70)
    print(f"Output file: {csv_path}")
    print(f"Parameters: {len(selected)}")
    print(f"Cancer type: {args.cancer_type.upper()}")
    print(f"Content hash: {content_hash}")
    print()
    print("Next steps:")
    print("  1. Review the extraction CSV")
    if args.estimate_type == "parameter_estimates":
        print("  2. Run the LLM parameter extraction workflow:")
        print()
        print("     cd ../qsp-llm-workflows")
        print(f"     python scripts/prepare/create_parameter_batch.py batch_jobs/input_data/{csv_path.name}")
        print()
        print("  3. Extracted data will be matched by definition_hash")
    else:  # quick_estimates
        print("  2. Run the LLM quick estimate workflow:")
        print()
        print("     cd ../qsp-llm-workflows")
        print(f"     python scripts/prepare/create_quick_estimate_batch.py batch_jobs/input_data/{csv_path.name}")
        print()
        print("  3. Extracted data will be matched by definition_hash")


if __name__ == "__main__":
    main()
