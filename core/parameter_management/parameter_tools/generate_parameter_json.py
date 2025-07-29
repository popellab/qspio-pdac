#!/usr/bin/env python3
"""
Generate parameters.json for React browser from YAML parameter files.

Converts all YAML parameter files in parameters/ directory to a single JSON file
for use by the React parameter browser.
"""

import json
import yaml
from pathlib import Path
from typing import Dict, List, Any
import argparse
from datetime import datetime


def load_yaml_safe(filepath: Path) -> Dict[str, Any]:
    """Load YAML file safely with error handling."""
    try:
        with open(filepath, "r", encoding="utf-8") as f:
            return yaml.safe_load(f)
    except Exception as e:
        print(f"Warning: Could not load {filepath}: {e}")
        return {}


def convert_parameter(
    param_name: str, param_data: Dict[str, Any], cancer_type: str, source_file: str
) -> Dict[str, Any]:
    """Convert a single parameter from YAML to JSON format for React app."""

    # Extract basic information
    parameter = {
        "name": param_name,
        "cancer_type": cancer_type,
        "source_file": source_file,
    }

    # Add core parameter fields
    for field in [
        "parameter_units",
        "parameter_definition",
        "mathematical_role",
        "measurement_method",
        "disease_context",
        "data_reliability",
        "extraction_confidence",
        "extraction_date",
        "study_overview",
    ]:
        if field in param_data:
            # Map to React app field names
            if field == "parameter_units":
                parameter["units"] = param_data[field]
            elif field == "parameter_definition":
                parameter["definition"] = param_data[field]
            else:
                parameter[field] = param_data[field]

    # Extract value from results section
    if "results" in param_data and "value" in param_data["results"]:
        parameter["value"] = param_data["results"]["value"]

        # Add all results fields if available
        results = param_data["results"]
        for field in [
            "uncertainty",
            "uncertainty_type",
            "distribution",
            "sample_description",
            "notes_on_extraction",
        ]:
            if field in results:
                parameter[field] = results[field]

    # Extract primary source information
    if "sources" in param_data:
        sources = param_data["sources"]

        # Handle two formats: full source dictionaries vs INCLUDED_SOURCE_KEYS list
        if "INCLUDED_SOURCE_KEYS" in sources:
            # New format with list of source keys
            source_keys = sources["INCLUDED_SOURCE_KEYS"]
            if isinstance(source_keys, list) and source_keys:
                # Use first source key as primary
                parameter["primary_source"] = {
                    "citation": f"Multiple sources: {', '.join(source_keys)}",
                    "doi": "",
                    "figure_or_table": "",
                }
                parameter["source_count"] = len(source_keys)
            else:
                parameter["source_count"] = 1
                parameter["primary_source"] = {
                    "citation": "Unknown",
                    "doi": "",
                    "figure_or_table": "",
                }
        else:
            # Original format with full source dictionaries
            first_source_key = list(sources.keys())[0]
            source_info = sources[first_source_key]

            parameter["primary_source"] = {
                "citation": source_info.get("citation", ""),
                "doi": source_info.get("doi", ""),
                "figure_or_table": source_info.get("figure_or_table", ""),
            }
            parameter["source_count"] = 1  # Each YAML file represents one source
    else:
        parameter["source_count"] = 1
        parameter["primary_source"] = {
            "citation": "Unknown",
            "doi": "",
            "figure_or_table": "",
        }

    # Add key limitations
    if "key_limitations" in param_data:
        parameter["key_limitations"] = param_data["key_limitations"]

    # Set last updated and extraction date
    extraction_date = param_data.get("extraction_date", "unknown")
    parameter["last_updated"] = extraction_date
    parameter["extraction_date"] = extraction_date

    return parameter


def scan_parameters_directory(base_dir: Path) -> List[Dict[str, Any]]:
    """Scan parameters directory and convert all YAML files to parameter objects."""
    parameters = []

    # Scan base and cancer-specific directories
    for cancer_dir in ["base", "PDAC"]:  # Add more cancer types as needed
        cancer_path = base_dir / cancer_dir

        if not cancer_path.exists():
            continue

        print(f"Scanning {cancer_path}...")

        # Each parameter has its own subdirectory
        for param_dir in cancer_path.iterdir():
            if not param_dir.is_dir():
                continue

            param_name = param_dir.name
            print(f"  Processing parameter: {param_name}")

            # Find all YAML files in parameter directory
            yaml_files = list(param_dir.glob("*.yaml"))
            if not yaml_files:
                print(f"    Warning: No YAML files found in {param_dir}")
                continue

            # Process each source file
            for yaml_file in yaml_files:
                print(f"    Processing source: {yaml_file.name}")
                param_data = load_yaml_safe(yaml_file)

                if param_data:
                    parameter = convert_parameter(
                        param_name=param_name,
                        param_data=param_data,
                        cancer_type=cancer_dir,
                        source_file=yaml_file.name,
                    )
                    parameters.append(parameter)

    return parameters


def merge_duplicate_parameters(
    parameters: List[Dict[str, Any]]
) -> List[Dict[str, Any]]:
    """Merge parameters with same name, keeping highest reliability source."""

    param_groups = {}

    # Group by parameter name
    for param in parameters:
        name = param["name"]
        if name not in param_groups:
            param_groups[name] = []
        param_groups[name].append(param)

    merged_parameters = []

    for param_name, param_list in param_groups.items():
        if len(param_list) == 1:
            # Single source, use as-is
            merged_parameters.append(param_list[0])
        else:
            # Multiple sources, pick best one and update source_count
            reliability_order = {"HIGH": 3, "MEDIUM": 2, "LOW": 1}

            # Sort by reliability, then by cancer type (PDAC > base), then by date
            def sort_key(p):
                rel_score = reliability_order.get(p.get("data_reliability", "LOW"), 0)
                cancer_score = 1 if p.get("cancer_type") == "PDAC" else 0
                date_str = p.get("last_updated", "1900-01-01")
                return (rel_score, cancer_score, date_str)

            best_param = sorted(param_list, key=sort_key, reverse=True)[0]
            best_param["source_count"] = 1  # Each parameter has one primary source

            # List all available sources
            best_param["available_sources"] = [
                f"{p['cancer_type']}/{p['source_file']}" for p in param_list
            ]

            merged_parameters.append(best_param)

    return merged_parameters


def generate_parameter_json(output_file: Path, base_dir: Path = None):
    """Main function to generate parameters.json file."""

    if base_dir is None:
        # Default to parameters directory relative to script location
        script_dir = Path(__file__).parent
        base_dir = script_dir.parent / "parameters"

    print(f"Scanning parameters in: {base_dir}")

    if not base_dir.exists():
        raise FileNotFoundError(f"Parameters directory not found: {base_dir}")

    # Scan and convert parameters
    parameters = scan_parameters_directory(base_dir)
    print(f"Found {len(parameters)} parameter entries")

    # Merge duplicates
    merged_parameters = merge_duplicate_parameters(parameters)
    print(f"Merged to {len(merged_parameters)} unique parameters")

    # Add metadata
    output_data = {
        "metadata": {
            "generated_at": datetime.now().isoformat(),
            "total_parameters": len(merged_parameters),
            "source_directory": str(base_dir),
            "generator_version": "1.0.0",
        },
        "parameters": merged_parameters,
    }

    # Write JSON file
    output_file.parent.mkdir(parents=True, exist_ok=True)
    with open(output_file, "w", encoding="utf-8") as f:
        json.dump(output_data, f, indent=2, ensure_ascii=False)

    print(f"Generated {output_file}")
    print(f"  {len(merged_parameters)} parameters")
    print(
        f"  {sum(1 for p in merged_parameters if p.get('data_reliability') == 'HIGH')} HIGH reliability"
    )
    print(
        f"  {sum(1 for p in merged_parameters if p.get('data_reliability') == 'MEDIUM')} MEDIUM reliability"
    )
    print(
        f"  {sum(1 for p in merged_parameters if p.get('data_reliability') == 'LOW')} LOW reliability"
    )


def main():
    parser = argparse.ArgumentParser(
        description="Generate parameters.json from YAML files"
    )
    parser.add_argument(
        "--output",
        "-o",
        type=Path,
        default=Path("parameter-browser/public/parameters.json"),
        help="Output JSON file path",
    )
    parser.add_argument(
        "--parameters-dir",
        "-p",
        type=Path,
        default=None,
        help="Parameters directory path (default: ../parameters)",
    )

    args = parser.parse_args()

    try:
        generate_parameter_json(args.output, args.parameters_dir)
        print("✅ Successfully generated parameters.json")
    except Exception as e:
        print(f"❌ Error: {e}")
        return 1

    return 0


if __name__ == "__main__":
    exit(main())
