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


def _clean_r_code(code: str) -> str:
    """Clean R code by removing markdown markers and normalizing whitespace."""
    if not code:
        return ""
    
    # Remove markdown code block markers
    code = code.replace("```r", "").replace("```R", "").replace("```", "")
    
    # Remove leading/trailing whitespace from each line but preserve structure
    lines = code.split('\n')
    cleaned_lines = []
    
    for line in lines:
        # Remove trailing whitespace but keep leading whitespace for indentation
        cleaned_line = line.rstrip()
        cleaned_lines.append(cleaned_line)
    
    # Join back and remove excessive blank lines
    cleaned_code = '\n'.join(cleaned_lines)
    
    # Remove more than 2 consecutive newlines
    import re
    cleaned_code = re.sub(r'\n{3,}', '\n\n', cleaned_code)
    
    return cleaned_code.strip()


def _combine_derivation_codes(location_code: str, scale_code: str) -> str:
    """Combine location and scale derivation codes into single interactive R script."""
    combined_parts = []
    
    if location_code:
        cleaned_location = _clean_r_code(location_code)
        if cleaned_location:
            combined_parts.append("# === LOCATION DERIVATION ===")
            combined_parts.append(cleaned_location)
    
    if scale_code:
        cleaned_scale = _clean_r_code(scale_code) 
        if cleaned_scale:
            if combined_parts:  # Add separator if we already have location code
                combined_parts.append("")
            combined_parts.append("# === SCALE DERIVATION ===")
            combined_parts.append(cleaned_scale)
    
    if combined_parts:
        return '\n'.join(combined_parts)
    
    return ""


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

    # Map new metadata format fields to React app field names
    if "parameter_units" in param_data and param_data["parameter_units"]:
        parameter["units"] = param_data["parameter_units"]
    
    if "parameter_definition" in param_data and param_data["parameter_definition"]:
        parameter["definition"] = param_data["parameter_definition"]
    
    if "mathematical_role" in param_data and param_data["mathematical_role"]:
        parameter["mathematical_role"] = param_data["mathematical_role"]
    
    if "study_context" in param_data and param_data["study_context"]:
        parameter["study_context"] = param_data["study_context"]
    
    if "technical_details" in param_data and param_data["technical_details"]:
        parameter["technical_details"] = param_data["technical_details"]

    # Extract value and uncertainty from parameter_estimates section
    if "parameter_estimates" in param_data and param_data["parameter_estimates"]:
        estimates = param_data["parameter_estimates"]
        
        if "parameter_location_value" in estimates and estimates["parameter_location_value"] is not None:
            parameter["value"] = estimates["parameter_location_value"]
        else:
            parameter["value"] = "not available"
            
        if "parameter_uncertainty_value" in estimates and estimates["parameter_uncertainty_value"] is not None:
            parameter["uncertainty"] = estimates["parameter_uncertainty_value"]
        else:
            parameter["uncertainty"] = "not available"
            
        if "parameter_uncertainty_type" in estimates and estimates["parameter_uncertainty_type"]:
            parameter["uncertainty_type"] = estimates["parameter_uncertainty_type"]
            
        if "data_description" in estimates and estimates["data_description"]:
            parameter["sample_description"] = estimates["data_description"]
            
        if "other_derivation_notes" in estimates and estimates["other_derivation_notes"]:
            parameter["notes_on_extraction"] = estimates["other_derivation_notes"]
            
        # Extract derivation process code (nested inside derivation_process)
        if "derivation_process" in estimates and estimates["derivation_process"]:
            dp = estimates["derivation_process"]
            derivation_process = {}
            
            # Extract data_description and other_derivation_notes
            if "data_description" in dp and dp["data_description"]:
                derivation_process["data_description"] = dp["data_description"]
            
            if "other_derivation_notes" in dp and dp["other_derivation_notes"]:
                derivation_process["other_derivation_notes"] = dp["other_derivation_notes"]
            
            # Check for new consolidated derivation code first
            if "location_and_uncertainty_derivation_code" in dp and dp["location_and_uncertainty_derivation_code"]:
                # Use the new consolidated field directly
                interactive_r_code = _clean_r_code(dp["location_and_uncertainty_derivation_code"])
                if interactive_r_code:
                    derivation_process["interactive_r_code"] = interactive_r_code
            else:
                # Fall back to old separate fields for backward compatibility
                location_code = dp.get("location_derivation_code", "")
                scale_code = dp.get("scale_derivation_code", "")
                
                if location_code or scale_code:
                    # Combine location and scale derivation codes into interactive R code
                    interactive_r_code = _combine_derivation_codes(location_code, scale_code)
                    if interactive_r_code:
                        derivation_process["interactive_r_code"] = interactive_r_code
            
            # Optionally keep original codes for backward compatibility
            # Comment out these lines to have only interactive_r_code in the output
            # if location_code:
            #     derivation_process["location_derivation_code"] = location_code
            # if scale_code:
            #     derivation_process["scale_derivation_code"] = scale_code
                
            if derivation_process:
                parameter["derivation_process"] = derivation_process
                
            # Extract key study limitations from derivation_process
            if "key_study_limitations" in dp and dp["key_study_limitations"]:
                parameter["key_study_limitations"] = dp["key_study_limitations"]
                
        # Also check for key_study_limitations at the parameter_estimates level
        if "key_study_limitations" in estimates and estimates["key_study_limitations"]:
            parameter["key_study_limitations"] = estimates["key_study_limitations"]
    else:
        parameter["value"] = "not available"
        parameter["uncertainty"] = "not available"

    # Extract quality metrics
    if "quality_metrics" in param_data and param_data["quality_metrics"]:
        quality = param_data["quality_metrics"]
        parameter["data_reliability"] = quality.get("overall_quality") or "LOW"
        parameter["extraction_confidence"] = quality.get("relevance_to_target") or "LOW"
    else:
        parameter["data_reliability"] = "LOW"
        parameter["extraction_confidence"] = "LOW"

    # Extract all source information
    if "sources" in param_data and param_data["sources"]:
        sources = param_data["sources"]
        
        if isinstance(sources, dict):
            # Convert all sources to list format
            all_sources = []
            for source_key, source_info in sources.items():
                source_entry = {
                    "key": source_key,
                    "citation": source_info.get("citation", ""),
                    "description": source_info.get("description", ""),
                    "doi": source_info.get("doi_or_url", ""),
                    "figure_or_table": source_info.get("figure_or_table", ""),
                    "text_snippet": source_info.get("text_snippet", "")
                }
                all_sources.append(source_entry)
            
            parameter["sources"] = all_sources
            parameter["source_count"] = len(sources)
            
            # Keep primary_source for backward compatibility
            if all_sources:
                parameter["primary_source"] = {
                    "citation": all_sources[0]["citation"],
                    "doi": all_sources[0]["doi"],
                    "figure_or_table": all_sources[0]["figure_or_table"],
                }
            else:
                parameter["primary_source"] = {
                    "citation": "Unknown",
                    "doi": "",
                    "figure_or_table": "",
                }
        else:
            parameter["source_count"] = 1
            parameter["sources"] = []
            parameter["primary_source"] = {
                "citation": "Unknown",
                "doi": "",
                "figure_or_table": "",
            }
    else:
        parameter["source_count"] = 0
        parameter["sources"] = []
        parameter["primary_source"] = {
            "citation": "Legacy parameter - no source info",
            "doi": "",
            "figure_or_table": "",
        }

    # Note: key_study_limitations are extracted in the parameter_estimates section above
    
    # Also check for key_study_limitations at the root level of param_data
    if "key_study_limitations" in param_data and param_data["key_study_limitations"]:
        parameter["key_study_limitations"] = param_data["key_study_limitations"]

    # Set extraction date - default to current date for legacy files
    parameter["last_updated"] = "2025-01-15"  # Default date for legacy files
    parameter["extraction_date"] = "2025-01-15"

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
