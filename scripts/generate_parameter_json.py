#!/usr/bin/env python3
"""
Generate parameters.json for React browser from YAML parameter files.

Converts all YAML parameter files in parameters/ directory to a single JSON file
for use by the React parameter browser.
"""

import json
import yaml
from pathlib import Path
from typing import Dict, List, Any, Tuple
import argparse
from datetime import datetime
from collections import defaultdict
import numpy as np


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


def extract_study_name(source_file: str) -> str:
    """Extract a display-friendly study name from the source file name."""
    # Remove .yaml extension
    name = source_file.replace('.yaml', '')
    
    # Handle legacy files
    if name == 'legacy':
        return 'Legacy'
    
    # Convert underscores to spaces and capitalize
    # e.g., "erreni_2024" -> "Erreni 2024"
    parts = name.split('_')
    if len(parts) >= 2 and parts[-1].isdigit():
        # Format as "Author YEAR"
        author = ' '.join(word.capitalize() for word in parts[:-1])
        year = parts[-1]
        return f"{author} {year}"
    else:
        # Just capitalize all parts
        return ' '.join(word.capitalize() for word in parts)


def select_primary_study(studies: List[Dict[str, Any]]) -> int:
    """Select the best study based on reliability and recency. Returns index."""
    if not studies:
        return 0
    
    reliability_order = {"HIGH": 3, "MEDIUM": 2, "LOW": 1}
    
    # Find the best study
    best_index = 0
    best_score = (
        reliability_order.get(studies[0].get("data_reliability", "LOW"), 0),
        studies[0].get("extraction_date", "1900-01-01")
    )
    
    for i, study in enumerate(studies[1:], 1):
        score = (
            reliability_order.get(study.get("data_reliability", "LOW"), 0),
            study.get("extraction_date", "1900-01-01")
        )
        if score > best_score:
            best_score = score
            best_index = i
    
    return best_index


def convert_parameter_to_study(
    param_name: str, param_data: Dict[str, Any], cancer_type: str, source_file: str
) -> Dict[str, Any]:
    """Convert a single parameter from YAML to study format."""

    # Extract basic information
    study = {
        "source_file": source_file,
        "study_name": extract_study_name(source_file),
        "study_display_name": extract_study_name(source_file),  # Could be more formal later
    }

    # Map new metadata format fields to study data
    if "parameter_units" in param_data and param_data["parameter_units"]:
        study["units"] = param_data["parameter_units"]
    
    if "parameter_definition" in param_data and param_data["parameter_definition"]:
        study["definition"] = param_data["parameter_definition"]
    
    if "mathematical_role" in param_data and param_data["mathematical_role"]:
        study["mathematical_role"] = param_data["mathematical_role"]
    
    if "study_context" in param_data and param_data["study_context"]:
        study["study_context"] = param_data["study_context"]
    
    if "technical_details" in param_data and param_data["technical_details"]:
        study["technical_details"] = param_data["technical_details"]

    # Extract value and uncertainty from parameter_estimates section
    if "parameter_estimates" in param_data and param_data["parameter_estimates"]:
        estimates = param_data["parameter_estimates"]
        
        if "parameter_location_value" in estimates and estimates["parameter_location_value"] is not None:
            study["value"] = estimates["parameter_location_value"]
        else:
            study["value"] = "not available"
            
        if "parameter_uncertainty_value" in estimates and estimates["parameter_uncertainty_value"] is not None:
            study["uncertainty"] = estimates["parameter_uncertainty_value"]
        else:
            study["uncertainty"] = "not available"
            
        if "parameter_uncertainty_type" in estimates and estimates["parameter_uncertainty_type"]:
            study["uncertainty_type"] = estimates["parameter_uncertainty_type"]
            
        if "data_description" in estimates and estimates["data_description"]:
            study["sample_description"] = estimates["data_description"]
            
        if "other_derivation_notes" in estimates and estimates["other_derivation_notes"]:
            study["notes_on_extraction"] = estimates["other_derivation_notes"]
            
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
                study["derivation_process"] = derivation_process
                
            # Extract key study limitations from derivation_process
            if "key_study_limitations" in dp and dp["key_study_limitations"]:
                study["key_study_limitations"] = dp["key_study_limitations"]
                
        # Also check for key_study_limitations at the parameter_estimates level
        if "key_study_limitations" in estimates and estimates["key_study_limitations"]:
            study["key_study_limitations"] = estimates["key_study_limitations"]
    else:
        study["value"] = "not available"
        study["uncertainty"] = "not available"

    # Extract quality metrics
    if "quality_metrics" in param_data and param_data["quality_metrics"]:
        quality = param_data["quality_metrics"]
        study["data_reliability"] = quality.get("overall_quality") or "LOW"
        study["extraction_confidence"] = quality.get("relevance_to_target") or "LOW"
    else:
        study["data_reliability"] = "LOW"
        study["extraction_confidence"] = "LOW"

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
            
            study["sources"] = all_sources
            study["source_count"] = len(sources)
            
            # Keep primary_source for backward compatibility
            if all_sources:
                study["primary_source"] = {
                    "citation": all_sources[0]["citation"],
                    "doi": all_sources[0]["doi"],
                    "figure_or_table": all_sources[0]["figure_or_table"],
                }
            else:
                study["primary_source"] = {
                    "citation": "Unknown",
                    "doi": "",
                    "figure_or_table": "",
                }
        else:
            study["source_count"] = 1
            study["sources"] = []
            study["primary_source"] = {
                "citation": "Unknown",
                "doi": "",
                "figure_or_table": "",
            }
    else:
        study["source_count"] = 0
        study["sources"] = []
        study["primary_source"] = {
            "citation": "Legacy parameter - no source info",
            "doi": "",
            "figure_or_table": "",
        }

    # Note: key_study_limitations are extracted in the parameter_estimates section above
    
    # Also check for key_study_limitations at the root level of param_data
    if "key_study_limitations" in param_data and param_data["key_study_limitations"]:
        study["key_study_limitations"] = param_data["key_study_limitations"]

    # Set extraction date - default to current date for legacy files
    study["last_updated"] = "2025-01-15"  # Default date for legacy files
    study["extraction_date"] = "2025-01-15"

    return study


def scan_parameters_directory(base_dir: Path) -> Tuple[Dict[Tuple[str, str], List[Dict[str, Any]]], Dict[str, Any]]:
    """Scan parameters directory and return grouped studies by (param_name, cancer_type) and overview data."""
    parameter_groups = defaultdict(list)
    overview_data = {
        "pooled_priors": {},
        "parameter_counts": {"by_cancer_type": {}, "total": 0},
        "metadata_summary": {"pooled_parameters": 0, "single_study_parameters": 0}
    }

    # Scan base and cancer-specific directories
    for cancer_dir in ["base", "PDAC", "TNBC", "CRC", "UM", "NSCLC", "HCC"]:  # Cancer types from Excel data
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

            # Check for prior_metadata.yaml (pooled prior)
            prior_meta_file = param_dir / "prior_metadata.yaml"
            if prior_meta_file.exists():
                print(f"    Found pooled prior metadata: {prior_meta_file.name}")
                try:
                    prior_metadata = load_yaml_safe(prior_meta_file)
                    if prior_metadata:
                        overview_data["pooled_priors"][param_name] = {
                            "cancer_type": cancer_dir,
                            "prior_median": prior_metadata.get("prior_median"),
                            "prior_statistics": prior_metadata.get("prior_statistics", {}),
                            "generation_info": prior_metadata.get("generation_info", {}),
                            "parameter_units": prior_metadata.get("parameter_units", "dimensionless")
                        }
                        overview_data["metadata_summary"]["pooled_parameters"] += 1
                except Exception as e:
                    print(f"    Warning: Could not load prior metadata: {e}")
            
            # Find all YAML files in parameter directory (excluding prior_metadata.yaml)
            yaml_files = [f for f in param_dir.glob("*.yaml") if f.name != "prior_metadata.yaml"]
            if not yaml_files:
                print(f"    Warning: No parameter YAML files found in {param_dir}")
                continue
            else:
                overview_data["metadata_summary"]["single_study_parameters"] += 1

            # Process each source file
            for yaml_file in yaml_files:
                print(f"    Processing source: {yaml_file.name}")
                param_data = load_yaml_safe(yaml_file)

                if param_data:
                    study = convert_parameter_to_study(
                        param_name=param_name,
                        param_data=param_data,
                        cancer_type=cancer_dir,
                        source_file=yaml_file.name,
                    )
                    # Group by (parameter_name, cancer_type)
                    key = (param_name, cancer_dir)
                    parameter_groups[key].append(study)
                    
                    # Update overview counts
                    if cancer_dir not in overview_data["parameter_counts"]["by_cancer_type"]:
                        overview_data["parameter_counts"]["by_cancer_type"][cancer_dir] = 0
                    overview_data["parameter_counts"]["by_cancer_type"][cancer_dir] += 1
                    overview_data["parameter_counts"]["total"] += 1

    return parameter_groups, overview_data


def generate_plot_data_files(base_dir: Path, output_base: Path, rng_seed: int = 123):
    """Generate separate plot data files from individual study samples and weights."""
    plot_data_dir = output_base / "plot-data"
    plot_data_dir.mkdir(parents=True, exist_ok=True)
    
    rng = np.random.default_rng(rng_seed)
    
    # Scan cancer-specific directories for study samples
    for cancer_dir in ["base", "PDAC", "TNBC", "CRC", "UM", "NSCLC", "HCC"]:
        cancer_path = base_dir / cancer_dir
        if not cancer_path.exists():
            continue
            
        cancer_plot_dir = plot_data_dir / cancer_dir
        cancer_plot_dir.mkdir(parents=True, exist_ok=True)
        
        for param_dir in cancer_path.iterdir():
            if not param_dir.is_dir():
                continue
                
            param_name = param_dir.name
            prior_metadata = param_dir / "prior_metadata.yaml"
            
            if not prior_metadata.exists():
                continue
                
            try:
                # Load metadata with study weights
                with open(prior_metadata, 'r') as f:
                    metadata = yaml.safe_load(f)
                
                studies_info = metadata.get('studies', {})
                pooling_config = metadata.get('pooling_config', {})
                target_draws = pooling_config.get('total_target_draws', 200000)
                
                if not studies_info:
                    continue
                
                # Load individual study samples and reconstruct pooled prior
                study_data = {}
                all_samples = []
                
                for study_id, study_info in studies_info.items():
                    study_file = param_dir / study_info['file']
                    if study_file.exists():
                        study_samples = np.load(study_file)['samples']
                        weight = study_info['weight']
                        
                        # Calculate number of samples for this study in pooled prior
                        n_samples = max(1, int(weight * target_draws))
                        selected_indices = rng.choice(len(study_samples), size=n_samples, replace=True)
                        selected_samples = study_samples[selected_indices]
                        
                        all_samples.append(selected_samples)
                        
                        # Subsample for individual study plot data (5k as per plan)
                        n_plot_samples = min(5000, len(study_samples))
                        plot_indices = rng.choice(len(study_samples), size=n_plot_samples, replace=False)
                        
                        study_data[study_id] = {
                            "samples": study_samples[plot_indices].tolist(),
                            "weight": weight,
                            "context_weight": study_info.get('context_weight'),
                            "link_sd": study_info.get('link_sd'),
                            "n_original": len(study_samples)
                        }
                
                if not all_samples:
                    continue
                
                # Create pooled samples
                pooled_samples = np.concatenate(all_samples)
                rng.shuffle(pooled_samples)
                
                # Subsample pooled prior (10k samples as per plan)
                n_plot_samples = min(10000, len(pooled_samples))
                plot_indices = rng.choice(len(pooled_samples), size=n_plot_samples, replace=False)
                plot_samples = pooled_samples[plot_indices].tolist()
                
                # Generate plot data structure
                plot_data = {
                    "parameter": param_name,
                    "cancer_type": cancer_dir,
                    "total_samples": int(len(pooled_samples)),
                    "plot_samples": n_plot_samples,
                    "pooled": plot_samples,
                    "studies": study_data,
                    "summary_stats": {
                        "pooled": metadata.get('pooled_statistics', {})
                    },
                    "metadata": {
                        "parameter_units": metadata.get("parameter_units", "dimensionless"),
                        "generation_info": metadata.get("generation_info", {}),
                        "pooling_config": pooling_config
                    }
                }
                
                # Save plot data file
                plot_file = cancer_plot_dir / f"{param_name}.json"
                with open(plot_file, 'w') as f:
                    json.dump(plot_data, f, indent=2)
                    
                print(f"Generated plot data: {plot_file}")
                
            except Exception as e:
                print(f"Warning: Could not generate plot data for {param_name}/{cancer_dir}: {e}")
                continue


def create_multi_study_parameters(
    parameter_groups: Dict[Tuple[str, str], List[Dict[str, Any]]]
) -> List[Dict[str, Any]]:
    """Convert grouped studies into multi-study parameter format."""
    parameters = []
    
    for (param_name, cancer_type), studies in parameter_groups.items():
        # Select primary study
        primary_index = select_primary_study(studies)
        primary_study = studies[primary_index]
        
        # Create parameter with studies array
        parameter = {
            "name": param_name,
            "cancer_type": cancer_type,
            "studies": studies,
            "study_count": len(studies),
            "primary_study_index": primary_index,
            
            # Populate top-level fields from primary study for backward compatibility
            "value": primary_study.get("value", "not available"),
            "units": primary_study.get("units", ""),
            "definition": primary_study.get("definition", ""),
            "mathematical_role": primary_study.get("mathematical_role", ""),
            "study_context": primary_study.get("study_context", ""),
            "technical_details": primary_study.get("technical_details", ""),
            "data_reliability": primary_study.get("data_reliability", "LOW"),
            "extraction_confidence": primary_study.get("extraction_confidence", "LOW"),
            "uncertainty": primary_study.get("uncertainty", "not available"),
            "uncertainty_type": primary_study.get("uncertainty_type", ""),
            "sample_description": primary_study.get("sample_description", ""),
            "notes_on_extraction": primary_study.get("notes_on_extraction", ""),
            "derivation_process": primary_study.get("derivation_process", {}),
            "key_study_limitations": primary_study.get("key_study_limitations", []),
            "sources": primary_study.get("sources", []),
            "source_count": primary_study.get("source_count", 0),
            "primary_source": primary_study.get("primary_source", {}),
            "last_updated": primary_study.get("last_updated", "2025-01-15"),
            "extraction_date": primary_study.get("extraction_date", "2025-01-15"),
            
            # Legacy compatibility fields
            "source_file": primary_study.get("source_file", ""),
            "available_sources": [f"{cancer_type}/{study['source_file']}" for study in studies]
        }
        
        parameters.append(parameter)
    
    return parameters


def generate_parameter_json(output_file: Path, base_dir: Path = None, from_review: bool = False):
    """Main function to generate parameters.json file."""

    if base_dir is None:
        # Default to parameters directory relative to script location
        script_dir = Path(__file__).parent
        if from_review:
            base_dir = script_dir.parent / "llm-workflows" / "to-review"
        else:
            base_dir = script_dir.parent / "parameters"

    print(f"Scanning parameters in: {base_dir}")

    if not base_dir.exists():
        raise FileNotFoundError(f"Parameters directory not found: {base_dir}")

    # Scan and convert parameters - returns grouped studies and overview data
    parameter_groups, overview_data = scan_parameters_directory(base_dir)
    
    # Mark review studies
    if from_review:
        for key, studies in parameter_groups.items():
            for study in studies:
                study["source_directory"] = "to-review"
    
    # If in review mode, also scan the main parameters directory for existing studies
    if from_review:
        script_dir = Path(__file__).parent
        main_params_dir = script_dir.parent / "parameters"
        if main_params_dir.exists():
            print(f"Also scanning main parameters directory: {main_params_dir}")
            main_parameter_groups, main_overview_data = scan_parameters_directory(main_params_dir)
            
            # Merge overview data
            for param_name, prior_data in main_overview_data["pooled_priors"].items():
                if param_name not in overview_data["pooled_priors"]:
                    overview_data["pooled_priors"][param_name] = prior_data
            
            # Merge studies from main directory into review groups
            for key, main_studies in main_parameter_groups.items():
                if key in parameter_groups:
                    # Add main studies to existing review studies
                    # Mark main studies as coming from main directory
                    for study in main_studies:
                        study["source_directory"] = "parameters"
                    parameter_groups[key].extend(main_studies)
                    print(f"  Merged {len(main_studies)} existing studies for {key[0]}/{key[1]}")
                else:
                    # No review studies for this param/cancer combo, but include main studies for context
                    # Only include if there are review studies for other combos of the same parameter
                    param_name = key[0]
                    has_review_studies = any(k[0] == param_name for k in parameter_groups.keys())
                    if has_review_studies:
                        for study in main_studies:
                            study["source_directory"] = "parameters"
                        parameter_groups[key] = main_studies
                        print(f"  Added {len(main_studies)} existing studies for related parameter {key[0]}/{key[1]}")
    
    total_studies = sum(len(studies) for studies in parameter_groups.values())
    print(f"Found {total_studies} study entries across {len(parameter_groups)} parameter/cancer combinations")

    # Create multi-study parameters
    merged_parameters = create_multi_study_parameters(parameter_groups)
    print(f"Created {len(merged_parameters)} multi-study parameters")
    
    # Generate plot data files if we have pooled priors
    if overview_data["metadata_summary"]["pooled_parameters"] > 0:
        print("Generating plot data files...")
        try:
            generate_plot_data_files(base_dir, output_file.parent)
            print(f"Generated plot data files for {overview_data['metadata_summary']['pooled_parameters']} parameters")
        except Exception as e:
            print(f"Warning: Plot data generation failed: {e}")

    # Add metadata with overview section
    output_data = {
        "metadata": {
            "generated_at": datetime.now().isoformat(),
            "total_parameters": len(merged_parameters),
            "source_directory": str(base_dir),
            "generator_version": "1.0.0",
        },
        "overview": {
            "pooled_priors": overview_data["pooled_priors"],
            "parameter_counts": overview_data["parameter_counts"],
            "summary": {
                "total_parameters": len(merged_parameters),
                "pooled_parameters": overview_data["metadata_summary"]["pooled_parameters"],
                "single_study_parameters": overview_data["metadata_summary"]["single_study_parameters"],
                "cancer_types": list(overview_data["parameter_counts"]["by_cancer_type"].keys())
            }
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
    parser.add_argument(
        "--from-review",
        action="store_true",
        help="Generate JSON from to-review parameters instead of main parameters directory",
    )

    args = parser.parse_args()

    try:
        generate_parameter_json(args.output, args.parameters_dir, args.from_review)
        print("✅ Successfully generated parameters.json")
    except Exception as e:
        print(f"❌ Error: {e}")
        return 1

    return 0


if __name__ == "__main__":
    exit(main())
