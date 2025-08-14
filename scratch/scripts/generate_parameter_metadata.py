#!/usr/bin/env python3
"""
Script to generate legacy.yaml metadata files for parameters from simbio_parameters.csv
that don't already have metadata in the base/ directory.

The script follows the PDAC metadata structure with most fields set to null,
except for parameter_name, parameter_definition, parameter_units, and parameter_location_value.
"""

import csv
import os
import yaml
from pathlib import Path

def load_csv_parameters(csv_path):
    """Load parameters from CSV file."""
    parameters = []
    with open(csv_path, 'r') as file:
        reader = csv.DictReader(file)
        for row in reader:
            parameters.append(row)
    return parameters

def get_existing_parameters(base_dir):
    """Get set of parameters that have non-legacy metadata files."""
    existing = set()
    base_path = Path(base_dir)
    
    if base_path.exists():
        for param_dir in base_path.iterdir():
            if param_dir.is_dir():
                # Check if directory has any yaml files other than legacy.yaml
                yaml_files = list(param_dir.glob("*.yaml"))
                non_legacy_files = [f for f in yaml_files if f.name != "legacy.yaml"]
                if non_legacy_files:
                    existing.add(param_dir.name)
    
    return existing

def create_metadata_template(param_name, param_value, param_units, param_definition, references=None):
    """Create metadata dictionary following PDAC structure."""
    # Convert parameter value to numeric if possible
    numeric_value = None
    try:
        numeric_value = float(param_value)
    except (ValueError, TypeError):
        # If conversion fails, keep as string but this shouldn't happen for valid parameters
        numeric_value = param_value
    
    # Process references - only include if it's a real citation (not empty or placeholder)
    sources = None
    if references and references.strip():
        # Skip placeholder values
        placeholder_values = {'calculated variable', 'treatment-dependent', 'na', 'n/a', 'none', ''}
        if references.lower().strip() not in placeholder_values:
            sources = {
                'LEGACY_REFERENCE': {
                    'citation': references.strip(),
                    'doi_or_url': None,
                    'figure_or_table': None,
                    'text_snippet': None
                }
            }
    
    metadata = {
        'parameter_name': param_name,
        'parameter_units': param_units,
        'parameter_definition': param_definition,
        'mathematical_role': None,
        'study_overview': None,
        'measurement_method': None,
        'disease_context': None,
        'study_design': {
            'sample_size': None,
            'biological_replicates': None,
            'technical_replicates': None,
            'study_duration': None,
            'study_duration_units': None,
            'study_type': None,
            'potential_covariates': None
        },
        'quality_metrics': {
            'overall_quality': None,
            'relevance_to_target': None
        },
        'parameter_estimates': {
            'parameter_location_type': 'point_estimate',
            'parameter_location_value': numeric_value,
            'parameter_scale_type': None,
            'parameter_scale_value': None,
            'derivation_process': None,
            'data_type': None,
            'data_description': None,
            'location_derivation_code': None,
            'scale_derivation_code': None,
            'other_derivation_notes': None,
            'key_study_limitations': None
        },
        'sources': sources
    }
    
    return metadata

def write_legacy_yaml(base_dir, param_name, metadata):
    """Write legacy.yaml file for a parameter."""
    param_dir = Path(base_dir) / param_name
    param_dir.mkdir(exist_ok=True)
    
    yaml_path = param_dir / "legacy.yaml"
    
    with open(yaml_path, 'w') as f:
        yaml.dump(metadata, f, default_flow_style=False, sort_keys=False, 
                 allow_unicode=True, width=120)
    
    print(f"Created {yaml_path}")

def main():
    # Paths
    csv_path = "/Users/joeleliason/Projects/QSPIO-PDAC/scratch/scripts/simbio_parameters.csv"
    base_dir = "/Users/joeleliason/Projects/QSPIO-PDAC/parameters/base"
    
    # Load CSV data
    print(f"Loading parameters from {csv_path}")
    parameters = load_csv_parameters(csv_path)
    print(f"Found {len(parameters)} parameters in CSV")
    
    # Get existing parameters
    existing_params = get_existing_parameters(base_dir)
    print(f"Found {len(existing_params)} existing parameter directories: {existing_params}")
    
    # Process parameters
    new_count = 0
    skipped_count = 0
    
    for row in parameters:
        param_name = row['Name']
        param_value = row['Value']
        param_units = row['Units']
        param_definition = row['Definition']
        references = row.get('References', '')  # Get references column if it exists
        
        if param_name in existing_params:
            print(f"Skipping {param_name} - already has non-legacy metadata")
            skipped_count += 1
            continue
        
        # Create metadata
        metadata = create_metadata_template(param_name, param_value, param_units, param_definition, references)
        
        # Write yaml file
        write_legacy_yaml(base_dir, param_name, metadata)
        new_count += 1
    
    print("\nSummary:")
    print(f"  Parameters in CSV: {len(parameters)}")
    print(f"  Already had metadata: {skipped_count}")
    print(f"  New metadata files created: {new_count}")

if __name__ == "__main__":
    main()