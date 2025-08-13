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
    """Get set of parameters that already have metadata directories."""
    existing = set()
    base_path = Path(base_dir)
    
    if base_path.exists():
        for param_dir in base_path.iterdir():
            if param_dir.is_dir():
                existing.add(param_dir.name)
    
    return existing

def create_metadata_template(param_name, param_value, param_units, param_definition):
    """Create metadata dictionary following PDAC structure."""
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
            'parameter_location_value': param_value,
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
        'sources': None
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
    csv_path = "/Users/joeleliason/Projects/QSPIO-PDAC/simbio_parameters.csv"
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
        
        if param_name in existing_params:
            print(f"Skipping {param_name} - already has metadata")
            skipped_count += 1
            continue
        
        # Create metadata
        metadata = create_metadata_template(param_name, param_value, param_units, param_definition)
        
        # Write yaml file
        write_legacy_yaml(base_dir, param_name, metadata)
        new_count += 1
    
    print(f"\nSummary:")
    print(f"  Parameters in CSV: {len(parameters)}")
    print(f"  Already had metadata: {skipped_count}")
    print(f"  New metadata files created: {new_count}")

if __name__ == "__main__":
    main()