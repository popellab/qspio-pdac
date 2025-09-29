#!/usr/bin/env python3
"""
Parameter generation script for QSP models.

This script generates MATLAB parameter files from model metadata and stored parameter estimates.
It reads the committed model metadata, extracts parameter definition hashes, and matches them
with extracted parameter estimates. Falls back to legacy estimates when needed.

Usage:
    python generate_parameters_from_metadata.py --project PROJECT --cancer CANCER [options]
"""

import os
import sys
import yaml
import argparse
from pathlib import Path
from typing import Dict, List, Any, Optional, Tuple
from datetime import datetime
import glob


class ParameterGenerator:
    """Generates MATLAB parameter files from metadata and estimates."""

    def __init__(self, project_repo: str, metadata_repo: str):
        """
        Initialize the parameter generator.

        Args:
            project_repo: Path to project repository (e.g., qspio-core)
            metadata_repo: Path to metadata repository (qsp-metadata-storage)
        """
        self.project_repo = Path(project_repo).resolve()
        self.metadata_repo = Path(metadata_repo).resolve()

        # Validate paths
        if not self.project_repo.exists():
            raise ValueError(f"Project repository does not exist: {project_repo}")
        if not self.metadata_repo.exists():
            raise ValueError(f"Metadata repository does not exist: {metadata_repo}")

        # Extract project name
        self.project_name = self.project_repo.name

    def find_latest_model_metadata(self) -> Path:
        """Find the most recent model metadata file for this project."""
        models_dir = self.metadata_repo / "models"
        if not models_dir.exists():
            raise ValueError(f"Models directory not found: {models_dir}")

        # Look for model files matching this project
        pattern = f"{self.project_name}_*.yaml"
        model_files = list(models_dir.glob(pattern))

        if not model_files:
            raise ValueError(f"No model metadata files found for project: {self.project_name}")

        # Sort by modification time, get the most recent
        latest_model = max(model_files, key=lambda f: f.stat().st_mtime)
        print(f"Using model metadata: {latest_model}")

        return latest_model

    def load_model_metadata(self) -> Dict[str, Any]:
        """Load and parse the latest model metadata."""
        model_file = self.find_latest_model_metadata()

        with open(model_file, 'r') as f:
            metadata = yaml.safe_load(f)

        if 'model_metadata' not in metadata:
            raise ValueError(f"Invalid model metadata format in {model_file}")

        return metadata['model_metadata']

    def get_parameter_definition(self, param_hash: str) -> Dict[str, Any]:
        """Load parameter definition by hash."""
        def_file = self.metadata_repo / "parameter_definitions" / f"{param_hash}.yaml"

        if not def_file.exists():
            raise ValueError(f"Parameter definition not found: {def_file}")

        with open(def_file, 'r') as f:
            definition = yaml.safe_load(f)

        return definition.get('parameter_definition', {})

    def find_parameter_estimate(self, param_name: str, param_hash: str) -> Optional[Dict[str, Any]]:
        """
        Find parameter estimate for the given parameter.

        Priority:
        1. Extracted estimates with matching definition hash
        2. Legacy estimates

        Args:
            param_name: Parameter name (e.g., "A_cell")
            param_hash: Parameter definition hash

        Returns:
            Parameter estimate dictionary or None if not found
        """
        estimates_dir = self.metadata_repo / "parameter_estimates"

        if not estimates_dir.exists():
            print(f"Warning: Parameter estimates directory not found: {estimates_dir}")
            return None

        # First, look for extracted estimates with matching definition hash
        for estimate_file in estimates_dir.glob("*.yaml"):
            if estimate_file.name.endswith("_legacy.yaml"):
                continue  # Skip legacy files for now

            try:
                with open(estimate_file, 'r') as f:
                    estimate = yaml.safe_load(f)

                # Check if this estimate matches our parameter hash
                def_hashes = estimate.get('definition_hashes', [])
                if param_hash in def_hashes:
                    print(f"Found extracted estimate for {param_name}: {estimate_file}")
                    return estimate

            except Exception as e:
                print(f"Warning: Error reading {estimate_file}: {e}")
                continue

        # Fall back to legacy estimate
        legacy_file = estimates_dir / f"{param_name}_legacy.yaml"
        if legacy_file.exists():
            try:
                with open(legacy_file, 'r') as f:
                    estimate = yaml.safe_load(f)
                    print(f"Using legacy estimate for {param_name}: {legacy_file}")
                    return estimate
            except Exception as e:
                print(f"Warning: Error reading legacy file {legacy_file}: {e}")

        print(f"Warning: No parameter estimate found for {param_name} (hash: {param_hash})")
        return None

    def format_matlab_parameter(self, param_name: str, definition: Dict[str, Any],
                              estimate: Optional[Dict[str, Any]]) -> List[str]:
        """
        Format a single parameter for MATLAB output.

        Returns a list of MATLAB lines for this parameter.
        """
        lines = []

        # Get parameter value
        if estimate and 'parameter_estimates' in estimate:
            param_est = estimate['parameter_estimates']
            if 'natural_scale_mean' in param_est:
                value = param_est['natural_scale_mean']
            elif 'mu' in param_est:
                # Fallback to mu if natural_scale_mean not available
                value = param_est['mu']
            else:
                value = 1.0  # Default fallback
        else:
            value = 1.0  # Default when no estimate found

        # Get units
        units = definition.get('units', 'dimensionless')

        # Get notes/citation
        notes = definition.get('notes', 'Parameter definition available')

        # Add source information if available
        if estimate and 'sources' in estimate:
            sources = estimate['sources']
            for source_key, source_info in sources.items():
                if 'citation' in source_info:
                    notes = source_info['citation']
                    break

        # Format the MATLAB parameter
        lines.append(f"% {param_name}")
        lines.append(f"params.{param_name}.Value = {value};")
        lines.append(f"params.{param_name}.Units = '{units}';")
        lines.append(f"params.{param_name}.Notes = '{notes}';")
        lines.append("")

        return lines

    def generate_matlab_file(self, metadata: Dict[str, Any], output_path: Path):
        """Generate the complete MATLAB parameter file."""

        # Get parameter definition hashes
        param_hashes = metadata.get('parameter_definitions', [])

        if not param_hashes:
            raise ValueError("No parameter definitions found in model metadata")

        print(f"Processing {len(param_hashes)} parameter definitions...")

        # Generate MATLAB content
        matlab_lines = [
            "%% Generated Parameter File",
            "% Generated from model metadata and parameter estimates",
            f"% Project: {self.project_name}",
            f"% Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
            f"% Model commit: {metadata.get('git_commit', 'unknown')}",
            "%",
            "% This file was automatically generated. Do not edit manually.",
            "",
            f"function params = {output_path.stem}",
            "",
        ]

        processed_count = 0

        for param_hash in param_hashes:
            try:
                # Get parameter definition
                definition = self.get_parameter_definition(param_hash)
                param_name = definition.get('name')

                if not param_name:
                    print(f"Warning: No parameter name found for hash {param_hash}")
                    continue

                # Find parameter estimate
                estimate = self.find_parameter_estimate(param_name, param_hash)

                # Format for MATLAB
                param_lines = self.format_matlab_parameter(param_name, definition, estimate)
                matlab_lines.extend(param_lines)

                processed_count += 1

            except Exception as e:
                print(f"Error processing parameter hash {param_hash}: {e}")
                continue

        # Add closing
        matlab_lines.extend([
            "end",
            ""
        ])

        # Write to file
        with open(output_path, 'w') as f:
            f.write('\n'.join(matlab_lines))

        print(f"Generated MATLAB parameter file: {output_path}")
        print(f"Successfully processed {processed_count}/{len(param_hashes)} parameters")

    def generate(self, cancer_type: Optional[str] = None,
                output_file: Optional[str] = None) -> Path:
        """
        Generate parameter file from metadata.

        Args:
            cancer_type: Cancer type (PDAC, TNBC, etc.) - currently for future use
            output_file: Custom output filename

        Returns:
            Path to generated file
        """
        print(f"Generating parameters for project: {self.project_name}")

        # Load model metadata
        metadata = self.load_model_metadata()

        # Determine output file
        if output_file:
            output_path = self.project_repo / output_file
        else:
            output_path = self.project_repo / "core" / "base" / "parameters_generated.m"

        # Create output directory if needed
        output_path.parent.mkdir(parents=True, exist_ok=True)

        # Generate the file
        self.generate_matlab_file(metadata, output_path)

        return output_path


def main():
    """Main entry point."""
    parser = argparse.ArgumentParser(description="Generate MATLAB parameters from metadata")
    parser.add_argument("--project", required=True,
                       help="Path to project repository")
    parser.add_argument("--metadata-repo", required=True,
                       help="Path to metadata repository")
    parser.add_argument("--cancer",
                       help="Cancer type (PDAC, TNBC, etc.)")
    parser.add_argument("--output",
                       help="Output file path (relative to project repo)")

    args = parser.parse_args()

    try:
        generator = ParameterGenerator(args.project, args.metadata_repo)
        output_path = generator.generate(cancer_type=args.cancer,
                                       output_file=args.output)

        print(f"\nSuccess! Generated parameter file: {output_path}")

    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()