#!/usr/bin/env python3
"""
Coordinated parameter renaming script.

This script performs coordinated search/replace across:
1. Model code: parameter names in .m files
2. Parameter definitions: name field in YAML files
3. Species definitions: references to parameters in YAML files
4. Parameter extraction files: parameter_name in CSV files

The key feature is that hash values are preserved unchanged, so existing
parameter extractions remain valid. This is for purely syntactic changes
that don't affect parameter semantics.
"""

import os
import re
import sys
import yaml
import pandas as pd
import subprocess
from pathlib import Path
from typing import Dict, List, Tuple, Optional
import shutil
from datetime import datetime

# Add scripts directory to path for imports
scripts_dir = Path(__file__).parent
sys.path.insert(0, str(scripts_dir))

from hash_utils import extract_hash_from_filename


class ParameterRenamer:
    """Performs coordinated parameter renaming across all system files."""

    def __init__(self, project_repo: str, metadata_repo: str):
        """
        Initialize the renamer.

        Args:
            project_repo: Path to project repository
            metadata_repo: Path to metadata repository
        """
        self.project_repo = Path(project_repo).resolve()
        self.metadata_repo = Path(metadata_repo).resolve()

        # Validate paths
        if not self.project_repo.exists():
            raise ValueError(f"Project repository does not exist: {project_repo}")
        if not self.metadata_repo.exists():
            raise ValueError(f"Metadata repository does not exist: {metadata_repo}")

    def rename_parameter(self, old_name: str, new_name: str, preserve_hash: str,
                        dry_run: bool = False) -> Dict[str, List[str]]:
        """
        Perform coordinated parameter renaming.

        Args:
            old_name: Current parameter name
            new_name: New parameter name
            preserve_hash: Hash to preserve (must match existing definition)
            dry_run: If True, show what would be changed without making changes

        Returns:
            Dict with lists of files that would be/were modified by category
        """
        print(f"{'DRY RUN: ' if dry_run else ''}Coordinated parameter renaming")
        print(f"  OLD: {old_name}")
        print(f"  NEW: {new_name}")
        print(f"  PRESERVE_HASH: {preserve_hash}")
        print()

        # Validate inputs
        self._validate_inputs(old_name, new_name, preserve_hash)

        # Find all files that need to be modified
        changes = {
            "model_files": self._find_model_files(old_name),
            "parameter_definitions": self._find_parameter_definition_files(old_name, preserve_hash),
            "species_definitions": self._find_species_definition_files(old_name),
            "extraction_files": self._find_extraction_files(old_name),
            "parameter_estimates": self._find_parameter_estimate_files(old_name)
        }

        # Show what will be changed
        total_files = sum(len(files) for files in changes.values())
        if total_files == 0:
            print("No files found that need renaming")
            return changes

        print(f"Found {total_files} files to modify:")
        for category, files in changes.items():
            if files:
                print(f"  {category}: {len(files)} files")
                for file_path in files[:3]:  # Show first 3 files
                    print(f"    {file_path}")
                if len(files) > 3:
                    print(f"    ... and {len(files) - 3} more")
        print()

        if dry_run:
            print("DRY RUN: No changes made")
            return changes

        # Get user confirmation
        if not self._confirm_changes():
            print("Rename cancelled by user")
            return changes

        # Perform the renaming
        print("Performing coordinated renaming...")
        self._rename_model_files(old_name, new_name, changes["model_files"])
        self._rename_parameter_definitions(old_name, new_name, preserve_hash, changes["parameter_definitions"])
        self._rename_species_definitions(old_name, new_name, changes["species_definitions"])
        self._rename_extraction_files(old_name, new_name, changes["extraction_files"])
        self._rename_parameter_estimates(old_name, new_name, changes["parameter_estimates"])

        # Validate results
        print("Validating rename results...")
        self._validate_rename_results(old_name, new_name, preserve_hash)

        print(f"Coordinated renaming completed successfully!")
        print(f"  {old_name} → {new_name}")
        print(f"  Hash {preserve_hash} preserved across all files")

        return changes

    def _validate_inputs(self, old_name: str, new_name: str, preserve_hash: str):
        """Validate rename inputs."""
        # Check hash format
        if len(preserve_hash) != 8 or not all(c in "0123456789abcdef" for c in preserve_hash.lower()):
            raise ValueError(f"Invalid hash format: {preserve_hash} (must be 8 hex characters)")

        # Check that parameter definition with this hash exists
        param_def_files = list(self.metadata_repo.glob("parameter_definitions/*"))
        matching_files = [f for f in param_def_files if f.stem.endswith(f"_{preserve_hash}")]

        if not matching_files:
            raise ValueError(f"No parameter definition found with hash {preserve_hash}")

        # Verify the matching file contains the old parameter name
        definition_file = matching_files[0]
        expected_filename = f"{old_name}_{preserve_hash}.yaml"

        if definition_file.name != expected_filename:
            raise ValueError(f"Hash {preserve_hash} doesn't match parameter {old_name}. "
                           f"Found: {definition_file.name}, expected: {expected_filename}")

        # Check that new name doesn't already exist
        new_files = list(self.metadata_repo.glob(f"parameter_definitions/{new_name}_*.yaml"))
        if new_files:
            raise ValueError(f"Parameter {new_name} already exists: {new_files[0]}")

        print(f"✓ Validation passed")

    def _find_model_files(self, old_name: str) -> List[str]:
        """Find model files (.m) that reference the parameter."""
        model_files = []

        # Search for .m files in project repository
        for matlab_file in self.project_repo.rglob("*.m"):
            try:
                with open(matlab_file, 'r') as f:
                    content = f.read()
                    # Look for parameter name as whole word
                    if re.search(r'\b' + re.escape(old_name) + r'\b', content):
                        model_files.append(str(matlab_file))
            except (UnicodeDecodeError, PermissionError):
                continue  # Skip binary or unreadable files

        return model_files

    def _find_parameter_definition_files(self, old_name: str, preserve_hash: str) -> List[str]:
        """Find parameter definition files that need renaming."""
        expected_file = self.metadata_repo / "parameter_definitions" / f"{old_name}_{preserve_hash}.yaml"
        return [str(expected_file)] if expected_file.exists() else []

    def _find_species_definition_files(self, old_name: str) -> List[str]:
        """Find species definition files that reference the parameter."""
        species_files = []

        species_dir = self.metadata_repo / "species_definitions"
        if not species_dir.exists():
            return species_files

        for yaml_file in species_dir.glob("*.yaml"):
            try:
                with open(yaml_file, 'r') as f:
                    content = f.read()
                    # Look for parameter name in YAML content
                    if old_name in content:
                        species_files.append(str(yaml_file))
            except (UnicodeDecodeError, yaml.YAMLError):
                continue

        return species_files

    def _find_extraction_files(self, old_name: str) -> List[str]:
        """Find CSV extraction files that reference the parameter."""
        extraction_files = []

        # Search in metadata repo data directory
        data_dir = self.metadata_repo / "data"
        if data_dir.exists():
            for csv_file in data_dir.glob("*.csv"):
                try:
                    df = pd.read_csv(csv_file)
                    if 'parameter_name' in df.columns and old_name in df['parameter_name'].values:
                        extraction_files.append(str(csv_file))
                except (pd.errors.ParserError, UnicodeDecodeError):
                    continue

        return extraction_files

    def _find_parameter_estimate_files(self, old_name: str) -> List[str]:
        """Find parameter estimate files that need renaming."""
        estimate_files = []

        # Find estimate files in to-review directory
        review_dir = self.metadata_repo / "to-review"
        if review_dir.exists():
            # Look for files that start with the parameter name
            for yaml_file in review_dir.rglob("*.yaml"):
                if yaml_file.name.startswith(f"{old_name}_"):
                    estimate_files.append(str(yaml_file))

        return estimate_files

    def _confirm_changes(self) -> bool:
        """Get user confirmation before making changes."""
        while True:
            response = input("Proceed with renaming? [y/N]: ").lower().strip()
            if response in ['y', 'yes']:
                return True
            elif response in ['n', 'no', '']:
                return False
            else:
                print("Please answer y or n")

    def _rename_model_files(self, old_name: str, new_name: str, files: List[str]):
        """Rename parameter in model files."""
        for file_path in files:
            print(f"  Updating model file: {file_path}")

            with open(file_path, 'r') as f:
                content = f.read()

            # Replace parameter name as whole word
            new_content = re.sub(r'\b' + re.escape(old_name) + r'\b', new_name, content)

            with open(file_path, 'w') as f:
                f.write(new_content)

    def _rename_parameter_definitions(self, old_name: str, new_name: str,
                                    preserve_hash: str, files: List[str]):
        """Rename parameter definition files and update name field."""
        for file_path in files:
            print(f"  Updating parameter definition: {file_path}")

            # Load YAML content
            with open(file_path, 'r') as f:
                data = yaml.safe_load(f)

            # Update the name field
            if 'parameter_definition' in data and 'name' in data['parameter_definition']:
                data['parameter_definition']['name'] = new_name

            # Write to new filename
            old_path = Path(file_path)
            new_filename = f"{new_name}_{preserve_hash}.yaml"
            new_path = old_path.parent / new_filename

            with open(new_path, 'w') as f:
                yaml.dump(data, f, default_flow_style=False, sort_keys=False)

            # Remove old file
            old_path.unlink()
            print(f"    Renamed file: {old_path.name} → {new_path.name}")

    def _rename_species_definitions(self, old_name: str, new_name: str, files: List[str]):
        """Update parameter references in species definition files."""
        for file_path in files:
            print(f"  Updating species definition: {file_path}")

            # Load YAML content
            with open(file_path, 'r') as f:
                data = yaml.safe_load(f)

            # Convert to string, replace, and reload (handles nested references)
            yaml_str = yaml.dump(data, default_flow_style=False, sort_keys=False)
            new_yaml_str = yaml_str.replace(old_name, new_name)
            new_data = yaml.safe_load(new_yaml_str)

            # Write updated content
            with open(file_path, 'w') as f:
                yaml.dump(new_data, f, default_flow_style=False, sort_keys=False)

    def _rename_extraction_files(self, old_name: str, new_name: str, files: List[str]):
        """Update parameter names in extraction CSV files."""
        for file_path in files:
            print(f"  Updating extraction file: {file_path}")

            df = pd.read_csv(file_path)

            # Update parameter_name column
            if 'parameter_name' in df.columns:
                df.loc[df['parameter_name'] == old_name, 'parameter_name'] = new_name

            df.to_csv(file_path, index=False)

    def _rename_parameter_estimates(self, old_name: str, new_name: str, files: List[str]):
        """Rename parameter estimate files and update their content."""
        for file_path in files:
            print(f"  Updating parameter estimate: {file_path}")

            old_path = Path(file_path)

            # Load YAML content
            with open(file_path, 'r') as f:
                data = yaml.safe_load(f)

            # Update parameter name in metadata
            if 'metadata' in data and 'parameter_name' in data['metadata']:
                data['metadata']['parameter_name'] = new_name

            # Update any other parameter name references
            yaml_str = yaml.dump(data, default_flow_style=False, sort_keys=False)
            new_yaml_str = yaml_str.replace(old_name, new_name)
            new_data = yaml.safe_load(new_yaml_str)

            # Create new filename by replacing parameter name prefix
            old_filename = old_path.name
            if old_filename.startswith(f"{old_name}_"):
                new_filename = old_filename.replace(f"{old_name}_", f"{new_name}_", 1)
                new_path = old_path.parent / new_filename

                # Write to new file
                with open(new_path, 'w') as f:
                    yaml.dump(new_data, f, default_flow_style=False, sort_keys=False)

                # Remove old file
                old_path.unlink()
                print(f"    Renamed file: {old_path.name} → {new_path.name}")
            else:
                # Just update content in place
                with open(file_path, 'w') as f:
                    yaml.dump(new_data, f, default_flow_style=False, sort_keys=False)

    def _validate_rename_results(self, old_name: str, new_name: str, preserve_hash: str):
        """Validate that renaming was successful."""
        # Check that old parameter definition file is gone
        old_param_file = self.metadata_repo / "parameter_definitions" / f"{old_name}_{preserve_hash}.yaml"
        if old_param_file.exists():
            raise RuntimeError(f"Old parameter definition file still exists: {old_param_file}")

        # Check that new parameter definition file exists
        new_param_file = self.metadata_repo / "parameter_definitions" / f"{new_name}_{preserve_hash}.yaml"
        if not new_param_file.exists():
            raise RuntimeError(f"New parameter definition file not created: {new_param_file}")

        # Check that new file has correct name field
        with open(new_param_file, 'r') as f:
            data = yaml.safe_load(f)

        actual_name = data.get('parameter_definition', {}).get('name')
        if actual_name != new_name:
            raise RuntimeError(f"Parameter definition name field not updated: {actual_name} != {new_name}")

        print("✓ Rename validation passed")


def main():
    """Command-line interface for parameter renaming."""
    import argparse

    parser = argparse.ArgumentParser(description="Coordinated parameter renaming")
    parser.add_argument("--old", required=True, help="Current parameter name")
    parser.add_argument("--new", required=True, help="New parameter name")
    parser.add_argument("--preserve-hash", required=True, help="Hash to preserve")
    parser.add_argument("--project", required=True, help="Path to project repository")
    parser.add_argument("--metadata-repo", default="../qsp-metadata-storage",
                       help="Path to metadata repository")
    parser.add_argument("--dry-run", action="store_true",
                       help="Show what would be changed without making changes")

    args = parser.parse_args()

    renamer = ParameterRenamer(args.project, args.metadata_repo)
    changes = renamer.rename_parameter(args.old, args.new, args.preserve_hash, args.dry_run)

    if not args.dry_run:
        print("\n" + "="*60)
        print("COORDINATED RENAMING COMPLETE")
        print("="*60)
        print(f"Parameter: {args.old} → {args.new}")
        print(f"Hash preserved: {args.preserve_hash}")

        total_files = sum(len(files) for files in changes.values())
        print(f"Files modified: {total_files}")

        print("\nNext steps:")
        print("1. Test that model still runs correctly")
        print("2. Commit both repositories:")
        print(f"   cd {args.project} && git add -A && git commit -m 'Rename parameter {args.old} → {args.new}'")
        print(f"   cd {args.metadata_repo} && git add -A && git commit -m 'Rename parameter {args.old} → {args.new}'")


if __name__ == "__main__":
    main()