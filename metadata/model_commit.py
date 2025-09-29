#!/usr/bin/env python3
"""
Model commit coordinator for the QSP metadata workflow.

This script coordinates the complete model commit workflow:
1. Commit project repository changes
2. Export parameter and species definitions from SimBiology model
3. Store definitions in metadata repository
4. Create model metadata linking commit to definitions
5. Generate extraction input CSV for parameter extraction
"""

import os
import sys
import json
import yaml
import subprocess
import pandas as pd
from pathlib import Path
from typing import Dict, List, Any, Optional
from datetime import datetime

# Add scripts directory to path for imports
scripts_dir = Path(__file__).parent
sys.path.insert(0, str(scripts_dir))

from export_model_definitions import ModelDefinitionExporter
from parameter_impact_analysis import ParameterImpactAnalyzer


class ModelCommitCoordinator:
    """Coordinates the complete model commit workflow."""

    def __init__(self, project_repo: str, model_script: str, metadata_repo: str):
        """
        Initialize the coordinator.

        Args:
            project_repo: Path to project repository (e.g., qspio-pdac)
            model_script: Relative path to model script within project repo
            metadata_repo: Path to metadata repository (qsp-metadata-storage)
        """
        self.project_repo = Path(project_repo).resolve()
        self.model_script = model_script
        self.metadata_repo = Path(metadata_repo).resolve()

        # Validate paths
        if not self.project_repo.exists():
            raise ValueError(f"Project repository does not exist: {project_repo}")
        if not self.metadata_repo.exists():
            raise ValueError(f"Metadata repository does not exist: {metadata_repo}")

        # Extract project name for metadata organization
        self.project_name = self.project_repo.name

    def commit_model(self, commit_message: str, release: Optional[str] = None) -> Dict[str, Any]:
        """
        Execute the complete model commit workflow.

        Args:
            commit_message: Git commit message
            release: Optional release tag (e.g., "v2.1.0")

        Returns:
            Dict with workflow results including commit hash, definition counts, etc.
        """
        print(f"Starting model commit workflow for {self.project_name}")

        # 1. Commit project repository
        commit_hash = self._commit_project_repo(commit_message, release)

        # 2. Export model definitions
        print("Exporting model definitions...")
        exporter = ModelDefinitionExporter(str(self.project_repo), self.model_script)
        param_definitions, species_definitions = exporter.export_definitions()

        # 3. Run parameter impact analysis (if previous model exists)
        impact_analysis_file = None
        queued_params = param_definitions  # Default to all parameters

        try:
            print("Running parameter impact analysis...")
            analyzer = ParameterImpactAnalyzer(str(self.metadata_repo))
            changes = analyzer.compare_with_latest_model(param_definitions, self.project_name)

            if changes:
                print(f"Found {len(changes)} parameter changes to classify...")
                changes = analyzer.classify_changes_interactively(changes)

                # Save impact analysis results
                impact_analysis_file = analyzer.save_impact_analysis(
                    changes, commit_hash, self.project_name, None, self.metadata_repo
                )

                # Get parameters queued for extraction
                queued_changes = {name: change for name, change in changes.items()
                                if change.queued_for_extraction}

                if queued_changes:
                    print(f"{len(queued_changes)} parameters queued for extraction")
                    # Only extract queued parameters
                    queued_params = {name: param_definitions[name]
                                   for name in queued_changes.keys()
                                   if name in param_definitions}
                else:
                    print("No parameters queued for extraction (all changes were syntactic)")
                    queued_params = {}
            else:
                print("No previous model found - will extract all parameters")

        except Exception as e:
            print(f"Impact analysis failed: {e}")
            print("Proceeding with extraction of all parameters...")

        # 4. Store definitions in metadata repository
        self._store_definitions(param_definitions, species_definitions)

        # 5. Create model metadata
        model_metadata = self._create_model_metadata(
            commit_hash, param_definitions, species_definitions, release
        )

        # 6. Generate extraction input CSV (for queued parameters only)
        extraction_csv = self._generate_extraction_csv(queued_params, commit_hash) if queued_params else None

        # 7. Commit metadata repository
        self._commit_metadata_repo(commit_hash, len(param_definitions), len(species_definitions))

        results = {
            "project_repo": str(self.project_repo),
            "commit_hash": commit_hash,
            "release": release,
            "parameter_definitions": len(param_definitions),
            "species_definitions": len(species_definitions),
            "model_metadata_file": f"models/{self.project_name}_{commit_hash[:8]}.yaml",
            "extraction_csv_file": extraction_csv,
            "impact_analysis_file": impact_analysis_file,
            "workflow_completed": datetime.now().isoformat()
        }

        print("Model commit workflow completed successfully!")
        print(f"Commit: {commit_hash}")
        print(f"Parameter definitions: {len(param_definitions)}")
        print(f"Species definitions: {len(species_definitions)}")
        print(f"Model metadata: {results['model_metadata_file']}")
        if impact_analysis_file:
            print(f"Impact analysis: {impact_analysis_file}")
        if extraction_csv:
            print(f"Extraction CSV: {extraction_csv} ({len(queued_params)} parameters)")
        else:
            print("No extraction CSV generated (no parameters queued for extraction)")

        return results

    def _commit_project_repo(self, commit_message: str, release: Optional[str] = None) -> str:
        """Commit changes in the core directory of the project repository."""
        print(f"Committing project repository: {self.project_repo}")

        # Check if there are changes to commit in core directory
        result = subprocess.run(
            ["git", "status", "--porcelain", "core/"],
            cwd=str(self.project_repo),
            capture_output=True,
            text=True
        )

        if not result.stdout.strip():
            print("No changes to commit in core directory")
        else:
            # Add and commit changes in core directory only
            subprocess.run(
                ["git", "add", "core/"],
                cwd=str(self.project_repo),
                check=True
            )

            subprocess.run(
                ["git", "commit", "-m", commit_message],
                cwd=str(self.project_repo),
                check=True
            )
            print(f"Committed core/ changes: {commit_message}")

        # Create release tag if specified
        if release:
            subprocess.run(
                ["git", "tag", release],
                cwd=str(self.project_repo),
                check=True
            )
            print(f"Created release tag: {release}")

        # Get current commit hash
        result = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=str(self.project_repo),
            capture_output=True,
            text=True,
            check=True
        )

        commit_hash = result.stdout.strip()
        print(f"Current commit hash: {commit_hash}")
        return commit_hash

    def _store_definitions(self, param_definitions: Dict[str, Any],
                         species_definitions: Dict[str, Any]):
        """Store parameter and species definitions in metadata repository."""
        print("Storing definitions in metadata repository...")

        # Create definition directories
        param_dir = self.metadata_repo / "parameter_definitions"
        species_dir = self.metadata_repo / "species_definitions"
        param_dir.mkdir(parents=True, exist_ok=True)
        species_dir.mkdir(parents=True, exist_ok=True)

        # Store parameter definitions
        for name, info in param_definitions.items():
            file_path = param_dir / info["filename"]
            with open(file_path, 'w') as f:
                yaml.dump(info["definition"], f, default_flow_style=False, sort_keys=False)

        # Store species definitions
        for name, info in species_definitions.items():
            file_path = species_dir / info["filename"]
            with open(file_path, 'w') as f:
                yaml.dump(info["definition"], f, default_flow_style=False, sort_keys=False)

        print(f"Stored {len(param_definitions)} parameter definitions")
        print(f"Stored {len(species_definitions)} species definitions")

    def _create_model_metadata(self, commit_hash: str, param_definitions: Dict[str, Any],
                             species_definitions: Dict[str, Any],
                             release: Optional[str] = None) -> str:
        """Create model metadata file linking commit to definitions."""
        print("Creating model metadata...")

        # Create models directory
        models_dir = self.metadata_repo / "models"
        models_dir.mkdir(parents=True, exist_ok=True)

        # Build metadata structure
        metadata = {
            "model_metadata": {
                "project": self.project_name,
                "model_script": self.model_script,
                "git_commit": commit_hash,
                "created_at": datetime.now().isoformat(),
                "tags": []
            }
        }

        # Add release tag if specified
        if release:
            metadata["model_metadata"]["tags"].append(f"release:{release}")

        # Add parameter definition references (name_hash format)
        param_refs = []
        for name, info in param_definitions.items():
            param_refs.append(f"{name}_{info['hash']}")
        metadata["model_metadata"]["parameter_definitions"] = param_refs

        # Add species definition references (name_hash format)
        species_refs = []
        for name, info in species_definitions.items():
            # Replace dots with underscores in species names for references
            clean_name = name.replace(".", "_")
            species_refs.append(f"{clean_name}_{info['hash']}")
        metadata["model_metadata"]["species_definitions"] = species_refs

        # Save metadata file
        metadata_filename = f"{self.project_name}_{commit_hash[:8]}.yaml"
        metadata_file = models_dir / metadata_filename

        with open(metadata_file, 'w') as f:
            yaml.dump(metadata, f, default_flow_style=False, sort_keys=False)

        print(f"Created model metadata: {metadata_filename}")
        return metadata_filename


    def _generate_extraction_csv(self, param_definitions: Dict[str, Any], commit_hash: str) -> str:
        """Generate input CSV for parameter extraction based on model definitions."""
        print("Generating extraction input CSV...")

        # Create data directory in qsp-llm-workflows repo (one level up)
        workflows_repo = self.project_repo.parent / "qsp-llm-workflows"
        if not workflows_repo.exists():
            raise ValueError(f"qsp-llm-workflows repository not found at: {workflows_repo}")

        data_dir = workflows_repo / "input_data"
        data_dir.mkdir(parents=True, exist_ok=True)

        # Build CSV data
        csv_data = []
        for name, info in param_definitions.items():
            # Determine cancer type from project name (simple heuristic)
            if "pdac" in self.project_name.lower():
                cancer_type = "PDAC"
            elif "tnbc" in self.project_name.lower():
                cancer_type = "TNBC"
            else:
                cancer_type = "UNKNOWN"

            csv_data.append({
                "cancer_type": cancer_type,
                "parameter_name": name,
                "definition_hash": info["hash"]
            })

        # Create DataFrame and save CSV with model hash in filename
        df = pd.DataFrame(csv_data)
        csv_filename = f"{self.project_name}_extraction_input_{commit_hash[:8]}.csv"
        csv_file = data_dir / csv_filename

        df.to_csv(csv_file, index=False)

        print(f"Generated extraction CSV: {csv_file} ({len(csv_data)} parameters)")
        return str(csv_file)

    def _commit_metadata_repo(self, project_commit_hash: str, param_count: int, species_count: int):
        """Commit the new definitions and metadata to the metadata repository."""
        print("Committing metadata repository...")

        # Add all new files
        subprocess.run(
            ["git", "add", "-A"],
            cwd=str(self.metadata_repo),
            check=True
        )

        # Create commit message
        commit_message = (
            f"Add model definitions from {self.project_name}@{project_commit_hash[:8]}\n\n"
            f"- {param_count} parameter definitions\n"
            f"- {species_count} species definitions\n"
            f"- Model metadata and extraction CSV"
        )

        subprocess.run(
            ["git", "commit", "-m", commit_message],
            cwd=str(self.metadata_repo),
            check=True
        )

        print("Committed metadata repository changes")


def main():
    """Command-line interface for model commit workflow."""
    import argparse

    parser = argparse.ArgumentParser(description="Model commit workflow coordinator")
    parser.add_argument("project_repo", help="Path to project repository")
    parser.add_argument("model_script", help="Model script path (relative to project repo)")
    parser.add_argument("-m", "--message", required=True, help="Commit message")
    parser.add_argument("-r", "--release", help="Optional release tag (e.g., v2.1.0)")
    parser.add_argument("--metadata-repo", default="../qsp-metadata-storage",
                       help="Path to metadata repository")

    args = parser.parse_args()

    coordinator = ModelCommitCoordinator(
        args.project_repo,
        args.model_script,
        args.metadata_repo
    )

    results = coordinator.commit_model(args.message, args.release)

    print("\n" + "="*60)
    print("WORKFLOW SUMMARY")
    print("="*60)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()