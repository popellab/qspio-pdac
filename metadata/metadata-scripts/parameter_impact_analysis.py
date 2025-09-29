#!/usr/bin/env python3
"""
Parameter Impact Analysis Tool for QSP Model Workflow

This tool analyzes changes between model versions to classify parameter changes
as semantic (requiring new extraction) vs syntactic (can reuse existing extractions).

Usage:
    python parameter_impact_analysis.py --current-model abc123ef --metadata-repo ../qsp-metadata-storage
    python parameter_impact_analysis.py --project-repo . --model-script core/base/model.m --metadata-repo ../qsp-metadata-storage
"""

import sys
import json
import yaml
import pandas as pd
from pathlib import Path
from typing import Dict, List, Any, Optional, Tuple
from datetime import datetime
import argparse
import subprocess

# Add current directory to path for imports
sys.path.insert(0, str(Path(__file__).parent))

from export_model_definitions import ModelDefinitionExporter


class ParameterChange:
    """Represents a parameter change between two model versions."""

    def __init__(self, name: str, old_hash: Optional[str] = None, new_hash: Optional[str] = None,
                 old_definition: Optional[Dict] = None, new_definition: Optional[Dict] = None):
        self.name = name
        self.old_hash = old_hash
        self.new_hash = new_hash
        self.old_definition = old_definition
        self.new_definition = new_definition
        self.classification = None
        self.reason = None
        self.queued_for_extraction = False

    @property
    def change_type(self) -> str:
        """Classify the type of change."""
        if self.old_hash is None and self.new_hash is not None:
            return "added"
        elif self.old_hash is not None and self.new_hash is None:
            return "deleted"
        elif self.old_hash == self.new_hash:
            return "unchanged"
        else:
            return "modified"

    def detect_specific_changes(self) -> List[str]:
        """Detect specific changes within a parameter definition."""
        if self.change_type != "modified" or not self.old_definition or not self.new_definition:
            return []

        changes = []
        old_param = self.old_definition.get('parameter_definition', {})
        new_param = self.new_definition.get('parameter_definition', {})

        # Check units changes
        old_units = old_param.get('units')
        new_units = new_param.get('units')
        if old_units != new_units:
            changes.append(f"Units: {old_units} → {new_units}")

        # Check notes changes
        old_notes = old_param.get('notes', '')
        new_notes = new_param.get('notes', '')
        if old_notes != new_notes:
            changes.append(f"Notes: Changed ({len(old_notes)} → {len(new_notes)} chars)")

        # Check model context changes
        old_context = old_param.get('model_context', [])
        new_context = new_param.get('model_context', [])
        if len(old_context) != len(new_context):
            changes.append(f"Model context: {len(old_context)} → {len(new_context)} entries")
        elif old_context != new_context:
            changes.append("Model context: Content changed")

        # Check canonical scale changes
        old_scale = old_param.get('canonical_scale')
        new_scale = new_param.get('canonical_scale')
        if old_scale != new_scale:
            changes.append(f"Canonical scale: {old_scale} → {new_scale}")

        # Check tags changes
        old_tags = set(old_param.get('tags', []))
        new_tags = set(new_param.get('tags', []))
        if old_tags != new_tags:
            changes.append(f"Tags: {old_tags} → {new_tags}")

        return changes


class ParameterImpactAnalyzer:
    """Analyzes parameter changes between model versions."""

    def __init__(self, metadata_repo: str):
        """Initialize the analyzer."""
        self.metadata_repo = Path(metadata_repo).resolve()

        if not self.metadata_repo.exists():
            raise ValueError(f"Metadata repository does not exist: {metadata_repo}")

    def analyze_from_commit(self, project_repo: str, model_script: str,
                          current_commit: Optional[str] = None) -> Tuple[Dict[str, ParameterChange], str]:
        """
        Analyze parameter changes from a project repository commit.

        Args:
            project_repo: Path to project repository
            model_script: Model script path relative to project repo
            current_commit: Optional commit hash (defaults to HEAD)

        Returns:
            Tuple of (parameter changes dict, current commit hash)
        """
        project_repo = Path(project_repo).resolve()

        # Get current commit hash if not provided
        if current_commit is None:
            result = subprocess.run(
                ["git", "rev-parse", "HEAD"],
                cwd=str(project_repo),
                capture_output=True,
                text=True,
                check=True
            )
            current_commit = result.stdout.strip()

        print(f"Analyzing parameter changes for commit {current_commit[:8]}...")

        # Export current model definitions
        print("Exporting current model definitions...")
        exporter = ModelDefinitionExporter(str(project_repo), model_script)
        current_param_defs, _ = exporter.export_definitions()

        # Find previous model version
        previous_model_hash = self._find_previous_model(project_repo.name)
        previous_param_defs = {}

        if previous_model_hash:
            print(f"Found previous model: {previous_model_hash[:8]}...")
            previous_param_defs = self._load_previous_parameter_definitions(previous_model_hash)
        else:
            print("No previous model found - treating all parameters as new")

        # Compare parameter definitions
        changes = self._compare_parameter_definitions(previous_param_defs, current_param_defs)

        print(f"Parameter analysis complete:")
        print(f"  - {len([c for c in changes.values() if c.change_type == 'added'])} added")
        print(f"  - {len([c for c in changes.values() if c.change_type == 'deleted'])} deleted")
        print(f"  - {len([c for c in changes.values() if c.change_type == 'modified'])} modified")
        print(f"  - {len([c for c in changes.values() if c.change_type == 'unchanged'])} unchanged")

        return changes, current_commit

    def _find_previous_model(self, project_name: str) -> Optional[str]:
        """Find the most recent model version for this project."""
        models_dir = self.metadata_repo / "models"
        if not models_dir.exists():
            return None

        # Look for model files matching this project
        model_files = list(models_dir.glob(f"{project_name}_*.yaml"))
        if not model_files:
            return None

        # Sort by modification time and take the most recent
        model_files.sort(key=lambda f: f.stat().st_mtime, reverse=True)
        latest_model = model_files[0]

        # Extract commit hash from filename
        filename = latest_model.stem
        # Format: {project_name}_{commit_hash[:8]}
        parts = filename.split('_')
        if len(parts) >= 2:
            return parts[-1]  # Return the hash part

        return None

    def _load_previous_parameter_definitions(self, model_hash: str) -> Dict[str, Any]:
        """Load parameter definitions from a previous model version."""
        # Find the model metadata file
        models_dir = self.metadata_repo / "models"
        model_files = list(models_dir.glob(f"*_{model_hash}.yaml"))

        if not model_files:
            print(f"Warning: Could not find model metadata for hash {model_hash}")
            return {}

        # Load model metadata
        model_file = model_files[0]
        with open(model_file, 'r') as f:
            model_metadata = yaml.safe_load(f)

        # Get parameter definition references
        param_refs = model_metadata.get('model_metadata', {}).get('parameter_definitions', [])
        if not param_refs:
            print(f"Warning: No parameter definitions found in model {model_hash}")
            return {}

        # Load parameter definitions
        param_defs = {}
        param_def_dir = self.metadata_repo / "parameter_definitions"

        for param_ref in param_refs:
            # param_ref format: "param_name_hash"
            param_file = param_def_dir / f"{param_ref}.yaml"
            if param_file.exists():
                with open(param_file, 'r') as f:
                    param_data = yaml.safe_load(f)

                param_name = param_data['parameter_definition']['name']
                # Extract hash from reference
                hash_part = param_ref.split('_')[-1]

                param_defs[param_name] = {
                    'hash': hash_part,
                    'definition': param_data,
                    'filename': f"{param_ref}.yaml"
                }
            else:
                print(f"Warning: Parameter definition file not found: {param_file}")

        print(f"Loaded {len(param_defs)} parameter definitions from previous model")
        return param_defs

    def _compare_parameter_definitions(self, old_defs: Dict[str, Any],
                                     new_defs: Dict[str, Any]) -> Dict[str, ParameterChange]:
        """Compare two sets of parameter definitions."""
        changes = {}

        # Find all parameter names across both versions
        all_param_names = set(old_defs.keys()) | set(new_defs.keys())

        for param_name in all_param_names:
            old_info = old_defs.get(param_name)
            new_info = new_defs.get(param_name)

            old_hash = old_info['hash'] if old_info else None
            new_hash = new_info['hash'] if new_info else None
            old_definition = old_info['definition'] if old_info else None
            new_definition = new_info['definition'] if new_info else None

            change = ParameterChange(
                name=param_name,
                old_hash=old_hash,
                new_hash=new_hash,
                old_definition=old_definition,
                new_definition=new_definition
            )

            changes[param_name] = change

        return changes

    def compare_with_latest_model(self, current_param_definitions: Dict[str, Any], project_name: str) -> Optional[Dict[str, ParameterChange]]:
        """
        Compare current parameter definitions with the latest model in metadata repo.

        Args:
            current_param_definitions: Current model's parameter definitions
            project_name: Name of the project

        Returns:
            Dictionary of parameter changes, or None if no previous model found
        """
        # Find the most recent model for this project
        previous_model_hash = self._find_previous_model(project_name)
        if not previous_model_hash:
            return None

        # Load previous parameter definitions
        try:
            previous_definitions = self._load_previous_parameter_definitions(previous_model_hash)
        except Exception as e:
            print(f"Failed to load previous model definitions: {e}")
            return None

        # Compare definitions
        changes = self._compare_parameter_definitions(
            previous_definitions, current_param_definitions
        )

        return changes

    def classify_changes_interactively(self, changes: Dict[str, ParameterChange]) -> Dict[str, ParameterChange]:
        """Interactively classify parameter changes."""
        print("\n" + "="*80)
        print("PARAMETER IMPACT ANALYSIS - INTERACTIVE CLASSIFICATION")
        print("="*80)

        # Filter out unchanged parameters (these don't need classification)
        unchanged_changes = {name: change for name, change in changes.items()
                           if change.change_type == "unchanged"}

        # Auto-classify only unchanged parameters
        for change in unchanged_changes.values():
            change.classification = "unchanged"
            change.reason = "No changes detected"
            change.queued_for_extraction = False

        # All other changes need manual classification
        changes_requiring_classification = {name: change for name, change in changes.items()
                                          if change.change_type != "unchanged"}

        if not changes_requiring_classification:
            print("No parameter changes found - all parameters unchanged.")
            return changes

        print(f"Found {len(changes_requiring_classification)} parameters requiring manual classification:\n")

        # Show summary of changes first
        for i, (name, change) in enumerate(changes_requiring_classification.items(), 1):
            print(f"{i:2d}. {name} ({change.change_type}):")
            if change.change_type == "modified":
                specific_changes = change.detect_specific_changes()
                print(f"    Hash: {change.old_hash[:8]}... → {change.new_hash[:8]}...")
                print(f"    Changes: {', '.join(specific_changes) if specific_changes else 'Hash differs'}")
            elif change.change_type == "added":
                print(f"    New parameter (hash: {change.new_hash[:8]}...)")
            elif change.change_type == "deleted":
                print(f"    Deleted parameter (was hash: {change.old_hash[:8]}...)")
            print()

        # Interactive classification
        for i, (name, change) in enumerate(changes_requiring_classification.items(), 1):
            print(f"\n{'='*60}")
            print(f"Parameter {i}/{len(changes_requiring_classification)}: {name} ({change.change_type})")
            print(f"{'='*60}")

            print(f"Old hash: {change.old_hash or 'None'}")
            print(f"New hash: {change.new_hash or 'None'}")

            if change.change_type == "modified":
                specific_changes = change.detect_specific_changes()
                if specific_changes:
                    print(f"\nDetected changes:")
                    for change_desc in specific_changes:
                        print(f"  • {change_desc}")
            elif change.change_type == "added":
                print(f"\nThis is a new parameter that was added to the model.")
            elif change.change_type == "deleted":
                print(f"\nThis parameter was removed from the model.")

            print(f"\nClassification options:")
            print(f"  [S] Semantic - Requires new parameter extraction")
            print(f"  [Y] Syntactic - Can reuse existing extractions")
            print(f"  [V] View - Show detailed parameter definitions")
            print(f"  [Q] Quit - Exit classification (remaining will be marked as semantic)")

            while True:
                try:
                    choice = input(f"\nClassify '{name}': ").strip().upper()

                    if choice == 'S':
                        change.classification = "semantic"
                        change.reason = input("Reason (optional): ").strip() or "Semantic change requiring new extraction"
                        change.queued_for_extraction = True
                        break
                    elif choice == 'Y':
                        change.classification = "syntactic"
                        change.reason = input("Reason (optional): ").strip() or "Syntactic change, existing extractions can be reused"
                        change.queued_for_extraction = False
                        break
                    elif choice == 'V':
                        self._show_detailed_comparison(change)
                        continue
                    elif choice == 'Q':
                        print("Exiting classification. Remaining parameters will be marked as semantic.")
                        # Mark remaining as semantic
                        for remaining_name, remaining_change in list(changes_requiring_classification.items())[i:]:
                            if remaining_change.classification is None:
                                remaining_change.classification = "semantic"
                                remaining_change.reason = "Unclassified - marked as semantic by default"
                                remaining_change.queued_for_extraction = True
                        return changes
                    else:
                        print("Invalid choice. Please select S, Y, V, or Q.")
                        continue

                except (KeyboardInterrupt, EOFError):
                    print("\n\nInterrupted. Marking remaining parameters as semantic...")
                    for remaining_name, remaining_change in list(changes_requiring_classification.items())[i-1:]:
                        if remaining_change.classification is None:
                            remaining_change.classification = "semantic"
                            remaining_change.reason = "Interrupted - marked as semantic by default"
                            remaining_change.queued_for_extraction = True
                    return changes

            print(f"✓ Classified as: {change.classification}")

        print(f"\n{'='*60}")
        print("CLASSIFICATION COMPLETE")
        print(f"{'='*60}")

        # Show summary
        classifications = {}
        for change in changes.values():
            cls = change.classification or "unclassified"
            classifications[cls] = classifications.get(cls, 0) + 1

        for cls, count in classifications.items():
            queued_count = len([c for c in changes.values()
                              if c.classification == cls and c.queued_for_extraction])
            print(f"{cls.capitalize():>12}: {count:2d} parameters ({queued_count} queued for extraction)")

        return changes

    def _show_detailed_comparison(self, change: ParameterChange):
        """Show detailed side-by-side comparison of parameter definitions."""
        print(f"\n{'─'*80}")
        print(f"DETAILED COMPARISON: {change.name}")
        print(f"{'─'*80}")

        if not change.old_definition or not change.new_definition:
            print("Cannot show detailed comparison - missing definition data")
            return

        old_param = change.old_definition.get('parameter_definition', {})
        new_param = change.new_definition.get('parameter_definition', {})

        # Show key fields side by side
        fields = ['value', 'units', 'notes', 'canonical_scale']

        print(f"{'Field':<20} {'Old Version':<30} {'New Version':<30}")
        print(f"{'-'*20} {'-'*30} {'-'*30}")

        for field in fields:
            old_val = str(old_param.get(field, 'N/A'))[:28]
            new_val = str(new_param.get(field, 'N/A'))[:28]
            changed = "✓" if old_param.get(field) != new_param.get(field) else " "
            print(f"{field:<20} {old_val:<30} {new_val:<30} {changed}")

        # Show model context summary
        old_context = old_param.get('model_context', [])
        new_context = new_param.get('model_context', [])
        context_changed = "✓" if old_context != new_context else " "
        print(f"{'model_context':<20} {f'{len(old_context)} entries':<30} {f'{len(new_context)} entries':<30} {context_changed}")

        print(f"{'─'*80}\n")


    def generate_extraction_csv(self, changes: Dict[str, ParameterChange],
                              project_name: str, output_dir: Path) -> Optional[str]:
        """Generate extraction input CSV for parameters that need new extraction."""
        # Filter parameters that need extraction
        params_for_extraction = [
            change for change in changes.values()
            if change.queued_for_extraction
        ]

        if not params_for_extraction:
            print("No parameters queued for extraction - skipping CSV generation")
            return None

        print(f"Generating extraction CSV for {len(params_for_extraction)} parameters...")

        # Create data directory
        data_dir = output_dir / "data"
        data_dir.mkdir(parents=True, exist_ok=True)

        # Determine cancer type from project name (same logic as model_commit.py)
        if "pdac" in project_name.lower():
            cancer_type = "PDAC"
        elif "tnbc" in project_name.lower():
            cancer_type = "TNBC"
        else:
            cancer_type = "UNKNOWN"

        # Build CSV data
        csv_data = []
        for change in params_for_extraction:
            csv_data.append({
                "cancer_type": cancer_type,
                "parameter_name": change.name,
                "definition_hash": change.new_hash,
                "change_type": change.change_type,
                "classification": change.classification
            })

        # Create DataFrame and save CSV
        df = pd.DataFrame(csv_data)
        csv_filename = f"{project_name}_extraction_input.csv"
        csv_file = data_dir / csv_filename

        df.to_csv(csv_file, index=False)

        print(f"Generated extraction CSV: {csv_filename}")
        print(f"  Parameters: {len(csv_data)}")
        print(f"  Cancer type: {cancer_type}")

        return csv_filename

    def save_impact_analysis(self, changes: Dict[str, ParameterChange],
                           current_commit: str, project_name: str,
                           previous_model_hash: Optional[str],
                           output_dir: Path) -> str:
        """Save impact analysis results for audit trail."""
        # Create impact analyses directory
        impact_dir = output_dir / "impact_analyses"
        impact_dir.mkdir(parents=True, exist_ok=True)

        # Build impact analysis data
        analysis_data = {
            "impact_analysis": {
                "current_model": current_commit,
                "previous_model": previous_model_hash,
                "project_name": project_name,
                "analysis_date": datetime.now().isoformat(),
                "parameter_changes": []
            }
        }

        # Add parameter changes
        for name, change in changes.items():
            change_data = {
                "name": name,
                "change_type": change.change_type,
                "old_hash": change.old_hash,
                "new_hash": change.new_hash,
                "classification": change.classification,
                "reason": change.reason,
                "queued_for_extraction": change.queued_for_extraction
            }

            # Add specific changes if available
            if change.change_type == "modified":
                change_data["specific_changes"] = change.detect_specific_changes()

            analysis_data["impact_analysis"]["parameter_changes"].append(change_data)

        # Save analysis file
        analysis_filename = f"impact_analysis_{current_commit[:8]}.yaml"
        analysis_file = impact_dir / analysis_filename

        with open(analysis_file, 'w') as f:
            yaml.dump(analysis_data, f, default_flow_style=False, sort_keys=False)

        print(f"Saved impact analysis: {analysis_filename}")

        # Print summary
        summary = {
            "added": len([c for c in changes.values() if c.change_type == "added"]),
            "deleted": len([c for c in changes.values() if c.change_type == "deleted"]),
            "modified": len([c for c in changes.values() if c.change_type == "modified"]),
            "unchanged": len([c for c in changes.values() if c.change_type == "unchanged"]),
            "semantic": len([c for c in changes.values() if c.classification == "semantic"]),
            "syntactic": len([c for c in changes.values() if c.classification == "syntactic"]),
            "queued": len([c for c in changes.values() if c.queued_for_extraction])
        }

        print(f"\nImpact Analysis Summary:")
        print(f"  Added: {summary['added']}, Deleted: {summary['deleted']}, Modified: {summary['modified']}, Unchanged: {summary['unchanged']}")
        print(f"  Semantic: {summary['semantic']}, Syntactic: {summary['syntactic']}")
        print(f"  Queued for extraction: {summary['queued']}")

        return analysis_filename


def main():
    """Command-line interface for parameter impact analysis."""
    parser = argparse.ArgumentParser(description="Parameter Impact Analysis Tool")
    parser.add_argument("--project-repo", default=".",
                       help="Path to project repository (default: current directory)")
    parser.add_argument("--model-script", required=True,
                       help="Model script path relative to project repo")
    parser.add_argument("--metadata-repo", default="../qsp-metadata-storage",
                       help="Path to metadata repository")
    parser.add_argument("--current-model",
                       help="Current model commit hash (default: HEAD)")
    parser.add_argument("--output-dir",
                       help="Output directory for results (default: metadata repo)")

    args = parser.parse_args()

    # Initialize analyzer
    try:
        analyzer = ParameterImpactAnalyzer(args.metadata_repo)
    except ValueError as e:
        print(f"Error: {e}")
        return 1

    # Determine output directory
    if args.output_dir:
        output_dir = Path(args.output_dir)
    else:
        output_dir = Path(args.metadata_repo)

    try:
        # Analyze parameter changes
        changes, current_commit = analyzer.analyze_from_commit(
            args.project_repo,
            args.model_script,
            args.current_model
        )

        # Classify changes interactively
        changes = analyzer.classify_changes_interactively(changes)

        # Generate extraction CSV
        project_name = Path(args.project_repo).resolve().name
        extraction_csv = analyzer.generate_extraction_csv(changes, project_name, output_dir)

        # Save impact analysis
        previous_model_hash = analyzer._find_previous_model(project_name)
        analysis_file = analyzer.save_impact_analysis(
            changes, current_commit, project_name, previous_model_hash, output_dir
        )

        print(f"\n✓ Parameter impact analysis completed!")
        print(f"✓ Impact analysis saved: {analysis_file}")
        if extraction_csv:
            print(f"✓ Extraction CSV generated: {extraction_csv}")
        else:
            print(f"✓ No parameters queued for extraction")

        return 0

    except Exception as e:
        print(f"\n✗ Parameter impact analysis failed: {e}")
        import traceback
        print("\nFull traceback:")
        traceback.print_exc()
        return 1


if __name__ == "__main__":
    sys.exit(main())