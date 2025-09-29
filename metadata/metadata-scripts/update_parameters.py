#!/usr/bin/env python3
"""
Update parameter storage based on current model context.

This script synchronizes parameter definitions from the current model with
the parameter study storage (qsp-metadata-storage). It identifies:
- Parameters with existing calibration studies (matching name + context)
- New parameters needing study extraction
- Parameters where context has changed (requiring review)

Workflow:
1. Export current model context (parameter definitions + hashes)
2. For each parameter, check storage for matching context
3. Parameters without matches → add to extraction list
4. User reviews extraction list → trigger LLM workflow
5. Store extracted studies in qsp-metadata-storage

Usage:
    python update_parameters.py --project <project_repo> \\
                                 --model <model_script> \\
                                 --storage <storage_repo>

Example:
    python update_parameters.py \\
        --project ~/Projects/qspio-pdac \\
        --model model/PKPD_nivo_ipi.m \\
        --storage ~/Projects/qsp-metadata-storage
"""

import os
import sys
import glob
import yaml
import argparse
from pathlib import Path
from datetime import datetime
from typing import Dict, List, Any, Tuple

# Add scripts directory to path for imports
scripts_dir = Path(__file__).parent
sys.path.insert(0, str(scripts_dir))

from export_model_definitions import ModelDefinitionExporter
from hash_utils import compute_definition_hash


class ParameterStorageUpdater:
    """Synchronize model parameters with calibration study storage."""

    def __init__(self, project_repo: str, model_script: str, storage_repo: str):
        """
        Initialize the updater.

        Args:
            project_repo: Path to project repository (e.g., qspio-pdac)
            model_script: Relative path to model script within project repo
            storage_repo: Path to qsp-metadata-storage repository
        """
        self.project_repo = Path(project_repo).resolve()
        self.model_script = model_script
        self.storage_repo = Path(storage_repo).resolve()
        self.storage_params_dir = self.storage_repo / "parameters"

        # Validate paths
        if not self.project_repo.exists():
            raise ValueError(f"Project repository does not exist: {project_repo}")
        if not self.storage_repo.exists():
            raise ValueError(f"Storage repository does not exist: {storage_repo}")

        # Ensure parameters directory exists
        self.storage_params_dir.mkdir(parents=True, exist_ok=True)

    def update(self) -> Tuple[List[Dict], List[Dict]]:
        """
        Main update workflow.

        Returns:
            Tuple of (has_matches, needs_extraction)
            - has_matches: Parameters with existing calibration studies
            - needs_extraction: Parameters needing study extraction
        """
        print("="*60)
        print("Parameter Storage Update")
        print("="*60)

        # Step 1: Export current model context
        print("\nStep 1: Exporting model context...")
        print(f"  Project: {self.project_repo}")
        print(f"  Model: {self.model_script}")

        exporter = ModelDefinitionExporter(self.project_repo, self.model_script)
        param_defs, _ = exporter.export_definitions()

        print(f"  Found {len(param_defs)} parameters in model")

        # Step 2: Check each parameter against storage
        print("\nStep 2: Checking for existing calibration studies...")
        has_matches = []
        needs_extraction = []

        for param_name, param_info in param_defs.items():
            context_hash = param_info['hash'][:8]  # Use short hash (8 chars)

            # Find studies matching both name and context
            matching_studies = self._find_matching_studies(param_name, context_hash)

            if matching_studies:
                has_matches.append({
                    'parameter': param_name,
                    'context_hash': context_hash,
                    'num_studies': len(matching_studies),
                    'studies': matching_studies
                })
                print(f"  ✓ {param_name}: {len(matching_studies)} study/studies found")

            else:
                # Check if parameter exists with different context
                all_studies = self._find_all_studies_for_parameter(param_name)

                if all_studies:
                    print(f"  ! {param_name}: Context changed ({len(all_studies)} old studies)")
                    needs_extraction.append({
                        'parameter': param_name,
                        'context_hash': context_hash,
                        'definition': param_info['definition'],
                        'reason': 'context_changed',
                        'old_studies': all_studies
                    })
                else:
                    print(f"  ✗ {param_name}: No studies found (new parameter)")
                    needs_extraction.append({
                        'parameter': param_name,
                        'context_hash': context_hash,
                        'definition': param_info['definition'],
                        'reason': 'new_parameter',
                        'old_studies': []
                    })

        # Step 3: Summary and output
        self._print_summary(has_matches, needs_extraction)

        if needs_extraction:
            output_file = self.project_repo / "parameters_to_extract.yaml"
            self._save_extraction_list(needs_extraction, output_file)
            print(f"\nExtraction list saved to: {output_file}")
            print("Review and run LLM workflow to extract studies for these parameters.")

        return has_matches, needs_extraction

    def _find_matching_studies(self, param_name: str, context_hash: str) -> List[Dict]:
        """
        Find studies matching both parameter name and context hash.

        Args:
            param_name: Parameter name
            context_hash: Short hash (8 chars) of model context

        Returns:
            List of matching study data dictionaries
        """
        pattern = f"{param_name}_*_{context_hash}.yaml"
        search_path = self.storage_params_dir / pattern
        matches = glob.glob(str(search_path))

        studies = []
        for filepath in matches:
            try:
                with open(filepath, 'r') as f:
                    study = yaml.safe_load(f)
                    study['_filepath'] = filepath  # Add filepath for reference
                    studies.append(study)
            except Exception as e:
                print(f"    Warning: Could not load {filepath}: {e}")

        return studies

    def _find_all_studies_for_parameter(self, param_name: str) -> List[Dict]:
        """
        Find all studies for a parameter regardless of context.

        Args:
            param_name: Parameter name

        Returns:
            List of dicts with 'file', 'context_hash', 'study' keys
        """
        pattern = f"{param_name}_*.yaml"
        search_path = self.storage_params_dir / pattern
        matches = glob.glob(str(search_path))

        studies = []
        for filepath in matches:
            try:
                with open(filepath, 'r') as f:
                    study = yaml.safe_load(f)
                    studies.append({
                        'file': filepath,
                        'context_hash': study.get('context_hash', 'unknown'),
                        'study': study
                    })
            except Exception as e:
                print(f"    Warning: Could not load {filepath}: {e}")

        return studies

    def _print_summary(self, has_matches: List[Dict], needs_extraction: List[Dict]):
        """Print summary of update results."""
        print(f"\n{'='*60}")
        print("Summary:")
        print(f"  Parameters with calibration: {len(has_matches)}")
        print(f"  Parameters needing extraction: {len(needs_extraction)}")

        if needs_extraction:
            new_params = sum(1 for x in needs_extraction if x['reason'] == 'new_parameter')
            context_changed = sum(1 for x in needs_extraction if x['reason'] == 'context_changed')
            print(f"    - New parameters: {new_params}")
            print(f"    - Context changed: {context_changed}")

        print(f"{'='*60}")

    def _save_extraction_list(self, needs_extraction: List[Dict], output_file: Path):
        """
        Save list of parameters needing extraction to YAML file.

        Args:
            needs_extraction: List of parameters needing extraction
            output_file: Output file path
        """
        # Prepare output with cleaner format
        output_data = {
            'metadata': {
                'generated_date': datetime.now().isoformat(),
                'project': str(self.project_repo),
                'model_script': self.model_script,
                'total_parameters': len(needs_extraction)
            },
            'parameters': []
        }

        for item in needs_extraction:
            param_entry = {
                'parameter_name': item['parameter'],
                'context_hash': item['context_hash'],
                'reason': item['reason'],
                'parameter_definition': item['definition']['parameter_definition'],
                'model_context': item['definition']['parameter_definition'].get('model_context', [])
            }

            if item.get('old_studies'):
                param_entry['old_studies_count'] = len(item['old_studies'])
                param_entry['old_context_hashes'] = list(set(
                    s['context_hash'] for s in item['old_studies']
                ))

            output_data['parameters'].append(param_entry)

        with open(output_file, 'w') as f:
            yaml.dump(output_data, f, default_flow_style=False, sort_keys=False, allow_unicode=True)


def main():
    """Main entry point."""
    parser = argparse.ArgumentParser(
        description='Update parameter storage based on current model context',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__
    )

    parser.add_argument(
        '--project',
        required=True,
        help='Path to project repository (e.g., ~/Projects/qspio-pdac)'
    )

    parser.add_argument(
        '--model',
        required=True,
        help='Relative path to model script within project repo (e.g., model/PKPD_nivo_ipi.m)'
    )

    parser.add_argument(
        '--storage',
        required=True,
        help='Path to qsp-metadata-storage repository'
    )

    parser.add_argument(
        '--verbose',
        action='store_true',
        help='Enable verbose output'
    )

    args = parser.parse_args()

    try:
        updater = ParameterStorageUpdater(
            project_repo=args.project,
            model_script=args.model,
            storage_repo=args.storage
        )

        has_matches, needs_extraction = updater.update()

        # Exit code: 0 if all parameters have matches, 1 if some need extraction
        sys.exit(0 if not needs_extraction else 1)

    except Exception as e:
        print(f"\nError: {e}", file=sys.stderr)
        if args.verbose:
            import traceback
            traceback.print_exc()
        sys.exit(2)


if __name__ == "__main__":
    main()