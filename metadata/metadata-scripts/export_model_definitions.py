#!/usr/bin/env python3
"""
Export model definitions from SimBiology model.

This script extracts parameter and species definitions from a SimBiology model
and generates YAML definition files with content-based hashes.
"""

import os
import sys
import json
import yaml
import pandas as pd
import subprocess
import tempfile
import shutil
from pathlib import Path
from typing import Dict, List, Any, Tuple, Optional
from datetime import datetime

# Add scripts directory to path for imports
scripts_dir = Path(__file__).parent
sys.path.insert(0, str(scripts_dir))

from hash_utils import compute_definition_hash, generate_filename


class ModelDefinitionExporter:
    """Exports parameter and species definitions from SimBiology models."""

    def __init__(self, project_repo: str, model_script: str):
        """
        Initialize the exporter.

        Args:
            project_repo: Path to project repository (e.g., qspio-pdac)
            model_script: Relative path to model script within project repo
        """
        self.project_repo = Path(project_repo).resolve()
        self.model_script = model_script
        self.temp_dir = None

        # Validate project repo exists
        if not self.project_repo.exists():
            raise ValueError(f"Project repository does not exist: {project_repo}")

    def export_definitions(self, output_dir: Optional[str] = None) -> Tuple[Dict[str, Any], Dict[str, Any]]:
        """
        Export parameter and species definitions from the model.

        Args:
            output_dir: Optional output directory for definitions

        Returns:
            Tuple of (parameter_definitions, species_definitions) dicts
            Each dict maps name -> {definition: dict, hash: str, filename: str}
        """
        print(f"Exporting definitions from {self.project_repo}")

        # Create temporary directory for MATLAB output
        self.temp_dir = tempfile.mkdtemp(prefix="model_export_")

        try:
            # Run MATLAB to export model data
            self._run_matlab_export()

            # Load exported data
            simbio_params_df = self._load_simbio_parameters()
            simbio_species_df = self._load_simbio_species()
            model_context_df = self._load_model_context()

            # Generate parameter definitions only (no species definitions)
            # These are intermediary YAML files for CSV generation
            param_definitions = self._generate_parameter_definitions(
                simbio_params_df,
                model_context_df,
                simbio_species_df
            )

            # Save definitions if output directory specified
            if output_dir:
                self._save_definitions(param_definitions, output_dir)

            return param_definitions

        finally:
            # Clean up temporary directory
            if self.temp_dir and Path(self.temp_dir).exists():
                shutil.rmtree(self.temp_dir)

    def _run_matlab_export(self):
        """Run MATLAB to export model data."""
        print("Running MATLAB to export model data...")

        # Get the path to the MATLAB export script
        scripts_dir = Path(__file__).parent
        export_script = scripts_dir / "export_model_definitions.m"

        if not export_script.exists():
            raise FileNotFoundError(f"MATLAB export script not found: {export_script}")

        # Create MATLAB command to run the export function
        model_script_path = str(self.project_repo / self.model_script)
        matlab_cmd = f"addpath('{scripts_dir}'); export_model_definitions('{model_script_path}', '{self.temp_dir}')"

        # Change to project directory and run MATLAB
        result = subprocess.run([
            "matlab", "-batch", matlab_cmd
        ], capture_output=True, text=True, cwd=str(self.project_repo))

        if result.returncode != 0:
            raise RuntimeError(f"MATLAB export failed: {result.stderr}")

        print("MATLAB export completed successfully")

    def _load_simbio_parameters(self) -> pd.DataFrame:
        """Load simbio_parameters.csv from MATLAB export."""
        params_file = Path(self.temp_dir) / "simbio_parameters.csv"
        if not params_file.exists():
            raise FileNotFoundError(f"MATLAB did not generate {params_file}")

        return pd.read_csv(params_file)

    def _load_simbio_species(self) -> pd.DataFrame:
        """Load simbio_species.csv from MATLAB export."""
        species_file = Path(self.temp_dir) / "simbio_species.csv"
        if not species_file.exists():
            raise FileNotFoundError(f"MATLAB did not generate {species_file}")

        return pd.read_csv(species_file)

    def _load_model_context(self) -> pd.DataFrame:
        """Load model_context.csv from MATLAB export."""
        context_file = Path(self.temp_dir) / "model_context.csv"
        if not context_file.exists():
            raise FileNotFoundError(f"MATLAB did not generate {context_file}")

        return pd.read_csv(context_file)

    def _load_parameter_file_descriptions(self) -> Dict[str, str]:
        """Load parameter descriptions from parameters_core.m file.

        Parses the MATLAB parameter file to extract Notes for parameters
        that may not be in the SimBiology model (e.g., intermediate calculation values).

        Returns:
            Dict mapping parameter name -> description
        """
        descriptions = {}

        # Find parameters_core.m in the project
        param_file = self.project_repo / "core" / "base" / "parameters_core.m"
        if not param_file.exists():
            print(f"Warning: parameters_core.m not found at {param_file}")
            return descriptions

        try:
            with open(param_file, 'r') as f:
                content = f.read()

            # Parse parameter definitions
            # Pattern: params.PARAM_NAME.Notes = 'description';
            import re
            pattern = r"params\.(\w+)\.Notes\s*=\s*['\"]([^'\"]*)['\"]"
            matches = re.findall(pattern, content)

            for param_name, description in matches:
                descriptions[param_name] = description

            print(f"      Loaded {len(descriptions)} parameter descriptions from parameters_core.m")

        except Exception as e:
            print(f"Warning: Could not parse parameters_core.m: {e}")

        return descriptions

    def _generate_parameter_definitions(self, simbio_params_df: pd.DataFrame,
                                       model_context_df: pd.DataFrame,
                                       simbio_species_df: pd.DataFrame) -> Dict[str, Any]:
        """Generate parameter definition dictionaries.

        These are intermediary YAML files that will be processed to create
        the CSV list for LLM workflows.
        """
        param_definitions = {}

        # Create lookup dictionaries for descriptions
        # Parameters: name -> description
        param_descriptions = dict(zip(simbio_params_df['Name'], simbio_params_df['Notes']))

        # Species: need to handle both "Species" and "Compartment.Species" lookups
        species_descriptions = {}
        for _, row in simbio_species_df.iterrows():
            species_name = row['Name']
            compartment = row['Compartment']
            description = row['Notes']

            # Store under both names
            species_descriptions[species_name] = description
            if pd.notna(compartment):
                qualified_name = f"{compartment}.{species_name}"
                species_descriptions[qualified_name] = description

        # Also extract species and compartments from model_context with their descriptions
        # This captures compartments (like V_C, V_P, V_T) which aren't in simbio_species_df
        unique_species_and_compartments = self._extract_unique_species(model_context_df)
        for name, info in unique_species_and_compartments.items():
            # Only add if not already present (simbio_species takes priority)
            if name not in species_descriptions:
                species_descriptions[name] = info.get("description", "")

        # Load parameter definitions from parameters_core.m as fallback
        # For parameters in derived_from that aren't in the model
        param_file_descriptions = self._load_parameter_file_descriptions()

        for _, param_row in simbio_params_df.iterrows():
            param_name = param_row['Name']

            # Get derivedFrom list - this is comma-separated list of parent parameter names
            derived_from_str = param_row.get('DerivedFrom', param_name)
            if pd.isna(derived_from_str):
                derived_from_list = [param_name]
            else:
                derived_from_list = [p.strip() for p in str(derived_from_str).split(',')]

            # Get model context entries for ALL parameters in derivedFrom list
            # PLUS the current parameter name (in case it was renamed after UserData was set)
            # This allows composite/renamed parameters to track their original contexts
            search_names = list(set(derived_from_list + [param_name]))
            param_context = model_context_df[
                model_context_df['Parameter'].isin(search_names)
            ].to_dict('records')

            # Create parameter definition (no value - that goes in parameter estimates)
            # Note: These YAMLs are intermediary files for generating CSV lists
            definition = {
                "parameter_definition": {
                    "name": param_name,
                    "units": param_row['Units'],
                    "description": str(param_row['Notes']) if pd.notna(param_row['Notes']) else "",
                    "derived_from": derived_from_list,  # Track parent parameters for matching
                    "model_context": self._process_model_context(
                        param_context,
                        param_descriptions,
                        param_file_descriptions,
                        species_descriptions,
                        derived_from_list
                    )
                }
            }

            # Compute hash
            content_hash = compute_definition_hash(definition["parameter_definition"], "parameter")
            filename = generate_filename(param_name, content_hash)

            param_definitions[param_name] = {
                "definition": definition,
                "hash": content_hash,
                "filename": filename
            }

        return param_definitions

    def _generate_species_definitions(self, simbio_species_df: pd.DataFrame) -> Dict[str, Any]:
        """Generate species definition dictionaries."""
        species_definitions = {}

        for _, species_row in simbio_species_df.iterrows():
            species_name = species_row['Name']
            compartment_name = str(species_row['Compartment']) if pd.notna(species_row['Compartment']) else "unknown"

            # Create species definition using actual SimBiology data
            definition = {
                "species_definition": {
                    "name": species_name,
                    "compartment": compartment_name,
                    "units": species_row['Units'] if pd.notna(species_row['Units']) else "dimensionless",
                    "description": str(species_row['Notes']) if pd.notna(species_row['Notes']) else "",
                    "tags": self._infer_species_tags(species_name, species_row)
                }
            }

            # Compute hash
            content_hash = compute_definition_hash(definition["species_definition"], "species")

            # Generate filename with compartment prefix
            clean_species_name = species_name.replace(".", "_")
            clean_compartment_name = compartment_name.replace(".", "_")
            filename = generate_filename(f"{clean_compartment_name}_{clean_species_name}", content_hash)

            species_definitions[species_name] = {
                "definition": definition,
                "hash": content_hash,
                "filename": filename
            }

        return species_definitions

    def _process_model_context(self, context_entries: List[Dict],
                               param_descriptions: Dict[str, str],
                               param_file_descriptions: Dict[str, str],
                               species_descriptions: Dict[str, str],
                               derived_from_list: List[str]) -> List[Dict[str, Any]]:
        """Process model context entries with full descriptions.

        Includes descriptions for:
        - other_parameters: All parameters appearing in the reaction/rule
        - other_species: All species appearing in the reaction/rule
        - derived_from: All parent parameters this parameter is derived from

        Looks up descriptions from:
        1. SimBiology model parameters (param_descriptions)
        2. parameters_core.m file (param_file_descriptions) - fallback
        3. SimBiology model species (species_descriptions)
        """
        processed = []

        for entry in context_entries:
            # Helper function to clean NaN values
            def clean_value(value, default=""):
                if pd.isna(value):
                    return default
                return str(value) if value is not None else default

            # Process other parameters with descriptions
            # Check model first, then parameter file
            other_params = self._parse_list_string(entry.get("OtherParameters", "[]"))
            other_params_with_desc = []
            for pname in other_params:
                desc = param_descriptions.get(pname, "")
                if not desc or pd.isna(desc):
                    desc = param_file_descriptions.get(pname, "")
                other_params_with_desc.append({
                    "name": pname,
                    "description": str(desc) if pd.notna(desc) else ""
                })

            # Process other species with descriptions
            # Check model first, then parameter file as fallback (for compartments defined as parameters)
            species_list = self._extract_species_from_json(entry.get("OtherSpeciesWithNotes", "[]"))
            other_species_with_desc = []
            for sname in species_list:
                desc = species_descriptions.get(sname, "")
                if not desc or pd.isna(desc):
                    # Fallback to parameter file (e.g., for compartments like V_C, V_P)
                    desc = param_file_descriptions.get(sname, "")
                other_species_with_desc.append({
                    "name": sname,
                    "description": str(desc) if pd.notna(desc) else ""
                })

            processed_entry = {
                "reaction": clean_value(entry.get("Reaction")),
                "reaction_rate": clean_value(entry.get("ReactionRate")),
                "rule": clean_value(entry.get("Rule")),
                "rule_type": clean_value(entry.get("RuleType")),
                "other_parameters": other_params_with_desc,
                "other_species": other_species_with_desc
            }
            processed.append(processed_entry)

        # Add derived_from parameter descriptions at the top level
        # (not per-reaction, since this applies to the whole parameter)
        # Check model first, then parameter file
        derived_from_with_desc = []
        for pname in derived_from_list:
            desc = param_descriptions.get(pname, "")
            if not desc or pd.isna(desc):
                desc = param_file_descriptions.get(pname, "")
            derived_from_with_desc.append({
                "name": pname,
                "description": str(desc) if pd.notna(desc) else ""
            })

        # Return context with derived_from info included
        return {
            "derived_from_context": derived_from_with_desc,
            "reactions_and_rules": processed
        }

    def _update_cross_references(self, param_definitions: Dict[str, Any], species_definitions: Dict[str, Any]):
        """Update other_parameters and other_species to include name:hash references."""

        # Create lookup dictionaries
        param_name_to_hash = {name: info['hash'][:8] for name, info in param_definitions.items()}
        species_name_to_hash = {name: info['hash'][:8] for name, info in species_definitions.items()}

        print(f"      Debug: Found {len(param_name_to_hash)} parameters for lookup")
        print(f"      Debug: Found {len(species_name_to_hash)} species for lookup")

        # Show a few samples
        param_samples = list(param_name_to_hash.items())[:3]
        species_samples = list(species_name_to_hash.items())[:3]
        print(f"      Debug: Sample param hashes: {param_samples}")
        print(f"      Debug: Sample species hashes: {species_samples}")

        # Update parameter definitions
        for param_name, param_info in param_definitions.items():
            self._update_definition_cross_refs(
                param_info['definition']['parameter_definition'],
                param_name_to_hash,
                species_name_to_hash
            )
            # NOTE: Do NOT recompute hash after updating cross-references!
            # The initial hashes are used for cross-referencing and must remain stable.

        # Update species definitions
        for species_name, species_info in species_definitions.items():
            self._update_definition_cross_refs(
                species_info['definition']['species_definition'],
                param_name_to_hash,
                species_name_to_hash
            )
            # NOTE: Do NOT recompute hash after updating cross-references!
            # The initial hashes are used for cross-referencing and must remain stable.

    def _update_definition_cross_refs(self, definition: Dict[str, Any],
                                    param_name_to_hash: Dict[str, str],
                                    species_name_to_hash: Dict[str, str]):
        """Update a single definition's cross-references."""
        if 'model_context' not in definition:
            return

        updates_made = 0
        for context_entry in definition['model_context']:
            # Update other_parameters with name:hash format
            if 'other_parameters' in context_entry:
                updated_params = []
                for param_name in context_entry['other_parameters']:
                    if param_name in param_name_to_hash:
                        updated_params.append(f"{param_name}:{param_name_to_hash[param_name]}")
                        updates_made += 1
                    else:
                        updated_params.append(param_name)  # Keep original if hash not found
                context_entry['other_parameters'] = updated_params

            # Update other_species with name:hash format
            if 'other_species' in context_entry:
                updated_species = []
                for species_name in context_entry['other_species']:
                    if species_name in species_name_to_hash:
                        updated_species.append(f"{species_name}:{species_name_to_hash[species_name]}")
                        updates_made += 1
                    else:
                        updated_species.append(species_name)  # Keep original if hash not found
                context_entry['other_species'] = updated_species

        if updates_made > 0:
            print(f"        Debug: Made {updates_made} cross-reference updates for {definition.get('name', 'unknown')}")

    def _parse_list_string(self, list_str: str) -> List[str]:
        """Parse a string representation of a list."""
        try:
            # Handle both Python-style ['a', 'b'] and JSON-style ["a", "b"]
            list_str = str(list_str).replace("'", '"')
            return json.loads(list_str)
        except (json.JSONDecodeError, ValueError):
            return []

    def _extract_species_from_json(self, species_json: str) -> List[str]:
        """Extract species names from OtherSpeciesWithNotes JSON."""
        try:
            species_list = json.loads(str(species_json))
            return [item.get("name", "") for item in species_list if isinstance(item, dict)]
        except (json.JSONDecodeError, ValueError):
            return []

    def _extract_unique_species(self, model_context_df: pd.DataFrame) -> Dict[str, Dict[str, Any]]:
        """Extract unique species from model context with their metadata."""
        unique_species = {}

        for _, row in model_context_df.iterrows():
            try:
                species_list = json.loads(str(row["OtherSpeciesWithNotes"]))
                for item in species_list:
                    if isinstance(item, dict) and "name" in item:
                        name = item["name"]
                        if name not in unique_species:
                            unique_species[name] = {
                                "description": item.get("notes", ""),
                                "compartment": item.get("compartment", ""),
                                "units": "dimensionless"  # Default
                            }
            except (json.JSONDecodeError, ValueError):
                continue

        return unique_species

    def _get_species_context(self, species_name: str, model_context_df: pd.DataFrame) -> List[Dict[str, Any]]:
        """Get model context entries relevant to a species."""
        context = []

        # Helper function to clean NaN values (same as in _process_model_context)
        def clean_value(value, default=""):
            if pd.isna(value):
                return default
            return str(value) if value is not None else default

        for _, row in model_context_df.iterrows():
            try:
                species_list = json.loads(str(row["OtherSpeciesWithNotes"]))
                species_names = [item.get("name", "") for item in species_list if isinstance(item, dict)]

                if species_name in species_names:
                    context.append({
                        "reaction": clean_value(row.get("Reaction")),
                        "reaction_rate": clean_value(row.get("ReactionRate")),
                        "rule": clean_value(row.get("Rule")),
                        "rule_type": clean_value(row.get("RuleType")),
                        "other_parameters": self._parse_list_string(row.get("OtherParameters", "[]")),
                        "other_species": self._extract_species_from_json(row.get("OtherSpeciesWithNotes", "[]"))
                    })
            except (json.JSONDecodeError, ValueError):
                continue

        return context

    def _infer_canonical_scale(self, param_row: pd.Series) -> str:
        """Infer canonical scale for parameter."""
        # Simple heuristic based on parameter name and value
        param_name = param_row['Name'].lower()
        value = param_row['Value']

        if 'rate' in param_name or 'k_' in param_name:
            return "log"
        elif isinstance(value, (int, float)) and value > 0:
            if value < 0.01 or value > 100:
                return "log"

        return "linear"

    def _infer_parameter_tags(self, param_name: str, param_row: pd.Series) -> List[str]:
        """Infer tags for parameter based on name and properties."""
        tags = []
        name_lower = param_name.lower()

        # Process-based tags
        if any(x in name_lower for x in ['death', 'clear', 'kill']):
            tags.append("process:cell_death")
        elif any(x in name_lower for x in ['prolif', 'birth', 'growth']):
            tags.append("process:proliferation")
        elif any(x in name_lower for x in ['bind', 'assoc']):
            tags.append("process:binding")

        # Compartment tags
        if '_T' in param_name or 'tumor' in name_lower:
            tags.append("compartment:tumor")
        elif '_LN' in param_name or 'lymph' in name_lower:
            tags.append("compartment:lymph_node")

        # Kinetics tags
        if param_name.startswith('k_') or 'rate' in name_lower:
            tags.append("kinetics:first_order")

        return tags

    def _infer_species_tags(self, species_name: str, species_info) -> List[str]:
        """Infer tags for species based on name and properties."""
        tags = []
        name_lower = species_name.lower()

        # Cell type tags
        if any(x in name_lower for x in ['cd8', 't_cell']):
            tags.append("cell_type:CD8_T_cell")
        elif any(x in name_lower for x in ['cd4']):
            tags.append("cell_type:CD4_T_cell")
        elif any(x in name_lower for x in ['cancer', 'tumor']):
            tags.append("cell_type:cancer_cell")
        elif any(x in name_lower for x in ['apc']):
            tags.append("cell_type:APC")

        # System tags
        if any(x in name_lower for x in ['immune', 'cd8', 'cd4', 't_cell', 'apc']):
            tags.append("system:immune")

        # Species tag
        tags.append("species:human")

        # Compartment from species name
        if species_name.startswith("V_T."):
            tags.append("compartment:tumor")
        elif species_name.startswith("V_LN."):
            tags.append("compartment:lymph_node")

        return tags

    def _save_definitions(self, param_definitions: Dict[str, Any], output_dir: str):
        """Save parameter definition files to output directory.

        These are intermediary YAML files that will be processed to create
        CSV lists for LLM workflows.
        """
        output_path = Path(output_dir)

        # Create output directory
        param_dir = output_path / "parameter_definitions"
        param_dir.mkdir(parents=True, exist_ok=True)

        # Save parameter definitions
        for name, info in param_definitions.items():
            file_path = param_dir / info["filename"]
            with open(file_path, 'w') as f:
                yaml.dump(info["definition"], f, default_flow_style=False, sort_keys=False)

        print(f"Saved {len(param_definitions)} parameter definitions to {param_dir}")


def main():
    """Command-line interface for model definition export."""
    import argparse

    parser = argparse.ArgumentParser(description="Export model definitions from SimBiology")
    parser.add_argument("project_repo", help="Path to project repository")
    parser.add_argument("model_script", help="Model script path (relative to project repo)")
    parser.add_argument("-o", "--output", help="Output directory for definition files")

    args = parser.parse_args()

    exporter = ModelDefinitionExporter(args.project_repo, args.model_script)
    param_defs = exporter.export_definitions(args.output)

    print(f"\nExported {len(param_defs)} parameter definitions")


if __name__ == "__main__":
    main()
