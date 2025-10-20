#!/usr/bin/env python3
"""
Query qsp-metadata-storage to determine parameter extraction status.

This module checks the parameter_estimates/ directory to categorize parameters
by their extraction status (new, changed, missing, current).
"""

from pathlib import Path
from typing import Dict, List, Any


class ParameterStorage:
    """Query qsp-metadata-storage to determine parameter status."""

    def __init__(self, storage_path: Path, estimate_type: str = "parameter_estimates"):
        """
        Initialize storage query interface.

        Args:
            storage_path: Path to qsp-metadata-storage repository
            estimate_type: Type of estimates to check ("parameter_estimates" or "quick_estimates")

        Raises:
            FileNotFoundError: If storage repo or estimates directory doesn't exist
            ValueError: If estimate_type is invalid
        """
        if estimate_type not in ["parameter_estimates", "quick_estimates"]:
            raise ValueError(f"Invalid estimate_type: {estimate_type}. Must be 'parameter_estimates' or 'quick_estimates'")

        self.storage_path = Path(storage_path)
        self.estimate_type = estimate_type
        self.estimates_dir = self.storage_path / estimate_type

        # Error immediately if repo doesn't exist
        if not self.storage_path.exists():
            raise FileNotFoundError(f"Storage repo not found: {storage_path}")
        if not self.estimates_dir.exists():
            raise FileNotFoundError(
                f"{estimate_type}/ not found in {storage_path}"
            )

    def get_parameter_status(self, param_name: str, context_hash: str) -> Dict[str, Any]:
        """
        Check extraction status of a single parameter.

        Args:
            param_name: Name of the parameter
            context_hash: Current context hash from model (8 chars)

        Returns:
            Dictionary with:
                - status: "new" | "changed" | "missing" | "current"
                - files: List of matching file paths
                - has_legacy: Whether legacy file exists
                - has_extraction: Whether extracted (non-legacy) files exist
                - old_hashes: List of context hashes from existing extracted files
        """
        # Find all files matching parameter name
        pattern = f"{param_name}_*.yaml"
        files = list(self.estimates_dir.glob(pattern))

        if not files:
            return {
                "status": "new",
                "files": [],
                "has_legacy": False,
                "has_extraction": False,
                "old_hashes": []
            }

        # Separate legacy and extracted files
        has_legacy = any(f.name.endswith("_legacy.yaml") for f in files)
        extracted_files = [f for f in files if not f.name.endswith("_legacy.yaml")]

        # Check if any extracted file has matching context_hash
        has_current = any(f"_{context_hash}.yaml" in f.name for f in extracted_files)

        # Determine status
        if has_current:
            status = "current"
        elif not extracted_files:
            status = "missing"  # Only legacy file exists
        else:
            status = "changed"  # Has extractions but different context

        # Extract old context hashes from filenames
        old_hashes = []
        for f in extracted_files:
            # Format: {param_name}_{author}{year}_{hash}.yaml
            parts = f.stem.split("_")
            if len(parts) >= 2:
                old_hashes.append(parts[-1])

        return {
            "status": status,
            "files": files,
            "has_legacy": has_legacy,
            "has_extraction": len(extracted_files) > 0,
            "old_hashes": old_hashes
        }

    def categorize_parameters(self, param_defs: Dict[str, Any]) -> Dict[str, List[Dict]]:
        """
        Categorize all parameters by their extraction status.

        Args:
            param_defs: Dictionary mapping parameter name -> definition info
                       (output from ModelDefinitionExporter.export_definitions)

        Returns:
            Dictionary with categories:
                - new: Parameters not in storage at all
                - changed: Parameters with different context_hash
                - missing: Parameters with only legacy file
                - current: Parameters with extraction for current context
        """
        categories = {
            "new": [],
            "changed": [],
            "missing": [],
            "current": []
        }

        for param_name, param_info in param_defs.items():
            # Use short hash (8 chars) to match filename format
            context_hash = param_info["hash"][:8]
            status_info = self.get_parameter_status(param_name, context_hash)

            entry = {
                "name": param_name,
                "info": param_info,
                "status": status_info["status"]
            }

            # Add old hashes for "changed" status
            if status_info["status"] == "changed":
                entry["old_hashes"] = status_info["old_hashes"]

            categories[status_info["status"]].append(entry)

        return categories
