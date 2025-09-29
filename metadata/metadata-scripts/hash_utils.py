#!/usr/bin/env python3
"""
Hash computation utilities for parameter and species definitions.

This module provides stable content hashing for parameter and species definitions,
ensuring that semantic changes create new hashes while preserving hashes during
pure syntactic changes (like renaming).
"""

import hashlib
import json
from typing import Dict, Any, List, Union


def compute_definition_hash(definition: Dict[str, Any], definition_type: str = "parameter") -> str:
    """
    Compute stable content hash for a parameter or species definition.

    Only includes semantic content in hash computation:
    - For parameters: value, units, notes, model_context, canonical_scale, tags
    - For species: units, notes, model_context, tags

    Excludes metadata that shouldn't affect hash:
    - name (to allow renaming without hash change)
    - created_at, created_by (metadata)

    Args:
        definition: Parameter or species definition dict
        definition_type: "parameter" or "species"

    Returns:
        8-character hex hash string
    """
    # Create a stable representation containing only semantic content
    semantic_content = {}

    if definition_type == "parameter":
        # Include semantic fields for parameters (no value - that's in estimates)
        if "units" in definition:
            semantic_content["units"] = definition["units"]
        if "notes" in definition:
            semantic_content["notes"] = definition["notes"]
        if "canonical_scale" in definition:
            semantic_content["canonical_scale"] = definition["canonical_scale"]

    elif definition_type == "species":
        # Include semantic fields for species
        if "compartment" in definition:
            semantic_content["compartment"] = definition["compartment"]
        if "units" in definition:
            semantic_content["units"] = definition["units"]
        if "notes" in definition:
            semantic_content["notes"] = definition["notes"]

    # Always include model_context and tags for both types
    if "model_context" in definition:
        # Normalize model context for stable hashing
        semantic_content["model_context"] = normalize_model_context(definition["model_context"])

    if "tags" in definition:
        # Sort tags for stable hashing
        semantic_content["tags"] = sorted(definition["tags"]) if isinstance(definition["tags"], list) else definition["tags"]

    # Convert to stable JSON string
    semantic_json = json.dumps(semantic_content, sort_keys=True, separators=(',', ':'))

    # Compute hash
    hash_bytes = hashlib.sha256(semantic_json.encode('utf-8')).digest()

    # Return first 8 characters (32 bits) as hex
    return hash_bytes.hex()[:8]


def normalize_model_context(model_context):
    """
    Normalize model context entries for stable hashing.

    Handles both dict format (with derived_from_context and reactions_and_rules)
    and list format (for backwards compatibility).

    Ensures consistent ordering and format of model context entries
    so that semantically identical contexts produce the same hash.

    Args:
        model_context: Dict or list of model context entries

    Returns:
        Normalized model context
    """
    # Handle new dict format
    if isinstance(model_context, dict):
        normalized = {}

        # Normalize derived_from_context (only names, not descriptions)
        if "derived_from_context" in model_context:
            derived_from = []
            for item in model_context["derived_from_context"]:
                if isinstance(item, dict):
                    derived_from.append(item.get("name", ""))
                else:
                    derived_from.append(str(item))
            normalized["derived_from_context"] = sorted(derived_from)

        # Normalize reactions_and_rules
        if "reactions_and_rules" in model_context:
            reactions = []
            for entry in model_context["reactions_and_rules"]:
                normalized_entry = {}

                # Add fields in consistent order (excluding descriptions)
                for field in ["reaction", "reaction_rate", "rule", "rule_type"]:
                    if field in entry:
                        normalized_entry[field] = entry[field]

                # For other_parameters and other_species, extract just names (not descriptions)
                if "other_parameters" in entry:
                    if isinstance(entry["other_parameters"], list):
                        names = [item.get("name", item) if isinstance(item, dict) else str(item)
                                for item in entry["other_parameters"]]
                        normalized_entry["other_parameters"] = sorted(names)

                if "other_species" in entry:
                    if isinstance(entry["other_species"], list):
                        names = [item.get("name", item) if isinstance(item, dict) else str(item)
                                for item in entry["other_species"]]
                        normalized_entry["other_species"] = sorted(names)

                reactions.append(normalized_entry)

            # Sort entries by composite key
            def safe_sort_key(x):
                reaction = str(x.get("reaction", "")) if x.get("reaction") is not None else ""
                rule = str(x.get("rule", "")) if x.get("rule") is not None else ""
                reaction_rate = str(x.get("reaction_rate", "")) if x.get("reaction_rate") is not None else ""
                return (reaction, rule, reaction_rate)

            reactions.sort(key=safe_sort_key)
            normalized["reactions_and_rules"] = reactions

        return normalized

    # Handle old list format (for backwards compatibility)
    normalized = []
    for entry in model_context:
        normalized_entry = {}
        for field in ["reaction", "reaction_rate", "rule", "rule_type", "other_parameters", "other_species"]:
            if field in entry:
                if field in ["other_parameters", "other_species"] and isinstance(entry[field], list):
                    normalized_entry[field] = sorted(entry[field])
                else:
                    normalized_entry[field] = entry[field]
        normalized.append(normalized_entry)

    def safe_sort_key(x):
        reaction = str(x.get("reaction", "")) if x.get("reaction") is not None else ""
        rule = str(x.get("rule", "")) if x.get("rule") is not None else ""
        reaction_rate = str(x.get("reaction_rate", "")) if x.get("reaction_rate") is not None else ""
        return (reaction, rule, reaction_rate)

    normalized.sort(key=safe_sort_key)
    return normalized


def compute_batch_hashes(definitions: Dict[str, Dict[str, Any]], definition_type: str = "parameter") -> Dict[str, str]:
    """
    Compute hashes for a batch of definitions.

    Args:
        definitions: Dict of name -> definition
        definition_type: "parameter" or "species"

    Returns:
        Dict of name -> hash
    """
    return {
        name: compute_definition_hash(definition, definition_type)
        for name, definition in definitions.items()
    }


def validate_hash_consistency(definition: Dict[str, Any], expected_hash: str, definition_type: str = "parameter") -> bool:
    """
    Validate that a definition produces the expected hash.

    Args:
        definition: Parameter or species definition
        expected_hash: Expected hash value
        definition_type: "parameter" or "species"

    Returns:
        True if hash matches, False otherwise
    """
    computed_hash = compute_definition_hash(definition, definition_type)
    return computed_hash == expected_hash


def extract_hash_from_filename(filename: str) -> str:
    """
    Extract hash from a hash-based filename.

    Args:
        filename: Filename like "k_cell_clear_xyz789ab.yaml"

    Returns:
        Hash portion (e.g., "xyz789ab")
    """
    if not filename.endswith(".yaml"):
        raise ValueError(f"Expected YAML filename, got: {filename}")

    # Remove .yaml extension
    base = filename[:-5]

    # Split by underscore and take last part as hash
    parts = base.split("_")
    if len(parts) < 2:
        raise ValueError(f"Filename does not contain hash: {filename}")

    hash_part = parts[-1]

    # Validate hash format (8 hex characters)
    if len(hash_part) != 8 or not all(c in "0123456789abcdef" for c in hash_part.lower()):
        raise ValueError(f"Invalid hash in filename: {hash_part}")

    return hash_part.lower()


def generate_filename(name: str, content_hash: str, extension: str = "yaml") -> str:
    """
    Generate hash-based filename.

    Args:
        name: Parameter or species name
        content_hash: Content hash
        extension: File extension (without dot)

    Returns:
        Filename like "k_cell_clear_xyz789ab.yaml"
    """
    return f"{name}_{content_hash}.{extension}"