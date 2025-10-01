#!/usr/bin/env python3
"""
Interactive parameter selection UI for extraction workflow.

Provides a command-line interface for users to select which parameters
to include in the extraction CSV from a list of candidates.
"""

from typing import List, Dict, Any


def display_candidates(candidates: List[Dict], categories: Dict[str, List]) -> None:
    """
    Display formatted list of candidate parameters for selection.

    Args:
        candidates: List of parameter entries to display
        categories: Full categories dict to determine status badges
    """
    # Count by status
    status_counts = {}
    for candidate in candidates:
        # Determine status from categories
        status = _get_candidate_status(candidate, categories)
        status_counts[status] = status_counts.get(status, 0) + 1

    print("=" * 70)
    print("CANDIDATE PARAMETERS FOR EXTRACTION")
    print("=" * 70)
    print()

    # Summary line
    summary_parts = []
    if status_counts.get("new", 0) > 0:
        summary_parts.append(f"{status_counts['new']} new")
    if status_counts.get("changed", 0) > 0:
        summary_parts.append(f"{status_counts['changed']} changed")
    if status_counts.get("missing", 0) > 0:
        summary_parts.append(f"{status_counts['missing']} missing extraction")

    print(f"Found {len(candidates)} candidates ({', '.join(summary_parts)})")
    print()
    print("Legend: [NEW] New parameter  [CHG] Context changed  [MIS] Missing extraction")
    print()

    # Display each candidate
    for idx, candidate in enumerate(candidates, 1):
        status = _get_candidate_status(candidate, categories)
        param_name = candidate["name"]
        param_info = candidate["info"]
        definition = param_info["definition"]["parameter_definition"]

        # Status badge
        badge = {
            "new": "[NEW]",
            "changed": "[CHG]",
            "missing": "[MIS]"
        }.get(status, "")

        # Main line
        units = definition.get("units", "")
        print(f"{idx:2}. {badge} {param_name} ({units})")

        # Description (first line only, truncate if needed)
        desc = definition.get("description", "").strip()
        if desc:
            first_line = desc.split("\n")[0]
            if len(first_line) > 60:
                first_line = first_line[:57] + "..."
            print(f"     {first_line}")

        # For "changed" status, show hash change
        if status == "changed" and "old_hashes" in candidate:
            old_hash = candidate["old_hashes"][0] if candidate["old_hashes"] else "unknown"
            new_hash = param_info["hash"][:8]
            print(f"     Hash: {old_hash} -> {new_hash} (current)")

        print()

    print("-" * 70)


def parse_selection(input_str: str, max_index: int) -> List[int]:
    """
    Parse user selection input into list of indices.

    Supports:
        - Individual numbers: "1 3 5"
        - Ranges: "1-4" or "5-8"
        - Mixed: "1 3 5-8 12"
        - All: "all"

    Args:
        input_str: User input string
        max_index: Maximum valid index (1-based)

    Returns:
        List of 0-based indices
    """
    input_str = input_str.strip().lower()

    if not input_str:
        return []

    if input_str == "all":
        return list(range(max_index))

    selected = []
    parts = input_str.split()

    for part in parts:
        if "-" in part:
            # Range like "5-8"
            try:
                start, end = part.split("-")
                start_idx = int(start) - 1  # Convert to 0-based
                end_idx = int(end) - 1
                if 0 <= start_idx <= end_idx < max_index:
                    selected.extend(range(start_idx, end_idx + 1))
            except (ValueError, IndexError):
                print(f"Warning: Invalid range '{part}', skipping")
        else:
            # Single number
            try:
                idx = int(part) - 1  # Convert to 0-based
                if 0 <= idx < max_index:
                    selected.append(idx)
            except ValueError:
                print(f"Warning: Invalid number '{part}', skipping")

    # Remove duplicates and sort
    return sorted(set(selected))


def select_parameters_interactive(candidates: List[Dict],
                                  categories: Dict[str, List]) -> List[Dict]:
    """
    Interactive parameter selection from candidate list.

    Args:
        candidates: List of candidate parameter entries
        categories: Full categories dict for status determination

    Returns:
        List of selected parameter entries (subset of candidates)
    """
    # Display candidates
    display_candidates(candidates, categories)

    # Prompt for selection
    print("Enter selections:")
    print("  - Numbers: \"1 3 5\"")
    print("  - Ranges: \"1-4 7\"")
    print("  - All: \"all\"")
    print("  - Cancel: press Enter")
    print()

    user_input = input("Selection: ").strip()

    if not user_input:
        return []

    # Parse selection
    selected_indices = parse_selection(user_input, len(candidates))

    if not selected_indices:
        print("No valid selections.")
        return []

    # Build selected list
    selected = [candidates[i] for i in selected_indices]

    print()
    print(f"Selected {len(selected)} parameters")

    return selected


def _get_candidate_status(candidate: Dict, categories: Dict[str, List]) -> str:
    """
    Determine status of a candidate from categories dict.

    Args:
        candidate: Parameter entry
        categories: Full categories dict

    Returns:
        Status string: "new", "changed", "missing", or "current"
    """
    param_name = candidate["name"]

    for status in ["new", "changed", "missing", "current"]:
        if any(c["name"] == param_name for c in categories[status]):
            return status

    return "unknown"
