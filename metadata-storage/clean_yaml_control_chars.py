#!/usr/bin/env python3
"""Remove control characters from YAML files that are causing parsing errors."""

import re
from pathlib import Path

# Files with control character issues
problem_files = [
    'metadata-storage/calibration_targets/m1_m2_ratio_PDAC_deriv001.yaml',
    'metadata-storage/calibration_targets/tumor_doubling_time_PDAC_deriv001.yaml',
    'metadata-storage/calibration_targets/tumor_volume_resection_PDAC_deriv001.yaml',
    'metadata-storage/calibration_targets/vegf_concentration_PDAC_deriv001.yaml',
]

def remove_control_characters(text):
    """Remove control characters except newlines and tabs."""
    # Keep only printable characters, newlines (\n), and tabs (\t)
    # Remove all other control characters (ASCII 0-31 and 127)
    return re.sub(r'[\x00-\x08\x0B-\x0C\x0E-\x1F\x7F]', '', text)

for filepath in problem_files:
    path = Path(filepath)
    if not path.exists():
        print(f"Skipping {filepath} (not found)")
        continue

    print(f"Cleaning {path.name}...")

    # Read the file
    with open(path, 'r', encoding='utf-8', errors='ignore') as f:
        content = f.read()

    # Remove control characters
    cleaned = remove_control_characters(content)

    # Write back
    with open(path, 'w', encoding='utf-8') as f:
        f.write(cleaned)

    print(f"  ✓ Cleaned {path.name}")

print("\nDone!")
