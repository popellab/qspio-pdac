#!/usr/bin/env python3
"""
Pretty print JSONL files to human-readable format for IDE viewing.
"""

import json
import sys
from pathlib import Path

def pretty_print_jsonl(jsonl_file: Path, output_file: Path, max_lines: int = None):
    """Pretty print JSONL to raw JSON format."""
    
    with open(jsonl_file, 'r') as f:
        lines = f.readlines()
    
    if max_lines:
        lines = lines[:max_lines]
    
    requests = []
    for line in lines:
        try:
            obj = json.loads(line.strip())
            requests.append(obj)
        except json.JSONDecodeError as e:
            print(f"Error parsing line: {e}")
    
    with open(output_file, 'w') as f:
        json.dump(requests, f, indent=2, ensure_ascii=False)
    
    print(f"Pretty printed {len(requests)} requests to {output_file}")

def main():
    if len(sys.argv) < 2:
        print("Usage: pretty_print_jsonl.py <input.jsonl> [output.txt] [max_lines]")
        sys.exit(1)
    
    input_file = Path(sys.argv[1])
    output_file = Path(sys.argv[2]) if len(sys.argv) > 2 else input_file.with_suffix('.pretty.txt')
    max_lines = int(sys.argv[3]) if len(sys.argv) > 3 else None
    
    pretty_print_jsonl(input_file, output_file, max_lines)

if __name__ == "__main__":
    main()