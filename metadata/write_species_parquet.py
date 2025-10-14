#!/usr/bin/env python3
"""
Python helper to write species data to Parquet format from MATLAB.

This script is called by MATLAB batch_worker.m to save full simulation
outputs to Parquet format on HPC.
"""

import sys
import json
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from pathlib import Path


def write_species_parquet(json_file: str, output_file: str) -> None:
    """
    Write species data to Parquet format.

    Args:
        json_file: Path to JSON file with species data structure
        output_file: Path to output Parquet file

    The JSON file should contain:
    {
        "n_sims": int,
        "n_species": int,
        "species_names": [str, ...],
        "time_arrays": [[float, ...], ...],  # n_sims x n_timepoints
        "species_arrays": [[[float, ...], ...], ...],  # n_sims x n_species x n_timepoints
        "status": [int, ...]  # n_sims
    }
    """
    # Load JSON data
    with open(json_file, 'r') as f:
        data = json.load(f)

    n_sims = data['n_sims']
    species_names = data['species_names']
    time_arrays = data['time_arrays']
    species_arrays = data['species_arrays']
    status = data['status']

    # Build Parquet table
    # Schema: simulation_id | time | species_1 | species_2 | ... | status
    # Each row is one simulation with time + all species as list columns

    records = []
    for i in range(n_sims):
        record = {
            'simulation_id': i,
            'status': status[i],
            'time': time_arrays[i] if time_arrays[i] else []
        }

        # Add each species
        for j, species_name in enumerate(species_names):
            # Clean species name for column (replace dots with underscores)
            col_name = species_name.replace('.', '_')
            species_data = species_arrays[i][j] if (i < len(species_arrays) and j < len(species_arrays[i])) else []
            record[col_name] = species_data if species_data else []

        records.append(record)

    # Create DataFrame
    df = pd.DataFrame(records)

    # Write to Parquet with compression
    df.to_parquet(
        output_file,
        engine='pyarrow',
        compression='snappy',
        index=False
    )

    print(f"   ✓ Saved {n_sims} simulations to {output_file}")


if __name__ == '__main__':
    if len(sys.argv) != 3:
        print("Usage: python write_species_parquet.py <json_file> <output_parquet>")
        sys.exit(1)

    json_file = sys.argv[1]
    output_file = sys.argv[2]

    try:
        write_species_parquet(json_file, output_file)
    except Exception as e:
        print(f"Error writing Parquet: {e}", file=sys.stderr)
        sys.exit(1)
