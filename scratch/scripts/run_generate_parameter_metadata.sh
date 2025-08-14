#!/bin/bash

# Script to run generate_parameter_metadata.py with default parameters
# This generates legacy.yaml files for parameters that don't already have metadata

echo "Running parameter metadata generation script..."
echo "This will create legacy.yaml files for parameters without existing metadata."
echo

# Change to script directory
cd "$(dirname "$0")"

# Run the Python script
python3 generate_parameter_metadata.py

echo
echo "Script completed. Check the output above for summary of files created."