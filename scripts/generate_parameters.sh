#!/bin/bash
# Generate parameters.json from YAML files
# Run this script when you modify parameter YAML files

echo "Generating parameters.json from YAML files..."
python core/parameter_management/parameter_tools/generate_parameter_json.py \
    --parameters-dir parameters \
    --output parameter-browser/public/parameters.json

if [ $? -eq 0 ]; then
    echo "✅ Parameters generated successfully"
    echo "📁 Output: parameter-browser/public/parameters.json"
else
    echo "❌ Parameter generation failed"
    exit 1
fi