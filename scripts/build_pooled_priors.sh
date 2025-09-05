#!/bin/bash
# Build study-specific parameter samples for all parameters from YAML metadata
# Creates individual study_{study_id}.npz files and prior_metadata.yaml with weights
# Skips parameters that don't have required pooling metadata

set -e

YAML_ROOT="llm-workflows/to-review"
SCRIPT="core/parameter_management/generate_priors.py"
CREATED_PRIORS=()

echo "Building study samples and pooling metadata from $YAML_ROOT"

# Find all parameter directories (containing YAML files)
find "$YAML_ROOT" -name "*.yaml" -exec dirname {} \; | sort -u | while read -r param_dir; do
    # Get parameter name from first YAML file
    yaml_file=$(find "$param_dir" -name "*.yaml" | head -1)
    if [ -z "$yaml_file" ]; then
        continue
    fi
    
    param_name=$(python3 -c "
import yaml
try:
    with open('$yaml_file') as f:
        data = yaml.safe_load(f)
    print(data.get('parameter_name', '').strip())
except:
    pass
" 2>/dev/null || echo "")
    
    if [ -z "$param_name" ]; then
        continue
    fi
    
    rel_path=$(python3 -c "import os; print(os.path.relpath('$param_dir', '$YAML_ROOT'))")
    echo "Processing $param_name in $rel_path"
    
    if python3 "$SCRIPT" \
        --param "$param_name" \
        --yaml_dir "$param_dir" \
        --out_dir "$param_dir" \
        --total_draws 200000; then
        echo "✓ Created study samples and metadata in $param_dir/"
        echo "$rel_path" >> /tmp/created_priors.$$
    else
        echo "⚠ Skipped $param_name (missing required metadata)"
    fi
    echo
done

echo "Done building study samples and pooling metadata"
echo
if [ -f /tmp/created_priors.$$ ]; then
    echo "Study samples and metadata created for the following parameters:"
    cat /tmp/created_priors.$$
    rm -f /tmp/created_priors.$$
else
    echo "No study samples were created (all parameters missing required metadata)"
fi