#!/bin/bash
# Build pooled priors for all parameters from YAML metadata
# Creates prior.npz files in the same directories as the YAML files
# Skips parameters that don't have required pooling metadata

set -e

YAML_ROOT="llm-workflows/to-review"
SCRIPT="core/parameter_management/generate_priors.py"
CREATED_PRIORS=()

echo "Building pooled priors from $YAML_ROOT"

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
        echo "✓ Created $param_dir/prior.npz"
        echo "$rel_path" >> /tmp/created_priors.$$
    else
        echo "⚠ Skipped $param_name (missing required metadata)"
    fi
    echo
done

echo "Done building pooled priors"
echo
if [ -f /tmp/created_priors.$$ ]; then
    echo "Priors created for the following parameters:"
    cat /tmp/created_priors.$$
    rm -f /tmp/created_priors.$$
else
    echo "No priors were created (all parameters missing required metadata)"
fi