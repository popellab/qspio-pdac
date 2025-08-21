#!/bin/bash
# Generate parameters.json from YAML files
# Run this script when you modify parameter YAML files
# Use --review flag to generate from llm-workflows/to-review instead

REVIEW_MODE=false

# Parse arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        --review)
            REVIEW_MODE=true
            shift
            ;;
        *)
            echo "Unknown option: $1"
            echo "Usage: $0 [--review]"
            echo "  --review: Generate from llm-workflows/to-review instead of parameters/"
            exit 1
            ;;
    esac
done

if [ "$REVIEW_MODE" = true ]; then
    echo "Generating parameters.json from to-review YAML files..."
    python core/parameter_management/parameter_tools/generate_parameter_json.py \
        --from-review \
        --output ../qsp-param-browser/public/parameters.json
else
    echo "Generating parameters.json from YAML files..."
    python core/parameter_management/parameter_tools/generate_parameter_json.py \
        --parameters-dir parameters \
        --output ../qsp-param-browser/public/parameters.json
fi

if [ $? -eq 0 ]; then
    echo "✅ Parameters generated successfully"
    echo "📁 Output: ../qsp-param-browser/public/parameters.json"
    
    # Check if qsp-param-browser directory exists
    if [ -d "../qsp-param-browser/public" ]; then
        echo "📋 Generated directly to qsp-param-browser repo"
    else
        echo "⚠️  qsp-param-browser repo not found at ../qsp-param-browser"
    fi
else
    echo "❌ Parameter generation failed"
    exit 1
fi