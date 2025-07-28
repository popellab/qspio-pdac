# Parameter JSON Generation

## Overview

Converts YAML parameter files to JSON format for the React parameter browser.

## Usage

### Local Development

```bash
# Set up virtual environment (first time only)
python3 -m venv venv
source venv/bin/activate
pip install -r core/parameter_management/parameter_tools/requirements.txt

# Generate parameters.json
source venv/bin/activate
python core/parameter_management/parameter_tools/generate_parameter_json.py

# Custom output location
python core/parameter_management/parameter_tools/generate_parameter_json.py --output ../my-browser/parameters.json

# Custom parameters directory
python core/parameter_management/parameter_tools/generate_parameter_json.py --parameters-dir /path/to/parameters
```

### Automated via GitHub Actions

The script runs automatically on:
- **Push to main**: When any YAML file in `parameters/` changes
- **Pull Request**: Generates artifact for preview
- **Manual Trigger**: Via GitHub Actions UI

## How It Works

1. **Scans** `parameters/base/` and `parameters/PDAC/` directories
2. **Loads** all `.yaml` files in parameter subdirectories
3. **Converts** YAML metadata to React-friendly JSON format
4. **Merges** duplicate parameters (PDAC overrides base, highest reliability wins)
5. **Outputs** single `parameters.json` file with metadata

## Output Format

```json
{
  "metadata": {
    "generated_at": "2025-01-26T10:30:00",
    "total_parameters": 25,
    "source_directory": "/path/to/parameters"
  },
  "parameters": [
    {
      "name": "IL2_50",
      "value": 2.4,
      "units": "nanomolar",
      "definition": "Half-saturation constant for IL-2",
      "data_reliability": "HIGH",
      "extraction_confidence": "HIGH",
      "source_count": 2,
      "primary_source": {
        "citation": "Marchingo et al. 2014",
        "doi": "10.1016/j.celrep.2014.02.040"
      },
      "cancer_type": "base",
      "last_updated": "2025-01-26"
    }
  ]
}
```

## Parameter Selection Logic

When multiple sources exist for the same parameter:

1. **Cancer-specific beats base**: PDAC parameters override base parameters
2. **Higher reliability wins**: HIGH > MEDIUM > LOW data reliability  
3. **More recent wins**: Newer extraction dates preferred
4. **Source count preserved**: Shows total number of available sources

## Error Handling

- **Missing files**: Warns and continues processing
- **Invalid YAML**: Skips problematic files with warning
- **Missing fields**: Uses defaults or "unknown" values
- **Empty directories**: Warns but doesn't fail

## Integration

The generated JSON file is consumed by:
- React parameter browser (`parameter-browser/src/data/parameters.json`)
- Documentation tools
- Analysis scripts