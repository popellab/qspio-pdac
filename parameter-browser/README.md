# QSPIO Parameter Browser

A simple React web application for exploring QSPIO-PDAC model parameters.

## Features

- **Parameter List**: Browse all parameters with reliability indicators
- **Real-time Search**: Filter by parameter name, definition, or mathematical role  
- **Reliability Filtering**: Filter by HIGH/MEDIUM/LOW reliability levels
- **Detailed View**: Click any parameter to see full metadata
- **Project-Specific Filtering**: Load only parameters defined in a project configuration
- **Responsive Design**: Works on desktop and mobile

## Quick Start

```bash
# Install dependencies
npm install

# Start development server
npm start
```

The app will open at `http://localhost:3000`.

## Data Source

Parameters are automatically generated from YAML files via:
```bash
cd ..
source venv/bin/activate
python core/parameter_management/parameter_tools/generate_parameter_json.py
```

This creates `src/data/parameters.json` consumed by the React app.

## Project Structure

```
src/
├── components/          # React components
│   ├── App.tsx         # Main app layout
│   ├── SearchBar.tsx   # Search and filtering
│   ├── ParameterList.tsx   # Parameter list panel
│   ├── ParameterCard.tsx   # Individual parameter cards
│   ├── ParameterDetails.tsx # Parameter detail panel
│   └── ReliabilityStars.tsx # Star rating component
├── hooks/
│   └── useParameters.ts # Parameter data management
├── types/
│   └── Parameter.ts    # TypeScript interfaces
├── data/
│   └── parameters.json # Generated parameter data
└── App.css            # Styling
```

## Building for Production

```bash
npm run build
```

Outputs to `build/` directory for static hosting.

## Technology Stack

- **React 18** with TypeScript
- **CSS Modules** for styling  
- **No external dependencies** (keeping it simple)
- **Client-side only** (no backend required)

## Project-Specific Parameter Configuration

The parameter browser can be configured to show only parameters relevant to a specific project by loading a `parameter_config.yaml` file. This is useful for researchers working on specific studies who only need to see a subset of parameters.

### Configuration File Format

Create a `parameter_config.yaml` file in your project directory:

```yaml
# projects/my_project/parameter_config.yaml
cancer_type: "PDAC"

parameter_preferences:
  # Use specific source file for a parameter
  Tcell_prolif_rate: "lung_til_2025.yaml"
  
  # Use highest confidence source available
  IL2_50: "highest_confidence"
  
  # Average across multiple studies
  tumor_growth_rate: "average"
  
  # Default selection strategy for all other parameters
  default_selection: "default"

# Direct parameter overrides (bypasses metadata lookup)
parameter_overrides:
  stromal_density: 0.6

# Optional: Limit to specific parameters only
include_only:
  - "Tcell_prolif_rate"
  - "IL2_50" 
  - "tumor_growth_rate"
  - "stromal_density"

# Optional: Exclude specific parameters from view
exclude_list:
  - "deprecated_param_1"
  - "experimental_param_2"
  - "old_tumor_model_params"
```

### Loading Project Configuration

#### Option 1: URL Parameter
```
http://localhost:3000?config=projects/my_project/parameter_config.yaml
```

#### Option 2: File Upload
Use the "Load Project Config" button in the browser interface to upload your configuration file.


### Configuration Options

- **`cancer_type`**: Filter parameters by cancer type (PDAC, base, etc.)
- **`parameter_preferences`**: Define selection strategy per parameter
  - `"source_file.yaml"`: Use specific source file
  - `"highest_confidence"`: Select highest reliability source
  - `"latest"`: Use most recently updated source
  - `"average"`: Average across multiple sources
  - `"default"`: Use default selection algorithm
- **`parameter_overrides`**: Direct value assignments (bypasses metadata)
- **`include_only`**: Limit browser to show only specified parameters
- **`exclude_list`**: Hide specific parameters from the browser view

This feature enables:
- **Project-focused views** showing only relevant parameters
- **Custom parameter selection** based on research needs
- **Parameter exclusion** to hide deprecated or irrelevant parameters
- **Reproducible configurations** for specific studies
- **Simplified parameter management** for complex projects

## Browser Support

- Chrome 88+
- Firefox 85+
- Safari 14+
- Edge 88+