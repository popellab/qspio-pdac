# QSPIO Parameter Browser

A simple React web application for exploring QSPIO-PDAC model parameters.

## Features

- **Parameter List**: Browse all parameters with reliability indicators
- **Real-time Search**: Filter by parameter name, definition, or mathematical role  
- **Reliability Filtering**: Filter by HIGH/MEDIUM/LOW reliability levels
- **Detailed View**: Click any parameter to see full metadata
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
python scripts/generate_parameter_json.py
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

## Browser Support

- Chrome 88+
- Firefox 85+
- Safari 14+
- Edge 88+