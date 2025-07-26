# Simple Parameter Browser - React App Specification

## Overview

A minimal, focused React application for browsing QSPIO-PDAC model parameters. The goal is to provide new users with an intuitive way to explore parameters, understand their reliability, and access basic metadata without overwhelming complexity.

## Core Philosophy

**Keep it simple**: Focus on the 80% use case of parameter discovery and basic understanding. Advanced features can be added later based on user feedback.

## Application Layout

### Visual Structure
```
┌─────────────────────────────────────────────────────────────┐
│ QSPIO Parameter Browser                                     │
├─────────────────────────────────────────────────────────────┤
│ Search: [________________] [Reliability: All ▼] [25 params] │
├─────────────────────────────────────────────────────────────┤
│                                                             │
│ Parameter List                   Parameter Details          │
│ ┌─────────────────────────┐     ┌─────────────────────────┐ │
│ │ IL2_50 ⭐⭐⭐             │     │ IL2_50                  │ │
│ │ 2.4 nanomolar           │     │ 2.4 nanomolar           │ │
│ │ 2 sources • Updated Jan │     │ Half-saturation constant │ │
│ ├─────────────────────────┤     │ for IL-2 binding        │ │
│ │ K_T_C ⭐⭐               │     │                         │ │
│ │ 1.2 dimensionless       │     │ Reliability Scores:     │ │
│ │ 1 source • Updated Dec  │     │ • Data Quality: HIGH    │ │
│ ├─────────────────────────┤ ←── │ • Extraction: HIGH      │ │
│ │ TGFb_50 ⭐              │     │                         │ │
│ │ 0.8 nanomolar           │     │ Primary Source:         │ │
│ │ 1 source • Updated Nov  │     │ Robertson-Tessi 2012    │ │
│ │                         │     │ DOI: 10.1016/j.jtbi... │ │
│ │ [Load More...]          │     │                         │ │
│ └─────────────────────────┘     │ Mathematical Role:      │ │
│                                 │ Controls saturation of  │ │
│                                 │ tumor cell killing...   │ │
│                                 └─────────────────────────┘ │
└─────────────────────────────────────────────────────────────┘
```

## Core Components

### 1. Header Bar
**Purpose**: Navigation and app identity
**Contents**:
- App title: "QSPIO Parameter Browser"
- Version indicator (optional)
- Help/info icon (links to documentation)

### 2. Search & Filter Controls
**Purpose**: Find parameters quickly
**Components**:
- **Search Input**: 
  - Placeholder: "Search parameters (e.g., IL2, killing, proliferation)"
  - Real-time filtering as user types
  - Searches parameter name and definition
- **Reliability Filter Dropdown**:
  - Options: "All", "High Reliability", "Medium Reliability", "Low Reliability"
  - Shows count of filtered results
- **Results Counter**: "Showing 15 of 28 parameters"

### 3. Parameter List Panel
**Purpose**: Browse available parameters
**Layout**: Scrollable list of parameter cards
**Card Contents**:
- **Parameter Name** (large, bold): e.g., "IL2_50"
- **Value with Units** (medium): e.g., "2.4 nanomolar"
- **Reliability Stars**: ⭐⭐⭐ (visual reliability indicator)
- **Source Info** (small, gray): "2 sources • Updated Jan 2025"
- **Click Behavior**: Select parameter to show details

**Visual States**:
- **Selected**: Blue border/background
- **Hover**: Light gray background
- **Loading**: Skeleton placeholder cards

### 4. Parameter Details Panel
**Purpose**: Show comprehensive information for selected parameter
**Sections**:

#### Basic Information
- Parameter name (header)
- Current value with units
- One-line definition

#### Reliability Assessment
- **Data Quality Score**: HIGH/MEDIUM/LOW with explanation
- **Extraction Confidence**: HIGH/MEDIUM/LOW with explanation
- **Overall Stars**: Visual summary (3/2/1 stars)

#### Source Information
- **Primary Source**: Citation with DOI link
- **Source Count**: "1 of 2 sources shown" (if multiple)
- **Last Updated**: Date of most recent extraction

#### Biological Context
- **Mathematical Role**: How parameter is used in model equations
- **Measurement Context**: How the parameter was originally measured
- **Key Limitations**: Important caveats (if available)

**Empty State**: When no parameter selected, show "Select a parameter to view details"

## Data Structure

### Parameter Data Format
```typescript
interface Parameter {
  name: string;                    // "IL2_50"
  value: number;                   // 2.4
  units: string;                   // "nanomolar"
  definition: string;              // "Half-saturation constant for IL-2"
  mathematical_role: string;       // "Controls IL-2 dose response curve"
  measurement_method: string;      // "In vitro binding assays"
  data_reliability: 'HIGH' | 'MEDIUM' | 'LOW';
  extraction_confidence: 'HIGH' | 'MEDIUM' | 'LOW';
  source_count: number;            // 2
  primary_source: {
    citation: string;              // "Robertson-Tessi et al. 2012"
    doi?: string;                  // "10.1016/j.jtbi.2011.10.027"
  };
  last_updated: string;            // "2025-01-26"
  key_limitations?: string[];      // ["In vitro only", "Mouse data"]
}
```

### Data Loading Strategy
1. **Single JSON File**: Convert all YAML files to consolidated `parameters.json`
2. **Client-Side Loading**: Fetch all parameters on app startup (< 1MB expected)
3. **No Backend Required**: Static hosting with JSON data file

## Technical Implementation

### Technology Stack
- **React 18** with functional components and hooks
- **TypeScript** for type safety
- **CSS Modules** for component-scoped styling
- **No external UI library** (keep bundle small)
- **No state management library** (React state sufficient)

### Key React Components
```
src/
├── components/
│   ├── App.tsx                    // Main app layout
│   ├── SearchBar.tsx              // Search input and filters
│   ├── ParameterList.tsx          // Scrollable parameter list
│   ├── ParameterCard.tsx          // Individual parameter in list
│   ├── ParameterDetails.tsx       // Detail panel
│   └── ReliabilityStars.tsx       // Star rating component
├── hooks/
│   ├── useParameters.tsx          // Data loading and filtering
│   └── useSearch.tsx              // Search functionality
├── types/
│   └── Parameter.ts               // TypeScript interfaces
└── data/
    └── parameters.json            // All parameter data
```

### State Management
```typescript
// App-level state (simple useState)
interface AppState {
  parameters: Parameter[];          // All loaded parameters
  filteredParameters: Parameter[];  // After search/filter
  selectedParameter: Parameter | null;
  searchTerm: string;
  reliabilityFilter: 'all' | 'high' | 'medium' | 'low';
  loading: boolean;
}
```

### Search Implementation
- **Client-Side Filtering**: No API calls needed
- **Search Fields**: Parameter name and definition
- **Debounced Input**: 300ms delay to avoid excessive filtering
- **Case Insensitive**: Lowercase comparison
- **Partial Matches**: Contains-based matching

## User Interactions

### Primary Workflows

#### 1. Parameter Discovery
1. User opens app → sees all parameters
2. User types in search box → list filters in real-time
3. User clicks parameter → details appear on right
4. User scrolls through list → finds parameters of interest

#### 2. Reliability Assessment
1. User sees star ratings in list
2. User clicks parameter → sees detailed reliability scores
3. User understands data quality and extraction confidence
4. User can filter by reliability level

#### 3. Source Investigation
1. User views parameter details
2. User sees primary source citation
3. User clicks DOI link → opens paper (if available)
4. User understands measurement context and limitations

### Loading States
- **Initial Load**: Skeleton cards while fetching JSON
- **Search**: Immediate filtering (no loading state needed)
- **Empty Results**: "No parameters match your search" message

### Error Handling
- **Network Error**: "Failed to load parameters. Please refresh."
- **Invalid Data**: Graceful fallbacks for missing fields
- **Browser Compatibility**: Polyfills for older browsers

## Visual Design

### Color Scheme
- **Primary**: Blue (#2563eb) for selected states
- **Reliability**: Green/Yellow/Red for HIGH/MEDIUM/LOW
- **Background**: White with light gray (#f8f9fa) accents
- **Text**: Dark gray (#374151) for readability

### Typography
- **Headers**: 18px bold for parameter names
- **Values**: 16px medium for parameter values
- **Body**: 14px regular for descriptions
- **Meta**: 12px for source info and dates

### Spacing & Layout
- **Two-column layout**: 40% list, 60% details
- **Card padding**: 16px for comfortable touch targets
- **Consistent spacing**: 8px, 16px, 24px scale
- **Responsive breakpoint**: Stack vertically on mobile

## Performance Considerations

### Optimization Strategies
- **Virtual Scrolling**: Only render visible parameter cards (if list > 100 items)
- **Memoization**: React.memo for parameter cards to prevent re-renders
- **Lazy Loading**: Load parameter details only when selected
- **Search Debouncing**: Limit search frequency to 300ms intervals

### Bundle Size Targets
- **JavaScript**: < 200KB gzipped
- **CSS**: < 50KB gzipped  
- **Data**: < 500KB for parameter JSON
- **Total**: < 1MB initial load

## Future Enhancement Hooks

While keeping the MVP simple, design with these extensions in mind:

### Phase 2 Additions
- **Parameter Comparison**: Side-by-side view of 2-3 parameters
- **Export Functionality**: Download filtered parameter list as CSV
- **Cancer Type Support**: Toggle between base/PDAC/future cancer types

### Phase 3 Additions
- **Uncertainty Visualization**: Simple histograms for parameter distributions
- **Related Parameters**: Show parameters used in same equations
- **Advanced Search**: Filter by units, measurement method, source

### Integration Points
- **MATLAB Code Generation**: Button to generate `get_parameter_value()` calls
- **Documentation Links**: Connect to model documentation
- **Update Notifications**: Highlight recently changed parameters

## Success Metrics

### User Engagement
- **Time to First Parameter View**: < 5 seconds from page load
- **Parameters Explored per Session**: Target > 5 parameters
- **Search Usage**: % of sessions using search functionality
- **Detail Panel Usage**: % of parameters clicked for details

### Technical Performance  
- **Page Load Time**: < 2 seconds on 3G connection
- **Search Response Time**: < 100ms for filtering
- **Memory Usage**: < 50MB browser memory footprint
- **Crash Rate**: < 0.1% of sessions

## Development Timeline

### Week 1: Core Structure
- Set up React app with TypeScript
- Create basic layout and components
- Implement parameter list rendering
- Add search functionality

### Week 2: Details & Polish
- Build parameter details panel  
- Add reliability scoring display
- Implement filtering by reliability
- Style components and responsive layout

### Week 3: Data & Testing
- Convert YAML parameters to JSON format
- Test with real parameter data
- Handle edge cases and error states
- Performance optimization and testing

This simple browser provides immediate value while establishing a foundation for future enhancements based on user feedback and needs.