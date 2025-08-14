import React from 'react';
import { useParameters } from './hooks/useParameters';
import { ParameterList } from './components/ParameterList';
import { ParameterDetails } from './components/ParameterDetails';
import './App.css';

function App() {
  const {
    parameters,
    allParameters,
    loading,
    error,
    searchTerm,
    setSearchTerm,
    selectedParameter,
    setSelectedParameter,
    reliabilityCounts
  } = useParameters();

  if (error) {
    return (
      <div className="app error">
        <div className="error-state">
          <div className="error-icon">⚠️</div>
          <div className="error-title">Failed to load parameters</div>
          <div className="error-description">{error}</div>
          <button onClick={() => window.location.reload()}>
            Retry
          </button>
        </div>
      </div>
    );
  }

  return (
    <div className="app">
      <div className="main-content">
        <div className="parameter-list-panel">
          <ParameterList
            parameters={parameters}
            selectedParameter={selectedParameter}
            onParameterSelect={setSelectedParameter}
            loading={loading}
            searchTerm={searchTerm}
            onSearchChange={setSearchTerm}
            filteredCount={parameters.length}
            totalCount={reliabilityCounts.total}
          />
        </div>

        <div className="parameter-details-panel">
          <ParameterDetails 
            parameter={selectedParameter} 
            allParameters={allParameters} 
            onParameterSelect={setSelectedParameter}
          />
        </div>
      </div>
      
      <footer className="app-footer">
        <div className="footer-content">
          <p>&copy; {new Date().getFullYear()} Popel Lab. All rights reserved.</p>
        </div>
      </footer>
    </div>
  );
}

export default App;
