import React, { useState } from 'react';
import { useParameters } from './hooks/useParameters';
import { ParameterList } from './components/ParameterList';
import { ParameterDetails } from './components/ParameterDetails';
import { ParameterTable } from './components/ParameterTable';
import './App.css';

type ViewMode = 'list' | 'table';

function App() {
  const [viewMode, setViewMode] = useState<ViewMode>('list');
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
      {/* Tab Navigation */}
      <div className="tab-navigation">
        <button 
          className={`tab-button ${viewMode === 'list' ? 'active' : ''}`}
          onClick={() => setViewMode('list')}
        >
          📋 Parameter Browser
        </button>
        <button 
          className={`tab-button ${viewMode === 'table' ? 'active' : ''}`}
          onClick={() => setViewMode('table')}
        >
          📊 Comparison Table
        </button>
      </div>

      <div className="main-content">
        {viewMode === 'list' ? (
          <>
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
          </>
        ) : (
          <div className="parameter-table-panel">
            <ParameterTable
              parameters={allParameters}
              loading={loading}
            />
          </div>
        )}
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
