import React from 'react';
import { useParameters } from './hooks/useParameters';
import { SearchBar } from './components/SearchBar';
import { ParameterList } from './components/ParameterList';
import { ParameterDetails } from './components/ParameterDetails';
import './App.css';

function App() {
  const {
    parameters,
    loading,
    error,
    searchTerm,
    setSearchTerm,
    reliabilityFilter,
    setReliabilityFilter,
    selectedParameter,
    setSelectedParameter,
    reliabilityCounts,
    filteredCount,
    metadata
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
      <header className="app-header">
        <h1>QSPIO Parameter Browser</h1>
        {metadata && (
          <div className="app-info">
            Generated {new Date(metadata.generated_at).toLocaleDateString()} • 
            Version {metadata.generator_version}
          </div>
        )}
      </header>

      <div className="search-section">
        <SearchBar
          searchTerm={searchTerm}
          onSearchChange={setSearchTerm}
          reliabilityFilter={reliabilityFilter}
          onReliabilityChange={setReliabilityFilter}
          filteredCount={filteredCount}
          totalCount={reliabilityCounts.total}
          reliabilityCounts={reliabilityCounts}
        />
      </div>

      <div className="main-content">
        <div className="parameter-list-panel">
          <ParameterList
            parameters={parameters}
            selectedParameter={selectedParameter}
            onParameterSelect={setSelectedParameter}
            loading={loading}
          />
        </div>

        <div className="parameter-details-panel">
          <ParameterDetails parameter={selectedParameter} />
        </div>
      </div>
    </div>
  );
}

export default App;