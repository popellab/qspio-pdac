import React from 'react';
import { useParameters } from './hooks/useParameters';
import { useProjectConfig } from './hooks/useProjectConfig';
import { SearchBar } from './components/SearchBar';
import { ParameterList } from './components/ParameterList';
import { ParameterDetails } from './components/ParameterDetails';
import { ProjectConfigLoader } from './components/ProjectConfigLoader';
import './App.css';

function App() {
  const {
    parameters: rawParameters,
    loading,
    error,
    searchTerm,
    setSearchTerm,
    reliabilityFilter,
    setReliabilityFilter,
    selectedParameter,
    setSelectedParameter,
    metadata
  } = useParameters();

  const {
    config,
    isLoading: configLoading,
    error: configError,
    loadConfigFromFile,
    filterParameters,
    clearConfig
  } = useProjectConfig();

  // Apply project config filtering first, then search/reliability filtering
  const projectFilteredParameters = filterParameters(rawParameters);
  
  // We need to manually apply search and reliability filtering here since useParameters
  // works with the raw data. We'll create a custom filtering function.
  const parameters = React.useMemo(() => {
    let filtered = projectFilteredParameters;

    // Apply search filter
    if (searchTerm) {
      const search = searchTerm.toLowerCase();
      filtered = filtered.filter(param =>
        param.name.toLowerCase().includes(search) ||
        param.definition.toLowerCase().includes(search) ||
        param.mathematical_role?.toLowerCase().includes(search)
      );
    }

    // Apply reliability filter
    if (reliabilityFilter !== 'all') {
      const reliabilityMap = {
        high: 'HIGH',
        medium: 'MEDIUM', 
        low: 'LOW'
      };
      filtered = filtered.filter(param =>
        param.data_reliability === reliabilityMap[reliabilityFilter]
      );
    }

    return filtered;
  }, [projectFilteredParameters, searchTerm, reliabilityFilter]);

  // Update counts to reflect project-filtered parameters
  const adjustedReliabilityCounts = React.useMemo(() => {
    const counts = projectFilteredParameters.reduce(
      (acc, param) => {
        acc.total++;
        switch (param.data_reliability) {
          case 'HIGH':
            acc.high++;
            break;
          case 'MEDIUM':
            acc.medium++;
            break;
          case 'LOW':
            acc.low++;
            break;
        }
        return acc;
      },
      { high: 0, medium: 0, low: 0, total: 0 }
    );
    return counts;
  }, [projectFilteredParameters]);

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
          filteredCount={parameters.length}
          totalCount={adjustedReliabilityCounts.total}
          reliabilityCounts={adjustedReliabilityCounts}
        />
      </div>

      <ProjectConfigLoader
        config={config}
        isLoading={configLoading}
        error={configError}
        onLoadFile={loadConfigFromFile}
        onClear={clearConfig}
      />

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