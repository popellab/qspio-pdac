import React, { useState, useMemo } from 'react';
import { Parameter } from '../types/Parameter';

interface ParameterTableProps {
  parameters: Parameter[];
  loading: boolean;
}

interface TableRow {
  parameterName: string;
  definition: string;
  units: string;
  values: {
    [cancerType: string]: {
      value: number | string;
      reliability: string;
      source: string;
    };
  };
}

export function ParameterTable({ parameters, loading }: ParameterTableProps) {
  const [searchTerm, setSearchTerm] = useState('');
  const [sortBy, setSortBy] = useState<keyof TableRow>('parameterName');
  const [sortDirection, setSortDirection] = useState<'asc' | 'desc'>('asc');
  const [showCancerSpecificOnly, setShowCancerSpecificOnly] = useState(false);

  // Get unique cancer types
  const cancerTypes = useMemo(() => {
    const typeSet = new Set(parameters.map(p => p.cancer_type));
    const types = Array.from(typeSet).sort();
    // Put 'base' first if it exists
    const baseIndex = types.indexOf('base');
    if (baseIndex > -1) {
      types.splice(baseIndex, 1);
      types.unshift('base');
    }
    return types;
  }, [parameters]);

  // Group parameters by name and create table rows
  const tableData = useMemo(() => {
    const grouped = parameters.reduce((acc, param) => {
      const key = param.name;
      if (!acc[key]) {
        acc[key] = {
          parameterName: param.name,
          definition: param.definition,
          units: param.units,
          values: {}
        };
      }
      
      acc[key].values[param.cancer_type] = {
        value: param.value,
        reliability: param.data_reliability,
        source: param.primary_source.citation
      };
      
      return acc;
    }, {} as Record<string, TableRow>);

    return Object.values(grouped);
  }, [parameters]);

  // Filter and sort table data
  const filteredAndSortedData = useMemo(() => {
    let filtered = tableData;

    // Apply cancer-specific filter
    if (showCancerSpecificOnly) {
      filtered = filtered.filter(row => {
        // Check if parameter has at least one cancer-specific value (non-base)
        return Object.keys(row.values).some(cancerType => cancerType !== 'base');
      });
    }

    // Apply search filter
    if (searchTerm) {
      const search = searchTerm.toLowerCase();
      filtered = filtered.filter(row =>
        row.parameterName.toLowerCase().includes(search) ||
        row.definition.toLowerCase().includes(search) ||
        row.units.toLowerCase().includes(search)
      );
    }

    // Apply sorting
    filtered.sort((a, b) => {
      let aValue: any = a[sortBy];
      let bValue: any = b[sortBy];
      
      if (typeof aValue === 'string') {
        aValue = aValue.toLowerCase();
      }
      if (typeof bValue === 'string') {
        bValue = bValue.toLowerCase();
      }
      
      if (aValue < bValue) return sortDirection === 'asc' ? -1 : 1;
      if (aValue > bValue) return sortDirection === 'asc' ? 1 : -1;
      return 0;
    });

    return filtered;
  }, [tableData, searchTerm, sortBy, sortDirection, showCancerSpecificOnly]);

  const handleSort = (column: keyof TableRow) => {
    if (sortBy === column) {
      setSortDirection(sortDirection === 'asc' ? 'desc' : 'asc');
    } else {
      setSortBy(column);
      setSortDirection('asc');
    }
  };

  const getSortIcon = (column: keyof TableRow) => {
    if (sortBy !== column) return '↕️';
    return sortDirection === 'asc' ? '⬆️' : '⬇️';
  };

  const getReliabilityColor = (reliability: string) => {
    switch (reliability) {
      case 'HIGH': return 'reliability-high';
      case 'MEDIUM': return 'reliability-medium';
      case 'LOW': return 'reliability-low';
      default: return '';
    }
  };

  const exportToCSV = () => {
    const headers = ['Parameter Name', 'Definition', 'Units', ...cancerTypes.map(type => type.toUpperCase())];
    
    const csvContent = [
      headers.join(','),
      ...filteredAndSortedData.map(row => {
        const values = cancerTypes.map(type => {
          const cellData = row.values[type];
          return cellData ? `"${cellData.value}"` : '""';
        });
        return [
          `"${row.parameterName}"`,
          `"${row.definition.replace(/"/g, '""')}"`,
          `"${row.units}"`,
          ...values
        ].join(',');
      })
    ].join('\n');

    const blob = new Blob([csvContent], { type: 'text/csv;charset=utf-8;' });
    const link = document.createElement('a');
    const url = URL.createObjectURL(blob);
    link.setAttribute('href', url);
    link.setAttribute('download', `qspio-parameters-comparison-${new Date().toISOString().split('T')[0]}.csv`);
    link.style.visibility = 'hidden';
    document.body.appendChild(link);
    link.click();
    document.body.removeChild(link);
  };

  if (loading) {
    return (
      <div className="parameter-table-container">
        <div className="table-header">
          <h2>Parameter Comparison Table</h2>
          <div className="loading-message">Loading parameters...</div>
        </div>
      </div>
    );
  }

  return (
    <div className="parameter-table-container">
      <div className="table-header">
        <h2>Parameter Comparison Table</h2>
        <div className="table-controls">
          <div className="table-controls-left">
            <input
              type="text"
              placeholder="Search parameters..."
              value={searchTerm}
              onChange={(e) => setSearchTerm(e.target.value)}
              className="table-search"
            />
            <label className="filter-toggle">
              <input
                type="checkbox"
                checked={showCancerSpecificOnly}
                onChange={(e) => setShowCancerSpecificOnly(e.target.checked)}
              />
              <span className="toggle-text">Cancer-specific only</span>
            </label>
          </div>
          <div className="table-actions">
            <button
              onClick={exportToCSV}
              className="export-button"
              title="Export table to CSV"
            >
              📊 Export CSV
            </button>
            <div className="table-info">
              Showing {filteredAndSortedData.length} of {tableData.length} parameters
              {showCancerSpecificOnly && <span className="filter-indicator"> (cancer-specific)</span>}
            </div>
          </div>
        </div>
      </div>

      <div className="table-wrapper">
        <table className="parameter-comparison-table">
          <thead>
            <tr>
              <th 
                className="sortable"
                onClick={() => handleSort('parameterName')}
              >
                Parameter Name {getSortIcon('parameterName')}
              </th>
              <th>
                Definition
              </th>
              <th>
                Units
              </th>
              {cancerTypes.map(type => (
                <th key={type} className="cancer-type-header">
                  {type.toUpperCase()}
                </th>
              ))}
            </tr>
          </thead>
          <tbody>
            {filteredAndSortedData.map((row, index) => (
              <tr key={row.parameterName} className={index % 2 === 0 ? 'even-row' : 'odd-row'}>
                <td className="parameter-name">{row.parameterName}</td>
                <td className="definition" title={row.definition}>
                  {row.definition.length > 100 
                    ? `${row.definition.substring(0, 100)}...` 
                    : row.definition
                  }
                </td>
                <td className="units">{row.units}</td>
                {cancerTypes.map(type => {
                  const cellData = row.values[type];
                  return (
                    <td key={type} className="value-cell">
                      {cellData ? (
                        <div className={`value ${getReliabilityColor(cellData.reliability)}`}>
                          {typeof cellData.value === 'number' 
                            ? cellData.value.toExponential(2)
                            : cellData.value
                          }
                        </div>
                      ) : (
                        <div className="no-data">—</div>
                      )}
                    </td>
                  );
                })}
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </div>
  );
}