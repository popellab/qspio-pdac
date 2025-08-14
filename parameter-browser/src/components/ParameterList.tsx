import React from 'react';
import { Parameter } from '../types/Parameter';
import { ParameterCard } from './ParameterCard';
import { SearchBar } from './SearchBar';

interface ParameterListProps {
  parameters: Parameter[];
  selectedParameter: Parameter | null;
  onParameterSelect: (parameter: Parameter) => void;
  loading: boolean;
  searchTerm: string;
  onSearchChange: (term: string) => void;
  filteredCount: number;
  totalCount: number;
}

export function ParameterList({
  parameters,
  selectedParameter,
  onParameterSelect,
  loading,
  searchTerm,
  onSearchChange,
  filteredCount,
  totalCount
}: ParameterListProps) {
  if (loading) {
    return (
      <div className="parameter-list loading">
        <div className="loading-skeleton">
          {Array.from({ length: 5 }).map((_, i) => (
            <div key={i} className="skeleton-card">
              <div className="skeleton-header"></div>
              <div className="skeleton-value"></div>
              <div className="skeleton-meta"></div>
            </div>
          ))}
        </div>
      </div>
    );
  }

  if (parameters.length === 0) {
    return (
      <div className="parameter-list empty">
        <div className="parameter-list-header">
          <h2>QSPIO Parameters</h2>
        </div>
        <SearchBar
          searchTerm={searchTerm}
          onSearchChange={onSearchChange}
          filteredCount={filteredCount}
          totalCount={totalCount}
        />
        <div className="empty-state">
          <div className="empty-icon">🔍</div>
          <div className="empty-title">No parameters found</div>
          <div className="empty-description">
            Try adjusting your search terms
          </div>
        </div>
      </div>
    );
  }

  return (
    <div className="parameter-list">
      <div className="parameter-list-header">
        <h2>QSPIO Parameters</h2>
      </div>
      <SearchBar
        searchTerm={searchTerm}
        onSearchChange={onSearchChange}
        filteredCount={filteredCount}
        totalCount={totalCount}
      />
      <div className="parameter-cards">
        {parameters.map((parameter) => (
          <ParameterCard
            key={`${parameter.name}-${parameter.cancer_type}-${parameter.source_file}`}
            parameter={parameter}
            isSelected={selectedParameter?.name === parameter.name && selectedParameter?.cancer_type === parameter.cancer_type && selectedParameter?.source_file === parameter.source_file}
            onClick={() => onParameterSelect(parameter)}
          />
        ))}
      </div>
    </div>
  );
}
