import React from 'react';
import { ReliabilityLevel } from '../types/Parameter';

interface SearchBarProps {
  searchTerm: string;
  onSearchChange: (term: string) => void;
  reliabilityFilter: ReliabilityLevel;
  onReliabilityChange: (level: ReliabilityLevel) => void;
  filteredCount: number;
  totalCount: number;
  reliabilityCounts: {
    high: number;
    medium: number;
    low: number;
    total: number;
  };
}

export function SearchBar({ 
  searchTerm, 
  onSearchChange, 
  reliabilityFilter, 
  onReliabilityChange,
  filteredCount,
  totalCount,
  reliabilityCounts
}: SearchBarProps) {
  return (
    <div className="search-bar">
      <div className="search-controls">
        <input
          type="text"
          placeholder="Search parameters (e.g., IL2, killing, proliferation)"
          value={searchTerm}
          onChange={(e) => onSearchChange(e.target.value)}
          className="search-input"
        />
        
        <select
          value={reliabilityFilter}
          onChange={(e) => onReliabilityChange(e.target.value as ReliabilityLevel)}
          className="reliability-filter"
        >
          <option value="all">All Reliability ({reliabilityCounts.total})</option>
          <option value="high">High Reliability ({reliabilityCounts.high})</option>
          <option value="medium">Medium Reliability ({reliabilityCounts.medium})</option>
          <option value="low">Low Reliability ({reliabilityCounts.low})</option>
        </select>
      </div>
      
      <div className="results-count">
        Showing {filteredCount} of {totalCount} parameters
      </div>
    </div>
  );
}