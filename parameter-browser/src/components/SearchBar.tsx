import React from 'react';

interface SearchBarProps {
  searchTerm: string;
  onSearchChange: (term: string) => void;
  filteredCount: number;
  totalCount: number;
}

export function SearchBar({
  searchTerm,
  onSearchChange,
  filteredCount,
  totalCount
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
      </div>

      <div className="results-count">
        Showing {filteredCount} of {totalCount} parameters
      </div>
    </div>
  );
}
