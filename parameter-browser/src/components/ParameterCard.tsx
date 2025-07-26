import React from 'react';
import { Parameter } from '../types/Parameter';
import { ReliabilityStars } from './ReliabilityStars';

interface ParameterCardProps {
  parameter: Parameter;
  isSelected: boolean;
  onClick: () => void;
}

export function ParameterCard({ parameter, isSelected, onClick }: ParameterCardProps) {
  const formatDate = (dateStr: string): string => {
    try {
      const date = new Date(dateStr);
      return date.toLocaleDateString('en-US', { 
        year: 'numeric', 
        month: 'short' 
      });
    } catch {
      return dateStr;
    }
  };

  const getSourceText = (count: number): string => {
    return count === 1 ? '1 source' : `${count} sources`;
  };

  return (
    <div 
      className={`parameter-card ${isSelected ? 'selected' : ''} reliability-${parameter.data_reliability.toLowerCase()}`}
      onClick={onClick}
    >
      <div className="parameter-header">
        <div className="parameter-definition">{parameter.definition}</div>
        <div className="reliability-indicator">
          <span className={`reliability-badge reliability-${parameter.data_reliability.toLowerCase()}`}>
            {parameter.data_reliability}
          </span>
          <ReliabilityStars reliability={parameter.data_reliability} size="small" />
        </div>
      </div>
      
      <div className="parameter-name-subtitle">{parameter.name}</div>
      
      <div className="parameter-value">
        {parameter.value === "not available" ? "Not available" : `${parameter.value} ${parameter.units}`}
      </div>
      
      <div className="parameter-meta">
        {getSourceText(parameter.source_count)} • Updated {formatDate(parameter.last_updated)}
      </div>
    </div>
  );
}