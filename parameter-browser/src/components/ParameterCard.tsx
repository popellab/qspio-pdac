import React from 'react';
import { Parameter } from '../types/Parameter';
import { MarkdownWithCitations } from './MarkdownWithCitations';

interface ParameterCardProps {
  parameter: Parameter;
  isSelected: boolean;
  onClick: () => void;
}

export function ParameterCard({ parameter, isSelected, onClick }: ParameterCardProps) {
  return (
    <div
      className={`parameter-card ${isSelected ? 'selected' : ''}`}
      onClick={onClick}
    >
      <div className="parameter-name-main">{parameter.name}</div>
      
      <div className="parameter-header">
        <div className="parameter-definition">
          <MarkdownWithCitations onCitationClick={() => {}}>
            {parameter.definition}
          </MarkdownWithCitations>
        </div>
      </div>

      <div className="parameter-main">
        <div className="parameter-info">
          <div className="parameter-value">
            {parameter.value === "not available" ? "Not available" : (
              <>
                {parameter.value}{' '}
                <MarkdownWithCitations onCitationClick={() => {}}>
                  {parameter.units}
                </MarkdownWithCitations>
              </>
            )}
          </div>
        </div>
        <div className="parameter-badges-right">
          <span className={`type-badge ${parameter.cancer_type.toLowerCase()}`}>{parameter.cancer_type.toUpperCase()}</span>
        </div>
      </div>
    </div>
  );
}
