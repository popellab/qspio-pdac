import React from 'react';
import { Parameter } from '../types/Parameter';
import { ReliabilityStars } from './ReliabilityStars';
import { MarkdownWithCitations } from './MarkdownWithCitations';

interface ParameterCardProps {
  parameter: Parameter;
  isSelected: boolean;
  onClick: () => void;
}

export function ParameterCard({ parameter, isSelected, onClick }: ParameterCardProps) {
  const reliabilityClass = parameter.data_reliability?.toLowerCase() || 'unknown';
  const reliabilityDisplay = parameter.data_reliability || 'UNKNOWN';

  return (
    <div
      className={`parameter-card ${isSelected ? 'selected' : ''} reliability-${reliabilityClass}`}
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
        <div className="reliability-indicator">
          <span className={`reliability-badge reliability-${reliabilityClass}`}>
            {reliabilityDisplay}
          </span>
          <ReliabilityStars reliability={parameter.data_reliability || 'UNKNOWN'} size="small" />
        </div>
      </div>
    </div>
  );
}
