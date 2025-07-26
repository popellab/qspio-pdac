import React from 'react';
import { Parameter } from '../types/Parameter';
import { ReliabilityStars } from './ReliabilityStars';

interface ParameterDetailsProps {
  parameter: Parameter | null;
}

export function ParameterDetails({ parameter }: ParameterDetailsProps) {
  if (!parameter) {
    return (
      <div className="parameter-details empty">
        <div className="empty-state">
          <div className="empty-icon">📊</div>
          <div className="empty-title">Select a parameter</div>
          <div className="empty-description">
            Choose a parameter from the list to view its details
          </div>
        </div>
      </div>
    );
  }

  const formatDate = (dateStr: string): string => {
    try {
      const date = new Date(dateStr);
      return date.toLocaleDateString('en-US', { 
        year: 'numeric', 
        month: 'long',
        day: 'numeric'
      });
    } catch {
      return dateStr;
    }
  };

  const getReliabilityDescription = (level: string): string => {
    switch (level) {
      case 'HIGH': return 'High quality data with good experimental design';
      case 'MEDIUM': return 'Moderate quality data with some limitations';
      case 'LOW': return 'Limited data quality or significant uncertainties';
      default: return 'Unknown reliability level';
    }
  };

  const renderDOILink = (doi?: string) => {
    if (!doi) return null;
    const url = doi.startsWith('http') ? doi : `https://doi.org/${doi}`;
    return (
      <a 
        href={url} 
        target="_blank" 
        rel="noopener noreferrer"
        className="doi-link"
      >
        {doi}
      </a>
    );
  };

  return (
    <div className="parameter-details">
      <div className="details-header">
        <h2 className="parameter-name">{parameter.name}</h2>
        <div className="parameter-value">
          {parameter.value === "not available" ? "Not available" : `${parameter.value} ${parameter.units}`}
        </div>
      </div>

      <div className="parameter-definition">
        {parameter.definition}
      </div>

      {parameter.mathematical_role && (
        <div className="details-section">
          <h3>Mathematical Role</h3>
          <div className="mathematical-role">
            {parameter.mathematical_role}
          </div>
        </div>
      )}

      <div className="details-section">
        <h3>Study Overview</h3>
        <div className="study-info">
          {parameter.study_overview && (
            <div className="info-item">
              <span className="label">Study Overview:</span>
              <div className="value">{parameter.study_overview}</div>
            </div>
          )}
          {parameter.measurement_method && (
            <div className="info-item">
              <span className="label">Measurement Method:</span>
              <div className="value">{parameter.measurement_method}</div>
            </div>
          )}
          {parameter.disease_context && (
            <div className="info-item">
              <span className="label">Disease Context:</span>
              <div className="value">{parameter.disease_context}</div>
            </div>
          )}
        </div>
      </div>

      <div className="details-section">
        <h3>Results</h3>
        <div className="results-info">
          <div className="info-item">
            <span className="label">Value:</span>
            <div className="value">
              {parameter.value === "not available" ? "Not available" : `${parameter.value} ${parameter.units}`}
            </div>
          </div>
          {parameter.uncertainty && parameter.uncertainty !== "not available" && (
            <div className="info-item">
              <span className="label">Uncertainty:</span>
              <div className="value">
                {Array.isArray(parameter.uncertainty) 
                  ? `[${parameter.uncertainty.join(', ')}]` 
                  : parameter.uncertainty
                }
              </div>
            </div>
          )}
          {parameter.uncertainty_type && parameter.uncertainty_type !== "not available" && (
            <div className="info-item">
              <span className="label">Uncertainty Type:</span>
              <div className="value">{parameter.uncertainty_type}</div>
            </div>
          )}
          {parameter.distribution && parameter.distribution !== "not available" && (
            <div className="info-item">
              <span className="label">Distribution:</span>
              <div className="value">{parameter.distribution}</div>
            </div>
          )}
          {parameter.sample_description && parameter.sample_description !== "not available" && (
            <div className="info-item">
              <span className="label">Sample Description:</span>
              <div className="value">{parameter.sample_description}</div>
            </div>
          )}
        </div>
      </div>

      {parameter.notes_on_extraction && parameter.notes_on_extraction !== "not available" && (
        <div className="details-section">
          <h3>Notes on Extraction</h3>
          <div className="extraction-notes">
            {parameter.notes_on_extraction}
          </div>
        </div>
      )}

      <div className="details-section">
        <h3>Data Reliability</h3>
        <div className="reliability-info">
          <div className="info-item">
            <span className="label">Data Reliability:</span>
            <div className="value">
              <span className={`reliability-badge reliability-${parameter.data_reliability.toLowerCase()}`}>
                {parameter.data_reliability}
              </span>
              <ReliabilityStars reliability={parameter.data_reliability} size="small" />
            </div>
          </div>
          <div className="info-item">
            <span className="label">Extraction Confidence:</span>
            <div className="value">
              <span className={`reliability-badge reliability-${parameter.extraction_confidence.toLowerCase()}`}>
                {parameter.extraction_confidence}
              </span>
              <ReliabilityStars reliability={parameter.extraction_confidence} size="small" />
            </div>
          </div>
          <div className="reliability-description">
            {getReliabilityDescription(parameter.data_reliability)}
          </div>
        </div>
      </div>

      {parameter.key_limitations && parameter.key_limitations.length > 0 && (
        <div className="details-section">
          <h3>Key Limitations</h3>
          <ul className="limitations-list">
            {parameter.key_limitations.map((limitation, index) => (
              <li key={index}>{limitation}</li>
            ))}
          </ul>
        </div>
      )}

      <div className="details-section">
        <h3>Source Information</h3>
        <div className="source-info">
          <div className="info-item">
            <span className="label">Primary Source:</span>
            <div className="value">{parameter.primary_source.citation}</div>
          </div>
          {parameter.primary_source.doi && (
            <div className="info-item">
              <span className="label">DOI:</span>
              <div className="value">{renderDOILink(parameter.primary_source.doi)}</div>
            </div>
          )}
          {parameter.primary_source.figure_or_table && (
            <div className="info-item">
              <span className="label">Figure/Table:</span>
              <div className="value">{parameter.primary_source.figure_or_table}</div>
            </div>
          )}
          <div className="info-item">
            <span className="label">Source Count:</span>
            <div className="value">
              {parameter.source_count === 1 ? '1 source' : `${parameter.source_count} sources`}
            </div>
          </div>
          <div className="info-item">
            <span className="label">Last Updated:</span>
            <div className="value">{formatDate(parameter.last_updated)}</div>
          </div>
        </div>
      </div>
    </div>
  );
}