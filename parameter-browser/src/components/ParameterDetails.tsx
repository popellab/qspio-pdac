import React from 'react';
import { Parameter } from '../types/Parameter';
import { ReliabilityStars } from './ReliabilityStars';
import { InteractiveRCode } from './InteractiveRCode';
import { MarkdownWithCitations } from './MarkdownWithCitations';

interface ParameterDetailsProps {
  parameter: Parameter | null;
}

// Store per-parameter section states to preserve open/closed state when switching
const parameterSectionStates = new Map<string, {[key: string]: boolean}>();

export function ParameterDetails({ parameter }: ParameterDetailsProps) {
  // State for collapsible sections
  const [openSections, setOpenSections] = React.useState<{[key: string]: boolean}>({
    mathematical_role: false,
    study_overview: false,
    measurement_method: false,
    notes_on_extraction: false,
    location_derivation: false,
    scale_derivation: false,
    interactive_r_code: false,
    key_study_limitations: false,
    quality_assessment: false,
    source_information: false
  });

  // Restore section states when parameter changes
  React.useEffect(() => {
    if (parameter) {
      const paramKey = `${parameter.name}-${parameter.source_file}`;
      const savedState = parameterSectionStates.get(paramKey);
      if (savedState) {
        setOpenSections(savedState);
      } else {
        // Reset to default state for new parameter
        setOpenSections({
          mathematical_role: false,
          study_overview: false,
          measurement_method: false,
          notes_on_extraction: false,
          location_derivation: false,
          scale_derivation: false,
          interactive_r_code: false,
          key_study_limitations: false,
          quality_assessment: false,
          source_information: false
        });
      }
    }
  }, [parameter]);

  // Save section states when they change
  React.useEffect(() => {
    if (parameter) {
      const paramKey = `${parameter.name}-${parameter.source_file}`;
      parameterSectionStates.set(paramKey, openSections);
    }
  }, [parameter, openSections]);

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

  // Handler for citation clicks - scrolls to the corresponding source
  const handleCitationClick = (citationKey: string) => {
    // First, open the source information section if it's closed
    if (!openSections['source_information']) {
      setOpenSections(prev => ({ ...prev, source_information: true }));
    }
    
    // Wait a moment for the section to expand, then scroll to the source
    setTimeout(() => {
      const sourceElement = document.querySelector(`[data-source-key="${citationKey}"]`);
      if (sourceElement) {
        sourceElement.scrollIntoView({ 
          behavior: 'smooth', 
          block: 'center' 
        });
        // Add highlight and then trigger slow fade
        sourceElement.classList.add('citation-highlight');
        
        // Start the fade after a brief display
        setTimeout(() => {
          sourceElement.classList.add('fading');
        }, 1200); // Show highlight for 1200ms before starting fade
        
        // Remove classes after fade completes
        setTimeout(() => {
          sourceElement.classList.remove('citation-highlight', 'fading');
        }, 5300); // Total time: 1200ms display + 4000ms fade = 5200ms
      }
    }, 100);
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
    
    const isUrl = doi.startsWith('http');
    const url = isUrl ? doi : `https://doi.org/${doi}`;
    
    // For URLs, show a shortened version
    let displayText = doi;
    if (isUrl && doi.length > 50) {
      try {
        const urlObj = new URL(doi);
        displayText = `${urlObj.hostname}...`;
      } catch {
        // Fallback if URL parsing fails
        displayText = doi.substring(0, 50) + '...';
      }
    }
    
    return (
      <a
        href={url}
        target="_blank"
        rel="noopener noreferrer"
        className="doi-link"
        title={doi} // Show full URL/DOI on hover
      >
        {displayText}
      </a>
    );
  };

  const formatValue = (value: any): string => {
    if (value === null || value === undefined || value === "not available") {
      return "Not available";
    }
    if (typeof value === 'number') {
      // Format scientific notation nicely
      if (Math.abs(value) < 0.001 || Math.abs(value) > 1000) {
        return value.toExponential(3);
      }
      return value.toString();
    }
    return String(value);
  };

  const renderCollapsibleSection = (key: string, title: string, content: string | null | undefined, useMarkdown = false) => {
    if (!content) return null;
    
    const isOpen = openSections[key];
    const toggleSection = () => {
      setOpenSections(prev => ({
        ...prev,
        [key]: !prev[key]
      }));
    };
    
    return (
      <div className="collapsible-section">
        <button 
          className={`collapsible-header ${isOpen ? 'open' : ''}`}
          onClick={toggleSection}
        >
          <span className="collapse-icon">{isOpen ? '▼' : '▶'}</span>
          {title}
        </button>
        {isOpen && (
          <div className="collapsible-content">
            {useMarkdown ? (
              <div className="markdown-content">
                <MarkdownWithCitations onCitationClick={handleCitationClick}>
                  {content}
                </MarkdownWithCitations>
              </div>
            ) : (
              <pre className="formatted-text">{content}</pre>
            )}
          </div>
        )}
      </div>
    );
  };

  return (
    <div className="parameter-details">
      <div className="details-header">
        <h2 className="parameter-name">{parameter.name}</h2>
        <div className="parameter-meta">
          <div className="parameter-value">
            <span className="value-label">Value:</span>
            <span className="value-text">
              {formatValue(parameter.value)} {parameter.units && parameter.value !== "not available" ? parameter.units : ""}
            </span>
            {parameter.uncertainty && parameter.uncertainty !== "not available" && (
              <div className="uncertainty-info">
                <span className="uncertainty-label">
                  {parameter.uncertainty_type || "Uncertainty"}:
                </span>
                <span className="uncertainty-text">
                  {Array.isArray(parameter.uncertainty)
                    ? `[${parameter.uncertainty.map(v => formatValue(v)).join(', ')}]`
                    : formatValue(parameter.uncertainty)
                  } {parameter.units}
                </span>
              </div>
            )}
            <div className="parameter-badges">
              <span className="type-badge">{parameter.cancer_type.toUpperCase()}</span>
              <span className={`reliability-badge reliability-${parameter.data_reliability.toLowerCase()}`}>
                {parameter.data_reliability}
              </span>
            </div>
          </div>
        </div>
      </div>

      <div className="parameter-definition">
        <h3 className="definition-label">Definition</h3>
        <div className="definition-content">
          <MarkdownWithCitations onCitationClick={handleCitationClick}>
            {parameter.definition}
          </MarkdownWithCitations>
        </div>
      </div>


      {/* Mathematical Role - First collapsible section */}
      {renderCollapsibleSection("mathematical_role", "Mathematical Role", parameter.mathematical_role, true)}

      {/* Study Overview - Second collapsible section, with study context as bullets */}
      {renderCollapsibleSection(
        "study_overview", 
        "Study Overview", 
        `${parameter.study_overview || ''}${
          parameter.study_overview && (parameter.disease_context || (parameter.sample_description && parameter.sample_description !== "not available")) ? '\n\n\n' : ''
        }${parameter.disease_context ? `• **Disease Context:** ${parameter.disease_context}` : ''}${
          parameter.disease_context && parameter.sample_description && parameter.sample_description !== "not available" ? '\n\n' : ''
        }${parameter.sample_description && parameter.sample_description !== "not available" ? `• **Sample Description:** ${parameter.sample_description}` : ''}`, 
        true
      )}

      {/* Measurement Method - Third collapsible section */}
      {renderCollapsibleSection("measurement_method", "Measurement Method", parameter.measurement_method, true)}

      {/* Quality Assessment - Collapsible */}
      <div className="collapsible-section">
        <button 
          className={`collapsible-header ${openSections['quality_assessment'] ? 'open' : ''}`}
          onClick={() => setOpenSections(prev => ({ ...prev, quality_assessment: !prev.quality_assessment }))}
        >
          <span className="collapse-icon">{openSections['quality_assessment'] ? '▼' : '▶'}</span>
          Quality Assessment
        </button>
        {openSections['quality_assessment'] && (
          <div className="collapsible-content">
            <div className="quality-metrics" style={{ display: 'flex', flexDirection: 'column', gap: '16px' }}>
              <div className="quality-item" style={{ display: 'flex', alignItems: 'center', gap: '12px' }}>
                <span className="quality-label" style={{ minWidth: '140px', fontWeight: '500' }}>Data Reliability:</span>
                <div className="quality-value" style={{ display: 'flex', alignItems: 'center', gap: '8px' }}>
                  <span className={`reliability-badge reliability-${parameter.data_reliability.toLowerCase()}`}>
                    {parameter.data_reliability}
                  </span>
                  <ReliabilityStars reliability={parameter.data_reliability as 'HIGH' | 'MEDIUM' | 'LOW'} size="small" />
                </div>
              </div>
              
              <div className="quality-item" style={{ display: 'flex', alignItems: 'center', gap: '12px' }}>
                <span className="quality-label" style={{ minWidth: '140px', fontWeight: '500' }}>Extraction Confidence:</span>
                <div className="quality-value" style={{ display: 'flex', alignItems: 'center', gap: '8px' }}>
                  <span className={`reliability-badge reliability-${parameter.extraction_confidence.toLowerCase()}`}>
                    {parameter.extraction_confidence}
                  </span>
                  <ReliabilityStars reliability={parameter.extraction_confidence as 'HIGH' | 'MEDIUM' | 'LOW'} size="small" />
                </div>
              </div>
              
              <div className="quality-description" style={{ marginTop: '8px', padding: '12px', backgroundColor: '#f8f9fa', borderRadius: '6px', borderLeft: '3px solid #6c757d' }}>
                <em style={{ color: '#6c757d', fontSize: '0.9em' }}>{getReliabilityDescription(parameter.data_reliability)}</em>
              </div>
            </div>
          </div>
        )}
      </div>
      
      {/* Collapsible Detailed Sections */}
      {renderCollapsibleSection("notes_on_extraction", "Notes on Extraction", parameter.notes_on_extraction)}
      
      {/* Derivation Process - Always render to prevent unmounting/remounting */}
      <InteractiveRCode
        key="interactive-r-code" // Use stable key across all parameters
        code={parameter.derivation_process?.interactive_r_code || ''}
        title="Parameter Derivation"
        isCollapsed={!openSections['interactive_r_code']}
        onToggle={() => setOpenSections(prev => ({ ...prev, interactive_r_code: !prev.interactive_r_code }))}
        hidden={!parameter.derivation_process?.interactive_r_code} // Hide instead of unmounting
      />

      {/* Key Study Limitations */}
      {parameter.key_study_limitations && (
        typeof parameter.key_study_limitations === 'string' ? 
          renderCollapsibleSection(
            "key_study_limitations", 
            "Key Study Limitations", 
            parameter.key_study_limitations, 
            true
          ) : 
          Array.isArray(parameter.key_study_limitations) && parameter.key_study_limitations.length > 0 && 
          renderCollapsibleSection(
            "key_study_limitations", 
            "Key Study Limitations", 
            parameter.key_study_limitations.map(limitation => `- ${limitation}`).join('\n'), 
            true
          )
      )}

      {/* Source Information - Collapsible */}
      <div className="collapsible-section">
        <button 
          className={`collapsible-header ${openSections['source_information'] ? 'open' : ''}`}
          onClick={() => setOpenSections(prev => ({ ...prev, source_information: !prev.source_information }))}
        >
          <span className="collapse-icon">{openSections['source_information'] ? '▼' : '▶'}</span>
          Source Information
        </button>
        {openSections['source_information'] && (
          <div className="collapsible-content">
        <div className="source-info">
          {parameter.sources && parameter.sources.length > 0 ? (
            <div className="sources-list">
              {parameter.sources.map((source, index) => (
                <div key={source.key || index} className="source-item" data-source-key={source.key}>
                  <div className="source-key-top">{source.key}</div>
                  <div className="source-content">
                    {source.citation ? (
                      <div className="info-item">
                        <span className="label">Citation</span>
                        <div className="value citation">
                          <MarkdownWithCitations onCitationClick={handleCitationClick}>
                            {source.citation}
                          </MarkdownWithCitations>
                        </div>
                      </div>
                    ) : (source as any).description ? (
                      <div className="info-item">
                        <span className="label">Description</span>
                        <div className="value citation">
                          <MarkdownWithCitations onCitationClick={handleCitationClick}>
                            {(source as any).description}
                          </MarkdownWithCitations>
                        </div>
                      </div>
                    ) : (
                      <div className="info-item">
                        <span className="label">Source</span>
                        <div className="value citation">
                          <MarkdownWithCitations onCitationClick={handleCitationClick}>
                            {`${source.key} - Technical resource`}
                          </MarkdownWithCitations>
                        </div>
                      </div>
                    )}
                    
                    <div className="source-metadata">
                      {source.doi && (
                        <div className="info-item">
                          <span className="label">{source.doi.startsWith('http') ? 'URL' : 'DOI'}</span>
                          <div className="value">{renderDOILink(source.doi)}</div>
                        </div>
                      )}
                      {source.figure_or_table && (
                        <div className="info-item">
                          <span className="label">Figure/Table</span>
                          <div className="value">
                            <MarkdownWithCitations onCitationClick={handleCitationClick}>
                              {source.figure_or_table}
                            </MarkdownWithCitations>
                          </div>
                        </div>
                      )}
                    </div>

                    {source.text_snippet && (
                      <div className="info-item">
                        <span className="label">Text Snippet</span>
                        <div className="value text-snippet">
                          <MarkdownWithCitations onCitationClick={handleCitationClick}>
                            {source.text_snippet}
                          </MarkdownWithCitations>
                        </div>
                      </div>
                    )}
                  </div>
                </div>
              ))}
            </div>
          ) : (
            <div className="info-item">
              <span className="label">Citation:</span>
              <div className="value citation">{parameter.primary_source.citation}</div>
            </div>
          )}
          
          <div className="metadata-grid">
            <div className="info-item">
              <span className="label">Source File:</span>
              <div className="value">{parameter.source_file}</div>
            </div>
          </div>
        </div>
          </div>
        )}
      </div>
    </div>
  );
}
