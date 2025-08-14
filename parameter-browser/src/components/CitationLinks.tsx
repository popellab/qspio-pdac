import React from 'react';

interface CitationLinksProps {
  text: string;
  onCitationClick?: (citationKey: string) => void;
}

/**
 * Component that converts citation references like [FARAGHER_2021] or [MASAMUNE_2008_PSC_PICP; PSC_TGFB_FOLD_HIGH] 
 * into clickable links that can scroll to the corresponding source.
 * Each citation must contain at least one underscore to be valid.
 */
export function CitationLinks({ text, onCitationClick }: CitationLinksProps) {
  if (!text) return <span>{text}</span>;

  // Pattern to match citations in brackets or parentheses
  // Must contain at least one underscore surrounded by characters: \w+_\w+
  // Matches: [AUTHOR_YEAR], [AUTHOR_YEAR_DETAIL], [CITE1; CITE2; CITE3], (CITE1; CITE2), etc.
  const citationPattern = /(\[([A-Z][A-Z0-9_]*\w+_\w+[A-Z0-9_]*(?:\s*;\s*[A-Z][A-Z0-9_]*\w+_\w+[A-Z0-9_]*)*)\]|\(([A-Z][A-Z0-9_]*\w+_\w+[A-Z0-9_]*(?:\s*;\s*[A-Z][A-Z0-9_]*\w+_\w+[A-Z0-9_]*)*)\))/g;

  const parts: (string | React.ReactElement)[] = [];
  let lastIndex = 0;
  let match: RegExpExecArray | null;

  while ((match = citationPattern.exec(text)) !== null) {
    // Extract values from match to avoid closure issues
    const matchIndex = match.index;
    const matchLength = match[0].length;
    const fullMatch = match[1]; // Full match including brackets/parentheses
    const citationContent = match[2] || match[3]; // Citation content without brackets/parentheses
    const isInBrackets = !!match[2]; // Check if it's in brackets vs parentheses

    // Add text before the citation
    if (matchIndex > lastIndex) {
      parts.push(text.slice(lastIndex, matchIndex));
    }
    
    // Split multiple citations by semicolon and create individual clickable links
    const citations = citationContent.split(/\s*;\s*/);
    
    if (citations.length === 1) {
      // Single citation - make the whole thing clickable
      parts.push(
        <button
          key={`${matchIndex}-${citationContent}`}
          className="citation-link"
          onClick={() => onCitationClick?.(citationContent)}
          title={`Jump to source: ${citationContent}`}
          style={{
            background: 'none',
            border: 'none',
            color: '#0066cc',
            textDecoration: 'underline',
            cursor: 'pointer',
            padding: 0,
            font: 'inherit',
          }}
        >
          {fullMatch}
        </button>
      );
    } else {
      // Multiple citations - create individual links within brackets/parentheses
      const openBracket = isInBrackets ? '[' : '(';
      const closeBracket = isInBrackets ? ']' : ')';
      
      parts.push(openBracket);
      citations.forEach((citation, index) => {
        if (index > 0) {
          parts.push('; ');
        }
        parts.push(
          <button
            key={`${matchIndex}-${citation}-${index}`}
            className="citation-link"
            onClick={() => onCitationClick?.(citation)}
            title={`Jump to source: ${citation}`}
            style={{
              background: 'none',
              border: 'none',
              color: '#0066cc',
              textDecoration: 'underline',
              cursor: 'pointer',
              padding: 0,
              font: 'inherit',
            }}
          >
            {citation}
          </button>
        );
      });
      parts.push(closeBracket);
    }

    lastIndex = matchIndex + matchLength;
  }

  // Add remaining text
  if (lastIndex < text.length) {
    parts.push(text.slice(lastIndex));
  }

  // If no citations were found, just return the original text
  if (parts.length === 0) {
    return <span>{text}</span>;
  }

  return <>{parts}</>;
}