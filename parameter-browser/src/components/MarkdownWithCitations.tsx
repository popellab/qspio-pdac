import React from 'react';
import ReactMarkdown from 'react-markdown';
import remarkMath from 'remark-math';
import remarkGfm from 'remark-gfm';
import rehypeKatex from 'rehype-katex';
import 'katex/dist/katex.min.css';
import { CitationLinks } from './CitationLinks';

interface MarkdownWithCitationsProps {
  children: string;
  onCitationClick?: (citationKey: string) => void;
}

/**
 * Markdown component that automatically converts citation references to clickable links.
 */
export function MarkdownWithCitations({ children, onCitationClick }: MarkdownWithCitationsProps) {
  return (
    <ReactMarkdown
      remarkPlugins={[remarkGfm, remarkMath]}
      rehypePlugins={[rehypeKatex]}
      components={{
        // Override text nodes to process citations
        p: ({ children }) => (
          <p>
            {React.Children.map(children, (child) => 
              typeof child === 'string' ? (
                <CitationLinks text={child} onCitationClick={onCitationClick} />
              ) : (
                child
              )
            )}
          </p>
        ),
        li: ({ children }) => (
          <li>
            {React.Children.map(children, (child) => 
              typeof child === 'string' ? (
                <CitationLinks text={child} onCitationClick={onCitationClick} />
              ) : (
                child
              )
            )}
          </li>
        ),
        em: ({ children }) => (
          <em>
            {React.Children.map(children, (child) => 
              typeof child === 'string' ? (
                <CitationLinks text={child} onCitationClick={onCitationClick} />
              ) : (
                child
              )
            )}
          </em>
        ),
        strong: ({ children }) => (
          <strong>
            {React.Children.map(children, (child) => 
              typeof child === 'string' ? (
                <CitationLinks text={child} onCitationClick={onCitationClick} />
              ) : (
                child
              )
            )}
          </strong>
        ),
        // Handle text directly inside other elements
        text: ({ children }) => 
          typeof children === 'string' ? (
            <CitationLinks text={children} onCitationClick={onCitationClick} />
          ) : (
            <>{children}</>
          )
      }}
    >
      {children}
    </ReactMarkdown>
  );
}