import React, { useState, useEffect, useRef, useCallback } from 'react';
import { WebR } from 'webr';
import Prism from 'prismjs';
import 'prismjs/components/prism-r';
import 'prismjs/themes/prism.css';

interface InteractiveRCodeProps {
  code: string;
  title: string;
  isCollapsed?: boolean;
  onToggle?: () => void;
  hidden?: boolean;
}

// Store per-parameter state to preserve edits when switching
const parameterState = new Map<string, {
  editedCode: string;
  output: string;
  error: string;
}>();

// Create WebR instance outside component (singleton pattern like the example)
let webRInstance: WebR | null = null;

export function InteractiveRCode({ 
  code, 
  title, 
  isCollapsed = true,
  onToggle,
  hidden = false
}: InteractiveRCodeProps) {
  // Create a stable unique identifier for this instance based on content
  const componentId = React.useMemo(() => {
    // If no code, return a placeholder ID
    if (!code) {
      return 'no-code';
    }
    // Create a simple hash of the code content
    let hash = 0;
    for (let i = 0; i < code.length; i++) {
      const char = code.charCodeAt(i);
      hash = ((hash << 5) - hash) + char;
      hash = hash & hash; // Convert to 32-bit integer
    }
    return `${title}-${hash}`;
  }, [title, code]);
  const [isWebRReady, setIsWebRReady] = useState(false);
  const [isLoading, setIsLoading] = useState(false);
  const [output, setOutput] = useState<string>('');
  const [error, setError] = useState<string>('');
  const [isExecuting, setIsExecuting] = useState(false);
  const [editableCode, setEditableCode] = useState<string>(code);
  const textareaRef = useRef<HTMLTextAreaElement>(null);
  const highlightRef = useRef<HTMLPreElement>(null);
  const outputRef = useRef<HTMLDivElement>(null);

  // Initialize WebR instance once
  useEffect(() => {
    async function initWebR() {
      if (webRInstance || isLoading) return;
      
      setIsLoading(true);
      setError('');
      
      try {
        console.log('Initializing WebR...');
        
        if (!webRInstance) {
          webRInstance = new WebR();
        }
        
        await webRInstance.init();
        console.log('WebR initialized successfully!');
        
        setIsWebRReady(true);
        setIsLoading(false);
      } catch (err) {
        console.error('WebR initialization failed:', err);
        setError(`Failed to initialize WebR: ${err instanceof Error ? err.message : String(err)}`);
        setIsLoading(false);
      }
    }

    // Only initialize when component is expanded
    if (!isCollapsed && !isWebRReady && !webRInstance) {
      initWebR();
    }
  }, [isCollapsed, isWebRReady, isLoading]);

  // Update editable code when prop changes (for parameter switching)
  useEffect(() => {
    const paramKey = componentId; // Use the unique component ID as the key
    
    // Skip state management for parameters without R code
    if (!code) {
      setEditableCode('');
      setOutput('');
      setError('');
      return;
    }
    
    // Restore state for this parameter if it exists
    const savedState = parameterState.get(paramKey);
    if (savedState) {
      setEditableCode(savedState.editedCode);
      setOutput(savedState.output);
      setError(savedState.error);
    } else {
      // First time seeing this parameter, initialize with original code
      setEditableCode(code);
      setOutput('');
      setError('');
    }
    
    // Clear R environment variables when switching parameters
    if (webRInstance && isWebRReady) {
      webRInstance.evalR('rm(list = ls(all.names = FALSE))').catch(err => {
        console.warn('Failed to clear R environment:', err);
      });
    }
  }, [componentId, code, isWebRReady]);

  // Auto-resize textarea to fit all content and update syntax highlighting
  useEffect(() => {
    if (textareaRef.current) {
      // Reset height to auto to get the natural height
      textareaRef.current.style.height = 'auto';
      // Set height to match scroll height (content height)
      textareaRef.current.style.height = `${textareaRef.current.scrollHeight}px`;
    }
    
    // Update syntax highlighting
    if (highlightRef.current) {
      highlightRef.current.innerHTML = Prism.highlight(editableCode, Prism.languages.r, 'r');
    }
  }, [editableCode, isWebRReady]);

  // Re-apply syntax highlighting when component becomes visible (collapsed state changes)
  useEffect(() => {
    if (!isCollapsed && highlightRef.current) {
      // Small delay to ensure the DOM is rendered
      setTimeout(() => {
        if (highlightRef.current) {
          highlightRef.current.innerHTML = Prism.highlight(editableCode, Prism.languages.r, 'r');
        }
      }, 50);
    }
  }, [isCollapsed, editableCode]);

  // Save current state for this parameter
  const saveParameterState = useCallback(() => {
    const paramKey = componentId;
    // Only save state for parameters that have R code
    if (paramKey !== 'no-code') {
      parameterState.set(paramKey, {
        editedCode: editableCode,
        output: output,
        error: error
      });
    }
  }, [componentId, editableCode, output, error]);

  // Debounced save when editableCode changes
  useEffect(() => {
    const timeoutId = setTimeout(() => {
      saveParameterState();
    }, 500); // Save after 500ms of no changes

    return () => clearTimeout(timeoutId);
  }, [editableCode, output, error, saveParameterState]);

  const executeCode = async () => {
    if (!webRInstance || !isWebRReady || isExecuting) return;

    setIsExecuting(true);
    setOutput('');
    setError('');

    try {
      console.log('Executing R code...', editableCode);
      
      // Execute the code and capture output with better debugging
      const result = await webRInstance.evalR(`
        tryCatch({
          capture.output({
            ${editableCode}
          })
        }, error = function(e) {
          paste("Error:", e$message)
        })
      `);
      
      console.log('R execution result:', result);
      
      try {
        // Try to convert result to JS values
        if (result && typeof (result as any).toArray === 'function') {
          const outputArray = await (result as any).toArray();
          console.log('Output array:', outputArray);
          setOutput(Array.isArray(outputArray) ? outputArray.join('\n') : String(outputArray));
        } else if (result && typeof (result as any).values === 'function') {
          const outputArray = await (result as any).values();
          console.log('Output values:', outputArray);
          setOutput(Array.isArray(outputArray) ? outputArray.join('\n') : String(outputArray));
        } else {
          console.log('Direct result:', result);
          setOutput(String(result));
        }
        
        // Auto-scroll to output after execution
        setTimeout(() => {
          if (outputRef.current) {
            outputRef.current.scrollIntoView({ 
              behavior: 'smooth', 
              block: 'start' 
            });
          }
        }, 100);
      } finally {
        if (result && webRInstance.destroy) {
          webRInstance.destroy(result);
        }
      }

    } catch (err) {
      console.error('R execution error:', err);
      setError(`R execution error: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setIsExecuting(false);
      // Save state after execution
      saveParameterState();
    }
  };


  // Don't render anything if hidden, but keep component mounted to preserve state
  if (hidden) {
    return null;
  }

  return (
    <div className="interactive-r-code">
      <div className="collapsible-section">
        <button 
          className={`collapsible-header ${!isCollapsed ? 'open' : ''}`}
          onClick={onToggle}
        >
          <span className="collapse-icon">{!isCollapsed ? '▼' : '▶'}</span>
          {title}
          <span className="r-badge">R</span>
        </button>
        
        {!isCollapsed && (
          <div className="collapsible-content">
            {isLoading && (
              <div className="webr-loading">
                <div className="loading-spinner"></div>
                <span>Loading WebR environment...</span>
              </div>
            )}
            
            {error && (
              <div className="webr-error">
                <strong>Error:</strong> {error}
                <div className="fallback-content" style={{ marginTop: '1rem' }}>
                  <h4>R Code (Read-only)</h4>
                  <pre className="r-code">{code}</pre>
                  <p style={{ fontSize: '0.875rem', opacity: 0.7 }}>
                    WebR is not available. The R code above shows the derivation logic.
                  </p>
                </div>
              </div>
            )}

            {isWebRReady && !isLoading && (
              <div className="r-interactive-panel">
                <div className="r-editor-container">
                  <div className="editor-header">
                    <h4>Interactive R code editor</h4>
                    <button
                      className="run-code-btn"
                      onClick={executeCode}
                      disabled={isExecuting}
                    >
                      {isExecuting ? (
                        <>
                          <div className="loading-spinner small"></div>
                          Running...
                        </>
                      ) : (
                        'Run code'
                      )}
                    </button>
                  </div>
                  
                  <div className="code-editor">
                    <div className="line-numbers">
                      {editableCode.split('\n').map((_, index) => (
                        <div key={index} className="line-number">
                          {index + 1}
                        </div>
                      ))}
                    </div>
                    
                    <div className="editor-content">
                      <pre
                        ref={highlightRef}
                        className="syntax-highlight"
                        aria-hidden="true"
                      />
                      <textarea
                        ref={textareaRef}
                        className="code-textarea"
                        value={editableCode}
                        onChange={(e) => {
                          setEditableCode(e.target.value);
                          // Save state when code is edited (debounced via useEffect)
                        }}
                        spellCheck={false}
                        placeholder="Enter R code here..."
                      />
                    </div>
                  </div>
                </div>

                {output && (
                  <div ref={outputRef} className="r-output">
                    <h4>Output</h4>
                    <pre className="output-text">{output}</pre>
                  </div>
                )}

              </div>
            )}
          </div>
        )}
      </div>
    </div>
  );
}