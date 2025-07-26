import React, { useRef } from 'react';
import { ProjectConfig } from '../types/ProjectConfig';

interface ProjectConfigLoaderProps {
  config: ProjectConfig | null;
  isLoading: boolean;
  error: string | null;
  onLoadFile: (file: File) => void;
  onClear: () => void;
}

export function ProjectConfigLoader({ 
  config, 
  isLoading, 
  error, 
  onLoadFile, 
  onClear 
}: ProjectConfigLoaderProps) {
  const fileInputRef = useRef<HTMLInputElement>(null);

  const handleFileSelect = (event: React.ChangeEvent<HTMLInputElement>) => {
    const file = event.target.files?.[0];
    if (file) {
      onLoadFile(file);
    }
  };

  const handleLoadClick = () => {
    fileInputRef.current?.click();
  };

  return (
    <div className="project-config-loader">
      <div className="config-controls">
        <button 
          className="config-button load-button"
          onClick={handleLoadClick}
          disabled={isLoading}
        >
          {isLoading ? '⏳ Loading...' : '📁 Load Project Config'}
        </button>
        
        {config && (
          <button 
            className="config-button clear-button"
            onClick={onClear}
          >
            ✖️ Clear Config
          </button>
        )}
      </div>

      <input
        ref={fileInputRef}
        type="file"
        accept=".yaml,.yml"
        onChange={handleFileSelect}
        style={{ display: 'none' }}
      />

      {error && (
        <div className="config-error">
          ⚠️ {error}
        </div>
      )}

      {config && (
        <div className="config-status">
          <div className="config-info">
            ✅ Project config loaded
            {config.cancer_type && <span> • Cancer type: {config.cancer_type}</span>}
            {config.include_only && <span> • Include only: {config.include_only.length} parameters</span>}
            {config.exclude_list && <span> • Excluding: {config.exclude_list.length} parameters</span>}
          </div>
        </div>
      )}
    </div>
  );
}