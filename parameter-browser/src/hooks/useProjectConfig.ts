import { useState, useEffect } from 'react';
import { ProjectConfig } from '../types/ProjectConfig';
import { Parameter } from '../types/Parameter';

export function useProjectConfig() {
  const [config, setConfig] = useState<ProjectConfig | null>(null);
  const [isLoading, setIsLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  // Check for config URL parameter on mount
  useEffect(() => {
    const loadConfigFromUrl = async (url: string) => {
      setIsLoading(true);
      setError(null);
      
      try {
        const response = await fetch(url);
        if (!response.ok) {
          throw new Error(`Failed to load config: ${response.statusText}`);
        }
        
        const text = await response.text();
        const config = parseYamlConfig(text);
        setConfig(config);
      } catch (err) {
        setError(err instanceof Error ? err.message : 'Failed to load config');
      } finally {
        setIsLoading(false);
      }
    };

    const urlParams = new URLSearchParams(window.location.search);
    const configUrl = urlParams.get('config');
    
    if (configUrl) {
      loadConfigFromUrl(configUrl);
    }
  }, []);


  const loadConfigFromFile = async (file: File) => {
    setIsLoading(true);
    setError(null);
    
    try {
      const text = await file.text();
      const config = parseYamlConfig(text);
      setConfig(config);
    } catch (err) {
      setError(err instanceof Error ? err.message : 'Failed to parse config file');
    } finally {
      setIsLoading(false);
    }
  };

  const parseYamlConfig = (yamlText: string): ProjectConfig => {
    // Simple YAML parser for our specific structure
    const lines = yamlText.split('\n');
    const config: ProjectConfig = {};
    
    let currentSection: string | null = null;
    let currentObject: any = null;
    
    for (const line of lines) {
      const trimmed = line.trim();
      
      // Skip comments and empty lines
      if (!trimmed || trimmed.startsWith('#')) continue;
      
      // Top-level keys
      if (trimmed.endsWith(':') && !trimmed.startsWith('-') && !trimmed.startsWith(' ')) {
        const key = trimmed.slice(0, -1);
        currentSection = key;
        
        if (key === 'parameter_preferences' || key === 'parameter_overrides') {
          currentObject = {};
          (config as any)[key] = currentObject;
        } else if (key === 'include_only' || key === 'exclude_list') {
          currentObject = [];
          (config as any)[key] = currentObject;
        }
        continue;
      }
      
      // Handle simple key-value pairs
      if (trimmed.includes(':') && !trimmed.startsWith('-')) {
        const [key, ...valueParts] = trimmed.split(':');
        const value = valueParts.join(':').trim();
        
        if (currentSection === 'parameter_preferences' || currentSection === 'parameter_overrides') {
          if (currentObject) {
            // Remove quotes from value
            const cleanValue = value.replace(/['"]/g, '');
            currentObject[key.trim()] = isNaN(Number(cleanValue)) ? cleanValue : Number(cleanValue);
          }
        } else if (!currentSection) {
          // Top-level properties
          const cleanValue = value.replace(/['"]/g, '');
          (config as any)[key.trim()] = cleanValue;
        }
        continue;
      }
      
      // Handle list items
      if (trimmed.startsWith('-')) {
        const value = trimmed.slice(1).trim().replace(/['"]/g, '');
        if (Array.isArray(currentObject)) {
          currentObject.push(value);
        }
      }
    }
    
    return config;
  };

  const filterParameters = (parameters: Parameter[]): Parameter[] => {
    if (!config) return parameters;
    
    let filtered = [...parameters];
    
    // Apply cancer_type filter
    if (config.cancer_type) {
      filtered = filtered.filter(param => param.cancer_type === config.cancer_type);
    }
    
    // Apply include_only filter
    if (config.include_only && config.include_only.length > 0) {
      filtered = filtered.filter(param => config.include_only!.includes(param.name));
    }
    
    // Apply exclude_list filter
    if (config.exclude_list && config.exclude_list.length > 0) {
      filtered = filtered.filter(param => !config.exclude_list!.includes(param.name));
    }
    
    // Apply parameter overrides
    if (config.parameter_overrides) {
      filtered = filtered.map(param => {
        const override = config.parameter_overrides![param.name];
        if (override !== undefined) {
          return {
            ...param,
            value: override,
            // Mark as overridden in the UI
            extraction_date: `${param.extraction_date} (overridden)`
          };
        }
        return param;
      });
    }
    
    return filtered;
  };

  const clearConfig = () => {
    setConfig(null);
    setError(null);
  };

  const loadConfigFromUrlExternal = async (url: string) => {
    setIsLoading(true);
    setError(null);
    
    try {
      const response = await fetch(url);
      if (!response.ok) {
        throw new Error(`Failed to load config: ${response.statusText}`);
      }
      
      const text = await response.text();
      const config = parseYamlConfig(text);
      setConfig(config);
    } catch (err) {
      setError(err instanceof Error ? err.message : 'Failed to load config');
    } finally {
      setIsLoading(false);
    }
  };

  return {
    config,
    isLoading,
    error,
    loadConfigFromFile,
    loadConfigFromUrl: loadConfigFromUrlExternal,
    filterParameters,
    clearConfig
  };
}