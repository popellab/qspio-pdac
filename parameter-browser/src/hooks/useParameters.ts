import { useState, useEffect, useMemo } from 'react';
import { Parameter, ReliabilityLevel } from '../types/Parameter';

interface ParameterData {
  metadata: {
    generated_at: string;
    total_parameters: number;
    source_directory: string;
    generator_version: string;
  };
  parameters: Parameter[];
}

export function useParameters() {
  const [data, setData] = useState<ParameterData | null>(null);
  const [loading, setLoading] = useState(true);
  const [error, setError] = useState<string | null>(null);
  const [searchTerm, setSearchTerm] = useState('');
  const [reliabilityFilter, setReliabilityFilter] = useState<ReliabilityLevel>('all');
  const [selectedParameter, setSelectedParameter] = useState<Parameter | null>(null);

  // Load parameter data
  useEffect(() => {
    async function loadParameters() {
      try {
        const response = await fetch('/parameters.json');
        if (!response.ok) {
          throw new Error(`HTTP error! status: ${response.status}`);
        }
        const parameterData: ParameterData = await response.json();
        setData(parameterData);
      } catch (err) {
        setError(err instanceof Error ? err.message : 'Failed to load parameters');
      } finally {
        setLoading(false);
      }
    }

    loadParameters();
  }, []);

  // Filter parameters based on search and reliability
  const filteredParameters = useMemo(() => {
    if (!data) return [];

    let filtered = data.parameters;

    // Apply search filter
    if (searchTerm) {
      const search = searchTerm.toLowerCase();
      filtered = filtered.filter(param =>
        param.name.toLowerCase().includes(search) ||
        param.definition.toLowerCase().includes(search) ||
        param.mathematical_role?.toLowerCase().includes(search)
      );
    }

    // Apply reliability filter
    if (reliabilityFilter !== 'all') {
      const reliabilityMap = {
        high: 'HIGH',
        medium: 'MEDIUM',
        low: 'LOW'
      };
      filtered = filtered.filter(param =>
        param.data_reliability === reliabilityMap[reliabilityFilter]
      );
    }

    return filtered;
  }, [data, searchTerm, reliabilityFilter]);

  // Get reliability counts for filter display
  const reliabilityCounts = useMemo(() => {
    if (!data) return { high: 0, medium: 0, low: 0, total: 0 };

    const counts = data.parameters.reduce(
      (acc, param) => {
        acc.total++;
        switch (param.data_reliability) {
          case 'HIGH':
            acc.high++;
            break;
          case 'MEDIUM':
            acc.medium++;
            break;
          case 'LOW':
            acc.low++;
            break;
        }
        return acc;
      },
      { high: 0, medium: 0, low: 0, total: 0 }
    );

    return counts;
  }, [data]);

  return {
    parameters: filteredParameters,
    allParameters: data?.parameters || [],
    metadata: data?.metadata || null,
    loading,
    error,
    searchTerm,
    setSearchTerm,
    reliabilityFilter,
    setReliabilityFilter,
    selectedParameter,
    setSelectedParameter,
    reliabilityCounts,
    filteredCount: filteredParameters.length
  };
}
