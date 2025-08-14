export interface Parameter {
  name: string;
  value: number | string; // Can be "not available"
  units: string;
  definition: string;
  mathematical_role?: string;
  measurement_method?: string;
  disease_context?: string;
  study_overview?: string;
  data_reliability: 'HIGH' | 'MEDIUM' | 'LOW';
  extraction_confidence: 'HIGH' | 'MEDIUM' | 'LOW';
  source_count: number;
  primary_source: {
    citation: string;
    doi?: string;
    figure_or_table?: string;
  };
  sources?: Array<{
    key: string;
    citation: string;
    description?: string;
    doi?: string;
    figure_or_table?: string;
    text_snippet?: string;
  }>;
  last_updated: string;
  key_limitations?: string[];
  cancer_type: string;
  source_file: string;
  available_sources?: string[];
  extraction_date?: string;
  // Results section fields
  uncertainty?: number[] | string; // Can be array or "not available"
  uncertainty_type?: string;
  distribution?: string;
  sample_description?: string;
  notes_on_extraction?: string;
  derivation_process?: {
    location_derivation_code?: string;
    scale_derivation_code?: string;
    interactive_r_code?: string;
  };
  key_study_limitations?: string[] | string;
}

export type ReliabilityLevel = 'all' | 'high' | 'medium' | 'low';
