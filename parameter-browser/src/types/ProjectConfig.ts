export interface ProjectConfig {
  cancer_type?: string;
  parameter_preferences?: {
    [parameterName: string]: string;
  } & {
    default_selection?: string;
  };
  parameter_overrides?: {
    [parameterName: string]: number | string;
  };
  include_only?: string[];
  exclude_list?: string[];
}
