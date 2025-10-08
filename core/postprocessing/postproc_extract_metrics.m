function [output_data, output_names] = postproc_extract_metrics(chunk_results, model, config, input_dir)
%POSTPROC_EXTRACT_METRICS Extract metrics from chunk simulation results
%
% Generic postprocessing function for extracting metrics from simulation results.
% Calls project-specific extraction function if provided.
%
% Inputs:
%   chunk_results  - Struct array of simulation results (each has .simData field)
%   model          - SimBiology model object
%   config         - Configuration struct with fields:
%                    .extractor_function - Name of function to call (e.g., 'PSA_extract_key_outputs')
%   input_dir      - Directory containing input files (not used by metrics, for consistency)
%
% Outputs:
%   output_data    - Matrix of extracted metrics (n_patients x n_metrics)
%   output_names   - Cell array of metric names
%
% Example:
%   config = struct('extractor_function', 'PSA_extract_key_outputs');
%   [data, names] = postproc_extract_metrics(chunk_results, model, config, input_dir);

output_data = [];
output_names = {};

if ~isfield(config, 'extractor_function') || isempty(config.extractor_function)
    fprintf('   No extractor function specified, skipping metrics extraction\n');
    return;
end

extractor_func = config.extractor_function;

if ~exist(extractor_func, 'file')
    fprintf('   Extractor function not found: %s, skipping metrics extraction\n', extractor_func);
    return;
end

try
    [output_data, output_names] = feval(extractor_func, chunk_results, model);
    fprintf('   Extracted %d metrics for %d patients\n', length(output_names), size(output_data, 1));
catch extract_err
    fprintf('   ⚠️  Metric extraction failed: %s\n', extract_err.message);
    output_data = [];
    output_names = {};
end

end
