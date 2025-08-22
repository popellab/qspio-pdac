function prior_median = load_prior_median(param_name, cancer_type, varargin)
%LOAD_PRIOR_MEDIAN Load prior median from prior_metadata.yaml
%
% Quick lookup function to get just the median value from prior metadata
% for use in parameter loading and fallback scenarios.
%
% Inputs:
%   param_name  - Parameter name (e.g., 'gamma_T_aCTLA4')
%   cancer_type - Cancer type (e.g., 'PDAC', 'HCC', 'NSCLC')
%   varargin    - Optional parameters:
%                 'source', 'to-review'|'parameters' - Source directory (default: 'to-review')
%
% Output:
%   prior_median - Prior median value, or NaN if not found
%
% Example:
%   median_val = load_prior_median('gamma_T_aCTLA4', 'PDAC', 'source', 'to-review');

% Parse optional inputs
p = inputParser;
addParameter(p, 'source', 'to-review', @(x) ismember(x, {'to-review', 'parameters'}));
parse(p, varargin{:});
source_dir = p.Results.source;

% Get project root directory (assuming this function is in core/parameter_management/)
current_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(fileparts(current_dir));

% Construct path to prior_metadata.yaml file based on source
if strcmp(source_dir, 'to-review')
    metadata_file = fullfile(project_root, 'llm-workflows', 'to-review', ...
                            cancer_type, param_name, 'prior_metadata.yaml');
else % 'parameters'
    metadata_file = fullfile(project_root, 'parameters', ...
                            cancer_type, param_name, 'prior_metadata.yaml');
end

prior_median = NaN; % Default if not found

if exist(metadata_file, 'file')
    % Try YAML parsers, fallback to text parsing
    if exist('yaml.loadFile', 'file')
        metadata = yaml.loadFile(metadata_file);
    elseif exist('ReadYaml', 'file')
        metadata = ReadYaml(metadata_file);
    else
        % Simple text parsing for prior_median
        fid = fopen(metadata_file, 'r');
        text = fread(fid, inf, 'char=>char')';
        fclose(fid);
        
        pattern = 'prior_median:\s*([0-9.-]+)';
        matches = regexp(text, pattern, 'tokens');
        if ~isempty(matches)
            prior_median = str2double(matches{1}{1});
        end
        return;
    end
    
    if ~isempty(metadata) && isfield(metadata, 'prior_median')
        prior_median = metadata.prior_median;
    end
end

end