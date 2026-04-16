function path_out = spqsp_resource(relative_path)
%SPQSP_RESOURCE Resolve a path under SPQSP_PDAC/PDAC/sim/resource/.
%
% Canonical biology YAMLs (drug_metadata.yaml, healthy_state.yaml) live
% in the SPQSP_PDAC repo. Both sides (C++ sim + MATLAB validation oracle)
% read them so constants never drift between implementations.
%
% Resolution order:
%   1. env var SPQSP_PDAC_ROOT if set
%   2. sibling directory ../SPQSP_PDAC next to pdac-build
%
% Usage:
%   p = spqsp_resource('healthy_state.yaml');
%   p = spqsp_resource('drug_metadata.yaml');

env_root = getenv('SPQSP_PDAC_ROOT');
if ~isempty(env_root)
    root = env_root;
else
    % pdac-build/scripts/spqsp_resource.m -> pdac-build -> ..
    here = fileparts(mfilename('fullpath'));
    root = fullfile(here, '..', '..', 'SPQSP_PDAC');
end

path_out = fullfile(root, 'PDAC', 'sim', 'resource', relative_path);

if ~isfile(path_out)
    error('spqsp_resource:NotFound', ...
        ['Resource not found: %s\n' ...
         'Set SPQSP_PDAC_ROOT env var or clone SPQSP_PDAC as a sibling of pdac-build.'], ...
        path_out);
end
end