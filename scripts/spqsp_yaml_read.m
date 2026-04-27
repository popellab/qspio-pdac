function s = spqsp_yaml_read(filepath)
%SPQSP_YAML_READ Read a YAML file using SPQSP_PDAC's yaml_read.m.
%
% Thin wrapper that ensures SPQSP_PDAC/PDAC/sim/tests/ is on the path
% (so the single canonical yaml_read.m is used by both repos) and calls
% it. Prefer this over adding a path manually from each caller.

here = fileparts(mfilename('fullpath'));
env_root = getenv('SPQSP_PDAC_ROOT');
if ~isempty(env_root)
    tests_dir = fullfile(env_root, 'PDAC', 'sim', 'tests');
else
    tests_dir = fullfile(here, '..', '..', 'SPQSP_PDAC', 'PDAC', 'sim', 'tests');
end

if ~isfolder(tests_dir)
    error('spqsp_yaml_read:PathNotFound', ...
        'SPQSP_PDAC tests dir not found at %s', tests_dir);
end
if exist('yaml_read', 'file') ~= 2
    addpath(tests_dir);
end

s = yaml_read(filepath);
end