function batch_config = batch_config()
%BATCH_CONFIG Simplified batch configuration for SLURM execution
%
% Returns minimal batch configuration structure with only essential options.
% Complex features like QoS, email notifications, retry logic, and elaborate
% cleanup levels have been removed for simplicity and maintainability.

%% Essential SLURM Settings
batch_config.partition = 'shared';              % SLURM partition
batch_config.time_limit = '20:00';              % Job time limit (HH:MM:SS)
batch_config.memory_per_job = '2G';             % Memory per job
batch_config.jobs_per_chunk = 50;               % Patients per job

%% Environment
batch_config.matlab_module = 'matlab/R2024a';  % MATLAB module to load

%% SSH Settings (disabled by default)
batch_config.use_ssh = false;                  % Enable for remote clusters
batch_config.ssh_host = '';                    % e.g., 'login.cluster.edu'
batch_config.ssh_user = '';                    % SSH username (empty = current user)
batch_config.ssh_key = '';                     % SSH private key path (empty = default)
batch_config.remote_project_path = '';         % Project path on remote cluster

%% Execution Mode
batch_config.async_mode = false;               % false = wait for completion, true = return immediately

%% Load credentials from YAML file if it exists
if exist('batch_credentials.yaml', 'file')
    try
        creds = read_yaml_simple('batch_credentials.yaml');
        
        % SSH configuration
        if isfield(creds, 'ssh')
            ssh = creds.ssh;
            if isfield(ssh, 'host'), batch_config.ssh_host = ssh.host; end
            if isfield(ssh, 'user'), batch_config.ssh_user = ssh.user; end  
            if isfield(ssh, 'key'), batch_config.ssh_key = ssh.key; end
            if isfield(ssh, 'remote_project_path'), batch_config.remote_project_path = ssh.remote_project_path; end
            if ~isempty(batch_config.ssh_host)
                batch_config.use_ssh = true;
            end
        end
        
        % Cluster configuration  
        if isfield(creds, 'cluster')
            cluster = creds.cluster;
            if isfield(cluster, 'matlab_module'), batch_config.matlab_module = cluster.matlab_module; end
            if isfield(cluster, 'partition'), batch_config.partition = cluster.partition; end
        end
        
        fprintf('✅ Loaded credentials from batch_credentials.yaml\n');
    catch ME
        warning('BATCH_CONFIG:LoadFailed', 'Failed to load batch credentials: %s', ME.message);
    end
end

fprintf('Batch configuration loaded:\n');
fprintf('  Partition: %s, Memory: %s, Jobs/chunk: %d\n', ...
    batch_config.partition, batch_config.memory_per_job, batch_config.jobs_per_chunk);

if batch_config.use_ssh
    fprintf('  SSH: %s@%s\n', batch_config.ssh_user, batch_config.ssh_host);
end

end

function config = read_yaml_simple(filename)
%READ_YAML_SIMPLE Simple YAML parser for basic key-value structure
config = struct();
fid = fopen(filename, 'r');
if fid == -1, error('Could not open: %s', filename); end

current_section = '';
try
    while ~feof(fid)
        line = fgetl(fid);
        if ~ischar(line), continue; end
        
        orig_line = line;
        line = strtrim(line);
        
        % Skip empty lines and comments
        if isempty(line) || startsWith(line, '#'), continue; end
        
        % Section headers (no indentation)
        if ~startsWith(orig_line, ' ') && endsWith(line, ':')
            current_section = strrep(line, ':', '');
            config.(current_section) = struct();
            continue;
        end
        
        % Key-value pairs (with indentation)
        if startsWith(orig_line, '  ') && contains(line, ':')
            line = strtrim(line);
            colon_idx = find(line == ':', 1);
            if ~isempty(colon_idx)
                key = strtrim(line(1:colon_idx-1));
                value = strtrim(line(colon_idx+1:end));
                
                % Remove quotes
                if (startsWith(value, '"') && endsWith(value, '"')) || ...
                   (startsWith(value, "'") && endsWith(value, "'"))
                    value = value(2:end-1);
                end
                
                if ~isempty(current_section)
                    config.(current_section).(key) = value;
                else
                    config.(key) = value;
                end
            end
        end
    end
catch ME
    error('Error parsing YAML file: %s', ME.message);
finally
    if fid ~= -1
        fclose(fid);
    end
end
end