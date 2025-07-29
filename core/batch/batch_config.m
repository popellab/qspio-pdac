function batch_config = batch_config()
%BATCH_CONFIG Configure SLURM batch processing settings for cluster execution
%
% Returns:
%   batch_config - Structure containing SLURM batch configuration parameters
%
% Example:
%   batch_config = batch_config();
%   batch_config.partition = 'gpu';  % Customize for your cluster
%
% Configuration can be customized based on your cluster setup:
%   - Adjust partition, time limits, and memory based on available resources
%   - Set jobs_per_chunk based on simulation complexity and time constraints
%   - Configure paths for your cluster's filesystem layout

%% Basic SLURM Settings
batch_config.partition = 'shared';              % SLURM partition name
batch_config.time_limit = '20:00';           % Job time limit (HH:MM:SS)
batch_config.memory_per_job = '2G';             % Memory per job
batch_config.jobs_per_chunk = 20;               % Jobs processed per SLURM batch job

%% Environment Settings
batch_config.matlab_module = 'matlab/R2024a';  % MATLAB module to load
batch_config.job_name_prefix = 'batch';        % Prefix for job names

%% Resource Management
batch_config.max_concurrent_jobs = 20;         % Maximum simultaneous jobs
batch_config.job_dependency = true;            % Use job dependencies for cleanup
batch_config.email_notification = false;       % Email on job completion

%% File System Settings
% These will be auto-configured based on project directory
batch_config.base_output_dir = '';             % Auto-set to projects/{name}/batch_jobs/
batch_config.use_scratch = true;               % Use scratch space if available
batch_config.scratch_cleanup = true;           % Clean up scratch files after completion
batch_config.remote_cleanup_level = 'partial'; % 'none', 'partial', 'complete'

%% Advanced Settings
batch_config.sbatch_extra_args = '';           % Additional sbatch arguments
batch_config.matlab_extra_args = '-singleCompThread'; % MATLAB startup args
batch_config.retry_failed_jobs = true;        % Automatically retry failed jobs
batch_config.max_retries = 2;                  % Maximum retry attempts

%% Remote Access via SSH
batch_config.use_ssh = false;                  % Enable SSH for remote cluster access
batch_config.ssh_host = '';                    % SSH hostname (e.g., 'login.cluster.edu')
batch_config.ssh_user = '';                    % SSH username (empty = current user)
batch_config.ssh_key = '';                     % SSH private key path (empty = default)
batch_config.remote_project_path = '';         % Project path on remote cluster
batch_config.ssh_extra_args = '';              % Additional SSH arguments

%% Async Execution Mode
batch_config.async_mode = false;               % Non-blocking execution
batch_config.job_state_file = '';              % Auto-set job state persistence file

%% Quality of Service (adjust based on your cluster policies)
batch_config.qos = '';                         % Quality of service
batch_config.account = '';                     % Account for billing

%% Load credentials from local YAML file (if it exists)
batch_config = load_batch_credentials(batch_config);

fprintf('Batch processing configuration loaded with default settings\n');
fprintf('  Partition: %s, Memory: %s, Jobs/chunk: %d\n', ...
    batch_config.partition, batch_config.memory_per_job, batch_config.jobs_per_chunk);
fprintf('  Remote cleanup: %s\n', batch_config.remote_cleanup_level);

if batch_config.use_ssh && ~isempty(batch_config.ssh_host)
    fprintf('  SSH enabled: %s@%s\n', batch_config.ssh_user, batch_config.ssh_host);
end

end

function batch_config = load_batch_credentials(batch_config)
%LOAD_BATCH_CREDENTIALS Load sensitive credentials from local YAML file
%
% This function looks for batch_credentials.yaml in the project root and
% loads SSH and cluster configuration from it. The YAML file should be
% kept out of version control for security.

credentials_file = 'batch_credentials.yaml';

if ~exist(credentials_file, 'file')
    % Check if template exists
    template_file = 'batch_credentials.yaml.template';
    if exist(template_file, 'file')
        fprintf('ℹ️  No credentials file found. Copy %s to %s and configure.\n', ...
            template_file, credentials_file);
    else
        fprintf('ℹ️  No batch credentials file found (optional)\n');
    end
    return;
end

try
    % Read YAML file (simple parsing for basic structure)
    credentials = read_simple_yaml(credentials_file);
    
    % Load SSH configuration
    if isfield(credentials, 'ssh')
        ssh_config = credentials.ssh;
        if isfield(ssh_config, 'host') && ~isempty(ssh_config.host)
            batch_config.use_ssh = true;
            batch_config.ssh_host = ssh_config.host;
        end
        if isfield(ssh_config, 'user') && ~isempty(ssh_config.user)
            batch_config.ssh_user = ssh_config.user;
        end
        if isfield(ssh_config, 'key') && ~isempty(ssh_config.key)
            batch_config.ssh_key = ssh_config.key;
        end
        if isfield(ssh_config, 'remote_project_path') && ~isempty(ssh_config.remote_project_path)
            batch_config.remote_project_path = ssh_config.remote_project_path;
        end
    end
    
    % Load cluster configuration
    if isfield(credentials, 'cluster')
        cluster_config = credentials.cluster;
        if isfield(cluster_config, 'account') && ~isempty(cluster_config.account)
            batch_config.account = cluster_config.account;
        end
        if isfield(cluster_config, 'qos') && ~isempty(cluster_config.qos)
            batch_config.qos = cluster_config.qos;
        end
        if isfield(cluster_config, 'matlab_module') && ~isempty(cluster_config.matlab_module)
            batch_config.matlab_module = cluster_config.matlab_module;
        end
    end
    
    fprintf('✅ Loaded credentials from %s\n', credentials_file);
    
catch ME
    warning('BATCH_CONFIG:CredentialsLoadFailed', 'Failed to load batch credentials: %s', ME.message);
    fprintf('   Using default (empty) credentials\n');
end

end

function config = read_simple_yaml(filename)
%READ_SIMPLE_YAML Simple YAML parser for basic key-value structure
%
% This is a minimal YAML parser that handles the structure we need.
% For more complex YAML, consider using a proper YAML library.

config = struct();
fid = fopen(filename, 'r');
if fid == -1
    error('Could not open file: %s', filename);
end

current_section = '';
try
    while ~feof(fid)
        line = fgetl(fid);
        if ischar(line)
            orig_line = line;  % Keep original line for indentation check
            line = strtrim(line);
            
            % Skip empty lines and comments
            if isempty(line) || startsWith(line, '#')
                continue;
            end
            
            % Check for section headers (no indentation)
            if ~startsWith(orig_line, ' ') && endsWith(line, ':')
                current_section = strrep(line, ':', '');
                config.(current_section) = struct();
                continue;
            end
            
            % Parse key-value pairs (with indentation)
            if startsWith(orig_line, '  ') && contains(line, ':')
                line = strtrim(line);
                colon_idx = find(line == ':', 1);
                if ~isempty(colon_idx)
                    key = strtrim(line(1:colon_idx-1));
                    value = strtrim(line(colon_idx+1:end));
                    
                    % Remove quotes if present
                    if (startsWith(value, '"') && endsWith(value, '"')) || ...
                       (startsWith(value, "'") && endsWith(value, "'"))
                        value = value(2:end-1);
                    end
                    
                    % Store value
                    if ~isempty(current_section)
                        config.(current_section).(key) = value;
                    else
                        config.(key) = value;
                    end
                end
            end
        end
    end
finally
    fclose(fid);
end

end
