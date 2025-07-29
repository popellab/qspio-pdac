function slurm_config = PSA_slurm_config()
%PSA_SLURM_CONFIG Configure SLURM settings for cluster execution
%
% Returns:
%   slurm_config - Structure containing SLURM configuration parameters
%
% Example:
%   slurm_config = PSA_slurm_config();
%   slurm_config.partition = 'gpu';  % Customize for your cluster
%
% Configuration can be customized based on your cluster setup:
%   - Adjust partition, time limits, and memory based on available resources
%   - Set patients_per_job based on simulation complexity and time constraints
%   - Configure paths for your cluster's filesystem layout

%% Basic SLURM Settings
slurm_config.partition = 'normal';              % SLURM partition name
slurm_config.time_limit = '02:00:00';           % Job time limit (HH:MM:SS)
slurm_config.memory_per_job = '4G';             % Memory per job
slurm_config.patients_per_job = 50;             % Patients processed per SLURM job

%% Environment Settings
slurm_config.matlab_module = 'matlab/R2023b';  % MATLAB module to load
slurm_config.job_name_prefix = 'psa';          % Prefix for job names

%% Resource Management
slurm_config.max_concurrent_jobs = 20;         % Maximum simultaneous jobs
slurm_config.job_dependency = true;            % Use job dependencies for cleanup
slurm_config.email_notification = false;       % Email on job completion

%% File System Settings
% These will be auto-configured based on project directory
slurm_config.base_output_dir = '';             % Auto-set to projects/{name}/slurm_jobs/
slurm_config.use_scratch = true;               % Use scratch space if available
slurm_config.scratch_cleanup = true;           % Clean up scratch files after completion
slurm_config.remote_cleanup_level = 'partial'; % 'none', 'partial', 'complete'

%% Advanced Settings
slurm_config.sbatch_extra_args = '';           % Additional sbatch arguments
slurm_config.matlab_extra_args = '-singleCompThread'; % MATLAB startup args
slurm_config.retry_failed_jobs = true;        % Automatically retry failed jobs
slurm_config.max_retries = 2;                  % Maximum retry attempts

%% Remote Access via SSH
slurm_config.use_ssh = false;                  % Enable SSH for remote cluster access
slurm_config.ssh_host = '';                    % SSH hostname (e.g., 'login.cluster.edu')
slurm_config.ssh_user = '';                    % SSH username (empty = current user)
slurm_config.ssh_key = '';                     % SSH private key path (empty = default)
slurm_config.remote_project_path = '';         % Project path on remote cluster
slurm_config.ssh_extra_args = '';              % Additional SSH arguments

%% Async Execution Mode
slurm_config.async_mode = false;               % Non-blocking execution
slurm_config.job_state_file = '';              % Auto-set job state persistence file

%% Quality of Service (adjust based on your cluster policies)
slurm_config.qos = '';                         % Quality of service
slurm_config.account = '';                     % Account for billing

%% Load credentials from local YAML file (if it exists)
slurm_config = load_slurm_credentials(slurm_config);

fprintf('SLURM configuration loaded with default settings\n');
fprintf('  Partition: %s, Memory: %s, Patients/job: %d\n', ...
    slurm_config.partition, slurm_config.memory_per_job, slurm_config.patients_per_job);
fprintf('  Remote cleanup: %s\n', slurm_config.remote_cleanup_level);

if slurm_config.use_ssh && ~isempty(slurm_config.ssh_host)
    fprintf('  SSH enabled: %s@%s\n', slurm_config.ssh_user, slurm_config.ssh_host);
end

end

function slurm_config = load_slurm_credentials(slurm_config)
%LOAD_SLURM_CREDENTIALS Load sensitive credentials from local YAML file
%
% This function looks for slurm_credentials.yaml in the project root and
% loads SSH and cluster configuration from it. The YAML file should be
% kept out of version control for security.

credentials_file = 'slurm_credentials.yaml';

if ~exist(credentials_file, 'file')
    % Check if template exists
    template_file = 'slurm_credentials.yaml.template';
    if exist(template_file, 'file')
        fprintf('ℹ️  No credentials file found. Copy %s to %s and configure.\n', ...
            template_file, credentials_file);
    else
        fprintf('ℹ️  No SLURM credentials file found (optional)\n');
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
            slurm_config.use_ssh = true;
            slurm_config.ssh_host = ssh_config.host;
        end
        if isfield(ssh_config, 'user') && ~isempty(ssh_config.user)
            slurm_config.ssh_user = ssh_config.user;
        end
        if isfield(ssh_config, 'key') && ~isempty(ssh_config.key)
            slurm_config.ssh_key = ssh_config.key;
        end
        if isfield(ssh_config, 'remote_project_path') && ~isempty(ssh_config.remote_project_path)
            slurm_config.remote_project_path = ssh_config.remote_project_path;
        end
    end
    
    % Load cluster configuration
    if isfield(credentials, 'cluster')
        cluster_config = credentials.cluster;
        if isfield(cluster_config, 'account') && ~isempty(cluster_config.account)
            slurm_config.account = cluster_config.account;
        end
        if isfield(cluster_config, 'qos') && ~isempty(cluster_config.qos)
            slurm_config.qos = cluster_config.qos;
        end
        if isfield(cluster_config, 'matlab_module') && ~isempty(cluster_config.matlab_module)
            slurm_config.matlab_module = cluster_config.matlab_module;
        end
    end
    
    fprintf('✅ Loaded credentials from %s\n', credentials_file);
    
catch ME
    warning('Failed to load SLURM credentials: %s', ME.message);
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
            line = strtrim(line);
            
            % Skip empty lines and comments
            if isempty(line) || startsWith(line, '#')
                continue;
            end
            
            % Check for section headers (no indentation)
            if ~startsWith(line, ' ') && endsWith(line, ':')
                current_section = strrep(line, ':', '');
                config.(current_section) = struct();
                continue;
            end
            
            % Parse key-value pairs (with indentation)
            if startsWith(line, '  ') && contains(line, ':')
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