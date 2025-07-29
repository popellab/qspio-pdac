function varargout = batch_ssh_utils(command, batch_config, varargin)
%BATCH_SSH_UTILS Utility functions for SSH-based remote batch operations
%
% This function provides a unified interface for executing commands on
% remote SLURM clusters via SSH, with proper error handling and authentication.
%
% Usage:
%   [status, output] = batch_ssh_utils('exec', batch_config, remote_command)
%   success = batch_ssh_utils('test_connection', batch_config)
%   batch_ssh_utils('upload_files', batch_config, local_files, remote_dir)
%   batch_ssh_utils('download_files', batch_config, remote_files, local_dir)
%
% Commands:
%   'exec'            - Execute command on remote cluster
%   'test_connection' - Test SSH connection to cluster
%   'upload_files'    - Upload files to remote cluster
%   'download_files'  - Download files from remote cluster
%   'sync_project'    - Sync entire project directory

switch command
    case 'exec'
        [varargout{1}, varargout{2}] = ssh_exec_command(batch_config, varargin{:});
        
    case 'test_connection'
        varargout{1} = test_ssh_connection(batch_config);
        
    case 'upload_files'
        varargout{1} = upload_files_ssh(batch_config, varargin{:});
        
    case 'download_files'
        varargout{1} = download_files_ssh(batch_config, varargin{:});
        
    case 'sync_project'
        varargout{1} = sync_project_ssh(batch_config, varargin{:});
        
    otherwise
        error('Unknown command: %s', command);
end

end

function [status, output] = ssh_exec_command(batch_config, remote_command)
%SSH_EXEC_COMMAND Execute command on remote cluster via SSH

if ~batch_config.use_ssh
    error('SSH is not enabled in SLURM configuration');
end

% Build SSH command
ssh_cmd = build_ssh_command(batch_config);

% Add remote command with proper escaping
full_command = sprintf('%s "%s"', ssh_cmd, escape_shell_command(remote_command));

% Execute command
[status, output] = system(full_command);

% Handle SSH-specific errors
if status ~= 0 && contains(output, 'Permission denied')
    error('SSH authentication failed. Check your SSH key and configuration.');
elseif status ~= 0 && contains(output, 'Host key verification failed')
    error('SSH host key verification failed. Add the host to your known_hosts file.');
end

end

function success = test_ssh_connection(batch_config)
%TEST_SSH_CONNECTION Test SSH connection to remote cluster

if ~batch_config.use_ssh
    success = true; % Local execution, no SSH needed
    return;
end

fprintf('🔐 Testing SSH connection to %s...\n', batch_config.ssh_host);

try
    [status, output] = ssh_exec_command(batch_config, 'echo "SSH connection successful"');
    
    if status == 0 && contains(output, 'SSH connection successful')
        fprintf('✅ SSH connection successful\n');
        success = true;
    else
        fprintf('❌ SSH connection failed: %s\n', output);
        success = false;
    end
    
catch ME
    fprintf('❌ SSH connection error: %s\n', ME.message);
    success = false;
end

end

function success = upload_files_ssh(batch_config, local_files, remote_dir)
%UPLOAD_FILES_SSH Upload files to remote cluster using scp

if ~batch_config.use_ssh
    success = true; % Local execution, no upload needed
    return;
end

if ischar(local_files)
    local_files = {local_files};
end

success = true;

for i = 1:length(local_files)
    local_file = local_files{i};
    
    if ~exist(local_file, 'file')
        warning('Local file not found: %s', local_file);
        success = false;
        continue;
    end
    
    % Build scp command
    scp_cmd = build_scp_command(batch_config, 'upload');
    remote_path = sprintf('%s@%s:%s/', batch_config.ssh_user, batch_config.ssh_host, remote_dir);
    
    full_command = sprintf('%s "%s" "%s"', scp_cmd, local_file, remote_path);
    
    [status, output] = system(full_command);
    
    if status ~= 0
        fprintf('❌ Failed to upload %s: %s\n', local_file, output);
        success = false;
    else
        fprintf('✅ Uploaded: %s\n', local_file);
    end
end

end

function success = download_files_ssh(batch_config, remote_files, local_dir)
%DOWNLOAD_FILES_SSH Download files from remote cluster using scp

if ~batch_config.use_ssh
    success = true; % Local execution, no download needed
    return;
end

if ischar(remote_files)
    remote_files = {remote_files};
end

success = true;

% Ensure local directory exists
if ~exist(local_dir, 'dir')
    mkdir(local_dir);
end

for i = 1:length(remote_files)
    remote_file = remote_files{i};
    
    % Build scp command
    scp_cmd = build_scp_command(batch_config, 'download');
    remote_path = sprintf('%s@%s:%s', batch_config.ssh_user, batch_config.ssh_host, remote_file);
    
    full_command = sprintf('%s "%s" "%s/"', scp_cmd, remote_path, local_dir);
    
    [status, output] = system(full_command);
    
    if status ~= 0
        fprintf('❌ Failed to download %s: %s\n', remote_file, output);
        success = false;
    else
        [~, filename, ext] = fileparts(remote_file);
        fprintf('✅ Downloaded: %s%s\n', filename, ext);
    end
end

end

function success = sync_project_ssh(batch_config, local_project_dir)
%SYNC_PROJECT_SSH Sync entire project directory to remote cluster

if ~batch_config.use_ssh
    success = true; % Local execution, no sync needed
    return;
end

fprintf('🔄 Syncing project directory to remote cluster...\n');

% Use rsync for efficient directory synchronization
rsync_cmd = build_rsync_command(batch_config);
remote_path = sprintf('%s@%s:%s', batch_config.ssh_user, batch_config.ssh_host, batch_config.remote_project_path);

% Include only essential files: .m files and parameters/ directory
% Using include patterns with --prune-empty-dirs to sync only what we need
include_patterns = {
    '--include="*/"', ...           % Include all directories (needed for traversal)
    '--include="*.m"', ...          % Include all MATLAB files
    '--include="parameters/"', ...  % Include parameters directory
    '--include="parameters/**"', ... % Include everything in parameters/
    '--exclude="*"'                 % Exclude everything else
};
include_str = strjoin(include_patterns, ' ');

% Add --prune-empty-dirs to avoid creating empty directory structures
full_command = sprintf('%s --prune-empty-dirs %s "%s/" "%s/"', rsync_cmd, include_str, local_project_dir, remote_path);

[status, output] = system(full_command);

if status == 0
    fprintf('✅ Project sync complete\n');
    success = true;
else
    fprintf('❌ Project sync failed: %s\n', output);
    success = false;
end

end

function ssh_cmd = build_ssh_command(batch_config)
%BUILD_SSH_COMMAND Build SSH command with proper authentication

ssh_cmd = 'ssh';

% Add SSH key if specified
if ~isempty(batch_config.ssh_key)
    ssh_cmd = sprintf('%s -i "%s"', ssh_cmd, batch_config.ssh_key);
end

% Add extra SSH arguments
if ~isempty(batch_config.ssh_extra_args)
    ssh_cmd = sprintf('%s %s', ssh_cmd, batch_config.ssh_extra_args);
end

% Add user and host
if ~isempty(batch_config.ssh_user)
    ssh_cmd = sprintf('%s %s@%s', ssh_cmd, batch_config.ssh_user, batch_config.ssh_host);
else
    ssh_cmd = sprintf('%s %s', ssh_cmd, batch_config.ssh_host);
end

end

function scp_cmd = build_scp_command(batch_config, direction)
%BUILD_SCP_COMMAND Build scp command with proper authentication

scp_cmd = 'scp';

% Add SSH key if specified
if ~isempty(batch_config.ssh_key)
    scp_cmd = sprintf('%s -i "%s"', scp_cmd, batch_config.ssh_key);
end

% Add extra SSH arguments (convert for scp)
if ~isempty(batch_config.ssh_extra_args)
    ssh_opts = sprintf('-o "%s"', strrep(batch_config.ssh_extra_args, ' ', '" -o "'));
    scp_cmd = sprintf('%s %s', scp_cmd, ssh_opts);
end

% Add recursive flag for directories
scp_cmd = sprintf('%s -r', scp_cmd);

end

function rsync_cmd = build_rsync_command(batch_config)
%BUILD_RSYNC_COMMAND Build rsync command with SSH configuration

rsync_cmd = 'rsync -avz --delete';

% Build SSH command for rsync
ssh_cmd = 'ssh';
if ~isempty(batch_config.ssh_key)
    ssh_cmd = sprintf('%s -i "%s"', ssh_cmd, batch_config.ssh_key);
end
if ~isempty(batch_config.ssh_extra_args)
    ssh_cmd = sprintf('%s %s', ssh_cmd, batch_config.ssh_extra_args);
end

rsync_cmd = sprintf('%s -e "%s"', rsync_cmd, ssh_cmd);

end

function escaped_cmd = escape_shell_command(command)
%ESCAPE_SHELL_COMMAND Properly escape shell command for SSH execution

% Escape double quotes and backslashes
escaped_cmd = strrep(command, '\', '\\');
escaped_cmd = strrep(escaped_cmd, '"', '\"');

end