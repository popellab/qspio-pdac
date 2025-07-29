%% Parameter Sensitivity Analysis Script - Batch Processing Example
%
% This script demonstrates batch processing (SLURM) execution with SSH remote access
% and async monitoring for maximum flexibility when running on compute clusters.

clear; close all; sbioreset; startup;

seed = 2025;

%% Configuration
fprintf('=== PSA Configuration ===\n');
psa_config = PSA_config();
psa_config.n_patients = 30;  % Cohort size for batch demonstration

%% Batch Processing Configuration
fprintf('\n=== Batch Processing Configuration ===\n');
batch_config = batch_config();

% Basic SLURM settings
batch_config.partition = 'shared';
batch_config.time_limit = '20:00';
batch_config.memory_per_job = '2G';
batch_config.jobs_per_chunk = 10;
batch_config.max_concurrent_jobs = 10;

% SSH and cluster configuration loaded from batch_credentials.yaml
% (SSH settings, account, matlab_module are loaded automatically)

% Async mode - jobs run in background
batch_config.async_mode = true;

fprintf('Configuration:\n');
fprintf('  Remote host: %s\n', batch_config.ssh_host);
fprintf('  Project path: %s\n', batch_config.remote_project_path);
fprintf('  Jobs: %d (%d patients each)\n', ceil(psa_config.n_patients / batch_config.jobs_per_chunk), batch_config.jobs_per_chunk);
fprintf('  Async mode: %s\n', mat2str(batch_config.async_mode));

%% Model Setup
fprintf('\n=== Model Setup ===\n');
eval(psa_config.model_script);  % Run immune_oncology_model_PDAC
dose_schedule = schedule_dosing({'nivolumab'}, 'nivolumab_dose', 3, 'nivolumab_schedule', [0,14,30]);

%% Simulation Configuration
fprintf('\n=== Simulation Configuration ===\n');
model = simulation_config(model, ...
    'solver', 'sundials', ...
    'time', 0:1:30, ...
    'abs_tolerance', 1e-12, ...
    'rel_tolerance', 1e-9);

%% Parameter Setup
fprintf('\n=== Parameter Setup ===\n');
params_in = PSA_param_in_PDAC_GVAX();
params_in = PSA_generate_parameters(model, params_in, psa_config.n_patients,'seed',seed);

%% Submit Jobs to Remote Cluster (Async)
fprintf('\n=== Submitting Jobs to Remote Cluster (Async Mode) ===\n');

% Submit jobs - this returns immediately in async mode
[~, sim_metadata] = PSA_simulate(model, params_in, dose_schedule, psa_config, ...
    'execution_mode', 'slurm', ...
    'batch_config', batch_config, ...
    'project_name', 'pdac_2025', ...
    'seed', seed);

fprintf('\n✅ Jobs submitted successfully!\n');
fprintf('Execution mode: %s\n', sim_metadata.execution_mode);
fprintf('State file: %s\n', sim_metadata.async_state_file);
fprintf('Submitted job IDs: %s\n', strjoin(cellfun(@num2str, num2cell(sim_metadata.submitted_job_ids), 'UniformOutput', false), ', '));

%% Demo: Check Initial Status (if run async)
fprintf('=== Demo: Initial Status Check ===\n');
state_file = sim_metadata.async_state_file;
initial_status = batch_check_async_jobs(state_file);

if initial_status.n_completed == 0
    fprintf('\nJobs are queued/starting. Check back in a few minutes!\n');
else
    fprintf('\nSome jobs may have already started or completed.\n');
end

%% Async Monitoring Examples
fprintf('\n=== Async Monitoring Examples ===\n');
fprintf('Your MATLAB session is now free! You can:\n\n');

fprintf('1. Check job status anytime:\n');
fprintf('   status = batch_check_async_jobs(''%s'');\n\n', state_file);

fprintf('2. Monitor job progress periodically:\n');
fprintf('   while true\n');
fprintf('       status = batch_check_async_jobs(''%s'', ''verbose'', false);\n', state_file);
fprintf('       if status.is_complete, break; end\n');
fprintf('       pause(300);  %% Check every 5 minutes\n');
fprintf('   end\n\n');

fprintf('3. Collect results when ready:\n');
fprintf('   [results, metadata] = batch_collect_async_results(''%s'');\n\n', state_file);

fprintf('4. Continue with your PSA workflow:\n');
fprintf('   postprocessed_data = PSA_postprocess(results, metadata);\n');
fprintf('   [filtered_results, filter_metadata] = PSA_filter_patients(results, metadata, psa_config, postprocessed_data);\n');
fprintf('   %% ... rest of analysis\n\n');

%% Demo: Wait for completion and continue with analysis
fprintf('=== Demo: Automated Monitoring and Analysis ===\n');
user_choice = input('Wait for jobs to complete and run full analysis? (y/n): ', 's');

if strcmpi(user_choice, 'y')
    fprintf('\n🔄 Waiting for jobs to complete...\n');
    
    % Wait for completion
    while true
        status = batch_check_async_jobs(state_file, 'verbose', false);
        
        fprintf('[%s] Status: %d/%d completed', ...
            datestr(now, 'HH:MM:SS'), status.n_completed, status.n_total);
        if status.n_failed > 0
            fprintf(' (%d failed)', status.n_failed);
        end
        fprintf('\n');
        
        if status.is_complete
            fprintf('🎉 All jobs completed!\n');
            break;
        end
        
        pause(60);  % Check every minute
    end
    
    % Collect results
    fprintf('\n📥 Collecting results...\n');
    [results, metadata] = batch_collect_async_results(state_file);
    
    % Continue with standard PSA workflow
    fprintf('\n=== PSA Analysis Pipeline ===\n');
    
    %% Postprocess Data
    fprintf('\n=== Postprocessing ===\n');
    postprocessed_data = PSA_postprocess(results, metadata);
    
    %% Filter Patients
    fprintf('\n=== Filtering Patients ===\n');
    [filtered_results, filter_metadata] = PSA_filter_patients(results, metadata, psa_config, postprocessed_data);
    
    %% Extract Outputs
    fprintf('\n=== Extracting Outputs ===\n');
    [output_data, output_names] = PSA_extract_outputs(results, filtered_results, psa_config, postprocessed_data);
    
    %% Sensitivity Analysis
    fprintf('\n=== Sensitivity Analysis ===\n');
    plausible_indices = filtered_results.plausible_successful;
    
    if ~isempty(plausible_indices) && length(plausible_indices) >= 10
        % Run PRCC analysis using existing function
        PSA_PRCC(params_in, output_data, output_names, filtered_results, psa_config);
        
        % Extract parameter and output matrices for visualization
        param_matrix = zeros(length(plausible_indices), length(params_in.names));
        for i = 1:length(params_in.names)
            param_name = params_in.names{i};
            if isfield(params_in, param_name) && isfield(params_in.(param_name), 'LHS')
                param_matrix(:, i) = params_in.(param_name).LHS(plausible_indices);
            end
        end
        output_matrix = output_data(plausible_indices, :);
        
        % Calculate PRCC for visualizations
        prcc_results = calculate_prcc(param_matrix, output_matrix, psa_config.significance_level);
        
        %% Create Visualizations
        fprintf('\n=== Creating Visualizations ===\n');
        
        % 1. PRCC Heatmap
        fig1 = PSA_plot_sensitivity_heatmap(prcc_results.prcc_values, prcc_results.p_values, ...
            params_in.names, output_names);
        
        % 2. Parameter ranking plots (first 2 outputs)
        n_ranking_plots = min(2, length(output_names));
        fig2 = gobjects(1, n_ranking_plots);
        for i = 1:n_ranking_plots
            fig2(i) = PSA_plot_parameter_ranking(prcc_results.prcc_values, prcc_results.p_values, ...
                params_in.names, output_names{i}, i);
        end
        
        % 3. Tornado plot (first output)  
        fig3 = PSA_plot_tornado(param_matrix, output_matrix(:, 1), params_in.names, output_names{1});
        
        fig_handles = [fig1, fig2, fig3];
        
    else
        fprintf('Insufficient plausible patients (%d) for sensitivity analysis\n', length(plausible_indices));
        prcc_results = [];
        fig_handles = [];
    end
    
    %% Clinical Endpoints
    fprintf('\n=== Clinical Endpoints ===\n');
    [endpoints, endpoint_metadata] = PSA_calculate_endpoints(results, filtered_results);
    
    %% Save Results
    fprintf('\n=== Saving Results ===\n');
    save('PSA_results_batch.mat', 'results', 'metadata', 'filtered_results', ...
         'output_data', 'output_names', 'params_in', 'psa_config', 'batch_config', ...
         'endpoints', 'endpoint_metadata', 'prcc_results', 'fig_handles');
    
    fprintf('\n🎉 Batch PSA Complete! Results saved to PSA_results_batch.mat\n');
    fprintf('Plausible patients: %d/%d\n', filter_metadata.n_plausible, psa_config.n_patients);
    
    if ~isempty(prcc_results)
        fprintf('PRCC analysis completed with %d significant correlations\n', ...
            sum(prcc_results.p_values(:) < psa_config.significance_level));
    end
    
else
    fprintf('\nJobs are running on the cluster. Check status manually with:\n');
    fprintf('   batch_check_async_jobs(''%s'')\n\n', state_file);
    
    fprintf('Useful commands while jobs run:\n');
    fprintf('   %% Work on other tasks\n');
    fprintf('   %% Check status periodically\n');
    fprintf('   %% Collect results when ready\n\n');
end

fprintf('\n🚀 Batch Processing PSA Demo Complete!\n');
fprintf('Your cluster jobs are running independently of this MATLAB session.\n');