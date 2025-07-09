function config = PSA_simulation_config()
%PSA_SIMULATION_CONFIG Configure simulation parameters for PSA
%
% This function defines all simulation-related parameters for Parameter
% Sensitivity Analysis including solver settings, time parameters, and
% computational limits.
%
% Returns:
%   config - Structure containing simulation configuration
%
% Example:
%   sim_config = PSA_simulation_config();
%   sim_config.n_patients = 1000;  % Change number of patients
%   sim_config.end_time = 60;      % Change simulation duration

%% Core Simulation Parameters
config.n_patients = 500;           % Number of virtual patients to simulate
config.end_time = 31;              % Simulation duration (days)
config.time_step = 0.1;            % Time step for output (days)
config.start_time = 0;             % Simulation start time (days)

%% Solver Configuration
config.solver = 'sundials';        % ODE solver ('sundials', 'ode15s', 'ode23s')
config.abs_tolerance = 1e-9;       % Absolute tolerance
config.rel_tolerance = 1e-6;       % Relative tolerance
config.max_wall_clock = 120;       % Maximum simulation time per patient (seconds)
config.max_step = [];              % Maximum step size (empty = auto)

%% Computational Settings
config.use_acceleration = true;    % Use SimBiology acceleration
config.parallel_processing = false; % Use parallel processing (if available)
config.memory_limit = 8;           % Memory limit in GB (for large simulations)

%% Error Handling
config.retry_failed_simulations = true;  % Retry failed simulations once
config.save_failed_simulations = false;  % Save data from failed simulations
config.verbose_errors = true;           % Print detailed error messages

%% Initial Conditions
config.ic_solver = 'fsolve';       % Solver for initial conditions
config.ic_tolerance = 1e-6;        % Tolerance for initial condition convergence
config.ic_max_iterations = 1000;   % Maximum iterations for IC solver
config.ic_timeout = 30;            % Timeout for IC calculation (seconds)

%% Validation
config = validate_simulation_config(config);

fprintf('Simulation configuration loaded: %d patients, %.1f days, %s solver\n', ...
    config.n_patients, config.end_time, config.solver);

end

function config = validate_simulation_config(config)
%VALIDATE_SIMULATION_CONFIG Validate simulation configuration parameters
%
% Ensures all simulation parameters are reasonable and consistent

% Basic validation
assert(config.n_patients > 0, 'Number of patients must be positive');
assert(config.end_time > config.start_time, 'End time must be after start time');
assert(config.time_step > 0, 'Time step must be positive');
assert(config.abs_tolerance > 0, 'Absolute tolerance must be positive');
assert(config.rel_tolerance > 0, 'Relative tolerance must be positive');
assert(config.max_wall_clock > 0, 'Maximum wall clock time must be positive');

% Solver validation
valid_solvers = {'sundials', 'ode15s', 'ode23s', 'ode45', 'ode23'};
assert(ismember(config.solver, valid_solvers), ...
    'Solver must be one of: %s', strjoin(valid_solvers, ', '));

% Time step validation
if config.time_step > (config.end_time - config.start_time) / 10
    warning('Time step (%.3f) is large relative to simulation duration (%.1f)', ...
        config.time_step, config.end_time - config.start_time);
end

% Tolerance validation
if config.abs_tolerance >= config.rel_tolerance
    warning('Absolute tolerance (%.2e) should typically be smaller than relative tolerance (%.2e)', ...
        config.abs_tolerance, config.rel_tolerance);
end

% Memory validation
if config.memory_limit < 1
    warning('Memory limit (%.1f GB) may be too small for large simulations', config.memory_limit);
end

fprintf('Simulation configuration validated successfully\n');

end