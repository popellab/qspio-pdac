% Set up environment
addpath('tests');
setupTestEnv; % Adds all subfolders of QSPIO-PDAC

% Run all tests
results = runtests('tests/TestCheckpointBindingKinetics.m');
disp(table(results))
