% Set up environment
addpath('tests');
setupTestEnv; % Adds all subfolders of QSPIO-PDAC

% Run all tests
fprintf('Running QSPIO-PDAC Test Suite...\n');
fprintf('================================\n');

test_files = {
    'tests/TestCancerModule.m',
    'tests/TestParameterLoading.m',
    'tests/test_initial_conditions.m'
};

all_results = [];
for i = 1:length(test_files)
    fprintf('\nRunning %s...\n', test_files{i});
    try
        results = runtests(test_files{i});
        all_results = [all_results; results];
    catch ME
        fprintf('Test failed to run: %s\n', ME.message);
    end
end

fprintf('\n=== Test Results Summary ===\n');
if ~isempty(all_results)
    disp(table(all_results))
else
    fprintf('No test results to display.\n');
end
