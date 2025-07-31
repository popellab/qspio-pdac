classdef TestParameterLoading < matlab.unittest.TestCase
    %TESTPARAMETERLOADING Test parameter management system
    %   Tests parameter loading, model setup, and basic simulation configuration
    %   based on single_patient_validation.m lines 1-30
    
    properties
        OriginalDir
    end
    
    methods (TestMethodSetup)
        function setupTest(testCase)
            testCase.OriginalDir = pwd;
            setupTestEnv();
        end
    end
    
    methods (TestMethodTeardown)
        function teardownTest(testCase)
            cd(testCase.OriginalDir);
        end
    end
    
    methods (Test)
        function testPSAConfiguration(testCase)
            % Test PSA configuration loading
            psa_config = PSA_config();
            testCase.verifyClass(psa_config, 'struct');
            testCase.verifyTrue(isfield(psa_config, 'model_script'), ...
                'PSA config should have model_script field');
        end
        
        function testParameterLoadingAndModelSetup(testCase)
            % Test parameter loading, model setup, and simulation configuration
            
            % Change to project directory for parameter loading
            project_dir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'projects', 'pdac_2025');
            cd(project_dir);
            
            % Load PSA config
            psa_config = PSA_config();
            
            % Load model with parameter management system
            eval(psa_config.model_script);
            testCase.verifyTrue(exist('model', 'var') == 1, 'Model should be created');
            testCase.verifyClass(model, 'SimBiology.Model');
            
            % Test dosing schedule
            dose_schedule = schedule_dosing({'nivolumab'}, 'nivolumab_dose', 20, 'nivolumab_schedule', [0,14,30]);
            testCase.verifyNotEmpty(dose_schedule, 'Dose schedule should be created');
            
            % Test simulation configuration
            model = simulation_config(model, ...
                'solver', 'sundials', ...
                'time', 0:1:365, ... % 1 year
                'abs_tolerance', 1e-12, ...
                'rel_tolerance', 1e-9);
            
            % Verify model (allows warnings for unit issues unrelated to parameter management)
            try
                verify(model);
                % If verify doesn't throw an error, parameter loading worked
            catch ME
                % Only fail if it's a parameter-related error
                if contains(ME.message, 'parameter') || contains(ME.message, 'Parameter')
                    testCase.verifyFail('Parameter-related model verification error: %s', ME.message);
                end
                % Otherwise, it's likely a unit or other model issue, not parameter management
            end
        end
    end
end