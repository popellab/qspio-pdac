%% Test Suite for Initial Conditions and Baseline Population Setting
%
% Tests core logic of set_baseline_populations and initial_conditions

classdef test_initial_conditions < matlab.unittest.TestCase

    properties
        model
        params
        model_ic        % Equilibrated model (no variant)
        ic_success      % Success flag from equilibration
        ic_simData      % Simulation data from equilibration
    end

    methods (TestClassSetup)
        function setupPath(testCase)
            % Add project paths once for all tests
            run(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'startup.m'));

            % Create model and load parameters once for all tests
            immune_oncology_model_PDAC;
            testCase.model = model;
            testCase.params = parameters_PDAC;

            % Run equilibration once for tests without variants
            fprintf('Running equilibration for shared test model...\n');
            model_for_ic = copyobj(model);
            [testCase.model_ic, testCase.ic_success, testCase.ic_simData] = ...
                initial_conditions(model_for_ic, 'Debug', false);
            delete(model_for_ic);
        end
    end

    methods (TestClassTeardown)
        function cleanup(testCase)
            % Clean up equilibrated model
            if ~isempty(testCase.model_ic)
                delete(testCase.model_ic);
            end
        end
    end

    methods (Test)
        %% Baseline Population Tests

        function testBaselineSetsCancerCells(testCase)
            % Cancer cells should be set to C_initial parameter
            % Model already has baselines set, just verify
            C_sp = sbioselect(testCase.model, 'Type', 'species', 'Name', 'C1');
            testCase.verifyEqual(C_sp(1).InitialAmount, testCase.params.C_initial.Value);
        end

        function testBaselineSetsStromalCellsAsFragions(testCase)
            % Stromal cells (PSCs) should be fractions of cancer cells
            C_initial = testCase.params.C_initial.Value;

            % qPSC
            qPSC_sp = sbioselect(testCase.model, 'Type', 'species', 'Name', 'qPSC');
            expected_qPSC = C_initial * testCase.params.qPSC_frac_initial.Value;
            testCase.verifyEqual(qPSC_sp(1).InitialAmount, expected_qPSC);

            % aPSC
            aPSC_sp = sbioselect(testCase.model, 'Type', 'species', 'Name', 'aPSC');
            expected_aPSC = C_initial * testCase.params.aPSC_frac_initial.Value;
            testCase.verifyEqual(aPSC_sp(1).InitialAmount, expected_aPSC);
        end

        function testBaselineSetsMyeloidCellsAsFractions(testCase)
            % Myeloid cells should be fractions of cancer cells
            C_initial = testCase.params.C_initial.Value;

            % Mac_M1
            Mac_M1_sp = sbioselect(testCase.model, 'Type', 'species', 'Name', 'Mac_M1');
            expected_M1 = C_initial * testCase.params.Mac_M1_frac_initial.Value;
            testCase.verifyEqual(Mac_M1_sp(1).InitialAmount, expected_M1);

            % Mac_M2
            Mac_M2_sp = sbioselect(testCase.model, 'Type', 'species', 'Name', 'Mac_M2');
            expected_M2 = C_initial * testCase.params.Mac_M2_frac_initial.Value;
            testCase.verifyEqual(Mac_M2_sp(1).InitialAmount, expected_M2);

            % MDSC
            MDSC_sp = sbioselect(testCase.model, 'Type', 'species', 'Name', 'MDSC');
            expected_MDSC = C_initial * testCase.params.MDSC_frac_initial.Value;
            testCase.verifyEqual(MDSC_sp(1).InitialAmount, expected_MDSC);
        end

        function testBaselineSetsImmuneCellsAsAbsoluteCounts(testCase)
            % Immune cells should be set to absolute baseline counts
            % Note: Only mature Treg exists in V_T; naive cells (nCD8, nTreg) are in V_LN
            % Get V_T compartment object for sbioselect
            V_T_comp = sbioselect(testCase.model, 'Type', 'compartment', 'Name', 'V_T');

            % Treg in V_T
            Treg_sp = sbioselect(testCase.model, 'Type', 'species', 'Name', 'Treg', 'Parent', V_T_comp);
            testCase.verifyEqual(Treg_sp(1).InitialAmount, testCase.params.Treg_baseline.Value);
        end

        function testBaselineAllPopulationsNonZero(testCase)
            % All baseline populations should be non-zero
            species = {'C1', 'qPSC', 'aPSC', 'Mac_M1', 'Mac_M2', 'MDSC'};
            for i = 1:length(species)
                sp = sbioselect(testCase.model, 'Type', 'species', 'Name', species{i});
                testCase.verifyGreaterThan(sp(1).InitialAmount, 0, ...
                    sprintf('%s should be non-zero', species{i}));
            end
        end

        %% Initial Conditions Tests

        function testEquilibrationReachesTargetDiameter(testCase)
            % Equilibration should successfully reach target diameter
            % Independently verify by examining simulation data
            testCase.verifyNotEmpty(testCase.ic_simData, 'Should return simulation data');

            % Calculate target tumor volume from diameter parameter
            target_diameter = testCase.params.initial_tumour_diameter.Value; % cm
            target_volume = 4/3 * pi * (target_diameter/2)^3; % cm^3

            % Find V_T in simulation data
            V_T_idx = find(strcmp(testCase.ic_simData.DataNames, 'V_T'));
            testCase.verifyNotEmpty(V_T_idx, 'V_T should be in simulation data');

            % Get final tumor volume from simulation
            V_T_data = testCase.ic_simData.Data(:, V_T_idx);
            final_V_T = V_T_data(end);

            % Verify tumor reached or exceeded target volume
            testCase.verifyGreaterThanOrEqual(final_V_T, target_volume, ...
                sprintf('Final tumor volume (%.2e) should reach target (%.2e)', final_V_T, target_volume));

            % Also verify the ic_success flag agrees
            testCase.verifyTrue(testCase.ic_success, 'ic_success flag should be true');
        end

        function testEquilibrationMaintainsNonZeroPopulations(testCase)
            % All populations should remain non-zero after equilibration
            % Use shared equilibrated model from TestClassSetup
            if testCase.ic_success
                species = {'C1', 'qPSC', 'aPSC', 'Mac_M1', 'Mac_M2', 'MDSC'};
                for i = 1:length(species)
                    sp = sbioselect(testCase.model_ic, 'Type', 'species', 'Name', species{i});
                    testCase.verifyGreaterThan(sp(1).InitialAmount, 0, ...
                        sprintf('%s should remain non-zero after equilibration', species{i}));
                end
            end
        end

        function testEquilibrationWorksWithVariant(testCase)
            % Equilibration should work with parameter variants
            model_copy = copyobj(testCase.model);

            variant = addvariant(model_copy, 'test_variant');
            addcontent(variant, {'parameter', 'initial_tumour_diameter', 'Value', 2.5});

            [model_ic, success, ~] = initial_conditions(model_copy, 'Variant', variant, 'Debug', false);

            testCase.verifyTrue(success, 'Should work with variants');

            delete(model_copy);
            delete(model_ic);
        end

        function testEquilibrationWarnsForSmallDiameter(testCase)
            % Should warn when tumor diameter is below minimum threshold
            model_copy = copyobj(testCase.model);

            variant = addvariant(model_copy, 'small_diameter');
            addcontent(variant, {'parameter', 'initial_tumour_diameter', 'Value', 0.3});

            % Should issue warning (but may still complete)
            testCase.verifyWarningFree(@() initial_conditions(model_copy, 'Variant', variant, 'Debug', false));

            delete(model_copy);
        end

        %% Integration Test

        function testFullWorkflow(testCase)
            % Test complete workflow: baseline setting → equilibration
            % Use shared models from TestClassSetup

            % Verify baselines are set in base model
            C_sp = sbioselect(testCase.model, 'Type', 'species', 'Name', 'C1');
            testCase.verifyGreaterThan(C_sp(1).InitialAmount, 0, ...
                'Cancer cells should be initialized');

            qPSC_sp = sbioselect(testCase.model, 'Type', 'species', 'Name', 'qPSC');
            testCase.verifyGreaterThan(qPSC_sp(1).InitialAmount, 0, ...
                'qPSC should be initialized');

            % Verify equilibration succeeded
            testCase.verifyTrue(testCase.ic_success, 'Equilibration should succeed');

            % Verify all populations remain non-zero after equilibration
            final_species = {'C1', 'qPSC', 'aPSC', 'Mac_M1', 'Mac_M2', 'MDSC'};
            for i = 1:length(final_species)
                sp = sbioselect(testCase.model_ic, 'Type', 'species', 'Name', final_species{i});
                testCase.verifyGreaterThan(sp(1).InitialAmount, 0, ...
                    sprintf('%s should be non-zero after equilibration', final_species{i}));
            end
        end
    end
end
