classdef TestCancerModule < matlab.unittest.TestCase

	properties
			Model
			Params
	end

	methods (TestMethodSetup)
			function setupModel(testCase)
					params_in = parameters_PDAC;
					params_out = load_parameters(params_in);
					testCase.Params = params_out;

					% Initialize model using the same function as the real model
					model_name = 'TestCancerModel';
					start_time = 0.0;
					time_step = 0.1;
					end_time = 30; % Shorter for tests
					absolute_tolerance = 1e-9;
					relative_tolerance = 1e-6;
					solver = 'sundials';
					
					time = start_time:time_step:end_time;
					testCase.Model = simbio_init(model_name, time, solver, absolute_tolerance, relative_tolerance, testCase.Params);
					
					% Configure for testing
					config = getconfigset(testCase.Model);
					set(config, 'MaximumWallClock', 60);
					set(config.SolverOptions, 'AbsoluteToleranceScaling', false);
			end
	end

	methods (Test)
			function testSpeciesAndParamsCreated(testCase)
					lastwarn(''); % Clear warnings
					
					model = cancer_module(testCase.Model, 'TumorClone', testCase.Params, 'initial_amount', 1e6, 'compartment', 'V_T');

					s = sbioselect(model, 'Type', 'species', 'Name', 'TumorClone');
					testCase.verifyEqual(s.InitialAmount, 1e6);

					p = sbioselect(model, 'Type', 'parameter', 'Name', 'k_TumorClone_growth');
					testCase.verifyEqual(p.Value, testCase.Params.k_C_growth.Value);
					
					% Check for warnings
					[warnMsg, warnId] = lastwarn;
					if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
							error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
					end
			end

			function testGrowthAndDeathReactionsExist(testCase)
					lastwarn(''); % Clear warnings
					
					model = cancer_module(testCase.Model, 'TumorClone', testCase.Params, 'compartment', 'V_T');
					rxns = get(model.Reactions, 'ReactionRate');
					if iscell(rxns)
							rxns = string(rxns);
					end
					testCase.verifyTrue(any(contains(rxns, 'k_TumorClone_growth')));
					testCase.verifyTrue(any(contains(rxns, 'k_TumorClone_death')));
					
					% Check for warnings
					[warnMsg, warnId] = lastwarn;
					if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
							error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
					end
			end

			function testRepeatedAssignmentRules(testCase)
					lastwarn(''); % Clear warnings
					
					model = cancer_module(testCase.Model, 'TumorClone', testCase.Params, 'compartment', 'V_T');
					ruleObj = sbioselect(model, 'Type', 'rule', 'RuleType', 'repeatedAssignment');
					ruleStrs = string({ruleObj.Rule});
					testCase.verifyTrue(any(contains(ruleStrs, 'k_TumorClone_therapy')));
					
					% Check for warnings
					[warnMsg, warnId] = lastwarn;
					if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
							error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
					end
			end

			function testVasculatureSpeciesExist(testCase)
					lastwarn(''); % Clear warnings
					
					model = cancer_module(testCase.Model, 'TumorClone', testCase.Params, 'compartment', 'V_T');
					speciesNames = string({model.Species.Name});
					testCase.verifyTrue(ismember('K', speciesNames));
					testCase.verifyTrue(ismember('c_vas', speciesNames));
					
					% Check for warnings
					[warnMsg, warnId] = lastwarn;
					if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
							error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
					end
			end

			function testTumorGrowthSimulates(testCase)
					lastwarn(''); % Clear warnings
					
					model = cancer_module(testCase.Model, 'TumorClone', testCase.Params, 'compartment', 'V_T');
					cs = getconfigset(model);
					set(cs, 'SolverType', 'sundials');
					set(cs, 'StopTime', 30);
					set(cs.SolverOptions, 'AbsoluteToleranceScaling', false);

					simData = sbiosimulate(model);
					tumor = selectbyname(simData, 'TumorClone');
					testCase.verifyGreaterThan(tumor.Data(end), tumor.Data(1));
					
					% Check for warnings
					[warnMsg, warnId] = lastwarn;
					if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
							error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
					end
			end

			% ========== BIOLOGICAL CONSTRAINT TESTS ==========
			% CHECK that we actually reached steady state
			function testTumorGrowthWithinCarryingCapacity(testCase)
				lastwarn('');
				
				model = cancer_module(testCase.Model, 'TumorClone', testCase.Params, 'initial_amount', 1e6, 'compartment', 'V_T');
				cs = getconfigset(model);
				set(cs, 'StopTime', 100); % Longer simulation to reach carrying capacity
				
				simData = sbiosimulate(model);
				tumor = selectbyname(simData, 'TumorClone');
				
				% Tumor should not exceed carrying capacity
				testCase.verifyLessThan(max(tumor.Data), testCase.Params.C_max.Value * 1.1, ...
						'Tumor size exceeded carrying capacity');
				
				% Check for warnings
				[warnMsg, warnId] = lastwarn;
				if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
						error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
				end
			end
			
			function testTumorCellsNeverNegative(testCase)
				lastwarn('');
				
				% Test with high death rate to stress test
				params_high_death = testCase.Params;
				params_high_death.k_C_death.Value = 1.0; % High death rate
				
				model = cancer_module(testCase.Model, 'TumorClone', params_high_death, 'initial_amount', 1e4, 'compartment', 'V_T');
				simData = sbiosimulate(model);
				tumor = selectbyname(simData, 'TumorClone');
				
				% Define acceptable tolerance for numerical errors
				% This should be much smaller than any biologically meaningful population
				numerical_tolerance = 1e-3; % Adjust based on your model scale
				
				% Check that any negative values are within numerical tolerance
				min_value = min(tumor.Data);
				testCase.verifyGreaterThan(min_value, -numerical_tolerance, ...
						sprintf('Tumor cell count too negative: min value = %.2e (tolerance = %.2e)', ...
										min_value, numerical_tolerance));
				
				% [warnMsg, warnId] = lastwarn;
				% if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
				% 		error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
				% end
			end

			% CHECK
			function testVascularCapacityConstraints(testCase)
				lastwarn('');
				
				model = cancer_module(testCase.Model, 'TumorClone', testCase.Params, 'compartment', 'V_T');
				simData = sbiosimulate(model);
				
				vascular = selectbyname(simData, 'K');
				testCase.verifyGreaterThanOrEqual(min(vascular.Data), 0, ...
						'Vascular capacity went negative');
				
				% Vascular capacity shouldn't exceed some reasonable upper bound
				testCase.verifyLessThan(max(vascular.Data), testCase.Params.K0.Value * 10, ...
						'Vascular capacity exceeded reasonable bounds');
				
				[warnMsg, warnId] = lastwarn;
				if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
						error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
				end
			end

			% ========== PARAMETER SENSITIVITY TESTS ==========
			function testGrowthRateSensitivity(testCase)
				lastwarn('');
				
				% Test normal vs high growth rate
				params_high = testCase.Params;
				params_high.k_C_growth.Value = testCase.Params.k_C_growth.Value * 2;
				
				model_normal = cancer_module(testCase.Model, 'TumorClone1', testCase.Params, 'initial_amount', 1e6, 'compartment', 'V_T');
				model_high = cancer_module(testCase.Model, 'TumorClone2', params_high, 'initial_amount', 1e6, 'compartment', 'V_T');
				
				simData_normal = sbiosimulate(model_normal);
				simData_high = sbiosimulate(model_high);
				
				tumor_normal = selectbyname(simData_normal, 'TumorClone1');
				tumor_high = selectbyname(simData_high, 'TumorClone2');
				
				% Higher growth rate should lead to larger final tumor size
				testCase.verifyGreaterThan(tumor_high.Data(end), tumor_normal.Data(end), ...
						'Higher growth rate did not result in larger tumor');
				
				[warnMsg, warnId] = lastwarn;
				if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
						error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
				end
			end

			function testDeathRateEffect(testCase)
				lastwarn('');
				
				% Test with different death rates
				params_high_death = testCase.Params;
				params_high_death.k_C_death.Value = testCase.Params.k_C_death.Value * 3;
				
				model_normal = cancer_module(testCase.Model, 'TumorClone1', testCase.Params, 'initial_amount', 1e6, 'compartment', 'V_T');
				model_high_death = cancer_module(testCase.Model, 'TumorClone2', params_high_death, 'initial_amount', 1e6, 'compartment', 'V_T');
				
				simData_normal = sbiosimulate(model_normal);
				simData_high_death = sbiosimulate(model_high_death);
				
				tumor_normal = selectbyname(simData_normal, 'TumorClone1');
				tumor_high_death = selectbyname(simData_high_death, 'TumorClone2');
				
				% Higher death rate should lead to smaller final tumor size
				testCase.verifyLessThan(tumor_high_death.Data(end), tumor_normal.Data(end), ...
						'Higher death rate did not result in smaller tumor');
				
				[warnMsg, warnId] = lastwarn;
				if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
						error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
				end
		end

		% ========== MASS CONSERVATION TESTS ==========
		function testCTotalConservation(testCase)
			lastwarn('');
			
			model = cancer_module(testCase.Model, 'TumorClone', testCase.Params, 'initial_amount', 1e6, 'compartment', 'V_T');
			simData = sbiosimulate(model);
			
			tumor = selectbyname(simData, 'TumorClone');
			dead_cells = selectbyname(simData, 'C_x');
			c_total = selectbyname(simData, 'C_total');
			
			% C_total should equal live + dead cancer cells (within tolerance)
			for i = 1:length(tumor.Time)
					expected_total = tumor.Data(i) + dead_cells.Data(i);
					testCase.verifyEqual(c_total.Data(i), expected_total, 'RelTol', 0.01, ...
							sprintf('C_total conservation failed at time %.1f', tumor.Time(i)));
			end
			
			[warnMsg, warnId] = lastwarn;
			if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
					error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
			end
		end

		% ========== SCENARIO-SPECIFIC TESTS ==========
		function testNoGrowthWithZeroGrowthRate(testCase)
			lastwarn('');
			
			params_no_growth = testCase.Params;
			params_no_growth.k_C_growth.Value = 0;
			
			model = cancer_module(testCase.Model, 'TumorClone', params_no_growth, 'initial_amount', 1e6, 'compartment', 'V_T');
			simData = sbiosimulate(model);
			tumor = selectbyname(simData, 'TumorClone');
			
			% With zero growth rate, tumor should only shrink due to death
			testCase.verifyLessThanOrEqual(tumor.Data(end), tumor.Data(1), ...
					'Tumor grew despite zero growth rate');
			
			[warnMsg, warnId] = lastwarn;
			if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
					error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
			end
		end

		function testSteadyStateWithBalancedRates(testCase)
			lastwarn('');
			
			% Set growth and death rates to be equal
			params_balanced = testCase.Params;
			params_balanced.k_C_growth.Value = 0.02;
			params_balanced.k_C_death.Value = 0.02;
			
			model = cancer_module(testCase.Model, 'TumorClone', params_balanced, 'initial_amount', 1e6, 'compartment', 'V_T');
			cs = getconfigset(model);
			set(cs, 'StopTime', 50); % Longer time to reach steady state
			
			simData = sbiosimulate(model);
			tumor = selectbyname(simData, 'TumorClone');
			
			% Tumor should reach approximate steady state (final 20% of simulation)
			final_portion = tumor.Data(end-round(length(tumor.Data)*0.2):end);
			coefficient_of_variation = std(final_portion) / mean(final_portion);
			
			testCase.verifyLessThan(coefficient_of_variation, 0.01, ...
					'Tumor did not reach steady state with balanced growth/death rates');
			
			[warnMsg, warnId] = lastwarn;
			if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
					error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
			end
		end

		function testLogisticGrowthShape(testCase)
			lastwarn('');
			
			testCase.Params.k_C_growth.Value = 1; % Set a reasonable growth rate
			model = cancer_module(testCase.Model, 'TumorClone', testCase.Params, 'initial_amount', 1e4, 'compartment', 'V_T');
			cs = getconfigset(model);
			set(cs, 'StopTime', 200);
			
			simData = sbiosimulate(model);
			tumor = selectbyname(simData, 'TumorClone');
			
			% Check for S-curve characteristics of logistic growth
			% 1. Initial exponential phase (increasing growth rate)
			early_indices = 1:round(length(tumor.Data)*0.3);
			growth_rates = diff(tumor.Data(early_indices));
			testCase.verifyTrue(any(diff(growth_rates) > 0), ...
					'No accelerating growth phase detected');
			
			% 2. Eventual deceleration as approaching carrying capacity
			late_indices = round(length(tumor.Data)*0.7):length(tumor.Data)-1;
			late_growth_rates = diff(tumor.Data(late_indices));
			testCase.verifyTrue(any(diff(late_growth_rates) < 0), ...
					'No decelerating growth phase detected');
			
			[warnMsg, warnId] = lastwarn;
			if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
					error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
			end
		end

		% ========== PARAMETERIZED TESTS ==========
		function testDifferentInitialTumorSizes(testCase)
			lastwarn('');
			
			initial_amounts = [1e4, 1e5, 1e6, 1e7];
			
			for i = 1:length(initial_amounts)
					amount = initial_amounts(i);
					species_name = sprintf('TumorClone_%d', i);
					
					model = cancer_module(testCase.Model, species_name, testCase.Params, ...
															'initial_amount', amount, 'compartment', 'V_T');
					simData = sbiosimulate(model);
					tumor = selectbyname(simData, species_name);
					
					% Each should grow from its initial amount
					testCase.verifyGreaterThan(tumor.Data(end), tumor.Data(1), ...
																	sprintf('Tumor failed to grow for initial amount %g', amount));
					
					% Larger initial tumors should generally result in larger final tumors
					% (unless hitting carrying capacity)
					if i > 1 && tumor.Data(end) < testCase.Params.C_max.Value * 0.9
							prev_species = sprintf('TumorClone_%d', i-1);
							prev_tumor = selectbyname(simData, prev_species);
							if ~isempty(prev_tumor) && prev_tumor.Data(end) < testCase.Params.C_max.Value * 0.9
									testCase.verifyGreaterThanOrEqual(tumor.Data(end), prev_tumor.Data(end), ...
											sprintf('Larger initial tumor did not result in larger final tumor'));
							end
					end
			end
			
			[warnMsg, warnId] = lastwarn;
			if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
					error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
			end
		end

		% ========== PERFORMANCE TESTS ==========
		function testSimulationPerformance(testCase)
			lastwarn('');
			
			tic;
			model = cancer_module(testCase.Model, 'TumorClone', testCase.Params, 'compartment', 'V_T');
			simData = sbiosimulate(model);
			elapsedTime = toc;
			
			% Simulation should complete in reasonable time
			testCase.verifyLessThan(elapsedTime, 10, ...
					'Simulation took too long (>10 seconds)');
			
			[warnMsg, warnId] = lastwarn;
			if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
					error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
			end
		end

		% ========== EDGE CASE TESTS ==========
		function testVerySmallInitialTumorSize(testCase)
			lastwarn('');
			
			% Test with very small initial tumor
			model = cancer_module(testCase.Model, 'TumorClone', testCase.Params, ...
													'initial_amount', 10, 'compartment', 'V_T');
			simData = sbiosimulate(model);
			tumor = selectbyname(simData, 'TumorClone');
			
			% Should still be able to grow
			testCase.verifyGreaterThan(tumor.Data(end), tumor.Data(1), ...
					'Very small tumor failed to grow');
			
			% Should not have numerical issues
			testCase.verifyTrue(all(isfinite(tumor.Data)), ...
					'Numerical issues with very small initial tumor size');
			
			[warnMsg, warnId] = lastwarn;
			if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
					error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
			end
		end

		function testExtremeParameterValues(testCase)
			lastwarn('');
			
			% Test with very low growth rate
			params_extreme = testCase.Params;
			params_extreme.k_C_growth.Value = 1e-6; % Very slow growth
			
			model = cancer_module(testCase.Model, 'TumorClone', params_extreme, ...
													'initial_amount', 1e6, 'compartment', 'V_T');
			simData = sbiosimulate(model);
			tumor = selectbyname(simData, 'TumorClone');
			
			% Should not have numerical issues
			testCase.verifyTrue(all(isfinite(tumor.Data)), ...
					'Numerical issues with extreme parameter values');
			
			% Should not grow much with very low growth rate
			relative_growth = (tumor.Data(end) - tumor.Data(1)) / tumor.Data(1);
			testCase.verifyLessThan(relative_growth, 0.1, ...
					'Tumor grew too much with very low growth rate');
			
			[warnMsg, warnId] = lastwarn;
			if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
					error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
			end
		end
	end
end

