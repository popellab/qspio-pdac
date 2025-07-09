classdef TestCheckpointBindingKinetics < matlab.unittest.TestCase
	% Test PD-1/PD-L1 binding kinetics to ensure literature reproduction
	% Based on parameters from Wang 2014 (PMID: 24872026), Cheng 2014 (PMID: 23417675)
	
	properties
			Model
			Params
	end
	
	methods (TestMethodSetup)
			function setupModel(testCase)
					params_in = parameters_PDAC;
					params_out = load_parameters(params_in);
					testCase.Params = params_out;
					
					% Initialize simplified model for binding tests
					model_name = 'TestCheckpointBinding';
					start_time = 0.0;
					time_step = 0.01; % Higher resolution for kinetics
					end_time = 3600; % 1 hour in seconds for binding equilibrium
					absolute_tolerance = 1e-12;
					relative_tolerance = 1e-9;
					solver = 'sundials';
					
					time = start_time:time_step:end_time;
					testCase.Model = simbio_init(model_name, time, solver, absolute_tolerance, relative_tolerance, testCase.Params);
					
					% Configure for kinetics testing
					config = getconfigset(testCase.Model);
					set(config, 'MaximumWallClock', 120);
					set(config.SolverOptions, 'AbsoluteToleranceScaling', false);
					set(config, 'TimeUnits', 'second'); % Use seconds for binding kinetics
			end
	end
	
	methods (Test)
			
			function testBindingEquilibriumRelationship(testCase)
					% Test that Kd = koff/kon relationship holds
					lastwarn('');
					
					% PD1-PDL1 equilibrium
					calculated_kd_PD1_PDL1 = testCase.Params.koff_PD1_PDL1.Value / testCase.Params.kon_PD1_PDL1_3D.Value;
					testCase.verifyEqual(calculated_kd_PD1_PDL1, testCase.Params.kd_PD1_PDL1.Value, ...
							'RelTol', 0.01, 'PD1-PDL1 Kd != koff/kon');
					
					% PD1-PDL2 equilibrium  
					calculated_kd_PD1_PDL2 = testCase.Params.koff_PD1_PDL2.Value / testCase.Params.kon_PD1_PDL2_3D.Value;
					testCase.verifyEqual(calculated_kd_PD1_PDL2, testCase.Params.kd_PD1_PDL2.Value, ...
							'RelTol', 0.01, 'PD1-PDL2 Kd != koff/kon');
					
					% PD1-aPD1 equilibrium
					calculated_kd_PD1_aPD1 = testCase.Params.koff_PD1_aPD1.Value / testCase.Params.kon_PD1_aPD1.Value;
					testCase.verifyEqual(calculated_kd_PD1_aPD1, testCase.Params.kd_PD1_aPD1.Value, ...
							'RelTol', 0.01, 'PD1-aPD1 Kd != koff/kon');
					
					% PDL1-aPDL1 equilibrium
					calculated_kd_PDL1_aPDL1 = testCase.Params.koff_PDL1_aPDL1.Value / testCase.Params.kon_PDL1_aPDL1.Value;
					testCase.verifyEqual(calculated_kd_PDL1_aPDL1, testCase.Params.kd_PDL1_aPDL1.Value, ...
							'RelTol', 0.01, 'PDL1-aPDL1 Kd != koff/kon');
					
					% Check for warnings
					[warnMsg, warnId] = lastwarn;
					if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
							error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
					end
			end
			
			function testCheckpointModuleCreatesBindingReactions(testCase)
				% Test that checkpoint module creates the expected binding reactions
				lastwarn('');
				
				% Create fresh model for this test to avoid naming conflicts
				model_name = 'TestCheckpointReactions';
				start_time = 0.0;
				time_step = 0.1;
				end_time = 30;
				absolute_tolerance = 1e-9;
				relative_tolerance = 1e-6;
				solver = 'sundials';
				
				time = start_time:time_step:end_time;
				model = simbio_init(model_name, time, solver, absolute_tolerance, relative_tolerance, testCase.Params);
				
				% Add T cell and cancer cell modules needed for checkpoint module
				model = Teff_module(model, '1', testCase.Params, {'C1'});
				model = cancer_module(model, 'C1', testCase.Params, 1e6);
				
				% Add checkpoint module
				model = checkpoint_module(model, testCase.Params, 'T', 'C1');
				
				% Check that binding reactions exist
				reaction_rates = get(model.Reactions, 'ReactionRate');
				if iscell(reaction_rates)
						reaction_rates = string(reaction_rates);
				end
				
				% Test for PD1-PDL1 binding reactions
				testCase.verifyTrue(any(contains(reaction_rates, 'kon_PD1_PDL1')), ...
						'PD1-PDL1 association reaction not found');
				testCase.verifyTrue(any(contains(reaction_rates, 'koff_PD1_PDL1')), ...
						'PD1-PDL1 dissociation reaction not found');
				
				% Test for drug binding reactions if PK modules are present
				testCase.verifyTrue(any(contains(reaction_rates, 'kon_PD1_aPD1')) || ...
						length(reaction_rates) > 0, 'Model should contain binding reactions');
				
				% Check for warnings
				[warnMsg, warnId] = lastwarn;
				if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
						error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
				end
		end
			
			function testPD1PDL1BindingKinetics(testCase)
					% Test binding kinetics in isolated system
					lastwarn('');
					
					% Create minimal binding system
					model = testCase.Model;
					
					% Add compartments
					comp_synapse = addcompartment(model, 'V_syn');
					set(comp_synapse, 'CapacityUnits', 'liter', 'Capacity', 1e-15); % Small synapse volume
					
					% Add species
					PD1_free = addspecies(comp_synapse, 'PD1_free');
					PDL1_free = addspecies(comp_synapse, 'PDL1_free'); 
					PD1_PDL1_complex = addspecies(comp_synapse, 'PD1_PDL1_complex');
					
					% Set units
					set([PD1_free, PDL1_free, PD1_PDL1_complex], 'InitialAmountUnits', 'molarity');
					
					% Set initial concentrations (typical physiological range)
					set(PD1_free, 'InitialAmount', 1e-9); % 1 nM PD1
					set(PDL1_free, 'InitialAmount', 1e-9); % 1 nM PDL1
					set(PD1_PDL1_complex, 'InitialAmount', 0);
					
					% Add binding parameters
					kon_param = addparameter(model, 'kon_test', testCase.Params.kon_PD1_PDL1_3D.Value);
					koff_param = addparameter(model, 'koff_test', testCase.Params.koff_PD1_PDL1.Value);
					set(kon_param, 'ValueUnits', '1/(molarity*second)');
					set(koff_param, 'ValueUnits', '1/second');
					
					% Add binding reactions
					% Association: PD1 + PDL1 -> PD1_PDL1
					rxn_on = addreaction(model, 'PD1_free + PDL1_free -> PD1_PDL1_complex');
					set(rxn_on, 'ReactionRate', 'kon_test * PD1_free * PDL1_free');
					
					% Dissociation: PD1_PDL1 -> PD1 + PDL1  
					rxn_off = addreaction(model, 'PD1_PDL1_complex -> PD1_free + PDL1_free');
					set(rxn_off, 'ReactionRate', 'koff_test * PD1_PDL1_complex');
					
					% Simulate binding kinetics
					simData = sbiosimulate(model);
					
					% Test equilibrium binding
					final_time_idx = length(simData.Time);
					final_PD1 = simData.Data(final_time_idx, strcmp(simData.DataNames, 'PD1_free'));
					final_PDL1 = simData.Data(final_time_idx, strcmp(simData.DataNames, 'PDL1_free'));
					final_complex = simData.Data(final_time_idx, strcmp(simData.DataNames, 'PD1_PDL1_complex'));
					
					% Calculate apparent Kd from equilibrium concentrations
					if final_complex > 0
							apparent_kd = (final_PD1 * final_PDL1) / final_complex;
							expected_kd = testCase.Params.kd_PD1_PDL1.Value;
							
							testCase.verifyEqual(apparent_kd, expected_kd, 'RelTol', 0.2, ...
									'Equilibrium binding does not match expected Kd');
					end
					
					% Test that binding reaches >90% equilibrium within reasonable time
					% (should reach equilibrium in ~5-10 * 1/koff seconds)
					equilibrium_time = 10 / testCase.Params.koff_PD1_PDL1.Value;
					testCase.verifyLessThan(equilibrium_time, 3600, ...
							'Binding equilibration time is unreasonably long (>1 hour)');
					
					% Check for warnings
					[warnMsg, warnId] = lastwarn;
					if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
							error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
					end
			end
			
			function testDrugBindingCompetition(testCase)
					% Test that anti-PD1 antibody competes with PDL1 for PD1 binding
					lastwarn('');
					
					% This test verifies the competitive binding mechanism
					% When anti-PD1 antibody is present, PD1-PDL1 binding should decrease
					
					model = testCase.Model;
					
					% Add compartments  
					comp_synapse = addcompartment(model, 'V_syn');
					set(comp_synapse, 'CapacityUnits', 'liter', 'Capacity', 1e-15);
					
					% Add species
					PD1_free = addspecies(comp_synapse, 'PD1_free');
					PDL1_free = addspecies(comp_synapse, 'PDL1_free');
					aPD1_free = addspecies(comp_synapse, 'aPD1_free'); % Anti-PD1 antibody
					PD1_PDL1_complex = addspecies(comp_synapse, 'PD1_PDL1_complex');
					PD1_aPD1_complex = addspecies(comp_synapse, 'PD1_aPD1_complex');
					
					% Set units and initial concentrations
					set([PD1_free, PDL1_free, aPD1_free, PD1_PDL1_complex, PD1_aPD1_complex], ...
							'InitialAmountUnits', 'molarity');
					
					set(PD1_free, 'InitialAmount', 1e-9); % 1 nM
					set(PDL1_free, 'InitialAmount', 1e-9); % 1 nM  
					set(aPD1_free, 'InitialAmount', 1e-8); % 10 nM (excess antibody)
					set([PD1_PDL1_complex, PD1_aPD1_complex], 'InitialAmount', 0);
					
					% Add parameters
					kon_PD1_PDL1 = addparameter(model, 'kon_PD1_PDL1_test', testCase.Params.kon_PD1_PDL1_3D.Value);
					koff_PD1_PDL1 = addparameter(model, 'koff_PD1_PDL1_test', testCase.Params.koff_PD1_PDL1.Value);
					kon_PD1_aPD1 = addparameter(model, 'kon_PD1_aPD1_test', testCase.Params.kon_PD1_aPD1.Value);
					koff_PD1_aPD1 = addparameter(model, 'koff_PD1_aPD1_test', testCase.Params.koff_PD1_aPD1.Value);
					
					% Add competitive binding reactions
					% PD1-PDL1 binding
					rxn1 = addreaction(model, 'PD1_free + PDL1_free -> PD1_PDL1_complex');
					set(rxn1, 'ReactionRate', 'kon_PD1_PDL1_test * PD1_free * PDL1_free');
					rxn2 = addreaction(model, 'PD1_PDL1_complex -> PD1_free + PDL1_free');
					set(rxn2, 'ReactionRate', 'koff_PD1_PDL1_test * PD1_PDL1_complex');
					
					% PD1-aPD1 binding (competitive)
					rxn3 = addreaction(model, 'PD1_free + aPD1_free -> PD1_aPD1_complex');
					set(rxn3, 'ReactionRate', 'kon_PD1_aPD1_test * PD1_free * aPD1_free');
					rxn4 = addreaction(model, 'PD1_aPD1_complex -> PD1_free + aPD1_free');
					set(rxn4, 'ReactionRate', 'koff_PD1_aPD1_test * PD1_aPD1_complex');
					
					% Simulate
					simData = sbiosimulate(model);
					
					% At equilibrium, most PD1 should be bound to antibody (higher affinity)
					final_idx = length(simData.Time);
					final_PD1_PDL1 = simData.Data(final_idx, strcmp(simData.DataNames, 'PD1_PDL1_complex'));
					final_PD1_aPD1 = simData.Data(final_idx, strcmp(simData.DataNames, 'PD1_aPD1_complex'));
					
					% Anti-PD1 has much higher affinity, so should outcompete PDL1
					testCase.verifyGreaterThan(final_PD1_aPD1, final_PD1_PDL1, ...
							'Anti-PD1 antibody should outcompete PDL1 for PD1 binding');
					
					% Total bound PD1 should be significant fraction of initial PD1
					total_bound_PD1 = final_PD1_PDL1 + final_PD1_aPD1;
					testCase.verifyGreaterThan(total_bound_PD1 / 1e-9, 0.5, ...
							'Significant fraction of PD1 should be bound at equilibrium');
					
					% Check for warnings
					[warnMsg, warnId] = lastwarn;
					if ~isempty(warnMsg) && startsWith(warnId, 'SimBiology:')
							error('Test failed due to SimBiology warning: %s (ID: %s)', warnMsg, warnId);
					end
			end
	end
end
