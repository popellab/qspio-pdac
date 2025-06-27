function setupTestEnv()
	%SETUPTESTENV Adds custom units and project paths for QSP model testing
	%   Call this at the top of test scripts or interactive sessions.
	
			%% Add custom SimBiology units if not already present
	
			% 'cell' unit
			if isempty(sbioshowunits('cell'))
					cell_unit = sbiounit('cell', 'molecule');
					sbioaddtolibrary(cell_unit);
			end
	
			% 'mU' (milliunit)
			if isempty(sbioshowunits('mU'))
					mu_unit = sbiounit('mU', 'mole/liter');
					sbioaddtolibrary(mu_unit);
			end
	
			%% Symbolic Math Toolbox unit compatibility
			u = symunit;
			try u.cell; catch, newUnit('cell', u.molecule); end
			try u.mU;   catch, newUnit('mU', u.molarity); end
	
			%% Add all subfolders of the project to path
			projectRoot = pwd; % Assumes you run this from QSPIO-PDAC root
			addpath(genpath(projectRoot));
	
			disp('[setupTestEnv] Environment ready: units registered and paths set.');
	end
