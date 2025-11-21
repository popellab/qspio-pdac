function model = set_baseline_populations(model, params_struct, varargin)
% SET_BASELINE_POPULATIONS Initialize resident cell populations before equilibration
%
% Sets baseline populations for stromal, myeloid, and immune cells in the tumor
% microenvironment. These populations exist in established tumors before equilibration.
%
% Inputs:
%   model         - SimBiology model object
%   params_struct - Parameter structure (e.g., from parameters_PDAC)
%   varargin      - Optional parameters:
%                   'CancerSpeciesName': cancer species name (default: 'C1')
%
% Output:
%   model - Model with initialized baseline populations
%
% Example:
%   params = parameters_PDAC;
%   model = set_baseline_populations(model, params);

% Optional Inputs
p = inputParser;
addParameter(p, 'CancerSpeciesName', 'C1');
parse(p, varargin{:});
CancerSpeciesName = p.Results.CancerSpeciesName;

% Get initial cancer cell count
initial_C = params_struct.C_initial.Value;

% Find cancer cell species
C_species = sbioselect(model, 'Type', 'species', 'Name', CancerSpeciesName);
if isempty(C_species)
    warning('set_baseline_populations:CancerSpeciesNotFound', ...
        'Could not find cancer cell species "%s". Baseline populations not set.', ...
        CancerSpeciesName);
    return;
end

% Set cancer cell initial amount
C_species(1).InitialAmount = initial_C;

% Get baseline fraction parameters
qPSC_frac = params_struct.qPSC_frac_initial;
aPSC_frac = params_struct.aPSC_frac_initial;
Mac_M1_frac = params_struct.Mac_M1_frac_initial;
Mac_M2_frac = params_struct.Mac_M2_frac_initial;
MDSC_frac = params_struct.MDSC_frac_initial;
ECM_frac = params_struct.ECM_frac_initial;
Treg_baseline = params_struct.Treg_baseline;

% Initialize stromal/myeloid populations as fractions of cancer cells
% These scale with tumor size (fractions of initial_C)
resident_cells_frac = {
    'qPSC',    qPSC_frac,    'Quiescent PSCs';
    'aPSC',    aPSC_frac,    'Activated PSCs';
    'Mac_M1',  Mac_M1_frac,  'M1 macrophages';
    'Mac_M2',  Mac_M2_frac,  'M2 macrophages';
    'MDSC',    MDSC_frac,    'MDSCs';
};

fprintf('Setting baseline populations:\n');
for i = 1:size(resident_cells_frac, 1)
    species_name = resident_cells_frac{i, 1};
    param_frac = resident_cells_frac{i, 2};
    display_name = resident_cells_frac{i, 3};

    species_obj = sbioselect(model, 'Type', 'species', 'Name', species_name);
    if ~isempty(species_obj)
        species_obj(1).InitialAmount = initial_C * param_frac.Value;
        fprintf('  %s = %.2e (%.1f%% of cancer cells)\n', ...
            display_name, species_obj(1).InitialAmount, param_frac.Value * 100);
    end
end

% Initialize ECM (extracellular matrix)
ECM_species = sbioselect(model, 'Type', 'species', 'Name', 'ECM');
if ~isempty(ECM_species)
    % ECM is relative to tumor volume, not cell count
    % Get cell diameter and volume fraction from model parameters
    params = model.Parameters;
    D_cell_param = sbioselect(params, 'Name', 'D_cell');
    Ve_T_param = sbioselect(params, 'Name', 'Ve_T');

    if ~isempty(D_cell_param) && ~isempty(Ve_T_param)
        D_cell_um = D_cell_param.Value;
        Ve_T = Ve_T_param.Value;
        vol_cell_um3 = (4/3) * pi * (D_cell_um/2)^3;
        V_T_um3 = (initial_C * vol_cell_um3) / Ve_T;
        V_T_ml = V_T_um3 / 1e12;  % Convert μm³ to ml
        ECM_species(1).InitialAmount = V_T_ml * ECM_frac.Value;
        fprintf('  ECM = %.2e (%.1f%% of tumor volume)\n', ...
            ECM_species(1).InitialAmount, ECM_frac.Value * 100);
    end
end

% Initialize baseline immune cells as absolute counts (not fractions)
% These are fixed baseline populations in the tumor compartment (V_T)
% Note: Only mature Treg exists in V_T; naive cells (nCD8, nTreg) are only in V_C, V_P, V_LN
V_T_comp = sbioselect(model, 'Type', 'compartment', 'Name', 'V_T');

baseline_immune_cells = {
    'Treg',   Treg_baseline,  'Treg (V_T)';
};

for i = 1:size(baseline_immune_cells, 1)
    species_name = baseline_immune_cells{i, 1};
    param_baseline = baseline_immune_cells{i, 2};
    display_name = baseline_immune_cells{i, 3};

    species_obj = sbioselect(model, 'Type', 'species', 'Name', species_name, 'Parent', V_T_comp);
    if ~isempty(species_obj)
        species_obj(1).InitialAmount = param_baseline.Value;
        fprintf('  %s = %.2e cells\n', display_name, param_baseline.Value);
    end
end

fprintf('✓ Baseline populations set\n');

end
