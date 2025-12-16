function model = set_baseline_populations(model, varargin)
% SET_BASELINE_POPULATIONS Initialize baseline cell populations from density priors
%
% Converts density-based priors (cells/mm³) to absolute cell counts using tumor
% volume calculated from initial_tumour_diameter. This ensures the model starts
% in a biologically realistic state matching literature-derived baseline values.
%
% Inputs:
%   model    - SimBiology model object (must have density IC parameters)
%   varargin - Optional parameters:
%              'CancerSpeciesName': cancer species name (default: 'C1')
%              'Verbose': print debug info (default: true)
%
% Output:
%   model - Model with initialized baseline populations
%
% Required model parameters (density-based):
%   - initial_tumour_diameter (cm) - used to calculate tumor volume
%   - C1_density_initial, CD8_density_initial, Treg_density_initial
%   - Th_density_initial, MDSC_density_initial, TAM_density_initial
%   - m1_m2_ratio_initial (splits TAM into M1/M2)
%   - aPSC_density_initial, qPSC_density_initial
%   - APC_density_initial, apc_maturation_ratio_initial (splits into iAPC/mAPC)
%   - ECM_fraction_initial (volume fraction, not density)
%   - CCL2_conc_initial, TGFb_conc_initial, c_vas_conc_initial (nM or pg/mL)
%
% Conversion logic:
%   Volume (mm³) = (4/3) × π × (diameter_cm × 10 / 2)³
%   Count (cells) = Density (cells/mm³) × Volume (mm³)
%   TAM split: M2 = TAM/(1+ratio), M1 = ratio × M2
%   APC split: mAPC = ratio × total, iAPC = (1-ratio) × total
%   ECM: mass(mg) = fraction × volume_mL × 1400 mg/mL (collagen density)

% Parse optional inputs
p = inputParser;
addParameter(p, 'CancerSpeciesName', 'C1');
addParameter(p, 'Verbose', true);
parse(p, varargin{:});
CancerSpeciesName = p.Results.CancerSpeciesName;
verbose = p.Results.Verbose;

% Helper function to get parameter value from model (no fallback - must exist)
    function val = get_model_param(param_name)
        model_param = sbioselect(model, 'Type', 'parameter', 'Name', param_name);
        if isempty(model_param)
            error('set_baseline_populations:MissingParameter', ...
                'Required parameter "%s" not found in model. Add it via simbio_init.m.', param_name);
        end
        val = model_param(1).Value;
    end

% =========================================================================
% STEP 1: Calculate tumor volume from initial_tumour_diameter
% =========================================================================
diameter_cm = get_model_param('initial_tumour_diameter');
diameter_mm = diameter_cm * 10;  % Convert cm to mm
V_tumor_mm3 = (4/3) * pi * (diameter_mm / 2)^3;  % Spherical volume
V_tumor_mL = V_tumor_mm3 / 1000;  % 1 mL = 1000 mm³

if verbose
    fprintf('=== Setting Density-Based Baseline Populations ===\n');
    fprintf('Tumor diameter: %.2f cm (%.1f mm)\n', diameter_cm, diameter_mm);
    fprintf('Tumor volume: %.2f mm³ (%.2f mL, %.2f cm³)\n', V_tumor_mm3, V_tumor_mL, V_tumor_mL);
    fprintf('\n');
end

% =========================================================================
% STEP 2: Convert density priors to absolute cell counts
% =========================================================================
% Get density parameters from model
C1_density = get_model_param('C1_density_initial');       % cells/mm³
CD8_density = get_model_param('CD8_density_initial');     % cells/mm³
Treg_density = get_model_param('Treg_density_initial');   % cells/mm³
Th_density = get_model_param('Th_density_initial');       % cells/mm³
MDSC_density = get_model_param('MDSC_density_initial');   % cells/mm³
TAM_density = get_model_param('TAM_density_initial');     % cells/mm³
m1_m2_ratio = get_model_param('m1_m2_ratio_initial');     % dimensionless
aPSC_density = get_model_param('aPSC_density_initial');   % cells/mm³
qPSC_density = get_model_param('qPSC_density_initial');   % cells/mm³
APC_density = get_model_param('APC_density_initial');     % cells/mm³
apc_mat_ratio = get_model_param('apc_maturation_ratio_initial'); % dimensionless
ECM_fraction = get_model_param('ECM_fraction_initial');   % dimensionless (0-1)
CCL2_conc = get_model_param('CCL2_conc_initial');         % nM
TGFb_conc = get_model_param('TGFb_conc_initial');         % nM
c_vas_conc = get_model_param('c_vas_conc_initial');       % pg/mL

% Convert densities to counts: count = density × volume
C1_count = C1_density * V_tumor_mm3;
CD8_count = CD8_density * V_tumor_mm3;
Treg_count = Treg_density * V_tumor_mm3;
Th_count = Th_density * V_tumor_mm3;
MDSC_count = MDSC_density * V_tumor_mm3;
TAM_total = TAM_density * V_tumor_mm3;
aPSC_count = aPSC_density * V_tumor_mm3;
qPSC_count = qPSC_density * V_tumor_mm3;
APC_total = APC_density * V_tumor_mm3;

% Split TAM into M1/M2 using ratio: M1/M2 = ratio → M2 = TAM/(1+ratio), M1 = ratio × M2
Mac_M2_count = TAM_total / (1 + m1_m2_ratio);
Mac_M1_count = m1_m2_ratio * Mac_M2_count;

% Split APC into mature/immature using ratio: mAPC/total = ratio
mAPC_count = apc_mat_ratio * APC_total;
iAPC_count = (1 - apc_mat_ratio) * APC_total;

% ECM mass: mass(mg) = fraction × volume_mL × collagen_density(mg/mL)
COLLAGEN_DENSITY = 1400;  % mg/mL (type I collagen density)
ECM_mass = ECM_fraction * V_tumor_mL * COLLAGEN_DENSITY;  % mg

% =========================================================================
% STEP 3: Set species initial amounts in model
% =========================================================================
V_T_comp = sbioselect(model, 'Type', 'compartment', 'Name', 'V_T');

% Define species to set: {species_name, count, display_name}
cell_species = {
    CancerSpeciesName, C1_count,    'Cancer cells (C1)';
    'CD8',             CD8_count,   'CD8+ T cells';
    'Treg',            Treg_count,  'Tregs';
    'Th',              Th_count,    'CD4+ helper T cells';
    'MDSC',            MDSC_count,  'MDSCs';
    'Mac_M1',          Mac_M1_count,'M1 macrophages';
    'Mac_M2',          Mac_M2_count,'M2 macrophages';
    'aPSC',            aPSC_count,  'Activated PSCs (CAFs)';
    'qPSC',            qPSC_count,  'Quiescent PSCs';
    'APC',             iAPC_count,  'Immature APCs';
    'mAPC',            mAPC_count,  'Mature APCs';
};

if verbose
    fprintf('Cell populations (converted from density × volume):\n');
end

for i = 1:size(cell_species, 1)
    species_name = cell_species{i, 1};
    count_val = cell_species{i, 2};
    display_name = cell_species{i, 3};

    % Try V_T compartment first, then model-wide
    species_obj = sbioselect(model, 'Type', 'species', 'Name', species_name, 'Parent', V_T_comp);
    if isempty(species_obj)
        species_obj = sbioselect(model, 'Type', 'species', 'Name', species_name);
    end

    if ~isempty(species_obj)
        species_obj(1).InitialAmount = count_val;
        if verbose
            fprintf('  %-25s = %.3e cells\n', display_name, count_val);
        end
    else
        if verbose
            fprintf('  %-25s = SPECIES NOT FOUND\n', display_name);
        end
    end
end

% Set ECM
ECM_species = sbioselect(model, 'Type', 'species', 'Name', 'ECM');
if ~isempty(ECM_species)
    ECM_species(1).InitialAmount = ECM_mass;
    if verbose
        fprintf('  %-25s = %.3e mg (%.1f%% volume fraction)\n', ...
            'ECM', ECM_mass, ECM_fraction * 100);
    end
end

% =========================================================================
% STEP 4: Set cytokine concentrations directly
% =========================================================================
if verbose
    fprintf('\nCytokine concentrations (direct from priors):\n');
end

cytokine_species = {
    'CCL2',  CCL2_conc,  'CCL2',   'nM';
    'TGFb',  TGFb_conc,  'TGF-β',  'nM';
    'c_vas', c_vas_conc, 'VEGF',   'pg/mL';
};

for i = 1:size(cytokine_species, 1)
    species_name = cytokine_species{i, 1};
    conc_val = cytokine_species{i, 2};
    display_name = cytokine_species{i, 3};
    unit_str = cytokine_species{i, 4};

    species_obj = sbioselect(model, 'Type', 'species', 'Name', species_name, 'Parent', V_T_comp);
    if ~isempty(species_obj)
        species_obj(1).InitialAmount = conc_val;
        if verbose
            fprintf('  %-25s = %.3e %s\n', display_name, conc_val, unit_str);
        end
    else
        if verbose
            fprintf('  %-25s = SPECIES NOT FOUND\n', display_name);
        end
    end
end

if verbose
    fprintf('\nBaseline populations set from density priors.\n');
    fprintf('================================================\n');
end

end
