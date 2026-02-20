function model = set_healthy_populations(model, varargin)
% SET_HEALTHY_POPULATIONS Initialize populations for early microinvasive PDAC
%
% Sets initial conditions representing an early microinvasive PDAC with homeostatic
% stroma (~1e6 cells, ~1.7 mm diameter). This provides a starting point for
% natural history simulations that evolve from early → diagnosis states.
%
% Volume is computed from the model's own D_cell parameter (cell diameter)
% to stay consistent with the V_T rule in simbio_init.m.
%
% Inputs:
%   model    - SimBiology model object
%   varargin - Optional parameters:
%              'TumorCells': initial tumor cell count (default: 1e6)
%              'CancerSpeciesName': cancer species name (default: 'C1')
%              'Verbose': print debug info (default: true)
%
% Output:
%   model - Model with early microinvasive populations
%
% Initialization assumptions:
%   - Small tumor: 1e6 cells (diameter ~1.7 mm using vol_cell from D_cell)
%   - Low immune infiltration: homeostatic tissue levels
%   - Minimal fibrosis: ECM ~5% volume fraction
%   - Mostly quiescent PSCs (10:1 quiescent:activated ratio)
%   - M1-skewed macrophages (1.5:1 ratio, healthy phenotype)
%   - Basal cytokine levels

% Parse optional inputs
p = inputParser;
addParameter(p, 'TumorCells', 1e6);
addParameter(p, 'CancerSpeciesName', 'C1');
addParameter(p, 'Verbose', true);
parse(p, varargin{:});
tumor_cells = p.Results.TumorCells;
CancerSpeciesName = p.Results.CancerSpeciesName;
verbose = p.Results.Verbose;

% =========================================================================
% STEP 1: Calculate tumor volume from cell count using model's cell volume
% =========================================================================
% Read D_cell from model (set in parameters_PDAC.m, typically 17 µm)
D_cell_obj = sbioselect(model, 'Type', 'parameter', 'Name', 'D_cell');
D_cell_um = D_cell_obj.Value;  % micrometers
vol_cell_um3 = 4/3 * pi * (D_cell_um/2)^3;  % µm³/cell

% Convert to mL: 1 mL = 1e12 µm³
vol_cell_mL = vol_cell_um3 / 1e12;  % mL/cell

% Tumor volume from cancer cells (immune/stromal cells are negligible at this stage)
V_tumor_mL = tumor_cells * vol_cell_mL;  % mL
V_tumor_mm3 = V_tumor_mL * 1000;  % mm³
diameter_mm = 2 * (3 * V_tumor_mm3 / (4 * pi))^(1/3);  % mm
diameter_cm = diameter_mm / 10;  % cm

if verbose
    fprintf('=== Setting Early Microinvasive Populations ===\n');
    fprintf('Target tumor cells: %.2e\n', tumor_cells);
    fprintf('D_cell: %.1f µm → vol_cell: %.0f µm³ (%.2e mL)\n', ...
        D_cell_um, vol_cell_um3, vol_cell_mL);
    fprintf('Tumor volume: %.2f mm³ (%.4f mL)\n', V_tumor_mm3, V_tumor_mL);
    fprintf('Tumor diameter: %.2f mm (%.3f cm)\n', diameter_mm, diameter_cm);
    fprintf('\n');
end

% =========================================================================
% STEP 2: Define healthy cell densities (homeostatic/low inflammation)
% =========================================================================
% Immune cells: normal pancreatic tissue levels (much lower than PDAC)
CD8_density = 50;      % cells/mm³ (low baseline)
Treg_density = 20;     % cells/mm³ (low)
Th_density = 30;       % cells/mm³ (low)
MDSC_density = 5;      % cells/mm³ (minimal)
TAM_density = 100;     % cells/mm³ (tissue-resident macrophages)
m1_m2_ratio = 1.5;     % M1-skewed (healthy, not M2-polarized)
NK_density = 20;       % cells/mm³ (low baseline, Lim 2017)

% Stromal cells: mostly quiescent PSCs, minimal CAF activation
iCAF_density = 3.5;    % cells/mm³ (minimal activation)
myCAF_density = 6.0;   % cells/mm³ (minimal activation)
apCAF_density = 0.5;   % cells/mm³ (rarest subtype)
qPSC_density = 200;    % cells/mm³ (abundant quiescent)
APC_density = 50;      % cells/mm³ (dendritic cells, cDC1+cDC2)
f_cDC1 = 0.6;          % cDC1 fraction (BATF3+ cross-presenting)
apc_mat_ratio = 0.1;   % Mostly immature (low maturation)

% ECM and cytokines: minimal fibrosis, basal levels
ECM_fraction = 0.05;   % 5% volume (healthy pancreas, minimal fibrosis)
CCL2_conc = 0.1;       % nM (basal)
TGFb_conc = 0.016;     % nM (basal, from TGFbase parameter)
VEGF_conc = 10;       % pg/mL (normal vasculature)

% =========================================================================
% STEP 3: Convert densities to absolute counts
% =========================================================================
C1_count = tumor_cells;
CD8_count = CD8_density * V_tumor_mm3;
Treg_count = Treg_density * V_tumor_mm3;
Th_count = Th_density * V_tumor_mm3;
MDSC_count = MDSC_density * V_tumor_mm3;
TAM_total = TAM_density * V_tumor_mm3;
NK_count = NK_density * V_tumor_mm3;
iCAF_count = iCAF_density * V_tumor_mm3;
myCAF_count = myCAF_density * V_tumor_mm3;
apCAF_count = apCAF_density * V_tumor_mm3;
qPSC_count = qPSC_density * V_tumor_mm3;
APC_total = APC_density * V_tumor_mm3;

% Split TAM into M1/M2
Mac_M2_count = TAM_total / (1 + m1_m2_ratio);
Mac_M1_count = m1_m2_ratio * Mac_M2_count;

% Split APC into cDC1/cDC2 subtypes, then mature/immature
cDC1_count = f_cDC1 * (1 - apc_mat_ratio) * APC_total;
cDC2_count = (1 - f_cDC1) * (1 - apc_mat_ratio) * APC_total;
mcDC1_count = f_cDC1 * apc_mat_ratio * APC_total;
mcDC2_count = (1 - f_cDC1) * apc_mat_ratio * APC_total;

% ECM mass
COLLAGEN_DENSITY = 1400;  % mg/mL
ECM_mass = ECM_fraction * V_tumor_mL * COLLAGEN_DENSITY;  % mg

% =========================================================================
% STEP 4: Set species initial amounts in model
% =========================================================================
V_T_comp = sbioselect(model, 'Type', 'compartment', 'Name', 'V_T');

% Cell populations
cell_species = {
    CancerSpeciesName, C1_count,     'Cancer cells (C1)';
    'CD8',             CD8_count,    'CD8+ T cells';
    'Treg',            Treg_count,   'Tregs';
    'Th',              Th_count,     'CD4+ helper T cells';
    'MDSC',            MDSC_count,   'MDSCs';
    'Mac_M1',          Mac_M1_count, 'M1 macrophages';
    'Mac_M2',          Mac_M2_count, 'M2 macrophages';
    'NK',              NK_count,     'NK cells';
    'iCAF',            iCAF_count,   'iCAFs (inflammatory)';
    'myCAF',           myCAF_count,  'myCAFs (myofibroblastic)';
    'apCAF',           apCAF_count,  'apCAFs (antigen-presenting)';
    'qPSC',            qPSC_count,   'Quiescent PSCs';
    'cDC1',            cDC1_count,   'Immature cDC1 (cross-presenting)';
    'cDC2',            cDC2_count,   'Immature cDC2 (MHC-II)';
    'mcDC1',           mcDC1_count,  'Mature cDC1';
    'mcDC2',           mcDC2_count,  'Mature cDC2';
};

if verbose
    fprintf('Cell populations:\n');
end

for i = 1:size(cell_species, 1)
    species_name = cell_species{i, 1};
    count_val = cell_species{i, 2};
    display_name = cell_species{i, 3};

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

% Set vasculature to support initial tumor cells (K = C at initialization)
K_obj = sbioselect(model, 'Type', 'species', 'Name', 'K', 'Parent', V_T_comp);
if ~isempty(K_obj)
    K_obj(1).InitialAmount = tumor_cells;
    if verbose
        fprintf('  %-25s = %.3e cells\n', 'K (vasculature)', tumor_cells);
    end
end

% Set ECM
ECM_species = sbioselect(model, 'Type', 'species', 'Name', 'ECM');
if ~isempty(ECM_species)
    ECM_species(1).InitialAmount = ECM_mass;
    if verbose
        fprintf('  %-25s = %.3e mg (%.1f%% volume)\n', 'ECM', ECM_mass, ECM_fraction * 100);
    end
end

% =========================================================================
% STEP 5: Set cytokine concentrations
% =========================================================================
if verbose
    fprintf('\nCytokine concentrations:\n');
end

% Metabolites: normal tissue levels
lactate_conc = 11000;  % µM (normal pancreas tissue, Battini 2017: 11.0 nmol/mg)

cytokine_species = {
    'CCL2',    CCL2_conc,    'CCL2 (basal)',         'nM';
    'TGFb',    TGFb_conc,    'TGF-β (basal)',        'nM';
    'VEGF',    VEGF_conc,    'VEGF (normal)',         'pg/mL';
    'lactate', lactate_conc, 'Lactate (normal tissue)', 'µM';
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

% =========================================================================
% STEP 5b: Set algebraic parameter initial values (repeatedAssignment)
% =========================================================================
% pO2 and HIF are repeatedAssignment parameters (not species). Their rules
% overwrite these values at t=0, but physiologically sensible defaults
% avoid a misleading 0 mmHg / 0 HIF stored value.
if verbose
    fprintf('\nAlgebraic parameters (repeatedAssignment):\n');
end

alg_params = {
    'pO2', 50,   'pO2 (normal tissue)';    % mmHg, overwritten by rule
    'HIF', 0.02, 'HIF (≈ HIF at pO2=50)';  % 1/(1+(50/7)^2) ≈ 0.019
};

for i = 1:size(alg_params, 1)
    param_name = alg_params{i, 1};
    param_val = alg_params{i, 2};
    display_name = alg_params{i, 3};

    param_obj = sbioselect(model, 'Type', 'parameter', 'Name', param_name);
    if ~isempty(param_obj)
        param_obj(1).Value = param_val;
        if verbose
            fprintf('  %-25s = %.3e\n', display_name, param_val);
        end
    else
        if verbose
            fprintf('  %-25s = PARAMETER NOT FOUND\n', display_name);
        end
    end
end

% =========================================================================
% STEP 6: Zero out treatment-specific and dynamic species
% =========================================================================
% These will naturally evolve during healthy→diagnosis simulation
% Exhaustion markers, checkpoint molecules (set by rules), GVAX-specific, dynamic species
zero_species = {'C_x', 'T_exh', 'CD8_exh', 'C1_PDL1', 'APC_PDL1', ...
                'CD8_PD1', 'Treg_PD1', 'P1_ID', 'GMCSF_ID', 'C_dead', 'C1_b'};

if verbose
    fprintf('\nZeroing treatment/dynamic species:\n');
end

for i = 1:length(zero_species)
    species_name = zero_species{i};
    species_obj = sbioselect(model, 'Type', 'species', 'Name', species_name, 'Parent', V_T_comp);
    if isempty(species_obj)
        species_obj = sbioselect(model, 'Type', 'species', 'Name', species_name);
    end

    if ~isempty(species_obj)
        species_obj(1).InitialAmount = 0;
        if verbose
            fprintf('  %-25s = 0\n', species_name);
        end
    end
end

if verbose
    fprintf('\nEarly microinvasive populations set.\n');
    fprintf('Ready for natural history evolution (early → diagnosis).\n');
    fprintf('=========================================\n');
end

end
