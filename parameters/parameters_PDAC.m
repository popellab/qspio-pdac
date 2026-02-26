%% Function to generate model parameters for PDAC (pancreatic ductal adenocarcinoma)
%
% Output: params -- object containing parameters

function params = parameters_PDAC

% Define Cell Dimension
params.cell.Value = 1;
params.cell.Units = 'cell';
params.cell.Notes = 'A unit cell for calculation';
% Avogadro's Number
params.N_avg.Value = 6.0221409e23;
params.N_avg.Units = 'molecule/mole';
params.N_avg.Notes = '(Avogadro 1811)';

%% Compartment Volume Parameters
% Central Compartment Volume
params.V_C.Value = 5;
params.V_C.Units = 'liter';
params.V_C.Notes = '(estimated)';
% Peripheral Compartment Volume
params.V_P.Value = 60;
params.V_P.Units = 'liter';
params.V_P.Notes = '(estimated)';
% Cancer-Free Tumour Volume
params.V_Tmin.Value = 1e-6;
params.V_Tmin.Units = 'milliliter';
params.V_Tmin.Notes = '(estimated)';
% Number of Lymph Nodes
params.nLNs.Value = 17;
params.nLNs.Units = 'dimensionless';
params.nLNs.Notes = '(estimated)';
% Lymph Node Diameter
params.D_LN.Value = 5;
params.D_LN.Units = 'millimeter';
params.D_LN.Notes = '(Schmidt 2007, PMID: 17724531)';
% Lymph Nodes Compartment Volume
params.V_LN.Value = [];
params.V_LN.Units = 'milliliter';
params.V_LN.Notes = ['Volume of lumped tumor-draining lymph nodes calculated based on number of LNs ' params.nLNs.Notes ' and average LN diameter ' params.D_LN.Notes];
params.V_LN.Factors = ["nLNs", "D_LN"];
params.V_LN.Equation = 'p(1)*4/3*pi*(p(2)/2)^3';
% Cancer Cell Diameter
params.D_cell.Value = 17;
params.D_cell.Units = 'micrometer';
params.D_cell.Notes = '(Abramczyk 2015, PMID: 25730442)';
% T Cell Diameter
params.D_Tcell.Value = 6.94;
params.D_Tcell.Units = 'micrometer';
params.D_Tcell.Notes = '(Chapman 1981, PMID: 6975780)';
% Volume of a Cancer Cell
params.vol_cell.Value = [];
params.vol_cell.Units = 'micrometer^3/cell';
params.vol_cell.Notes = ['Volume of a cancer cell calculated based on cancer cell diameter ' params.D_cell.Notes];
params.vol_cell.Factors = ["D_cell", "cell"];
params.vol_cell.Equation = '4/3*pi*(p(1)/2)^3/p(2)';
% Volume of a T cell
params.vol_Tcell.Value = [];
params.vol_Tcell.Units = 'micrometer^3/cell';
params.vol_Tcell.Notes = ['Volume of a T cell calculated based on the average T cell diameter ' params.D_Tcell.Notes];
params.vol_Tcell.Factors = ["D_Tcell", "cell"];
params.vol_Tcell.Equation = '4/3*pi*(p(1)/2)^3/p(2)';
% Dead Cell Clearance Rate
params.k_cell_clear.Value = 0.1;
params.k_cell_clear.Units = '1/day';
params.k_cell_clear.Notes = '(estimated)';
% Tumor Cell Volume Fraction
params.Ve_T.Value = 1;
params.Ve_T.Units = 'dimensionless';
params.Ve_T.Notes = '(Finley 2012, PMID: 22547351)';

%% Cancer Parameters
% Chemotherapy-sensitive cancer clone parameters
params.k_C1_growth.Value = 0.010;
params.k_C1_growth.Units = '1/day';
params.k_C1_growth.Notes = '(Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089)';
params.k_C1_death.Value = 0.003;
params.k_C1_death.Units = '1/day';
params.k_C1_death.Notes = '(Palsson 2013, PMID: 24074340)';

% Chemotherapy-resistant cancer clone parameters
params.k_C2_growth.Value = 0.010;
params.k_C2_growth.Units = '1/day';
params.k_C2_growth.Notes = '(Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089)';
params.k_C2_death.Value = 0.0001;
params.k_C2_death.Units = '1/day';
params.k_C2_death.Notes = '(Palsson 2013, PMID: 24074340)';
% Maximal Tumor Capacity
params.C_max.Value = 2.7e4;
params.C_max.Units = 'cell';
params.C_max.Notes = '(Desai 2006, PMID: 16489089)';
% Initial Tumour Diameter
params.initial_tumour_diameter.Value = 3.2; % 1 - 5 cm
params.initial_tumour_diameter.Units = 'centimeter';
params.initial_tumour_diameter.Notes = '(varied)';
% Cancer Cell Density
params.rho_cell.Value = 2.06e8; % 1.67e8 - 2.06e8
params.rho_cell.Units = 'cell/milliliter';
params.rho_cell.Notes = '(Del Monte 2009, PMID: 19176997; Barnes 2016 PMID: 26332194)';

%% Initial Conditions / Baseline Populations (Density-Based)
% These density-based IC priors are derived from observed baseline test statistics
% (PMID: 30185312). set_baseline_populations.m converts densities to absolute
% counts using tumor volume from initial_tumour_diameter.

% Cancer Cell Density at Baseline
params.C1_density_initial.Value = 376310;
params.C1_density_initial.Units = 'cell/millimeter^3';
params.C1_density_initial.Notes = 'Baseline cancer cell density (varied). From cancer_cell_density_baseline test statistic.';
% CD8+ T Cell Density at Baseline
params.CD8_density_initial.Value = 34831;
params.CD8_density_initial.Units = 'cell/millimeter^3';
params.CD8_density_initial.Notes = 'Baseline CD8+ TIL density (varied). From cd8_density_baseline test statistic (PMID: 30185312).';
% Treg Density at Baseline
params.Treg_density_initial.Value = 2416;
params.Treg_density_initial.Units = 'cell/millimeter^3';
params.Treg_density_initial.Notes = 'Baseline Treg density (varied). From treg_density_baseline test statistic (PMID: 30185312).';
% Th (CD4+ helper) Density at Baseline
params.Th_density_initial.Value = 8028;
params.Th_density_initial.Units = 'cell/millimeter^3';
params.Th_density_initial.Notes = 'Baseline CD4+ helper T cell density (varied). From th_density_baseline test statistic.';
% MDSC Density at Baseline
params.MDSC_density_initial.Value = 12789;
params.MDSC_density_initial.Units = 'cell/millimeter^3';
params.MDSC_density_initial.Notes = 'Baseline MDSC density (varied). From mdsc_density_baseline test statistic (PMID: 31061129).';
% TAM (total macrophage) Density at Baseline
params.TAM_density_initial.Value = 8747;
params.TAM_density_initial.Units = 'cell/millimeter^3';
params.TAM_density_initial.Notes = 'Baseline TAM density (varied). From tam_density_baseline test statistic. Split by m1_m2_ratio_initial.';
% NK Cell Density at Baseline
params.NK_density_initial.Value = 5000;
params.NK_density_initial.Units = 'cell/millimeter^3';
params.NK_density_initial.Notes = 'Baseline NK cell density (varied). NK cells are sparse in PDAC (~5-15% of TILs, Lim 2017 PMID: 28424325).';
% M1/M2 Macrophage Ratio at Baseline
params.m1_m2_ratio_initial.Value = 0.756;
params.m1_m2_ratio_initial.Units = 'dimensionless';
params.m1_m2_ratio_initial.Notes = 'Baseline M1/M2 ratio (varied). From m1_m2_ratio_baseline test statistic. Used to split TAM density.';
% CAF Subtype Densities at Baseline (split from aPSC_density_initial = 242121)
% Approximate split: myCAF ~60%, iCAF ~35%, apCAF ~5% based on scRNA-seq (Elyada 2019)
params.iCAF_density_initial.Value = 84742;
params.iCAF_density_initial.Units = 'cell/millimeter^3';
params.iCAF_density_initial.Notes = 'Baseline iCAF density (varied). ~35% of total CAF density (Elyada 2019 PMID: 31197017).';

params.myCAF_density_initial.Value = 145273;
params.myCAF_density_initial.Units = 'cell/millimeter^3';
params.myCAF_density_initial.Notes = 'Baseline myCAF density (varied). ~60% of total CAF density (Elyada 2019 PMID: 31197017).';

params.apCAF_density_initial.Value = 12106;
params.apCAF_density_initial.Units = 'cell/millimeter^3';
params.apCAF_density_initial.Notes = 'Baseline apCAF density (varied). ~5% of total CAF density (Elyada 2019 PMID: 31197017).';
% Quiescent PSC Density at Baseline
params.qPSC_density_initial.Value = 69575;
params.qPSC_density_initial.Units = 'cell/millimeter^3';
params.qPSC_density_initial.Notes = 'Baseline qPSC density (varied). Derived from aPSC/qPSC ratio = 3.48 (PMID: 24651015).';
% APC (total dendritic cell) Density at Baseline
params.APC_density_initial.Value = 2711;
params.APC_density_initial.Units = 'cell/millimeter^3';
params.APC_density_initial.Notes = 'Baseline total APC density (varied). From apc_density_baseline test statistic.';
% APC Maturation Ratio at Baseline
params.apc_maturation_ratio_initial.Value = 0.33;
params.apc_maturation_ratio_initial.Units = 'dimensionless';
params.apc_maturation_ratio_initial.Notes = 'Fraction of mature APC (varied). From apc_maturation_ratio_baseline. Used to split APC density.';
% ECM Volume Fraction at Baseline
params.ECM_fraction_initial.Value = 0.222;
params.ECM_fraction_initial.Units = 'dimensionless';
params.ECM_fraction_initial.Notes = 'Baseline ECM volume fraction (varied). From ecm_density_baseline test statistic (PMID: 22810696).';
% CCL2 Concentration at Baseline
params.CCL2_conc_initial.Value = 21.17;
params.CCL2_conc_initial.Units = 'nanomolarity';
params.CCL2_conc_initial.Notes = 'Baseline CCL2 concentration (varied). Derived from ccl2_concentration_baseline (184155 pg/mL, MW=8700 Da).';
% TGF-beta Concentration at Baseline
params.TGFb_conc_initial.Value = 0.083;
params.TGFb_conc_initial.Units = 'nanomolarity';
params.TGFb_conc_initial.Notes = 'Baseline TGF-beta concentration (varied). Derived from tgfb_concentration_baseline (2083 pg/mL, MW=25000 Da).';
% VEGF (angiogenic factor) Concentration at Baseline
params.VEGF_conc_initial.Value = 150829;
params.VEGF_conc_initial.Units = 'picogram/milliliter';
params.VEGF_conc_initial.Notes = 'Baseline VEGF concentration (varied). From angiogenic_factor_baseline test statistic.';

%% T Cell Parameters
% Tumor-specific T cell clone number (TMB)
params.n_clones_tum.Value = 120;
params.n_clones_tum.Units = 'dimensionless';
params.n_clones_tum.Notes = '(Morisaki 2021 PMID: 34193879; Narang 2019, PMID: 30832597)';
% Self-antigen-specific T cell clone number
params.n_clones_slf.Value = 100;
params.n_clones_slf.Units = 'dimensionless';
params.n_clones_slf.Notes = '(estimated)';
% Maximum Rate of CD8+ T Cell Activation by mAPCs
params.k_nCD8_act.Value = 23;
params.k_nCD8_act.Units = '1/day';
params.k_nCD8_act.Notes = '(De Boer and Perelson 1995, PMID: 7475092; Robertson-Tessi 2012, PMID: 22051568)';
% Maximum Rate of CD4+ Treg Activation by APCs
params.k_nCD4_act.Value = 5;
params.k_nCD4_act.Units = '1/day';
params.k_nCD4_act.Notes = '(De Boer and Perelson 1995, PMID: 7475092; Robertson-Tessi 2012, PMID: 22051568)';
% Rate of CD8+ T Cell Proliferation
params.k_CD8_pro.Value = 1.0;
params.k_CD8_pro.Units = '1/day';
params.k_CD8_pro.Notes = '(Marchingo 2014, PMID: 25430770)';
% Rate of CD4+ T Cell Proliferation
params.k_CD4_pro.Value = 1.0;
params.k_CD4_pro.Units = '1/day';
params.k_CD4_pro.Notes = '(Marchingo 2014, PMID: 25430770)';
% Rate of CD8 T Cell Decay
params.k_CD8_death.Value = 0.1;
params.k_CD8_death.Units = '1/day';
params.k_CD8_death.Notes = '(De Boer and Perelson 1995, PMID: 7475092)';

% === Mechanistic T Cell Activation Parameters ===
% Rate of naive T cell activation per mature APC
params.k_T_activation_per_APC.Value = 5e-7;  % Calibrated: 5× from baseline (1e-7)
params.k_T_activation_per_APC.Units = '1/(day*cell)';
params.k_T_activation_per_APC.Notes = 'Rate of naive T cell activation per mature APC in lymph node (encounter frequency × activation probability). Calibrated for PDAC (5× increase from baseline for enhanced activation efficiency)';
params.k_T_activation_per_APC.derivedFrom = 'Miller et al. 2004 (PMID: 15240696) - T cell scanning rate ~500-5000 APCs/hour';
% Clonal expansion burst size (= fold expansion per activated naive T cell)
% LITERATURE MAPPING: Studies report "X-fold expansion" or "Y doublings" (fold = 2^Y)
% This parameter IS the fold expansion: 1 naive T cell → n_T_expansion_burst effector cells
% Example: 10 doublings = 2^10 = 1024-fold ≈ n_T_expansion_burst of 1000
% Typical range for viral/tumor antigens: 100-10,000 fold (7-14 doublings)
params.n_T_expansion_burst.Value = 800;  % ~10 doublings (2^10 ≈ 1000)
params.n_T_expansion_burst.Units = 'dimensionless';
params.n_T_expansion_burst.Notes = 'Fold expansion: effector cells produced per activated naive T cell. 800 = ~9-10 doublings.';
params.n_T_expansion_burst.derivedFrom = 'Marzo 2005 (PMID: 15746364); Kaech 2001 (PMID: 11357157) - range 100-1000 for tumor antigens';

% === Mechanistic Tumor Killing Parameters ===
% T cell motility in tumor (baseline measurement)
params.v_T_motility.Value = 10;
params.v_T_motility.Units = 'micrometer/minute';
params.v_T_motility.Notes = 'Baseline T cell motility speed in tumor tissue (from intravital microscopy)';
params.v_T_motility.derivedFrom = 'Boissonnas et al. 2007 (PMID: 17220890) - range 5-15 μm/min';
% Volume searched by one T cell per day
params.v_T_search_volume.Value = 1e-5;  % Calibrated: 10× from baseline (1e-6)
params.v_T_search_volume.Units = 'millimeter^3/day';
params.v_T_search_volume.Notes = 'Volume of tumor tissue searched by one T cell per day (derived from motility and persistence time). Calibrated for PDAC (10× increase for enhanced search efficiency - accounting for chemokine-guided migration)';
params.v_T_search_volume.derivedFrom = 'Boissonnas et al. 2007 (PMID: 17220890) - T cell motility ~10 μm/min';
% Kill probability per contact
params.p_T_kill_per_contact.Value = 0.45;  % Calibrated: 1.5× from baseline (0.3)
params.p_T_kill_per_contact.Units = 'dimensionless';
params.p_T_kill_per_contact.Notes = 'Probability of tumor cell death when contacted by cytotoxic T cell (from in vitro killing assays). Calibrated for PDAC (upper range for effective killing)';
params.p_T_kill_per_contact.derivedFrom = 'Ritter et al. 2015 (PMID: 26567510) - range 0.1-0.5';

% Rate of CD4 T Cell Decay
params.k_CD4_death.Value = 0.1;
params.k_CD4_death.Units = '1/day';
params.k_CD4_death.Notes = '(De Boer and Perelson 1995, PMID: 7475092)';
% Activated CD8 Rate of Transmigration
params.k_CD8_mig.Value = 5.8e-12;
params.k_CD8_mig.Units = '1/minute/cell';
params.k_CD8_mig.Notes = '(Zhu 1996, PMID: 8706023)';
% Activated CD4 Rate of Transmigration
params.k_CD4_mig.Value = 5.8e-12;
params.k_CD4_mig.Units = '1/minute/cell';
params.k_CD4_mig.Notes = '(Zhu 1996, PMID: 8706023)';
% T cell Adhesion Density
params.rho_adh.Value = 5e8; % 5e8-1e9
params.rho_adh.Units = 'cell/centimeter^3';
params.rho_adh.Notes = '(Zhu 1996, PMID: 8706023)';
% Peripheral Vascular Volume Fractions
params.gamma_P.Value = 0.014;
params.gamma_P.Units = 'dimensionless';
params.gamma_P.Notes = '(Finley 2012, PMID: 22547351)';
% Tumour Vascular Volume Fractions
params.gamma_T.Value = 0.02;
params.gamma_T.Units = 'dimensionless';
params.gamma_T.Notes = '(Finley 2012, PMID: 22547351; Stamatelos 2014, PMID: 24342178)';
% Activated CD8+ T Cell Transport C->P
params.q_CD8_P_in.Value = [];
params.q_CD8_P_in.Units = '1/minute';
params.q_CD8_P_in.Notes = ['calculated based on T cell transmigration rate ' params.k_CD8_mig.Notes ' and T cell adhesion density ' params.rho_adh.Notes];
params.q_CD8_P_in.Factors = ["k_CD8_mig", "rho_adh", "gamma_P", "V_P"];
params.q_CD8_P_in.Equation = 'p(1)*p(2)*p(3)*p(4)';
% Activated CD4+ T Cell Transport C->P
params.q_CD4_P_in.Value = [];
params.q_CD4_P_in.Units = '1/minute';
params.q_CD4_P_in.Notes = ['calculated based on T cell transmigration rate ' params.k_CD4_mig.Notes ' and T cell adhesion density ' params.rho_adh.Notes];
params.q_CD4_P_in.Factors = ["k_CD4_mig", "rho_adh", "gamma_P", "V_P"];
params.q_CD4_P_in.Equation = 'p(1)*p(2)*p(3)*p(4)';
% Activated CD8+ T Cell Transport C->T
params.q_CD8_T_in.Value = [];
params.q_CD8_T_in.Units = '1/(centimeter^3*minute)';
params.q_CD8_T_in.Notes = ['calculated based on T cell transmigration rate ' params.k_CD8_mig.Notes ' and T cell adhesion density ' params.rho_adh.Notes];
params.q_CD8_T_in.Factors = ["k_CD8_mig", "rho_adh", "gamma_T"];
params.q_CD8_T_in.Equation = 'p(1)*p(2)*p(3)';
% Activated CD4+ T Cell Transport C->T
params.q_CD4_T_in.Value = [];
params.q_CD4_T_in.Units = '1/(centimeter^3*minute)';
params.q_CD4_T_in.Notes = ['calculated based on T cell transmigration rate ' params.k_CD4_mig.Notes ' and T cell adhesion density ' params.rho_adh.Notes];
params.q_CD4_T_in.Factors = ["k_CD4_mig", "rho_adh", "gamma_T"];
params.q_CD4_T_in.Equation = 'p(1)*p(2)*p(3)';
% Activated CD8+ T Cell Transport P->C
params.q_CD8_P_out.Value = 24;
params.q_CD8_P_out.Units = '1/day';
params.q_CD8_P_out.Notes = '(De Boer and Perelson 1995, PMID: 7475092)';
% Activated CD4+ T Cell Transport P->C
params.q_CD4_P_out.Value = 24;
params.q_CD4_P_out.Units = '1/day';
params.q_CD4_P_out.Notes = '(De Boer and Perelson 1995, PMID: 7475092)';
% Activated CD8+ T Cell Transport LN->C
params.q_CD8_LN_out.Value = 24.0;
params.q_CD8_LN_out.Units = '1/day';
params.q_CD8_LN_out.Notes = '(De Boer and Perelson 1995, PMID: 7475092)';
% Activated CD4+ T Cell Transport LN->C
params.q_CD4_LN_out.Value = 24.0;
params.q_CD4_LN_out.Units = '1/day';
params.q_CD4_LN_out.Notes = '(De Boer and Perelson 1995, PMID: 7475092)';
% Death Rate Due to T Cells
params.k_C_Tcell.Value = 2.2;
params.k_C_Tcell.Units = '1/day';
params.k_C_Tcell.Notes = '(Robertson-Tessi 2012, PMID: 22051568)';
% Rate of T Cell Exhaustion by Cancer Cells
params.k_Tcell.Value = 0.1;
params.k_Tcell.Units = '1/day';
params.k_Tcell.Notes = '(estimated)';
% Rate of Treg-mediated CD8 T cell exhaustion (CD8 -> CD8_exh transition)
params.k_Treg.Value = 0.1;
params.k_Treg.Units = '1/day';
params.k_Treg.Notes = 'Maximal rate of Treg-mediated CD8 exhaustion under saturating IL-10 and Treg:CD8 ratio';
% Baseline exhaustion rate from chronic antigen exposure
params.k_CD8_basal_exh.Value = 0.05;
params.k_CD8_basal_exh.Units = '1/day';
params.k_CD8_basal_exh.Notes = 'Baseline T cell exhaustion rate from chronic TCR stimulation (estimated, lower than death rate)';
params.k_CD8_basal_exh.derivedFrom = {'estimated'};
% Cancer cell number for half-maximal exhaustion induction
params.K_C_exh.Value = 1e6;
params.K_C_exh.Units = 'cell';
params.K_C_exh.Notes = 'Cancer cell threshold for half-maximal exhaustion induction (estimated)';
params.K_C_exh.derivedFrom = {'estimated'};

% Exhausted CD8 T cell death rate (prevents indefinite accumulation)
params.k_CD8_exh_death.Value = 0.15;
params.k_CD8_exh_death.Units = '1/day';
params.k_CD8_exh_death.Notes = 'Death rate of exhausted CD8 T cells (estimated ~1.5x functional T cell death rate)';
params.k_CD8_exh_death.derivedFrom = {'estimated'};

%% IL2 Parameters
% Degradation Rate
params.k_IL2_deg.Value = 0.2;
params.k_IL2_deg.Units = '1/minute';
params.k_IL2_deg.Notes = '(Lotze 1985, PMID: 3871099)';
% Maximum Consumption Rate by T Cells
params.k_IL2_cons.Value = 6.0e-6;
params.k_IL2_cons.Units = 'nanomole/cell/hour';
params.k_IL2_cons.Notes = '(Lotze 1985, PMID: 3871099)';
% Secretion Rate from Activated T Cells
params.k_IL2_sec.Value = 3.0e-5;
params.k_IL2_sec.Units = 'nanomole/cell/hour';
params.k_IL2_sec.Notes = '(Han 2012, PMID: 22160692; Thurley 2015, PMID: 25923703; Liu 2001)';
% IL2 Concentration for Half-Maximal T Cell Proliferation
params.IL2_50.Value = 0.32;
params.IL2_50.Units = 'nanomolarity';
params.IL2_50.Notes = '(Marchingo 2014, PMID: 25430770)';
% IL2 Concentration for Half-Maximal Treg Proliferation
params.IL2_50_Treg.Value = 0.32; % 0.0032
params.IL2_50_Treg.Units = 'nanomolarity';
params.IL2_50_Treg.Notes = '(Wang and Smith 1987, PMID: 3116143)';
% Baseline Number of Activated T Cell Generations
params.N0.Value = 2;
params.N0.Units = 'dimensionless';
params.N0.Notes = '(Marchingo 2014, PMID: 25430770)';
% Baseline Number of Activated T Cell Generations for co-stimulation
params.N_costim.Value = 3;
params.N_costim.Units = 'dimensionless';
params.N_costim.Notes = '(Marchingo 2014, PMID: 25430770)';
% Additional Number of Activated CD8+ T Cell Generations Due to IL2
params.N_IL2_CD8.Value = 11;
params.N_IL2_CD8.Units = 'dimensionless';
params.N_IL2_CD8.Notes = '(Marchingo 2014, PMID: 25430770)';
% Additional Number of Activated CD4+ T Cell Generations Due to IL2
params.N_IL2_CD4.Value = 8.5;
params.N_IL2_CD4.Units = 'dimensionless';
params.N_IL2_CD4.Notes = '(Marchingo 2014, PMID: 25430770)';

%% Naive T Cell Parameters
% Naive CD8+ T Cell Density in Blood
params.rho_nCD8.Value = 5.05e5; % 505.0, 410.5–825.4 cells/uL
params.rho_nCD8.Units = 'cell/milliliter';
params.rho_nCD8.Notes = '(Autissier 2010, PMID: 20099249)';
% Naive CD4+ T Cell Density in Blood
params.rho_nCD4.Value = 8.6e5; % 860.7, 520.8–1173.2 cells/uL
params.rho_nCD4.Units = 'cell/milliliter';
params.rho_nCD4.Notes = '(Autissier 2010, PMID: 20099249)';
% Number of Naive CD8+ T Cell in Blood
params.nCD8_C.Value = [];
params.nCD8_C.Units = 'cell';
params.nCD8_C.Notes = '';
params.nCD8_C.Factors = ["rho_nCD8", "V_C"];
params.nCD8_C.Equation = 'p(1)*p(2)';
% Number of Naive CD4+ T Cell in Blood
params.nCD4_C.Value = [];
params.nCD4_C.Units = 'cell';
params.nCD4_C.Notes = '';
params.nCD4_C.Factors = ["rho_nCD4", "V_C"];
params.nCD4_C.Equation = 'p(1)*p(2)';
% Number of Naive CD8+ T Cell in Peripheral
params.nCD8_P.Value = [];
params.nCD8_P.Units = 'cell';
params.nCD8_P.Notes = ' estimated assuming a 50x T cell number in peripheral compartment (Braber 2012, PMID: 22365666)';
params.nCD8_P.Factors = ["nCD8_C"];
params.nCD8_P.Equation = 'p(1)*50';
% Number of Naive CD4+ T Cell in Peripheral
params.nCD4_P.Value = [];
params.nCD4_P.Units = 'cell';
params.nCD4_P.Notes = ' estimated assuming a 50x T cell number in peripheral compartment (Braber 2012, PMID: 22365666)';
params.nCD4_P.Factors = ["nCD4_C"];
params.nCD4_P.Equation = 'p(1)*50';
% Number of Naive CD8+ T Cell in Lymph Nodes
params.nCD8_LN.Value = [];
params.nCD8_LN.Units = 'cell';
params.nCD8_LN.Notes = ' calculated based on the steady-state naive T cell level in healthy individuals (Autissier 2010, PMID: 20099249)';
params.nCD8_LN.Factors = ["nCD8_C"];
params.nCD8_LN.Equation = 'p(1)*0.05';
% Number of Naive CD4+ T Cell in Lymph Nodes
params.nCD4_LN.Value = [];
params.nCD4_LN.Units = 'cell';
params.nCD4_LN.Notes = ' calculated based on the steady-state naive T cell level in healthy individuals (Autissier 2010, PMID: 20099249)';
params.nCD4_LN.Factors = ["nCD4_C"];
params.nCD4_LN.Equation = 'p(1)*0.042';

% Naive CD8+ T Cell Diversity
params.nCD8_div.Value = 1.11e6;
params.nCD8_div.Units = 'dimensionless';
params.nCD8_div.Notes = '(Robins 2009, PMID: 19706884)';
% Naive CD4+ T Cell Diversity
params.nCD4_div.Value = 1.16e6;
params.nCD4_div.Units = 'dimensionless';
params.nCD4_div.Notes = '(Robins 2009, PMID: 19706884)';
% Naive T Rate of Transmigration
params.k_nT_mig.Value = 4.2e-13;
params.k_nT_mig.Units = '1/minute/cell';
params.k_nT_mig.Notes = '(Zhu 1996, PMID: 8706023)';
% Naive T cell density for half-maximal peripheral proliferation
params.K_nT_pro.Value = 1e9;
params.K_nT_pro.Units = 'cell';
params.K_nT_pro.Notes = '(Braber 2012, PMID: 22365666)';
% Rate of naive T cell death
params.k_nT_death.Value = 0.002;
params.k_nT_death.Units = '1/day';
params.k_nT_death.Notes = '(Braber 2012, PMID: 22365666)';
% Thymic output of naive CD4+ T Cells into the blood
params.Q_nCD4_thym.Value = 1e6; % adjusted for PDAC demographic (age 60+, thymic involution)
params.Q_nCD4_thym.Units = 'cell/day';
params.Q_nCD4_thym.Notes = '(Bains 2009, PMID: 19179300; Yeh 2017, PMID: 28912973)';
% Thymic output of naive CD8+ T Cells into the blood
params.Q_nCD8_thym.Value = 3e6;
params.Q_nCD8_thym.Units = 'cell/day';
params.Q_nCD8_thym.Notes = '(Bains 2009, PMID: 19179300; Ye 2002, PMID: 11994448)';
% Rate of naive CD4+ T Cell proliferation
params.k_nCD4_pro.Value = 3.2e8;
params.k_nCD4_pro.Units = 'cell/day';
params.k_nCD4_pro.Notes = '(Braber 2012, PMID: 22365666)';
% Rate of naive CD8+ T Cell proliferation
params.k_nCD8_pro.Value = 3.2e8;
params.k_nCD8_pro.Units = 'cell/day';
params.k_nCD8_pro.Notes = '(Braber 2012, PMID: 22365666)';
% Naive CD8+ T Cell Transport C->P
params.q_nCD8_P_in.Value = [];
params.q_nCD8_P_in.Units = '1/minute';
params.q_nCD8_P_in.Notes = ['calculated based on T cell transmigration rate ' params.k_nT_mig.Notes ' and T cell adhesion density ' params.rho_adh.Notes];
params.q_nCD8_P_in.Factors = ["k_nT_mig", "rho_adh", "gamma_P", "V_P"];
params.q_nCD8_P_in.Equation = 'p(1)*p(2)*p(3)*p(4)';
% Naive CD4+ T Cell Transport C->P
params.q_nCD4_P_in.Value = [];
params.q_nCD4_P_in.Units = '1/minute';
params.q_nCD4_P_in.Notes = ['calculated based on T cell transmigration rate ' params.k_nT_mig.Notes ' and T cell adhesion density ' params.rho_adh.Notes];
params.q_nCD4_P_in.Factors = ["k_nT_mig", "rho_adh", "gamma_P", "V_P"];
params.q_nCD4_P_in.Equation = 'p(1)*p(2)*p(3)*p(4)';
% Naive CD8+ T Cell Transport C->T
params.q_nCD8_T_in.Value = [];
params.q_nCD8_T_in.Units = '1/(centimeter^3*minute)';
params.q_nCD8_T_in.Notes = ['calculated based on T cell transmigration rate ' params.k_nT_mig.Notes ' and T cell adhesion density ' params.rho_adh.Notes];
params.q_nCD8_T_in.Factors = ["k_nT_mig", "rho_adh", "gamma_T"];
params.q_nCD8_T_in.Equation = 'p(1)*p(2)*p(3)';
% Naive CD4+ T Cell Transport C->T
params.q_nCD4_T_in.Value = [];
params.q_nCD4_T_in.Units = '1/(centimeter^3*minute)';
params.q_nCD4_T_in.Notes = ['calculated based on T cell transmigration rate ' params.k_nT_mig.Notes ' and T cell adhesion density ' params.rho_adh.Notes];
params.q_nCD4_T_in.Factors = ["k_nT_mig", "rho_adh", "gamma_T"];
params.q_nCD4_T_in.Equation = 'p(1)*p(2)*p(3)';
% Naive CD8+ T Cell Transport P->C
params.q_nCD8_P_out.Value = 5.1;
params.q_nCD8_P_out.Units = '1/day';
params.q_nCD8_P_out.Notes = ' calculated based on steady-state naive T cell density in healthy individuals (Autissier 2010, PMID: 20099249)';
% Naive CD4+ T Cell Transport P->C
params.q_nCD4_P_out.Value = 5.1;
params.q_nCD4_P_out.Units = '1/day';
params.q_nCD4_P_out.Notes = ' calculated based on steady-state naive T cell density in healthy individuals (Autissier 2010, PMID: 20099249)';
% Naive CD8+ T Cell Lymph Node Exit Rate
params.q_nCD8_LN_out.Value = 1.8;
params.q_nCD8_LN_out.Units = '1/day';
params.q_nCD8_LN_out.Notes = '(Mandl 2012, PMID: 23071319)';
% Naive CD4+ T Cell Lymph Node Exit Rate
params.q_nCD4_LN_out.Value = 2.88;
params.q_nCD4_LN_out.Units = '1/day';
params.q_nCD4_LN_out.Notes = '(Mandl 2012, PMID: 23071319)';
% Naive CD8+ T Cell Lymph Node Entry Rate
params.q_nCD8_LN_in.Value = 0.076;
params.q_nCD8_LN_in.Units = '1/day';
params.q_nCD8_LN_in.Notes = ' calculated based on the steady-state naive T cell level in healthy individuals (Autissier 2010, PMID: 20099249)';
% Naive CD4+ T Cell Lymph Node Entry Rate
params.q_nCD4_LN_in.Value = 0.1;
params.q_nCD4_LN_in.Units = '1/day';
params.q_nCD4_LN_in.Notes = ' calculated based on the steady-state naive T cell level in healthy individuals (Autissier 2010, PMID: 20099249)';


%% APC Module Parameters
% DC subtype fraction (cDC1 = cross-presenting BATF3+; cDC2 = MHC-II presenting IRF4+)
params.f_cDC1.Value = 0.2;
params.f_cDC1.Units = 'dimensionless';
params.f_cDC1.Notes = 'cDC1/(cDC1+cDC2) fraction (Hegde 2020, PMID: 31932165; Broz 2014, PMID: 25417636)';
params.f_cDC1.derivedFrom = {};
% Rate of cDC1 Maturation (BATF3+ cross-presenting DCs)
params.k_APC_mat_cDC1.Value = 2.0;
params.k_APC_mat_cDC1.Units = '1/day';
params.k_APC_mat_cDC1.Notes = 'cDC1 maturation rate; slightly higher than cDC2 (BATF3 program, Spranger 2017, PMID: 28983061)';
params.k_APC_mat_cDC1.derivedFrom = {};
% Rate of cDC2 Maturation (IRF4+ MHC-II presenting DCs)
params.k_APC_mat_cDC2.Value = 1.5;
params.k_APC_mat_cDC2.Units = '1/day';
params.k_APC_mat_cDC2.Notes = 'cDC2 maturation rate; same as prior generic rate (Chen 2014, PMID: 25184733)';
params.k_APC_mat_cDC2.derivedFrom = {};
% NK-XCL1-cDC1 recruitment axis parameters
params.k_XCL1_NK.Value = 5e-12;
params.k_XCL1_NK.Units = 'nanomole/cell/day';
params.k_XCL1_NK.Notes = 'XCL1 secretion rate by NK cells (Bottcher 2018, PMID: 30185328)';
params.k_XCL1_NK.derivedFrom = {};
params.k_XCL1_deg.Value = 2.0;
params.k_XCL1_deg.Units = '1/day';
params.k_XCL1_deg.Notes = 'XCL1 degradation rate (~8h half-life, estimated from chemokine biology)';
params.k_XCL1_deg.derivedFrom = {};
params.XCL1_50_cDC1.Value = 0.1;
params.XCL1_50_cDC1.Units = 'nanomolarity';
params.XCL1_50_cDC1.Notes = 'XCL1 EC50 for cDC1 recruitment (estimated, Bottcher 2018)';
params.XCL1_50_cDC1.derivedFrom = {};
% Rate of APC Migration
params.k_APC_mig.Value = 4.0;
params.k_APC_mig.Units = '1/day';
params.k_APC_mig.Notes = '(Russo Halin 2016, PMID: 26876174)';
% Rate of APC Death
params.k_APC_death.Value = 0.15;
params.k_APC_death.Units = '1/day';
params.k_APC_death.Notes = '(Marino and Kirschner 2004, PMID: 15038983)';
% Rate of mAPC Death
params.k_mAPC_death.Value = 0.3;
params.k_mAPC_death.Units = '1/day';
params.k_mAPC_death.Notes = '(Marino and Kirschner 2004, PMID: 15038983)';
% APC Density in Tumour
params.APC0_T.Value = 2.7e6;
params.APC0_T.Units = 'cell/milliliter';
params.APC0_T.Notes = '(Lavin 2017, PMID: 28475900)';
% APC Density in LN
params.APC0_LN.Value = 1.2e6;
params.APC0_LN.Units = 'cell/milliliter';
params.APC0_LN.Notes = '(Catron 2004, PMID: 15357945)';
% Half-maximal tumor death rate for DAMP-mediated APC maturation
% At baseline: ~1e6 cells * 0.01/day death rate = 1e4 cells/day
% DAMP_50 set to baseline death rate so DAMPs provide moderate signal at steady state
params.DAMP_50.Value = 1e4;
params.DAMP_50.Units = 'cell/day';
params.DAMP_50.Notes = 'Estimated from baseline PDAC tumor death rate';
params.DAMP_50.derivedFrom = {};
% Half-maximal TGFb for inhibition of APC maturation
% Same sensitivity as macrophage polarization (TGFb_50 = 0.07 nM)
params.TGFb_50_APC.Value = 0.07;
params.TGFb_50_APC.Units = 'nanomolarity';
params.TGFb_50_APC.Notes = 'Estimated; DCs sensitive to TGFb-mediated suppression (Batlle & Massague 2019, PMID: 30580966)';
params.TGFb_50_APC.derivedFrom = {};
% Maximum Number of T Cells an APC can Interact with
params.n_sites_APC.Value = 10;
params.n_sites_APC.Units = 'dimensionless';
params.n_sites_APC.Notes = '(De Boer and Perelson 1995, PMID: 7475092)';

% Antigen Module Parameters
% Number of MHC Molecule Types
params.N_MHC.Value = 1;
params.N_MHC.Units = 'dimensionless';
params.N_MHC.Notes = '';
% Total Amount of MHC
params.n_MHC_T.Value = 2e6;
params.n_MHC_T.Units = 'molecule';
params.n_MHC_T.Notes = '(Chen 2014, PMID: 25184733)';
% Total Amount of MHC per Area
params.MHC_T.Value = [];
params.MHC_T.Units = 'molecule';
params.MHC_T.Notes = ['calculated based on the total amount of MHC ' params.n_MHC_T.Notes ...
                    ' and the total surface area'];
params.MHC_T.Factors = ["n_MHC_T", "A_endo", "N_endo", "A_s"];
params.MHC_T.Equation = 'p(1)/(p(2)*p(3) + p(4))';
% Rate of MHC Internalization
params.kin.Value = 14.4;
params.kin.Units = '1/day';
params.kin.Notes = '(Chen 2014, PMID: 25184733)';
% Rate of MHC Externalization
params.kout.Value = 28.8;
params.kout.Units = '1/day';
params.kout.Notes = '(Chen 2014, PMID: 25184733)';
% Number of Endosomal Vesicles per Cell
params.N_endo.Value = 10;
params.N_endo.Units = 'dimensionless';
params.N_endo.Notes = '(Agrawal and Linderman 1996, PMID: 8944895)';
% Endosomal Volume
params.V_endo.Value = 4.0e-17;
params.V_endo.Units = 'liter';
params.V_endo.Notes = '(Agrawal and Linderman 1996, PMID: 8944895)';
% Endosomal Surface Area
params.A_endo.Value = 1.5;
params.A_endo.Units = 'micrometer^2';
params.A_endo.Notes = '(Agrawal and Linderman 1996, PMID: 8944895)';
% Endosomal Surface Area
params.A_s.Value = 900.0;
params.A_s.Units = 'micrometer^2';
params.A_s.Notes = '(Agrawal and Linderman 1996, PMID: 8944895)';
% Endosomal Volume
params.V_e.Value = [];
params.V_e.Units = 'liter';
params.V_e.Notes = ['calculated based on the volume of a single endosome ' params.V_endo.Notes ...
                        ' and the number of endosomes per cell ' params.N_endo.Notes];
params.V_e.Factors = ["V_endo", "N_endo"];
params.V_e.Equation = 'p(1)*p(2)';
% Endosomal Surface Area
params.A_e.Value = [];
params.A_e.Units = 'micrometer^2';
params.A_e.Notes = ['calculated based on the surface area of a single endosome ' params.A_endo.Notes ...
                        ' and the number of endosomes per cell ' params.N_endo.Notes];
params.A_e.Factors = ["A_endo", "N_endo"];
params.A_e.Equation = 'p(1)*p(2)';
% Surface Area of T Cells
params.A_Tcell.Value = [];
params.A_Tcell.Units = 'micrometer^2';
params.A_Tcell.Notes = ['calculated based on the average T cell diameter ' params.D_Tcell.Notes];
params.A_Tcell.Factors = ["D_Tcell"];
params.A_Tcell.Equation = '4*pi*(p(1)/2)^2';
% Surface Area of Cancer Cells
params.A_cell.Value = [];
params.A_cell.Units = 'micrometer^2';
params.A_cell.Notes = ['calculated based on the average cancer cell diameter ' params.D_cell.Notes];
params.A_cell.Factors = ["D_cell"];
params.A_cell.Equation = '4*pi*(p(1)/2)^2';
% Surface Area of APC Cells
params.A_APC.Value = 900.0;
params.A_APC.Units = 'micrometer^2';
params.A_APC.Notes = '(Agrawal and Linderman 1996, PMID: 8944895)';
% Rate of Antigen Uptake
params.k_up.Value = 14.4;
params.k_up.Units = '1/day/cell';
params.k_up.Notes = '(Chen 2014, PMID: 25184733)';
% Rate of Extracellular Antigen Degradation
params.k_xP_deg.Value = 2.0;
params.k_xP_deg.Units = '1/day';
params.k_xP_deg.Notes = '(Palsson 2013, PMID: 24074340)';
% Rate of Endosomal Antigen Degradation
params.k_P_deg.Value = 17.28;
params.k_P_deg.Units = '1/day';
params.k_P_deg.Notes = '(Chen 2014, PMID: 25184733)';
% Rate of Endosomal Epitope Degradation
params.k_p_deg.Value = 144.0;
params.k_p_deg.Units = '1/day';
params.k_p_deg.Notes = '(Chen 2014, PMID: 25184733)';
% Rate of Antigen Binding
params.k_on.Value = 1.44e5;
params.k_on.Units = '1/day/molarity';
params.k_on.Notes = '(Agrawal and Linderman 1996, PMID: 8944895)';
% Number of Epitope Molecules for Half-Maximal T Cell Activation
params.N_p_50.Value = 1e-3;
params.N_p_50.Units = 'molecule';
params.N_p_50.Notes = '(Kimachi 1997, PMID: 9464819)';
% TCR-pMHC Concentration for Half-Maximal T Cell Activation
params.p_50.Value = [];
params.p_50.Units = 'molecule/micrometer^2';
params.p_50.Notes = ['calculated based on the number of molecules for half-maximal T cell activation '...
                         params.N_p_50.Notes ' and synapse surface area'];
params.p_50.Factors = ["N_p_50","A_syn"];
params.p_50.Equation = 'p(1)/p(2)';

% TCR signal - kinetic proofreading with limited signaling
% Number of TCR molecules on naive T cells
params.TCR_tot_abs.Value = 15708;
params.TCR_tot_abs.Units = 'molecule';
params.TCR_tot_abs.Notes = '(Lever 2014, PMID: 25145757)';
% TCR molecules density on naive T cells
params.TCR_tot.Value = [];
params.TCR_tot.Units = 'molecule/micrometer^2';
params.TCR_tot.Notes = ['calculated based on the number of molecules for TCR '...
                         params.TCR_tot_abs.Notes ' and T cell surface area'];
params.TCR_tot.Factors = ["TCR_tot_abs","A_Tcell"];
params.TCR_tot.Equation = 'p(1)/p(2)';

% Rate of modification of TCRs
params.k_TCR_p.Value = 1;
params.k_TCR_p.Units = '1/second';
params.k_TCR_p.Notes = '(Lever 2014, PMID: 25145757)';
% Unbinding rate of ag/MHC to TCR
params.k_TCR_off.Value = 1;
params.k_TCR_off.Units = '1/second';
params.k_TCR_off.Notes = '(Lever 2014, PMID: 25145757)';
% binding rate of ag/MHC to TCR
params.k_TCR_on.Value = 1e-0; %3.1831e-5;
params.k_TCR_on.Units = '1/(second*molecule/micrometer^2)';
params.k_TCR_on.Notes = '(Lever 2014, PMID: 25145757)';
% Rate of modification of TCR that leads to non-signaling
params.phi_TCR.Value = 0.09;
params.phi_TCR.Units = '1/second';
params.phi_TCR.Notes = '(Lever 2014, PMID: 25145757)';
% Number of intermediate steps
params.N_TCR.Value = 10;
params.N_TCR.Units = 'dimensionless';
params.N_TCR.Notes = '(Lever 2014, PMID: 25145757)';

%% Checkpoint Module Parameters
% Surface area of the synapse
params.A_syn.Value = 37.8;
params.A_syn.Units = 'micrometer^2';
params.A_syn.Notes = '(Jansson 2005, PMID: 16034096)';
% The synapse gap distance (kd2D = kd3D*d_syn)
params.d_syn.Value = 3.0;
params.d_syn.Units = 'nanometer';
params.d_syn.Notes = '(Jansson 2005, PMID: 16034096)';
% Expression rate of PDL1 on tumor cells
params.k_out_PDL1.Value = 5e4;
params.k_out_PDL1.Units = 'molecule/day';
params.k_out_PDL1.Notes = '(Mimura 2018, PMID: 29034543)';
% Degradation rate of PDL1 on tumor cells
params.k_in_PDL1.Value = 1;
params.k_in_PDL1.Units = '1/day';
params.k_in_PDL1.Notes = '(Hsu 2018, PMID: 30442814)';
% PD1/PDL1 Parameters
% PD1-PDL1 kd
params.kd_PD1_PDL1.Value = 8.2;
params.kd_PD1_PDL1.Units = 'micromolarity';
params.kd_PD1_PDL1.Notes = '(Cheng 2013, PMID: 23417675)';
% PD1-PDL1 kon
params.kon_PD1_PDL1_3D.Value = 0.18;
params.kon_PD1_PDL1_3D.Units = '1/(micromolarity*second)';
params.kon_PD1_PDL1_3D.Notes = '(Cheng 2013, PMID: 23417675)';
% PD1-PDL1 kon for 2D
params.kon_PD1_PDL1.Value = [];
params.kon_PD1_PDL1.Units = '';
params.kon_PD1_PDL1.Notes = ['kon for PD1-PDL1 ' params.kon_PD1_PDL1_3D.Notes];
params.kon_PD1_PDL1.Factors = ["kon_PD1_PDL1_3D","d_syn"];
params.kon_PD1_PDL1.Equation = 'p(1)/p(2)';
% PD1-PDL2 kd
params.kd_PD1_PDL2.Value = 2.3;
params.kd_PD1_PDL2.Units = 'micromolarity';
params.kd_PD1_PDL2.Notes = '(Cheng 2013, PMID: 23417675)';
% PD1-PDL2 kon
params.kon_PD1_PDL2_3D.Value = 0.24;
params.kon_PD1_PDL2_3D.Units = '1/(micromolarity*second)';
params.kon_PD1_PDL2_3D.Notes = '(Cheng 2013, PMID: 23417675)';
% PD1-PDL2 kon for 2D
params.kon_PD1_PDL2.Value = [];
params.kon_PD1_PDL2.Units = '';
params.kon_PD1_PDL2.Notes = '(Cheng 2013, PMID: 23417675)';
params.kon_PD1_PDL2.Factors = ["kon_PD1_PDL2_3D","d_syn"];
params.kon_PD1_PDL2.Equation = 'p(1)/p(2)';
% PD1-aPD1 kd
params.kd_PD1_aPD1.Value = 4;
params.kd_PD1_aPD1.Units = 'nanomolarity';
params.kd_PD1_aPD1.Notes = '(Wang 2014, PMID: 24872026; Brown 2020, PMID: 32134960)';
% PD1-aPD1 kon
params.kon_PD1_aPD1.Value = 6.7e5;
params.kon_PD1_aPD1.Units = '1/(molarity*second)';
params.kon_PD1_aPD1.Notes = '(Wang 2014, PMID: 24872026; Brown 2020, PMID: 32134960)';
% PD1-aPD1 Chi (antibody cross-arm binding strength)
params.Chi_PD1_aPD1_3D.Value = 100;
params.Chi_PD1_aPD1_3D.Units = 'dimensionless';
params.Chi_PD1_aPD1_3D.Notes = '(estimated based on Wang 2014, PMID: 24872026)';
% PD1-aPD1 Chi for 2D
params.Chi_PD1_aPD1.Value = [];
params.Chi_PD1_aPD1.Units = '';
params.Chi_PD1_aPD1.Notes = '(estimated based on Wang 2014, PMID: 24872026)';
params.Chi_PD1_aPD1.Factors = ["Chi_PD1_aPD1_3D","d_syn","N_avg"];
params.Chi_PD1_aPD1.Equation = 'p(1)/(p(2)*p(3))';
% PDL1-aPDL1 kd
params.kd_PDL1_aPDL1.Value = 0.4;
params.kd_PDL1_aPDL1.Units = 'nanomolarity';
params.kd_PDL1_aPDL1.Notes = '(Wang 2014, PMID: 24872026)';
% PDL1-aPDL1 kon
params.kon_PDL1_aPDL1.Value = 4.3e5;
params.kon_PDL1_aPDL1.Units = '1/(molarity*second)';
params.kon_PDL1_aPDL1.Notes = '(Wang 2014, PMID: 24872026)';
% PDL1-aPDL1 Chi (antibody cross-arm binding strength)
params.Chi_PDL1_aPDL1_3D.Value = 100;
params.Chi_PDL1_aPDL1_3D.Units = 'dimensionless';
params.Chi_PDL1_aPDL1_3D.Notes = '(estimated)';
% PDL1-aPDL1 Chi for 2D
params.Chi_PDL1_aPDL1.Value = [];
params.Chi_PDL1_aPDL1.Units = '';
params.Chi_PDL1_aPDL1.Notes = '(Wang 2014, PMID: 24872026)';
params.Chi_PDL1_aPDL1.Factors = ["Chi_PDL1_aPDL1_3D","d_syn","N_avg"];
params.Chi_PDL1_aPDL1.Equation = 'p(1)/(p(2)*p(3))';

% PD1-PDL1 koff
params.koff_PD1_PDL1.Value = [];
params.koff_PD1_PDL1.Units = '1/second';
params.koff_PD1_PDL1.Notes = ['calculated based on the measured kd and kon ' params.kd_PD1_PDL1.Notes];
params.koff_PD1_PDL1.Factors = ["kon_PD1_PDL1_3D","kd_PD1_PDL1"];
params.koff_PD1_PDL1.Equation = 'p(1)*p(2)';
% PD1-PDL2 koff
params.koff_PD1_PDL2.Value = [];
params.koff_PD1_PDL2.Units = '1/second';
params.koff_PD1_PDL2.Notes = ['calculated based on the measured kd and kon ' params.kd_PD1_PDL2.Notes];
params.koff_PD1_PDL2.Factors = ["kon_PD1_PDL2_3D","kd_PD1_PDL2"];
params.koff_PD1_PDL2.Equation = 'p(1)*p(2)';
% PD1-aPD1 koff
params.koff_PD1_aPD1.Value = [];
params.koff_PD1_aPD1.Units = '1/second';
params.koff_PD1_aPD1.Notes = ['calculated based on the measured kd and kon ' params.kd_PD1_aPD1.Notes];
params.koff_PD1_aPD1.Factors = ["kon_PD1_aPD1","kd_PD1_aPD1"];
params.koff_PD1_aPD1.Equation = 'p(1)*p(2)';
% PDL1-aPDL1 koff
params.koff_PDL1_aPDL1.Value = [];
params.koff_PDL1_aPDL1.Units = '1/second';
params.koff_PDL1_aPDL1.Notes = ['calculated based on the measured kd and kon ' params.kd_PDL1_aPDL1.Notes];
params.koff_PDL1_aPDL1.Factors = ["kon_PDL1_aPDL1","kd_PDL1_aPDL1"];
params.koff_PDL1_aPDL1.Equation = 'p(1)*p(2)';

% PD1 Expression on T Cells
params.T8_PD1.Value = 3.1e3*20*.45;
params.T8_PD1.Units = 'molecule';
params.T8_PD1.Notes = '(Cheng 2014, PMID: 23417675; Mkrtichyan 2012, PMID: 22837483; Gatalica 2014, PMID: 25392179)';
% PDL1 Expression on T Cells
params.T8_PDL1.Value = 9.3e3*20*.45;
params.T8_PDL1.Units = 'molecule';
params.T8_PDL1.Notes = '(Cheng 2014, PMID: 23417675; Mkrtichyan 2012, PMID: 22837483; Gatalica 2014, PMID: 25392179)';
% Average Baseline PDL1 Expression on Tumor/Immune cells in tumor
params.C_PDL1.Value = 8e4*20/6*.45;
params.C_PDL1.Units = 'molecule';
params.C_PDL1.Notes = '(Cheng 2014, PMID: 23417675; Mkrtichyan 2012, PMID: 22837483; Shin 2017, PMID: 27903500; Gatalica 2014, PMID: 25392179)';
% Average Baseline PDL1 Expression on mAPCs in TDLN
params.APC_PDL1.Value = 8e4*20/6*.45;
params.APC_PDL1.Units = 'molecule';
params.APC_PDL1.Notes = '(Cheng 2014, PMID: 23417675; Mkrtichyan 2012, PMID: 22837483; Shin 2017, PMID: 27903500; Gatalica 2014, PMID: 25392179)';
% PD1-PDL1 complex density for half-maximal T cell inhibition
% MECHANISTIC INTERPRETATION: This is the synapse density of PD1:PDL1/PDL2 complexes
% (NOT total PD-1 or PD-L1 expression) at which T cell killing is 50% inhibited.
% LITERATURE MAPPING:
%   - PD-1 expression (MFI) and PD-L1 (% positive) don't directly give this
%   - Checkpoint inhibitor efficacy depends on blocking this interaction
%   - Can estimate from: dose-response of anti-PD1 drugs × known binding kinetics
%   - Lower PD1_50 = T cells more sensitive to PD-1 inhibition (easier to exhaust)
% For SBI: This parameter couples with PD-L1 expression levels on tumor/APC
params.PD1_50.Value = 6;
params.PD1_50.Units = 'molecule/micrometer^2';
params.PD1_50.Notes = 'PD1-PDL1 complex density for 50% T cell inhibition (Jafarnejad 2019, PMID: 31236847)';
% Hill Coefficient for PD1/PDL1
params.n_PD1.Value = 2;
params.n_PD1.Units = 'dimensionless';
params.n_PD1.Notes = '(estimated)';
% PDL2/PDL1 ratio in tumor
params.r_PDL2C.Value = 0.07;
params.r_PDL2C.Units = 'dimensionless';
params.r_PDL2C.Notes = '(Cheng 2014, PMID: 23417675)';
% PDL2/PDL1 ratio on mAPCs
params.r_PDL2APC.Value = 0.07;
params.r_PDL2APC.Units = 'dimensionless';
params.r_PDL2APC.Notes = '(Cheng 2014, PMID: 23417675)';
% Number of folds increase of PDL1 expression by IFNg
params.r_PDL1_IFNg.Value = 6;
params.r_PDL1_IFNg.Units = 'dimensionless';
params.r_PDL1_IFNg.Notes = '(Shin 2017, PMID: 27903500)';
% PD1/PDL2 Concentration for Half-Maximal T Cell Killing
% params.PD1_PDL2_50.Value = 170/6;
% params.PD1_PDL2_50.Units = 'dimensionless';
% params.PD1_PDL2_50.Notes = '(Latchman 2001, PMID: 11224527)';

%% CD28/CTLA4/CD80/CD86 Parameters
% CD28-CD80 kd
params.kd_CD28_CD80.Value = 4.0;
params.kd_CD28_CD80.Units = 'micromolarity';
params.kd_CD28_CD80.Notes = '(van der Merwe 1997, PMID: 9053440)';
% CD28-CD80 kon
params.kon_CD28_CD80_3D.Value = 0.4;
params.kon_CD28_CD80_3D.Units = '1/(micromolarity*second)';
params.kon_CD28_CD80_3D.Notes = '(van der Merwe 1997, PMID: 9053440)';
% CD28-CD80 kon for 2D
params.kon_CD28_CD80.Value = [];
params.kon_CD28_CD80.Units = '';
params.kon_CD28_CD80.Notes = '(van der Merwe 1997, PMID: 9053440)';
params.kon_CD28_CD80.Factors = ["kon_CD28_CD80_3D","d_syn"];
params.kon_CD28_CD80.Equation = 'p(1)/p(2)';
% CD28-CD86 kd
params.kd_CD28_CD86.Value = 20.0;
params.kd_CD28_CD86.Units = 'micromolarity';
params.kd_CD28_CD86.Notes = '(Collins 2002, PMID: 12196291)';
% CD28-CD86 kon
params.kon_CD28_CD86_3D.Value = 1.4;
params.kon_CD28_CD86_3D.Units = '1/(micromolarity*second)';
params.kon_CD28_CD86_3D.Notes = '(Collins 2002, PMID: 12196291)';
% CD28-CD86 kon for 2D
params.kon_CD28_CD86.Value = [];
params.kon_CD28_CD86.Units = '';
params.kon_CD28_CD86.Notes = '(Collins 2002, PMID: 12196291)';
params.kon_CD28_CD86.Factors = ["kon_CD28_CD86_3D","d_syn"];
params.kon_CD28_CD86.Equation = 'p(1)/p(2)';
% CTLA4-CD80 kd
params.kd_CTLA4_CD80.Value = 0.42;
params.kd_CTLA4_CD80.Units = 'micromolarity';
params.kd_CTLA4_CD80.Notes = '(van der Merwe 1997, PMID: 9053440)';
% CTLA4-CD80 kon
params.kon_CTLA4_CD80_3D.Value = 1.0;
params.kon_CTLA4_CD80_3D.Units = '1/(micromolarity*second)';
params.kon_CTLA4_CD80_3D.Notes = '(van der Merwe 1997, PMID: 9053440)';
% CTLA4-CD80 kon for 2D
params.kon_CTLA4_CD80.Value = [];
params.kon_CTLA4_CD80.Units = '';
params.kon_CTLA4_CD80.Notes = '(van der Merwe 1997, PMID: 9053440)';
params.kon_CTLA4_CD80.Factors = ["kon_CTLA4_CD80_3D","d_syn"];
params.kon_CTLA4_CD80.Equation = 'p(1)/p(2)';
% CTLA4-CD86 kd
params.kd_CTLA4_CD86.Value = 2.6;
params.kd_CTLA4_CD86.Units = 'micromolarity';
params.kd_CTLA4_CD86.Notes = '(Jansson 2005, PMID: 16034096; Collins 2002, PMID: 12196291)';
% CTLA4-CD86 kon
params.kon_CTLA4_CD86_3D.Value = 2.0;
params.kon_CTLA4_CD86_3D.Units = '1/(micromolarity*second)';
params.kon_CTLA4_CD86_3D.Notes = '(Jansson 2005, PMID: 16034096; Collins 2002, PMID: 12196291)';
% CTLA4-CD86 kon for 2D
params.kon_CTLA4_CD86.Value = [];
params.kon_CTLA4_CD86.Units = '';
params.kon_CTLA4_CD86.Notes = '(Jansson 2005, PMID: 16034096; Collins 2002, PMID: 12196291)';
params.kon_CTLA4_CD86.Factors = ["kon_CTLA4_CD86_3D","d_syn"];
params.kon_CTLA4_CD86.Equation = 'p(1)/p(2)';
% CD80-PDL1 kd
params.kd_CD80_PDL1.Value = 18.8;
params.kd_CD80_PDL1.Units = 'micromolarity';
params.kd_CD80_PDL1.Notes = '(Cheng 2014, PMID: 23417675; Butte 2008, PMID: 18585785)';
% CD80-PDL1 kon
params.kon_CD80_PDL1_3D.Value = 0.32;
params.kon_CD80_PDL1_3D.Units = '1/(micromolarity*second)';
params.kon_CD80_PDL1_3D.Notes = '(Cheng 2014, PMID: 23417675)';
% CD80-PDL1 kon for 2D
params.kon_CD80_PDL1.Value = [];
params.kon_CD80_PDL1.Units = '';
params.kon_CD80_PDL1.Notes = '(Cheng 2014, PMID: 23417675)';
params.kon_CD80_PDL1.Factors = ["kon_CD80_PDL1_3D","d_syn"];
params.kon_CD80_PDL1.Equation = 'p(1)/p(2)';
% CD80-CD80 kd
params.kd_CD80_CD80.Value = 17;
params.kd_CD80_CD80.Units = 'micromolarity';
params.kd_CD80_CD80.Notes = '(Ikemizu 2000, PMID: 10661405)';
% CD80-CD80 kon
params.kon_CD80_CD80_3D.Value = 5.9e-4;
params.kon_CD80_CD80_3D.Units = '1/(micromolarity*second)';
params.kon_CD80_CD80_3D.Notes = '(Ikemizu 2000, PMID: 10661405)';
% CD80-CD80 kon for 2D
params.kon_CD80_CD80.Value = [];
params.kon_CD80_CD80.Units = '';
params.kon_CD80_CD80.Notes = '(Ikemizu 2000, PMID: 10661405)';
params.kon_CD80_CD80.Factors = ["kon_CD80_CD80_3D","d_syn"];
params.kon_CD80_CD80.Equation = 'p(1)/p(2)';
% CTLA4-aCTLA4 kd
params.kd_CTLA4_aCTLA4.Value = 18.2;
params.kd_CTLA4_aCTLA4.Units = 'nanomolarity';
params.kd_CTLA4_aCTLA4.Notes = '(Wang 2014, PMID: 24872026)';
% CTLA4-aCTLA4 kon
params.kon_CTLA4_aCTLA4.Value = 3.83e5;
params.kon_CTLA4_aCTLA4.Units = '1/(molarity*second)';
params.kon_CTLA4_aCTLA4.Notes = '(Wang 2014, PMID: 24872026)';
% CTLA4-aCTLA4 Chi (antibody cross-arm binding strength)
params.Chi_CTLA4_aCTLA4_3D.Value = 100;
params.Chi_CTLA4_aCTLA4_3D.Units = 'dimensionless';
params.Chi_CTLA4_aCTLA4_3D.Notes = '(estimated)';
% CTLA4-aCTLA4 Chi for 2D
params.Chi_CTLA4_aCTLA4.Value = [];
params.Chi_CTLA4_aCTLA4.Units = '';
params.Chi_CTLA4_aCTLA4.Notes = '(estimated)';
params.Chi_CTLA4_aCTLA4.Factors = ["Chi_CTLA4_aCTLA4_3D","d_syn","N_avg"];
params.Chi_CTLA4_aCTLA4.Equation = 'p(1)/(p(2)*p(3))';

% CD28-CD80 koff
params.koff_CD28_CD80.Value = [];
params.koff_CD28_CD80.Units = '1/second';
params.koff_CD28_CD80.Notes = ['calculated based on the measured kd and kon ' params.kd_CD28_CD80.Notes];
params.koff_CD28_CD80.Factors = ["kon_CD28_CD80_3D","kd_CD28_CD80"];
params.koff_CD28_CD80.Equation = 'p(1)*p(2)';
% CD28-CD86 koff
params.koff_CD28_CD86.Value = [];
params.koff_CD28_CD86.Units = '1/second';
params.koff_CD28_CD86.Notes = ['calculated based on the measured kd and kon ' params.kd_CD28_CD86.Notes];
params.koff_CD28_CD86.Factors = ["kon_CD28_CD86_3D","kd_CD28_CD86"];
params.koff_CD28_CD86.Equation = 'p(1)*p(2)';
% CTLA4-CD80 koff
params.koff_CTLA4_CD80.Value = [];
params.koff_CTLA4_CD80.Units = '1/second';
params.koff_CTLA4_CD80.Notes = ['calculated based on the measured kd and kon ' params.kd_CTLA4_CD80.Notes];
params.koff_CTLA4_CD80.Factors = ["kon_CTLA4_CD80_3D","kd_CTLA4_CD80"];
params.koff_CTLA4_CD80.Equation = 'p(1)*p(2)';
% CTLA4-CD86 koff
params.koff_CTLA4_CD86.Value = [];
params.koff_CTLA4_CD86.Units = '1/second';
params.koff_CTLA4_CD86.Notes = ['calculated based on the measured kd and kon ' params.kd_CTLA4_CD86.Notes];
params.koff_CTLA4_CD86.Factors = ["kon_CTLA4_CD86_3D","kd_CTLA4_CD86"];
params.koff_CTLA4_CD86.Equation = 'p(1)*p(2)';
% CD80-PDL1 koff
params.koff_CD80_PDL1.Value = [];
params.koff_CD80_PDL1.Units = '1/second';
params.koff_CD80_PDL1.Notes = ['calculated based on the measured kd and kon ' params.kd_CD80_PDL1.Notes];
params.koff_CD80_PDL1.Factors = ["kon_CD80_PDL1_3D","kd_CD80_PDL1"];
params.koff_CD80_PDL1.Equation = 'p(1)*p(2)';
% CD80-CD80 koff
params.koff_CD80_CD80.Value = [];
params.koff_CD80_CD80.Units = '1/second';
params.koff_CD80_CD80.Notes = ['calculated based on the measured kd and kon ' params.kd_CD80_CD80.Notes];
params.koff_CD80_CD80.Factors = ["kon_CD80_CD80_3D","kd_CD80_CD80"];
params.koff_CD80_CD80.Equation = 'p(1)*p(2)';
% CTLA4-aCTLA4 koff
params.koff_CTLA4_aCTLA4.Value = [];
params.koff_CTLA4_aCTLA4.Units = '1/second';
params.koff_CTLA4_aCTLA4.Notes = ['calculated based on the measured kd and kon ' params.kd_CTLA4_aCTLA4.Notes];
params.koff_CTLA4_aCTLA4.Factors = ["kon_CTLA4_aCTLA4","kd_CTLA4_aCTLA4"];
params.koff_CTLA4_aCTLA4.Equation = 'p(1)*p(2)';

% CD28 Expression on T Cells
params.T8_CD28.Value = 9200*20;
params.T8_CD28.Units = 'molecule';
params.T8_CD28.Notes = '(Jansson 2005, PMID: 16034096)';
% CTLA4 Expression in T Cell synapse
params.T8_CTLA4.Value = 400*20;
params.T8_CTLA4.Units = 'molecule';
params.T8_CTLA4.Notes = '(Jansson 2005, PMID: 16034096)';
% CD80 Expression on Cancer Cells
params.C_CD80.Value = 4000*20;
params.C_CD80.Units = 'molecule';
params.C_CD80.Notes = '(Jansson 2005, PMID: 16034096)';
% CD86 Expression on Cancer Cells
params.C_CD86.Value = 43000*20;
params.C_CD86.Units = 'molecule';
params.C_CD86.Notes = '(Jansson 2005, PMID: 16034096)';
% CD80 Expression on mAPCs
params.APC_CD80.Value = 4000*20;
params.APC_CD80.Units = 'molecule';
params.APC_CD80.Notes = '(Jansson 2005, PMID: 16034096)';
% CD86 Expression on mAPCs
params.APC_CD86.Value = 43000*20;
params.APC_CD86.Units = 'molecule';
params.APC_CD86.Notes = '(Jansson 2005, PMID: 16034096)';
% CD28/CD80/CD86 Concentration for Half-Maximal T Cell Killing
params.CD28_CD8X_50.Value = 200;
params.CD28_CD8X_50.Units = 'molecule/micrometer^2';
params.CD28_CD8X_50.Notes = 'estimated assuming T cell activation is inhibited by 70% at baseline CTLA-4 expression (Parry 2005, PMID: 16227604)';
% Hill Coefficient for CD28/CD80/CD86
params.n_CD28_CD8X.Value = 2;
params.n_CD28_CD8X.Units = 'dimensionless';
params.n_CD28_CD8X.Notes = '(estimated)';

%% Antibody Transport Properties (parameters are fitted and stored in pk_parameters.m)
% Permeability
% Central <-> Peripheral
params.Dk_P.Value = 3.0e-8;
params.Dk_P.Units = 'centimeter/second';
params.Dk_P.Notes = '(Finley 2012)';
% Central <-> Tumour
params.Dk_T.Value = 3.0e-7;
params.Dk_T.Units = 'centimeter/second';
params.Dk_T.Notes = '(Finley 2012)';
% Central <-> LN
params.Dk_LN.Value = 3.0e-8;
params.Dk_LN.Units = 'centimeter/second';
params.Dk_LN.Notes = '(Padera 2017)';
% Surface Area Density
% Peripheral
params.SA_P.Value = 105000.0;
params.SA_P.Units = 'centimeter^2/liter';
params.SA_P.Notes = '(Finley 2012)';
% Tumour
params.SA_T.Value = 105000.0;
params.SA_T.Units = 'centimeter^2/liter';
params.SA_T.Notes = '(Finley 2012)';
% LN
params.SA_LN.Value = 105000.0;
params.SA_LN.Units = 'centimeter^2/liter';
params.SA_LN.Notes = '(Finley 2012)';
% Lymphatic Drainage
params.Q_LD.Value = 0.0015;
params.Q_LD.Units = '1/minute';
params.Q_LD.Notes = '(Zhu 1996, PMID: 8706023)';

%% MDSC Module Parameters
% MDSC recruitment rate
params.k_MDSC_rec.Value = 3.5e4;
params.k_MDSC_rec.Units = 'cell/(milliliter*day)';
params.k_MDSC_rec.Notes = '(Tomiyama, T.2022; https://doi.org/10.3892/ol.2022.13213) - Increased for PDAC high myeloid infiltration phenotype';
% rate of MDSC death
params.k_MDSC_death.Value = 0.07;
params.k_MDSC_death.Units = '1/day';
params.k_MDSC_death.Notes = '(Lai 2018, PMID: 29735668)';
% half-maximal entinostat concentration for anti-proliferative effect on tumor cells
params.IC50_inostat_C.Value = 3.74e-7;
params.IC50_inostat_C.Units = 'molarity';
params.IC50_inostat_C.Notes = '(Bouchain 2002, PMID: 12593661; Lee 2001, PMID: 11221885)';

% rate of CCL2 degradtion
params.k_CCL2_deg.Value = 0.06;
params.k_CCL2_deg.Units = '1/hour';
params.k_CCL2_deg.Notes = '(Tanimoto 2007, PMID: 18089573)';
% rate of NO degradtion
params.k_NO_deg.Value = 135;
params.k_NO_deg.Units = '1/day';
params.k_NO_deg.Notes = '(Hakim 1996, PMID: 8953625)';
% rate of ArgI degradtion
params.k_ArgI_deg.Value = 0.173;
params.k_ArgI_deg.Units = '1/day';
params.k_ArgI_deg.Notes = '(Schimke 1964, PMID: 14257612)';
% rate of CCL2 secretion
params.k_CCL2_sec.Value = 2e-10; % normal: 1.065e-11; TNBC: (14.2 +/- 6)*10^-11
params.k_CCL2_sec.Units = 'nanomole/cell/day';
params.k_CCL2_sec.Notes = '(Huang 2007, PMID: 17257744; Dutta 2018, PMID: 29594759)';
% rate of NO secretion
params.k_NO_sec.Value = 4.8e-7;
params.k_NO_sec.Units = 'nanomole/cell/day';
params.k_NO_sec.Notes = '(Serafini 2008, PMID: 18593947)';
% rate of ArgI secretion (66 ng/5e5 cells /3e5 kDalton/ 4 days)
params.k_ArgI_sec.Value = 1.1e-10;
params.k_ArgI_sec.Units = 'nanomole/cell/day';
params.k_ArgI_sec.Notes = '(Rodriguez PC, PMID: 19201693)';
% half-maximal entinostat concentration for NO inhibition
params.IC50_inostat_NO.Value = 0.56; % <1 nM
params.IC50_inostat_NO.Units = 'nanomolarity';
params.IC50_inostat_NO.Notes = '(Choo 2010, PMID: 20421217)';
% half-maximal entinostat concentration for CCL2 inhibition
params.IC50_inostat_CCL2.Value = 1.2; % <2 nM
params.IC50_inostat_CCL2.Units = 'nanomolarity';
params.IC50_inostat_CCL2.Notes = '(Choo 2013, PMID: 24241152)';
% half-maximal entinostat concentration for Arg I inhibition
params.IC50_inostat_ArgI.Value = 500;
params.IC50_inostat_ArgI.Units = 'nanomolarity';
params.IC50_inostat_ArgI.Notes = '(Orillian 2017, PMID: 28698201)';

% rate of ArgI/NO-induced T cell death Park 2018, PMID: 29491381
% half-maximal ArgI concentration for CTL inhibition
params.ArgI_50_Teff.Value = 0.42;
params.ArgI_50_Teff.Units = 'nanomolarity';
params.ArgI_50_Teff.Notes = '(Juan J. Miret 2019, PMID: 30728077)';
% half-maximal NO concentration for CTL inhibition
params.NO_50_Teff.Value = 1.5;
params.NO_50_Teff.Units = 'nanomolarity';
params.NO_50_Teff.Notes = 'Half-maximal NO for T cell suppression. Raised from 0.75 to move H_NO into graded range at baseline NO ~2.8 nM.';
% Half-maximal CCL2 concentration for macrophage/MDSC recruitment
params.CCL2_50.Value = 0.23;
params.CCL2_50.Units = 'nanomolarity';
params.CCL2_50.Notes = '(Opalek 2007, PMID: 17888174; Ernst 1994, PMID: 8144933)';
% half-maximal ArgI concentration for Treg expension
params.ArgI_50_Treg.Value = 0.36;
params.ArgI_50_Treg.Units = 'nanomolarity';
params.ArgI_50_Treg.Notes = '(estimated based on Juan J. Miret 2019, PMID: 30728077)';

%% T Helper Cell Module parameters
% T helper cell activation rate
params.k_Th_act.Value = 10;
params.k_Th_act.Units = '1/day';
params.k_Th_act.Notes = '(Robertson-Tessi 2012, PMID: 22051568)';
% Th differentiation rate to Treg
params.k_Th_Treg.Value = 0.022;
params.k_Th_Treg.Units = '1/day';
params.k_Th_Treg.Notes = '(Robertson-Tessi 2012, PMID: 22051568)';
% Secretion rate of TGFb by Treg
params.k_TGFb_Tsec.Value = 1.2e-10;
params.k_TGFb_Tsec.Units = 'nanomole/cell/day';
params.k_TGFb_Tsec.Notes = '(Liyanage 2002, PMID: 12193750)';
% Degradation rate of TGFb
params.k_TGFb_deg.Value = 14.3;
params.k_TGFb_deg.Units = '1/day';
params.k_TGFb_deg.Notes = '(Robertson-Tessi 2012, PMID: 22051568)';
% Half-Maximal TGFb level for differentiation of Th to Treg /
% chemoresistance development / M1-to-M2 polarization / fibroblast activation
params.TGFb_50.Value = 0.07;
params.TGFb_50.Units = 'nanomolarity';
params.TGFb_50.Notes = '(Robertson-Tessi 2012, PMID: 22051568)';
% Half-Maximal TGFb level for CD8+ T cell inhibition
params.TGFb_50_Teff.Value = 0.14;
params.TGFb_50_Teff.Units = 'nanomolarity';
params.TGFb_50_Teff.Notes = '(Robertson-Tessi 2012, PMID: 22051568)';
% Half-Maximal cancer cell number for T cell recruitment
params.Kc_rec.Value = 2.02e7;
params.Kc_rec.Units = 'cell^2';
params.Kc_rec.Notes = '(Phillis 2006, PMID: 16153659)';
% Baseline TGFb level
params.TGFbase.Value = 0.016;
params.TGFbase.Units = 'nanomolarity';
params.TGFbase.Notes = '(Ivanović 2003, PMID: 12751375; Manuyakorn 2008, PMID: 19317336; Panis 2013, PMID: 23393376)';
% IFNg secretion rate by cytotoxic CD8 T cell
params.k_IFNg_Tsec.Value = 4e-12;
params.k_IFNg_Tsec.Units = 'nanomole/cell/day';
params.k_IFNg_Tsec.Notes = '(Autenshlyus 2021, PMID: 34059727; Borj 2017, doi:10.15171/ijbms.2017.05)';
% Ratio of IFNg secretin rate b/t CD8 and CD4 T cells
params.r_IFNg.Value = 3;
params.r_IFNg.Units = 'dimensionless';
params.r_IFNg.Notes = '(Kasahara 1983, PMID: 6403613)';
% IFNg secretion rate by T helper cell
params.k_IFNg_Thsec.Value = [];
params.k_IFNg_Thsec.Units = 'nanomole/cell/day';
params.k_IFNg_Thsec.Notes = ['estimated assuming IFNg secretion is 3 times lower in CD4 than CD8 T cells ' params.r_IFNg.Notes];
params.k_IFNg_Thsec.Factors = ["k_IFNg_Tsec", "r_IFNg"];
params.k_IFNg_Thsec.Equation = 'p(1)/p(2)';
% IFNg degradation rate
params.k_IFNg_deg.Value = 7.68;
params.k_IFNg_deg.Units = '1/day';
params.k_IFNg_deg.Notes = '(Hofstra 1998, PMID: 9806748)';
% Half-Maximal IFNg level for PD-L1 induction
params.IFNg_50_ind.Value = 2.96;
params.IFNg_50_ind.Units = 'picomolarity';
params.IFNg_50_ind.Notes = '(Shin 2017, PMID: 27903500)';

%% Paclitaxel Module Parameters
% Max clearance rate from central compartment
params.Vmcl.Value = 8070;
params.Vmcl.Units = 'microgram/hour';
params.Vmcl.Notes = '(Chen 2014, PMID: 24719309)';
% Half-max conc. of clearance rate from central compartment
params.Kcl.Value = 40.2;
params.Kcl.Units = 'microgram/liter';
params.Kcl.Notes = '(Chen 2014, PMID: 24719309)';
% Transport rate b/t central and P compartment
params.Q2.Value = 41.6;
params.Q2.Units = 'liter/hour';
params.Q2.Notes = '(Chen 2014, PMID: 24719309)';
% Max clearance rate from central compartment
params.Vmt.Value = 325000;
params.Vmt.Units = 'microgram/hour';
params.Vmt.Notes = '(Chen 2014, PMID: 24719309)';
% Half-max conc. of clearance rate from central compartment
params.Kt.Value = 4260;
params.Kt.Units = 'microgram/liter';
params.Kt.Notes = '(Chen 2014, PMID: 24719309)';
% Body surface area
params.BSA.Value = 1.9;
params.BSA.Units = 'meter^2';
params.BSA.Notes = '(Chen 2014, PMID: 24719309)';

%% Paclitaxel PD Parameters
% Tumour to plasma concentration ratio of nab-paclitaxel
params.r_nabp.Value = 1.5;
params.r_nabp.Units = 'dimensionless';
params.r_nabp.Notes = '(Yang 2007, PMID: 17828616; Rajeshkumar 2016, PMID: 27441498)';
% Cancer cell killing rate by nab-paclitaxel
params.k_C_nabp.Value = 0.06;
params.k_C_nabp.Units = '1/hour';
params.k_C_nabp.Notes = '(Choi 2012, PMID: 23023313; Volk 2008, PMID: 18516298; Kozłowska 2018, PMID: 29769198)';
% Half-maximal nab-paclitaxel concentration for cancer cell killing
params.IC50_nabp.Value = 92;
params.IC50_nabp.Units = 'nanomolarity';
params.IC50_nabp.Notes = '(Yang 2013, PMID: 23180760)';
% Molecular weight of nab-paclitaxel
params.MW_nabp.Value = 853.9;
params.MW_nabp.Units = 'gram/mole';
params.MW_nabp.Notes = '(calculated)';
% Limited tumor penetration of nab-paclitaxel
params.Kc_nabp.Value = 8e7;
params.Kc_nabp.Units = 'cell';
params.Kc_nabp.Notes = '(estimated based on Kyle 2007, PMID: 17473214)';
% Rate of chemo-resistance development to nab-paclitaxel
params.k_C_resist_nab.Value = 1e-4;
params.k_C_resist_nab.Units = '1/day';
params.k_C_resist_nab.Notes = '(estimated)';
% Number of folds increase of nab-paclitaxel IC50 in resistant cancer clones
params.r_resist.Value = 100;
params.r_resist.Units = 'dimensionless';
params.r_resist.Notes = '(Nemcova-Furstova 2016, PMID: 27664577)';

%% vascular module
% Initial Tumor Capacity
params.K0.Value = 1.03e4;
params.K0.Units = 'cell';
params.K0.Notes = '(Xiang 2014, https://doi.org/10.1158/1078-0432.CCR-13-2620)';
% Tumour vasculature growth rate
% Original HCC value: 7.37 (Xiang 2014). PDAC is hypo-vascular (MVD ~30-60/mm²
% vs HCC ~150-300/mm²) with dense stroma compressing vessels (Olive 2009, Provenzano 2012).
params.k_K_g.Value = 0.15;
params.k_K_g.Units = '1/day';
params.k_K_g.Notes = 'Reduced ~50x from HCC value (Xiang 2014) for PDAC hypo-vascularity. PDAC MVD 5-10x lower than HCC.';
% Tumour vasculature inhibition rate
% Original HCC value: 4e-5 (Xiang 2014). Increased for PDAC where desmoplastic
% stroma compresses vessels, increasing vascular regression (Provenzano 2012, Jacobetz 2013).
params.k_K_d.Value = 4e-4;
params.k_K_d.Units = '1/day';
params.k_K_d.Notes = 'Increased 10x from HCC value for PDAC stromal vessel compression (Provenzano 2012, Jacobetz 2013).';
% Secretion rate of angiogenic factors induced by nab-paclitaxel
params.k_vas_nabp.Value = 2.8e-4;
params.k_vas_nabp.Units = 'picogram/cell/day';
params.k_vas_nabp.Notes = '(Volk 2008, PMID: 18516298)';
% Half-maximal conc. of nab-paclitaxel on angiogenic factor induction
params.IC50_nabp_vas.Value = 5.2;
params.IC50_nabp_vas.Units = 'nanomolarity';
params.IC50_nabp_vas.Notes = '(Volk 2008, PMID: 18516298)';
% Secretion rate of angiogenic factors by cancer cells
params.k_vas_Csec.Value = 0.004;
params.k_vas_Csec.Units = 'picogram/cell/day';
params.k_vas_Csec.Notes = '(Volk 2008, PMID: 18516298)';
% Degradation rate of angiogenic factors
params.k_vas_deg.Value = 16.6;
params.k_vas_deg.Units = '1/day';
params.k_vas_deg.Notes = '(Finley 2011, PMID: 22104283)';
% Half-maximal conc. of angiogenic factor on tumor capacity growth
params.VEGF_50.Value = 2.41e3; 
params.VEGF_50.Units = 'picogram/milliliter';
params.VEGF_50.Notes = '(Xiang 2014, https://doi.org/10.1158/1078-0432.CCR-13-2620)';
% Inhibition rate of maximal tumor capacity by nab-paclitaxel
params.k_K_nabp.Value = 17.8;
params.k_K_nabp.Units = '1/hour/molarity';
params.k_K_nabp.Notes = '(Mollard 2017, PMID: 28416742)';


%% Properties for CTLA4-mediated Treg depletion (ADCC)
% CTLA4-Ipi Concentration for Half-Maximal Treg death
params.Treg_CTLA4_50.Value = 1000;
params.Treg_CTLA4_50.Units = 'molecule';
params.Treg_CTLA4_50.Notes = '(estimated)';
% Hill Coefficient for CTLA4-Ipi
params.n_Treg_CTLA4.Value = 2;
params.n_Treg_CTLA4.Units = 'dimensionless';
params.n_Treg_CTLA4.Notes = '(estimated)';
% CTLA4 Expression on Tregs
params.Treg_CTLA4_tot.Value = 5000;
params.Treg_CTLA4_tot.Units = 'molecule';
params.Treg_CTLA4_tot.Notes = '(Jansson 2005, PMID: 16034096)';
% Ipi ADCC (antibody-dependent cellular cytotoxicity) rate of Treg
params.k_CTLA4_ADCC.Value = 0.1;
params.k_CTLA4_ADCC.Units = '1/day';
params.k_CTLA4_ADCC.Notes = 'Anti-CTLA4 ADCC (antibody-dependent cellular cytotoxicity) rate of Treg (Richards 2008, PMID: 18723496)';
% IgG1-FcRIIIa V158 kon
% params.kon_IgG1_FcR.Value =  8.2e3;
% params.kon_IgG1_FcR.Units = '1/(molarity*second)';
% params.kon_IgG1_FcR.Notes = '(Li 2007, PMID: 17202140)';
% IgG1-FcRIIIa V158 Kd
% params.kd_IgG1_FcR.Value = 0.28; % 0.28 - 0.5 uM
% params.kd_IgG1_FcR.Units = 'micromolarity';
% params.kd_IgG1_FcR.Notes = '(Bruhns 2009, PMID: 19018092; Richards 2008, PMID: 18723496)';
% RcRIIIa Expression on Tregs
% params.FcRIIIa_tot.Value = 2.4e5; % 2.51e6 - 3.55e6 - 3.98e6
% params.FcRIIIa_tot.Units = 'molecule';
% params.FcRIIIa_tot.Notes = '(Richards 2008, PMID: 18723496; Robinett 2018, PMID: 29960887)';


%% Macrophage Module
% Macrophage recruitment rate
params.k_Mac_rec.Value = 4.5e5;
params.k_Mac_rec.Units = 'cell/(milliliter*day)';
params.k_Mac_rec.Notes = '(Ren 2017, PMID: 28656201)';
% Death rate
params.k_Mac_death.Value = 0.02;
params.k_Mac_death.Units = '1/day';
params.k_Mac_death.Notes = '(Ginhoux 2016, PMID: 26982352)';
% Secretion rate of TGFb by M2 macrophage
params.k_TGFb_Msec.Value = 2e-11;
params.k_TGFb_Msec.Units = 'nanomole/cell/day';
params.k_TGFb_Msec.Notes = '(Matsuo 2000, PMID: 10652049)';
% Secretion rate of angiogenic factor by M2 macrophage
params.k_vas_Msec.Value = 1.7e-5;
params.k_vas_Msec.Units = 'picogram/cell/day';
params.k_vas_Msec.Notes = '(Wu 2010, PMID: 20692534)';
% Secretion rate of IL12 by mAPC
params.k_IL12_sec.Value = 8.5e-12;
params.k_IL12_sec.Units = 'nanomole/cell/day';
params.k_IL12_sec.Notes = '(Heufler 1996, PMID: 8605935)';
% Secretion rate of IL12 by M2 macrophage
params.k_IL12_Msec.Value = 5e-13;
params.k_IL12_Msec.Units = 'nanomole/cell/day';
params.k_IL12_Msec.Notes = '(Clough 2007, PMID: 17597818; Sica 2000, PMID: 10623821)';
% Degradation rate of IL12
params.k_IL12_deg.Value = 0.0231;
params.k_IL12_deg.Units = '1/hour';
params.k_IL12_deg.Notes = '(Carreño 2000, PMID: 10707873)';
% Secretion rate of IL10
params.k_IL10_sec.Value = 3e-12;
params.k_IL10_sec.Units = 'nanomole/cell/day';
params.k_IL10_sec.Notes = '(Autenshlyus 2021, PMID: 34059727)';
% Degradation rate of IL10
params.k_IL10_deg.Value = 4;
params.k_IL10_deg.Units = '1/day';
params.k_IL10_deg.Notes = '(Saxena 2015, PMID: 25481648)';
% Secretion rate of IL13
params.k_IL13_sec.Value = 5.35e-11;
params.k_IL13_sec.Units = 'nanomole/cell/day';
params.k_IL13_sec.Notes = '(Autenshlyus 2021, PMID: 34059727)';
% Degradation rate of IL13
params.k_IL13_deg.Value = 0.05; % 20mins; 72 day^-1
params.k_IL13_deg.Units = '1/minute';
params.k_IL13_deg.Notes = '(Khodoun 2007, PMID: 17982031)';
% M1 to M2 polarization rate (MAXIMUM RATE interpretation)
% This is the CEILING rate when anti-inflammatory cytokines (TGFb, IL-10, IL-6) saturate.
% Model equation: k_M2_pol * Mac_M1 * [cytokine Hill terms]
% Literature using various M2-polarizing stimuli (IL-4, IL-13, TGFb, tumor CM, EVs)
% can estimate this ceiling if stimulation is strong (>> EC50).
% Time-to-50%-polarization of 2-3 days under saturating conditions gives k ~ 0.1-0.3/day.
params.k_M2_pol.Value = 0.1;
params.k_M2_pol.Units = '1/day';
params.k_M2_pol.Notes = '(Max rate under saturating anti-inflammatory stimulus; t_half ~2-3 days)';

% M2 to M1 polarization rate (MAXIMUM RATE interpretation)
% This is the CEILING rate when pro-inflammatory cytokines (IL-12, IFNg) saturate.
% Model equation: k_M1_pol * Mac_M2 * [cytokine Hill terms]
% Literature using various M1-polarizing stimuli (LPS+IFNg, CD40 agonists, GM-CSF)
% can estimate this ceiling if stimulation is strong (>> EC50).
% Different stimuli may activate different pathways (JAK-STAT vs NF-kB) but converge
% on similar kinetics for full M1 commitment under saturating conditions.
params.k_M1_pol.Value = 0.045;
params.k_M1_pol.Units = '1/day';
params.k_M1_pol.Notes = '(Max rate under saturating pro-inflammatory stimulus; slower than M2 due to PDAC microenvironment)';
% Half-maximal IL10 level for M1 to M2 polarization / maintaining Treg function / mAPC inhibition (*STAT6 related)
params.IL10_50.Value = 8;
params.IL10_50.Units = 'picomolarity';
params.IL10_50.Notes = '(Altan-Bonnet 2019, PMID: 30770905)';
% Half-maximal IL13 level for M1 to M2 polarization
params.IL13_50.Value = 120;
params.IL13_50.Units = 'picomolarity';
params.IL13_50.Notes = '(Altan-Bonnet 2019, PMID: 30770905)';
% Half-maximal IL-12 level for M2 to M1 polarization
params.IL12_50.Value = 15; % pM — graded M1 modulation; previous 0.14 pM saturated at any measurable IL-12
params.IL12_50.Units = 'picomolarity'; % pM
params.IL12_50.Notes = 'Increased from 0.14 pM to 15 pM so IL-12 is a graded modulator of M1 polarization (not always-on). Compare IL12_50_NK=50 pM. Original 0.14 pM from Altan-Bonnet 2019 (PMID: 30770905) likely refers to a different readout.';
% Half-maximal IFNg level for M2 to M1 polarization
params.IFNg_50.Value = 2.9;
params.IFNg_50.Units = 'picomolarity'; % pM
params.IFNg_50.Notes = '(Altan-Bonnet 2019, PMID: 30770905)';
% M1-mediated cancer killing rate
params.k_M1_phago.Value = 0.33;
params.k_M1_phago.Units = '1/day';
params.k_M1_phago.Notes = '(Pan 2020, PMID: 33365025)';
% Half-maximal IL-10 level for phagocytosis
params.IL10_50_phago.Value = 270;
params.IL10_50_phago.Units = 'picomolarity';
params.IL10_50_phago.Notes = '(Bian 2016, PMID: 27578867)';
% Dependence of phagocytosis rate on M1/C ratio
params.K_Mac_C.Value = 2;
params.K_Mac_C.Units = 'dimensionless';
params.K_Mac_C.Notes = '(estimated)'; % Gardner 2020, PMID: 33209523
% Dependence of Teff killing rate on Teff/C ratio
params.K_T_C.Value = 1.2;
params.K_T_C.Units = 'dimensionless';
params.K_T_C.Notes = '(Robertson-Tessi 2012, PMID: 22051568)';
% Treg:Teff ratio for 50% inhibition of T cell killing (PRIMARY parameter)
% Directly measurable from suppression assays: "X% inhibition at Y:1 Treg:Teff"
% Literature: Blood 2009 showed ~39% inhibition at 1:4 ratio (0.25) -> R50 ~ 0.3-0.4
% Higher R50 = Tregs less suppressive; Lower R50 = Tregs more potent
params.R50_Treg.Value = 0.31;
params.R50_Treg.Units = 'dimensionless';
params.R50_Treg.Notes = '(estimated from suppression assays; K_T_Treg = 1/R50_Treg)';
% K_T_Treg is DERIVED from R50_Treg for use in model equations
% Half-inhibition when Tregs/Teff = R50_Treg, i.e., when K_T_Treg * Tregs = Teff
params.K_T_Treg.Value = [];
params.K_T_Treg.Units = 'dimensionless';
params.K_T_Treg.Notes = '(derived: 1/R50_Treg; original: Robertson-Tessi 2012, PMID: 22051568)';
params.K_T_Treg.Factors = ["R50_Treg"];
params.K_T_Treg.Equation = '1/p(1)';
% Macrophage Diameter
params.D_Mcell.Value = 21;
params.D_Mcell.Units = 'micrometer';
params.D_Mcell.Notes = '(Krombach 1997, PMID: 9400735)';
% Surface Area of a Macrophages
params.A_Mcell.Value = [];
params.A_Mcell.Units = 'micrometer^2';
params.A_Mcell.Notes = ['calculated based on the average macrophage diameter ' params.D_Mcell.Notes];
params.A_Mcell.Factors = ["D_Mcell"];
params.A_Mcell.Equation = '4*pi*(p(1)/2)^2';
% Volume of a Macrophage
params.vol_Mcell.Value = [];
params.vol_Mcell.Units = 'micrometer^3/cell';
params.vol_Mcell.Notes = ['Volume of a macrophage calculated based on the average macrophage diameter ' params.D_Mcell.Notes];
params.vol_Mcell.Factors = ["D_Mcell", "cell"];
params.vol_Mcell.Equation = '4/3*pi*(p(1)/2)^3/p(2)';


%% NK Cell Module
% NK cell recruitment rate to tumor (lower than macrophage: NK cells are less abundant in PDAC)
params.k_NK_rec.Value = 1e4;
params.k_NK_rec.Units = 'cell/(milliliter*day)';
params.k_NK_rec.Notes = '(estimated, ~50x lower than macrophage recruitment to reflect low NK infiltration in PDAC)';
params.k_NK_rec.derivedFrom = {};
% NK cell death/turnover rate in tumor
params.k_NK_death.Value = 0.05;
params.k_NK_death.Units = '1/day';
params.k_NK_death.Notes = '(estimated, similar to macrophage turnover; half-life ~35 days)';
params.k_NK_death.derivedFrom = {};
% NK cell killing rate of tumor cells
params.k_NK_kill.Value = 0.15;
params.k_NK_kill.Units = '1/day';
params.k_NK_kill.Notes = '(estimated, lower than M1 phagocytosis; NK killing less efficient in solid tumors)';
params.k_NK_kill.derivedFrom = {};
% NK-tumor association coefficient (saturation term in killing)
params.K_NK_C.Value = 2.0;
params.K_NK_C.Units = 'dimensionless';
params.K_NK_C.Notes = '(estimated, similar to K_Mac_C)';
params.K_NK_C.derivedFrom = {};
% IFNg secretion rate by NK cells
params.k_IFNg_NK_sec.Value = 2e-12;
params.k_IFNg_NK_sec.Units = 'nanomole/(cell*day)';
params.k_IFNg_NK_sec.Notes = '(estimated, similar order to k_IFNg_Tsec; NK cells are major IFNg producers)';
params.k_IFNg_NK_sec.derivedFrom = {};
% IL-10 EC50 for NK suppression
params.IL10_50_NK.Value = 0.01;
params.IL10_50_NK.Units = 'nanomolarity';
params.IL10_50_NK.Notes = 'NK cells express IL-10R1 (Kd 50-200 pM), same receptor as macrophages (IL10_50=8 pM). Set to 10 pM. Previous value (5 nM) was 625x too high.';
params.IL10_50_NK.derivedFrom = {};
% TGFb EC50 for NK suppression
params.TGFb_50_NK.Value = 0.1;
params.TGFb_50_NK.Units = 'nanomolarity';
params.TGFb_50_NK.Notes = '(estimated, similar to TGFb_50_Teff; NK cells highly sensitive to TGFb, Viel 2016 PMID: 27903500)';
params.TGFb_50_NK.derivedFrom = {};
% IL-12 EC50 for NK activation (killing, IFNg, XCL1 enhancement)
params.IL12_50_NK.Value = 0.05;
params.IL12_50_NK.Units = 'nanomolarity';
params.IL12_50_NK.Notes = '(estimated, NK cells are highly sensitive to IL-12; Trinchieri 2003 PMID: 14668803)';
params.IL12_50_NK.derivedFrom = {};
% NK peripheral homeostasis rate
params.q_NK_P_in.Value = 0.1;
params.q_NK_P_in.Units = '1/day';
params.q_NK_P_in.Notes = '(estimated, relaxation rate for peripheral NK pool maintenance)';
params.q_NK_P_in.derivedFrom = {};
% Peripheral NK steady-state count
params.NK_P_steady.Value = 2e8;
params.NK_P_steady.Units = 'cell';
params.NK_P_steady.Notes = '(estimated from ~200 NK/uL blood, ~5-15% of lymphocytes; Caligiuri 2008 PMID: 18063780)';
params.NK_P_steady.derivedFrom = {};
% NK cell diameter
params.D_NK.Value = 12;
params.D_NK.Units = 'micrometer';
params.D_NK.Notes = '(Cichocki 2019 PMID: 31209234; NK cells 10-15 um)';
% Volume of a single NK cell (derived from diameter)
params.vol_NK.Value = [];
params.vol_NK.Units = 'micrometer^3/cell';
params.vol_NK.Notes = ['Volume of an NK cell calculated from average NK diameter ' params.D_NK.Notes];
params.vol_NK.Factors = ["D_NK", "cell"];
params.vol_NK.Equation = '4/3*pi*(p(1)/2)^3/p(2)';


%% Phagocytosis Module
% Binding affinity of CD47-SIRPa
params.kd_CD47_SIRPa.Value = 1.6;
params.kd_CD47_SIRPa.Units = 'micromolarity';
params.kd_CD47_SIRPa.Notes = '(Hayes 2020, PMID: 31964705)';
% Dissociation rate of CD47-SIRPa
params.koff_CD47_SIRPa.Value = 0.3;
params.koff_CD47_SIRPa.Units = '1/minute';
params.koff_CD47_SIRPa.Notes = '(Hayes 2020, PMID: 31964705)';
% Association rate of CD47-SIRPa
params.kon_CD47_SIRPa.Value = [];
params.kon_CD47_SIRPa.Units = '';
params.kon_CD47_SIRPa.Notes = '(Hayes 2020, PMID: 31964705)';
params.kon_CD47_SIRPa.Factors = ["koff_CD47_SIRPa","kd_CD47_SIRPa","d_syn"];
params.kon_CD47_SIRPa.Equation = 'p(1)/p(2)/p(3)';

% Binding affinity of CD47-aCD47
params.kd_CD47_aCD47.Value = 1; % 10-1000 nM PMID: 30133535
params.kd_CD47_aCD47.Units = 'nanomolarity';
params.kd_CD47_aCD47.Notes = '(Jalil 2020, PMID: 32421049)';
% Dissociation rate of CD47-aCD47
params.koff_CD47_aCD47.Value = 1/20; % 1e-4 - 1e-3 1/s
params.koff_CD47_aCD47.Units = '1/minute';
params.koff_CD47_aCD47.Notes = '(Kauder 2018, PMID: 30133535)';
% Association rate of CD47-aCD47
params.kon_CD47_aCD47.Value = [];
params.kon_CD47_aCD47.Units = '';
params.kon_CD47_aCD47.Notes = '(Kauder 2018, PMID: 30133535)';
params.kon_CD47_aCD47.Factors = ["koff_CD47_aCD47","kd_CD47_aCD47"];
params.kon_CD47_aCD47.Equation = 'p(1)/p(2)';

% CD47-aCD47 Chi (antibody cross-arm binding strength)
params.Chi_CD47_aCD47_3D.Value = 100;
params.Chi_CD47_aCD47_3D.Units = 'dimensionless';
params.Chi_CD47_aCD47_3D.Notes = '(estimated)';
% CD47-aCD47 Chi for 2D
params.Chi_CD47_aCD47.Value = [];
params.Chi_CD47_aCD47.Units = '';
params.Chi_CD47_aCD47.Notes = '(estimated)';
params.Chi_CD47_aCD47.Factors = ["Chi_CD47_aCD47_3D","d_syn","N_avg"];
params.Chi_CD47_aCD47.Equation = 'p(1)/(p(2)*p(3))';
% Half-maximal SIRPa binding for phagocytosis inhibition
params.SIRPa_50.Value = 37;
params.SIRPa_50.Units = 'molecule/micrometer^2';
params.SIRPa_50.Notes = '(Willingham 2012, PMID: 22451913)';
% Hill coefficient for H_SIRPa
params.n_SIRPa.Value = 2;
params.n_SIRPa.Units = 'dimensionless';
params.n_SIRPa.Notes = '(estimated)';
% CD47 expression on cancer cell
params.C_CD47.Value = 400;
params.C_CD47.Units = 'molecule/micrometer^2';
params.C_CD47.Notes = '(Morrissey 2020, PMID: 32768386)';
% SIRPa expression on macrophage
params.M_SIRPa.Value = 100;
params.M_SIRPa.Units = 'molecule/micrometer^2';
params.M_SIRPa.Notes = '(Subramanian 2006, PMID: 16291597)';
% PD-1 expression on macrophage
params.M_PD1.Value = 1.25e4;
params.M_PD1.Units = 'molecule';
params.M_PD1.Notes = 'estimated based on PD-1 expression on T cell (Cheng 2014, PMID: 23417675; Mkrtichyan 2012, PMID: 22837483) and adjusted to fit its inhibitory effect on phagocytosis (Gordon 2017, PMID: 28514441)';

%% Cabozantinib module
% IC50 for Cabozantinib_MET Complex
params.IC50_MET.Value = 1.3;
params.IC50_MET.Units = "nanomolarity";
params.IC50_MET.Notes = "Reference: doi: 10.1177/1756287217748867";
% IC50 for Cabozantinib_RET Complex
params.IC50_RET.Value = 5.2;
params.IC50_RET.Units = "nanomolarity";
params.IC50_RET.Notes = "Reference: doi: 10.1177/1756287217748867";
% IC50 for Cabozantinib_AXL Complex
params.IC50_AXL.Value = 7;
params.IC50_AXL.Units = "nanomolarity";
params.IC50_AXL.Notes = "Reference: doi: 10.1177/1756287217748867";
% IC50 for Cabozantinib_VEGFR2 Complex
params.IC50_VEGFR2.Value = 0.035;
params.IC50_VEGFR2.Units = "nanomolarity";
params.IC50_VEGFR2.Notes = "Reference: doi: 10.1177/1756287217748867";

% Effect Level for Cancer Cell Growth Inhibition
params.lambda_C_cabo.Value = 0.37;
params.lambda_C_cabo.Units = "dimensionless";
params.lambda_C_cabo.Notes = "fitted using Xiang 2014, PMID: 24700742 DOI: 10.1158/1078-0432.CCR-13-2620";

% Effect Level for Enhanced Vascular Transport
params.lambda_q_cabo.Value = 0.3;
params.lambda_q_cabo.Units = "dimensionless";
params.lambda_q_cabo.Notes = "estimated";

% Transmission rate of cabozantinib through gastro-intestinal tract to absorption site 2
params.k_GI_cabozantinib.Value = 1.0965;
params.k_GI_cabozantinib.Units = "1/hour";
params.k_GI_cabozantinib.Notes = "PMID: 29687244";
% Absorption rate of cabozantinib from site 1 to central compartment
params.k_a1_cabozantinib.Value = 0.568;
params.k_a1_cabozantinib.Units = "1/hour";
params.k_a1_cabozantinib.Notes = "source: https://www.accessdata.fda.gov/drugsatfda_docs/nda/2016/208692Orig1s000ClinPharmR.pdf";
% Absorption rate of cabozantinib from site 2 to central compartment
params.k_a2_cabozantinib.Value = 0.102;
params.k_a2_cabozantinib.Units = "1/hour";
params.k_a2_cabozantinib.Notes = "source: https://www.accessdata.fda.gov/drugsatfda_docs/nda/2016/208692Orig1s000ClinPharmR.pdf";
% Non-linear clearance rate of cabozantinib from central compartment
params.k_cln_cabozantinib.Value = 137.889;
params.k_cln_cabozantinib.Units = "molarity/hour";
params.k_cln_cabozantinib.Notes = "PMID: 29687244,PMID: 27139820 (estimated)";
% Half-maximal concentration of cabozantinib in central compartment for nonlinear clearance
params.Kc_cabozantinib.Value = 77.003;
params.Kc_cabozantinib.Units = "molarity";
params.Kc_cabozantinib.Notes = "estimated";
% Lag time of cabozantinib for fast absorption into central compartment
params.lagP1_cabozantinib.Value = 0.476;
params.lagP1_cabozantinib.Units = "hour";
params.lagP1_cabozantinib.Notes = "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2016/208692Orig1s000ClinPharmR.pdf";
% Lag time of cabozantinib for slow absorption into central compartment
params.lagP2_cabozantinib.Value = 18.4;
params.lagP2_cabozantinib.Units = "hour";
params.lagP2_cabozantinib.Notes = "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2016/208692Orig1s000ClinPharmR.pdf";
% Bioavailability of cabozantinib
params.F_cabozantinib.Value = 0.0232;
params.F_cabozantinib.Units = "dimensionless";
params.F_cabozantinib.Notes = "Estimated";
% Rate of diffusive transport of cabozantinib to the peripheral compartment
params.q_P_cabozantinib.Value = 5.77e-2;
params.q_P_cabozantinib.Units = "1/second";
params.q_P_cabozantinib.Notes = "PMID: 29687244,PMID: 27139820 (estimated)";
% Rate of diffusive transport of cabozantinib to the tumor compartment
params.q_T_cabozantinib.Value = 5.321e-1;
params.q_T_cabozantinib.Units = "1/second";
params.q_T_cabozantinib.Notes = "PMID: 29687244,PMID: 27139820 (estimated)";
% Rate of chemo-resistance development to cabozantinib
params.k_C_resist.Value = 1e-4;
params.k_C_resist.Units = '1/day';
params.k_C_resist.Notes = 'Rate of chemo-resistance development to cabozantinib (estimated)';
% Inhibition rate of maximal tumor capacity by cabozantinib
params.k_K_cabo.Value = 2.55;
params.k_K_cabo.Units = 'dimensionless';
params.k_K_cabo.Notes = 'fitted using Xiang 2014, PMID: 24700742 DOI: 10.1158/1078-0432.CCR-13-2620';

% Rate of diffusive transport of cabozantinib to the Lymph node compartment
params.q_LN_cabozantinib.Value = 9.91e-2;
params.q_LN_cabozantinib.Units = "1/second";
params.q_LN_cabozantinib.Notes = "PMID: 29687244,PMID: 27139820 (estimated)";
% Rate of lymphatic drainage of cabozantinib from TDLN to central compartment
params.q_LD_cabozantinib.Value = 1e-3;
params.q_LD_cabozantinib.Units = "1/second";
params.q_LD_cabozantinib.Notes = "PMID: 29687244,PMID: 27139820 (estimated)";
% Volume fraction of interstitial space available to cabozantinib in central compartment
params.gamma_C_cabozantinib.Value = 0.4729;
params.gamma_C_cabozantinib.Units = "dimensionless";
params.gamma_C_cabozantinib.Notes = "Estimated";
% Peripheral volume fraction for cabozantinib
params.gamma_P_cabozantinib.Value = 6.2037e-5;
params.gamma_P_cabozantinib.Units = "dimensionless";
params.gamma_P_cabozantinib.Notes = "Estimated";
% Tumor volume fraction for cabozantinib
%params.gamma_T_cabozantinib.Value = 0.2448;
params.gamma_T_cabozantinib.Value = 0.002448;
params.gamma_T_cabozantinib.Units = "dimensionless";
params.gamma_T_cabozantinib.Notes = "PMID: 29687244,PMID: 27139820 (estimated)";
% Rate of diffusive transport of cabozantinib to the tumor compartment
params.gamma_LN_cabozantinib.Value = 0.0024;
params.gamma_LN_cabozantinib.Units = "dimensionless";
params.gamma_LN_cabozantinib.Notes = "Estimated";
%% PDGF module
% Degradation rate of PDGF
params.k_PDGF_deg.Value = 3.84;
params.k_PDGF_deg.Units = '1/day';
params.k_PDGF_deg.Notes = 'Hao et al. 10.1073/pnas.1413970111';
% NOTE: PDGF_50 is defined in the enhanced fibroblast module section (~line 1776)
% Old Hao et al. value of 0.6 nM removed to avoid silent overwrite.
%% fibroblast module
% fibroblast recruitment due to tumor expansion in the tumor compartment
params.k_psc_encounter.Value = 1e6;
params.k_psc_encounter.Units = "cell/(milliliter*day)";
params.k_psc_encounter.Notes = "Fitted to 145 +- 9.38 cells/0.785 mm^2 PMID: 19289585";
% fibroblast recruitment due to tumor expansion in the tumor compartment
params.k_psc_const.Value = 2e6;
params.k_psc_const.Units = "cell/milliliter";
params.k_psc_const.Notes = "Fitted to 145 +- 9.38 cells/0.785 mm^2 PMID: 19289585";
%% CAF Subtype Activation Rates (qPSC -> iCAF/myCAF/apCAF)
% TGFb favors myCAF; low TGFb favors iCAF (Biffi 2019 Cancer Discovery PMID: 30366930)
params.k_psc_activation_myCAF.Value = 0.4;
params.k_psc_activation_myCAF.Units = '1/day';
params.k_psc_activation_myCAF.Notes = 'qPSC->myCAF activation rate. TGFb-driven (Biffi 2019 PMID: 30366930). Reduced from 0.6 to maintain ~2:1 ratio with iCAF base rate.';
params.k_psc_activation_myCAF.derivedFrom = {'Biffi 2019 PMID: 30366930'};

params.k_psc_activation_iCAF.Value = 0.2;
params.k_psc_activation_iCAF.Units = '1/day';
params.k_psc_activation_iCAF.Notes = 'qPSC->iCAF BASE activation rate (before IL-6 amplification). Reduced from 0.4 to account for IL-6 feedback (Biffi 2019 PMID: 30366930).';
params.k_psc_activation_iCAF.derivedFrom = {'Biffi 2019 PMID: 30366930'};

params.k_psc_activation_apCAF.Value = 0.01;
params.k_psc_activation_apCAF.Units = '1/day';
params.k_psc_activation_apCAF.Notes = 'qPSC->apCAF activation rate. Constitutive low rate; apCAFs are rarest subtype ~2-5% of CAFs (Elyada 2019 PMID: 31197017).';
params.k_psc_activation_apCAF.derivedFrom = {'Elyada 2019 PMID: 31197017'};

%% CAF Subtype Interconversion
params.k_iCAF_to_myCAF.Value = 0.1;
params.k_iCAF_to_myCAF.Units = '1/day';
params.k_iCAF_to_myCAF.Notes = 'iCAF->myCAF interconversion rate. TGFb-driven plasticity (Biffi 2019 PMID: 30366930).';
params.k_iCAF_to_myCAF.derivedFrom = {'Biffi 2019 PMID: 30366930'};

params.k_myCAF_to_iCAF.Value = 0.05;
params.k_myCAF_to_iCAF.Units = '1/day';
params.k_myCAF_to_iCAF.Notes = 'myCAF->iCAF interconversion rate. Favored when TGFb drops (Biffi 2019 PMID: 30366930).';
params.k_myCAF_to_iCAF.derivedFrom = {'Biffi 2019 PMID: 30366930'};

% death rate of normal fibroblast in tumor compartment
params.k_qpsc_death.Value = 0.0165;
params.k_qpsc_death.Units = '1/day';
params.k_qpsc_death.Notes = '(Hao 2015, PMID: 25225370)';

%% CAF Subtype Death Rates
params.k_iCAF_death.Value = 0.0165;
params.k_iCAF_death.Units = '1/day';
params.k_iCAF_death.Notes = 'iCAF death rate, inherits from k_apsc_death (Hao 2015, PMID: 25225370).';
params.k_iCAF_death.derivedFrom = {'Hao 2015, PMID: 25225370'};

params.k_myCAF_death.Value = 0.0165;
params.k_myCAF_death.Units = '1/day';
params.k_myCAF_death.Notes = 'myCAF death rate, inherits from k_apsc_death (Hao 2015, PMID: 25225370).';
params.k_myCAF_death.derivedFrom = {'Hao 2015, PMID: 25225370'};

params.k_apCAF_death.Value = 0.025;
params.k_apCAF_death.Units = '1/day';
params.k_apCAF_death.Notes = 'apCAF death rate. Higher turnover for rare subtype (estimated).';
params.k_apCAF_death.derivedFrom = {'estimated'};

%% CAF Subtype Proliferation Rates
params.k_myCAF_prolif.Value = 0.15;
params.k_myCAF_prolif.Units = '1/day';
params.k_myCAF_prolif.Notes = 'myCAF proliferation rate. Inherits from k_apsc_prolif. Major source of CAF accumulation. NEEDS CALIBRATION.';
params.k_myCAF_prolif.derivedFrom = {};

params.k_iCAF_prolif.Value = 0.10;
params.k_iCAF_prolif.Units = '1/day';
params.k_iCAF_prolif.Notes = 'iCAF proliferation rate. Slightly lower than myCAF (less mitogenic). NEEDS CALIBRATION.';
params.k_iCAF_prolif.derivedFrom = {};

% Maximum CAF-to-cancer ratio (shared carrying capacity for all CAF subtypes)
params.f_stroma_max.Value = 3.0;
params.f_stroma_max.Units = 'dimensionless';
params.f_stroma_max.Notes = 'Max ratio of activated CAFs (aPSC_total) to cancer cells (C_total). Logistic term: (1 - aPSC_total/(f_stroma_max*C_total)). At f=3, allows up to 3:1 CAF:cancer ratio. PDAC stroma 50-80% by volume; typical CAF:cancer ratio 1-5:1.';
params.f_stroma_max.derivedFrom = {};

% PDGF secretion by cancer cells (PSC activator)
params.k_PDGF_sec.Value = 2e-11;
params.k_PDGF_sec.Units = 'nanomolarity*liter/(cell*day)';
params.k_PDGF_sec.Notes = 'Estimated from typical growth factor secretion rates. Cancer cells are major PDGF source in PDAC.';
% PDGF degradation/clearance rate
params.k_PDGF_deg.Value = 5.0;
params.k_PDGF_deg.Units = '1/day';
params.k_PDGF_deg.Notes = 'Based on PDGF-BB half-life ~2-5 hours in plasma (PMID: 2167330).';
% EC50 for PDGF-driven PSC activation
params.PDGF_50.Value = 0.1;
params.PDGF_50.Units = 'nanomolarity';
params.PDGF_50.Notes = 'Typical PDGFR signaling EC50. Synergizes with TGF-beta for PSC activation. NEEDS CALIBRATION.';
% EC50 for PDGF-driven aPSC proliferation
params.PDGF_50_prolif.Value = 0.2;
params.PDGF_50_prolif.Units = 'nanomolarity';
params.PDGF_50_prolif.Notes = 'May require higher PDGF concentration for proliferation vs activation. NEEDS CALIBRATION.';
% TGF-β secretion by myCAFs (major source in PDAC, creates positive feedback loop)
params.k_TGFb_sec_myCAF.Value = 2e-11;
params.k_TGFb_sec_myCAF.Units = 'nanomolarity*liter/(cell*day)';
params.k_TGFb_sec_myCAF.Notes = 'TGF-β secretion by myCAFs. myCAFs are the dominant TGF-β source in PDAC, creating positive feedback (Cancer->TGF-β->PSC activation->more TGF-β). Was k_TGFb_sec_apsc. (Calon 2015 PMID: 25957691; Pickup 2013 PMID: 24060861). NEEDS CALIBRATION.';
params.k_TGFb_sec_myCAF.derivedFrom = {'Calon 2015 PMID: 25957691', 'Pickup 2013 PMID: 24060861'};
% Molecular weight of ECM (effective, collagen type I)
params.MW_ECM.Value = 300.0;
params.MW_ECM.Units = 'kilodalton';
params.MW_ECM.Notes = "Effective MW for ECM (primarily collagen type I). Used for unit conversions.";
params.MW_ECM.derivedFrom = "Biochemistry reference (collagen type I ~300 kDa)";

% Secretion rate of ECM by qPSC in tumor compartment
params.k_ECM_qpsc_sec.Value = 1e-9;
params.k_ECM_qpsc_sec.Units = 'milligram/(cell*day)';
params.k_ECM_qpsc_sec.Notes = "ECM remodeling by quiescent PSCs (~1 pg/cell/day). qPSCs contribute <1% of total ECM production (myCAFs dominate). Calibrated to give ECM_level ~6-15 mg/mL at diagnosis (~3x normal pancreas collagen). Previous value (3.45e-7) from fabricated reference (Kim et al. PMID: 22205943).";
params.k_ECM_qpsc_sec.derivedFrom = {};
% Secretion rate of ECM by myCAFs in tumor compartment (was k_ECM_apsc_sec)
params.k_ECM_myCAF_sec.Value = 5e-9;
params.k_ECM_myCAF_sec.Units = 'milligram/(cell*day)';
params.k_ECM_myCAF_sec.Notes = "ECM secretion by myCAFs (~5 pg/cell/day). Dominant source of desmoplastic ECM. Calibrated to give ECM_level ~6-15 mg/mL at diagnosis (~3x normal pancreas collagen). Previous value (1.035e-6) from fabricated reference produced ECM_level ~835 mg/mL (50-100x too high).";
params.k_ECM_myCAF_sec.derivedFrom = {};
% Degradation rate of ECM in tumor compartment 1/day
params.k_ECM_deg.Value = 0.035;
params.k_ECM_deg.Units = '1/day';
params.k_ECM_deg.Notes = "ECM turnover rate (~20 day half-life). Reasonable for collagen in desmoplastic tissue. Previously attributed to Hao et al. (renal fibrosis paper, not PDAC).";
params.k_ECM_deg.derivedFrom = {};
% Current level of ECM density in the tumor
params.ECM_level.Value = 3;
params.ECM_level.Units = 'milligram/milliliter';
params.ECM_level.Notes = "Initially assigned as ECM base level (normal pancreas ~1-5 mg/mL). Model evolves ECM during evolve_to_diagnosis.";

% Base level of ECM density in the tumor
params.ECM_base.Value = 3;
params.ECM_base.Units = 'milligram/milliliter';
params.ECM_base.Notes = "Normal pancreas collagen content ~1-5 mg/mL. Previous value (60) was 18x inflated; Hao et al. reference was renal fibrosis, not PDAC.";
params.ECM_base.derivedFrom = {};

% Maximum level of ECM density in the tumor
params.ECM_max.Value = 100;
params.ECM_max.Units = 'milligram/milliliter';
params.ECM_max.Notes = "Maximum ECM density for severe desmoplasia saturation. Normal pancreas ~3 mg/mL, PDAC diagnosis ~6-15 mg/mL. Previous value (1500) was 50x inflated.";
params.ECM_max.derivedFrom = {};

% ECM FRACTION parameters (PRIMARY - directly comparable to histological stromal fraction)
% f_ECM = ECM_level / ECM_max represents desmoplasia severity (0=none, 1=max)
% Literature reports stromal fraction 50-80% in PDAC; this maps to f_ECM ~ 0.5-0.8

% Fraction of max ECM for 50% carrying capacity inhibition
params.f_ECM_50_Kmax.Value = 0.5;  % 50% of max desmoplasia
params.f_ECM_50_Kmax.Units = 'dimensionless';
params.f_ECM_50_Kmax.Notes = 'Desmoplasia severity (fraction of ECM_max) for 50% carrying capacity reduction. 0.5 = consistent with stroma-depletion worsening PDAC (Rhim 2014, Ozdemir 2014).';
% Derived: ECM_50_Kmax = f_ECM_50_Kmax * ECM_max (computed in module)
params.ECM_50_Kmax.Value = [];
params.ECM_50_Kmax.Units = 'milligram/milliliter';
params.ECM_50_Kmax.Notes = '(derived: f_ECM_50_Kmax * ECM_max)';
params.ECM_50_Kmax.Factors = ["f_ECM_50_Kmax", "ECM_max"];
params.ECM_50_Kmax.Equation = 'p(1)*p(2)';

% Stromal support of carrying capacity
% CAFs provide nutrients (glutamine, lipids), growth factors (HGF, FGF, IGF)
% k_stroma_support = 1.0: each CAF adds 1 cell to carrying capacity
% With ~1e6 CAFs at diagnosis, this adds ~1e6 to C_max (comparable to K)
params.k_stroma_support.Value = 1.0;
params.k_stroma_support.Units = 'dimensionless';
params.k_stroma_support.Notes = 'Stromal contribution to cancer carrying capacity. Each CAF adds k_stroma_support cells of carrying capacity via nutrient/growth factor provision.';
params.k_stroma_support.derivedFrom = {'Rhim 2014 PMID: 25171127', 'Ozdemir 2014 PMID: 25417103'};

% Fraction of max ECM for 50% T cell exhaustion
params.f_ECM_50_T_exh.Value = 0.186;  % 18.6% of max → ECM_50=18.6 mg/mL
params.f_ECM_50_T_exh.Units = 'dimensionless';
params.f_ECM_50_T_exh.Notes = 'Desmoplasia severity for 50% T cell exhaustion. At diagnosis ECM ~9.5 mg/mL, gives H ~0.34 (moderate effect).';
% Derived: ECM_50_T_exh = f_ECM_50_T_exh * ECM_max
params.ECM_50_T_exh.Value = [];
params.ECM_50_T_exh.Units = 'milligram/milliliter';
params.ECM_50_T_exh.Notes = '(derived: f_ECM_50_T_exh * ECM_max)';
params.ECM_50_T_exh.Factors = ["f_ECM_50_T_exh", "ECM_max"];
params.ECM_50_T_exh.Equation = 'p(1)*p(2)';

% Fraction of max ECM for 50% T cell motility reduction
params.f_ECM_50_T_mot.Value = 0.10;  % 10% of max → ECM_50=10 mg/mL
params.f_ECM_50_T_mot.Units = 'dimensionless';
params.f_ECM_50_T_mot.Notes = 'Desmoplasia severity for 50% T cell motility inhibition. At diagnosis ECM ~9.5 mg/mL, gives H ~0.49 (near midpoint). T cells more sensitive to ECM barriers than APCs.';
% Derived: ECM_50_T_mot = f_ECM_50_T_mot * ECM_max
params.ECM_50_T_mot.Value = [];
params.ECM_50_T_mot.Units = 'milligram/milliliter';
params.ECM_50_T_mot.Notes = '(derived: f_ECM_50_T_mot * ECM_max)';
params.ECM_50_T_mot.Factors = ["f_ECM_50_T_mot", "ECM_max"];
params.ECM_50_T_mot.Equation = 'p(1)*p(2)';
% Fraction of max ECM for 50% APC migration inhibition
params.f_ECM_50_APC_mig.Value = 0.15;  % 15% of max → ECM_50=15 mg/mL
params.f_ECM_50_APC_mig.Units = 'dimensionless';
params.f_ECM_50_APC_mig.Notes = 'Desmoplasia severity for 50% APC migration inhibition. At diagnosis ECM ~9.5 mg/mL, gives H ~0.39. Higher EC50 than T cells because DCs use podosome/MMP-dependent migration.';
params.f_ECM_50_APC_mig.derivedFrom = {};
% Derived: ECM_50_APC_mig = f_ECM_50_APC_mig * ECM_max
params.ECM_50_APC_mig.Value = [];
params.ECM_50_APC_mig.Units = 'milligram/milliliter';
params.ECM_50_APC_mig.Notes = '(derived: f_ECM_50_APC_mig * ECM_max)';
params.ECM_50_APC_mig.Factors = ["f_ECM_50_APC_mig", "ECM_max"];
params.ECM_50_APC_mig.Equation = 'p(1)*p(2)';

% Molecular weight of collagen (legacy parameter, use MW_ECM for new code)
params.ECM_MW.Value = 3e5;
params.ECM_MW.Units = 'gram/mole';
params.ECM_MW.Notes = 'Effective MW for ECM (primarily collagen type I). For new code, use params.MW_ECM (in kDa). 3e5 g/mole = 300 kDa';
params.ECM_MW.derivedFrom = 'Biochemistry reference (collagen type I ~300 kDa)';
% Effective ECM hydrogel density for volume calculation
% NOT pure collagen density (1.2 g/mL). This is the effective density such that
% V_T.ECM/ECM_density gives the total extracellular volume (interstitial fluid +
% collagen network). If ECM at ~10 mg/mL fills ~80% of tumor volume:
% effective_density = 10 mg/mL / 0.8 = 12.5 mg/mL = 0.0125 g/mL.
% This makes the ECM term account for the non-cellular volume fraction.
params.ECM_density.Value = 0.012;
params.ECM_density.Units = 'gram/milliliter';
params.ECM_density.Notes = 'Effective hydrated ECM density (not pure collagen). ECM term in V_T accounts for extracellular volume.';
% Exhaustion rate of T cell due to binding with ECM
params.k_Tcell_ECM.Value = 0.02;
params.k_Tcell_ECM.Units = '1/day';
params.k_Tcell_ECM.Notes = '(Fitted to Ma 2022 single cell data Texh fraction of all CD8+ T cell)';
% vol_qPSC_cell
params.vol_qPSCcell.Value = 1600;
params.vol_qPSCcell.Units = 'micrometer^3/cell';
params.vol_qPSCcell.Notes = 'https://doi.org/10.1016/B0-12-370879-6' ;
% CAF subtype cell volumes (all inherit from vol_aPSCcell initially)
params.vol_iCAFcell.Value = 1600;
params.vol_iCAFcell.Units = 'micrometer^3/cell';
params.vol_iCAFcell.Notes = 'iCAF cell volume. Same as original vol_aPSCcell.';
params.vol_iCAFcell.derivedFrom = {};

params.vol_myCAFcell.Value = 1600;
params.vol_myCAFcell.Units = 'micrometer^3/cell';
params.vol_myCAFcell.Notes = 'myCAF cell volume. Same as original vol_aPSCcell.';
params.vol_myCAFcell.derivedFrom = {};

params.vol_apCAFcell.Value = 1600;
params.vol_apCAFcell.Units = 'micrometer^3/cell';
params.vol_apCAFcell.Notes = 'apCAF cell volume. Same as original vol_aPSCcell.';
params.vol_apCAFcell.derivedFrom = {};

%% CXCL12 Module Parameters (T Cell Exclusion - Critical for PDAC)
% CXCL12 secretion rate by iCAFs (reassigned from myCAF based on scRNA-seq)
params.k_CXCL12_sec_iCAF.Value = 1e-10;
params.k_CXCL12_sec_iCAF.Units = 'nanomolarity*liter/(cell*day)';
params.k_CXCL12_sec_iCAF.Notes = 'CXCL12/SDF-1 secretion by iCAFs. Reassigned from myCAF: scRNA-seq consistently shows CXCL12 as iCAF marker (Elyada 2019 PMID: 31197017, Ogawa 2021 PMID: 33504555). T cell exclusion via CXCR4 signaling (Feig 2013 PMID: 24101459).';
params.k_CXCL12_sec_iCAF.derivedFrom = {'Elyada 2019 PMID: 31197017', 'Ogawa 2021 PMID: 33504555', 'Feig 2013 PMID: 24101459'};
% CXCL12 secretion rate by tumor cells
params.k_CXCL12_sec_cancer.Value = 5e-11;
params.k_CXCL12_sec_cancer.Units = 'nanomolarity*liter/(cell*day)';
params.k_CXCL12_sec_cancer.Notes = 'CXCL12 secretion by PDAC tumor cells. Lower per-cell rate than aPSCs but significant due to tumor mass. Makes T cell exclusion partially tumor-autonomous (Feig et al. 2013 PNAS PMID: 24101459).';
params.k_CXCL12_sec_cancer.derivedFrom = {};
% CXCL12 degradation/clearance rate
params.k_CXCL12_deg.Value = 2.0;
params.k_CXCL12_deg.Units = '1/day';
params.k_CXCL12_deg.Notes = 'CXCL12 degradation rate. Chemokine half-lives typically 4-12 hours (Proudfoot et al. 2003 PMID: 12646643).';
% EC50 for CXCL12-mediated T cell exclusion
params.CXCL12_50_Texcl.Value = 2.0;
params.CXCL12_50_Texcl.Units = 'nanomolarity';
params.CXCL12_50_Texcl.Notes = 'CXCR4 receptor affinity for CXCL12 as concentration threshold. CRITICAL PARAMETER - tune to achieve PDAC immune desert phenotype (CD8/Cancer ~1e-4 to 1e-3). Low EC50 = high receptor sensitivity.';

%% IL-6 Module Parameters (Myeloid Immunosuppression)
% IL-6 secretion rate by iCAFs (was k_IL6_sec_apsc)
params.k_IL6_sec_iCAF.Value = 4e-11;
params.k_IL6_sec_iCAF.Units = 'nanomolarity*liter/(cell*day)';
params.k_IL6_sec_iCAF.Notes = 'IL-6 secretion by iCAFs. Was k_IL6_sec_apsc. iCAFs are the major IL-6 source in PDAC (Elyada 2019 PMID: 31197017; Mace 2018 PMID: 29196415).';
params.k_IL6_sec_iCAF.derivedFrom = {'Elyada 2019 PMID: 31197017', 'Mace 2018 PMID: 29196415'};
% IL-6 degradation rate
params.k_IL6_deg.Value = 10.0;
params.k_IL6_deg.Units = '1/day';
params.k_IL6_deg.Notes = 'IL-6 degradation/clearance rate. Half-life ~100 minutes in circulation (Castell et al. 1988 PMID: 2455694).';
% EC50 for IL-6 enhancement of MDSC recruitment
% All three IL-6 EC50s harmonized to 3.3x total spread (was 50x).
% IL-6R/gp130/STAT3 Kd ~1 nM, functional EC50 0.01-0.1 nM due to
% receptor clustering. MDSCs most sensitive (high gp130 expression).
params.IL6_50_MDSC.Value = 0.06;
params.IL6_50_MDSC.Units = 'nanomolarity';
params.IL6_50_MDSC.Notes = 'IL-6R/gp130 signaling EC50 for MDSC recruitment. MDSCs are most IL-6-sensitive. Raised from 0.02 to 0.06 to avoid permanent saturation at baseline IL-6 ~0.09 nM.';
params.IL6_50_MDSC.derivedFrom = {};
% EC50 for IL-6 promotion of M2 macrophage polarization
params.IL6_50_M2.Value = 0.20;
params.IL6_50_M2.Units = 'nanomolarity';
params.IL6_50_M2.Notes = 'STAT3 activation via IL-6 promoting M2 polarization. Least sensitive of the three IL-6 targets (M2 polarization primarily driven by IL-10/TGFb; IL-6 is secondary). Lowered from 1.0 to match model IL-6 range.';
params.IL6_50_M2.derivedFrom = {};
% EC50 for IL-6 autocrine feedback on iCAF phenotype
params.IL6_50_iCAF.Value = 0.10;
params.IL6_50_iCAF.Units = 'nanomolarity';
params.IL6_50_iCAF.Notes = 'EC50 for IL-6/JAK/STAT3 autocrine feedback promoting iCAF phenotype. Lowered from 0.3 (which assumed IL-6 0.5-2 nM) to match actual model IL-6 ~0.09 nM after stromal recalibration.';
params.IL6_50_iCAF.derivedFrom = {};
% Fold-enhancement of iCAF activation/interconversion by IL-6
params.f_IL6_iCAF.Value = 3.0;
params.f_IL6_iCAF.Units = 'dimensionless';
params.f_IL6_iCAF.Notes = 'Max fold-enhancement of iCAF formation by IL-6 autocrine feedback. At saturating IL-6, rate is (1+f_IL6_iCAF)=4x baseline (Biffi 2019 PMID: 30366930).';
params.f_IL6_iCAF.derivedFrom = {'Biffi 2019 PMID: 30366930'};

%% Angiogenic Factor Production by myCAFs
% VEGF secretion by myCAFs (was k_vas_apsc_sec)
params.k_vas_myCAF_sec.Value = 8.5e-6;
params.k_vas_myCAF_sec.Units = 'picogram/(cell*day)';
params.k_vas_myCAF_sec.Notes = 'Angiogenic factor (VEGF) secretion by myCAFs. Was k_vas_apsc_sec. ~50% of M2 macrophage rate (k_vas_Msec = 1.7e-5).';
params.k_vas_myCAF_sec.derivedFrom = {};

%% Initial Condition Parameters for PSC Populations
% Normal pancreas PSC density
params.PSC_density_normal.Value = 0.04;
params.PSC_density_normal.Units = 'dimensionless';
params.PSC_density_normal.Notes = 'Ratio of PSCs (pancreatic stellate cells) to total cells in normal pancreas. Literature estimates 2-7% (Apte et al. 2012 PMID: 15286120). Use 4% as baseline.';
% Baseline aPSC activation fraction
params.aPSC_fraction_baseline.Value = 0.20;
params.aPSC_fraction_baseline.Units = 'dimensionless';
params.aPSC_fraction_baseline.Notes = 'Fraction of PSCs that are activated (aPSC/total PSC) at baseline PDAC. Highly variable (10-80%). KEY CALIBRATION TARGET - adjust to match αSMA+ cell density in patient biopsies. 20% is moderate baseline estimate.';

% Treg-specific proliferation and death rates (required by Treg_module)
params.k_Treg_pro.Value = 0.05;
params.k_Treg_pro.Units = '1/day';
params.k_Treg_pro.Notes = 'Treg proliferation rate - lower than conventional CD4+ for homeostatic maintenance';
params.k_Treg_pro.derivedFrom = {};
params.k_Treg_death.Value = 0.1;
params.k_Treg_death.Units = '1/day';
params.k_Treg_death.Notes = 'Treg death rate - similar to conventional CD4+ for balanced homeostasis';
params.k_Treg_death.derivedFrom = {};
% Tumor-local Treg proliferation rate
params.k_Treg_pro_tumor.Value = 0.3;
params.k_Treg_pro_tumor.Units = '1/day';
params.k_Treg_pro_tumor.Notes = 'Tumor-local Treg proliferation rate. Tregs are highly proliferative in PDAC TME (Ki67+ 30-60%, implying 0.2-0.5/day). Logistic carrying capacity (rho_Treg_max * V_T) prevents unbounded growth. PMID: 28007400 (Balli 2017), PMID: 29089587 (Plitas 2016).';
params.k_Treg_pro_tumor.derivedFrom = {'PMID: 28007400', 'PMID: 29089587'};
% Maximum Treg density in tumor (carrying capacity for tumor-local proliferation)
params.rho_Treg_max.Value = 2e7;
params.rho_Treg_max.Units = 'cell/milliliter';
params.rho_Treg_max.Notes = 'Maximum Treg density in tumor. Logistic carrying capacity K = rho_Treg_max * V_T (density-limited, grows with tumor). Estimated from IHC Treg densities in PDAC (50-500 cells/HPF, volumetric ~3e6-3e7 cells/mL). Increased from 1e7 to 2e7 to match Golesworthy 2022 CD8:Treg ratio ~3 in HR/MMR-intact PDAC.';
params.rho_Treg_max.derivedFrom = {};
% Fraction of naturally-occurring Tregs
params.f_nTreg.Value = 0.7;
params.f_nTreg.Units = 'dimensionless';
params.f_nTreg.Notes = 'Fraction of Tregs that are naturally-occurring (antigen-independent) vs induced (antigen-dependent)';


% IL2 Consumption Weighting Factors
params.w_IL2_CD8.Value = 1.0;
params.w_IL2_CD8.Units = 'dimensionless';
params.w_IL2_CD8.Notes = 'IL-2 consumption weight for CD8 cells (CD8 << Treg)';
params.w_IL2_Treg.Value = 1.0;
params.w_IL2_Treg.Units = 'dimensionless';
params.w_IL2_Treg.Notes = 'IL-2 consumption weight for Treg cells (Treg dominant)';

%% GVAX Parameters
params.k_GVAX_clearance.Value = 0.1;
params.k_GVAX_clearance.Units = '1/day';
params.k_GVAX_clearance.Notes = 'GVAX cell clearance rate from tumor';

% GM-CSF production and degradation
params.k_GMCSF_prod.Value = 1e-8;
params.k_GMCSF_prod.Units = 'nanomolarity/cell/day';
params.k_GMCSF_prod.Notes = 'GM-CSF production rate per GVAX cell per day';

params.k_GMCSF_deg.Value = 5.0;
params.k_GMCSF_deg.Units = '1/day';
params.k_GMCSF_deg.Notes = 'GM-CSF degradation/clearance rate (half-life ~3 hours)';

% GM-CSF EC50 (still used for injection site effects)
params.EC50_GMCSF.Value = 0.5;
params.EC50_GMCSF.Units = 'nanomolarity';
params.EC50_GMCSF.Notes = 'EC50 for GM-CSF-mediated APC recruitment and maturation';

%% GVAX Intradermal Injection Site Parameters
params.k_APC_recruit_ID.Value = 1e5;
params.k_APC_recruit_ID.Units = 'cell/day';
params.k_APC_recruit_ID.Notes = 'APC recruitment rate to intradermal injection site';

% APC maturation at injection site
params.k_APC_mature_ID.Value = 0.7;
params.k_APC_mature_ID.Units = '1/day';
params.k_APC_mature_ID.Notes = 'APC maturation rate at injection site';

% APC migration from injection site to lymph nodes
params.k_APC_mig_ID_LN.Value = 0.7;
params.k_APC_mig_ID_LN.Units = '1/day';
params.k_APC_mig_ID_LN.Notes = 'APC migration rate from injection site to lymph nodes';

% APC death at injection site
params.k_APC_death_ID.Value = 0.1;
params.k_APC_death_ID.Units = '1/day';
params.k_APC_death_ID.Notes = 'APC death rate at injection site';

% Antigen consumption per APC maturation (replaces separate uptake kinetics)
params.sigma_P1_per_mAPC.Value = 1e-9;
params.sigma_P1_per_mAPC.Units = 'nanomole/cell';
params.sigma_P1_per_mAPC.Notes = 'Antigen consumed per APC maturation event at injection site';

% EC50 for antigen-dependent APC maturation
params.EC50_P1_mature.Value = 10.0;
params.EC50_P1_mature.Units = 'nanomolarity';
params.EC50_P1_mature.Notes = 'EC50 for antigen-dependent APC maturation';

% Injection site volume
params.V_ID_volume.Value = 1e-4;
params.V_ID_volume.Units = 'liter';
params.V_ID_volume.Notes = 'Volume of intradermal injection site (~0.1 mL)';

% APC capacity and baseline recruitment at injection site
params.K_APC_ID.Value = 1e6;
params.K_APC_ID.Units = 'cell';
params.K_APC_ID.Notes = 'Maximum APC capacity at injection site';

params.k_APC_recruit0.Value = 1e2;
params.k_APC_recruit0.Units = 'cell/day';
params.k_APC_recruit0.Notes = 'Baseline APC recruitment rate to injection site';

% Separate mature APC death rate
params.k_mAPC_death_ID.Value = 0.7;
params.k_mAPC_death_ID.Units = '1/day';
params.k_mAPC_death_ID.Notes = 'Mature APC death rate at injection site';

% Antigen yield and degradation
params.y_Ag_per_cell.Value = 1.7e-8;
params.y_Ag_per_cell.Units = 'nanomole/cell';
params.y_Ag_per_cell.Notes = 'Antigen yield per GVAX cell death';

params.k_P1_deg_ID.Value = 10.0;
params.k_P1_deg_ID.Units = '1/day';
params.k_P1_deg_ID.Notes = 'Antigen degradation/drainage rate at injection site';

% APC migration saturation parameter
params.K_mig.Value = 1e5;
params.K_mig.Units = 'cell';
params.K_mig.Notes = 'Saturation constant for APC migration to lymph nodes';

% Cyclophosphamide parameters (low-dose for Treg depletion)
params.k_Cy_clear.Value = 0.5;  % 1/day (Cy half-life ~12-24 hours)
params.k_Cy_clear.Units = "1/day";
params.k_Cy_clear.Notes = "Cyclophosphamide clearance rate";

params.k_Cy_Treg_deplete.Value = 0.5;  % 1/day (depletion rate at saturating Cy)
params.k_Cy_Treg_deplete.Units = "1/day";
params.k_Cy_Treg_deplete.Notes = "Maximum Treg depletion rate by cyclophosphamide";

params.Cy_50_Treg.Value = 50;  % mg (EC50 for Treg depletion)
params.Cy_50_Treg.Units = "milligram";
params.Cy_50_Treg.Notes = "Cyclophosphamide concentration for 50% Treg depletion";

%% CCL5/CCR5-Mediated Treg Recruitment Parameters
% Based on: Tan et al. (2017) Oncogene - Cancer-FOXP3 directly activates CCL5
%           to recruit FOXP3+ Treg cells in PDAC
% See also: Huffman et al. (2022) J Immunother Cancer - CCR2/CCR5 inhibition

% CCL5 secretion rate by cancer cells
% PDAC cancer cells express FOXP3 which activates CCL5 transcription
% Similar magnitude to CCL2 secretion (k_CCL2_sec = 1.7e-12 nanomole/cell/day)
params.k_CCL5_sec.Value = 2e-12;
params.k_CCL5_sec.Units = 'nanomole/cell/day';
params.k_CCL5_sec.Notes = 'CCL5 secretion rate by PDAC cancer cells. Cancer-FOXP3 activates CCL5 transcription (Tan 2017, DOI: 10.1038/onc.2016.458)';
params.k_CCL5_sec.derivedFrom = {};

% CCL5 degradation rate
% Chemokine half-life typically 1-4 hours; similar to CCL2 (k_CCL2_deg = 0.06/hour = 1.44/day)
params.k_CCL5_deg.Value = 1.5;
params.k_CCL5_deg.Units = '1/day';
params.k_CCL5_deg.Notes = 'CCL5 degradation rate. Chemokine half-life ~1-4 hours (similar to CCL2)';
params.k_CCL5_deg.derivedFrom = {};

% Half-maximal CCL5 concentration for CCR5-mediated Treg recruitment
% CCR5 EC50 for CCL5 binding ~0.1-1 nM (similar to CCL2_50 = 0.23 nM)
params.CCL5_50_Treg.Value = 0.15;
params.CCL5_50_Treg.Units = 'nanomolarity';
params.CCL5_50_Treg.Notes = 'Half-maximal CCL5 for Treg recruitment via CCR5. CCR5-CCL5 Kd ~0.1-1 nM. Lowered from 0.3 to match model CCL5 ~0.09 nM.';
params.CCL5_50_Treg.derivedFrom = {};

% CCR5-dependent Treg recruitment rate (additional to baseline q_Treg_T_in)
% Tregs express CCR5 while CD8 T cells lack CCR5, providing selective recruitment
% Set to ~2x baseline q_Treg_T_in (5.8e-05) to significantly enhance Treg infiltration
params.k_CCR5_Treg_rec.Value = 1e-04;
params.k_CCR5_Treg_rec.Units = '1/(centimeter^3*minute)';
params.k_CCR5_Treg_rec.Notes = 'CCR5-dependent Treg recruitment rate. CCR5 knockdown significantly decreases Treg infiltration in PDAC (Tan 2017). Rate ~2x baseline to provide strong selective Treg recruitment';
params.k_CCR5_Treg_rec.derivedFrom = {};

% CCL5 secretion rate by iCAFs (was k_CCL5_sec_apsc)
% iCAFs secrete CCL5 in addition to cancer cells, contributing to Treg recruitment
params.k_CCL5_sec_iCAF.Value = 1e-12;
params.k_CCL5_sec_iCAF.Units = 'nanomole/cell/day';
params.k_CCL5_sec_iCAF.Notes = 'CCL5 secretion rate by iCAFs. Was k_CCL5_sec_apsc. CCL5 is inflammatory -> iCAF attribution.';
params.k_CCL5_sec_iCAF.derivedFrom = {'estimated'};

%% apCAF-Specific Parameters (Tolerogenic Antigen Presentation)
% apCAFs express MHC-II and present tumor antigen tolerogenically (Elyada 2019)
params.k_P1_up_apCAF.Value = 1.44;
params.k_P1_up_apCAF.Units = '1/(cell*day)';
params.k_P1_up_apCAF.Notes = 'Antigen uptake rate by apCAFs. ~0.1x of k_up (14.4); less efficient than professional APCs (Elyada 2019 PMID: 31197017).';
params.k_P1_up_apCAF.derivedFrom = {'Elyada 2019 PMID: 31197017'};

params.k_apCAF_Treg.Value = 0.5;
params.k_apCAF_Treg.Units = '1/day';
params.k_apCAF_Treg.Notes = 'Max Th-to-Treg conversion rate via apCAF tolerogenic presentation (Elyada 2019 PMID: 31197017).';
params.k_apCAF_Treg.derivedFrom = {'Elyada 2019 PMID: 31197017'};

params.K_apCAF_Treg.Value = 1e6;
params.K_apCAF_Treg.Units = 'cell';
params.K_apCAF_Treg.Notes = 'Half-max apCAF count for saturation of tolerogenic Treg induction.';
params.K_apCAF_Treg.derivedFrom = {'estimated'};

params.P1_50_apCAF.Value = 1e-12;
params.P1_50_apCAF.Units = 'molarity';
params.P1_50_apCAF.Notes = 'EC50 for antigen-dependent Treg induction by apCAFs.';
params.P1_50_apCAF.derivedFrom = {'estimated'};

%% Hypoxia-HIF-VEGF Feedback Parameters
% PDAC is among the most hypoxic solid tumors (median pO2 ~2.7 mmHg).
% These parameters control the hypoxia-HIF-VEGF positive feedback loop
% and downstream immunosuppressive effects (PD-L1, M2 polarization).

% Normal tissue pO2 (mmHg, stored dimensionless)
params.pO2_normal.Value = 50;
params.pO2_normal.Units = 'millimeter_mercury';
params.pO2_normal.Notes = 'Normal tissue oxygen partial pressure (~50 mmHg). Fixed reference value.';
params.pO2_normal.derivedFrom = {'Vaupel 2007 PMID: 17440854'};

% O2 demand per cell (calibrated so baseline pO2 ≈ 2.7 mmHg)
params.k_O2_demand.Value = 0.29;
params.k_O2_demand.Units = 'dimensionless';
params.k_O2_demand.Notes = 'O2 consumption coefficient per metabolically active cell. Recalibrated: with K~5e8, cell_demand~4.9e9, VEGF~2700, VEGF_norm_50=500 -> pO2 ≈ 2.7 mmHg. Previous value (0.12) was calibrated assuming VEGF=1e5 pg/mL but model produces ~2700.';
params.k_O2_demand.derivedFrom = {'calibrated to Koong 2000 PMID: 11072146'};

% VEGF level for half-max vascular aberration
params.VEGF_norm_50.Value = 500;
params.VEGF_norm_50.Units = 'picogram/milliliter';
params.VEGF_norm_50.Notes = 'VEGF concentration at which vascular quality is 50% degraded. Reduced from 5000 to 500: model tracks compartment-average VEGF (~2700 pg/mL) but local peri-vascular concentrations are 10-100x higher due to VEGF-A165 binding to ECM heparan sulfate. Lowering VEGF_norm_50 corrects this scale mismatch so VEGF functionally drives vascular dysfunction. Appears in pO2, glucose, and lactate clearance equations.';
params.VEGF_norm_50.derivedFrom = {'Jain 2005 PMID: 15706353'};

% pO2 for half-max HIF activation
params.pO2_50.Value = 7;
params.pO2_50.Units = 'millimeter_mercury';
params.pO2_50.Notes = 'pO2 at which HIF-1alpha is half-maximally active. HIF stabilization begins ~10 mmHg, half-max ~5-10 mmHg.';
params.pO2_50.derivedFrom = {'Jiang 1996 PMID: 8665852'};

% Hill coefficient for HIF switch
params.n_HIF.Value = 2;
params.n_HIF.Units = 'dimensionless';
params.n_HIF.Notes = 'Hill coefficient for HIF-1alpha inverse Hill function. Moderate cooperativity.';
params.n_HIF.derivedFrom = {'estimated'};

% HIF-driven VEGF secretion rate (~3x basal k_vas_Csec)
params.k_VEGF_HIF.Value = 3.3e-4;
params.k_VEGF_HIF.Units = 'picogram/(cell*day)';
params.k_VEGF_HIF.Notes = 'HIF-driven VEGF secretion rate per cancer cell. ~3x basal k_vas_Csec (1.1e-4). Creates positive feedback: low pO2 -> HIF -> more VEGF -> aberrant vasculature -> lower pO2.';
params.k_VEGF_HIF.derivedFrom = {'Forsythe 1996 PMID: 8599938'};

% HIF-driven PD-L1 upregulation rate
params.k_PDL1_HIF.Value = 2.5e4;
params.k_PDL1_HIF.Units = 'molecule/day';
params.k_PDL1_HIF.Notes = 'HIF-driven PD-L1 synthesis rate on cancer cells. ~50% of IFNg-driven k_out_PDL1. Constitutive (IFNg-independent), persists under anti-PD-1.';
params.k_PDL1_HIF.derivedFrom = {'Barsoum 2014 PMID: 25378023', 'Noman 2014 PMID: 25428506'};

% Max fold-increase PD-L1 from HIF
params.r_PDL1_HIF.Value = 3;
params.r_PDL1_HIF.Units = 'dimensionless';
params.r_PDL1_HIF.Notes = 'Maximum fold-increase of PD-L1 from HIF-driven upregulation (ceiling). Lower than IFNg ceiling (r_PDL1_IFNg=6) since HIF is constitutive.';
params.r_PDL1_HIF.derivedFrom = {'Barsoum 2014 PMID: 25378023'};

%% Metabolic Competition (Glucose/Lactate) Parameters

% Normal tissue glucose concentration (micromolarity)
params.glc_normal.Value = 1225;
params.glc_normal.Units = 'micromolarity';
params.glc_normal.Notes = 'Normal pancreas tissue glucose concentration (1225 uM = 1.225 mM). From Battini 2017 HR-MAS NMR: PP glucose = 1.2247 nmol/mg, assuming tissue density ~1 g/mL.';
params.glc_normal.derivedFrom = {'Battini 2017 PMID: 28366159'};

% Glucose consumption coefficient per cancer cell
params.k_glc_tumor.Value = 0.15;
params.k_glc_tumor.Units = 'dimensionless';
params.k_glc_tumor.Notes = 'Glucose consumption coefficient per cancer cell. PDAC cells consume ~10x more glucose than normal cells (Warburg effect). Calibrated so that C_total~5e4 depletes glucose to ~0.3 (moderate depletion).';
params.k_glc_tumor.derivedFrom = {'Vander Heiden 2009 PMID: 19460998'};

% Glucose consumption coefficient per immune cell
params.k_glc_immune.Value = 0.02;
params.k_glc_immune.Units = 'dimensionless';
params.k_glc_immune.Notes = 'Glucose consumption coefficient per immune/stromal cell. ~7x lower than tumor cells: activated T cells are glycolytic but less so than cancer cells.';
params.k_glc_immune.derivedFrom = {'Chang 2013 PMID: 23890059'};

% Glucose level for half-max T cell effector function
params.glc_50_Teff.Value = 500;
params.glc_50_Teff.Units = 'micromolarity';
params.glc_50_Teff.Notes = 'Tissue glucose for half-max T cell impairment (500 uM ~ 40% of normal tissue glucose 1225 uM). T cells require ~1 mM glucose for optimal IFNg production.';
params.glc_50_Teff.derivedFrom = {'Chang 2015 PMID: 26073943', 'Battini 2017 PMID: 28366159'};

% Hill coefficient for glucose-T cell function
params.n_glc_Teff.Value = 2;
params.n_glc_Teff.Units = 'dimensionless';
params.n_glc_Teff.Notes = 'Hill coefficient for glucose dependence of T cell function. Moderate cooperativity — sharper threshold than n=1.';
params.n_glc_Teff.derivedFrom = {'estimated'};

% Glucose EC50 for cancer cell proliferation (Warburg-adapted)
% Lower than glc_50_Teff (500 µM) because cancer cells express GLUT1, HK2
% At normal glucose (1225 µM): H_glc_C = 1225/(250+1225) = 0.83 (minimal limitation)
% At 50% depletion (612 µM): H_glc_C = 612/(250+612) = 0.71 (modest limitation)
% At severe depletion (100 µM): H_glc_C = 100/(250+100) = 0.29 (strong limitation)
params.glc_50_C.Value = 250;
params.glc_50_C.Units = 'micromolarity';
params.glc_50_C.Notes = 'Glucose EC50 for cancer cell proliferation. Lower than glc_50_Teff (500 uM) reflecting Warburg adaptation (GLUT1 overexpression).';
params.glc_50_C.derivedFrom = {'Hay 2016 PMID: 27903985', 'Halbrook 2019 PMID: 31039303'};

% Lactate secretion rate per cancer cell
% PDAC cells produce ~20.8 fmol/cell/hr (Daemen 2015)
% = 20.8e-9 µmol/cell/hr × 24 hr/day = 5e-7 µmol/cell/day
% Previous value 5e-4 was 1000x too high (unit conversion error: fmol vs pmol)
params.k_lac_Csec.Value = 5e-7;
params.k_lac_Csec.Units = 'micromole/cell/day';
params.k_lac_Csec.Notes = 'Lactate production rate per cancer cell (Warburg metabolism). PDAC cells produce ~20.8 fmol/cell/hr lactate = 5e-7 umol/(cell*day).';
params.k_lac_Csec.derivedFrom = {'Daemen 2015 PMID: 26258849'};

% Lactate clearance rate (well-perfused reference, modulated by pO2/pO2_normal)
% Effective clearance = k_lac_clear * pO2/pO2_normal. At diagnosis pO2/pO2_normal
% ~0.05, giving effective rate ~0.6/day (half-life ~27h in hypoxic PDAC TME).
% In normal tissue (pO2/pO2_normal=1), half-life ~1.3h. Previous value 3.0/day
% used a separate VEGF impairment factor (f_VEGF_lac); now unified via pO2
% which captures K, demand, and VEGF.
params.k_lac_clear.Value = 12.5;
params.k_lac_clear.Units = '1/day';
params.k_lac_clear.Notes = 'Lactate clearance rate (well-perfused reference). Effective = k_lac_clear * pO2/pO2_normal (~0.6/day at diagnosis).';
params.k_lac_clear.derivedFrom = {};

% Lactate concentration for half-max M2 polarization drive
params.lac_50_M2.Value = 16000;
params.lac_50_M2.Units = 'micromolarity';
params.lac_50_M2.Notes = 'Total tissue lactate for half-max M2 polarization (16 mM = 11 mM baseline + 5 mM in vitro EC50). V_T.lactate represents total tissue lactate (baseline ~11 mM, Battini 2017), so EC50 is shifted up from the in vitro value.';
params.lac_50_M2.derivedFrom = {'Colegio 2014 PMID: 25329566', 'Battini 2017 PMID: 28366159'};

% Lactate concentration for half-max T cell suppression
params.lac_50_Teff.Value = 21000;
params.lac_50_Teff.Units = 'micromolarity';
params.lac_50_Teff.Notes = 'Total tissue lactate for half-max T cell and NK suppression (21 mM = 11 mM baseline + 10 mM in vitro EC50). V_T.lactate represents total tissue lactate, so EC50 is shifted up from the in vitro value.';
params.lac_50_Teff.derivedFrom = {'Brand 2016 PMID: 27001314', 'Battini 2017 PMID: 28366159'};

% HIF-driven glycolysis amplification
params.f_HIF_glycolysis.Value = 2.0;
params.f_HIF_glycolysis.Units = 'dimensionless';
params.f_HIF_glycolysis.Notes = 'Fold-increase in glycolytic rate (and lactate production) from HIF-1a activation. HIF upregulates LDHA, HK2, GLUT1. PDAC cells show 2-5x increase in glycolysis under hypoxia.';
params.f_HIF_glycolysis.derivedFrom = {'Semenza 2010 PMID: 20144953', 'Halbrook 2023 PMID: 36807465'};
%% CXCL9/10 Chemotaxis Parameters
% IFNg-induced CXCR3 ligands (CXCL9/CXCL10 lumped) drive T cell and NK
% recruitment to inflamed tumors. Creates trafficking-level positive feedback:
% T cells -> IFNg -> CXCL9/10 -> CXCR3 recruitment -> more T cells.

% CXCL9/10 secretion rate per producing cell (tumor, M1, cDC1)
params.k_CXCL9_sec.Value = 5e-12;
params.k_CXCL9_sec.Units = 'nanomole/cell/day';
params.k_CXCL9_sec.Notes = 'CXCL9/10 secretion rate. Similar magnitude to k_CCL5_sec (2e-12) and k_CCL2_sec (1.7e-12); CXC chemokines secreted at comparable rates.';
params.k_CXCL9_sec.derivedFrom = {};

% CXCL9/10 degradation rate
% CXC chemokine half-life ~4 hours (Proudfoot 2003 PMID: 12646643)
params.k_CXCL9_deg.Value = 4.0;
params.k_CXCL9_deg.Units = '1/day';
params.k_CXCL9_deg.Notes = 'CXCL9/10 degradation rate. CXC chemokine half-life ~4h (Proudfoot 2003 PMID: 12646643).';
params.k_CXCL9_deg.derivedFrom = {'Proudfoot 2003 PMID: 12646643'};

% IFNg EC50 for CXCL9/10 induction via JAK-STAT1
params.IFNg_50_CXCL9.Value = 0.05;
params.IFNg_50_CXCL9.Units = 'nanomolarity';
params.IFNg_50_CXCL9.Notes = 'IFNg EC50 for CXCL9/10 induction. Higher than IFNg_50 (2.9 pM for macrophage effects); CXCL9 requires strong JAK-STAT1 signaling.';
params.IFNg_50_CXCL9.derivedFrom = {};

% CXCR3 Kd for CXCL9 binding (~1-10 nM)
params.CXCL9_50_Trec.Value = 1.0;
params.CXCL9_50_Trec.Units = 'nanomolarity';
params.CXCL9_50_Trec.Notes = 'Half-maximal CXCL9/10 for CXCR3-mediated recruitment. CXCR3 Kd ~1-10 nM (Mikucki 2015 PMID: 26056112).';
params.CXCL9_50_Trec.derivedFrom = {'Mikucki 2015 PMID: 26056112'};

% CXCR3-dependent CD8 T cell recruitment rate (additive to baseline q_CD8_T_in)
% ~0.5x q_CD8_T_in (5.8e-05); CXCL9 roughly doubles recruitment at saturation
params.k_CXCR3_rec.Value = 3e-05;
params.k_CXCR3_rec.Units = '1/(centimeter^3*minute)';
params.k_CXCR3_rec.Notes = 'CXCR3-dependent CD8 T cell recruitment rate. ~0.5x q_CD8_T_in; CXCL9 roughly doubles CD8 recruitment at saturation.';
params.k_CXCR3_rec.derivedFrom = {};

% CXCR3-dependent NK cell recruitment rate (additive to baseline k_NK_rec)
% ~0.5x k_NK_rec (1e4); NK cells also express CXCR3
params.k_CXCR3_NK_rec.Value = 1e4;
params.k_CXCR3_NK_rec.Units = 'cell/(milliliter*day)';
params.k_CXCR3_NK_rec.Notes = 'CXCR3-dependent NK recruitment rate. ~1x k_NK_rec (1e4); NK CXCR3 boost at CXCL9 saturation.';
params.k_CXCR3_NK_rec.derivedFrom = {};

%% Gemcitabine PK Parameters (Jiang 2008, PMID: 17961191)
% Clearance from central compartment
% 2.7 L/min = 162 L/h (population mean, 31% BSV)
params.CL_gem.Value = 162;
params.CL_gem.Units = 'liter/hour';
params.CL_gem.Notes = '(Jiang 2008, PMID: 17961191)';
params.CL_gem.derivedFrom = {'Jiang 2008 PMID: 17961191'};
% Central volume of distribution
params.Vc_gem.Value = 15;
params.Vc_gem.Units = 'liter';
params.Vc_gem.Notes = '(Jiang 2008, PMID: 17961191)';
params.Vc_gem.derivedFrom = {'Jiang 2008 PMID: 17961191'};
% Peripheral volume of distribution
params.Vp_gem.Value = 15;
params.Vp_gem.Units = 'liter';
params.Vp_gem.Notes = '(Jiang 2008, PMID: 17961191)';
params.Vp_gem.derivedFrom = {'Jiang 2008 PMID: 17961191'};
% Intercompartmental clearance
% 0.7 L/min = 42 L/h
params.Q_gem.Value = 42;
params.Q_gem.Units = 'liter/hour';
params.Q_gem.Notes = '(Jiang 2008, PMID: 17961191)';
params.Q_gem.derivedFrom = {'Jiang 2008 PMID: 17961191'};

%% Gemcitabine PD Parameters
% Cancer cell killing rate — low for PDAC (intrinsic resistance)
% ~5x lower than nabpaclitaxel (0.06/h) reflecting poor PDAC response
params.k_C_gem.Value = 0.012;
params.k_C_gem.Units = '1/hour';
params.k_C_gem.Notes = 'Low killing rate reflecting PDAC intrinsic gemcitabine resistance (Amrutkar 2017, PMID: 29144412)';
params.k_C_gem.derivedFrom = {'estimated from PDAC response rates'};
% Half-maximal gemcitabine concentration for cancer cell killing
% Gemcitabine IC50 in PDAC cell lines: 10-100 nM (wide range due to resistance)
params.IC50_gem.Value = 50;
params.IC50_gem.Units = 'nanomolarity';
params.IC50_gem.Notes = 'IC50 for gemcitabine in PDAC cell lines (~10-100 nM range)';
params.IC50_gem.derivedFrom = {'estimated'};
% Tumor to plasma concentration ratio
% Gemcitabine is a hydrophilic nucleoside analog; lower tumor penetration than nabp
params.r_gem.Value = 0.3;
params.r_gem.Units = 'dimensionless';
params.r_gem.Notes = 'Tumor:plasma ratio. Lower than nabp (1.5) due to hydrophilic nature and PDAC stromal barrier';
params.r_gem.derivedFrom = {'estimated'};
% Molecular weight of gemcitabine (2'',2''-difluorodeoxycytidine)
params.MW_gem.Value = 263.2;
params.MW_gem.Units = 'gram/mole';
params.MW_gem.Notes = '(calculated, MW of gemcitabine base)';
params.MW_gem.derivedFrom = {'calculated'};
% Limited tumor penetration (same concept as Kc_nabp)
% Lower than nabp (8e7) — desmoplastic stroma further limits gem access
params.Kc_gem.Value = 5e7;
params.Kc_gem.Units = 'cell';
params.Kc_gem.Notes = 'Half-maximal cancer cell number for gemcitabine diffusion. Lower than nabp due to hydrophilicity.';
params.Kc_gem.derivedFrom = {'estimated based on Kyle 2007 PMID: 17473214'};

%% Gemcitabine MDSC Depletion Parameters
% Suzuki 2005 (PMID: 16166452): gem selectively eliminates splenic MDSCs
% Eriksson 2016 (PMID: 27687804): confirmed MDSC reduction in PDAC patients
params.k_gem_MDSC.Value = 0.5;
params.k_gem_MDSC.Units = '1/day';
params.k_gem_MDSC.Notes = 'MDSC depletion rate by gemcitabine (Suzuki 2005, PMID: 16166452)';
params.k_gem_MDSC.derivedFrom = {'Suzuki 2005 PMID: 16166452', 'Eriksson 2016 PMID: 27687804'};
% IC50 for MDSC depletion — assume similar sensitivity as cancer cells
params.IC50_gem_MDSC.Value = 50;
params.IC50_gem_MDSC.Units = 'nanomolarity';
params.IC50_gem_MDSC.Notes = 'Half-maximal gemcitabine for MDSC depletion. Assumed similar to IC50_gem.';
params.IC50_gem_MDSC.derivedFrom = {'estimated'};

%% Surgery Parameters
% Time of surgical resection (days from enrollment)
params.surgery_time.Value = 21;
params.surgery_time.Units = 'day';
params.surgery_time.Notes = 'Day of surgery. Default 21 matches NCT02451982 Whipple at ~2 weeks post-GVAX.';
% Residual tumor fraction after R0 resection
% R0 = negative margins; residual is microscopic disease / micrometastases
params.residual_fraction.Value = 0.01;
params.residual_fraction.Units = 'dimensionless';
params.residual_fraction.Notes = 'Fraction remaining after R0 resection (~99% gross tumor removed)';

%% Lethal Tumor Burden
% Total cancer cells at which virtual patient is considered dead
% ~1e10 cells corresponds to ~1 kg tumor mass
params.lethal_tumor_burden.Value = 1e10;
params.lethal_tumor_burden.Units = 'cell';
params.lethal_tumor_burden.Notes = 'Lethal tumor burden (~1 kg). Used by OS test statistics, not a model event.';

