% Aggregate Observables Module
%
% Defines derived non-species quantities that aggregate over multiple model
% species. These centralize denominators / totals that calibration target
% observable code would otherwise re-encode per target — a brittle pattern
% that drifts when species are added or renamed.
%
% Every sum a calibration readout needs is defined here, and the readout names
% the aggregate rather than listing its members. A pool added to a lineage then
% reaches the readouts through this file alone, instead of each target carrying
% a copy of the membership that goes stale without saying so.
%
% Inputs: model -- SimBiology model object with four compartments
% Outputs: model -- SimBiology model object with aggregate observables
%
% Dependencies (must run last in module assembly, after all species exist):
%   cancer_module      -- V_T.C1, V_T.C_x
%   Treg_module        -- V_T.Treg
%   Teff_module        -- V_T.CD8, V_T.CD8_exh
%   Th_module          -- V_T.Th, V_T.Th_exh
%   APC_module         -- V_T.cDC1, V_T.cDC2, V_T.mcDC1, V_T.mcDC2
%   MDSC_module        -- V_T.MDSC
%   macrophage_module  -- V_T.Mac_M1, V_T.Mac_M2
%   fibroblast_module  -- V_T.qPSC, V_T.iCAF, V_T.myCAF, V_T.apCAF
%   NK_module          -- V_T.NK

function model = aggregate_observables_module(model)

% CD8_total_T: all CD8 T cells counted by a (pan-)CD8 IHC/flow assay --
% functional effectors (V_T.CD8) + terminal exhausted (V_T.CD8_exh) + progenitor-
% exhausted (V_T.CD8_pex). Single source of truth for "total CD8": every
% total-CD8 observable references this, so future CD8-subpool changes touch only
% this rule, not each calibration target. (Bulk-tumor pools incl. the egressed
% neoplastic-vicinity effector V_T.CD8_vic, which is OUTSIDE the TLA and so counts
% as non-LA bulk; the TLA-sequestered CD8_TLA / CD8_TLA_act are a separate
% "within-TLA" compartment and are excluded. CD8_vic ~ 0 without urelumab, so
% Arms A/B and no-treatment totals are unchanged.)
addparameter(model, 'CD8_total_T', 0, ...
    'ValueUnits', 'cell', 'ConstantValue', false, ...
    'Notes', ['Total CD8 T cells in V_T (effector + terminal-exhausted + ' ...
              'progenitor-exhausted + egressed vicinity effector). Aggregate alias for total-CD8 observables.']);
addrule(model, 'CD8_total_T = V_T.CD8 + V_T.CD8_exh + V_T.CD8_pex + V_T.CD8_vic', ...
    'repeatedAssignment');

% nucleated_total_T: all nucleated cells in V_T
addparameter(model, 'nucleated_total_T', 0, ...
    'ValueUnits', 'cell', 'ConstantValue', false, ...
    'Notes', ['All nucleated cells in V_T (cancer + immune + CAFs). ' ...
              'Used as the denominator for _pct_ calibration targets ' ...
              'matching mIHC "% of all nucleated cells" measurements.']);

addrule(model, ['nucleated_total_T = ' ...
    'V_T.C1 + V_T.C_x' ...
    ' + CD8_total_T' ...
    ' + V_T.Th + V_T.Th_exh + V_T.Treg' ...
    ' + V_T.Mac_M1 + V_T.Mac_M2' ...
    ' + V_T.MDSC' ...
    ' + V_T.cDC1 + V_T.cDC2 + V_T.mcDC1 + V_T.mcDC2' ...
    ' + V_T.qPSC + V_T.iCAF + V_T.myCAF + V_T.apCAF'], ...
    'repeatedAssignment');

% --- Lineages the calibration readouts count over -------------------------
% One aggregate per denominator or numerator a target names. Ordering is by
% dependency for readability only; SimBiology sorts repeated assignments itself.

% CD8_exh_total_T: the CD8 pools a pan-CD8 assay counts that are NOT the bulk
% effector pool, i.e. what a PD-1+ / exhausted-fraction readout reports.
% NOTE: V_T.CD8_vic is an egressed ACTIVATED effector, not an exhausted cell. It
% is included because the observables this serves were written as
% CD8_total_T - V_T.CD8, and dropping it here would silently change them. Whether
% an egressed effector reads PD-1+ is an open question for the exhaustion
% readouts; CD8_vic is ~0 outside the urelumab arm, so the two definitions agree
% numerically today.
addparameter(model, 'CD8_exh_total_T', 0, ...
    'ValueUnits', 'cell', 'ConstantValue', false, ...
    'Notes', ['CD8 T cells in V_T outside the bulk effector pool ' ...
              '(terminal-exhausted + progenitor-exhausted + egressed vicinity effector).']);
addrule(model, 'CD8_exh_total_T = V_T.CD8_exh + V_T.CD8_pex + V_T.CD8_vic', ...
    'repeatedAssignment');

% Th_total_T: conventional CD4 helper cells, excluding Treg.
addparameter(model, 'Th_total_T', 0, ...
    'ValueUnits', 'cell', 'ConstantValue', false, ...
    'Notes', 'Conventional CD4 helper T cells in V_T (naive/effector + exhausted), excluding Treg.');
addrule(model, 'Th_total_T = V_T.Th + V_T.Th_exh', 'repeatedAssignment');

% CD4_total_T: everything a CD4 stain counts, Treg included.
addparameter(model, 'CD4_total_T', 0, ...
    'ValueUnits', 'cell', 'ConstantValue', false, ...
    'Notes', 'All CD4 T cells in V_T (conventional helper + Treg).');
addrule(model, 'CD4_total_T = Th_total_T + V_T.Treg', 'repeatedAssignment');

% Tcell_total_T: what a CD3 stain counts.
addparameter(model, 'Tcell_total_T', 0, ...
    'ValueUnits', 'cell', 'ConstantValue', false, ...
    'Notes', 'All T cells in V_T (CD8 + CD4), the model side of a pan-CD3 stain.');
addrule(model, 'Tcell_total_T = CD8_total_T + CD4_total_T', 'repeatedAssignment');

% lymphocyte_total_T: the flow lymphocyte gate. The model has no B cells, which
% are ~3.6% of that gate in Lim 2019.
addparameter(model, 'lymphocyte_total_T', 0, ...
    'ValueUnits', 'cell', 'ConstantValue', false, ...
    'Notes', 'Lymphocytes in V_T (T cells + NK). No B-cell species exists in the model.');
addrule(model, 'lymphocyte_total_T = Tcell_total_T + V_T.NK', 'repeatedAssignment');

% Mac_total_T: what a pan-macrophage stain counts.
addparameter(model, 'Mac_total_T', 0, ...
    'ValueUnits', 'cell', 'ConstantValue', false, ...
    'Notes', 'Tumour-associated macrophages in V_T (M1-like + M2-like).');
addrule(model, 'Mac_total_T = V_T.Mac_M1 + V_T.Mac_M2', 'repeatedAssignment');

% DC_total_T / mDC_total_T: dendritic cells, and the mature subset a DC-LAMP
% (CD208/LAMP3) stain picks out.
addparameter(model, 'DC_total_T', 0, ...
    'ValueUnits', 'cell', 'ConstantValue', false, ...
    'Notes', 'All dendritic cells in V_T (immature + mature, cDC1 + cDC2).');
addrule(model, 'DC_total_T = V_T.cDC1 + V_T.cDC2 + V_T.mcDC1 + V_T.mcDC2', ...
    'repeatedAssignment');

addparameter(model, 'mDC_total_T', 0, ...
    'ValueUnits', 'cell', 'ConstantValue', false, ...
    'Notes', 'Mature dendritic cells in V_T (mcDC1 + mcDC2), the DC-LAMP+ subset.');
addrule(model, 'mDC_total_T = V_T.mcDC1 + V_T.mcDC2', 'repeatedAssignment');

% cDC1/cDC2 lineages: a subtype stain does not resolve maturation state, so it
% counts immature and mature of one lineage together.
addparameter(model, 'cDC1_lineage_T', 0, ...
    'ValueUnits', 'cell', 'ConstantValue', false, ...
    'Notes', 'cDC1 lineage in V_T at any maturation state (cDC1 + mcDC1).');
addrule(model, 'cDC1_lineage_T = V_T.cDC1 + V_T.mcDC1', 'repeatedAssignment');

addparameter(model, 'cDC2_lineage_T', 0, ...
    'ValueUnits', 'cell', 'ConstantValue', false, ...
    'Notes', 'cDC2 lineage in V_T at any maturation state (cDC2 + mcDC2).');
addrule(model, 'cDC2_lineage_T = V_T.cDC2 + V_T.mcDC2', 'repeatedAssignment');

% immune_total_T: all leukocytes in V_T. The denominator when a study reports a
% fraction "of all cells in the ROI" inside a lymphoid aggregate, where cancer
% cells and CAFs are absent by construction.
addparameter(model, 'immune_total_T', 0, ...
    'ValueUnits', 'cell', 'ConstantValue', false, ...
    'Notes', ['All leukocytes in V_T (T cells + macrophages + MDSC + DC). ' ...
              'Excludes cancer cells and CAFs, unlike nucleated_total_T.']);
addrule(model, ['immune_total_T = Tcell_total_T' ...
    ' + Mac_total_T + V_T.MDSC + DC_total_T'], 'repeatedAssignment');

% CAF_total_T: activated fibroblasts. Excludes the quiescent V_T.qPSC, which a
% CAF-subtype stain does not count.
addparameter(model, 'CAF_total_T', 0, ...
    'ValueUnits', 'cell', 'ConstantValue', false, ...
    'Notes', ['Activated cancer-associated fibroblasts in V_T ' ...
              '(iCAF + myCAF + apCAF). Excludes quiescent qPSC.']);
addrule(model, 'CAF_total_T = V_T.iCAF + V_T.myCAF + V_T.apCAF', 'repeatedAssignment');

end
