% Cascade stage comparison figures.
%
% Reproduces the mechanism-cascade panels, but instead of baseline-vs-treatment
% each panel overlays FOUR trajectories: both scenarios (baseline = clinical
% progression, treatment = GVAX+nivo) under both calibration stages:
%   stage-1 = CSV base + submodel medians            (apply_posterior = false)
%   stage-2 = CSV base + submodel medians + NPE       (apply_posterior = true)
%
% Color encodes scenario (baseline = blue, treatment = red); line style encodes
% stage (S1 = dashed, S2 = solid). Writes figures/cascade_stagecmp_*.png and
% leaves the baseline-vs-treatment cascade_*.png figures untouched.
%
% Run by name (keeps cwd) OR via run('scripts/cascade_stage_compare.m'); paths
% are resolved from this file's location so output always lands in <repo>/figures.

% ============================ PARAMETER OVERRIDES ============================
% Manual parameter tweaks for what-if exploration. Applied AFTER CSV + submodel
% + NPE, to BOTH stages and BOTH scenarios. Values are in each parameter's
% native model units (printed below + stamped on every figure so a tweak is
% never silently forgotten). To disable, comment the line out. Empty = clean run.
OVERRIDES = struct();
% --- add overrides below (defaults shown in comments) ---
% OVERRIDES.q_CD8_P_in = 0.1;       % 1/min            (default 2.436)
% % OVERRIDES.q_CD8_T_in = 5.8e-4;    % 1/(cm^3*min)     (default 5.8e-5)
% OVERRIDES.k_CD8_T_pro  = 0.15;       % 1/day            (LN activated-CD8 proliferation)
% % OVERRIDES.nCD8_div   = 1.11e5;    % dimensionless    (TCR diversity divisor; default 1.11e6)
% OVERRIDES.q_nCD8_LN_in = 1.8;
% --------------------------------------------------------

% --- resolve repo paths independent of the caller's working directory ---------
csc_repo_root = fileparts(fileparts(mfilename('fullpath')));
csc_fig_dir = fullfile(csc_repo_root, 'figures');
if ~exist(csc_fig_dir, 'dir'); mkdir(csc_fig_dir); end
base_yaml = fullfile(csc_repo_root, 'scenarios', 'clinical_progression.yaml');
tx_yaml = fullfile(csc_repo_root, 'scenarios', 'gvax_nivo_neoadjuvant_zheng2022.yaml');

% --- announce overrides -------------------------------------------------------
ovr_banner = override_banner(OVERRIDES);
fprintf('\n========================================\n%s\n========================================\n', ovr_banner);

% --- run the four simulations -------------------------------------------------
sim_time = 0:0.5:90;
fprintf('Running 4 simulations (baseline/treatment x stage-1/stage-2)...\n');
fprintf('  baseline  stage-1 (submodel)\n');
base_s1 = run_median_simulation(base_yaml, 'sim_time', sim_time, 'apply_posterior', false, 'param_overrides', OVERRIDES, 'verbose', false);
fprintf('  baseline  stage-2 (NPE)\n');
base_s2 = run_median_simulation(base_yaml, 'sim_time', sim_time, 'apply_posterior', true,  'param_overrides', OVERRIDES, 'verbose', false);
fprintf('  treatment stage-1 (submodel)\n');
tx_s1 = run_median_simulation(tx_yaml, 'sim_time', sim_time, 'apply_posterior', false, 'param_overrides', OVERRIDES, 'verbose', false);
fprintf('  treatment stage-2 (NPE)\n');
tx_s2 = run_median_simulation(tx_yaml, 'sim_time', sim_time, 'apply_posterior', true,  'param_overrides', OVERRIDES, 'verbose', false);
sims = {base_s1, base_s2, tx_s1, tx_s2};

% --- styling ------------------------------------------------------------------
C.base = [0.15 0.35 0.80];   % baseline = blue
C.tx   = [0.85 0.15 0.15];   % treatment = red
leg_labels = {'baseline: S1 submodel', 'baseline: S2 NPE', ...
              'treatment: S1 submodel', 'treatment: S2 NPE'};

% --- panel definitions (mirror plot_mechanism_cascade, 6 figures) -------------
% columns: {type, name, comp, name2, title, ylabel, logy, scale}
%   type: 's' species (comp), 'o' observable (no comp), 'r' ratio name/name2 (comp)
figs = {
 'input_apc', [4 2], {
   's','GVAX_cells','V_ID','','1. GVAX Vaccine Input','GVAX Cells',true,1;
   's','GMCSF','V_ID','','2. GM-CSF Production','GM-CSF (nM)',false,1;
   's','P1_GVAX','V_ID','','3. GVAX Antigen Release','P1_{GVAX} (nM)',false,1;
   's','P1','V_T','','4. Total Antigen Pool','P1 (nM)',false,1e9;
   's','APC','V_ID','','5. APC Recruitment','APCs (V_{ID})',true,1;
   's','mAPC','V_ID','','6. APC Maturation','Mature APCs (V_{ID})',true,1;
   's','mcDC2','V_LN','','7. mcDC2 Migration to LN','mcDC2 (V_{LN})',true,1;
   'o','H_APC_Treg','','','8. APC Activation Signal','H_{APC\_Treg} (0-1)',false,1;
 };
 'tcell_activation', [3 3], {
   's','mcDC1','V_LN','','9. mcDC1 in LN (CD8 Activation)','mcDC1 (V_{LN})',true,1;
   's','nCD8','V_LN','','10. Naive CD8 Pool (LN)','nCD8 (V_{LN})',true,1;
   's','aCD8','V_LN','','11. CD8 Activation (Mechanistic)','aCD8 (V_{LN})',true,1;
   's','CD8','V_LN','','12. Effector CD8 (Clonal Burst)','CD8 (V_{LN})',true,1;
   's','CD8','V_C','','13. CD8 in Circulation','CD8 (V_C)',true,1;
   's','CD8','V_P','','14. CD8 in Periphery','CD8 (V_P)',true,1;
   's','CD8','V_T','','15. Tumor-Infiltrating CD8','CD8 (V_T)',true,1;
   'r','CD8','V_T','Treg','16. CD8/Treg Ratio (Tumor)','CD8/Treg',false,1;
   's','IFNg','V_T','','17. IFN-\gamma (Effector Function)','IFN-\gamma (nM)',true,1;
 };
 'tcell_killing', [3 2], {
   's','CD8','V_T','','CD8 in Tumor (T cells)','CD8 (V_T)',true,1;
   's','collagen','V_T','','Collagen (Pore Barrier)','collagen (V_T)',true,1;
   'o','H_pore_T','','','Pore-Size T Cell Exclusion','H_{pore,T} (0-1)',false,1;
   's','Treg','V_T','','Tregs (Suppression Factor)','Treg (V_T)',true,1;
   'o','k_C_Tcell_eff','','','Effective Killing Rate','k_{eff} (1/day)',false,1;
 };
 'checkpoint', [4 2], {
   's','PD1_CD8','V_T','','PD-1 on CD8','PD1_{CD8}',true,1;
   's','PDL1_C1','V_T','','PD-L1 on Cancer','PDL1_{C1}',true,1;
   's','PD1_PDL1_C1','V_T','','PD-1:PD-L1 Complex','PD1:PDL1',true,1;
   's','nivolumab','V_C','','Nivolumab (Central)','Nivolumab (nM)',true,1;
   's','Mac_M1','V_T','','M1 Macrophages','M1 (V_T)',true,1;
   's','Mac_M2','V_T','','M2 Macrophages','M2 (V_T)',true,1;
   's','MDSC','V_T','','MDSCs','MDSC (V_T)',true,1;
   'r','CD8','V_T','Treg','CD8/Treg Ratio','CD8/Treg',false,1;
 };
 'caf_subtypes', [4 2], {
   's','qPSC','V_T','','1. Quiescent PSCs','qPSC (cells)',true,1;
   's','myCAF','V_T','','2. myCAFs (ECM/CXCL12/TGF\beta)','myCAF (cells)',true,1;
   's','iCAF','V_T','','3. iCAFs (IL-6/CCL5)','iCAF (cells)',true,1;
   's','apCAF','V_T','','4. apCAFs (Tolerogenic)','apCAF (cells)',true,1;
   's','collagen','V_T','','5. Collagen (myCAF)','collagen (mg)',true,1;
   'o','phi_collagen','','','6. Collagen Volume Fraction','\phi_{col}',false,1;
   'o','H_pore_T','','','7. Pore \rightarrow T Cell Exclusion','H_{pore,T} (0-1)',false,1;
   's','Treg','V_T','','8. Tregs (apCAF-induced)','Treg (cells)',true,1;
 };
 'chemokine_trafficking', [3 2], {
   's','CCL5','V_T','','1. CCL5 (Treg Chemoattractant)','CCL5 (nM)',false,1;
   'o','H_CCL5_Treg','','','2. CCL5 \rightarrow Treg Recruitment','H_{CCL5} (0-1)',false,1;
   's','CXCL12','V_T','','3. CXCL12 (T Cell Exclusion)','CXCL12 (nM)',false,1;
   'o','H_CXCL12_Texcl','','','4. CXCL12 \rightarrow T Exclusion','H_{CXCL12} (0-1)',false,1;
   'o','H_pore_APC','','','5. Pore \rightarrow APC Migration Block','H_{pore,APC} (0-1)',false,1;
   'o','H_HMGB1','','','6. HMGB1 (DAMP) \rightarrow APC Maturation','H_{HMGB1} (0-1)',false,1;
 };
};

% --- build each figure --------------------------------------------------------
for f = 1:size(figs, 1)
    suffix = figs{f, 1};
    grid_rc = figs{f, 2};
    P = panels_from_cell(figs{f, 3});

    fh = figure('Position', [80, 80, 1400, 250*grid_rc(1)], 'Color', 'white');
    tiledlayout(grid_rc(1), grid_rc(2), 'TileSpacing', 'compact', 'Padding', 'compact');
    legend_done = false;

    for i = 1:numel(P)
        nexttile;
        h = plot_quad(P(i), sims, sim_time, C);
        if ~legend_done && all(isgraphics(h))
            legend(h, leg_labels, 'Location', 'best', 'FontSize', 7, 'Box', 'off');
            legend_done = true;
        end
    end

    % stamp the active overrides onto the figure so the PNG self-documents
    annotation(fh, 'textbox', [0.005 0.0 0.99 0.028], 'String', ovr_banner, ...
        'EdgeColor', 'none', 'FontSize', 7, 'Interpreter', 'none', ...
        'Color', [0.45 0 0], 'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');

    out = fullfile(csc_fig_dir, sprintf('cascade_stagecmp_%s.png', suffix));
    saveas(fh, out);
    fprintf('  Saved: %s\n', out);
end

fprintf('\nStage comparison figures generated.\n');
fprintf('Files: %s\n', fullfile(csc_fig_dir, 'cascade_stagecmp_*.png'));

% --- baseline CD8 pool table (diagnosis, t=0) --------------------------------
print_cd8_table(base_s1, base_s2);


%% ---- local helpers ----------------------------------------------------------
function print_cd8_table(s1, s2)
% Print CD8 pool sizes at the diagnosis state (t=0) across compartments, for
% stage-1 (submodel) and stage-2 (NPE), with rough antigen-specific expectations.
% rows: {selectbyname key, label, rough-expected string}
rows = {
  'V_LN.nCD8',   'naive CD8  (LN)',        '';
  'V_C.nCD8',    'naive CD8  (blood)',     '';
  'V_P.nCD8',    'naive CD8  (periphery)', '';
  'V_LN.aCD8',   'activated CD8 (LN)',     '';
  'V_LN.CD8',    'effector CD8 (LN)',      '1e5-1e6';
  'V_C.CD8',     'effector CD8 (blood)',   '1e5-1e6';
  'V_P.CD8',     'effector CD8 (periph)',  '1e6-1e7';
  'V_T.CD8',     'effector CD8 (tumor)',   '1e6-1e8';
  'V_T.CD8_exh', 'exhausted CD8 (tumor)',  '';
  'V_T.CD8_pex', 'progenitor-exh (tumor)', '';
};
fprintf('\n==================== CD8 pools at baseline (diagnosis, t=0) ====================\n');
fprintf('%-24s %14s %14s   %s\n', 'compartment', 'S1 submodel', 'S2 NPE', '~expected (Ag-spec)');
fprintf('%s\n', repmat('-', 1, 80));
tot1 = 0; tot2 = 0;
for i = 1:size(rows, 1)
    v1 = firstval(s1, rows{i,1});
    v2 = firstval(s2, rows{i,1});
    if startsWith(rows{i,2}, 'effector')
        if ~isnan(v1), tot1 = tot1 + v1; end
        if ~isnan(v2), tot2 = tot2 + v2; end
    end
    fprintf('%-24s %14.4g %14.4g   %s\n', rows{i,2}, v1, v2, rows{i,3});
end
fprintf('%s\n', repmat('-', 1, 80));
fprintf('%-24s %14.4g %14.4g   %s\n', 'TOTAL effector CD8', tot1, tot2, '>~1e8 to fill tumor');
% tumor CD8 density vs target
d1 = tumor_density(s1); d2 = tumor_density(s2);
fprintf('%-24s %14.4g %14.4g   %s\n', 'tumor CD8 (cells/mm^2)', d1, d2, 'target 61.8 (CI 32-118)');
fprintf('================================================================================\n');
end

function v = firstval(sim, key)
v = NaN;
try [~, d, ~] = selectbyname(sim, key); v = d(1); catch, end
end

function dens = tumor_density(sim)
% (V_T.CD8 + V_T.CD8_exh)/V_T * (4+7 um) * 1e-6  -> cells/mm^2 (target observable)
cd8 = firstval(sim, 'V_T.CD8'); cd8e = firstval(sim, 'V_T.CD8_exh'); vt = firstval(sim, 'V_T');
if isnan(cd8e), cd8e = 0; end
dens = (cd8 + cd8e) / vt * (4 + 7) * 1e-6;
end

function s = override_banner(ovr)
% One-line human-readable summary of the active parameter overrides.
names = fieldnames(ovr);
if isempty(names)
    s = 'OVERRIDES: none (CSV + submodel + NPE only)';
    return;
end
parts = cell(1, numel(names));
for i = 1:numel(names)
    parts{i} = sprintf('%s=%g', names{i}, ovr.(names{i}));
end
s = ['OVERRIDES: ' strjoin(parts, ';  ')];
end

function P = panels_from_cell(C)
% Convert a cell matrix {type,name,comp,name2,title,ylabel,logy,scale} to struct array.
P = struct('type', {}, 'name', {}, 'comp', {}, 'name2', {}, ...
           'title', {}, 'ylabel', {}, 'logy', {}, 'scale', {});
for i = 1:size(C, 1)
    P(i) = struct('type', C{i,1}, 'name', C{i,2}, 'comp', C{i,3}, 'name2', C{i,4}, ...
                  'title', C{i,5}, 'ylabel', C{i,6}, 'logy', C{i,7}, 'scale', C{i,8});
end
end

function h = plot_quad(panel, sims, time, C)
% Overlay the four (scenario x stage) trajectories for one panel.
h = gobjects(1, 4);
styles = {'--', '-', '--', '-'};
cols   = {C.base, C.base, C.tx, C.tx};
lw     = [1.1, 1.8, 1.1, 1.8];
hold on; box on;
any_ok = false;
for k = 1:4
    y = get_series(sims{k}, panel);
    if isempty(y) || numel(y) ~= numel(time) || all(~isfinite(y))
        continue;
    end
    yy = y(:)' * panel.scale;
    if panel.logy
        yy(yy <= 0) = NaN;   % keep log axis happy
        h(k) = semilogy(time, yy, styles{k}, 'Color', cols{k}, 'LineWidth', lw(k));
    else
        h(k) = plot(time, yy, styles{k}, 'Color', cols{k}, 'LineWidth', lw(k));
    end
    any_ok = true;
end
title(panel.title, 'FontWeight', 'bold', 'FontSize', 9);
xlabel('Time (days)'); ylabel(panel.ylabel);
grid on; set(gca, 'GridAlpha', 0.3);
if ~any_ok
    text(0.5, 0.5, 'Data unavailable', 'Units', 'normalized', ...
        'HorizontalAlignment', 'center', 'FontSize', 9);
end
end

function y = get_series(sim, panel)
% Pull one panel's series from a SimData via selectbyname (proven robust here).
y = [];
try
    switch panel.type
        case 's'
            [~, y, ~] = selectbyname(sim, sprintf('%s.%s', panel.comp, panel.name));
        case 'o'
            [~, y, ~] = selectbyname(sim, panel.name);
        case 'r'
            [~, d1, ~] = selectbyname(sim, sprintf('%s.%s', panel.comp, panel.name));
            [~, d2, ~] = selectbyname(sim, sprintf('%s.%s', panel.comp, panel.name2));
            d2(d2 == 0) = NaN;
            y = d1 ./ d2;
    end
catch
    y = [];
end
if ~isempty(y) && ~isvector(y)
    y = y(:, 1);
end
end
