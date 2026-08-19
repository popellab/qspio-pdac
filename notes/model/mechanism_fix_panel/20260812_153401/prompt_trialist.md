You are one of ten independent reviewers, each given the same evidence through a
different lens. Yours is: **you are a clinical oncologist who ran neoadjuvant GVAX trials in PDAC and has read the correlative biopsy work first-hand. You know what these papers' mIHC panels actually counted, what 'percent of all nucleated cells' means on a real slide, how a resection specimen differs from an EUS-FNB biopsy, and how much of a reported change is real.**

Reason from your own expertise. Do not try to cover the other lenses' ground.

## The situation

A hierarchical virtual-population fit of a QSPIO-PDAC SimBiology model cannot
reproduce its own calibration corpus. The inference machinery has been cleared:
on data generated from the model's own prior, the fit recovers the true
parameters with 88% coverage of nominal 90% intervals and R-hat 1.00. The
surrogate has also been cleared: correcting for its measured
emulator-minus-simulator offset changes the total misfit by under 2%. On the
real corpus the fit misses by a factor of five to six against that null.

The misfit has a specific shape, and it is not what it was assumed to be. The
model's population **centres** are largely correct -- lymphocyte densities from
four independent studies come back at 0.95 to 1.19 of observed -- while its
population **spread** is two to three times wider than any study reports. The
dominant question is therefore not "why is the model in the wrong place" but
"why is the model's patient-to-patient variation so much larger than reality".
One lineage, CD8 measured against the model's all-nucleated-cells denominator,
is separately and much more wrong, and section 4 isolates it to the denominator.

So the mechanism is wrong. Your job is to say how.

# The evidence

Every number below is measured. Where a check has a known limitation it is stated
rather than dropped. Several earlier diagnoses were tested and failed; they are
kept in section 6 so you do not spend your effort re-proposing them.

## 0. How to read a corpus row

The model does not predict one patient. It predicts a **distribution over
patients**: parameters are drawn per patient from a population distribution, each
draw is solved, and the readouts form a cloud. A corpus row is a **quantile, mean
or sd of that cloud**, matched to the summary statistic the source printed about
its own cohort.

This matters more than anything else in this brief. A row whose ratio is wrong
can be wrong because the model's *centre* is wrong, or because the model's
*spread* is wrong, and those have completely different fixes. Where a source
printed three quantiles, all three are given below, because the progression
across them separates the two.

`tau` is the model's expectation of the number the paper printed. **Ratio is
`tau / observed`**, so 1.00 is perfect, 0.02 is fifty times too low.

## 1. The scale of the miss

The corpus is 132 rows of published summary statistics about cohorts of PDAC
patients. Whitened residual `z = L^-1 (y - tau)` under a block covariance
carrying the source's sampling error and the surrogate's error, so `sum z^2`
would be about 132 if the model were right.

Measured on the previous 138-row corpus (see section 2 for what changed):

| where | sum z^2 |
|---|---|
| real corpus | 737.2 |
| **model's own data, at the true parameters** | **123.0** |
| model's own data, at the fitted parameters | 159.8 |

The last two rows are a calibrated null: data generated from this model at a
known parameter draw, refit, residual computed the same way. The 5-6x excess is
the model failing to reproduce real data, not an artefact of the residual
definition.

## 2. What was removed from the corpus, and why you should not chase it

The corpus previously carried four CD8 and GZMB+CD8 **fold-change** targets, 12
rows, each `post/pre` per patient off a linear-axis scatter. They were the worst
rows in the corpus and they made the posterior multimodal. They have been
retired, and **the multimodality went with them**: eight chains that sat in three
clusters up to 9.9 apart with R-hat 2.42 now sit 2-3 apart at R-hat ~1.14.

They were a data pathology, not a mechanism failure. Dividing by a
near-detection-limit baseline turns an additive reading error into a `1/pre`
relative error; at the target's own stated reading error the propagated error
accounts for 44% of the observed log-variance and 174% at the top of its stated
range. Division also biases upward by Jensen, and with n=6 the upper quartile was
one of the two lowest-baseline patients.

Both endpoints are already in the corpus as absolute levels, and the
within-patient pairing is carried by a declared cohort overlap, so nothing was
lost.

**Do not propose mechanisms for CD8 fold-change over-prediction.** That signal
was measurement, and it is gone.

## 3. The central finding: the population is over-dispersed, centres are right

Measured at the fitted point, `n_cloud=250`. All rows baseline unless named.

**Every density row's centre is right.** These are the cleanest rows in the
corpus, from four independent studies:

| row (mean or median) | observed | tau | ratio |
|---|---|---|---|
| `cd8_density_baseline_jansen2021_dog1neg` | 228 | 231 | **1.02** |
| `cd8_density_baseline_jansen2021_dog1pos` | 220 | 239 | 1.09 |
| `cd8_density_baseline_liu2015` | 67.7 | 64.5 | 0.95 |
| `cd8_density_baseline_golesworthy2022` | 40.5 | 64.3 | 1.59 |
| `cd4_helper_density` (median) | 88 | 90.6 | **1.03** |
| `treg_density_baseline` (median) | 14 | 16.7 | 1.19 |
| `treg_fraction_cd4` (mean) | 0.346 | 0.297 | 0.86 |
| `th_exhausted_fraction` (mean) | 0.75 | 0.638 | 0.85 |

**Every spread row is 1.8-3.2x too wide**, in every lineage:

| row (sd) | observed | tau | ratio |
|---|---|---|---|
| `cd8_density_baseline_liu2015` | 26.3 | 46.3 | 1.76 |
| `cd8_density_baseline_jansen2021_dog1neg` | 15 | 32.8 | 2.19 |
| `cd8_density_baseline_jansen2021_dog1pos` | 33 | 68.3 | 2.07 |
| `cd8_density_baseline_golesworthy2022` | 50.9 | 160 | 3.15 |
| `cd8_treg_ratio` | 23.8 | 61.4 | 2.58 |

**And the quantile rows show it directly.** Where a source printed q25/q50/q75,
the ratio climbs monotonically: the model's median is right and its cloud is far
too wide on both sides.

| row | q25 | q50 | q75 |
|---|---|---|---|
| `cd4_pct_nonLA_gvax_d21` | 0.38 | **0.98** | 2.95 |
| `cd4_pct_nonLA_gvax_nivo_d21` | 0.24 | 0.57 | 1.95 |
| `treg_pct_nonLA_gvax_d21` | 0.26 | 0.57 | **1.01** |
| `treg_pct_nonLA_gvax_nivo_d21` | 0.18 | 0.32 | 0.85 |
| `treg_density_baseline` | 1.01 | 1.19 | 2.27 |
| `cd4_helper_density` | 0.89 | 1.03 | 1.87 |

A correct median with a 3-8x too-wide spread is the dominant pattern in this
corpus. **This is the thing to explain.** What in the model makes the
patient-to-patient spread of a tumour lymphocyte density two to three times wider
than every study reports?

## 4. CD8 as a fraction of nucleated cells is separately, and much more, wrong

The one lineage that is not merely over-dispersed is CD8 measured against
`nucleated_total_T`. Here even q75 is far low:

| row | q25 | q50 | q75 |
|---|---|---|---|
| `cd8_pct_baseline_li2022` | 0.001 | **0.02** | 0.29 |
| `cd8_pct_nonLA_gvax_d21` | 0.01 | 0.03 | 0.16 |
| `cd8_pct_nonLA_gvax_nivo_d21` | 0.01 | 0.07 | 0.48 |
| `cd8gzmb_pct_baseline_li2022` (median) | - | 0.02 | - |

This sits against `cd8_density_baseline_*` being **right** (1.02, 1.09, 0.95),
and both use the same numerator, `CD8_total_T`. At baseline the arithmetic
isolates the denominator:

- Rows whose denominator is `nucleated_total_T`: `cd8_pct_baseline_li2022` and
  `cd8gzmb_pct_baseline_li2022`, both **~50x low**.
- Rows at the same timepoint without it: every density row, plus
  `treg_fraction_cd4` (`Treg/CD4_total_T`), all **right**.

So at baseline the model's `nucleated_total_T` appears to be roughly **50x too
large**. An independent estimate from the areal side put the total nucleated
density about **57x** above the histology literature. Two different routes, same
order of magnitude.

**The open inconsistency, which is yours to resolve if you can.** At day 21 the
same denominator does *not* look 50x wrong: `cd4_pct` and `treg_pct` at d21 have
medians of 0.98 and 0.57, which a 50x denominator error would make impossible,
while `cd8_pct` at d21 is still 0.03. Either the denominator error is
scenario-dependent, or the day-21 and baseline cohorts differ in a way the model
is composing wrongly (baseline li2022 is an EUS-FNB biopsy, n=16; d21 is a
surgical resection), or CD8 specifically has a second defect on top. Naming which
of these it is, from the code, is the single most valuable thing you can return.

`nucleated_total_T` is defined in `core/modules/aggregate_observables_module.m`
and sums cancer, all T cells, macrophages, MDSC, four DC pools and four
fibroblast pools. Check its membership and its units against what an mIHC "% of
all nucleated cells" measurement actually counts.

## 5. treg_fraction_baseline, the largest single-row miss, is a consequence

`treg_fraction_baseline` = `V_T.Treg / Tcell_total_T` is over-predicted **3.69x**
at z = -7.6, the largest mode-independent miss in the corpus. It is not a Treg
defect. Put the model's own density rows into its formula:

    16.7 / (231 + 90.6 + 16.7) = 0.049      observed 0.0515

The model's densities already reproduce this row's observed value. It misses only
because tau is a **population quantile, not a ratio of medians**: with a left tail
of virtual patients carrying almost no CD8, the ratio `Treg/(CD8+CD4)` develops a
heavy right tail and its median lifts to 0.19.

Treg density (1.19), Treg/CD4 (0.86) and Treg as a percent of nucleated cells
(1.01 at q75) are all fine. **Do not propose Treg mechanism fixes for this row.**
It is section 3's over-dispersion viewed through a ratio that amplifies a left
tail, and it will move when that moves.

## 6. What has been ruled out, by measurement

Each of these was a live hypothesis that was tested and failed. Re-proposing one
without new evidence is not useful.

**The inference machinery.** Data generated from the model's own prior, then
refit: R-hat 1.00 on every site, 0 divergences, 16 of 16 centre coordinates
identified, median |z| 0.59, 88% of true values inside nominal 90% intervals.

**The surrogate.** The fit uses a neural emulator of the ODE solve. Its
systematic offset was measured against the real simulator on 3441 held-out
patients and subtracted: total `sum z^2` moved from 737.2 to 742.8, i.e. under
2% and in the wrong direction. Limitation: measured at the prior centre, so
nothing here bounds emulator error at the fitted parameters.

**A CD8 bifurcation.** A reduced model had suggested a bistable window in
`k_CD8_T_pro` at [0.09, 0.18], with the live value 0.1196 sitting inside it. This
was tested directly by sweeping `k_CD8_T_pro` from 0.026 to 0.226 through that
window: the response is **smooth**, log density 1.63 to 5.59, no fold. No readout
cloud showed a gap wider than 1 sd with mass on both sides. There is no
bifurcation at the operating point.

**A missing stromal/myeloid term in the tumour volume `V_T`.** `simbio_init.m`
builds `V_T` from cancer and T cells only, which looks like an omission. It is
not: `fibroblast_module_enhanced.m` **replaces** that rule with a version
carrying macrophages, all four CAF pools and collagen. Modules rewrite each
other's rules by positional index, so the assembled model is the ground truth and
the module source is not. The genuine omission (MDSC, 4 DC pools, CD8_vic) is
3.75% of the nucleated count.

**Any single re-centring.** `A = d tau / d mu_raw` is the corpus Jacobian and one
unit of a column is one prior sd, so the best a re-centring of parameter `j` could
do is closed-form and all 271 were ranked. The best single parameter removes 8% of
the misfit and needs a 20-sigma step. An independent June check agrees: the
maximum absolute partial correlation between the CD8 target and any of 260
parameters was 0.042.

**A per-species scale factor.** It enters upstream of readout composition and
cancels exactly in any ratio across timepoints. Also currently disabled.

## 7. The discrepancy model is being used as a mechanism patch

The fit carries a per-assay measurement model: a location offset `a` and a width
factor `b`, each `N(0, 0.29)`, indexed by a design over assay type and quantity
kind. Posterior means in prior standard deviations:

| column | `a` | `b` |
|---|---|---|
| `assay:ihc` | +2.06 | **-5.05** |
| `assay:digital_histopathology` | **+3.78** | +0.33 |
| `assay:flow_cytometry` | **-2.73** | -0.04 |
| `kind:fraction` | -1.06 | +1.34 |

Several columns sit 2-5 prior sd from zero, and the width factors are where it is
most extreme. The measurement model is absorbing what the mechanism got wrong,
and the direction it is being pushed corroborates section 3.

## 8. What is not known

- Whether the emulator is biased at the fitted parameters rather than at the
  prior centre. That needs new simulator runs.
- Whether the day-21 and baseline `nucleated_total_T` behaviour can be reconciled
  (section 4).
- Whether the residual non-convergence after retiring the fold changes is a
  second mode or a mixing problem. Current evidence says mixing: n_eff was 15-21
  of 12,000 draws with R-hat 1.14.
</content>


## The bundled code

Each `addreaction(...)` / `set(reaction,'ReactionRate',...)` / `addrule(...)`
defines a mechanism. The C++ simulator that produced the data above is
auto-generated from this model via SBML, so this code is the ground truth and not
a description of it.

`core/generated/observables.py` holds `h_r`, which composes species into the
readouts the corpus rows are computed from. If a fraction is wrong while the
corresponding density is right, the answer is in there.

`prior_table.csv` is the operating point. **Do not read magnitudes off
`parameters_PDAC.m`** -- it is not bundled, because it carries SimBiology
defaults that 176 of the 271 parameters override before the model is run. The
`source` column says which layer set each number: `submodel_posterior` means a
stage-1 fit to external in-vitro data shadowed the base CSV value.

The failing targets' own YAMLs are bundled too, so you can check what each source
actually reported -- its assay, its denominator, its quantity kind -- against what
the model composes for it.

## You can run code

A Python sandbox is available. The most useful thing the previous investigation
did was write a small self-contained ODE of one subsystem and analyse it: that is
how the CD8 fixed point below was found. Do the same for whatever subsystem your
lens cares about. Transcribe the rate laws out of the bundled modules, put the
live values from `prior_table.csv` in, and find out what the subsystem does --
fixed points, stability, where a branch appears, how a readout responds across a
parameter's prior range. A claim you have run is worth more here than one you
have reasoned to, and a proposal you have tested in a reduction is the most
valuable thing you can return.

## What to return

Two kinds of proposal, and nothing that is neither.

**RE-CENTRING** -- a named parameter whose prior centre is wrong, with a
direction and a magnitude in prior standard deviations. These are screened
against the model's Jacobian in seconds, so propose freely, but name a real
parameter from `parameters_PDAC.m` and say which rows you expect to move.

**STRUCTURAL** -- a rate law, driver, compartment or missing term that is wrong.
Quote the offending expression.

Structural proposals split by cost, and saying which yours is makes it far more
likely to be acted on:

- A change to an **observable, denominator, aggregate or unit** -- anything in
  `aggregate_observables_module.m`, `observables.py`, or a target's own readout
  composition -- is testable in minutes, because the surrogate is unaffected.
- A change to a **rate law or species** invalidates the neural emulator and
  costs a full re-simulation and retraining campaign. These are batched, so
  propose them only if you would defend them, and say what evidence would
  falsify yours before that cost is paid.

For every proposal, state which of the named corpus rows it moves and in which
direction. **A proposal that predicts no row movement will be discarded unread.**
Say so explicitly if you believe a stated misfit is not a mechanism problem at
all -- a denominator, unit, or quantile-convention mismatch is a finding, and the
most valuable one if true, because it is cheap to check.

Write your reasoning as prose first. Then end with a single fenced ```json block,
and nothing after it:

```json
{
  "lens": "trialist",
  "recentre": [
    {"parameter": "k_...", "step_prior_sd": -1.5,
      "rows": ["cd8_fc_nonLA_gvax_d21", "..."], "direction": "down",
      "why": "one sentence", "confidence": "high|medium|low"}
  ],
  "structural": [
    {"id": "S1", "file": "core/modules/...", "quote": "the rate expression",
      "defect": "what is wrong", "fix": "what to change",
      "rows": ["..."], "severity": "high|medium|low"}
  ],
  "not_a_mechanism_problem": [
    {"row": "...", "claim": "why this is a convention/unit/denominator issue",
      "how_to_check": "..."}
  ]
}
```

=== BUNDLED MODEL CODE ===


----- FILE: scripts/immune_oncology_model_PDAC.m (126 lines) -----
%% Immune Oncology Model
% Script for setting up and running the immune oncology model in simbiology

%% Add use-defined units into both Simbiology and Symbolic libraries
% Add 'cell' unit to SimBiology and Symbolic Toolboxes
if (isempty(sbioshowunits('cell')))
    cell_unit = sbiounit('cell','molecule');
    sbioaddtolibrary(cell_unit);
end
% Symbolic Unit
u = symunit;
try u.cell;
catch
    newUnit('cell',u.molecule);
end

% Add 'meter_mercury' unit so 'millimeter_mercury' (milli prefix) resolves
if (isempty(sbioshowunits('meter_mercury')))
    mmHg_base = sbiounit('meter_mercury','molecule');
    sbioaddtolibrary(mmHg_base);
end

% Add 'mU' unit to SimBiology and Symbolic Toolboxes
mU_unit = sbiounit('mU','mole/liter');
sbioaddtolibrary(mU_unit);
% Symbolic Unit
u = symunit;
try u.mU;
catch
    newUnit('mU',u.molarity);
end


%% Setup Parameters
% Setup Parameters using hybrid YAML+Legacy approach (includes calculated parameters)
params_in = parameters_PDAC;
params_out = load_parameters(params_in);

%% Create the SimBiology Model
% Model Settings
model_name = 'Immune Oncology Model';
start_time = 0.0; % [days]
time_step = 0.1; % [days] 0.01 days ~ 15 mins
end_time = 365; % [days]
absolute_tolerance = 1e-9;
relative_tolerance = 1e-6;
% solver = 'ode15s';
solver = 'sundials';
% Model Object
time = start_time:time_step:end_time;
model = simbio_init(model_name,time,solver,absolute_tolerance,relative_tolerance,params_out);
%model = simbio_init(model_name,time,params_out);
% Maximal simulation time
config = getconfigset(model);
set(config, 'MaximumWallClock', 120)
% set(config, 'MaximumNumberOfLogs', 1)
set(config.SolverOptions, 'AbsoluteToleranceScaling', false)

%% Add Modules to the Model
% Cancer Modules
% Initial amount is a placeholder; set_baseline_populations sets actual value from density priors
model = cancer_module(model,'C1',params_out,1,'Gompertzian');
% model = cancer_module(model,'C2',params_out,0); % chemotherapy-resistant clone
% T cell Modules
model = Treg_module(model,params_out);
model = CCL5_Treg_module(model,params_out); % CCL5/CCR5-mediated Treg recruitment (Wang 2017 Oncogene + Tan 2009 J Immunol)
model = Teff_module(model,params_out,{'C1'});
% APC Module
model = APC_module(model,params_out);
% Antigen Modules
antigenCP = create_antigen({'C1'},[5.4e-13],'antigenID',0);
model = antigen_module(model,'0',params_out,antigenCP);
antigen   = create_antigen({'C1'},[5.4e-13],'antigenID',1);
model = antigen_module(model,'1',params_out,antigen);
% PK Modules
params_aPD1    = pk_parameters('nivolumab');
params_aPDL1   = pk_parameters('durvalumab');
params_aCTLA4  = pk_parameters('tremelimumab');
params_aCD137  = pk_parameters('urelumab');   % anti-CD137/4-1BB agonist (Heumann Arm C)
model = pk_module(model,'aPD1',params_aPD1);
model = pk_module(model,'aPDL1',params_aPDL1,'n');
model = pk_module(model,'aCTLA4' ,params_aCTLA4);
% Urelumab PK: 4-compartment drug species V_{C,P,T,LN}.aCD137. Always added
% (=0 when undosed) so the TLA-local H_CD137_T CD8-activation Hill in tla_module
% (reads V_T.aCD137) is well-defined for every scenario.
model = pk_module(model,'aCD137',params_aCD137);
% Checkpoint Modules
model = checkpoint_module(model,params_out,'CD8','C1');
%model = checkpoint_module(model,params_out,'CD8','C2');
model = checkpoint_module(model,params_out,'CD8','APC');

% QSPIO-HCC Modules
model = Th_module(model,params_out);
model = cytokine_tcell_module(model, params_out);  % Centralized T-cell cytokine reactions (IL2, IFNg, TGFb)
model = MDSC_module(model,params_out,{'C1'},'inostat',0,'drugName','entinostat');
% model = nabpaclitaxel_module(model,params_out);
% model = cabozantinib_module(model,params_out); % Disabled due to numerical instability
model = macrophage_module(model,params_out,{'C1'},'aCD47',0); % PK module in development for aCD47
% Fibroblast Module
model = fibroblast_module_enhanced(model,params_out);

% Innate immunity + chemokine trafficking (reactivated 2026-05-13)
% NK_module: NK recruitment/killing/IFNg/XCL1 (depends on H_CXCL12_Texcl from fibroblast)
% chemotaxis_module: CXCL9/10 IFNg-induced + CXCR3 recruitment of CD8/Th/NK
% Order: NK first (chemotaxis references V_T.NK / V_P.NK / NK_P_steady),
%        both before gvax_module (baseline immunity before treatment perturbation).
model = NK_module(model, params_out, {'C1'});
model = chemotaxis_module(model, params_out);

model = gvax_module(model, params_out, 'add_cyclophosphamide', true);

% Tertiary lymphoid aggregate (TLA) niche + urelumab/CD137 mechanism.
% After gvax_module (needs V_ID.mAPC), Teff_module (V_T.CD8, k_CD8_death) and
% pk_module('aCD137') (V_T.aCD137). All TLA pools are GVAX-seeded -> zero in the
% baseline / non-vaccinated arms, so the calibrated A/B fit is untouched.
model = tla_module(model, params_out);

% Aggregate observables (derived totals for cal-target denominators).
% Must run after all species-adding modules so nucleated_total_T can
% reference every V_T cell species defined above.
model = aggregate_observables_module(model);

%% Baseline Populations
% Note: set_baseline_populations() is called in initial_conditions() after
% variant parameters are applied. This ensures IC fraction parameters from
% priors/variants are used correctly.


----- FILE: core/model_compilation/simbio_init.m (198 lines) -----
% Function to initialize simbiology object
%
% Inputs: model_name -- string containing model name
%         time       -- array of time points (in days)
%         solver     -- string containing solver (e.g. ode15s)
%         tol_abs    -- absolute tolerance of solver
%         tol_rel    -- relative tolerance of solver
%         params     -- object containing compartment parameters
%                       - V_C--central compartment volume
%                       - V_P--peripheral compartment volume
%                       - V_Tmin--cancer-free tumour compartment volume
%                       - V_LN--lymph node compartment volume
%                       - vol_cell--cancer cell volume
%                       - vol_Tcell--T cell volume
%                       - k_cell_clear--dead cell clearance rate
%
% Outputs: model -- simbiology model object containing user-specified
%                   configuration and four compartments: C,P,T,LN


function model = simbio_init(model_name,time,solver,tol_abs,tol_rel,params)

% Model Object
model = sbiomodel(model_name);

% Configure simulation settings using the generalized function
model = simulation_config(model, ...
    'solver', solver, ...
    'time', time, ...
    'abs_tolerance', tol_abs, ...
    'rel_tolerance', tol_rel, ...
    'time_units', 'day', ...
    'unit_conversion', true);

% Setup Compartments
comp_C = addcompartment(model,'V_C',params.V_C.Value,'CapacityUnits',params.V_C.Units);
    set(comp_C,'Notes','Central compartment (C) volume');
    comp_C.UserData.Source = params.V_C.Notes;
    comp_C.UserData.derivedFrom = params.V_C.derivedFrom;
comp_P = addcompartment(model,'V_P',params.V_P.Value,'CapacityUnits',params.V_P.Units);
    set (comp_P,'Notes','Peripheral compartment (P) volume');
    comp_P.UserData.Source = params.V_P.Notes;
    comp_P.UserData.derivedFrom = params.V_P.derivedFrom;
comp_T = addcompartment(model,'V_T',params.V_Tmin.Value,'CapacityUnits',params.V_Tmin.Units,'ConstantCapacity',false);
    set (comp_T,'Notes','Tumor compartment (T) volume');
    comp_T.UserData.Source = params.V_Tmin.Notes;
    comp_T.UserData.derivedFrom = params.V_Tmin.derivedFrom;
comp_LN = addcompartment(model,'V_LN',params.V_LN.Value,'CapacityUnits',params.V_LN.Units);
    set(comp_LN,'Notes','Lymph node (LN) compartment volume');
    comp_LN.UserData.Source = params.V_LN.Notes;
    comp_LN.UserData.derivedFrom = params.V_LN.derivedFrom;

% Dead Cells
P = addparameter(model,'k_cell_clear',params.k_cell_clear.Value,'ValueUnits',params.k_cell_clear.Units);
    set(P,'Notes','Rate of dead cell clearance from tumour compartment');
    P.UserData.Source = params.k_cell_clear.Notes;
    P.UserData.derivedFrom = params.k_cell_clear.derivedFrom;
S = addspecies(comp_T,'C_x',0,'InitialAmountUnits','cell');
    set(S,'Notes','Dead cancer cells in the tumour compartment');
S = addspecies(comp_T,'CD8_exh',0,'InitialAmountUnits','cell');
    set(S,'Notes','Terminally exhausted CD8 effector T cells (TCF1-)');
S = addspecies(comp_T,'CD8_pex',0,'InitialAmountUnits','cell');
    set(S,'Notes','Progenitor-exhausted (Tpex, TCF1+) CD8 reservoir; self-renews against a niche cap, differentiates to CD8_exh, refluxes to CD8 under checkpoint blockade');
S = addspecies(comp_T,'Th_exh',0,'InitialAmountUnits','cell');
    set(S,'Notes','Exhausted CD4 effector T cells');
R = addreaction(model,'V_T.C_x -> null');
    set(R,'ReactionRate','k_cell_clear*V_T.C_x');
    set(R,'Notes','Clearance of dead cancer cells from tumor');
% NOTE: exhausted-CD8 death is NOT created here. It is handled by the
% purpose-built, submodel-anchored k_CD8_exh_death reaction in Teff_module.m
% ('V_T.CD8_exh -> null' at k_CD8_exh_death). A k_cell_clear clearance of
% CD8_exh was previously ALSO added here, double-counting exhausted-CD8 death
% at the summed rate (k_cell_clear + k_CD8_exh_death) ~ 0.25/day instead of the
% calibrated 0.15/day, which suppressed the exhausted-CD8 fraction (gvax_nivo
% d21 median ~0.20 double-decay vs ~0.25 single-decay). Removed so CD8_exh
% decays solely via its calibrated k_CD8_exh_death rate.
R = addreaction(model,'V_T.Th_exh -> null');
    set(R,'ReactionRate','k_cell_clear*V_T.Th_exh');
    set(R,'Notes','Clearance of exhausted CD4 T cells from tumor');

% Define Cell and Time
p = addparameter(model,'cell',1.0,'ValueUnits','cell');
    set(p,'Notes','unit parameter for calculation');
p = addparameter(model,'day',1.0,'ValueUnits','day');
    set(p,'Notes','unit parameter for calculation');

D_cell = addparameter(model,'D_cell',params.D_cell.Value,'ValueUnits',params.D_cell.Units);
    set(D_cell,'Notes','Average diameter of cancer cell');
    D_cell.UserData.Source = params.D_cell.Notes;
vol_cell = addparameter(model,'vol_cell',params.vol_cell.Value,'ValueUnits',params.vol_cell.Units);
    set(vol_cell,'Notes','Average volume of cancer cell');
    vol_cell.UserData.Source = params.vol_cell.Notes;
    vol_cell.UserData.derivedFrom = params.vol_cell.derivedFrom;
vol_Tcell = addparameter(model,'vol_Tcell',params.vol_Tcell.Value,'ValueUnits',params.vol_Tcell.Units);
    set(vol_Tcell,'Notes','Average volume of T cells');
    vol_Tcell.UserData.Source = params.vol_Tcell.Notes;
    vol_Tcell.UserData.derivedFrom = params.vol_Tcell.derivedFrom;

% rho_cell = addparameter(model,'rho_cell',params.rho_cell.Value,'ValueUnits',params.rho_cell.Units,'ConstantValue',false);
%     set(rho_cell,'Notes',['Tumor density']);
Ve_T = addparameter(model,'Ve_T',params.Ve_T.Value,'ValueUnits',params.Ve_T.Units,'ConstantValue',false);
    set(Ve_T,'Notes','Intracellular fraction of the tumor');
    Ve_T.UserData.Source = params.Ve_T.Notes;
    Ve_T.UserData.derivedFrom = params.Ve_T.derivedFrom;

% Initial Condition Parameters (Density-Based)
% These density priors are converted to absolute counts in set_baseline_populations.m
% Cell density parameters (cells/mm^3)
% p = addparameter(model,'C1_density_initial',params.C1_density_initial.Value,'ValueUnits',params.C1_density_initial.Units);
%     set(p,'Notes',params.C1_density_initial.Notes);
% p = addparameter(model,'CD8_density_initial',params.CD8_density_initial.Value,'ValueUnits',params.CD8_density_initial.Units);
%     set(p,'Notes',params.CD8_density_initial.Notes);
% p = addparameter(model,'Treg_density_initial',params.Treg_density_initial.Value,'ValueUnits',params.Treg_density_initial.Units);
%     set(p,'Notes',params.Treg_density_initial.Notes);
% p = addparameter(model,'Th_density_initial',params.Th_density_initial.Value,'ValueUnits',params.Th_density_initial.Units);
%     set(p,'Notes',params.Th_density_initial.Notes);
% p = addparameter(model,'MDSC_density_initial',params.MDSC_density_initial.Value,'ValueUnits',params.MDSC_density_initial.Units);
%     set(p,'Notes',params.MDSC_density_initial.Notes);
% p = addparameter(model,'TAM_density_initial',params.TAM_density_initial.Value,'ValueUnits',params.TAM_density_initial.Units);
%     set(p,'Notes',params.TAM_density_initial.Notes);
% p = addparameter(model,'m1_m2_ratio_initial',params.m1_m2_ratio_initial.Value,'ValueUnits',params.m1_m2_ratio_initial.Units);
%     set(p,'Notes',params.m1_m2_ratio_initial.Notes);
% p = addparameter(model,'aPSC_density_initial',params.aPSC_density_initial.Value,'ValueUnits',params.aPSC_density_initial.Units);
%     set(p,'Notes',params.aPSC_density_initial.Notes);
% p = addparameter(model,'qPSC_density_initial',params.qPSC_density_initial.Value,'ValueUnits',params.qPSC_density_initial.Units);
%     set(p,'Notes',params.qPSC_density_initial.Notes);
% p = addparameter(model,'APC_density_initial',params.APC_density_initial.Value,'ValueUnits',params.APC_density_initial.Units);
%     set(p,'Notes',params.APC_density_initial.Notes);
% p = addparameter(model,'apc_maturation_ratio_initial',params.apc_maturation_ratio_initial.Value,'ValueUnits',params.apc_maturation_ratio_initial.Units);
%     set(p,'Notes',params.apc_maturation_ratio_initial.Notes);
% % ECM fraction and cytokine concentrations
% p = addparameter(model,'ECM_fraction_initial',params.ECM_fraction_initial.Value,'ValueUnits',params.ECM_fraction_initial.Units);
%     set(p,'Notes',params.ECM_fraction_initial.Notes);
% p = addparameter(model,'CCL2_conc_initial',params.CCL2_conc_initial.Value,'ValueUnits',params.CCL2_conc_initial.Units);
%     set(p,'Notes',params.CCL2_conc_initial.Notes);
% p = addparameter(model,'TGFb_conc_initial',params.TGFb_conc_initial.Value,'ValueUnits',params.TGFb_conc_initial.Units);
%     set(p,'Notes',params.TGFb_conc_initial.Notes);
% p = addparameter(model,'VEGF_conc_initial',params.VEGF_conc_initial.Value,'ValueUnits',params.VEGF_conc_initial.Units);
%     set(p,'Notes',params.VEGF_conc_initial.Notes);

% Minimum tumor volume (cancer-free baseline, prevents 1/V_T singularity)
p = addparameter(model,'V_Tmin',params.V_Tmin.Value,'ValueUnits',params.V_Tmin.Units);
    set(p,'Notes','Minimum tumor compartment volume (cancer-free baseline)');

% Set Tumour Volume (Rule 1)
% V_Tmin floor ensures V_T > 0 even when cell counts are near zero
addrule(model,'V_T = V_Tmin + ((C_x+C_total)*vol_cell+(CD8_exh+CD8_pex+Th_exh+T_total)*vol_Tcell)/Ve_T','repeatedAssignment');

% Set Total Number of Cancer Cells (Rule 2)
p = addparameter(model,'C_total',0,'ValueUnits','cell','ConstantValue',false);
    set(p,'Notes','Total number of cancer cells');
addrule(model,'C_total = 0*cell','repeatedAssignment');

% Set Total Number of T Cells in Tumour (Rule 3)
p = addparameter(model,'T_total',0,'ValueUnits','cell','ConstantValue',false);
    set(p,'Notes','Total number of activated T cells in tumor');
addrule(model,'T_total = 0*cell','repeatedAssignment');

% Set Total Number of T Cells in LN (Rule 4)
p = addparameter(model,'T_total_LN',0,'ValueUnits','cell','ConstantValue',false);
    set(p,'Notes','Total number of activated T cells in TDLNs');
addrule(model,'T_total_LN = 0*cell','repeatedAssignment');

% Set Total Rate of Cancer Death by T Cells (Rule 5)
p = addparameter(model,'R_Tcell','ValueUnits','cell/day','ConstantValue',false);
    set(p,'Notes','Rate of cancer cell death');
addrule(model,'R_Tcell = 0*cell/day','repeatedAssignment');

% Set Default Number of Tregs in Tumor (updated by Treg_module: Tregs_ = V_T.Treg)
p = addparameter(model,'Tregs_',0,'ValueUnits','cell','ConstantValue',false);
    set(p,'Notes','Total number of Tregs in tumor compartment (V_T.Treg)');

% Set Default Hill Function for APCs (Treg priming via cDC2)
p = addparameter(model,'H_APC_Treg',0.5,'ValueUnits','dimensionless','ConstantValue',false);
    set(p,'Notes','Hill function of cDC2 for Treg activation (shared nCD4 pool, self-antigen)');

% H_mAPC retired — CD8 priming now uses mass-action on V_LN.mcDC1 directly
% (Teff_module.m); the old cDC1 Hill was unused (no reaction consumed it).

% H_APC_Th retired — Th priming now uses mass-action on V_LN.mcDC2 directly
% (Th_module.m mechanistic refactor, parallel to CD8 priming in Teff_module.m).

% Set Default Hill Function for PD1 Checkpoint
p = addparameter(model,'H_PD1_C1',0.90,'ValueUnits','dimensionless','ConstantValue',false);
    set(p,'Notes','Hill function of PDL1 on chemotherapy-sensitive tumor cells for T cell exhaustion');

% addparameter(model,'H_PD1_C2',0.90,'ValueUnits','dimensionless','ConstantValue',false);
p = addparameter(model,'H_PD1_APC',0.90,'ValueUnits','dimensionless','ConstantValue',false);
    set(p,'Notes','Hill function of PDL1 on APC for T cell exhaustion');

% Set Default Hill Function for CTLA4 Checkpoint
p = addparameter(model,'H_CD28_C1',0.1,'ValueUnits','dimensionless','ConstantValue',false);
    set(p,'Notes','Hill function of CD28 on tumor cells');

% addparameter(model,'H_CD28_C2',0.1,'ValueUnits','dimensionless','ConstantValue',false);
p = addparameter(model,'H_CD28_APC',0.1,'ValueUnits','dimensionless','ConstantValue',false);
    set(p,'Notes','Hill function of CD28 on APCs for T cell activation');



----- FILE: core/modules/cancer_module.m (136 lines) -----
function model = cancer_module(model, species_name, params, varargin)
	%CANCER_MODULE Add a tumor growth submodel to a SimBiology model.
	%
	%   model = cancer_module(model, species_name, params, ...) adds a cancer
	%   cell species to the specified compartment and includes logistic or
	%   Gompertzian growth, death, and vascular interactions.
	%
	%   Optional inputs (name-value pairs):
	%       'initial_amount' - initial tumor burden (default: 1)
	%       'model_type'     - 'Logistic' or 'Gompertzian' (default: 'Logistic')
	%       'compartment'    - name of the compartment to place the cancer cell (default: 'V_T')

		in = inputParser;
		addOptional(in, 'initial_amount', 1);
		addOptional(in, 'model_type', 'Logistic', @(s)ischar(s));
		addOptional(in, 'compartment', 'V_T', @(s)ischar(s));
		parse(in, varargin{:});

		init = in.Results.initial_amount;
		model_type = in.Results.model_type;
		comp_name = in.Results.compartment;

		% Lookup compartment
		comp = sbioselect(model, 'Type', 'compartment', 'Name', comp_name);
		if isempty(comp)
				error('Compartment "%s" not found in model.', comp_name);
		end

		% Add cancer species
		C = addspecies(comp, 'C', init, 'InitialAmountUnits', 'cell', 'Notes', 'Number of cancer cells in tumor');

		% Add growth and death parameters
		k_growth = addparameter(model, ['k_' species_name '_growth'], params.(['k_' species_name '_growth']).Value, 'ValueUnits', params.(['k_' species_name '_growth']).Units, 'ConstantValue', false, 'Notes', 'Cancer growth rate');
		k_growth.UserData.Source = params.(['k_' species_name '_growth']).Notes;
		k_growth.UserData.derivedFrom = params.(['k_' species_name '_growth']).derivedFrom;

		k_death = addparameter(model, ['k_' species_name '_death'], params.(['k_' species_name '_death']).Value, 'ValueUnits', params.(['k_' species_name '_death']).Units, 'ConstantValue', false, 'Notes', 'Cancer death rate');
		k_death.UserData.Source = params.(['k_' species_name '_death']).Notes;
		k_death.UserData.derivedFrom = params.(['k_' species_name '_death']).derivedFrom;

		% Add carrying capacity
		try
				C_max = addparameter(model, 'C_max', params.C_max.Value, 'ValueUnits', params.C_max.Units, 'ConstantValue', false, 'Notes', 'Aggregate tumor carrying capacity (Gompertzian denominator). Initialized = K_vasc here, then RE-DEFINED in fibroblast_module_enhanced to (C_cap0 + K_vasc + CAF stromal support) * collagen barrier.');
				C_max.UserData.Source = params.C_max.Notes;
				C_max.UserData.derivedFrom = params.C_max.derivedFrom;
				first_call = true;
		catch
				first_call = false;
				% C_max already exists - multiple cancer cell types present, skipping vasculature re-initialization
		end

		% Therapy parameter and rule
		param = addparameter(model, ['k_' species_name '_therapy'], 0, 'ValueUnits', '1/day', 'ConstantValue', false, 'Notes', 'Therapy-induced death rate');
		addrule(model, ['k_' species_name '_therapy = 0/day'], 'repeatedAssignment');

		% Initial tumor diameter (once)
		try
				p = addparameter(model, 'initial_tumour_diameter', params.initial_tumour_diameter.Value, 'ValueUnits', params.initial_tumour_diameter.Units, 'Notes', 'Pre-treatment tumor diameter');
		catch
				% initial_tumour_diameter already exists - this is expected for multiple cancer cell types
		end

		% Add growth reaction
		switch lower(model_type)
				case 'gompertzian'
						rate = ['k_' species_name '_growth*V_T.C*log(max(C_max/(C_total+cell), 1))'];
				otherwise
						rate = ['k_' species_name '_growth*V_T.C*(1 - C_total/C_max)'];
		end
		addreaction(model, 'null -> V_T.C', 'ReactionRate', rate, 'Notes', 'Tumor cell growth');

		% Add death reaction
		addreaction(model, 'V_T.C -> V_T.C_x', 'ReactionRate', ['k_' species_name '_death*V_T.C'], 'Notes', 'Tumor cell death');

		% Add vasculature only on first call
		if first_call
				% Add K_initial as a parameter for calibration
				p = addparameter(model, 'K_initial', params.K_initial.Value, 'ValueUnits', params.K_initial.Units, 'ConstantValue', true, 'Notes', 'Initial tumor carrying capacity');
				p.UserData.Source = params.K_initial.Notes;
				p.UserData.derivedFrom = params.K_initial.derivedFrom;

				addspecies(comp, 'K_vasc', params.K_initial.Value, 'InitialAmountUnits', params.K_initial.Units, 'Notes', 'Vascular carrying capacity (Hahnfeldt angiogenesis). This is ONLY the vasculature term; the aggregate tumor carrying capacity C_max = (C_cap0 + K_vasc + CAF stromal support) * collagen barrier (see fibroblast_module_enhanced). K_vasc also gates immune access via vasc_ratio = K_vasc/V_T (H_vasc, Teff_module).');
				addspecies(comp, 'VEGF', 0, 'InitialAmountUnits', 'picogram/milliliter', 'Notes', 'VEGF concentration in tumor');

				p = addparameter(model, 'k_vas_growth', params.k_vas_growth.Value, 'ValueUnits', params.k_vas_growth.Units, 'ConstantValue', true, 'Notes', 'Tumor vasculature growth rate');
				p.UserData.Source = params.k_vas_growth.Notes;
				p.UserData.derivedFrom = params.k_vas_growth.derivedFrom;
				p = addparameter(model, 'k_vas_decay', params.k_vas_decay.Value, 'ValueUnits', params.k_vas_decay.Units, 'ConstantValue', true, 'Notes', 'Tumor vasculature inhibition rate');
				p.UserData.Source = params.k_vas_decay.Notes;
				p.UserData.derivedFrom = params.k_vas_decay.derivedFrom;
				% Per-cell tumor-volume scaling for the Hahnfeldt V^(2/3) inhibition term (#20).
				p = addparameter(model, 'vas_inhib_vol_scale', params.vas_inhib_vol_scale.Value, 'ValueUnits', params.vas_inhib_vol_scale.Units, 'ConstantValue', true, 'Notes', params.vas_inhib_vol_scale.Notes);
				p.UserData.Source = params.vas_inhib_vol_scale.Notes;
				p.UserData.derivedFrom = params.vas_inhib_vol_scale.derivedFrom;
				p = addparameter(model, 'k_vas_Csec', params.k_vas_Csec.Value, 'ValueUnits', params.k_vas_Csec.Units, 'ConstantValue', true, 'Notes', 'Angiogenic factor secretion rate');
				p.UserData.Source = params.k_vas_Csec.Notes;
				p.UserData.derivedFrom = params.k_vas_Csec.derivedFrom;
				p = addparameter(model, 'k_vas_deg', params.k_vas_deg.Value, 'ValueUnits', params.k_vas_deg.Units, 'ConstantValue', true, 'Notes', 'Angiogenic factor degradation rate');
				p.UserData.Source = params.k_vas_deg.Notes;
				p.UserData.derivedFrom = params.k_vas_deg.derivedFrom;
				p = addparameter(model, 'VEGF_50', params.VEGF_50.Value, 'ValueUnits', params.VEGF_50.Units, 'ConstantValue', true, 'Notes', 'Half-maximal angiogenic factor concentration for tumor capacity growth');
				p.UserData.Source = params.VEGF_50.Notes;
				p.UserData.derivedFrom = params.VEGF_50.derivedFrom;

				addrule(model, 'C_max = V_T.K_vasc', 'repeatedAssignment');
				addreaction(model, 'null -> V_T.VEGF', 'ReactionRate', 'k_vas_Csec*C_total', 'Notes', 'VEGF secretion by cancer cells');
				addreaction(model, 'V_T.VEGF -> null', 'ReactionRate', 'k_vas_deg*V_T.VEGF', 'Notes', 'VEGF degradation');
				addreaction(model, 'null -> V_T.K_vasc', 'ReactionRate', 'k_vas_growth*C_total*V_T.VEGF/(V_T.VEGF + VEGF_50)', 'Notes', 'Vascular growth');
				addreaction(model, 'V_T.K_vasc -> null', 'ReactionRate', 'k_vas_decay*V_T.K_vasc*(max(C_total,0)/cell*vas_inhib_vol_scale)^(2/3)', 'Notes', 'Vascular inhibition (Hahnfeldt 1999 endogenous-inhibition surface term; vas_inhib_vol_scale = per-cell tumor volume in mm^3)');
				addevent(model, 'C_total < 0.5*cell', 'V_T.K_vasc = 0.01*cell');
		end

		% Eradication threshold: ABSORBING. Below ~half a cell the population is
		% biologically extinct (no fractional cells; sub-1-cell survival is
		% stochastic, not deterministic), so snap to exactly 0. Because every term
		% in the cancer ODE carries a leading V_T.C factor (growth =
		% k_growth*V_T.C*log(...)), V_T.C = 0 is an invariant: growth is identically
		% 0 regardless of carrying capacity, so the tumor cannot regrow. The prior
		% target of 0.01*cell re-seeded a nonzero, growing remnant that climbed back
		% into the (correctly tumor-independent) C_cap0 carrying-capacity headroom —
		% a deterministic-regrowth ARTIFACT (audit V6/V13), not a capacity bug. No
		% carrying-capacity gating is needed; zero headroom is irrelevant when there
		% are zero cells. Inert on all current scenarios (none are sterilizing).
		addevent(model, 'V_T.C < 0.5*cell', 'V_T.C = 0*cell');

		% Update C_total rule
		model_rules = get(model, 'Rules');
		total_cancer_rule = model_rules(2);
		rule = get(total_cancer_rule, 'Rule');
		set(total_cancer_rule, 'Rule', [rule ' + V_T.' species_name]);

		% Rename
		rename(C, species_name);
		rename(k_growth, ['k_' species_name '_growth']);
		rename(k_death, ['k_' species_name '_death']);
end


----- FILE: core/modules/Teff_module.m (475 lines) -----
% Teff Module
%
% Models Teff transport and activation by APCs [Use before antigen corresponding module]
%
% Inputs: model        -- SimBiology model object with four compartments
%         ID           -- T cell-antigen ID number [must be unique]
%         params       -- object containing model parameter Values, Units, and Notes:
%         cancer_types -- cell array of strings containing names of cancer types Teff kill
%
% Outputs: model -- SimBiology model object with new Tcell module


function model = Teff_module(model,params,cancer_types)

% Species Names
species_name = 'CD8';
antigen = 'P1';

% Add Species (final names — no rename pattern)
% Naive T cells
nCD8_C  = addspecies(model.Compartment(1),'nCD8',params.nCD8_C.Value/params.nCD8_div.Value,'InitialAmountUnits','cell');
    set(nCD8_C,'Notes',['Number of naive ' species_name ' cells in the central compartment']);
nCD8_P  = addspecies(model.Compartment(2),'nCD8',params.nCD8_P.Value/params.nCD8_div.Value,'InitialAmountUnits','cell');
    set(nCD8_P,'Notes',['Number of naive ' species_name ' cells in the peripheral compartment']);
nCD8_LN = addspecies(model.Compartment(4),'nCD8',params.nCD8_LN.Value/params.nCD8_div.Value,'InitialAmountUnits','cell', 'Notes', ['Number of naive ' species_name ' cells in the lymph node']);
% Activated T cells
aCD8 = addspecies(model.Compartment(4),'aCD8',0,'InitialAmountUnits','cell', 'Notes', ['Number of activated ' species_name ' cells in the lymph node']);
% Mature T cells
CD8_C = addspecies(model.Compartment(1),'CD8',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the central compartment']);
CD8_P = addspecies(model.Compartment(2),'CD8',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the peripheral compartment']);
CD8_T = addspecies(model.Compartment(3),'CD8',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the tumor compartment']);
CD8_LN = addspecies(model.Compartment(4),'CD8',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the lymph node compartment']);

% Add Parameters (final names — no rename pattern)
div_CD8 = addparameter(model,'div_CD8',params.nCD8_div.Value,'ValueUnits',params.nCD8_div.Units, 'Notes', 'T Cell Diversity ');
div_CD8.UserData.Source = params.nCD8_div.Notes;
    div_CD8.UserData.derivedFrom = params.nCD8_div.derivedFrom;
n_CD8_clones = addparameter(model,'n_CD8_clones',params.n_clones_tum.Value,'ValueUnits',params.n_clones_tum.Units, 'Notes', 'Number of tumor-specific T cell clones ');
n_CD8_clones.UserData.Source = params.n_clones_tum.Notes;
    n_CD8_clones.UserData.derivedFrom = params.n_clones_tum.derivedFrom;
p = addparameter(model,'q_nCD8_LN_in',params.q_nCD8_LN_in.Value,'ValueUnits',params.q_nCD8_LN_in.Units, 'Notes', 'Rate of naive T cell transport into the LN ');
p.UserData.Source = params.q_nCD8_LN_in.Notes;
    p.UserData.derivedFrom = params.q_nCD8_LN_in.derivedFrom;
p = addparameter(model,'q_CD8_LN_out',params.q_CD8_LN_out.Value,'ValueUnits',params.q_CD8_LN_out.Units, 'Notes', 'Rate of activated T cell transport out of the LN ');
p.UserData.Source = params.q_CD8_LN_out.Notes;
    p.UserData.derivedFrom = params.q_CD8_LN_out.derivedFrom;
p = addparameter(model,'q_nCD8_LN_out',params.q_nCD8_LN_out.Value,'ValueUnits',params.q_nCD8_LN_out.Units, 'Notes', 'Rate of naive T cell transport out of the LN ');
p.UserData.Source = params.q_nCD8_LN_out.Notes;
    p.UserData.derivedFrom = params.q_nCD8_LN_out.derivedFrom;
p = addparameter(model,'k_CD8_pro',params.k_CD8_pro.Value,'ValueUnits',params.k_CD8_pro.Units, 'Notes', [species_name ' proliferation rate']);
p.UserData.Source = params.k_CD8_pro.Notes;
    p.UserData.derivedFrom = params.k_CD8_pro.derivedFrom;
% Tumor-local CD8 proliferation params (antigen-driven, PD-1-suppressed)
p = addparameter(model,'k_CD8_T_pro',params.k_CD8_T_pro.Value,'ValueUnits',params.k_CD8_T_pro.Units, 'Notes', 'Tumor-local CD8 proliferation rate (antigen-gated, PD-1-suppressed)');
p.UserData.Source = params.k_CD8_T_pro.Notes;
    p.UserData.derivedFrom = params.k_CD8_T_pro.derivedFrom;
p = addparameter(model,'rho_CD8_max',params.rho_CD8_max.Value,'ValueUnits',params.rho_CD8_max.Units, 'Notes', 'Max CD8 density in tumor (carrying capacity for local proliferation)');
p.UserData.Source = params.rho_CD8_max.Notes;
    p.UserData.derivedFrom = params.rho_CD8_max.derivedFrom;
% Density set-point for the quadratic CD8 crowding-death term (V3 stabilizer, 2026-07-17).
p = addparameter(model,'rho_CD8_crowd',params.rho_CD8_crowd.Value,'ValueUnits',params.rho_CD8_crowd.Units, 'Notes', 'Density set-point for CD8 crowding death (crowding = linear death at this density)');
p.UserData.Source = params.rho_CD8_crowd.Notes;
    p.UserData.derivedFrom = params.rho_CD8_crowd.derivedFrom;
% IL-2-niche cap boost RETIRED 2026-06-22 (in-tumor restructure). The cd8_fc fix
% (alpha_IL2_cap*H_IL2_cap scaling of rho_CD8_max) was a workaround for dead division
% destiny: when N_aT was stuck ~4.7 the treated CD8 fold-change had no source, so the
% CAP was made treatment-responsive to manufacture it. Now the IL2_niche QSS fires
% division destiny (N_aT ~12) and fills the reservoir, so the treated fold comes from
% the real mechanism (more help -> more divisions -> more reservoir -> more influx).
% A trace confirmed CD8 sits at <9% of even the physical cap in both arms and the 3.8x
% treated fold occurred with H_IL2_cap saturated flat -- the cap contributes nothing.
% Cap reverts to the physical rho_CD8_max*V_T (a far safety ceiling for the
% super-critical k_CD8_T_pro tail). H_IL2_cap, alpha_IL2_cap, IL2_cap_50 removed.
% Mechanistic T cell activation parameters
p = addparameter(model,'k_T_activation_per_APC',params.k_T_activation_per_APC.Value,'ValueUnits',params.k_T_activation_per_APC.Units, 'Notes', 'Rate of naive T cell activation per mature APC');
p.UserData.Source = params.k_T_activation_per_APC.Notes;
    p.UserData.derivedFrom = params.k_T_activation_per_APC.derivedFrom;
% CD4-help / CD40L licensing of cDC1 (three-cell model: Bennett/Schoenberger/Ridge
% 1998; cDC1-specific Ferris 2020 PMID 32433613). A cognate CD4 helper licenses the
% cross-presenting cDC1 (CD40-CD40L -> CD70/IL-12 burst), raising its ability to
% PRIME CD8. Declared here as a dimensionless multiplier (default 1 = no-op so the
% module is self-consistent if Th_module is absent); the governing rule
%   H_CD4_help = f_help_indep + (1-f_help_indep)*V_LN.Th/(V_LN.Th+Th_50_help)
% is added in Th_module.m, which owns the V_LN.Th helper pool (mirrors the
% H_IL6_M2 declare-here / rule-in-fibroblast pattern; Teff runs before Th in
% immune_oncology_model_PDAC.m). f_help_indep is a small help-INDEPENDENT floor
% (innate DAMP/IL-12 cDC1 maturation already cross-primes some CD8 -> additive
% amplifier, NOT a hard required gate; same floor logic as the ArgI #4 fix).
% Applied ONLY to the CD8/mcDC1 priming branch below, never the Th/mcDC2 branch
% (helpers are the help). H_P1 already gates antigen; this adds the orthogonal
% help axis, so cold low-antigen tumors prime CD8 poorly via BOTH (bounded by the
% floor + Hill saturation -> no runaway).
H_CD4_help = addparameter(model,'H_CD4_help',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'CD4-help/CD40L licensing multiplier on cDC1->CD8 priming (rule supplied by Th_module)');
p = addparameter(model,'k_CD8_death',params.k_CD8_death.Value,'ValueUnits',params.k_CD8_death.Units, 'Notes', [species_name ' death rate']);
p.UserData.Source = params.k_CD8_death.Notes;
    p.UserData.derivedFrom = params.k_CD8_death.derivedFrom;
p = addparameter(model,'q_CD8_P_in',params.q_CD8_P_in.Value,'ValueUnits',params.q_CD8_P_in.Units, 'Notes', 'rate of CD8+ T cell transport into the peripheral compartment ');
p.UserData.Source = params.q_CD8_P_in.Notes;
    p.UserData.derivedFrom = params.q_CD8_P_in.derivedFrom;
p = addparameter(model,'q_CD8_P_out',params.q_CD8_P_out.Value,'ValueUnits',params.q_CD8_P_out.Units, 'Notes', 'rate of CD8+ T cell transport out of the peripheral compartment ');
p.UserData.Source = params.q_CD8_P_out.Notes;
    p.UserData.derivedFrom = params.q_CD8_P_out.derivedFrom;
p = addparameter(model,'q_CD8_T_in',params.q_CD8_T_in.Value,'ValueUnits',params.q_CD8_T_in.Units, 'Notes', 'rate of CD8+ T cell transport into the tumor compartment ');
p.UserData.Source = params.q_CD8_T_in.Notes;
    p.UserData.derivedFrom = params.q_CD8_T_in.derivedFrom;
p = addparameter(model,'q_nCD8_P_in',params.q_nCD8_P_in.Value,'ValueUnits',params.q_nCD8_P_in.Units, 'Notes', 'rate of naive CD8+ T cell transport into the peripheral compartment ');
p.UserData.Source = params.q_nCD8_P_in.Notes;
    p.UserData.derivedFrom = params.q_nCD8_P_in.derivedFrom;
p = addparameter(model,'q_nCD8_P_out',params.q_nCD8_P_out.Value,'ValueUnits',params.q_nCD8_P_out.Units, 'Notes', 'rate of naive CD8+ T cell transport out of the peripheral compartment ');
p.UserData.Source = params.q_nCD8_P_out.Notes;
    p.UserData.derivedFrom = params.q_nCD8_P_out.derivedFrom;
p = addparameter(model,'Q_nCD8_thym',params.Q_nCD8_thym.Value,'ValueUnits',params.Q_nCD8_thym.Units, 'Notes', 'Thymic output of naive CD8+ T cells');
p.UserData.Source = params.Q_nCD8_thym.Notes;
    p.UserData.derivedFrom = params.Q_nCD8_thym.derivedFrom;
p = addparameter(model,'k_nCD8_pro',params.k_nCD8_pro.Value,'ValueUnits',params.k_nCD8_pro.Units, 'Notes', 'rate of naive CD8+ T cell proliferation ');
p.UserData.Source = params.k_nCD8_pro.Notes;
    p.UserData.derivedFrom = params.k_nCD8_pro.derivedFrom;
K_nCD8_pro = addparameter(model,'K_nCD8_pro',params.K_nT_pro.Value,'ValueUnits',params.K_nT_pro.Units, 'Notes', 'half-maximal peripheral proliferation of naive CD8+ T cells');
K_nCD8_pro.UserData.Source = params.K_nT_pro.Notes;
    K_nCD8_pro.UserData.derivedFrom = params.K_nT_pro.derivedFrom;
p = addparameter(model,'k_nCD8_death',params.k_nT_death.Value,'ValueUnits',params.k_nT_death.Units, 'Notes', 'rate of naive CD8+ T cell death ');
p.UserData.Source = params.k_nT_death.Notes;
    p.UserData.derivedFrom = params.k_nT_death.derivedFrom;

k_C_CD8_exh = addparameter(model,'k_C_CD8_exh',params.k_Tcell.Value,'ValueUnits',params.k_Tcell.Units, 'Notes', 'Rate of T cell exhaustion by cancer cells ');
k_C_CD8_exh.UserData.Source = params.k_Tcell.Notes;
    k_C_CD8_exh.UserData.derivedFrom = params.k_Tcell.derivedFrom;

p = addparameter(model,'k_stiff_CD8_exh',params.k_stiff_CD8_exh.Value,'ValueUnits',params.k_stiff_CD8_exh.Units, 'Notes', 'Rate of stiffness-mediated T cell exhaustion');
p.UserData.Source = params.k_stiff_CD8_exh.Notes;
    p.UserData.derivedFrom = params.k_stiff_CD8_exh.derivedFrom;
% Baseline exhaustion parameters (chronic antigen exposure)
p = addparameter(model,'k_CD8_basal_exh',params.k_CD8_basal_exh.Value,'ValueUnits',params.k_CD8_basal_exh.Units, 'Notes', 'Baseline exhaustion rate from chronic TCR stimulation');
p.UserData.Source = params.k_CD8_basal_exh.Notes;
    p.UserData.derivedFrom = params.k_CD8_basal_exh.derivedFrom;
p = addparameter(model,'K_C_exh',params.K_C_exh.Value,'ValueUnits',params.K_C_exh.Units, 'Notes', 'Cancer cell number for half-maximal exhaustion induction');
p.UserData.Source = params.K_C_exh.Notes;
    p.UserData.derivedFrom = params.K_C_exh.derivedFrom;
% Exhausted T cell death rate (prevents indefinite accumulation)
p = addparameter(model,'k_CD8_exh_death',params.k_CD8_exh_death.Value,'ValueUnits',params.k_CD8_exh_death.Units, 'Notes', 'Death rate of exhausted CD8 T cells');
p.UserData.Source = params.k_CD8_exh_death.Notes;
    p.UserData.derivedFrom = params.k_CD8_exh_death.derivedFrom;
% Anti-PD-1 reinvigoration rate of progenitor-exhausted CD8 (mid-tier cA-C4)
p = addparameter(model,'k_reinvig',params.k_reinvig.Value,'ValueUnits',params.k_reinvig.Units, 'Notes', 'Max anti-PD-1 reinvigoration rate of progenitor-exhausted CD8 (at full PD-1 occupancy)');
p.UserData.Source = params.k_reinvig.Notes;
    p.UserData.derivedFrom = params.k_reinvig.derivedFrom;
% Progenitor-exhausted (Tpex) reservoir parameters (gateway exhaustion topology)
p = addparameter(model,'rho_pex_max',params.rho_pex_max.Value,'ValueUnits',params.rho_pex_max.Units, 'Notes', 'Niche carrying-capacity density for the progenitor-exhausted (Tpex) reservoir');
p.UserData.Source = params.rho_pex_max.Notes;
    p.UserData.derivedFrom = params.rho_pex_max.derivedFrom;
% p_pex_renew RETIRED (2026-06-17): the generative self-renewal term it scaled
% self-ignited the reservoir to the niche cap regardless of inflow, decoupling
% terminal exhaustion from its biological drivers. Reservoir is now inflow-sourced
% (the four CD8->CD8_pex exhaustion routes, niche-capped) with self-renewal folded
% into slow turnover (k_pex_death). See toy: /tmp/pex_loop_toy.py, pex_reservoir_toy.py.
p = addparameter(model,'k_pex_diff',params.k_pex_diff.Value,'ValueUnits',params.k_pex_diff.Units, 'Notes', 'Differentiation rate of Tpex -> terminal exhausted CD8');
p.UserData.Source = params.k_pex_diff.Notes;
    p.UserData.derivedFrom = params.k_pex_diff.derivedFrom;
p = addparameter(model,'k_pex_death',params.k_pex_death.Value,'ValueUnits',params.k_pex_death.Units, 'Notes', 'Death rate of progenitor-exhausted (Tpex) CD8 (~0.4x k_CD8_exh_death, Miller 2019)');
p.UserData.Source = params.k_pex_death.Notes;
    p.UserData.derivedFrom = params.k_pex_death.derivedFrom;
p = addparameter(model,'k_pex_reflux',params.k_pex_reflux.Value,'ValueUnits',params.k_pex_reflux.Units, 'Notes', 'Constitutive Tpex -> effector reflux rate (homeostatic stem-like replenishment)');
p.UserData.Source = params.k_pex_reflux.Notes;
    p.UserData.derivedFrom = params.k_pex_reflux.derivedFrom;
% H_pore_T and H_stiff_Texh are defined in fibroblast_module_enhanced.m
% (forward references resolved by SimBiology at simulation time)

% CXCL12-mediated T cell exclusion (PDAC-specific)
H_CXCL12_Texcl = addparameter(model,'H_CXCL12_Texcl',0,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for CXCL12-mediated T cell exclusion');

% Vascular-access gating of blood->tumor extravasation (PDAC hypovascularity).
% V_T.K_vasc (vasculature-dependent carrying capacity, from cancer_module) grows
% slower than V_T as the tumor progresses, so vascular density V_T.K_vasc/V_T falls.
% H_vasc multiplies the per-volume extravasation rate of every blood->tumor
% recruitment reaction (CD8 baseline here; CD8/Th/NK CXCR3 routes in
% chemotaxis_module). vasc_ratio is a dimensionless intermediate so the ^n_vasc
% term doesn't trip SimBiology dimensional analysis (same pattern as pO2_ratio).
p = addparameter(model,'K50_vasc',params.K50_vasc.Value,'ValueUnits',params.K50_vasc.Units, 'Notes', 'EC50 for vascular-access gating of extravasation (V_T.K_vasc/V_T)');
p.UserData.Source = params.K50_vasc.Notes;
    p.UserData.derivedFrom = params.K50_vasc.derivedFrom;
p = addparameter(model,'n_vasc',params.n_vasc.Value,'ValueUnits',params.n_vasc.Units, 'Notes', 'Hill coefficient for vascular-access gating of extravasation');
p.UserData.Source = params.n_vasc.Notes;
    p.UserData.derivedFrom = params.n_vasc.derivedFrom;
addparameter(model,'vasc_ratio',0,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Vascular density (V_T.K_vasc/V_T) normalized by K50_vasc (dimensionless intermediate)');
addrule(model,'vasc_ratio = (V_T.K_vasc/V_T)/K50_vasc','repeatedAssignment');
H_vasc = addparameter(model,'H_vasc',0,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Vascular-access Hill: per-volume extravasation efficiency, falls as the tumor outgrows its vasculature');
addrule(model,'H_vasc = vasc_ratio^n_vasc/(1 + vasc_ratio^n_vasc)','repeatedAssignment');

% k_Treg_CD8_exh is already in the model (created by Treg_module)

% Antigen Default Hill Function
p = addparameter(model,['H_' antigen],1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', ['Hill function of tumor antigen ' antigen]);

% Add Reactions
% Thymic output of naive T cell
reaction = addreaction(model,'null -> V_C.nCD8');
    set(reaction,'ReactionRate','Q_nCD8_thym/div_CD8');
    set(reaction,'Notes','Thymic output of naive T cell to blood');
% Naive T cell proliferation in the peripheral compartment and the LN compartment
reaction = addreaction(model,'null -> V_P.nCD8');
    set(reaction,'ReactionRate','k_nCD8_pro/div_CD8*V_P.nCD8/(K_nCD8_pro/div_CD8+V_P.nCD8)');
    set(reaction,'Notes','Naive T cell proliferation in the peripheral compartment');
reaction = addreaction(model,'null -> V_LN.nCD8');
    set(reaction,'ReactionRate','k_nCD8_pro/div_CD8*V_LN.nCD8/(K_nCD8_pro/div_CD8+V_LN.nCD8)');
    set(reaction,'Notes','Naive T cell proliferation in the TDLN compartment');
% Naive T cell death
reaction = addreaction(model,'V_P.nCD8 -> null');
    set(reaction,'ReactionRate','k_nCD8_death*V_P.nCD8');
    set(reaction,'Notes','Naive T cell death in the peripheral compartment');
reaction = addreaction(model,'V_C.nCD8 -> null');
    set(reaction,'ReactionRate','k_nCD8_death*V_C.nCD8');
    set(reaction,'Notes','Naive T cell death in the central compartment');
reaction = addreaction(model,'V_LN.nCD8 -> null');
    set(reaction,'ReactionRate','k_nCD8_death*V_LN.nCD8');
    set(reaction,'Notes','Naive T cell death in the TDLN compartment');
% Naive T cell transport into and out of the peripheral compartment
reaction = addreaction(model,'V_C.nCD8 -> V_P.nCD8');
    set(reaction,'ReactionRate','q_nCD8_P_in*V_C.nCD8');
    set(reaction,'Notes','Naive T cell entry into the peripheral compartment');
reaction = addreaction(model,'V_P.nCD8 -> V_C.nCD8');
    set(reaction,'ReactionRate','q_nCD8_P_out*V_P.nCD8');
    set(reaction,'Notes','Naive T cell exit from the peripheral compartment');
% Naive T cell transport into and out of the lymph node
reaction = addreaction(model,'V_C.nCD8 -> V_LN.nCD8');
    set(reaction,'ReactionRate','q_nCD8_LN_in*V_C.nCD8');
    set(reaction,'Notes','Naive T cell entry into the lymph node');
reaction = addreaction(model,'V_LN.nCD8 -> V_C.nCD8');
    set(reaction,'ReactionRate','q_nCD8_LN_out*V_LN.nCD8');
    set(reaction,'Notes','Naive T cell exit from the lymph node');

% Naive T cell activation - mechanistic clonal expansion model
reaction = addreaction(model,'V_LN.nCD8 -> null');
    set(reaction,'ReactionRate',['k_T_activation_per_APC*V_LN.mcDC1*H_' antigen '*V_LN.nCD8*H_CD4_help']);
    set(reaction,'Notes','Naive CD8 T cell activation by mature cDC1 (cross-presentation), licensed by CD4 help (H_CD4_help)');
reaction = addreaction(model,'null -> V_LN.aCD8');
    set(reaction,'ReactionRate',['k_T_activation_per_APC*V_LN.mcDC1*H_' antigen '*V_LN.nCD8*H_CD4_help*n_CD8_clones']);
    set(reaction,'Notes','Naive CD8 -> activated CD8 commitment (x clone diversity). Clonal EXPANSION is carried solely by the 2^N_aT proliferation cascade below (N_aT = N_div_base + N_div_costim*H_CD28 + N_IL2_CD8*IL2hill, Marchingo 2014). The former *n_T_expansion_burst fold-factor here double-counted that expansion (audit V12; the Butz1998 submodel forward model itself sums log2(burst)+N_aT) and was removed.');
% Activated T cell proliferation
reaction = addreaction(model,'V_LN.aCD8 -> null');
    set(reaction,'ReactionRate','k_CD8_pro/N_aT*V_LN.aCD8');
    set(reaction,'Notes',['a' species_name ' cell proliferation']);
reaction = addreaction(model,'null -> V_LN.CD8');
    set(reaction,'ReactionRate','k_CD8_pro/N_aT*2^(N_aT)*V_LN.aCD8');
    set(reaction,'Notes',['a' species_name ' cell proliferation']);

% T cell Death
reaction = addreaction(model,'V_C.CD8 -> null');
    set(reaction,'ReactionRate','k_CD8_death*V_C.CD8');
    set(reaction,'Notes','T cell death in the central compartment');
reaction = addreaction(model,'V_P.CD8 -> null');
    set(reaction,'ReactionRate','k_CD8_death*V_P.CD8');
    set(reaction,'Notes','T cell death in the peripheral compartment');
reaction = addreaction(model,'V_LN.CD8 -> null');
    set(reaction,'ReactionRate','k_CD8_death*V_LN.CD8');
    set(reaction,'Notes','T cell death in the lymph node compartment');
% NOTE (2026-06-22, in-tumor restructure): tumoral CD8 linear death is RESTORED
% (it was removed 2026-06-18 to make the cap bind). The June removal was a numerical
% convenience, not biology: death and exhaustion are distinct fates (a live effector
% can die OR go dysfunctional), so both belong. Restoring death converts the level
% from cap-set (rho_CD8_max-pinned, over-dispersed because the sigma=2 k_CD8_T_pro
% prior straddles the prolif=exhaustion bifurcation and X* diverges as prolif->exh)
% to an INFLUX/TURNOVER balance X* = influx/(k_CD8_death + exhaustion - prolif).
% Restoring death raises the bifurcation threshold from exhaustion (~0.13/day,
% backed out of the baseline trace) to k_CD8_death+exhaustion (~0.23/day), cutting
% the cap-slam tail ~32%->22% of draws, AND keeps the balance denominator safely
% off zero (~0.18 vs ~0.08) so X* no longer diverges near the bifurcation -- that is
% the cd8_pct/cd4_pct over-dispersion fix. The physical cap rho_CD8_max*V_T is kept
% as a far safety ceiling for the residual super-critical tail (CD8 sits <9% of it).
% COUPLING: death ~2.3x lowers X*, so the influx side (door via V_C.CD8 / q_CD8_T_in,
% seed) must rise in step to hold cd8_density -- tracked in the restructure plan.
% k_CD8_death keeps its De Boer & Perelson 1995 anchor; k_CD8_T_pro keeps Blessin.
% Tumor-local CD8 proliferation (PDAC TME-driven, capped by rho_CD8_max).
% Captures in-tumor TIL clonal expansion. Rate k_CD8_T_pro is anchored by the
% Blessin 2021 PDAC Ki67=12% submodel target — a *realized* in-vivo proliferation
% rate already gated by antigen availability, cytokine niche, and exhaustion in
% the actual PDAC TME. This rate is deliberately NOT gated again by H_P1 (the
% aggregate pMHC-TCR Hill, also used for LN naive priming): gating it would
% double-count antigen availability against the empirical Ki67 anchor, which
% already reflects in-vivo antigen exposure. (Historical note: an earlier
% revision justified this de-gating by claiming H_P1 ~ 0.07 throughout under a
% submodel-anchored p1_50; that is stale — p1_50 is no longer submodel-anchored
% and H_P1 now sits ~0.58 at the posterior. The de-gating still holds on the
% Ki67-double-counting argument, independent of the H_P1 magnitude.)
% V_T.CD8 here is the live (non-exhausted) pool — exhausted cells partition into
% V_T.CD8_exh via existing routes, so (1-H_PD1_C1) gating would also double-count.
% PD-1+ TIL proliferate readily (Ki67+); PD-1 suppresses killing, not division.
% Post-antigen-clearance, the k_cell_clear × K_C2_recruit/(C^2+K_C2_recruit)
% route drains V_T.CD8 — that, not H_P1, is the correct healthy-state attractor.
reaction = addreaction(model,'null -> V_T.CD8');
    set(reaction,'ReactionRate','k_CD8_T_pro*V_T.CD8/(1 + V_T.CD8/(rho_CD8_max*V_T + cell))');
    set(reaction,'Notes','Tumor-local CD8 proliferation, SATURATING in density (Blessin-anchored k_pro; rho_CD8_max*V_T is the half-saturation density, NOT a hard ceiling). Reformulated 2026-07-13 from the logistic k_pro*CD8*(1 - CD8/cap): see notes/model/tcell_carrying_capacity_inversion.md. The logistic has no max(0,.) clamp, so once GVAX drove CD8 past the cap the "proliferation" reaction ran as a QUADRATIC SINK whose strength scaled with k_pro -- raising CD8 proliferation destroyed CD8 (4x k_CD8_T_pro -> 0.775x CD8), and influx sensitivity was crushed to a square root. The pools sit AT the cap boundary (d21 CD8/cap ~1.1 at the submodel-anchored theta), so the sign flipped exactly where the model lives. The saturating form is monotone in k_pro and in influx at every density, so behaviour no longer depends on which side of the cap a draw lands. The pool is bounded by k_CD8_death (restored 2026-06-22), not by the cap. Influx/turnover sets the level -- as this comment always claimed, but which the logistic did not deliver.');
% Tumor-local CD8 homeostatic death (RESTORED 2026-06-22 in-tumor restructure).
% Ordinary effector apoptosis/AICD, distinct from exhaustion (which is a separate
% fate routing to CD8_pex/CD8_exh). Mirrors the circulating-compartment CD8 death
% (V_C/V_P/V_LN) and shares the k_CD8_death De Boer & Perelson 1995 anchor. This is
% the +k_CD8_death term in the influx/turnover balance that sets the in-tumor level.
reaction = addreaction(model,'V_T.CD8 -> null');
    set(reaction,'ReactionRate','k_CD8_death*V_T.CD8*(1 + V_T.CD8/(rho_CD8_crowd*V_T + cell))');
    set(reaction,'Notes','Tumor-local homeostatic CD8 death with a density-dependent CROWDING term (V3 stabilizer, 2026-07-17). Linear apoptosis/AICD k_CD8_death*CD8 plus a quadratic crowding death k_CD8_death*CD8^2/(rho_CD8_crowd*V_T) representing cytokine/nutrient competition (per-cell survival drops as local CD8 density rises). The crowding term is NOT meant to lower the target CD8 level -- it removes the near-critical runaway. With linear birth vs linear death the in-tumor CD8 balance sits at a bifurcation (below it CD8 collapses, above it the coupled tumour/immune loop diverges to NaN; ~30% of prior draws blow up and the ~62 cells/mm^2 target lives on that edge). The C^2 death bounds the high-density branch, converting the explode side into a finite steady state so the high-density regime becomes reachable. Crowding equals the linear death at density = rho_CD8_crowd (2e7 cell/mL ~ 220 cells/mm^2), ~28% extra death at the target. Distinct from exhaustion routing.');
% k_CD8_seed REMOVED 2026-07-13. A cancer-gated constitutive CD8 homing flux was added here in
% v24 (732b9f6) to stop ~1/3 of virtual patients collapsing to an unphysical ~0 CD8 -- V_T.CD8=0
% is a fixed point of the proportional effector+Tpex cascade, and draws with k_CD8_T_pro below
% the ~0.15/day exhaustion-drain bifurcation free-fell into it. That was a band-aid on a SUPPLY
% bug: 7c0366d fixed the supply chain properly (k_T_activation_per_APC bound to Bousso, residence
% re-anchor, CXCR3 revival, CXCL9 anchor) and took cd8_density from 0.005 to 21 /mm^2, so the
% collapse branch no longer exists and the seed was commented out. The parameter was nonetheless
% left registered at Value=0 and never entered pdac_priors.csv, so it rode into the SBML/C++ as a
% dead constant with no consumers. Parameter and reaction are now both gone. The CD4 analog
% k_Th_seed (Th_module.m) is deliberately RETAINED and live -- the cd4_pct bistability it guards
% against is still unfixed. See notes/calibration/d21_composition_tension_diagnosis.md.
% Baseline T cell exhaustion from chronic antigen exposure (PDL1-independent route).
% Gated by (1-H_PD1_C1) to avoid additive double-counting with the PDL1-mediated
% chronic-antigen exhaustion route below (k_C_CD8_exh × H_PD1_C1). Both routes
% are driven by the same chronic-antigen pool; the PDL1-dependent mechanism
% should *replace*, not add to, the PDL1-independent baseline as PD-1:PDL1
% engagement increases. (Inverse of the proliferation-side reasoning at lines
% 204-207 above, where gating by (1-H_PD1_C1) would *cause* double-counting.)
reaction = addreaction(model,'V_T.CD8 -> V_T.CD8_pex');
    set(reaction,'ReactionRate','k_CD8_basal_exh*V_T.CD8*C_total/(C_total+K_C_exh+cell)*(1-H_PD1_C1)*(1 - V_T.CD8_pex/(rho_pex_max*V_T + cell))');
    set(reaction,'Notes','Baseline T cell exhaustion from chronic antigen exposure (PDL1-indep; gated by 1-H_PD1_C1 to avoid double-counting with route 4 below). Gateway: enters the progenitor-exhausted (Tpex) reservoir, not terminal.');

% T cell clearance upon Ag clearance
reaction = addreaction(model,'V_T.CD8 -> V_T.CD8_exh');
    set(reaction,'ReactionRate','k_cell_clear*V_T.CD8*(K_C2_recruit/(C_total^2 + K_C2_recruit))');
    set(reaction,'Notes','T cell clearance upon antigen clearance');

% T cell exhaustion from Treg (Treg-mediated suppression -> exhausted phenotype)
reaction = addreaction(model,'V_T.CD8 -> V_T.CD8_pex');
    set(reaction,'ReactionRate','k_Treg_CD8_exh*V_T.CD8*Tregs_/(V_T.CD8+Tregs_+cell)*(1 - V_T.CD8_pex/(rho_pex_max*V_T + cell))');
    set(reaction,'Notes','T cell exhaustion from Tregs (gateway: enters Tpex reservoir)');
% T cell exhaustion from cancer (PD-1/PD-L1 mediated)
reaction = addreaction(model,'V_T.CD8 -> V_T.CD8_pex');
    set(reaction,'ReactionRate','k_C_CD8_exh*V_T.CD8*C_total/(C_total+V_T.CD8+cell)*H_PD1_C1*(1 - V_T.CD8_pex/(rho_pex_max*V_T + cell))');
    set(reaction,'Notes','T cell exhaustion from cancer (PD-1 mediated; gateway: enters Tpex reservoir)');
% T cell exhaustion from ECM (desmoplasia-induced)
reaction = addreaction(model,'V_T.CD8 -> V_T.CD8_pex');
    set(reaction,'ReactionRate','k_stiff_CD8_exh*V_T.CD8*H_stiff_Texh*(1 - V_T.CD8_pex/(rho_pex_max*V_T + cell))');
    set(reaction,'Notes','T cell exhaustion from ECM (gateway: enters Tpex reservoir)');

% Terminal exhausted T cell death (prevents indefinite accumulation)
reaction = addreaction(model,'V_T.CD8_exh -> null');
    set(reaction,'ReactionRate','k_CD8_exh_death*V_T.CD8_exh');
    set(reaction,'Notes','Death of terminally exhausted CD8 T cells');

% --- Progenitor-exhausted (Tpex) reservoir dynamics (INFLOW-SOURCED topology) ---
% Effector CD8 exhaust into V_T.CD8_pex (the four exhaustion routes above, each now
% niche-capped by (1 - CD8_pex/(rho_pex_max*V_T))), which differentiates to terminal
% CD8_exh, turns over slowly (k_pex_death folds in self-renewal as persistence), and
% refluxes to the effector pool. REFORMULATED 2026-06-17: the previous generative
% self-renewal (null -> CD8_pex at p_pex_renew*P*(1-P/cap), net-positive vs outflow)
% self-ignited the reservoir to the niche cap regardless of effector inflow. That
% pinned terminal exhaustion to rho_pex_max*k_pex_diff and DECOUPLED it from the
% Treg/cancer/stiffness/chronic-Ag routes that should drive it (toy: 1000x inflow
% sweep moved terminal exhausted only ~5.7x; cap sweep moved it linearly). The niche
% now caps the INFLOW (Jansen 2019 niche capacity preserved as a ceiling, not a
% self-filling attractor); the reservoir is sustained by exhaustion inflow, so
% cd8exh re-couples to exhaustion biology. Effector setpoint stability is carried by
% the effector's own logistic cap (rho_CD8_max) + trafficking inflow, not by a
% reservoir reflux floor (verified in /tmp/pex_loop_toy.py: effector smooth vs k_pro,
% no knife-edge). See notes + feedback_misses_are_formulation_not_priors.
% Tpex -> terminal exhausted differentiation
reaction = addreaction(model,'V_T.CD8_pex -> V_T.CD8_exh');
    set(reaction,'ReactionRate','k_pex_diff*V_T.CD8_pex');
    set(reaction,'Notes','Differentiation of progenitor-exhausted (Tpex) to terminal exhausted CD8');
% Tpex death (slower than terminal; Miller 2019 Fig 3f progenitor ~0.4x terminal)
reaction = addreaction(model,'V_T.CD8_pex -> null');
    set(reaction,'ReactionRate','k_pex_death*V_T.CD8_pex');
    set(reaction,'Notes','Death of progenitor-exhausted (Tpex) CD8 (~0.4x terminal, Miller 2019)');
% Constitutive (therapy-independent) Tpex -> effector reflux: stem-like progenitors
% homeostatically replenish the functional effector pool even without checkpoint
% blockade (Siddiqui 2019). Bounded by the effector carrying cap (rho_CD8_max in the
% proliferation reaction), so it cannot run away. The anti-PD-1 k_reinvig arm above
% boosts this same progenitor->effector transition under therapy.
reaction = addreaction(model,'V_T.CD8_pex -> V_T.CD8');
    set(reaction,'ReactionRate','k_pex_reflux*V_T.CD8_pex');
    set(reaction,'Notes','Constitutive Tpex -> effector reflux (homeostatic stem-like replenishment of functional CD8)');
% Anti-PD-1 reinvigoration (reflux arm): ONLY progenitor-exhausted (Tpex) cells are
% rescued back to the effector pool; terminal CD8_exh cannot be reinvigorated
% (Miller/Siddiqui 2019). Gated by anti-PD-1 occupancy (phi_aPD1_C1, =0 without nivo),
% so this arm is INERT at baseline -- it does not affect the diagnosis-state CD8 count.
% NOTE: the k_reinvig submodel anchor (k_reinvig_PDAC_deriv001) was derived from a
% competition identity assuming the OLD lumped-pool topology (f = k_reinvig/(k_reinvig
% +k_CD8_exh_death)); with Tpex now an explicit pool that mapping must be revisited in
% the phase-2 checkpoint-coupling pass.
reaction = addreaction(model,'V_T.CD8_pex -> V_T.CD8');
    set(reaction,'ReactionRate','k_reinvig*V_T.CD8_pex*phi_aPD1_C1');
    set(reaction,'Notes','Anti-PD-1 reinvigoration: progenitor-exhausted (Tpex) CD8 reflux to effector pool (terminal cells not rescued; cA-C4)');

% T cell transport
% Central & Peripheral
reaction = addreaction(model,'V_C.CD8 -> V_P.CD8');
    set(reaction,'ReactionRate','q_CD8_P_in*V_C.CD8');
    set(reaction,'Notes','T cell transport into the peripheral compartment');
reaction = addreaction(model,'V_P.CD8 -> V_C.CD8');
    set(reaction,'ReactionRate','q_CD8_P_out*V_P.CD8');
    set(reaction,'Notes','T cell transport out of the peripheral compartment');
% Central & tumor (with CXCL12-mediated exclusion + vascular-access gating for PDAC)
reaction = addreaction(model,'V_C.CD8 -> V_T.CD8');
    set(reaction,'ReactionRate','q_CD8_T_in*V_T*V_C.CD8*(C_total^2/(C_total^2 + K_C2_recruit))*(1-H_CXCL12_Texcl)*H_vasc');
    set(reaction,'Notes','T cell transport into the tumor compartment (reduced by CXCL12-mediated exclusion and vascular-access gating H_vasc). NOTE: the desmoplastic pore barrier (1-H_pore_T) is deliberately NOT applied here — V_T is the whole tumor region including stroma, and V_T.CD8 (matching the observed cd8_density) counts stromal CD8. PDAC immune exclusion keeps CD8 in the stroma but away from cancer nests, which is represented on the KILL rate (1-H_pore_T in k_C_Tcell_eff), not on infiltration into the region.');
% Central & LN
reaction = addreaction(model,'V_LN.CD8 -> V_C.CD8');
    set(reaction,'ReactionRate','q_CD8_LN_out*V_LN.CD8');
    set(reaction,'Notes','T cell transport out of the lymph node compartment');

% Get Model Rules for Updating
model_rules = get(model,'Rules');

% Update Total T Cells in tumor (Rule 3)
Tcell_rule = model_rules(3);
rule = get(Tcell_rule,'Rule');
set(Tcell_rule,'Rule',[rule '+V_T.' species_name]);

% Update Total T Cells in LN (Rule 4)
Tcell_rule = model_rules(4);
rule = get(Tcell_rule,'Rule');
set(Tcell_rule,'Rule',[rule '+V_LN.' species_name]);

% R50_Treg: Treg:Teff ratio for 50% inhibition of killing (PRIMARY calibration parameter)
R50_Treg = addparameter(model,'R50_Treg',params.R50_Treg.Value,'ValueUnits',params.R50_Treg.Units, 'Notes', 'Treg:Teff ratio for 50% inhibition of T cell killing');
R50_Treg.UserData.Source = params.R50_Treg.Notes;
    R50_Treg.UserData.derivedFrom = {params.R50_Treg.Notes};

% K_T_Treg: Derived from R50_Treg for use in equations (K_T_Treg = 1/R50_Treg)
K_T_Treg = addparameter(model,'K_T_Treg',params.K_T_Treg.Value,'ValueUnits',params.K_T_Treg.Units,'ConstantValue',false, 'Notes', 'Treg inhibition factor (derived: 1/R50_Treg)');
K_T_Treg.UserData.Source = params.K_T_Treg.Notes;
    K_T_Treg.UserData.derivedFrom = params.K_T_Treg.derivedFrom;
addrule(model, 'K_T_Treg = 1/R50_Treg', 'repeatedAssignment');
% Mechanistic tumor killing parameters
p = addparameter(model,'v_T_search_volume',params.v_T_search_volume.Value,'ValueUnits',params.v_T_search_volume.Units, 'Notes', 'Volume searched by one T cell per day');
p.UserData.Source = params.v_T_search_volume.Notes;
    p.UserData.derivedFrom = params.v_T_search_volume.derivedFrom;
p = addparameter(model,'p_T_kill_per_contact',params.p_T_kill_per_contact.Value,'ValueUnits',params.p_T_kill_per_contact.Units, 'Notes', 'Kill probability per T cell-tumor contact');
p.UserData.Source = params.p_T_kill_per_contact.Notes;
    p.UserData.derivedFrom = params.p_T_kill_per_contact.derivedFrom;
% Emax_TGFb_Teff: max fractional TGFb suppression of killing (partial antagonist).
% Floors the TGFb gate so saturating TGFb suppresses at most Emax_TGFb_Teff (~40%,
% Ahmadzadeh 2005 Fig 4C plateau) rather than driving killing to zero.
p = addparameter(model,'Emax_TGFb_Teff',params.Emax_TGFb_Teff.Value,'ValueUnits',params.Emax_TGFb_Teff.Units, 'Notes', 'Max fractional TGFb suppression of CD8 killing (Ahmadzadeh 2005 plateau)');
p.UserData.Source = params.Emax_TGFb_Teff.Notes;
    p.UserData.derivedFrom = params.Emax_TGFb_Teff.derivedFrom;

% Effective T cell killing rate (computed parameter)
k_C_Tcell_eff = addparameter(model,'k_C_Tcell_eff',0,'ValueUnits','1/day','ConstantValue',false, 'Notes', 'Effective T cell killing rate including all inhibition factors');

% Add repeated assignment rule for effective T cell killing rate
% TODO: k_C_Tcell_eff conflates spatial access (pore exclusion), functional state
% (Treg/TGFb suppression), and synapse-level inhibition (PD-1) into one rate.
% Future: decompose into infiltration flux × contact rate × per-contact kill probability.
tcellEffRuleTxt = 'k_C_Tcell_eff = p_T_kill_per_contact * v_T_search_volume * V_T.CD8 / V_T / cell * (1-H_pore_T) * V_T.CD8/(V_T.CD8+K_T_Treg*Tregs_+cell) * (1-H_PD1_C1) * (1-Emax_TGFb_Teff*H_TGFb_Teff)';

% Get existing rules to check for duplicates
R = sbioselect(model,'Type','rule');
didReplaceTcellEff = false;
for k = 1:numel(R)
    if contains(strrep(R(k).Rule,' ',''), 'k_C_Tcell_eff=')
        set(R(k),'Rule',tcellEffRuleTxt); didReplaceTcellEff = true;
    end
end
if ~didReplaceTcellEff
    addrule(model, tcellEffRuleTxt, 'repeatedAssignment');
end

% Update Cancer Killing by T Cells (Rule 5)
if (exist('cancer_types','var'))
    for i = 1:length(cancer_types)
        reaction = addreaction(model,['V_T.' cancer_types{i} ' -> V_T.C_x']);
            set(reaction,'ReactionRate',['k_C_Tcell_eff*V_T.' cancer_types{i}]);
            set(reaction,'Notes','Cancer cell killing by T cells');
        rule = get(model_rules(5),'Rule');
            set(model_rules(5),'Rule',[rule,'+(k_' cancer_types{i} '_death+k_' cancer_types{i} '_therapy)*V_T.' cancer_types{i} '+k_C_Tcell_eff*V_T.' cancer_types{i}]);
    end
end

warning('off','SimBiology:DimAnalysisNotDone_MatlabFcn_Dimensionless');


----- FILE: core/modules/Treg_module.m (267 lines) -----
% Treg Module
%
% Models Treg transport and activation by APCs [Use before antigen corresponding module]
%
% Inputs: model        -- SimBiology model object with four compartments
%         params       -- object containing model parameter Values, Units, and Notes:
%
% Outputs: model -- SimBiology model object with new Tcell module


function model = Treg_module(model,params)

% Species Names
species_name = 'Treg';
antigen = 'P0';

% Add Species (final names — no rename pattern)
% Naive T cells
nCD4_C  = addspecies(model.Compartment(1),'nCD4',params.nCD4_C.Value/params.nCD4_div.Value,'InitialAmountUnits','cell');
    set(nCD4_C,'Notes',['Number of naive ' species_name ' cells in the central compartment']);
nCD4_P  = addspecies(model.Compartment(2),'nCD4',params.nCD4_P.Value/params.nCD4_div.Value,'InitialAmountUnits','cell');
    set(nCD4_P,'Notes',['Number of naive ' species_name ' cells in the peripheral compartment']);
nCD4_LN = addspecies(model.Compartment(4),'nCD4',params.nCD4_LN.Value/params.nCD4_div.Value,'InitialAmountUnits','cell', 'Notes', ['Number of naive ' species_name ' cells in the lymph node']);
% Activated T cells
aTreg = addspecies(model.Compartment(4),'aTreg',0,'InitialAmountUnits','cell', 'Notes', ['Number of activated ' species_name ' cells in the lymph node']);
% Mature T cells
Treg_C = addspecies(model.Compartment(1),'Treg',0,'InitialAmountUnits','cell');
Treg_P = addspecies(model.Compartment(2),'Treg',0,'InitialAmountUnits','cell');
Treg_T = addspecies(model.Compartment(3),'Treg',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the tumor compartment']);
Treg_LN = addspecies(model.Compartment(4),'Treg',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the lymph node compartment']);

% Add Hill Functions for APC/mAPC
H_APC = 'H_APC_Treg';
% Add Treg Variable
addrule(model,'Tregs_ = V_T.Treg','repeatedAssignment');

% Add Parameters (final names — no rename pattern)
div_Treg = addparameter(model,'div_Treg',params.nCD4_div.Value,'ValueUnits',params.nCD4_div.Units, 'Notes', 'T Cell Diversity ');
div_Treg.UserData.Source = params.nCD4_div.Notes;
    div_Treg.UserData.derivedFrom = params.nCD4_div.derivedFrom;
n_CD4_clones = addparameter(model,'n_CD4_clones',params.n_clones_slf.Value,'ValueUnits',params.n_clones_slf.Units, 'Notes', 'Number of self-antigen-specific T cell clones ');
n_CD4_clones.UserData.Source = params.n_clones_slf.Notes;
    n_CD4_clones.UserData.derivedFrom = params.n_clones_slf.derivedFrom;
p = addparameter(model,'q_nCD4_LN_in',params.q_nCD4_LN_in.Value,'ValueUnits',params.q_nCD4_LN_in.Units, 'Notes', 'Rate of naive T cell transport into the LN ');
p.UserData.Source = params.q_nCD4_LN_in.Notes;
    p.UserData.derivedFrom = params.q_nCD4_LN_in.derivedFrom;
p = addparameter(model,'q_Treg_LN_out',params.q_CD4_LN_out.Value,'ValueUnits',params.q_CD4_LN_out.Units, 'Notes', 'Rate of activated T cell transport out of the LN ');
p.UserData.Source = params.q_CD4_LN_out.Notes;
    p.UserData.derivedFrom = params.q_CD4_LN_out.derivedFrom;
p = addparameter(model,'q_nCD4_LN_out',params.q_nCD4_LN_out.Value,'ValueUnits',params.q_nCD4_LN_out.Units, 'Notes', 'Rate of naive T cell transport out of the LN ');
p.UserData.Source = params.q_nCD4_LN_out.Notes;
    p.UserData.derivedFrom = params.q_nCD4_LN_out.derivedFrom;
p = addparameter(model,'k_Treg_act',params.k_nCD4_act.Value,'ValueUnits',params.k_nCD4_act.Units, 'Notes', 'Treg activation rate');
p.UserData.Source = params.k_nCD4_act.Notes;
    p.UserData.derivedFrom = params.k_nCD4_act.derivedFrom;
p = addparameter(model,'k_Treg_pro',params.k_Treg_pro.Value,'ValueUnits',params.k_Treg_pro.Units, 'Notes', 'Treg proliferation rate');
p.UserData.Source = params.k_Treg_pro.Notes;
    p.UserData.derivedFrom = params.k_Treg_pro.derivedFrom;
p = addparameter(model,'k_Treg_death',params.k_Treg_death.Value,'ValueUnits',params.k_Treg_death.Units, 'Notes', 'Treg death rate');
p.UserData.Source = params.k_Treg_death.Notes;
    p.UserData.derivedFrom = params.k_Treg_death.derivedFrom;
p = addparameter(model,'k_Treg_pro_tumor',params.k_Treg_pro_tumor.Value,...
    'ValueUnits',params.k_Treg_pro_tumor.Units,...
    'Notes', 'Tumor-local Treg proliferation rate (Ki67+ 30-60% in PDAC TME)');
p.UserData.Source = params.k_Treg_pro_tumor.Notes;
    p.UserData.derivedFrom = params.k_Treg_pro_tumor.derivedFrom;
p = addparameter(model,'rho_Treg_max',params.rho_Treg_max.Value,...
    'ValueUnits',params.rho_Treg_max.Units,...
    'Notes', 'Max Treg density in tumor (carrying capacity for local proliferation)');
p.UserData.Source = params.rho_Treg_max.Notes;
    p.UserData.derivedFrom = params.rho_Treg_max.derivedFrom;

% apCAF→Treg-cap pathway retired 2026-05-01: counterfactual SBI (apCAF rate
% pinned at ~0) showed the data prefers the apCAF-driven additional Treg
% carrying capacity off — D²_post/D²_prior improved 0.91 → 0.85, treg_density
% reachability rose, cd4_helper dropped out of LIKELY_MISSPECIFIED. The
% direct Th→Treg conversion via k_apCAF_Treg (in fibroblast_module_enhanced)
% remains and provides the small biologically-supported apCAF→Treg coupling.
% CD8_50_Tcap (formerly registered here for the Th inflammation Hill) was
% RETIRED 2026-06-22 with that Hill — see Th_module route-2 fix.
p = addparameter(model,'q_Treg_P_in',params.q_CD4_P_in.Value,'ValueUnits',params.q_CD4_P_in.Units, 'Notes', 'rate of Treg transport into the peripheral compartment ');
p.UserData.Source = params.q_CD4_P_in.Notes;
    p.UserData.derivedFrom = params.q_CD4_P_in.derivedFrom;
p = addparameter(model,'q_Treg_P_out',params.q_CD4_P_out.Value,'ValueUnits',params.q_CD4_P_out.Units, 'Notes', 'rate of Treg transport out of the peripheral compartment ');
p.UserData.Source = params.q_CD4_P_out.Notes;
    p.UserData.derivedFrom = params.q_CD4_P_out.derivedFrom;
p = addparameter(model,'q_Treg_T_in',params.q_CD4_T_in.Value,'ValueUnits',params.q_CD4_T_in.Units, 'Notes', 'rate of Treg transport into the tumor compartment ');
p.UserData.Source = params.q_CD4_T_in.Notes;
    p.UserData.derivedFrom = params.q_CD4_T_in.derivedFrom;
p = addparameter(model,'q_nCD4_P_in',params.q_nCD4_P_in.Value,'ValueUnits',params.q_nCD4_P_in.Units, 'Notes', 'rate of naive Treg transport into the peripheral compartment ');
p.UserData.Source = params.q_nCD4_P_in.Notes;
    p.UserData.derivedFrom = params.q_nCD4_P_in.derivedFrom;
p = addparameter(model,'q_nCD4_P_out',params.q_nCD4_P_out.Value,'ValueUnits',params.q_nCD4_P_out.Units, 'Notes', 'rate of naive Treg transport out of the peripheral compartment');
p.UserData.Source = params.q_nCD4_P_out.Notes;
    p.UserData.derivedFrom = params.q_nCD4_P_out.derivedFrom;
p = addparameter(model,'Q_nCD4_thym',params.Q_nCD4_thym.Value,'ValueUnits',params.Q_nCD4_thym.Units, 'Notes', 'Thymic output of naive Treg cells');
p.UserData.Source = params.Q_nCD4_thym.Notes;
    p.UserData.derivedFrom = params.Q_nCD4_thym.derivedFrom;
p = addparameter(model,'k_nCD4_pro',params.k_nCD4_pro.Value,'ValueUnits',params.k_nCD4_pro.Units, 'Notes', 'rate of naive Treg proliferation ');
p.UserData.Source = params.k_nCD4_pro.Notes;
    p.UserData.derivedFrom = params.k_nCD4_pro.derivedFrom;
K_nTreg_pro = addparameter(model,'K_nTreg_pro',params.K_nT_pro.Value,'ValueUnits',params.K_nT_pro.Units, 'Notes', 'half-maximal peripheral proliferation of naive Treg');
K_nTreg_pro.UserData.Source = params.K_nT_pro.Notes;
    K_nTreg_pro.UserData.derivedFrom = params.K_nT_pro.derivedFrom;
p = addparameter(model,'k_nTreg_death',params.k_nT_death.Value,'ValueUnits',params.k_nT_death.Units, 'Notes', 'rate of naive Treg death ');
p.UserData.Source = params.k_nT_death.Notes;
    p.UserData.derivedFrom = params.k_nT_death.derivedFrom;

p = addparameter(model,'f_nTreg',params.f_nTreg.Value,'ValueUnits',params.f_nTreg.Units, 'Notes', 'Fraction of naturally-occurring Tregs');
p.UserData.Source = params.f_nTreg.Notes;
    p.UserData.derivedFrom = params.f_nTreg.derivedFrom;

k_Treg_CD8_exh = addparameter(model,'k_Treg_CD8_exh',params.k_Treg_CD8_exh.Value,'ValueUnits',params.k_Treg_CD8_exh.Units, 'Notes', params.k_Treg_CD8_exh.Notes);
k_Treg_CD8_exh.UserData.Source = params.k_Treg_CD8_exh.Notes;
    k_Treg_CD8_exh.UserData.derivedFrom = params.k_Treg_CD8_exh.derivedFrom;

% Antigen Default Hill Function
p = addparameter(model,['H_' antigen],1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', ['Hill function of tumor antigen' antigen]);

% Add Reactions
% Thymic output of naive T cell
reaction = addreaction(model,'null -> V_C.nCD4');
    set(reaction,'ReactionRate','Q_nCD4_thym/div_Treg');
    set(reaction,'Notes','Thymic output of naive T cell to blood');
% Naive T cell proliferation in the peripheral compartment and the LN compartment
reaction = addreaction(model,'null -> V_P.nCD4');
    set(reaction,'ReactionRate','k_nCD4_pro/div_Treg*V_P.nCD4/(K_nTreg_pro/div_Treg+V_P.nCD4)');
    set(reaction,'Notes','Naive T cell proliferation in the peripheral compartment');
reaction = addreaction(model,'null -> V_LN.nCD4');
    set(reaction,'ReactionRate','k_nCD4_pro/div_Treg*V_LN.nCD4/(K_nTreg_pro/div_Treg+V_LN.nCD4)');
    set(reaction,'Notes','Naive T cell proliferation in the TDLN compartment');
% Naive T cell death
reaction = addreaction(model,'V_P.nCD4 -> null');
    set(reaction,'ReactionRate','k_nTreg_death*V_P.nCD4');
    set(reaction,'Notes','Naive T cell death in the peripheral compartment');
reaction = addreaction(model,'V_C.nCD4 -> null');
    set(reaction,'ReactionRate','k_nTreg_death*V_C.nCD4');
    set(reaction,'Notes','Naive T cell death in the central compartment');
reaction = addreaction(model,'V_LN.nCD4 -> null');
    set(reaction,'ReactionRate','k_nTreg_death*V_LN.nCD4');
    set(reaction,'Notes','Naive T cell death in the TDLN compartment');
% Naive T cell transport into and out of the peripheral compartment
reaction = addreaction(model,'V_C.nCD4 -> V_P.nCD4');
    set(reaction,'ReactionRate','q_nCD4_P_in*V_C.nCD4');
    set(reaction,'Notes','Naive T cell entry into the peripheral compartment');
reaction = addreaction(model,'V_P.nCD4 -> V_C.nCD4');
    set(reaction,'ReactionRate','q_nCD4_P_out*V_P.nCD4');
    set(reaction,'Notes','Naive T cell exit from the peripheral compartment');
% Naive T cell transport into and out of the lymph node
reaction = addreaction(model,'V_C.nCD4 -> V_LN.nCD4');
    set(reaction,'ReactionRate','q_nCD4_LN_in*V_C.nCD4');
    set(reaction,'Notes','Naive T cell entry into the lymph node');
reaction = addreaction(model,'V_LN.nCD4 -> V_C.nCD4');
    set(reaction,'ReactionRate','q_nCD4_LN_out*V_LN.nCD4');
    set(reaction,'Notes','Naive T cell exit from the lymph node');

% Naive T cell activation (antigen-dependent for induced Tregs)
reaction = addreaction(model,'V_LN.nCD4 -> null');
    set(reaction,'ReactionRate',['(1-f_nTreg)*k_Treg_act*' H_APC '*H_' antigen '*V_LN.nCD4']);
    set(reaction,'Notes','Naive T cell activation (antigen-dependent)');
reaction = addreaction(model,'null -> V_LN.aTreg');
    set(reaction,'ReactionRate',['(1-f_nTreg)*k_Treg_act*' H_APC '*H_' antigen '*V_LN.nCD4*n_CD4_clones']);
    set(reaction,'Notes','Naive T cell activation (antigen-dependent)');
% Constitutive activation for naturally occurring Tregs
reaction = addreaction(model,'V_LN.nCD4 -> null');
    set(reaction,'ReactionRate',['f_nTreg*k_Treg_act*' H_APC '*V_LN.nCD4']);
    set(reaction,'Notes','Constitutive Treg activation (antigen-independent)');
reaction = addreaction(model,'null -> V_LN.aTreg');
    set(reaction,'ReactionRate',['f_nTreg*k_Treg_act*' H_APC '*V_LN.nCD4*n_CD4_clones']);
    set(reaction,'Notes','Constitutive Treg activation (antigen-independent)');
% Activated T cell proliferation (homeostatic, not clonal expansion)
reaction = addreaction(model,'V_LN.aTreg -> null');
    set(reaction,'ReactionRate','k_Treg_pro*V_LN.aTreg');
    set(reaction,'Notes',['a' species_name ' cell proliferation']);
reaction = addreaction(model,'null -> V_LN.Treg');
    set(reaction,'ReactionRate','k_Treg_pro*V_LN.aTreg');
    set(reaction,'Notes',['a' species_name ' cell proliferation']);

% T cell Death
reaction = addreaction(model,'V_C.Treg -> null');
    set(reaction,'ReactionRate','k_Treg_death*V_C.Treg');
    set(reaction,'Notes','T cell death in the central compartment');
reaction = addreaction(model,'V_P.Treg -> null');
    set(reaction,'ReactionRate','k_Treg_death*V_P.Treg');
    set(reaction,'Notes','T cell death in the peripheral compartment');
reaction = addreaction(model,'V_LN.Treg -> null');
    set(reaction,'ReactionRate','k_Treg_death*V_LN.Treg');
    set(reaction,'Notes','T cell death in the lymph node compartment');
% Tumor-local homeostatic Treg death. RESTORED 2026-07-13 (see below); it had been
% removed 2026-06-17 ("Proposal 1"), which structurally guaranteed the sign inversion
% documented in notes/model/tcell_carrying_capacity_inversion.md.
%
% WHY IT HAD TO COME BACK. With no tumoral death, the only loss balancing the (strictly
% positive) Treg influx -- trafficking q_Treg_T_in, Th->Treg conversion, apCAF-driven
% conversion -- is the logistic term itself. So the steady state REQUIRES
%   I + k_Treg_pro_tumor*Treg*(1 - Treg/cap) = 0   with I > 0
% which forces the logistic factor NEGATIVE, i.e. Treg > cap. ALWAYS, for EVERY value of
% rho_Treg_max. The pool could not sit below its own carrying capacity, so the renewal
% reaction ran permanently as a quadratic SINK whose strength scales with
% k_Treg_pro_tumor. Consequences, all confirmed by qsp_sim sweeps:
%   - 4x k_Treg_pro_tumor  -> 0.804x tumoral Treg   (MORE proliferation, FEWER Tregs)
%   - low-dose cyclophosphamide, whose whole purpose here is Treg depletion and which acts
%     by damping this very reaction (gvax_module appends *(1 - Emax_Cy_Treg*...)), came out
%     +23% Treg at Emax=0.9 -- damping a sink ADDS cells. The drug ran backwards.
%   - influx sensitivity was square-rooted (dln Treg/dln influx = 0.27), so the observed
%     nivo Treg response (2.64x) would have needed a 14.4x influx change.
%
% The 2026-06-17 rationale was that Treg* = cap*(1 - k_Treg_death/k_Treg_pro_tumor) is a
% near-cancellation of two comparable anchored rates (Ki67 k_Treg_pro_tumor=0.131+/-0.073;
% deuterium k_Treg_death=0.074+/-0.024) and was therefore scale-degenerate. That was a real
% problem -- but it is a property of the LOGISTIC form, not of the death term. With the
% saturating renewal below, there is no such knife-edge: the steady state stays finite,
% positive and monotone straight through k_Treg_pro_tumor == k_Treg_death (verified by
% sweep), because the influx regularizes it. So we get identifiability AND the right sign.
reaction = addreaction(model,'V_T.Treg -> null');
    set(reaction,'ReactionRate','k_Treg_death*V_T.Treg');
    set(reaction,'Notes','Tumor-local homeostatic Treg death (restored 2026-07-13). Bounds the pool so it can sit BELOW its half-saturation density; without it the renewal reaction is forced permanently negative and inverts. Shares the k_Treg_death deuterium anchor with the circulating compartments.');

% T cell clearance upon Ag clearance (only induced Tregs, not nTregs)
reaction = addreaction(model,'V_T.Treg -> null');
    set(reaction,'ReactionRate','(1-f_nTreg)*k_cell_clear*V_T.Treg*(K_C2_recruit/(C_total^2 + K_C2_recruit))');
    set(reaction,'Notes','Induced Treg clearance upon antigen clearance (nTregs persist)');

% Tumor-local Treg proliferation (PDAC TME-driven)
% Carrying capacity scales with apCAF density (Fix 2): apCAFs are the
% dedicated Treg-inducing CAF subtype (Elyada 2019, Huang 2022). This
% decouples Treg cap from the effector CD8 pool so that TGFb blockade
% → fewer iCAF->apCAF conversions → apCAF ↓ → Treg cap ↓ (correct
% direction), instead of TGFb blockade → more CD8 → higher Treg cap.
% V_T.apCAF is a forward reference to fibroblast_module_enhanced;
% SimBiology resolves it at simulation time.
reaction = addreaction(model,'null -> V_T.Treg');
    set(reaction,'ReactionRate',...
        'k_Treg_pro_tumor*V_T.Treg/(1 + V_T.Treg/(rho_Treg_max*V_T + cell))');
    set(reaction,'Notes','Tumor-local Treg renewal, SATURATING in density (rho_Treg_max*V_T is the half-saturation density, NOT a hard ceiling). Reformulated 2026-07-13 from the unclamped logistic, which -- with the tumoral death removed on 2026-06-17 -- was forced permanently negative and ran as a quadratic sink (see the death reaction above and notes/model/tcell_carrying_capacity_inversion.md). This form is monotone in k_Treg_pro_tumor and in influx at every density, so the Cy throttle that gvax_module appends here (*(1 - Emax_Cy_Treg*...)) now correctly REMOVES Tregs instead of adding them. The pool is bounded by k_Treg_death (restored above), not by the cap. k_Treg_pro_tumor keeps its Ki67 submodel anchor. Mechanism-specific losses remain explicit: Cy depletion (gvax_module) and post-eradication clearance (below). The apCAF-driven additive cap (rho_Treg_apCAF_extra*H_apCAF) was retired 2026-05-01; direct Th→Treg conversion via apCAF (k_apCAF_Treg, fibroblast_module_enhanced) remains the residual apCAF→Treg coupling.');

% T cell transport
% Central & Peripheral
reaction = addreaction(model,'V_C.Treg -> V_P.Treg');
    set(reaction,'ReactionRate','q_Treg_P_in*V_C.Treg');
    set(reaction,'Notes','T cell transport into the peripheral compartment');
reaction = addreaction(model,'V_P.Treg -> V_C.Treg');
    set(reaction,'ReactionRate','q_Treg_P_out*V_P.Treg');
    set(reaction,'Notes','T cell transport out of the peripheral compartment');
% Central & tumor
reaction = addreaction(model,'V_C.Treg -> V_T.Treg');
    set(reaction,'ReactionRate','q_Treg_T_in*V_T*V_C.Treg*(C_total^2/(C_total^2 + K_C2_recruit))*H_vasc');
    set(reaction,'Notes','T cell transport into the tumor compartment');
% Central & LN
reaction = addreaction(model,'V_LN.Treg -> V_C.Treg');
    set(reaction,'ReactionRate','q_Treg_LN_out*V_LN.Treg');
    set(reaction,'Notes','T cell transport out of the lymph node compartment');

% Get Model Rules for Updating
model_rules = get(model,'Rules');

% Update Total T Cells in tumor (Rule 3)
Tcell_rule = model_rules(3);
rule = get(Tcell_rule,'Rule');
set(Tcell_rule,'Rule',[rule '+V_T.' species_name]);

% Update Total T Cells in LN (Rule 4)
Tcell_rule = model_rules(4);
rule = get(Tcell_rule,'Rule');
set(Tcell_rule,'Rule',[rule '+V_LN.' species_name]);

warning('off','SimBiology:DimAnalysisNotDone_MatlabFcn_Dimensionless');


----- FILE: core/modules/Th_module.m (285 lines) -----
% Helper T Cell Module
%
% Models Th activation and transport
%
% Inputs: model        -- SimBiology model object with four compartments
%         params       -- object containing the default parameters
%
% Outputs: model -- SimBiology model object with new Th module


function model = Th_module(model,params)

% nCD4 is the shared naive CD4+ pool (consumed by both Th and Treg activation)
species_name = 'Th';

% Add Species (final names — no rename pattern)
% Activated T cells
aTh = addspecies(model.Compartment(4),'aTh',0,'InitialAmountUnits','cell', 'Notes', ['Number of activated ' species_name ' cells in the lymph node']);
% Mature T cells
Th_C = addspecies(model.Compartment(1),'Th',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the central compartment']);
Th_P = addspecies(model.Compartment(2),'Th',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the peripheral compartment']);
Th_T = addspecies(model.Compartment(3),'Th',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the tumor compartment']);
Th_LN = addspecies(model.Compartment(4),'Th',0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the lymph node compartment']);

% Th priming uses the mechanistic mass-action formulation (parallel to CD8
% priming in Teff_module.m, refactored in commit 72d2cfd Nov 2025 from the
% old H_APC_Th saturating Hill). Naive CD4 activation rate is proportional
% to mature cDC2 abundance — no longer Hill-saturated. Anchored on Miller
% 2004 (T cell scanning rate in LN, PMID 15240696). Reuses k_T_activation_per_APC
% from CD8 priming since LN T-cell scanning kinetics are comparable for CD4 vs
% CD8 (within a 2-3× factor SBI can resolve). Clonal expansion is carried by the
% 2^N_aTh proliferation cascade (Marchingo 2014); the former n_T_expansion_burst
% fold-factor on the activation step double-counted it (audit V12) and was
% removed. Old k_Th_act and H_APC_Th retired from Th priming
% (Treg priming still uses k_Treg_act + H_APC_Treg by design — natural
% Treg generation is APC-saturated, not antigen-amplified).
% Audit m1-A20 (adjudicated 2026-06-05, ACCEPTED as-is): this mass-action effector
% form is unbounded in mcDC2 (a GVAX trace confirmed V_LN.nCD4 does NOT self-limit),
% and at the rare-precursor / DC-flush tumor LN the saturating Hill is the more
% faithful form (Henrickson 2008 PMID 18223650; Moon/Jenkins 2007 PMID 17707129).
% Kept mass-action because it is immaterial in current scenarios — the GVAX helper
% burst is antigen-driven (H_P1_II), not cDC2-count-driven. If harmonized, harmonize
% toward saturation. See notes/model/mechanism_audit_remaining_checklist.md (m1-A20).
%
% MHC-II antigen gate (mid-tier mechanism #3, cA-H4): the antigen-presentation
% Hill on Th priming is H_P1_II (MHC-II), NOT H_P1. H_P1 is the MHC-I
% cross-presentation pMHC pool (cDC1, surface complex + KPR) that licenses CD8;
% conventional Th recognize the tumor antigen on MHC-II via cDC2, a separate
% processing pathway. Th priming used to borrow H_P1, slaving CD4 help to
% cross-presentation efficiency. H_P1_II = V_e.P1/(V_e.P1 + p1_II_50) saturates on
% the same internalized endosomal tumor antigen (cDC2 endocytoses the same
% dying-tumor antigen) but is decoupled from the MHC-I surface-complex/KPR chain;
% the MHC-II loading/display chain is collapsed to QSS (no new species). See
% p1_II_50 in parameters_PDAC.m for provenance (algebraic-derived; scale not yet
% trace-centered, submodel target queued).

% Add Parameters
p = addparameter(model,'k_Th_to_Treg',params.k_Th_to_Treg.Value,'ValueUnits',params.k_Th_to_Treg.Units, 'Notes', [species_name ' differentiation rate to Treg']);
p.UserData.Source = params.k_Th_to_Treg.Notes;
    p.UserData.derivedFrom = params.k_Th_to_Treg.derivedFrom;
p = addparameter(model,'k_CD4_pro',params.k_CD4_pro.Value,'ValueUnits',params.k_CD4_pro.Units, 'Notes', 'CD4 proliferation rate');
p.UserData.Source = params.k_CD4_pro.Notes;
    p.UserData.derivedFrom = params.k_CD4_pro.derivedFrom;
p = addparameter(model,'k_CD4_death',params.k_CD4_death.Value,'ValueUnits',params.k_CD4_death.Units, 'Notes', 'CD4 death rate');
p.UserData.Source = params.k_CD4_death.Notes;
    p.UserData.derivedFrom = params.k_CD4_death.derivedFrom;
K_C2_recruit = addparameter(model,'K_C2_recruit',params.K_C2_recruit.Value,'ValueUnits',params.K_C2_recruit.Units, 'Notes', 'Half-Maximal cancer cell number for T cell recruitment ');
K_C2_recruit.UserData.Source = params.K_C2_recruit.Notes;
    K_C2_recruit.UserData.derivedFrom = params.K_C2_recruit.derivedFrom;

% CD4-help / CD40L licensing of cDC1->CD8 priming (mechanism #7). The H_CD4_help
% multiplier is declared in Teff_module.m (default 1); its governing rule lives
% here because this module owns the V_LN.Th helper pool. Form is an additive
% amplifier with a help-INDEPENDENT floor (mirrors the ArgI #4 fix):
%   H_CD4_help = f_help_indep + (1-f_help_indep)*V_LN.Th/(V_LN.Th+Th_50_help)
% f_help_indep = residual cross-priming licensed by innate DAMP/IL-12 cDC1
% maturation with zero CD4 help (small in PDAC, an innate-poor tumor); the
% Th-driven Hill amplifies above it toward full priming. Th_50_help = half-max
% LN conventional-helper density for licensing (centered on the model's V_LN.Th
% operating range so the Hill is live; submodel anchor queued in
% notes/reconciliation_targets.csv). Uses V_LN.Th (conventional helpers), NOT
% Treg, and not total CD4 -- Treg de-licensing is the separate #8 mechanism.
p = addparameter(model,'f_help_indep',params.f_help_indep.Value,'ValueUnits',params.f_help_indep.Units, 'Notes', 'Help-independent floor fraction of cDC1->CD8 cross-priming (innate DAMP/IL-12 licensing)');
p.UserData.Source = params.f_help_indep.Notes;
    p.UserData.derivedFrom = params.f_help_indep.derivedFrom;
p = addparameter(model,'Th_50_help',params.Th_50_help.Value,'ValueUnits',params.Th_50_help.Units, 'Notes', 'Half-maximal LN conventional-helper (V_LN.Th) density for CD40L licensing of cDC1');
p.UserData.Source = params.Th_50_help.Notes;
    p.UserData.derivedFrom = params.Th_50_help.derivedFrom;
addrule(model,'H_CD4_help = f_help_indep + (1-f_help_indep)*V_LN.Th/(V_LN.Th+Th_50_help)','repeatedAssignment');

% Dedicated division-destiny help-licensing gate, DECOUPLED from the priming-throughput
% H_CD4_help above. Used ONLY in the N_aT costim term (cytokine_tcell_module). Th_50_div
% sits in the realized V_LN.Th band (~1e6) so H_div_help is cold at diagnosis (~0.2) and
% swings under GVAX (~0.75), restoring Path B's costim differential WITHOUT throttling the
% activation reaction's throughput (which keeps the saturated H_CD4_help). No f_help_indep
% floor -- the help-independent baseline divisions live in N_div_base. See cd8_fc doc / the
% double-duty guardrail trace that motivated splitting these two licensing roles.
p = addparameter(model,'Th_50_div',params.Th_50_div.Value,'ValueUnits',params.Th_50_div.Units, 'Notes', 'Half-max V_LN.Th for the division-destiny help-licensing Hill H_div_help (N_aT costim only)');
p.UserData.Source = params.Th_50_div.Notes;
    p.UserData.derivedFrom = params.Th_50_div.derivedFrom;
p = addparameter(model,'H_div_help',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Division-destiny help-licensing multiplier (N_aT costim only; decoupled from priming-throughput H_CD4_help)');
addrule(model,'H_div_help = V_LN.Th/(V_LN.Th+Th_50_div)','repeatedAssignment');

% MHC-II antigen-presentation gate for conventional Th priming (mechanism #3).
% H_P1_II saturates on the internalized endosomal tumor antigen (V_e.P1, added by
% antigen_module('1') which runs before this module), decoupled from the MHC-I
% surface-complex/KPR Hill H_P1 that licenses CD8. p1_II_50 is the half-max
% (see header comment + parameters_PDAC.m for provenance).
p = addparameter(model,'p1_II_50',params.p1_II_50.Value,'ValueUnits',params.p1_II_50.Units, 'Notes', 'Half-maximal internalized endosomal tumor-antigen (V_e.P1) concentration for MHC-II presentation gating Th priming');
p.UserData.Source = params.p1_II_50.Notes;
    p.UserData.derivedFrom = params.p1_II_50.derivedFrom;
addparameter(model,'H_P1_II',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'MHC-II antigen-presentation Hill gating conventional Th priming (rule below)');
addrule(model,'H_P1_II = V_e.P1/(V_e.P1 + p1_II_50)','repeatedAssignment');

% Add Reactions
% Naive CD4 activation by mature cDC2 (mass-action APC kinetics, Miller 2004 / Marzo 2005).
% Antigen gated by H_P1_II (MHC-II), not H_P1 (MHC-I cross-presentation) — see header comment.
reaction = addreaction(model,'V_LN.nCD4 -> null');
    set(reaction,'ReactionRate','k_T_activation_per_APC*V_LN.mcDC2*H_P1_II*V_LN.nCD4');
    set(reaction,'Notes','Naive CD4 activation by mature cDC2 (MHC-II presentation gate H_P1_II, mechanistic APC kinetics)');
reaction = addreaction(model,'null -> V_LN.aTh');
    set(reaction,'ReactionRate','k_T_activation_per_APC*V_LN.mcDC2*H_P1_II*V_LN.nCD4*n_CD4_clones');
    set(reaction,'Notes','Naive CD4 -> activated Th commitment (x clone diversity). Expansion carried solely by the 2^N_aTh cascade below; the former *n_T_expansion_burst double-counted it (audit V12) and was removed, mirroring CD8.');
% Activated T cell proliferation
reaction = addreaction(model,'V_LN.aTh -> null');
    set(reaction,'ReactionRate','(k_CD4_pro/N_aTh)*V_LN.aTh');
    set(reaction,'Notes',['a' species_name ' cell proliferation']);
reaction = addreaction(model,'null -> V_LN.Th');
    set(reaction,'ReactionRate','(k_CD4_pro/N_aTh)*2^N_aTh*V_LN.aTh');
    set(reaction,'Notes',['a' species_name ' cell proliferation']);
% Differentiation between Treg and Th Cells
reaction = addreaction(model,'V_T.Th -> V_T.Treg');
    set(reaction,'ReactionRate','k_Th_to_Treg*V_T.Th*H_TGFb_Th2Treg');
    set(reaction,'Notes','Differentiation between Treg and Th Cells');

% T cell Death
reaction = addreaction(model,'V_C.Th -> null');
    set(reaction,'ReactionRate','k_CD4_death*V_C.Th');
    set(reaction,'Notes','T cell death in the central compartment');
reaction = addreaction(model,'V_P.Th -> null');
    set(reaction,'ReactionRate','k_CD4_death*V_P.Th');
    set(reaction,'Notes','T cell death in the peripheral compartment');
reaction = addreaction(model,'V_LN.Th -> null');
    set(reaction,'ReactionRate','k_CD4_death*V_LN.Th');
    set(reaction,'Notes','T cell death in the lymph node compartment');
% NOTE (2026-06-22, in-tumor restructure): tumoral Th death is RESTORED, mirroring
% the CD8 fix. It was removed 2026-06-17 to make the cap bind (the drain stack --
% death + TGFb/basal exhaustion + Th->Treg conversion -- nearly cancelled the
% logistic renewal, net ~+0.004/day, so the cap was inert and Th sat ~950 cells far
% below cap). That removal fixed the MEDIAN level but, like CD8, left the no-death
% logistic with a prolif-vs-drain bifurcation that over-disperses cd4_pct (the
% 2026-06-21 bistability diagnosis). Restoring death + relying on the influx floor
% (k_Th_seed*V_T ~1.7e6/day, added AFTER the 2026-06-17 analysis, plus the q_Treg_T_in
% door) puts the level on the same INFLUX/TURNOVER balance as CD8 instead of the
% near-cancellation knife-edge: Th* = influx/(k_CD4_death + Th-drains - k_Th_pro_tumor).
% VERIFIED BY TRACE (not the stale 2026-06-17 collapse arithmetic, which predates the
% seed floor). The data-anchored cap rho_Th_max*V_T is kept as a far safety ceiling.
% Circulating-compartment Th death (V_C/V_P/V_LN above) is unchanged.

% Th exhaustion mechanisms (mirrors CD8 exhaustion routes; previously Th_exh
% was a relabeled death pool, which made Th_exh fraction structurally tied to
% k_CD4_death and crashed CD4 density when forced to match Shibuya 2014).
% Baseline exhaustion from chronic antigen exposure
p = addparameter(model,'k_Th_basal_exh',params.k_Th_basal_exh.Value,'ValueUnits',params.k_Th_basal_exh.Units, 'Notes','Baseline Th exhaustion rate from chronic TCR stimulation (mirrors k_CD8_basal_exh)');
p.UserData.Source = params.k_Th_basal_exh.Notes;
    p.UserData.derivedFrom = params.k_Th_basal_exh.derivedFrom;

% Exhausted-Th (Th_exh) reservoir gateway params (CD4 analog of the CD8 Tpex
% gateway in Teff_module). rho_Thexh_max niche-caps the three Th->Th_exh inflows
% below; k_Th_reflux returns Th_exh -> Th. Cap+reflux together make the Th pool
% mono-stable (rides its rho_Th_max cap) instead of bistable-collapsing. The
% niche-cap ALONE fails (toy ODE: reservoir cannot fill from a collapsed Th).
p = addparameter(model,'rho_Thexh_max',params.rho_Thexh_max.Value,'ValueUnits',params.rho_Thexh_max.Units, 'Notes','Niche carrying-capacity density for the exhausted-Th reservoir (caps Th->Th_exh inflow; mirrors CD8 rho_pex_max)');
p.UserData.Source = params.rho_Thexh_max.Notes;
    p.UserData.derivedFrom = params.rho_Thexh_max.derivedFrom;
p = addparameter(model,'k_Th_reflux',params.k_Th_reflux.Value,'ValueUnits',params.k_Th_reflux.Units, 'Notes','Constitutive exhausted-Th -> functional-Th reflux rate (CD4 analog of k_pex_reflux)');
p.UserData.Source = params.k_Th_reflux.Notes;
    p.UserData.derivedFrom = params.k_Th_reflux.derivedFrom;

reaction = addreaction(model,'V_T.Th -> V_T.Th_exh');
    set(reaction,'ReactionRate','k_Th_basal_exh*V_T.Th*C_total/(C_total+K_C_exh+cell)*(1 - V_T.Th_exh/(rho_Thexh_max*V_T + cell))');
    set(reaction,'Notes','Baseline Th exhaustion from chronic antigen exposure (niche-capped inflow: shuts off as Th_exh reservoir fills, mirrors CD8 gateway)');

% TGFβ-driven Th exhaustion (chronic immunosuppression)
p = addparameter(model,'k_TGFb_Th_exh',params.k_TGFb_Th_exh.Value,'ValueUnits',params.k_TGFb_Th_exh.Units, 'Notes','Maximal Th exhaustion rate driven by TGFβ (chronic immunosuppression)');
p.UserData.Source = params.k_TGFb_Th_exh.Notes;
    p.UserData.derivedFrom = params.k_TGFb_Th_exh.derivedFrom;
reaction = addreaction(model,'V_T.Th -> V_T.Th_exh');
    set(reaction,'ReactionRate','k_TGFb_Th_exh*V_T.Th*H_TGFb_Th_exh*(1 - V_T.Th_exh/(rho_Thexh_max*V_T + cell))');
    set(reaction,'Notes','Th exhaustion driven by TGFβ (cell-specific EC50 via H_TGFb_Th_exh; niche-capped inflow, mirrors CD8 gateway)');

% Th clearance upon antigen clearance (post-tumor-eradication funneling)
reaction = addreaction(model,'V_T.Th -> V_T.Th_exh');
    set(reaction,'ReactionRate','k_cell_clear*V_T.Th*(K_C2_recruit/(C_total^2 + K_C2_recruit))*(1 - V_T.Th_exh/(rho_Thexh_max*V_T + cell))');
    set(reaction,'Notes','Th clearance upon antigen clearance (niche-capped inflow)');

% Constitutive Th_exh -> Th reflux (CD4 analog of CD8 k_pex_reflux). Partial
% reversibility of CD4 exhaustion homeostatically replenishes the functional Th
% pool. With the niche-capped inflows above, this makes Th mono-stable (rides its
% rho_Th_max cap) rather than bistable-collapsing to ~0 (toy ODE 2026-06-18).
% Bounded by the Th renewal cap (rho_Th_max), so it cannot run away.
reaction = addreaction(model,'V_T.Th_exh -> V_T.Th');
    set(reaction,'ReactionRate','k_Th_reflux*V_T.Th_exh');
    set(reaction,'Notes','Constitutive exhausted-Th -> functional-Th reflux (homeostatic replenishment; breaks the Th collapse so rho_Th_max binds)');

% T cell transport
% Central & Peripheral
reaction = addreaction(model,'V_C.Th -> V_P.Th');
    set(reaction,'ReactionRate','q_Treg_P_in*V_C.Th');
    set(reaction,'Notes','T cell transport into the peripheral compartment');
reaction = addreaction(model,'V_P.Th -> V_C.Th');
    set(reaction,'ReactionRate','q_Treg_P_out*V_P.Th');
    set(reaction,'Notes','T cell transport out of the peripheral compartment');

% Central & tumor (with CXCL12-mediated exclusion for PDAC, same as CD8)
reaction = addreaction(model,'V_C.Th -> V_T.Th');
    set(reaction,'ReactionRate','q_Treg_T_in*V_T*V_C.Th*(C_total^2/(C_total^2 + K_C2_recruit))*(1-H_CXCL12_Texcl)*H_vasc');
    set(reaction,'Notes','T cell transport into the tumor compartment (reduced by CXCL12-mediated exclusion; vascular-access gated H_vasc)');
% Central & LN
reaction = addreaction(model,'V_LN.Th -> V_C.Th');
    set(reaction,'ReactionRate','q_Treg_LN_out*V_LN.Th');
    set(reaction,'Notes','T cell transport out of the lymph node compartment');

% Tumor-local Th proliferation (PDAC TME-driven)
k_Th_pro_tumor = addparameter(model,'k_Th_pro_tumor',params.k_Th_pro_tumor.Value,...
    'ValueUnits',params.k_Th_pro_tumor.Units,...
    'Notes', 'Tumor-local Th proliferation rate (Ki67+ 20-30% in PDAC TME)');
k_Th_pro_tumor.UserData.Source = params.k_Th_pro_tumor.Notes;
    k_Th_pro_tumor.UserData.derivedFrom = params.k_Th_pro_tumor.derivedFrom;
rho_Th_max = addparameter(model,'rho_Th_max',params.rho_Th_max.Value,...
    'ValueUnits',params.rho_Th_max.Units,...
    'Notes', 'Max Th density in tumor (carrying capacity for local proliferation)');
rho_Th_max.UserData.Source = params.rho_Th_max.Notes;
    rho_Th_max.UserData.derivedFrom = params.rho_Th_max.derivedFrom;
k_Th_seed = addparameter(model,'k_Th_seed',params.k_Th_seed.Value,...
    'ValueUnits',params.k_Th_seed.Units,...
    'Notes', 'Baseline tumor-immunosurveillance CD4 Th seeding density-rate (cancer-gated floor)');
k_Th_seed.UserData.Source = params.k_Th_seed.Notes;
    k_Th_seed.UserData.derivedFrom = params.k_Th_seed.derivedFrom;

% ROUTE-2 FIX 2026-06-22: the CD8-inflammation cap-scaling (alpha_Th_cap +
% CD8_50_Tcap) was RETIRED. The Hill was dead (H_CD8~1 in 94% of posterior
% draws), so it only inflated the data-anchored rho_Th_max cap and injected
% unidentified variance. The Th cap is now the clean rho_Th_max*V_T.
reaction = addreaction(model,'null -> V_T.Th');
    set(reaction,'ReactionRate',...
        'k_Th_pro_tumor*V_T.Th/(1 + V_T.Th/(rho_Th_max*V_T + cell))');
    set(reaction,'Notes','Tumor-local Th renewal, SATURATING in density (rho_Th_max*V_T is the half-saturation density, NOT a hard ceiling). Reformulated 2026-07-13 from the logistic k_pro*Th*(1 - Th/cap) -- same defect as CD8, see notes/model/tcell_carrying_capacity_inversion.md: unclamped, so above the cap the reaction became a quadratic sink scaling with k_Th_pro_tumor, inverting the response. Th sits at ~1.1x the cap at d21 under GVAX (submodel-anchored theta), i.e. right on the sign flip. The saturating form is monotone in k_pro and influx at every density. Bounded by k_CD4_death (restored 2026-06-22), not by the cap. The CD8-inflammation Hill (alpha_Th_cap, route-2) was retired 2026-06-22. k_Th_pro_tumor keeps its Ki67 anchor. Mechanism-specific losses: Th->Treg conversion, Th->Th_exh exhaustion, Th_exh death via k_cell_clear.');
% Tumor-local Th homeostatic death (RESTORED 2026-06-22 in-tumor restructure;
% mirrors CD8). Ordinary CD4 apoptosis, distinct from exhaustion (Th->Th_exh) and
% Th->Treg conversion. Shares the k_CD4_death De Boer & Perelson 1995 anchor with
% the circulating-compartment Th death. Sets the influx/turnover balance level.
reaction = addreaction(model,'V_T.Th -> null');
    set(reaction,'ReactionRate','k_CD4_death*V_T.Th');
    set(reaction,'Notes','Tumor-local homeostatic Th death (apoptosis; restored 2026-06-22). Distinct from exhaustion/conversion; sets the influx/turnover balance level with the trafficking + seed influx.');
% Baseline tumor-immunosurveillance CD4 Th seeding (cancer-gated effector FLOOR; v25, 2026-06-18).
% Direct analog of the v24 CD8 seed (Teff_module.m): the in-tumor Th renewal above is logistic
% (proportional to V_T.Th), so V_T.Th=0 is a fixed point and live Th still bistable-collapses for
% draws where k_Th_pro_tumor falls below its drain stack -- the v20 Th_exh gateway (niche-cap +
% reflux) stabilized the Th_exh pool but did NOT floor LIVE Th, which still craters at the median
% (cd4_helper_density median 0.1 vs obs 17; q95 1671 -> multimodal). The v24 CD8 seed then ADDED
% CD8 to nucleated_total, diluting the already-low cd4_pct further (gvax 9.4->12.1 sigma). This
% restores the missing baseline CD4 TIL immunosurveillance: a minimum Th homing whenever a tumor is
% present, cancer-gated by C_total^2/(C_total^2+K_C2_recruit) (matches the trafficking / Th_exh
% clearance gate, so it switches OFF once antigen is cleared). Seeds LIVE Th, so the Th->Treg /
% Th->Th_exh cascade and the v20 reflux follow naturally. k_Th_seed is an SBI knob (data sets the
% floor). See Teff_module.m k_CD8_seed (v24) and notes/calibration/d21_composition_tension_diagnosis.md.
reaction = addreaction(model,'null -> V_T.Th');
    set(reaction,'ReactionRate','k_Th_seed*V_T*(C_total^2/(C_total^2 + K_C2_recruit))');
    set(reaction,'Notes','Baseline tumor-immunosurveillance CD4 Th seeding (cancer-gated effector floor; analog of k_CD8_seed; prevents unphysical live-Th zero-collapse so cd4_helper_density / cd4_pct stop cratering)');

% Get Model Rules for Updating
model_rules = get(model,'Rules');

% Update Total T Cells in tumor (Rule 3)
Tcell_rule = model_rules(3);
rule = get(Tcell_rule,'Rule');
set(Tcell_rule,'Rule',[rule '+V_T.' species_name]);

% Update Total T Cells in LN (Rule 4)
Tcell_rule = model_rules(4);
rule = get(Tcell_rule,'Rule');
set(Tcell_rule,'Rule',[rule '+V_LN.' species_name]);

warning('off','SimBiology:DimAnalysisNotDone_MatlabFcn_Dimensionless');


----- FILE: core/modules/APC_module.m (235 lines) -----
% APC Module — cDC1/cDC2 Dendritic Cell Subtype Split
%
% Models two DC subtypes with distinct functional roles:
%   cDC1 (BATF3+): cross-presenting DCs that prime CD8 T cells via MHC-I
%   cDC2 (IRF4+):  MHC-II presenting DCs that prime CD4 Th/Treg cells
%
% Each subtype undergoes recruitment, maturation, migration, and death.
% Maturation is driven by HMGB1 (the representative maturation DAMP; bootstrap)
% and IL-12 (amplification) using OR logic, inhibited by IL-10 (H_IL10_APC) and
% TGFb. H_IL12 and H_IL10_APC are created by macrophage_module; H_HMGB1 and
% H_TGFb_APC are created here.
%
% GVAX-matured APCs route to cDC2 (GM-CSF recruits cDC2/moDCs).
%
% Hill function routing:
%   CD8 priming uses mass-action on V_LN.mcDC1 directly (see Teff_module.m)
%   H_APC_Treg (Treg priming) -> uses V_LN.mcDC2
%   (Th priming uses mass-action on V_LN.mcDC2 directly — see Th_module.m;
%    the old H_APC_Th was retired in the Th mechanistic refactor.)
%
% Aggregate aliases (repeatedAssignment rules for backward compatibility):
%   APC_total_T  = V_T.cDC1 + V_T.cDC2   (used by antigen_module)
%   mAPC_total_T = V_T.mcDC1 + V_T.mcDC2
%   mAPC_total_LN = V_LN.mcDC1 + V_LN.mcDC2
%
% Inputs: model        -- simbio model object with four compartments
%         params       -- object containing model parameter Values, Units, and Notes:
%                         - cDC1_recruit_target_T--cDC1 recruitment-target density in tumour
%                         - cDC2_recruit_target_T--cDC2 recruitment-target density in tumour
%                         - APC0_cDC1_LN--cDC1 homeostatic density in LN
%                         - APC0_cDC2_LN--cDC2 homeostatic density in LN
%                         - k_APC_mat_cDC1--rate of cDC1 maturation
%                         - k_APC_mat_cDC2--rate of cDC2 maturation
%                         - k_APC_mig--rate of APC migration
%                         - k_APC_death--rate of APC death
%                         - k_mAPC_death--rate of mAPC death
%                         - HMGB1_50--half-max death rate for HMGB1 (DAMP)-mediated maturation
%                         - TGFb_50_APC--half-max TGFb for APC maturation inhibition
%
% Requires from fibroblast_module_enhanced:
%   H_pore_APC -- pore-size-based APC exclusion (from fibroblast_module_enhanced)
%
% Outputs: model -- SimBiology model object with new APC module


function model = APC_module(model,params)

% Add Species — 4 per compartment (tumor + LN)
% Tumor compartment (V_T)
addspecies(model.Compartment(3),'cDC1',0,'InitialAmountUnits','cell', 'Notes', 'Immature cDC1 (CD11c+CD141+BATF3+CD83-, cross-presenting) in tumor');
addspecies(model.Compartment(3),'cDC2',0,'InitialAmountUnits','cell', 'Notes', 'Immature cDC2 (CD11c+CD1c+IRF4+CD83-, MHC-II presenting) in tumor');
addspecies(model.Compartment(3),'mcDC1',0,'InitialAmountUnits','cell', 'Notes', 'Mature cDC1 (CD83+CD80+CD86+CD141+BATF3+, cross-presenting) in tumor');
addspecies(model.Compartment(3),'mcDC2',0,'InitialAmountUnits','cell', 'Notes', 'Mature cDC2 (CD83+CD80+CD86+CD1c+IRF4+, MHC-II presenting) in tumor');
% Lymph node compartment (V_LN)
addspecies(model.Compartment(4),'cDC1',0,'InitialAmountUnits','cell', 'Notes', 'Immature cDC1 (CD11c+CD141+BATF3+CD83-) in lymph node');
addspecies(model.Compartment(4),'cDC2',0,'InitialAmountUnits','cell', 'Notes', 'Immature cDC2 (CD11c+CD1c+IRF4+CD83-) in lymph node');
addspecies(model.Compartment(4),'mcDC1',0,'InitialAmountUnits','cell', 'Notes', 'Mature cDC1 (CD83+CD80+CD86+CD141+BATF3+CCR7+) in lymph node');
addspecies(model.Compartment(4),'mcDC2',0,'InitialAmountUnits','cell', 'Notes', 'Mature cDC2 (CD83+CD80+CD86+CD1c+IRF4+CCR7+) in lymph node');

% Add Parameters
% Subtype-specific maturation rates
p = addparameter(model,'k_APC_mat_cDC1',params.k_APC_mat_cDC1.Value,'ValueUnits',params.k_APC_mat_cDC1.Units, 'Notes', 'Rate of cDC1 maturation (BATF3 program)');
p.UserData.Source = params.k_APC_mat_cDC1.Notes;
    p.UserData.derivedFrom = params.k_APC_mat_cDC1.derivedFrom;
p = addparameter(model,'k_APC_mat_cDC2',params.k_APC_mat_cDC2.Value,'ValueUnits',params.k_APC_mat_cDC2.Units, 'Notes', 'Rate of cDC2 maturation');
p.UserData.Source = params.k_APC_mat_cDC2.Notes;
    p.UserData.derivedFrom = params.k_APC_mat_cDC2.derivedFrom;

% Shared parameters (migration, death, steady-state densities)
p = addparameter(model,'k_APC_mig',params.k_APC_mig.Value,'ValueUnits',params.k_APC_mig.Units, 'Notes', 'Rate of APC migration');
p.UserData.Source = params.k_APC_mig.Notes;
    if isfield(params.k_APC_mig, 'derivedFrom'), p.UserData.derivedFrom = params.k_APC_mig.derivedFrom; end
p = addparameter(model,'k_APC_death',params.k_APC_death.Value,'ValueUnits',params.k_APC_death.Units, 'Notes', 'Rate of APC death');
p.UserData.Source = params.k_APC_death.Notes;
    if isfield(params.k_APC_death, 'derivedFrom'), p.UserData.derivedFrom = params.k_APC_death.derivedFrom; end
p = addparameter(model,'k_mAPC_death',params.k_mAPC_death.Value,'ValueUnits',params.k_mAPC_death.Units, 'Notes', 'Rate of mAPC death');
p.UserData.Source = params.k_mAPC_death.Notes;
    if isfield(params.k_mAPC_death, 'derivedFrom'), p.UserData.derivedFrom = params.k_mAPC_death.derivedFrom; end
% Independent DC subtype recruitment-target densities (decoupled for SBI calibration).
% NOTE: V_T uses recruit + first-order death (lines below); steady-state realized
% density is attenuated by H_pore_APC and maturation drain, NOT equal to this
% parameter. V_LN uses clean homeostatic relaxation. See
% notes/model/cdc1_homeostasis_vs_recruitment.md for the biology rationale.
p = addparameter(model,'cDC1_recruit_target_T',params.cDC1_recruit_target_T.Value,'ValueUnits',params.cDC1_recruit_target_T.Units, 'Notes', 'cDC1 recruitment-target density in tumor (recruit-rate / k_APC_death)');
p.UserData.Source = params.cDC1_recruit_target_T.Notes;
    p.UserData.derivedFrom = params.cDC1_recruit_target_T.derivedFrom;
p = addparameter(model,'cDC2_recruit_target_T',params.cDC2_recruit_target_T.Value,'ValueUnits',params.cDC2_recruit_target_T.Units, 'Notes', 'cDC2 recruitment-target density in tumor (recruit-rate / k_APC_death)');
p.UserData.Source = params.cDC2_recruit_target_T.Notes;
    p.UserData.derivedFrom = params.cDC2_recruit_target_T.derivedFrom;
p = addparameter(model,'APC0_cDC1_LN',params.APC0_cDC1_LN.Value,'ValueUnits',params.APC0_cDC1_LN.Units, 'Notes', 'cDC1 homeostatic density in LN');
p.UserData.Source = params.APC0_cDC1_LN.Notes;
    p.UserData.derivedFrom = params.APC0_cDC1_LN.derivedFrom;
p = addparameter(model,'APC0_cDC2_LN',params.APC0_cDC2_LN.Value,'ValueUnits',params.APC0_cDC2_LN.Units, 'Notes', 'cDC2 homeostatic density in LN');
p.UserData.Source = params.APC0_cDC2_LN.Notes;
    p.UserData.derivedFrom = params.APC0_cDC2_LN.derivedFrom;
p = addparameter(model,'n_sites_APC',params.n_sites_APC.Value,'ValueUnits',params.n_sites_APC.Units, 'Notes', 'Maximum number of T Cells an APC can interact with');
p.UserData.Source = params.n_sites_APC.Notes;
    if isfield(params.n_sites_APC, 'derivedFrom'), p.UserData.derivedFrom = params.n_sites_APC.derivedFrom; end

% HMGB1 (representative maturation DAMP)-mediated APC maturation parameters
p = addparameter(model,'HMGB1_50',params.HMGB1_50.Value,'ValueUnits',params.HMGB1_50.Units, 'Notes', 'Half-maximal tumor death rate for HMGB1 (DAMP)-mediated APC maturation');
p.UserData.Source = params.HMGB1_50.Notes;
    p.UserData.derivedFrom = params.HMGB1_50.derivedFrom;
H_HMGB1 = addparameter(model,'H_HMGB1',0,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for HMGB1 (DAMP)-mediated APC maturation (uses R_Tcell = total cancer death rate as the HMGB1-release proxy)');

% TGFb inhibition of APC maturation
p = addparameter(model,'TGFb_50_APC',params.TGFb_50_APC.Value,'ValueUnits',params.TGFb_50_APC.Units, 'Notes', 'Half-maximal TGFb for inhibition of APC maturation');
p.UserData.Source = params.TGFb_50_APC.Notes;
    p.UserData.derivedFrom = params.TGFb_50_APC.derivedFrom;
H_TGFb_APC = addparameter(model,'H_TGFb_APC',0,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for TGFb inhibition of APC maturation');

% H_pore_APC is defined in fibroblast_module_enhanced.m (forward reference)

% Rules for HMGB1 (DAMP) and TGFb Hill functions
addrule(model,'H_HMGB1 = R_Tcell/(R_Tcell+HMGB1_50)','repeatedAssignment');
addrule(model,'H_TGFb_APC = V_T.TGFb/(V_T.TGFb+TGFb_50_APC)','repeatedAssignment');

% Aggregate alias rules (backward compatibility for downstream modules)
addparameter(model,'APC_total_T',0,'ValueUnits','cell','ConstantValue',false, 'Notes', 'Total immature DCs in tumor (cDC1+cDC2; CD11c+CD83-)');
addparameter(model,'mAPC_total_T',0,'ValueUnits','cell','ConstantValue',false, 'Notes', 'Total mature DCs in tumor (mcDC1+mcDC2; CD83+ by IHC)');
addparameter(model,'mAPC_total_LN',0,'ValueUnits','cell','ConstantValue',false, 'Notes', 'Total mature DCs in LN (mcDC1+mcDC2; CD83+CCR7+)');
addrule(model,'APC_total_T = V_T.cDC1 + V_T.cDC2','repeatedAssignment');
addrule(model,'mAPC_total_T = V_T.mcDC1 + V_T.mcDC2','repeatedAssignment');
addrule(model,'mAPC_total_LN = V_LN.mcDC1 + V_LN.mcDC2','repeatedAssignment');

% =========================================================================
% cDC1 Reactions (BATF3+ cross-presenting DCs)
% =========================================================================

% cDC1 recruitment into tumor (impeded by ECM)
reaction = addreaction(model,'null -> V_T.cDC1');
    set(reaction,'ReactionRate','k_APC_death*cDC1_recruit_target_T*V_T*(1-H_pore_APC)');
    set(reaction,'Notes','cDC1 recruitment into tumor (ECM-impeded)');
% cDC1 death in tumor
reaction = addreaction(model,'V_T.cDC1 -> null');
    set(reaction,'ReactionRate','k_APC_death*V_T.cDC1');
    set(reaction,'Notes','cDC1 death/turnover in tumor');
% cDC1 recruitment/death in LN. Split from the prior single relaxation source
% 'null -> V_LN.cDC1' at k_APC_death*(APC0_cDC1_LN*V_LN-V_LN.cDC1) into an
% explicit source + first-order sink -- mathematically IDENTICAL but removes the
% negative-capable null-> pattern (audit mid-tier #10; cf. TGFb baseline V8 split).
reaction = addreaction(model,'null -> V_LN.cDC1');
    set(reaction,'ReactionRate','k_APC_death*APC0_cDC1_LN*V_LN');
    set(reaction,'Notes','cDC1 recruitment into LN (homeostatic source toward APC0_cDC1_LN)');
reaction = addreaction(model,'V_LN.cDC1 -> null');
    set(reaction,'ReactionRate','k_APC_death*V_LN.cDC1');
    set(reaction,'Notes','cDC1 turnover/death in LN (first-order)');
% cDC1 maturation (DAMP+IL12 OR logic, inhibited by IL10+TGFb)
reaction = addreaction(model,'V_T.cDC1 -> V_T.mcDC1');
    set(reaction,'ReactionRate','k_APC_mat_cDC1*V_T.cDC1*(1-(1-H_HMGB1)*(1-H_IL12))*(1-H_IL10_APC)*(1-H_TGFb_APC)');
    set(reaction,'Notes','cDC1 maturation in tumor (DAMP+IL12 driven, IL10+TGFb inhibited)');
% cDC1 migration to LN (impeded by ECM)
reaction = addreaction(model,'V_T.mcDC1 -> V_LN.mcDC1');
    set(reaction,'ReactionRate','k_APC_mig*V_T.mcDC1*(1-H_pore_APC)');
    set(reaction,'Notes','mcDC1 migration to lymph node (ECM-impeded)');
% mcDC1 in-situ death in tumor (mid-tier #17). RE-ADDED after a prior removal
% that argued k_mAPC_death is a lumped death+emigration rate (Marino & Kirschner
% 2004) and would double-count the explicit migration efflux. That rationale is
% internally inconsistent: the model already uses k_mAPC_death as PURE death for
% LN mature DCs (V_LN.mcDC1/mcDC2 -> null below), where there is no further
% migration -- so k_mAPC_death is a death rate, and death (in situ) vs migration
% (to LN) are distinct, non-overlapping fates, not a double-count. Without this
% sink, tumor mature DCs have ONLY ECM-impeded migration: in dense PDAC ECM
% (H_pore_APC high -> k_APC_mig*(1-H_pore_APC) -> 0) they would have a vanishing
% sink and accumulate unboundedly. Mature DCs die even when they cannot migrate.
reaction = addreaction(model,'V_T.mcDC1 -> null');
    set(reaction,'ReactionRate','k_mAPC_death*V_T.mcDC1');
    set(reaction,'Notes','mcDC1 in-situ death/turnover in tumor (pure death; migration to LN is the separate efflux fate)');
% mcDC1 death in LN
reaction = addreaction(model,'V_LN.mcDC1 -> null');
    set(reaction,'ReactionRate','k_mAPC_death*V_LN.mcDC1');
    set(reaction,'Notes','mcDC1 death in lymph node');

% =========================================================================
% cDC2 Reactions (IRF4+ MHC-II presenting DCs)
% =========================================================================

% cDC2 recruitment into tumor (no XCL1 boost, impeded by ECM)
reaction = addreaction(model,'null -> V_T.cDC2');
    set(reaction,'ReactionRate','k_APC_death*cDC2_recruit_target_T*V_T*(1-H_pore_APC)');
    set(reaction,'Notes','cDC2 recruitment into tumor (ECM-impeded)');
% cDC2 death in tumor
reaction = addreaction(model,'V_T.cDC2 -> null');
    set(reaction,'ReactionRate','k_APC_death*V_T.cDC2');
    set(reaction,'Notes','cDC2 death/turnover in tumor');
% cDC2 recruitment/death in LN. Split from the prior single relaxation source
% (see cDC1 above) into an explicit source + first-order sink -- mathematically
% IDENTICAL but removes the negative-capable null-> pattern (audit mid-tier #10).
reaction = addreaction(model,'null -> V_LN.cDC2');
    set(reaction,'ReactionRate','k_APC_death*APC0_cDC2_LN*V_LN');
    set(reaction,'Notes','cDC2 recruitment into LN (homeostatic source toward APC0_cDC2_LN)');
reaction = addreaction(model,'V_LN.cDC2 -> null');
    set(reaction,'ReactionRate','k_APC_death*V_LN.cDC2');
    set(reaction,'Notes','cDC2 turnover/death in LN (first-order)');
% cDC2 maturation (same OR logic as cDC1, with cDC2-specific rate)
reaction = addreaction(model,'V_T.cDC2 -> V_T.mcDC2');
    set(reaction,'ReactionRate','k_APC_mat_cDC2*V_T.cDC2*(1-(1-H_HMGB1)*(1-H_IL12))*(1-H_IL10_APC)*(1-H_TGFb_APC)');
    set(reaction,'Notes','cDC2 maturation in tumor (DAMP+IL12 driven, IL10+TGFb inhibited)');
% cDC2 migration to LN (impeded by ECM)
reaction = addreaction(model,'V_T.mcDC2 -> V_LN.mcDC2');
    set(reaction,'ReactionRate','k_APC_mig*V_T.mcDC2*(1-H_pore_APC)');
    set(reaction,'Notes','mcDC2 migration to lymph node (ECM-impeded)');
% mcDC2 in-situ death in tumor (mid-tier #17, same rationale as mcDC1 above:
% k_mAPC_death is pure death (cf. its LN usage), distinct from migration efflux;
% re-added so tumor mature DCs have a sink when ECM impedes migration).
reaction = addreaction(model,'V_T.mcDC2 -> null');
    set(reaction,'ReactionRate','k_mAPC_death*V_T.mcDC2');
    set(reaction,'Notes','mcDC2 in-situ death/turnover in tumor (pure death; migration to LN is the separate efflux fate)');
% mcDC2 death in LN
reaction = addreaction(model,'V_LN.mcDC2 -> null');
    set(reaction,'ReactionRate','k_mAPC_death*V_LN.mcDC2');
    set(reaction,'Notes','mcDC2 death in lymph node');

% =========================================================================
% Hill Functions for APC-driven T cell priming (subtype-specific routing)
% =========================================================================
% H_APC_Treg (Treg priming): cDC2 drives Treg activation via MHC-II
% nCD4 = shared naive CD4+ pool; n_CD4_clones = self-antigen clone diversity.
% NOTE (audit m1-A20, adjudicated 2026-06-05, ACCEPTED as-is): at the diagnosis
% attractor this Hill is saturated (~0.995: n_sites_APC*mcDC2 >> nCD4*n_CD4_clones),
% so Treg priming is effectively cDC2-count-insensitive, while CD8/Th priming below
% are mass-action (linear in mcDC1/mcDC2). This asymmetry is INTENTIONAL and the
% saturating form here is the biologically faithful one: priming commitment
% saturates with DC density and has a threshold (Henrickson 2008 PMID 18223650;
% Mempel 2004 PMID 14712275), and tumor-specific naive T cells are rare (Moon/Jenkins
% 2007 PMID 17707129) so the tumor-draining LN sits in the DC-abundant / naive-T-limited
% (saturating) regime. A GVAX trace confirmed it is immaterial in current scenarios:
% the vaccine helper burst is antigen-driven (H_P1_II), not cDC2-count-driven (mcDC2
% swings only ~1.7x). If ever harmonized, harmonize TOWARD saturation (restore the
% CD8/Th Hills), not away. See notes/model/mechanism_audit_remaining_checklist.md (m1-A20).
addrule(model,'H_APC_Treg = n_sites_APC*V_LN.mcDC2/(n_sites_APC*V_LN.mcDC2+V_LN.nCD4*n_CD4_clones+cell)','repeatedAssignment');
% CD8 priming uses mass-action k_T_activation_per_APC*V_LN.mcDC1 directly
% (Teff_module.m) — the old H_mAPC Hill was unused and has been removed.
% H_APC_Th retired: Th priming now uses mass-action on V_LN.mcDC2 directly
% (Th_module.m mechanistic refactor for parity with CD8 priming).


----- FILE: core/modules/gvax_module.m (575 lines) -----
function model = gvax_module(model, params, varargin)
% GVAX module with intradermal injection site compartment
% - GVAX cells administered to intradermal injection site (V_ID)
% - Local APC recruitment and maturation at injection site
% - Mature APCs migrate from injection site to lymph nodes
% - Optional: cyclophosphamide for Treg depletion
%
% Dosing is handled through schedule_dosing('GVAX') which doses into V_ID.GVAX_cells
%
% Optional parameters:
%   'add_cyclophosphamide' - logical flag to add Cy for Treg depletion (default: false)

% Parse optional inputs
p = inputParser;
addParameter(p, 'add_cyclophosphamide', false, @islogical);
parse(p, varargin{:});
add_cy = p.Results.add_cyclophosphamide;

%% ---- Add intradermal injection site compartment and species ----
% Create intradermal injection site compartment
V_ID = sbioselect(model, 'Name', 'V_ID', 'Type', 'compartment');
if isempty(V_ID)
    V_ID = addcompartment(model, 'V_ID', 'CapacityUnits', 'liter');
    set(V_ID, 'Notes', 'Intradermal injection site compartment');
end

% Add GVAX_cells species in injection site (target for dosing)
gvax_cells = sbioselect(model, 'Name', 'GVAX_cells', 'Type', 'species');
if isempty(gvax_cells)
    gvax_cells = addspecies(V_ID, 'GVAX_cells', 0, 'InitialAmountUnits', 'cell');
    set(gvax_cells, 'Notes', 'GVAX vaccine cells at intradermal injection site');
end

% Add APC species at injection site
apc_id = sbioselect(model, 'Name', 'APC', 'Type', 'species', 'Parent', V_ID);
if isempty(apc_id)
    apc_id = addspecies(V_ID, 'APC', 0, 'InitialAmountUnits', 'cell');
    set(apc_id, 'Notes', 'Naive APCs recruited to injection site');
end

% Add mature APC species at injection site
mapc_id = sbioselect(model, 'Name', 'mAPC', 'Type', 'species', 'Parent', V_ID);
if isempty(mapc_id)
    mapc_id = addspecies(V_ID, 'mAPC', 0, 'InitialAmountUnits', 'cell');
    set(mapc_id, 'Notes', 'Mature APCs with antigen at injection site');
end

% Add GM-CSF species at injection site
gmcsf_id = sbioselect(model, 'Name', 'GMCSF', 'Type', 'species', 'Parent', V_ID);
if isempty(gmcsf_id)
    gmcsf_id = addspecies(V_ID, 'GMCSF', 0, 'InitialAmountUnits', 'nanomole');
    set(gmcsf_id, 'Notes', 'GM-CSF amount at injection site');
end

% Add P1_GVAX antigen species at injection site
p1_gvax_id = sbioselect(model, 'Name', 'P1_GVAX', 'Type', 'species', 'Parent', V_ID);
if isempty(p1_gvax_id)
    p1_gvax_id = addspecies(V_ID, 'P1_GVAX', 0, 'InitialAmountUnits', 'nanomole');
    set(p1_gvax_id, 'Notes', 'GVAX-derived antigen at injection site');
end

% Load parameters from params structure

% GVAX cell clearance at injection site
k_GVAX = sbioselect(model,'Type','parameter','Name','k_GVAX_clearance');
if isempty(k_GVAX), k_GVAX = addparameter(model,'k_GVAX_clearance',params.k_GVAX_clearance.Value,'ValueUnits',params.k_GVAX_clearance.Units); end
set(k_GVAX, 'Notes', params.k_GVAX_clearance.Notes);

% Injection site volume
V_ID_vol = sbioselect(model,'Type','parameter','Name','V_ID_volume');
if isempty(V_ID_vol), V_ID_vol = addparameter(model,'V_ID_volume',params.V_ID_volume.Value,'ValueUnits',params.V_ID_volume.Units); end
set(V_ID_vol, 'Notes', params.V_ID_volume.Notes);
set(V_ID, 'Capacity', V_ID_vol.Value);

% GM-CSF production and degradation parameters
k_GMCSF_prod = sbioselect(model,'Type','parameter','Name','k_GMCSF_prod');
if isempty(k_GMCSF_prod), k_GMCSF_prod = addparameter(model,'k_GMCSF_prod',params.k_GMCSF_prod.Value,'ValueUnits',params.k_GMCSF_prod.Units); end
set(k_GMCSF_prod, 'Notes', params.k_GMCSF_prod.Notes);

k_GMCSF_deg = sbioselect(model,'Type','parameter','Name','k_GMCSF_deg');
if isempty(k_GMCSF_deg), k_GMCSF_deg = addparameter(model,'k_GMCSF_deg',params.k_GMCSF_deg.Value,'ValueUnits',params.k_GMCSF_deg.Units); end
set(k_GMCSF_deg, 'Notes', params.k_GMCSF_deg.Notes);

% APC recruitment to injection site
k_APC_recruit_ID = sbioselect(model,'Type','parameter','Name','k_APC_recruit_ID');
if isempty(k_APC_recruit_ID), k_APC_recruit_ID = addparameter(model,'k_APC_recruit_ID',params.k_APC_recruit_ID.Value,'ValueUnits',params.k_APC_recruit_ID.Units); end
set(k_APC_recruit_ID, 'Notes', params.k_APC_recruit_ID.Notes);

% GM-CSF effect parameters for APC recruitment (GM-CSF's correct role; maturation
% is HMGB1/DAMP-licensed via H_HMGB1_ID, not GM-CSF)
EC50_GMCSF = sbioselect(model,'Type','parameter','Name','EC50_GMCSF');
if isempty(EC50_GMCSF), EC50_GMCSF = addparameter(model,'EC50_GMCSF',params.EC50_GMCSF.Value,'ValueUnits',params.EC50_GMCSF.Units); end
set(EC50_GMCSF, 'Notes', params.EC50_GMCSF.Notes);

k_APC_mature_ID = sbioselect(model,'Type','parameter','Name','k_APC_mature_ID');
if isempty(k_APC_mature_ID), k_APC_mature_ID = addparameter(model,'k_APC_mature_ID',params.k_APC_mature_ID.Value,'ValueUnits',params.k_APC_mature_ID.Units); end
set(k_APC_mature_ID, 'Notes', params.k_APC_mature_ID.Notes);

% APC migration from injection site to lymph nodes
k_APC_mig_ID_LN = sbioselect(model,'Type','parameter','Name','k_APC_mig_ID_LN');
if isempty(k_APC_mig_ID_LN), k_APC_mig_ID_LN = addparameter(model,'k_APC_mig_ID_LN',params.k_APC_mig_ID_LN.Value,'ValueUnits',params.k_APC_mig_ID_LN.Units); end
set(k_APC_mig_ID_LN, 'Notes', params.k_APC_mig_ID_LN.Notes);

% APC death at injection site
k_APC_death_ID = sbioselect(model,'Type','parameter','Name','k_APC_death_ID');
if isempty(k_APC_death_ID), k_APC_death_ID = addparameter(model,'k_APC_death_ID',params.k_APC_death_ID.Value,'ValueUnits',params.k_APC_death_ID.Units); end
set(k_APC_death_ID, 'Notes', params.k_APC_death_ID.Notes);

% Antigen consumption per APC maturation
sigma_P1_per_mAPC = sbioselect(model,'Type','parameter','Name','sigma_P1_per_mAPC');
if isempty(sigma_P1_per_mAPC), sigma_P1_per_mAPC = addparameter(model,'sigma_P1_per_mAPC',params.sigma_P1_per_mAPC.Value,'ValueUnits',params.sigma_P1_per_mAPC.Units); end
set(sigma_P1_per_mAPC, 'Notes', params.sigma_P1_per_mAPC.Notes);

% EC50 for antigen-dependent APC maturation
EC50_P1_mature = sbioselect(model,'Type','parameter','Name','EC50_P1_mature');
if isempty(EC50_P1_mature), EC50_P1_mature = addparameter(model,'EC50_P1_mature',params.EC50_P1_mature.Value,'ValueUnits',params.EC50_P1_mature.Units); end
set(EC50_P1_mature, 'Notes', params.EC50_P1_mature.Notes);

% Capacity and baseline recruitment
K_APC_ID = sbioselect(model,'Type','parameter','Name','K_APC_ID');
if isempty(K_APC_ID), K_APC_ID = addparameter(model,'K_APC_ID',params.K_APC_ID.Value,'ValueUnits','cell'); end

k_APC_recruit0 = sbioselect(model,'Type','parameter','Name','k_APC_recruit0');
if isempty(k_APC_recruit0), k_APC_recruit0 = addparameter(model,'k_APC_recruit0',params.k_APC_recruit0.Value,'ValueUnits',params.k_APC_recruit0.Units); end

% Separate mature-DC death
k_mAPC_death_ID = sbioselect(model,'Type','parameter','Name','k_mAPC_death_ID');
if isempty(k_mAPC_death_ID), k_mAPC_death_ID = addparameter(model,'k_mAPC_death_ID',params.k_mAPC_death_ID.Value,'ValueUnits',params.k_mAPC_death_ID.Units); end

% Antigen yield per cell death and degradation/drain
y_Ag_per_cell = sbioselect(model,'Type','parameter','Name','y_Ag_per_cell');
if isempty(y_Ag_per_cell), y_Ag_per_cell = addparameter(model,'y_Ag_per_cell',params.y_Ag_per_cell.Value,'ValueUnits','nanomole/cell'); end

k_P1_deg_ID = sbioselect(model,'Type','parameter','Name','k_P1_deg_ID');
if isempty(k_P1_deg_ID), k_P1_deg_ID = addparameter(model,'k_P1_deg_ID',params.k_P1_deg_ID.Value,'ValueUnits',params.k_P1_deg_ID.Units); end

% APC migration saturation
K_APC_mig = sbioselect(model,'Type','parameter','Name','K_APC_mig');
if isempty(K_APC_mig), K_APC_mig = addparameter(model,'K_APC_mig',params.K_APC_mig.Value,'ValueUnits',params.K_APC_mig.Units); end

% Antigen-transfer rate: migratory mcDC2 -> resident cDC1 cross-licensing in LN
k_cDC1_Ag_transfer = sbioselect(model,'Type','parameter','Name','k_cDC1_Ag_transfer');
if isempty(k_cDC1_Ag_transfer), k_cDC1_Ag_transfer = addparameter(model,'k_cDC1_Ag_transfer',params.k_cDC1_Ag_transfer.Value,'ValueUnits',params.k_cDC1_Ag_transfer.Units); end
set(k_cDC1_Ag_transfer, 'Notes', params.k_cDC1_Ag_transfer.Notes);

% (f_mAPC_mcDC1_fate removed in mid-tier #15: the direct depot-moDC->mcDC1
% cross-priming route was retired in favor of the host-cDC1 antigen-handoff
% route -- see the migration block below.)

% Vaccine-antigen presentation rate: feeds GVAX antigen into the shared
% endosomal antigen-1 pool (V_e.P1) so the vaccine raises H_P1 (pMHC display),
% not just the DC count. Parallel to tumor-antigen uptake k_up (same 1/day/cell).
k_GVAX_present = sbioselect(model,'Type','parameter','Name','k_GVAX_present');
if isempty(k_GVAX_present), k_GVAX_present = addparameter(model,'k_GVAX_present',params.k_GVAX_present.Value,'ValueUnits',params.k_GVAX_present.Units); end
set(k_GVAX_present, 'Notes', params.k_GVAX_present.Notes);

%% ---- Add Hill function for GM-CSF effects at injection site ----
% Hill function for GM-CSF effects (normalized to [0,1])
H_GMCSF_ID = sbioselect(model,'Type','parameter','Name','H_GMCSF_ID');
if isempty(H_GMCSF_ID), H_GMCSF_ID = addparameter(model,'H_GMCSF_ID',0,'ValueUnits','dimensionless','ConstantValue',false); end

% Get lymph node compartment for APC migration
V_LN = sbioselect(model, 'Name', 'V_LN', 'Type', 'compartment');

%% ---- Add Hill function rule for injection site GM-CSF ----
gmcsfRuleTxt_ID = 'H_GMCSF_ID = (V_ID.GMCSF / V_ID) / (EC50_GMCSF + (V_ID.GMCSF / V_ID))';

% Replace existing rules if present, else add
R = sbioselect(model,'Type','rule');
didReplaceGMCSF_ID = false;
for k = 1:numel(R)
    if contains(strrep(R(k).Rule,' ',''), 'H_GMCSF_ID=')
        set(R(k),'Rule',gmcsfRuleTxt_ID); didReplaceGMCSF_ID = true;
    end
end
if ~didReplaceGMCSF_ID
    addrule(model, gmcsfRuleTxt_ID, 'repeatedAssignment');
end

%% ---- Add HMGB1 (DAMP) licensing of injection-site APC maturation ----
% GM-CSF recruits APCs to the depot (recruitment reaction below) but does NOT
% license their maturation -- a GM-CSF field without danger signals drives
% accumulation of immature/tolerogenic DCs. Maturation is DAMP/CD40L/IFN-licensed.
% The irradiated GVAX cells die (k_GVAX_clearance * V_ID.GVAX_cells, cell/day) and
% passively release HMGB1, the representative maturation DAMP. H_HMGB1_ID is a Hill
% on that depot death FLUX, mirroring the tumor-side
% H_HMGB1 = R_Tcell/(R_Tcell+HMGB1_50) in APC_module.m.
% (Mechanism-audit mid-tier cA-G1 / x1-GVAX-B01: GM-CSF was the wrong maturation
% mediator. Pairs with the CD40L-licensing consensus row.)
HMGB1_50_ID = sbioselect(model,'Type','parameter','Name','HMGB1_50_ID');
if isempty(HMGB1_50_ID), HMGB1_50_ID = addparameter(model,'HMGB1_50_ID',params.HMGB1_50_ID.Value,'ValueUnits',params.HMGB1_50_ID.Units); end
set(HMGB1_50_ID, 'Notes', params.HMGB1_50_ID.Notes);

H_HMGB1_ID = sbioselect(model,'Type','parameter','Name','H_HMGB1_ID');
if isempty(H_HMGB1_ID), H_HMGB1_ID = addparameter(model,'H_HMGB1_ID',0,'ValueUnits','dimensionless','ConstantValue',false); end

hmgb1RuleTxt_ID = 'H_HMGB1_ID = (k_GVAX_clearance * V_ID.GVAX_cells) / (k_GVAX_clearance * V_ID.GVAX_cells + HMGB1_50_ID)';
R = sbioselect(model,'Type','rule');
didReplaceHMGB1_ID = false;
for k = 1:numel(R)
    if contains(strrep(R(k).Rule,' ',''), 'H_HMGB1_ID=')
        set(R(k),'Rule',hmgb1RuleTxt_ID); didReplaceHMGB1_ID = true;
    end
end
if ~didReplaceHMGB1_ID
    addrule(model, hmgb1RuleTxt_ID, 'repeatedAssignment');
end

%% ---- Add APC maturation flux parameter and rule ----
% APC maturation flux (used for both maturation and antigen consumption)
J_mature_ID = sbioselect(model,'Type','parameter','Name','J_mature_ID');
if isempty(J_mature_ID), J_mature_ID = addparameter(model,'J_mature_ID',0,'ValueUnits','cell/day','ConstantValue',false); end

% Define maturation flux rule
% Maturation licensed by HMGB1 (DAMP) from dying GVAX cells, gated by vaccine-antigen
% presence -- the textbook two-signal (danger + antigen) picture. GM-CSF stays in
% recruitment only (its correct role), not here.
maturationFluxRuleTxt_ID = 'J_mature_ID = k_APC_mature_ID * H_HMGB1_ID * V_ID.APC * (V_ID.P1_GVAX / V_ID) / ((V_ID.P1_GVAX / V_ID) + EC50_P1_mature)';

% Replace existing rules if present, else add
didReplaceMaturation_ID = false;
for k = 1:numel(R)
    if contains(strrep(R(k).Rule,' ',''), 'J_mature_ID=')
        set(R(k),'Rule',maturationFluxRuleTxt_ID); didReplaceMaturation_ID = true;
    end
end
if ~didReplaceMaturation_ID
    addrule(model, maturationFluxRuleTxt_ID, 'repeatedAssignment');
end

%% ---- Path A: vaccine-driven epitope spreading / clonal recruitment ----
% GVAX (whole-cell, GM-CSF) broadens the tumor-specific CD8 repertoire: new clones
% are cross-primed against antigens not in the original response (Thomas 2004 J Exp
% Med, PMID 15289501 -- mesothelin-specific CD8 induced by a vaccine not defining
% that antigen, via APC cross-priming). The model's n_CD8_clones (tumor-specific
% clone count) is otherwise constant, so the committed-clone base aCD8 is pinned and
% cannot broaden under vaccine (cd8_fc deficit Path A; see
% notes/calibration/cd8_fc_vaccine_expansion_deficit.md). Here we scale the recruited
% clone count in the naive-CD8 -> aCD8 commitment reaction by a vaccine-antigen-gated
% spreading factor (1 + f_epitope_spread_CD8*H_P1_spread). H_P1_spread reuses the same
% P1_GVAX-concentration Hill the maturation flux uses, so it is identically 0 at
% diagnosis (P1_GVAX = 0 -> multiplier = 1, baseline untouched) and rises under GVAX
% (~0.83 at d21). Only the commitment reaction (uniquely identified by the
% H_CD4_help*n_CD8_clones substring) is rewritten; the n_CD8_clones PARAMETER is
% unchanged, so the antigen_rate.m and TCR_KPR_module.m clone-count usages are
% unaffected.
% CD4 and CD8 spreading intensities are SEPARATE: CD8 broadening runs through the
% rate-limiting, cDC1-restricted cross-presentation pathway and is downstream of CD4
% help (licensed cross-priming), whereas CD4 broadening uses the promiscuous MHC-II
% default pathway -- so the helper repertoire broadens more readily and f_..._CD4 >=
% f_..._CD8 is the prior expectation. (The CD8 commitment already carries H_CD4_help,
% but it sits saturated, so the explicit CD8 term currently carries the CD8 broadening
% directly; the cleaner long-term form routes CD8 spreading through a *responsive* help
% signal and retires this explicit CD8 term -- same caveat shape as the B7-licensing
% note in checkpoint_module.) Both medians are estimates; SBI finds the ratio.
f_spread_CD8 = sbioselect(model,'Type','parameter','Name','f_epitope_spread_CD8');
if isempty(f_spread_CD8)
    addparameter(model,'f_epitope_spread_CD8',params.f_epitope_spread_CD8.Value, ...
        'ValueUnits',params.f_epitope_spread_CD8.Units,'Notes',params.f_epitope_spread_CD8.Notes);
end
H_P1_spread = sbioselect(model,'Type','parameter','Name','H_P1_spread');
if isempty(H_P1_spread)
    addparameter(model,'H_P1_spread',0,'ValueUnits','dimensionless','ConstantValue',false, ...
        'Notes','Vaccine-antigen Hill gating epitope-spreading clonal recruitment (Path A); 0 at diagnosis');
    addrule(model,'H_P1_spread = (V_ID.P1_GVAX / V_ID) / ((V_ID.P1_GVAX / V_ID) + EC50_P1_mature)','repeatedAssignment');
end
rxnACD8 = sbioselect(model,'Type','reaction','Where','ReactionRate','regexp','H_CD4_help\*n_CD8_clones');
if isempty(rxnACD8)
    warning('gvax_module:noACD8commit', ...
        'Naive-CD8->aCD8 commitment reaction (H_CD4_help*n_CD8_clones) not found; epitope-spreading clonal recruitment not applied.');
else
    for i = 1:numel(rxnACD8)
        rate = get(rxnACD8(i),'ReactionRate');
        newrate = strrep(rate,'n_CD8_clones','(n_CD8_clones*(1 + f_epitope_spread_CD8*H_P1_spread))');
        if ~strcmp(rate,newrate)
            set(rxnACD8(i),'ReactionRate',newrate);
        end
    end
end

% Path A (CD4 arm): the helper repertoire broadens under GVAX by the same cross-
% priming mechanism, and is in fact where GM-CSF acts most directly (GM-CSF recruits/
% matures the cDC2/moDCs that prime CD4 -- see V_LN.mcDC2 routing). CD4 help is also
% mechanistically central to epitope spreading: sustained cross-presentation of newly
% released tumor antigen requires CD40L licensing (Thomas 2004, same provenance as the
% CD8 arm). Without this term the CD4 commitment is gated only by mcDC2*H_P1_II*nCD4 --
% and a trace shows the naive-CD4 pool craters under vaccine (nCD4 ~0.27x at d21), so
% the antigen-presentation gain is cancelled and V_LN.aTh barely rises (1.19x) while
% V_LN.aCD8 (which has this term) reaches 3.9x. The clone factor sits on the aTh
% PRODUCTION (null -> V_LN.aTh) not the naive-pool drain, so scaling it boosts helper
% output without accelerating the naive depletion. Uses the dedicated f_epitope_spread_CD4
% intensity (>= the CD8 one; see the asymmetry note above). The reaction is uniquely
% identified by the H_P1_II*V_LN.nCD4*n_CD4_clones substring; the n_CD4_clones PARAMETER
% is unchanged so antigen_rate.m / TCR_KPR_module.m are untouched.
f_spread_CD4 = sbioselect(model,'Type','parameter','Name','f_epitope_spread_CD4');
if isempty(f_spread_CD4)
    addparameter(model,'f_epitope_spread_CD4',params.f_epitope_spread_CD4.Value, ...
        'ValueUnits',params.f_epitope_spread_CD4.Units,'Notes',params.f_epitope_spread_CD4.Notes);
end
rxnATh = sbioselect(model,'Type','reaction','Where','ReactionRate','regexp','H_P1_II\*V_LN\.nCD4\*n_CD4_clones');
if isempty(rxnATh)
    warning('gvax_module:noAThcommit', ...
        'Naive-CD4->aTh commitment reaction (H_P1_II*V_LN.nCD4*n_CD4_clones) not found; CD4 epitope-spreading clonal recruitment not applied.');
else
    for i = 1:numel(rxnATh)
        rate = get(rxnATh(i),'ReactionRate');
        newrate = strrep(rate,'n_CD4_clones','(n_CD4_clones*(1 + f_epitope_spread_CD4*H_P1_spread))');
        if ~strcmp(rate,newrate)
            set(rxnATh(i),'ReactionRate',newrate);
        end
    end
end

%% ---- Injection site GVAX cell dynamics ----
% GVAX cell clearance at injection site
clearanceRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'GVAX_clearance_ID');
if isempty(clearanceRxn)
    clearanceRxn = addreaction(model, 'V_ID.GVAX_cells -> null');
    set(clearanceRxn, 'Name', 'GVAX_clearance_ID');
    set(clearanceRxn, 'ReactionRate', 'k_GVAX_clearance * V_ID.GVAX_cells');
    set(clearanceRxn, 'Notes', 'GVAX cell clearance at injection site');
end

% GM-CSF production by GVAX cells at injection site
gmcsfProdRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'GMCSF_production_ID');
if isempty(gmcsfProdRxn)
    gmcsfProdRxn = addreaction(model, 'null -> V_ID.GMCSF');
    set(gmcsfProdRxn, 'Name', 'GMCSF_production_ID');
    set(gmcsfProdRxn, 'ReactionRate', 'k_GMCSF_prod * V_ID.GVAX_cells');
    set(gmcsfProdRxn, 'Notes', 'GM-CSF production by GVAX cells at injection site');
end

% GM-CSF degradation at injection site
gmcsfDegRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'GMCSF_degradation_ID');
if isempty(gmcsfDegRxn)
    gmcsfDegRxn = addreaction(model, 'V_ID.GMCSF -> null');
    set(gmcsfDegRxn, 'Name', 'GMCSF_degradation_ID');
    set(gmcsfDegRxn, 'ReactionRate', 'k_GMCSF_deg * V_ID.GMCSF');
    set(gmcsfDegRxn, 'Notes', 'GM-CSF degradation at injection site');
end

% Antigen release by GVAX cells at injection site
antigenReleaseRxn = sbioselect(model,'Type','reaction','Name','GVAX_antigen_release_ID');
if isempty(antigenReleaseRxn)
    antigenReleaseRxn = addreaction(model,'null -> V_ID.P1_GVAX');
    set(antigenReleaseRxn,'Name','GVAX_antigen_release_ID');
end
set(antigenReleaseRxn,'ReactionRate','y_Ag_per_cell * k_GVAX_clearance * V_ID.GVAX_cells');

% Antigen degradation/dispersion
p1DegRxn = sbioselect(model,'Type','reaction','Name','P1_degradation_ID');
if isempty(p1DegRxn)
    p1DegRxn = addreaction(model,'V_ID.P1_GVAX -> null');
    set(p1DegRxn,'Name','P1_degradation_ID');
end
set(p1DegRxn,'ReactionRate','k_P1_deg_ID * V_ID.P1_GVAX');

%% ---- APC dynamics at injection site ----
% APC recruitment to injection site (GM-CSF mediated)
apcRecruitRxn = sbioselect(model,'Type','reaction','Name','APC_recruitment_ID');
if isempty(apcRecruitRxn)
    apcRecruitRxn = addreaction(model,'null -> V_ID.APC');
    set(apcRecruitRxn,'Name','APC_recruitment_ID');
end
set(apcRecruitRxn,'ReactionRate',...
  '(k_APC_recruit0 + k_APC_recruit_ID * H_GMCSF_ID) * K_APC_ID /(K_APC_ID + V_ID.APC + V_ID.mAPC)');

% APC maturation at injection site (antigen + GM-CSF mediated)
apcMatureRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'APC_maturation_ID');
if isempty(apcMatureRxn)
    apcMatureRxn = addreaction(model, 'V_ID.APC -> V_ID.mAPC');
    set(apcMatureRxn, 'Name', 'APC_maturation_ID');
    set(apcMatureRxn, 'ReactionRate', 'J_mature_ID');
    set(apcMatureRxn, 'Notes', 'APC maturation with antigen uptake at injection site');
end

% Antigen consumption tied to APC maturation flux
antigenConsumptionRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'P1_consumption_ID');
if isempty(antigenConsumptionRxn)
    antigenConsumptionRxn = addreaction(model, 'V_ID.P1_GVAX -> null');
    set(antigenConsumptionRxn, 'Name', 'P1_consumption_ID');
    set(antigenConsumptionRxn, 'ReactionRate', 'sigma_P1_per_mAPC * J_mature_ID');
    set(antigenConsumptionRxn, 'Notes', 'Antigen consumption tied to APC maturation events');
end

% Vaccine-antigen presentation: feed GVAX antigen into the shared endosomal
% antigen-1 pool so the vaccine raises the pMHC display signal H_P1, not just the
% mature-DC count. Mechanism-audit consensus #2 (GVAX antigen never feeds H_P1):
% GVAX-matured DCs took up/consumed vaccine antigen (above) but merged into the
% shared V_LN.mcDC1/mcDC2 pools whose priming-per-DC was gated by the TUMOR-derived
% H_P1 only -> the vaccine's dose->presentation coupling was missing. This source
% is a direct copy of the tumor-antigen endosomal uptake in antigen_module.m
% (null -> V_e.P1 at k_up*cell*V_T.P1*V_e), swapping the tumor free-antigen
% concentration V_T.P1 for the depot vaccine-antigen concentration V_ID.P1_GVAX/V_ID
% and k_up for k_GVAX_present. The *V_e factor (matching the tumor form) makes the
% steady-state endosomal concentration V_e-independent and on the same scale as
% tumor presentation; without it the source/(k_P_deg*V_e) ratio blows up as 1/V_e
% and pins H_P1 at 1. k_GVAX_present (1/day/cell, parallel to k_up=14.4) is the
% vaccine presentation-uptake efficiency; SBI-varied, submodel anchor pending.
% No GM-CSF gate: the depot antigen concentration provides the on/off, and the
% GM-CSF adjuvant effect is already in the DC recruitment/maturation (count) steps.
gvaxPresentRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'P1_GVAX_presentation_ID');
if isempty(gvaxPresentRxn)
    gvaxPresentRxn = addreaction(model, 'null -> V_e.P1');
    set(gvaxPresentRxn, 'Name', 'P1_GVAX_presentation_ID');
    set(gvaxPresentRxn, 'ReactionRate', 'k_GVAX_present * cell * (V_ID.P1_GVAX / V_ID) * V_e');
    set(gvaxPresentRxn, 'Notes', 'Vaccine antigen feeds the shared endosomal pMHC pool (raises H_P1); copy of tumor-antigen uptake with k_up->k_GVAX_present, V_T.P1->V_ID.P1_GVAX/V_ID (audit consensus #2)');
end

% APC death at injection site
apcDeathRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'APC_death_ID');
if isempty(apcDeathRxn)
    apcDeathRxn = addreaction(model, 'V_ID.APC -> null');
    set(apcDeathRxn, 'Name', 'APC_death_ID');
    set(apcDeathRxn, 'ReactionRate', 'k_APC_death_ID * V_ID.APC');
    set(apcDeathRxn, 'Notes', 'APC death at injection site');
end

% Mature APC death at injection site
mapcDeathRxn = sbioselect(model,'Type','reaction','Name','mAPC_death_ID');
if isempty(mapcDeathRxn)
    mapcDeathRxn = addreaction(model,'V_ID.mAPC -> null');
    set(mapcDeathRxn,'Name','mAPC_death_ID');
end
set(mapcDeathRxn,'ReactionRate','k_mAPC_death_ID * V_ID.mAPC');

%% ---- APC migration from injection site to lymph nodes ----
if ~isempty(V_LN)
  % All depot mAPC migrate to the LN as mcDC2 (MHC-II priming + antigen carrier).
  % CD8 cross-priming flows through the antigen-handoff route below, NOT through a
  % direct depot-moDC->mcDC1 path (mid-tier #15).
  %
  % The former direct route (V_ID.mAPC -> V_LN.mcDC1 at f_mAPC_mcDC1_fate) was
  % removed. moDCs CAN cross-prime CD8 in principle (Briseno 2016, Cell Reports,
  % PMC4941620), but that requires GM-CSF *plus IL-4* to generate the IRF4+/Zbtb46+
  % cross-priming-competent subset -- and the GVAX depot supplies GM-CSF, not IL-4.
  % More decisively, GVAX/GM-CSF-vaccine CD8 priming is host-cDC1-dependent: it
  % collapses in Batf3-/- mice lacking cDC1 (Ferris 2022, PMID 35648641), which
  % means the direct (Batf3-independent) moDC route contributes little in vivo.
  % The old fraction (0.3) was an unanchored placeholder "chosen to enable a
  % non-zero contribution from the V_ID arm" -- so keeping it added a degenerate
  % parameter and double-routed cross-priming the literature attributes to handoff.
  % Re-add (with an IL-4 gate + submodel anchor) only if a motivating context arises.
  apcMigrationRxn = sbioselect(model,'Type','reaction','Name','mAPC_migration_ID_LN');
  if isempty(apcMigrationRxn)
      apcMigrationRxn = addreaction(model,'V_ID.mAPC -> V_LN.mcDC2');
      set(apcMigrationRxn,'Name','mAPC_migration_ID_LN');
  end
  set(apcMigrationRxn,'ReactionRate',...
      'k_APC_mig_ID_LN * V_ID.mAPC / (1 + V_LN.mcDC2 / K_APC_mig)');

  %% ---- Antigen transfer: migratory mcDC2 -> LN-resident cDC1 cross-licensing ----
  % GM-CSF-derived DC vaccines (GVAX) prime CD8 predominantly via antigen
  % handoff to LN-resident Batf3+ cDC1, not by direct cross-presentation
  % (Ferris 2022 PMID: 35648641). GMDC vaccines fail in Irf8+32-/- mice
  % lacking host cDC1. This reaction captures that route: antigen-loaded
  % mcDC2 arriving in LN drives resident cDC1 -> mcDC1 maturation.
  cDC1TransferRxn = sbioselect(model,'Type','reaction','Name','cDC1_Ag_transfer_LN');
  if isempty(cDC1TransferRxn)
      cDC1TransferRxn = addreaction(model,'V_LN.cDC1 -> V_LN.mcDC1');
      set(cDC1TransferRxn,'Name','cDC1_Ag_transfer_LN');
      set(cDC1TransferRxn,'Notes','Antigen transfer from GVAX-derived mcDC2 to LN-resident cDC1 (Ferris 2022). Catalytic by design: mcDC2 is the antigen donor and is not consumed (one migratory DC cross-dresses many resident cDC1). No antigen species moves in this reaction, so there is nothing to conserve here -- it is a count-gated cDC1->mcDC1 maturation; the antigen-LOAD dependence enters downstream at the H_P1-gated CD8 priming step (Teff_module). Bounded, not runaway: V_LN.cDC1 is the consumed substrate and is replenished only by its homeostatic source (APC_module), and the effective first-order rate k_cDC1_Ag_transfer*mcDC2 ~ 1e-3..1e-1/day stays well below cDC1 turnover. Audit m1-A11: no change.');
  end
  set(cDC1TransferRxn,'ReactionRate',...
      'k_cDC1_Ag_transfer * V_LN.cDC1 * V_LN.mcDC2');
end

%% ---- Optional: Cyclophosphamide for Treg depletion ----
if add_cy
    fprintf('   Adding cyclophosphamide for Treg depletion...\n');

    % Get compartments
    V_C = sbioselect(model, 'Name', 'V_C', 'Type', 'compartment');
    V_T = sbioselect(model, 'Name', 'V_T', 'Type', 'compartment');

    if ~isempty(V_C)
        % Add Cy species in central compartment (target for dosing)
        cy_species = sbioselect(model, 'Name', 'Cy', 'Type', 'species', 'Parent', V_C);
        if isempty(cy_species)
            cy_species = addspecies(V_C, 'Cy', 0, 'InitialAmountUnits', 'milligram');
            set(cy_species, 'Notes', 'Cyclophosphamide for Treg depletion (low-dose immunomodulatory)');
        end

        % Add durable PD effect-compartment species (Cy_eff): an indirect-
        % response state that builds from drug exposure and decays slowly, so
        % Treg suppression outlasts the parent-drug PK window to the d21 readout.
        cy_eff_species = sbioselect(model, 'Name', 'Cy_eff', 'Type', 'species', 'Parent', V_C);
        if isempty(cy_eff_species)
            cy_eff_species = addspecies(V_C, 'Cy_eff', 0, 'InitialAmountUnits', 'milligram');
            set(cy_eff_species, 'Notes', 'Cyclophosphamide durable PD effect compartment (mg-equiv signal; durable Treg-reconstitution block)');
        end

        % Add parameters
        k_Cy_clear = addparameter(model, 'k_Cy_clear', params.k_Cy_clear.Value, ...
            'ValueUnits', params.k_Cy_clear.Units, 'Notes', params.k_Cy_clear.Notes);
        k_Cy_Treg_deplete = addparameter(model, 'k_Cy_Treg_deplete', params.k_Cy_Treg_deplete.Value, ...
            'ValueUnits', params.k_Cy_Treg_deplete.Units, 'Notes', params.k_Cy_Treg_deplete.Notes);
        Cy_50_Treg = addparameter(model, 'Cy_50_Treg', params.Cy_50_Treg.Value, ...
            'ValueUnits', params.Cy_50_Treg.Units, 'Notes', params.Cy_50_Treg.Notes);
        k_Cy_eff_decay = addparameter(model, 'k_Cy_eff_decay', params.k_Cy_eff_decay.Value, ...
            'ValueUnits', params.k_Cy_eff_decay.Units, 'Notes', params.k_Cy_eff_decay.Notes);
        Emax_Cy_Treg = addparameter(model, 'Emax_Cy_Treg', params.Emax_Cy_Treg.Value, ...
            'ValueUnits', params.Emax_Cy_Treg.Units, 'Notes', params.Emax_Cy_Treg.Notes);
        k_Cy_on = addparameter(model, 'k_Cy_on', params.k_Cy_on.Value, ...
            'ValueUnits', params.k_Cy_on.Units, 'Notes', params.k_Cy_on.Notes);
        Cy_eff_50 = addparameter(model, 'Cy_eff_50', params.Cy_eff_50.Value, ...
            'ValueUnits', params.Cy_eff_50.Units, 'Notes', params.Cy_eff_50.Notes);

        % Cy clearance/degradation
        cyDegRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'Cy_degradation');
        if isempty(cyDegRxn)
            cyDegRxn = addreaction(model, 'V_C.Cy -> null');
            set(cyDegRxn, 'Name', 'Cy_degradation');
            set(cyDegRxn, 'Notes', 'Cyclophosphamide clearance (t1/2 ~12-24 hours)');
        end
        set(cyDegRxn, 'ReactionRate', 'k_Cy_clear * V_C.Cy');

        % Cy_eff build-up: driven by drug exposure through the same Cy Hill, so
        % it accumulates while parent drug is present and persists afterward.
        cyEffBuildRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'Cy_eff_buildup');
        if isempty(cyEffBuildRxn)
            cyEffBuildRxn = addreaction(model, 'null -> V_C.Cy_eff');
            set(cyEffBuildRxn, 'Name', 'Cy_eff_buildup');
            set(cyEffBuildRxn, 'Notes', 'Build-up of the durable Cy PD effect compartment from drug exposure');
        end
        set(cyEffBuildRxn, 'ReactionRate', 'k_Cy_on * (V_C.Cy / (Cy_50_Treg + V_C.Cy))');

        % Cy_eff decay: first-order; k_Cy_eff_decay sets the PD memory (duration).
        cyEffDecayRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'Cy_eff_decay');
        if isempty(cyEffDecayRxn)
            cyEffDecayRxn = addreaction(model, 'V_C.Cy_eff -> null');
            set(cyEffDecayRxn, 'Name', 'Cy_eff_decay');
            set(cyEffDecayRxn, 'Notes', 'Decay of the durable Cy PD effect compartment (sets Treg-suppression duration)');
        end
        set(cyEffDecayRxn, 'ReactionRate', 'k_Cy_eff_decay * V_C.Cy_eff');

        % Cy-mediated Treg depletion in tumor (acute cytotoxic killing of cycling
        % Tregs while parent drug is present).
        if ~isempty(V_T)
            treg_species = sbioselect(model, 'Name', 'Treg', 'Type', 'species', 'Parent', V_T);
            if ~isempty(treg_species)
                cyTregDepRxn = sbioselect(model, 'Type', 'reaction', 'Name', 'Cy_Treg_depletion');
                if isempty(cyTregDepRxn)
                    cyTregDepRxn = addreaction(model, 'V_T.Treg -> null');
                    set(cyTregDepRxn, 'Name', 'Cy_Treg_depletion');
                    set(cyTregDepRxn, 'Notes', 'Selective Treg depletion by low-dose cyclophosphamide');
                end
                % Hill function: depletion increases with Cy concentration
                set(cyTregDepRxn, 'ReactionRate', ...
                    'k_Cy_Treg_deplete * V_T.Treg * (V_C.Cy / (Cy_50_Treg + V_C.Cy))');
            end

            % Durable reconstitution block: the Cy effect compartment throttles
            % tumor-local Treg proliferation (created in Treg_module) by up to
            % Emax_Cy_Treg. This is the mechanism that holds Tregs down to the
            % day-21 readout after parent Cy has cleared. Append the throttle to
            % the existing proliferation rate (house assembly pattern).
            for i = 1:length(model.reaction)
                if strcmp(model.reaction(i).reaction, 'null -> V_T.Treg') && ...
                        ~isempty(strfind(model.reaction(i).ReactionRate, 'k_Treg_pro_tumor')) %#ok<STREMP>
                    model.reaction(i).ReactionRate = [model.reaction(i).ReactionRate, ...
                        '*(1 - Emax_Cy_Treg*V_C.Cy_eff/(Cy_eff_50 + V_C.Cy_eff))'];
                end
            end
        end

        fprintf('   Cyclophosphamide module added successfully\n');
    else
        warning('Could not add cyclophosphamide: V_C compartment not found');
    end
end

end




----- FILE: core/modules/macrophage_module.m (353 lines) -----
% Macrophage Module
%
% Models macrophage recruitment and polarization in tumor compartment
%
% Inputs: model        -- SimBiology model object with four compartments
%         params       -- object containing model parameter Values, Units, and Notes:
%
% Outputs: model -- SimBiology model object with new macrophage module


function model = macrophage_module(model,params,cancer_types,varargin)

% Optional Inputs
in = inputParser;
addParameter(in,'aCD47',1);
% Parse Inputs
parse(in,varargin{:});
antiCD47 = in.Results.aCD47;

% Add Species
Mac_M1  = addspecies(model.Compartment(3),'Mac_M1',0,'InitialAmountUnits','cell');
    set(Mac_M1,'Notes',['Number of M1 macrophage in the tumor compartment']);
Mac_M2  = addspecies(model.Compartment(3),'Mac_M2',0,'InitialAmountUnits','cell');
    set(Mac_M2,'Notes',['Number of M2 macrophage in the tumor compartment']);
IL12  = addspecies(model.Compartment(3),'IL12',0,'InitialAmountUnits','nanomolarity');
    set(IL12,'Notes',['Concentration of IL-12 in tumor']);
IL10  = addspecies(model.Compartment(3),'IL10',0,'InitialAmountUnits','nanomolarity');
    set(IL10,'Notes',['Concentration of IL-10 in tumor']);

% Add Parameters
k_Mac_rec = addparameter(model,'k_Mac_rec',params.k_Mac_rec.Value,'ValueUnits',params.k_Mac_rec.Units, 'Notes', 'Recruitment rate of macrophage into tumor compartment ');
k_Mac_rec.UserData.Source = params.k_Mac_rec.Notes;
    k_Mac_rec.UserData.derivedFrom = params.k_Mac_rec.derivedFrom;
k_Mac_death = addparameter(model,'k_Mac_death',params.k_Mac_death.Value,'ValueUnits',params.k_Mac_death.Units, 'Notes', 'Death rate of macrophages into tumor compartment ');
k_Mac_death.UserData.Source = params.k_Mac_death.Notes;
    k_Mac_death.UserData.derivedFrom = params.k_Mac_death.derivedFrom;
rho_Mac_max = addparameter(model,'rho_Mac_max',params.rho_Mac_max.Value,'ValueUnits',params.rho_Mac_max.Units, 'Notes', 'Macrophage niche density ceiling (finite stromal niche) ');
rho_Mac_max.UserData.Source = params.rho_Mac_max.Notes;
    rho_Mac_max.UserData.derivedFrom = params.rho_Mac_max.derivedFrom;
k_TGFb_Msec = addparameter(model,'k_TGFb_Msec',params.k_TGFb_Msec.Value,'ValueUnits',params.k_TGFb_Msec.Units, 'Notes', 'Secretion rate of TGFb by macrophage in tumor compartment ');
k_TGFb_Msec.UserData.Source = params.k_TGFb_Msec.Notes;
    k_TGFb_Msec.UserData.derivedFrom = params.k_TGFb_Msec.derivedFrom;
k_vas_Msec = addparameter(model,'k_vas_Msec',params.k_vas_Msec.Value,'ValueUnits',params.k_vas_Msec.Units, 'Notes', 'Secretion rate of angiogenic factor by macrophage in tumor compartment ');
k_vas_Msec.UserData.Source = params.k_vas_Msec.Notes;
    k_vas_Msec.UserData.derivedFrom = params.k_vas_Msec.derivedFrom;
k_IL12_sec = addparameter(model,'k_IL12_sec',params.k_IL12_sec.Value,'ValueUnits',params.k_IL12_sec.Units, 'Notes', 'Secretion rate of IL-12 by mature cDC1 in tumor compartment (cDC1 is the IL-12p70-producing DC subtype; cDC2 do not make IL-12. M1-macrophage IL-12 is a separate source via k_IL12_Msec). Audit m2-A-MAC-01.');
k_IL12_sec.UserData.Source = params.k_IL12_sec.Notes;
    k_IL12_sec.UserData.derivedFrom = params.k_IL12_sec.derivedFrom;
k_IL12_Msec = addparameter(model,'k_IL12_Msec',params.k_IL12_Msec.Value,'ValueUnits',params.k_IL12_Msec.Units, 'Notes', 'Secretion rate of IL-12 by macrophage in tumor compartment ');
k_IL12_Msec.UserData.Source = params.k_IL12_Msec.Notes;
    k_IL12_Msec.UserData.derivedFrom = params.k_IL12_Msec.derivedFrom;
k_IL12_deg = addparameter(model,'k_IL12_deg',params.k_IL12_deg.Value,'ValueUnits',params.k_IL12_deg.Units, 'Notes', 'Degradation rate of IL-12 in tumor compartment ');
k_IL12_deg.UserData.Source = params.k_IL12_deg.Notes;
    k_IL12_deg.UserData.derivedFrom = params.k_IL12_deg.derivedFrom;
k_IL10_sec = addparameter(model,'k_IL10_sec',params.k_IL10_sec.Value,'ValueUnits',params.k_IL10_sec.Units, 'Notes', 'Secretion rate of IL-10 by macrophage in tumor compartment ');
k_IL10_sec.UserData.Source = params.k_IL10_sec.Notes;
    k_IL10_sec.UserData.derivedFrom = params.k_IL10_sec.derivedFrom;
p = addparameter(model,'k_IL10_sec_Treg',params.k_IL10_sec_Treg.Value,'ValueUnits',params.k_IL10_sec_Treg.Units, 'Notes', 'Secretion rate of IL-10 by Tregs in tumor compartment');
p.UserData.Source = params.k_IL10_sec_Treg.Notes;
    p.UserData.derivedFrom = params.k_IL10_sec_Treg.derivedFrom;
p = addparameter(model,'k_IL10_sec_MDSC',params.k_IL10_sec_MDSC.Value,'ValueUnits',params.k_IL10_sec_MDSC.Units, 'Notes', 'Secretion rate of IL-10 by MDSCs in tumor compartment');
p.UserData.Source = params.k_IL10_sec_MDSC.Notes;
    p.UserData.derivedFrom = params.k_IL10_sec_MDSC.derivedFrom;
k_IL10_deg = addparameter(model,'k_IL10_deg',params.k_IL10_deg.Value,'ValueUnits',params.k_IL10_deg.Units, 'Notes', 'Degradation rate of IL-10 in tumor compartment ');
k_IL10_deg.UserData.Source = params.k_IL10_deg.Notes;
    k_IL10_deg.UserData.derivedFrom = params.k_IL10_deg.derivedFrom;

k_M2_pol = addparameter(model,'k_M2_pol',params.k_M2_pol.Value,'ValueUnits',params.k_M2_pol.Units, 'Notes', 'Rate of M1 to M2 macrophage polarization ');
k_M2_pol.UserData.Source = params.k_M2_pol.Notes;
    k_M2_pol.UserData.derivedFrom = params.k_M2_pol.derivedFrom;
k_M1_pol = addparameter(model,'k_M1_pol',params.k_M1_pol.Value,'ValueUnits',params.k_M1_pol.Units, 'Notes', 'Rate of M2 to M1 macrophage polarization ');
k_M1_pol.UserData.Source = params.k_M1_pol.Notes;
    k_M1_pol.UserData.derivedFrom = params.k_M1_pol.derivedFrom;
% IL-10 EC50s split per effector context (formerly one IL10_50 used for all three).
% Each Hill is constructed below; priors/anchors are managed per param in pdac_priors.csv
% and calibration_targets/submodel_targets/. See notes/model/pdac_changelog.md (2026-05-23).
IL10_50_M2 = addparameter(model,'IL10_50_M2',params.IL10_50_M2.Value,'ValueUnits',params.IL10_50_M2.Units, 'Notes', 'Half-maximal IL-10 level for M1 to M2 macrophage polarization (innate-myeloid STAT3 axis)');
IL10_50_M2.UserData.Source = params.IL10_50_M2.Notes;
    IL10_50_M2.UserData.derivedFrom = params.IL10_50_M2.derivedFrom;
IL10_50_APC = addparameter(model,'IL10_50_APC',params.IL10_50_APC.Value,'ValueUnits',params.IL10_50_APC.Units, 'Notes', 'Half-maximal IL-10 level for DC maturation suppression (cDC1/cDC2)');
IL10_50_APC.UserData.Source = params.IL10_50_APC.Notes;
    IL10_50_APC.UserData.derivedFrom = params.IL10_50_APC.derivedFrom;
IL10_50_Treg = addparameter(model,'IL10_50_Treg',params.IL10_50_Treg.Value,'ValueUnits',params.IL10_50_Treg.Units, 'Notes', 'Half-maximal IL-10 level for amplifying Treg-mediated CD8 exhaustion');
IL10_50_Treg.UserData.Source = params.IL10_50_Treg.Notes;
    IL10_50_Treg.UserData.derivedFrom = params.IL10_50_Treg.derivedFrom;
IL12_50 = addparameter(model,'IL12_50',params.IL12_50.Value,'ValueUnits',params.IL12_50.Units, 'Notes', 'Half-maximal IL-12 level for M2 to M1 macrophage polarization ');
IL12_50.UserData.Source = params.IL12_50.Notes;
    IL12_50.UserData.derivedFrom = params.IL12_50.derivedFrom;
k_IFNg_response = addparameter(model,'k_IFNg_response',params.k_IFNg_response.Value,'ValueUnits',params.k_IFNg_response.Units, 'Notes', 'Linear slope of IFNg-driven M2 to M1 polarization in the sub-saturating regime (replaces IFNg_50 Hill)');
k_IFNg_response.UserData.Source = params.k_IFNg_response.Notes;
    k_IFNg_response.UserData.derivedFrom = params.k_IFNg_response.derivedFrom;

k_M1_phago = addparameter(model,'k_M1_phago',params.k_M1_phago.Value,'ValueUnits',params.k_M1_phago.Units, 'Notes', 'Rate of M1 macrophage-mediated killing of cancer cell ');
k_M1_phago.UserData.Source = params.k_M1_phago.Notes;
    k_M1_phago.UserData.derivedFrom = params.k_M1_phago.derivedFrom;

vol_Mcell = addparameter(model,'vol_Mcell',params.vol_Mcell.Value,'ValueUnits',params.vol_Mcell.Units, 'Notes', 'Volume of a single macrophage cell ');
vol_Mcell.UserData.Source = params.vol_Mcell.Notes;
    vol_Mcell.UserData.derivedFrom = params.vol_Mcell.derivedFrom;

first_call = true;
try
    % CCL2 in tumor
    CCL2 = addspecies(model.Compartment(3),'CCL2',0,'InitialAmountUnits','nanomolarity', 'Notes', 'Concentration of CCL2 in the tumor compartment');
    % CCL2 Parameters
    p = addparameter(model,'k_CCL2_sec',params.k_CCL2_sec.Value,'ValueUnits',params.k_CCL2_sec.Units, 'Notes', 'rate of CCL2 secretion ');
    p.UserData.Source = params.k_CCL2_sec.Notes;
        p.UserData.derivedFrom = params.k_CCL2_sec.derivedFrom;
    p = addparameter(model,'k_CCL2_deg',params.k_CCL2_deg.Value,'ValueUnits',params.k_CCL2_deg.Units, 'Notes', 'rate of CCL2 degradation ');
    p.UserData.Source = params.k_CCL2_deg.Notes;
        p.UserData.derivedFrom = params.k_CCL2_deg.derivedFrom;
    p = addparameter(model,'CCL2_50',params.CCL2_50.Value,'ValueUnits',params.CCL2_50.Units, 'Notes', 'Half-maximal CCL2 level of MDSC recruitment ');
    p.UserData.Source = params.CCL2_50.Notes;
        p.UserData.derivedFrom = params.CCL2_50.derivedFrom;
    % CCL2 secretion by cancer cells (rate ∝ C_total; MDSC contribution not modeled).
    % NOTE: this whole try-block is a FALLBACK — it only runs if the CCL2 species does
    % not already exist. In the assembled PDAC model MDSC_module runs first (script
    % line 90 vs macrophage line 93) and creates CCL2 + this same reaction, so this
    % copy is skipped (addspecies throws -> catch). Annotation kept in sync with the
    % live MDSC_module reaction (audit consensus: "CCL2 cancer-only despite MDSC+cancer
    % annotation" — the live reaction was already correct; this was the stale dupe).
    reaction = addreaction(model,'null -> V_T.CCL2');
        set(reaction,'ReactionRate','k_CCL2_sec*C_total');
        set(reaction,'Notes','CCL2 secretion by cancer cells (C_total); MDSC contribution not modeled');
    % CCL2 Degradation
    reaction = addreaction(model,'V_T.CCL2 -> null');
        set(reaction,'ReactionRate','k_CCL2_deg*V_T.CCL2');
        set(reaction,'Notes','CCL2 degradation');
catch
    first_call = false;
end

if ~isempty(sbioselect(model, 'Name', 'VEGF'))
    % Secretion of angiogenic factor
    reaction = addreaction(model,'null -> V_T.VEGF');
        set(reaction,'ReactionRate','k_vas_Msec*V_T.Mac_M2');
        set(reaction,'Notes','Secretion of angiogenic factor by macrophage in tumor');
end

% Add Reactions
% Recruitment of monocyte-derived macrophages from blood (CCL2/CCR2 axis,
% vascular-access gated H_vasc). Monocytes extravasate and seed the tumor as
% M1-like (classically-activated) macrophages; the M2-like TAM pool is built
% downstream by in-tissue M1->M2 polarization (k_M2_pol*phi_M2_skew, below).
% The earlier formulation also split monocytes M1/M2 AT ENTRY by phi_M2_skew --
% the SAME averaged Hill that drives polarization -- so the M2 drive was applied
% twice and front-loaded the M2/M1 ratio (v26 d21 trace: 11.5 vs obs ~1.4).
% Direct monocyte->M2 differentiation in a suppressive milieu (Movahedi 2010
% PMID 20424128, Franklin 2014 PMID 24812208) is retained as fast POST-ENTRY
% polarization rather than a separate entry channel, so phi_M2_skew governs the
% split through one pathway. Recruitment is gated by a density-dependent niche
% carrying cap (1 - M_total/(rho_Mac_max*V_T)): TAMs saturate a finite stromal
% niche rather than accumulating unboundedly (v26 total TAM ~3.2x high, no cap).
% Total TAM still tends to R/k_Mac_death at the ceiling, preserving the Ren-2017
% pan-macrophage k_Mac_rec anchor. See
% notes/calibration/d21_composition_tension_diagnosis.md (macrophage trace+toy).
reaction = addreaction(model,'null -> V_T.Mac_M1');
    set(reaction,'ReactionRate','k_Mac_rec*V_T*(V_T.CCL2/(V_T.CCL2 + CCL2_50))*H_vasc*(1 - (V_T.Mac_M1 + V_T.Mac_M2)/(rho_Mac_max*V_T + cell))');
    set(reaction,'Notes','Recruitment of CCL2-attracted monocytes seeding as M1 (vascular-access gated H_vasc; density-capped at the rho_Mac_max niche ceiling). M2-like TAMs form downstream via M1->M2 polarization.');
% Macrophage death upon tumor eradication
reaction = addreaction(model,'V_T.Mac_M1 -> null');
    set(reaction,'ReactionRate','k_cell_clear*V_T.Mac_M1*(K_C2_recruit/(C_total^2 + K_C2_recruit))');
    set(reaction,'Notes','Macrophage death upon tumor eradication');
reaction = addreaction(model,'V_T.Mac_M2 -> null');
    set(reaction,'ReactionRate','k_cell_clear*V_T.Mac_M2*(K_C2_recruit/(C_total^2 + K_C2_recruit))');
    set(reaction,'Notes','Macrophage death upon tumor eradication');

% Death of macrophage
reaction = addreaction(model,'V_T.Mac_M1 -> null');
    set(reaction,'ReactionRate','k_Mac_death*V_T.Mac_M1');
    set(reaction,'Notes','Death of macrophage in tumor');
reaction = addreaction(model,'V_T.Mac_M2 -> null');
    set(reaction,'ReactionRate','k_Mac_death*V_T.Mac_M2');
    set(reaction,'Notes','Death of macrophage in tumor');

% Secretion of IL-12 by mAPC in the tumor
reaction = addreaction(model,'null -> V_T.IL12');
    set(reaction,'ReactionRate','k_IL12_sec*V_T.mcDC1');
    set(reaction,'Notes','Secretion of IL-12 by mature cDC1 in the tumor');
% Secretion of IL-12 by M1 macrophage
reaction = addreaction(model,'null -> V_T.IL12');
    set(reaction,'ReactionRate','k_IL12_Msec*V_T.Mac_M1');
    set(reaction,'Notes','Secretion of IL-12 by macrophage in tumor');
% Degradation of IL-12
reaction = addreaction(model,'V_T.IL12 -> null');
    set(reaction,'ReactionRate','k_IL12_deg*V_T.IL12');
    set(reaction,'Notes','Degradation of IL-12 in tumor');
% Secretion of TGFb by M2 macrophages (bioactive fraction of total Matsuo
% 2000 rate; see cytokine_tcell_module notes on f_active_TGFb semantics).
reaction = addreaction(model,'null -> V_T.TGFb');
    set(reaction,'ReactionRate','f_active_TGFb*k_TGFb_Msec*V_T.Mac_M2');
    set(reaction,'Notes','Bioactive TGFb secretion by M2 macrophages (scaled by f_active_TGFb).');

% Secretion of IL-10 by M2 macrophages
reaction = addreaction(model,'null -> V_T.IL10');
    set(reaction,'ReactionRate','k_IL10_sec*V_T.Mac_M2');
    set(reaction,'Notes','Secretion of IL-10 by macrophage in tumor');

% Arginase-I secretion by M2 TAMs (mechanism #7, cA-M3): the DIRECT M2->CD8
% suppression edge. M2/alternatively-activated TAMs are Arg1-high (the defining
% M2 metabolic program), so they feed the SAME V_T.ArgI pool created in
% MDSC_module (which runs before this module). The existing arginase chain then
% carries the M2 contribution to the killing rate with no new gate or EC50:
% H_ArgI_Teff = V_T.ArgI/(ArgI_50_Teff+V_T.ArgI) -> H_MDSC = 1-(1-H_NO)*(1-H_ArgI_Teff)
% -> (1-H_MDSC) on k_C_Tcell_eff (and NK killing). Before this, M2 suppressed CD8
% only INDIRECTLY via TGFb (line 187) and IL-10 (line 192). Per-cell arginase rate
% reused from MDSCs (k_ArgI_sec, Rodriguez PMID 19201693) -- both are Arg1-high
% myeloid cells and the aggregate V_T.ArgI is unidentifiable by source. NO is NOT
% added here: iNOS/NO is the M1 (classically-activated) product, not M2.
reaction = addreaction(model,'null -> V_T.ArgI');
    set(reaction,'ReactionRate','k_ArgI_sec*V_T.Mac_M2');
    set(reaction,'Notes','Arginase-I secretion by M2 TAMs (direct CD8 suppression via the shared V_T.ArgI pool; mechanism #7 cA-M3). Per-cell rate reused from MDSC k_ArgI_sec.');

% Secretion of IL-10 by Tregs (Pan 2025 Front Immunol DOI:10.3389/fimmu.2025.1582305
% identifies Tregs as IL-10 producers in PDAC TME; canonical Treg immunosuppression
% mechanism). Distributing IL-10 across multiple producers decouples [IL-10] from
% being a direct proxy for [M2] — addresses PDAC_IL10 ↔ m2tam joint-reach failure.
reaction = addreaction(model,'null -> V_T.IL10');
    set(reaction,'ReactionRate','k_IL10_sec_Treg*V_T.Treg');
    set(reaction,'Notes','IL-10 secretion by Tregs (Pan 2025 DOI:10.3389/fimmu.2025.1582305)');

% Secretion of IL-10 by MDSCs (Pan 2025: "MDSCs secrete IL-10 and TGF-β to drive
% Treg differentiation"). Co-secreted with TGFβ as part of the MDSC suppression
% program; provides a second cancer-mass-coupled IL-10 source.
reaction = addreaction(model,'null -> V_T.IL10');
    set(reaction,'ReactionRate','k_IL10_sec_MDSC*V_T.MDSC');
    set(reaction,'Notes','IL-10 secretion by MDSCs (Pan 2025 DOI:10.3389/fimmu.2025.1582305)');

% Degradation of IL-10
reaction = addreaction(model,'V_T.IL10 -> null');
    set(reaction,'ReactionRate','k_IL10_deg*V_T.IL10');
    set(reaction,'Notes','Degradation of IL-10 in tumor');

% M1 to M2 polarization (driven by TGF-β, IL-10, and IL-6 via phi_M2_skew)
% phi_M2_skew is the averaged M2-skewing milieu drive
%   (H_TGFb_M2pol + H_IL10_M2 + H_IL6_M2)/3   [TGFb Hill inlined via TGFb_50_M2pol]
% (declared with the Hill rules below). Averaged Hill logic replaces the earlier
% OR-gate 1 - (1-H_TGFb)(1-H_IL10)(1-H_IL6_M2), which numerically saturates to 1.0
% as soon as any two of the three Hills sit near their EC50 plateau — producing a
% "constitutively-maximal" polarization rate in PDAC where TGFb, IL-10, and IL-6 are
% all chronically above their bioactive EC50s. Averaging preserves the monotone
% structure (-> 1 on saturation, -> 0 when all axes absent), lets each axis contribute
% a 1/3 fractional lever, and matches the multi-subtype biology where IL-10, TGFb, and
% IL-6 drive distinct M2 programs that sum rather than short-circuit. The SAME
% phi_M2_skew also sets the direct monocyte->M2 recruitment fraction above, so the
% entry-fate split and the polarization drive are locked to one expression.
reaction = addreaction(model,'V_T.Mac_M1 -> V_T.Mac_M2');
    set(reaction,'ReactionRate','k_M2_pol*V_T.Mac_M1*phi_M2_skew');
    set(reaction,'Notes','M1 to M2 macrophage polarization (averaged Hill drive phi_M2_skew over TGFb, IL-10, IL-6 — max rate at k_M2_pol when all three are saturated).');
% M2 to M1 polarization (driven by IL-12 and IFN-γ)
% Uses "OR" logic: either cytokine can drive polarization, combined effect ≤ 1
% IL-12 is modeled as a saturating Hill (IL12_50 is in the tissue operating range).
% IFN-γ is modeled as a LINEAR term k_IFNg_response * IFNg. Rationale: individual
% macrophages respond to IFNg with a ~1-nM single-cell Hill EC50, but IFNg signaling
% is spatially confined to ~30-40 um around producing TILs (Centofanti 2023 PMID
% 37603742). Since V_T.IFNg and V_T.Mac_M2 are both well-mixed compartments here, the
% population-level polarization drive tracks the fraction of macrophages within a TIL
% signaling zone, which scales linearly with bulk IFNg (not with the single-cell Hill).
% k_IFNg_response is therefore a spatial-coverage slope, not a receptor EC50.
% max(0, ...) clamps the (1 - linear) factor at 0 to avoid negative contributions at
% pathological high bulk IFNg (reaction saturates at k_M1_pol, matching the old Hill OR).
reaction = addreaction(model,'V_T.Mac_M2 -> V_T.Mac_M1');
    set(reaction,'ReactionRate','k_M1_pol*V_T.Mac_M2*(1 - (1-V_T.IL12/(V_T.IL12+IL12_50))*max(0, 1 - k_IFNg_response*V_T.IFNg))');
    set(reaction,'Notes','M2 to M1 macrophage polarization in tumor (IL-12 Hill + IFNg linear sub-saturating - OR logic, max rate capped at k_M1_pol)');

model = phagocytosis_module(model,params,'aCD47',antiCD47);

IL10_50_phago = addparameter(model,'IL10_50_phago',params.IL10_50_phago.Value,'ValueUnits',params.IL10_50_phago.Units, 'Notes', 'Half-maximal IL-10 level for phagocytosis by macrophage ');
IL10_50_phago.UserData.Source = params.IL10_50_phago.Notes;
    IL10_50_phago.UserData.derivedFrom = params.IL10_50_phago.derivedFrom;
K_M1_phago = addparameter(model,'K_M1_phago',params.K_M1_phago.Value,'ValueUnits',params.K_M1_phago.Units, 'Notes', 'Association coefficient for macrophage and cancer cell ');
K_M1_phago.UserData.Source = params.K_M1_phago.Notes;
    K_M1_phago.UserData.derivedFrom = params.K_M1_phago.derivedFrom;

M_total = addparameter(model,'M_total',0,'ValueUnits','cell','ConstantValue',false, 'Notes', 'Total number of macrophages ');
% IL-10 Hills split per effector context (see IL10_50_M2/APC/Treg above).
% (M1->M2 IL-10 drive is inlined in the polarization reaction rate, not via a named Hill.)
H_IL10_APC = addparameter(model,'H_IL10_APC',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill: IL-10 suppression of DC maturation (cDC1/cDC2)');
H_IL10_Treg = addparameter(model,'H_IL10_Treg',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill: IL-10 amplification of Treg-mediated CD8 exhaustion');
H_IL10_phago = addparameter(model,'H_IL10_phago',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for IL10-mediated inhibition on phagocytosis ');
H_IL12 = addparameter(model,'H_IL12',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for IL12 ');

% IL-6-mediated enhancement of M2 polarization (PDAC-specific)
% Create Hill function (will be 0 unless rule is added by fibroblast module)
H_IL6_M2 = addparameter(model,'H_IL6_M2',0,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for IL-6 promotion of M2 macrophage polarization');
% Rule will be added by fibroblast_module_enhanced if IL-6 exists

% Averaged M2-skewing milieu drive, shared by (i) the direct monocyte->M2
% recruitment split and (ii) the M1->M2 polarization reaction so the two can
% never drift apart. Bounded 0 (no M2 drive) -> 1 (TGFb/IL-10/IL-6 all saturated).
phi_M2_skew = addparameter(model,'phi_M2_skew',0,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Averaged M2-polarizing milieu drive (TGFb/IL-10/IL-6); sets both the fraction of recruited monocytes differentiating directly to M2 and the M1->M2 polarization drive');

addrule(model,'M_total = V_T.Mac_M1+V_T.Mac_M2','repeatedAssignment');
addrule(model,'H_IL10_APC = V_T.IL10/(IL10_50_APC+V_T.IL10)','repeatedAssignment');
addrule(model,'H_IL10_Treg = V_T.IL10/(IL10_50_Treg+V_T.IL10)','repeatedAssignment');
addrule(model,'H_IL10_phago = V_T.IL10/(IL10_50_phago+V_T.IL10)','repeatedAssignment');
addrule(model,'H_IL12 = V_T.IL12/(IL12_50+V_T.IL12)','repeatedAssignment');
addrule(model,'phi_M2_skew = (V_T.TGFb/(V_T.TGFb+TGFb_50_M2pol) + V_T.IL10/(V_T.IL10+IL10_50_M2) + H_IL6_M2)/3','repeatedAssignment');

% Get Model Rules for Updating
model_rules = get(model,'Rules');

% Update tumor Volume (Rule 1)
volume_rule = model_rules(1);
rule = get(volume_rule,'Rule');
set(volume_rule,'Rule',[rule '+M_total*vol_Mcell/Ve_T']); % 4990 µm^3/cell

% Update Cancer Killing by Macrophage
if (exist('cancer_types','var'))
    for i = 1:length(cancer_types)
        reaction = addreaction(model, ['V_T.' cancer_types{i} ' -> V_T.C_x']);
            % set(reaction,'ReactionRate',['k_M1_phago*V_T.' cancer_types{i} '*V_T.Mac_M1/(V_T.Mac_M1+K_M1_phago*V_T.' cancer_types{i} '+cell)*(1-H_Mac_C)*(1-H_IL10_phago)']);
            set(reaction,'ReactionRate',['k_M1_phago*V_T.' cancer_types{i} '*V_T.Mac_M1/(V_T.Mac_M1+K_M1_phago*C_total+cell)*(1-H_Mac_C)*(1-H_IL10_phago)']);
            set(reaction,'Notes','M1 macrophage-mediated killing of cancer cell');
        % Update antigen release rate (Rule 5)
        rule = get(model_rules(5),'Rule');
           % set(model_rules(5),'Rule',[rule,'+k_M1_phago*V_T.' cancer_types{i} '*V_T.Mac_M1/(V_T.Mac_M1+K_M1_phago*V_T.' cancer_types{i} '+cell)*(1-H_Mac_C)*(1-H_IL10_phago)']);
            set(model_rules(5),'Rule',[rule,'+k_M1_phago*V_T.' cancer_types{i} '*V_T.Mac_M1/(V_T.Mac_M1+K_M1_phago*C_total+cell)*(1-H_Mac_C)*(1-H_IL10_phago)']);
    end
end

% IL-10 gating of the Treg-mediated CD8 exhaustion increment.
% This multiplicative '*H_IL10_Treg' makes the Treg-driven CD8->CD8_pex term
% (k_Treg_CD8_exh*CD8*Tregs_/(...), created in Teff_module.m) cytokine-dependent.
% NOTE (2026-06-17): the Tpex keystone retargeted the four exhaustion routes from
% '-> V_T.CD8_exh' to the gateway '-> V_T.CD8_pex'. The string match below must
% track that target or the *H_IL10_Treg gate silently drops off (it did, between
% commits f843bf6 and this fix). Guarded by the k_Treg_CD8_exh rate-string so only
% the Treg route is gated, not the other three pex-gateway routes.
% The mechanism-audit consensus flagged this as a "required gate that should be an
% additive amplifier" (the #4 ArgI-sibling concern). ADJUDICATED FALSE-POSITIVE
% (2026-06-04, kept multiplicative on purpose) for two reasons:
%   (1) This is one of FIVE CD8->CD8_exh routes in Teff_module.m (234-253); the
%       other four (chronic-antigen k_CD8_basal_exh, antigen-clearance k_cell_clear,
%       cancer PD-1 k_C_CD8_exh, ECM stiffness k_stiff_CD8_exh) are IL-10-INDEPENDENT.
%       So the model does NOT make CD8 exhaustion IL-10-dependent overall -- only the
%       Treg-specific increment. The large IL-10-independent floor lives in those four.
%   (2) k_Treg_CD8_exh is submodel-anchored to Sawant 2019 Fig 3d, where the forward
%       model defines it as the increment at SATURATING IL-10/IL-35 (WT, H_IL10_Treg->1).
%       The Treg-specific IL-10/IL-35 double-KO arm collapses CD8 exhaustion 52.6%->0.1%
%       (~basal) WHILE CTLA-4 / IL-2-deprivation / contact machinery remain intact ->
%       it directly measures the IL-10-independent Treg exhaustion floor as ~0. An
%       additive (a + (1-a)*H_IL10_Treg) form would just recover a~0, i.e. this gate.
% Contrast with #4 (MDSC_module ArgI): there the anchor (Davidson, arginase-FREE)
% CONTRADICTED the gate -> real bug, made additive. Here the anchor VALIDATES it.
% Residual simplification (not a sign error): the model has no IL-35 species, so
% H_IL10_Treg is a lumped IL-10/IL-35 Treg-cytokine proxy; IL10_50_Treg's EC50 is
% IL-10-specific (Gorby 2020) while the requirement is anchored to the joint KO.
for i = 1:length(model.reaction)
    if strcmp(model.reaction(i).reaction, 'V_T.CD8 -> V_T.CD8_pex') && ~isempty(strfind(model.reaction(i).ReactionRate, 'k_Treg_CD8_exh'))
        model.reaction(i).ReactionRate = [model.reaction(i).ReactionRate, '*H_IL10_Treg'];
    end
end


----- FILE: core/modules/phagocytosis_module.m (181 lines) -----
% Phagocytosis Module
%
% Sub-module used by macrophage module
%
% Inputs: model        -- simbio model object with four compartments
%         params       -- object containing model parameter Values, Units, and Notes
%
% Outputs: model -- simbio model object with new phagocytosis module


function model = phagocytosis_module(model,params,varargin)

% Optional Inputs
in = inputParser;
addParameter(in,'aCD47',1);
% Parse Inputs
parse(in,varargin{:});
antiCD47 = in.Results.aCD47;

compDrug = model.Compartment(3);
gamma = 'gamma_T';

% Add the synapse compartment
comp = addcompartment(model,'syn_M_C',params.A_syn.Value,'CapacityUnits',params.A_syn.Units);
    set(comp,'Notes','synapse compartment between macrophage and cancer cell');
    comp.UserData.Source = params.A_syn.Notes;
    comp.UserData.derivedFrom = params.A_syn.derivedFrom;

if (antiCD47)
% Add kon Values
kon = addparameter(model,'kd_CD47_aCD47',params.kd_CD47_aCD47.Value,'ValueUnits',params.kd_CD47_aCD47.Units, 'Notes', 'Kd of CD47-aCD47 binding ');
kon.UserData.Source = params.kd_CD47_aCD47.Notes;
    kon.UserData.derivedFrom = params.kd_CD47_aCD47.derivedFrom;
% Add koff Values
koff = addparameter(model,'koff_CD47_aCD47',params.koff_CD47_aCD47.Value,'ValueUnits',params.koff_CD47_aCD47.Units, 'Notes', 'koff of CD47-aCD47 binding ');
koff.UserData.Source = params.koff_CD47_aCD47.Notes;
    koff.UserData.derivedFrom = params.koff_CD47_aCD47.derivedFrom;
% Bivalent anibody parameters
chi = addparameter(model,'Chi_CD47_aCD47' ,params.Chi_CD47_aCD47.Value ,'ValueUnits',params.Chi_CD47_aCD47.Units, 'Notes', 'Antibody cross-arm binding efficiency that also includes the conversion of kon from 3D to 2D ');
chi.UserData.Source = params.Chi_CD47_aCD47.Notes;
    chi.UserData.derivedFrom = params.Chi_CD47_aCD47.derivedFrom;

% Add Species
x = addspecies(comp,'CD47_aCD47',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration CD47-aCD47 complex in synapse');
x = addspecies(comp,'CD47_aCD47_CD47',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration CD47-aCD47-CD47 complex in synapse');

% Pharmacokinetics of a CD47 Ab
params_aCD47 = pk_parameters('aCD47');
model = pk_module(model,'aCD47',params_aCD47);
end

% Add kon Values
kon = addparameter(model,'kon_CD47_SIRPa',params.kon_CD47_SIRPa.Value,'ValueUnits',params.kon_CD47_SIRPa.Units, 'Notes', 'kon of CD47-SIRPa binding ');
kon.UserData.Source = params.kon_CD47_SIRPa.Notes;
    kon.UserData.derivedFrom = params.kon_CD47_SIRPa.derivedFrom;
% Add koff Values
koff = addparameter(model,'koff_CD47_SIRPa',params.koff_CD47_SIRPa.Value,'ValueUnits',params.koff_CD47_SIRPa.Units, 'Notes', 'koff of CD47-SIRPa binding ');
koff.UserData.Source = params.koff_CD47_SIRPa.Notes;
    koff.UserData.derivedFrom = params.koff_CD47_SIRPa.derivedFrom;
% SIRPa-related Hill parameters
p = addparameter(model,'SIRPa_50',params.SIRPa_50.Value,'ValueUnits',params.SIRPa_50.Units, 'Notes', 'SIRPa occupancy for half-maximal CD47/SIRPa inhibition on phagocytosis of cancer cells by macrophages ');
p.UserData.Source = params.SIRPa_50.Notes;
    p.UserData.derivedFrom = params.SIRPa_50.derivedFrom;
p = addparameter(model,'n_SIRPa',params.n_SIRPa.Value,'ValueUnits',params.n_SIRPa.Units, 'Notes', 'Hill coefficient for CD47/SIRPa inhibition on phagocytosis of cancer cells by macrophages ');
p.UserData.Source = params.n_SIRPa.Notes;
    p.UserData.derivedFrom = params.n_SIRPa.derivedFrom;
% Define Hill function for phagocytosis
p = addparameter(model,'H_Mac_C',0,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for overall checkpoint inhibition on phagocytosis of cancer cell by macrophage ');
p = addparameter(model,'H_PD1_M',0,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for PD1-mediated inhibition on phagocytosis of cancer cell by macrophage ');
p = addparameter(model,'H_SIRPa',0,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for SIRPa-mediated inhibition on phagocytosis of cancer cell by macrophage ');

p = addparameter(model,'C_CD47',params.C_CD47.Value,'ValueUnits',params.C_CD47.Units, 'Notes', 'CD47 expression on cancer cells ');
p.UserData.Source = params.C_CD47.Notes;
    p.UserData.derivedFrom = params.C_CD47.derivedFrom;
p = addparameter(model,'M_PD1_total',params.M_PD1.Value,'ValueUnits',params.M_PD1.Units, 'Notes', 'PD-1 expression on macrophages ');
p.UserData.Source = params.M_PD1.Notes;
    p.UserData.derivedFrom = params.M_PD1.derivedFrom;
p = addparameter(model,'M_SIRPa',params.M_SIRPa.Value,'ValueUnits',params.M_SIRPa.Units, 'Notes', 'SIRPa expression on macrophages ');
p.UserData.Source = params.M_SIRPa.Notes;
    p.UserData.derivedFrom = params.M_SIRPa.derivedFrom;

% Add Species
x = addspecies(comp,'CD47',600,'InitialAmountUnits','molecule/micrometer^2'); % https://doi.org/10.1101/752311, 'Notes', 'concentration of CD47 on cancer cell in the synapse'
x = addspecies(comp,'SIRPa',100,'InitialAmountUnits','molecule/micrometer^2'); % 16291597, 'Notes', 'concentration of SIRPa on macrophage in the synapse'
x = addspecies(comp,'CD47_SIRPa',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration CD47-SIRPa complex in synapse');

x = addspecies(comp,'PDL1_total',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of bound and unbound PDL1 molecules ');
x = addspecies(comp,'PDL2_total',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of bound and unbound PDL2 molecules ');
x = addspecies(comp,'PD1_PDL1',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PD1-PDL1 complex');
x = addspecies(comp,'PD1_PDL2',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PD1-PDL2 complex');
x = addspecies(comp,'PD1',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PD1 in synapse');
x = addspecies(comp,'PDL1',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PDL1 in synapse');
x = addspecies(comp,'PDL2',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PDL2 in synapse');
x = addspecies(comp,'PD1_aPD1',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PD1-aPD1 complex');
x = addspecies(comp,'PD1_aPD1_PD1',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PD1-aPD1-PD1 complex');
x = addspecies(comp,'PDL1_aPDL1',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PDL1-aPDL1 complex');
x = addspecies(comp,'PDL1_aPDL1_PDL1',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PDL1-aPDL1-PDL1 complex');
x = addspecies(comp,'PDL1_CD80',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PDL1-CD80 complex');
x = addspecies(comp,'CD80',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CD80 in synapse');
x = addspecies(comp,'CD80m',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CD80 monomer in synapse');

p = addparameter(model,'A_Mcell' ,params.A_Mcell.Value ,'ValueUnits',params.A_Mcell.Units, 'Notes', 'Surface area of the macrophage ');
p.UserData.Source = params.A_Mcell.Notes;
    p.UserData.derivedFrom = params.A_Mcell.derivedFrom;
Cname = 'C1';
% Initial Conditions
addrule(model,[comp.Name,'.PD1 = M_PD1_total /A_Mcell' ] ,'initialAssignment');
addrule(model,[comp.Name,'.SIRPa = M_SIRPa'] ,'initialAssignment');

addrule(model,[comp.Name,'.CD80 = ',Cname,'_CD80_total/A_cell'] ,'initialAssignment');
addrule(model,[comp.Name,'.PDL1 = ',Cname,'_PDL1_base /A_cell'] ,'initialAssignment');
addrule(model,[comp.Name,'.PDL2 = ',Cname,'_PDL1_base*r_PDL2',Cname,' /A_cell'] ,'initialAssignment');
addrule(model,[comp.Name,'.PDL1_total = ',comp.Name,'.PDL1+',comp.Name,'.PD1_PDL1+',comp.Name,'.PDL1_aPDL1+2*',...
                                          comp.Name,'.PDL1_aPDL1_PDL1+',comp.Name,'.PDL1_CD80'] ,'repeatedAssignment');
addrule(model,[comp.Name,'.PDL2_total = ',comp.Name,'.PD1_PDL2+',comp.Name,'.PDL2'] ,'repeatedAssignment');
addrule(model,[comp.Name,'.CD47 = C_CD47'] ,'initialAssignment');

% PDL1 Secretion
R = addreaction(model,['null -> ',comp.Name,'.PDL1']);
    set (R, 'ReactionRate', ['k_out_PDL1*V_T.IFNg/(V_T.IFNg+IFNg_50_ind)*(1-',...
    comp.Name,'.PDL1_total/(',Cname,'_PDL1_base*r_PDL1_IFNg/A_cell))']);
    set (R, 'Notes'       , 'Translocation of PDL1 between cell surface and cytoplasm');
R = addreaction(model,['null -> ',comp.Name,'.PDL2']);
    set (R, 'ReactionRate', ['k_out_PDL1*r_PDL2',Cname,'*V_T.IFNg/(V_T.IFNg+IFNg_50_ind)*(1-',...
    comp.Name,'.PDL2_total/(',Cname,'_PDL1_base*r_PDL1_IFNg/A_cell*r_PDL2',Cname,'))']);
    set (R, 'Notes'       , 'Translocation of PDL2 between cell surface and cytoplasm');
R = addreaction(model,['null -> ' comp.Name,'.PDL1']);
    set (R, 'ReactionRate', ['k_in_PDL1*(',Cname,'_PDL1_base/A_cell-',comp.Name,'.PDL1_total)']);
    set (R, 'Notes'       , 'Translocation of PDL1 between cell surface and cytoplasm');
R = addreaction(model,['null -> ' comp.Name,'.PDL2']);
    set (R, 'ReactionRate', ['k_in_PDL1*(',Cname,'_PDL1_base/A_cell*r_PDL2',Cname,'-',comp.Name,'.PDL2_total)']);
    set (R, 'Notes'       , 'Translocation of PDL2 between cell surface and cytoplasm');

% Binding b/t CD47 and SIRPa in the synapse of cancell cell and macrophage in trans
R = addreaction(model,[comp.Name,'.CD47 + ',comp.Name,'.SIRPa <-> ',comp.Name,'.CD47_SIRPa']);
    set (R, 'ReactionRate', ['kon_CD47_SIRPa*(',comp.Name,'.CD47)*(',comp.Name,'.SIRPa)  -  koff_CD47_SIRPa*',comp.Name,'.CD47_SIRPa']);
    set (R, 'Notes'       , 'binding and unbinding of CD47-SIRPa in synapse');

% Dynamics of PD1/PDL1/PDL2/aPD1/aPDL1
R = addreaction(model,[comp.Name,'.PD1 + ',comp.Name,'.PDL1 <-> ',comp.Name,'.PD1_PDL1']);
    set (R, 'ReactionRate', ['kon_PD1_PDL1*(',comp.Name,'.PD1)*(',comp.Name,'.PDL1)  -  koff_PD1_PDL1*',comp.Name,'.PD1_PDL1']);
    set (R, 'Notes'       , 'binding and unbinding of PD1 PDL1 in synapse');
R = addreaction(model,[comp.Name,'.PD1 + ',comp.Name,'.PDL2 <-> ',comp.Name,'.PD1_PDL2']);
    set (R, 'ReactionRate', ['kon_PD1_PDL2*(',comp.Name,'.PD1)*(',comp.Name,'.PDL2)  -  koff_PD1_PDL2*',comp.Name,'.PD1_PDL2']);
    set (R, 'Notes'       , 'binding and unbinding of PD1 PDL2 in synapse');
R = addreaction(model,[comp.Name,'.PD1 <-> ',comp.Name,'.PD1_aPD1']);
    set (R, 'ReactionRate', ['2*kon_PD1_aPD1*(',comp.Name,'.PD1 * ',compDrug.Name,'.aPD1/',gamma,'_aPD1) -  koff_PD1_aPD1*',comp.Name,'.PD1_aPD1']);
    set (R, 'Notes'       , ['binding and unbinding of PD1 to aPD1 on macrophage surface in synapse']);
R = addreaction(model,[comp.Name,'.PD1_aPD1 + ',comp.Name,'.PD1 <-> ',comp.Name,'.PD1_aPD1_PD1']);
    set (R, 'ReactionRate', ['Chi_PD1_aPD1*kon_PD1_aPD1*(',comp.Name,'.PD1 * ',comp.Name,'.PD1_aPD1) -  2*koff_PD1_aPD1*',comp.Name,'.PD1_aPD1_PD1']);
    set (R, 'Notes'       , ['binding and unbinding of PD1 to PD1-aPD1 on macrophage surface in synapse']);
R = addreaction(model,[comp.Name,'.PDL1 <-> ',comp.Name,'.PDL1_aPDL1']);
    set (R, 'ReactionRate', ['2*kon_PDL1_aPDL1*(',comp.Name,'.PDL1 * ',compDrug.Name,'.aPDL1/',gamma,'_aPDL1) -  koff_PDL1_aPDL1*',comp.Name,'.PDL1_aPDL1']);
    set (R, 'Notes'       , ['binding and unbinding of PDL1 to aPDL1 on ',Cname,' surface in synapse']);
R = addreaction(model,[comp.Name,'.PDL1_aPDL1 + ',comp.Name,'.PDL1 <-> ',comp.Name,'.PDL1_aPDL1_PDL1']);
    set (R, 'ReactionRate', ['Chi_PDL1_aPDL1*kon_PDL1_aPDL1*(',comp.Name,'.PDL1 * ',comp.Name,'.PDL1_aPDL1) -  2*koff_PDL1_aPDL1*',comp.Name,'.PDL1_aPDL1_PDL1']);
    set (R, 'Notes'       , ['binding and unbinding of PDL1 to PDL1-aPDL1 on cancer cell surface in synapse']);

% CD80 dimer dissociation
R = addreaction(model,[comp.Name,'.CD80m + ',comp.Name,'.CD80m <-> ',comp.Name,'.CD80']);
    set (R, 'ReactionRate', ['kon_CD80_CD80*(',comp.Name,'.CD80m)*(',comp.Name,'.CD80m) - koff_CD80_CD80*',comp.Name,'.CD80']);
    set (R, 'Notes'       , 'self-association and dissociation of CD80 monomers in synapse');
% cis PDL1-CD80-CD28
R = addreaction(model,[comp.Name,'.CD80m + ',comp.Name,'.PDL1 <-> ',comp.Name,'.PDL1_CD80']);
    set (R, 'ReactionRate', ['kon_CD80_PDL1*(',comp.Name,'.CD80m)*(',comp.Name,'.PDL1)  -  koff_CD80_PDL1*',comp.Name,'.PDL1_CD80']);
    set (R, 'Notes'       , 'binding and unbinding of CD80 and PDL1 in synapse');

if (antiCD47)
% Binding b/t CD47 and aCD47 in the synapse of cancell cell and macrophage in trans
R = addreaction(model,[comp.Name,'.CD47 <-> ',comp.Name,'.CD47_aCD47']);
    set (R, 'ReactionRate', ['2*koff_CD47_aCD47/kd_CD47_aCD47*(',comp.Name,'.CD47 * ',compDrug.Name,'.aCD47/',gamma,'_aCD47) -  koff_CD47_aCD47*',comp.Name,'.CD47_aCD47']);
    set (R, 'Notes'       , 'binding and unbinding of CD47 to aCD47 on cancer cell surface in synapse');
R = addreaction(model,[comp.Name,'.CD47_aCD47 + ',comp.Name,'.CD47 <-> ',comp.Name,'.CD47_aCD47_CD47']);
    set (R, 'ReactionRate', ['Chi_CD47_aCD47*koff_CD47_aCD47/kd_CD47_aCD47*(',comp.Name,'.CD47 * ',comp.Name,'.CD47_aCD47) -  2*koff_CD47_aCD47*',comp.Name,'.CD47_aCD47_CD47']);
    set (R, 'Notes'       , 'binding and unbinding of CD47 to CD47-aCD47 on cancer cell surface in synapse');
end

% Add the Hill function based on SIRPa occupancy
addrule(model,'H_SIRPa = (syn_M_C.CD47_SIRPa/SIRPa_50)^n_SIRPa/((syn_M_C.CD47_SIRPa/SIRPa_50)^n_SIRPa + 1)','repeatedAssignment');
addrule(model,'H_PD1_M = ((syn_M_C.PD1_PDL1+syn_M_C.PD1_PDL2)/PD1_50)^n_PD1/(((syn_M_C.PD1_PDL1+syn_M_C.PD1_PDL2)/PD1_50)^n_PD1 + 1)','repeatedAssignment');
addrule(model,'H_Mac_C = 1 - (1-H_SIRPa)*(1-H_PD1_M)','repeatedAssignment');


----- FILE: core/modules/cytokine_tcell_module.m (360 lines) -----
% T-cell Cytokine Module
%
% Centralizes all T-cell related cytokine species, parameters, reactions,
% and activation generation rules.
%
% Assembly position: After Th_module, before MDSC_module.
% All T-cell species (nCD8, aCD8, CD8, nCD4, aTreg, Treg, aTh, Th) exist.
%
% Reactions are split into two sections:
%
%   CLONE-SPECIFIC — Processes performed only by the antigen-specific clone
%     tracked in the model (e.g., IL2/IFNg secretion upon TCR activation).
%
%   SHARED — Consumption, degradation, and constitutive secretion reactions
%     centralized from the individual T-cell modules. Rate expressions match
%     the original implementations exactly (no diversity scaling).
%
% NOTE: Diversity scaling (×div_CD8/div_Treg) on shared reactions is a
% candidate structural change for a future commit.
%
% Inputs: model  -- SimBiology model object with T-cell species already added
%         params -- object containing model parameter Values, Units, and Notes
%
% Outputs: model -- SimBiology model with cytokine reactions added

function model = cytokine_tcell_module(model, params)

%% Species
% IL-2 is no longer a bulk dynamic species. It is represented as a LOCAL niche
% concentration (IL2_niche) computed at quasi-steady-state from the priming-cluster
% secretion/uptake/clearance balance — see the Rules section below. The old bulk
% V_LN.IL2 pool was degradation-limited (~1e-7 nM), which starved both the
% division-destiny IL-2 channel and left Treg IL-2 competition inert.
IFNg = addspecies(model.Compartment(3), 'IFNg', 0, 'InitialAmountUnits', 'nanomolarity');
    set(IFNg, 'Notes', 'IFNg in the tumor compartment');
% LN-local IFNg milieu (mechanism #9, m1-A23). The tumor-draining LN has its own
% IFNg, produced by effector T cells priming there -- distinct from tumor IFNg.
% Used by the APC checkpoint synapse's PD-L1 upregulation (checkpoint_module.m),
% which previously keyed off V_T.IFNg (a cross-compartment leak: tumor inflammation
% drove LN-APC PD-L1). Sources/degradation mirror the tumor IFNg block below,
% reusing the same per-cell rates (k_IFNg_Tsec/k_IFNg_Thsec/k_IFNg_deg).
IFNg_LN = addspecies(model.Compartment(4), 'IFNg', 0, 'InitialAmountUnits', 'nanomolarity');
    set(IFNg_LN, 'Notes', 'IFNg in the lymph node compartment (local priming milieu)');
TGFb = addspecies(model.Compartment(3), 'TGFb', 0, 'InitialAmountUnits', 'nanomolarity');
    set(TGFb, 'Notes', 'TGFb in the tumor compartment');

%% Parameters — IL2
p = addparameter(model, 'k_IL2_deg', params.k_IL2_deg.Value, 'ValueUnits', params.k_IL2_deg.Units, 'Notes', 'rate of IL2 degradation ');
p.UserData.Source = params.k_IL2_deg.Notes;
    p.UserData.derivedFrom = params.k_IL2_deg.derivedFrom;
p = addparameter(model, 'k_IL2_sec', params.k_IL2_sec.Value, 'ValueUnits', params.k_IL2_sec.Units, 'Notes', 'rate of IL2 secretion per activated T cell ');
p.UserData.Source = params.k_IL2_sec.Notes;
    p.UserData.derivedFrom = params.k_IL2_sec.derivedFrom;
p = addparameter(model, 'k_IL2_cons', params.k_IL2_cons.Value, 'ValueUnits', params.k_IL2_cons.Units, 'Notes', 'rate of IL2 consumption per T cell (all clones) ');
p.UserData.Source = params.k_IL2_cons.Notes;
    p.UserData.derivedFrom = params.k_IL2_cons.derivedFrom;
p = addparameter(model, 'IL2_50', params.IL2_50.Value, 'ValueUnits', params.IL2_50.Units, 'Notes', 'T cell activation half-maximal IL2 concentration ');
p.UserData.Source = params.IL2_50.Notes;
    p.UserData.derivedFrom = params.IL2_50.derivedFrom;

%% Parameters — Activation generations
p = addparameter(model, 'N_div_base', params.N_div_base.Value, 'ValueUnits', params.N_div_base.Units, 'Notes', 'number of activated T cell generations by TCR signaling only');
p.UserData.Source = params.N_div_base.Notes;
    p.UserData.derivedFrom = params.N_div_base.derivedFrom;
p = addparameter(model, 'N_div_costim', params.N_div_costim.Value, 'ValueUnits', params.N_div_costim.Units, 'Notes', 'number of activated T cell generations by co-stimulatory signaling only ');
p.UserData.Source = params.N_div_costim.Notes;
    p.UserData.derivedFrom = params.N_div_costim.derivedFrom;
p = addparameter(model, 'alpha_PD1_costim', params.alpha_PD1_costim.Value, 'ValueUnits', params.alpha_PD1_costim.Units, 'Notes', 'maximal fractional suppression of CD28 costim divisions by PD-1 (Hui 2017 SHP-2 axis); 0<alpha<1');
p.UserData.Source = params.alpha_PD1_costim.Notes;
    p.UserData.derivedFrom = params.alpha_PD1_costim.derivedFrom;
p = addparameter(model, 'N_IL2_CD8', params.N_IL2_CD8.Value, 'ValueUnits', params.N_IL2_CD8.Units, 'Notes', 'maximum number of activated T cell generations due to IL2 (CD8) ');
p.UserData.Source = params.N_IL2_CD8.Notes;
    p.UserData.derivedFrom = params.N_IL2_CD8.derivedFrom;
p = addparameter(model, 'N_IL2_CD4', params.N_IL2_CD4.Value, 'ValueUnits', params.N_IL2_CD4.Units, 'Notes', 'maximum number of activated T cell generations due to IL2 (CD4) ');
p.UserData.Source = params.N_IL2_CD4.Notes;
    p.UserData.derivedFrom = params.N_IL2_CD4.derivedFrom;
% Local IL-2 niche params (quasi-steady-state supply/demand). IL2_niche is computed
% from the priming-cluster balance: secretion (autocrine CD8 + paracrine CD4-helper)
% over local uptake (priming CD8 + competing Tregs) + clearance. This REPLACES the
% bulk V_LN.IL2 pool x f_IL2_synaptic enhancement. See the IL2_niche rule below.
%   w_IL2_help    -- paracrine CD4-helper IL-2 weight vs CD8 autocrine (incl. the
%                    higher per-cell CD4 secretion). Paracrine dominates primary CD8
%                    expansion (Cell Reports 2022 PMID 35417701).
%   kappa_IL2_Treg-- Treg IL-2 uptake weight in the niche demand (Tregs are CD25-high
%                    and out-compete; local IL-2 restriction is the dominant Treg
%                    suppression of CD8, J Immunol 2011 PMID 21849684).
%   V_niche       -- aggregate priming-niche volume (<< V_LN). Shrinking the clearance
%                    volume from V_LN to V_niche moves IL-2 out of the bulk
%                    degradation-limited regime into the competition-limited regime
%                    (this is the physical replacement for f_IL2_synaptic; Busse 2010
%                    PMID 20133667, Oyler-Yaniv 2017 PMID 28389069).
p = addparameter(model, 'w_IL2_help', params.w_IL2_help.Value, 'ValueUnits', params.w_IL2_help.Units, 'Notes', 'paracrine weight of CD4-helper IL-2 vs CD8 autocrine in the IL-2 niche supply');
    p.UserData.derivedFrom = params.w_IL2_help.derivedFrom;
p = addparameter(model, 'kappa_IL2_Treg', params.kappa_IL2_Treg.Value, 'ValueUnits', params.kappa_IL2_Treg.Units, 'Notes', 'Treg IL-2 uptake weight in the niche demand (local IL-2 restriction)');
    p.UserData.derivedFrom = params.kappa_IL2_Treg.derivedFrom;
p = addparameter(model, 'V_niche', params.V_niche.Value, 'ValueUnits', params.V_niche.Units, 'Notes', 'aggregate priming-niche volume for the local IL-2 QSS (<< V_LN)');
    p.UserData.derivedFrom = params.V_niche.derivedFrom;
% CD137 / 4-1BB agonist (urelumab): division-destiny costim RETIRED. The
% N_div_CD137*H_CD137 term and CD137_50 moved to tla_module.m — urelumab's
% effect is now a TLA-local CD8 activation-state conversion, not LN division
% destiny (Heumann 2023 shows flat bulk CD8). See parameters_PDAC.m CD137 block.

%% Parameters — IFNg
p = addparameter(model, 'k_IFNg_Tsec', params.k_IFNg_Tsec.Value, 'ValueUnits', params.k_IFNg_Tsec.Units, 'Notes', 'rate of IFNg secretion per CD8 T cell in tumor ');
p.UserData.Source = params.k_IFNg_Tsec.Notes;
    p.UserData.derivedFrom = params.k_IFNg_Tsec.derivedFrom;
p = addparameter(model, 'k_IFNg_Thsec', params.k_IFNg_Thsec.Value, 'ValueUnits', params.k_IFNg_Thsec.Units, 'Notes', 'rate of IFNg secretion per Th cell in tumor ');
p.UserData.Source = params.k_IFNg_Thsec.Notes;
    p.UserData.derivedFrom = params.k_IFNg_Thsec.derivedFrom;
p = addparameter(model, 'k_IFNg_deg', params.k_IFNg_deg.Value, 'ValueUnits', params.k_IFNg_deg.Units, 'Notes', 'IFNg degradation rate ');
p.UserData.Source = params.k_IFNg_deg.Notes;
    p.UserData.derivedFrom = params.k_IFNg_deg.derivedFrom;
p = addparameter(model, 'IFNg_50_ind', params.IFNg_50_ind.Value, 'ValueUnits', params.IFNg_50_ind.Units, 'Notes', 'Half-Maximal IFNg level for PD-L1 induction ');
p.UserData.Source = params.IFNg_50_ind.Notes;
    p.UserData.derivedFrom = params.IFNg_50_ind.derivedFrom;

%% Parameters — TGFb
p = addparameter(model, 'k_TGFb_Tsec', params.k_TGFb_Tsec.Value, 'ValueUnits', params.k_TGFb_Tsec.Units, 'Notes', 'TGFb secretion rate per Treg cell (all clones) ');
p.UserData.Source = params.k_TGFb_Tsec.Notes;
    p.UserData.derivedFrom = params.k_TGFb_Tsec.derivedFrom;
p = addparameter(model, 'k_TGFb_deg', params.k_TGFb_deg.Value, 'ValueUnits', params.k_TGFb_deg.Units, 'Notes', 'TGFb degradation rate ');
p.UserData.Source = params.k_TGFb_deg.Notes;
    p.UserData.derivedFrom = params.k_TGFb_deg.derivedFrom;
p = addparameter(model, 'TGFb_baseline', params.TGFb_baseline.Value, 'ValueUnits', params.TGFb_baseline.Units, 'Notes', 'Baseline TGFb level in PDAC tumor ');
p.UserData.Source = params.TGFb_baseline.Notes;
    p.UserData.derivedFrom = params.TGFb_baseline.derivedFrom;
% Context-specific TGFb EC50s (mid-tier #13: split the generic TGFb_50 that
% conflated Th->Treg differentiation, M1->M2 polarization, and chemoresistance,
% matching the rest of the TGFb-50 family). All default to the Robertson-Tessi
% 2012 value (0.07 nM) so behaviour is unchanged; each is now independently
% calibratable. TGFb_50_M2pol is consumed by macrophage_module's phi_M2_skew.
p = addparameter(model, 'TGFb_50_Th2Treg', params.TGFb_50_Th2Treg.Value, 'ValueUnits', params.TGFb_50_Th2Treg.Units, 'Notes', 'Half-maximal TGFb for Th-to-Treg differentiation');
p.UserData.Source = params.TGFb_50_Th2Treg.Notes;
    p.UserData.derivedFrom = params.TGFb_50_Th2Treg.derivedFrom;
p = addparameter(model, 'TGFb_50_M2pol', params.TGFb_50_M2pol.Value, 'ValueUnits', params.TGFb_50_M2pol.Units, 'Notes', 'Half-maximal TGFb for M1-to-M2 macrophage polarization');
p.UserData.Source = params.TGFb_50_M2pol.Notes;
    p.UserData.derivedFrom = params.TGFb_50_M2pol.derivedFrom;
p = addparameter(model, 'TGFb_50_chemores', params.TGFb_50_chemores.Value, 'ValueUnits', params.TGFb_50_chemores.Units, 'Notes', 'Half-maximal TGFb for chemoresistance development (nab-paclitaxel)');
p.UserData.Source = params.TGFb_50_chemores.Notes;
    p.UserData.derivedFrom = params.TGFb_50_chemores.derivedFrom;
p = addparameter(model, 'TGFb_50_Teff', params.TGFb_50_Teff.Value, 'ValueUnits', params.TGFb_50_Teff.Units, 'Notes', 'Half-Maximal TGFb level for CD8 T cell inhibition ');
p.UserData.Source = params.TGFb_50_Teff.Notes;
    p.UserData.derivedFrom = params.TGFb_50_Teff.derivedFrom;
p = addparameter(model, 'TGFb_50_Th_exh', params.TGFb_50_Th_exh.Value, 'ValueUnits', params.TGFb_50_Th_exh.Units, 'Notes', 'Half-Maximal TGFb level for CD4 helper T cell exhaustion');
p.UserData.Source = params.TGFb_50_Th_exh.Notes;
    p.UserData.derivedFrom = params.TGFb_50_Th_exh.derivedFrom;
% Bioactive fraction scalar: scales every total-TGFb secretion rate into the
% bioactive pool represented by V_T.TGFb. Lets the EC50 family (calibrated
% against bioactive recombinant TGFb) act consistently on the V_T.TGFb
% species without renaming or splitting.
p = addparameter(model, 'f_active_TGFb', params.f_active_TGFb.Value, 'ValueUnits', params.f_active_TGFb.Units, 'Notes', 'Bioactive fraction of secreted TGFb');
p.UserData.Source = params.f_active_TGFb.Notes;
    p.UserData.derivedFrom = params.f_active_TGFb.derivedFrom;

%% Rules — Local IL-2 niche (quasi-steady-state)
% IL-2 is fast (free t1/2 ~minutes; receptor uptake by CD25-high cells faster
% still) relative to the ~day division-programming window and the cell-population
% timescale it feeds, so it is slaved to the (slow) cell counts at QSS — carried
% as an algebraic niche concentration rather than a stiff dynamic species.
%
% Priming-cluster balance: secretion = local uptake + clearance, with uptake
% LINEARIZED via the receptor Km (valid while IL2_niche <~ IL2_50; upgrade to full
% Michaelis-Menten if the niche runs hot). At low occupancy the per-cell uptake is
% (Vmax/Km)*C = (k_IL2_cons/IL2_50)*IL2_niche, so:
%     k_IL2_sec*(w_IL2_help*aTh + aCD8)
%        =  (k_IL2_cons/IL2_50)*(aCD8 + kappa_IL2_Treg*Treg)*IL2_niche
%           + k_IL2_deg*V_niche*IL2_niche
% =>  IL2_niche = k_IL2_sec*supply / ( (k_IL2_cons/IL2_50)*demand + k_IL2_deg*V_niche ).
% Both denominator terms are now volume/time (uptake: nmol/cell/hr / nM * cell =
% L/hr; clearance: 1/min * mL), so IL2_niche resolves to a concentration. Supply =
% autocrine CD8 + paracrine CD4-helper IL-2 (paracrine dominates primary CD8
% expansion, Cell Reports 2022 PMID 35417701); demand = priming CD8 + Tregs
% competing for it (local IL-2 restriction is the dominant Treg suppression of CD8,
% J Immunol 2011 PMID 21849684). The V_niche clearance volume (<< V_LN) is the
% physical replacement for the old f_IL2_synaptic*V_LN.IL2 bulk-niche estimate. When
% V_niche is small enough that uptake dominates clearance, V_niche drops out and
% IL2_niche -> (k_IL2_sec/k_IL2_cons)*IL2_50*(supply/demand) -- the anchored
% competition-ratio limit (Treg competition fully active).
p = addparameter(model, 'IL2_supply', 1, 'ValueUnits', 'cell', 'ConstantValue', false, 'Notes', 'IL-2 niche supply: autocrine CD8 + paracrine CD4-helper (weighted cell count)');
addrule(model, 'IL2_supply = w_IL2_help*V_LN.aTh + V_LN.aCD8', 'repeatedAssignment');
p = addparameter(model, 'IL2_demand', 1, 'ValueUnits', 'cell', 'ConstantValue', false, 'Notes', 'IL-2 niche demand: priming CD8 + competing Tregs (weighted cell count)');
addrule(model, 'IL2_demand = V_LN.aCD8 + kappa_IL2_Treg*V_LN.Treg', 'repeatedAssignment');
p = addparameter(model, 'IL2_niche', 1, 'ValueUnits', 'nanomolarity', 'ConstantValue', false, 'Notes', 'Local priming-niche IL-2 concentration at QSS (drives division destiny N_aT/N_aTh)');
addrule(model, 'IL2_niche = k_IL2_sec*IL2_supply/(k_IL2_cons*IL2_demand/IL2_50 + k_IL2_deg*V_niche)', 'repeatedAssignment');

%% Rules — Activation generations
% Division destiny integrates additive costim signals (Marchingo 2014): TCR
% baseline + CD28 + IL-2. The IL-2 contribution is a Hill of the local niche
% concentration IL2_niche against the sensed-concentration EC50 IL2_50 (de Jong
% 1998). The 4-1BB/urelumab term was RETIRED (TLA-local, tla_module).
%
% CD8 costim term is licensed by CD4 help (*H_div_help): productive CD28-costim
% that programs division destiny requires CD40L licensing of the cross-presenting
% cDC1 by helped CD4 (Bevan/Janssen/Schoenberger licensed-DC). The bare H_CD28_APC
% B7-CD28 Hill is saturated (~0.98) and treatment-invariant at the cold-tumor
% baseline, so on its own the costim term fires as hard at diagnosis as under
% vaccine (no fold). The licensing gate is H_div_help (Th_module), a DEDICATED Hill
% on V_LN.Th against a higher EC50 (Th_50_div) -- NOT the priming-throughput
% H_CD4_help, which does double duty gating cDC1->CD8 priming and sits saturated
% (~0.999), so it cannot serve as a vaccine-cold costim gate (a trace confirmed it
% is flat, 0.999->1.00). H_div_help is genuinely vaccine-cold (~0.61 at diagnosis,
% rising to ~0.92 under GVAX) so licensing makes the costim divisions a treatment
% differential (cd8_fc deficit fix, Path B; see
% notes/calibration/cd8_fc_vaccine_expansion_deficit.md).
%
% CRITICAL DEPENDENCY: H_div_help only swings the RIGHT way because the CD4 help
% arm now responds to vaccine -- which required CD4-arm epitope spreading
% (gvax_module Path A, f_epitope_spread_CD4). WITHOUT it the naive-CD4 pool craters
% and V_LN.Th *drops* under vaccine (0.76x), so H_div_help would move backwards
% (0.61->0.54) and N_aT would FALL. With CD4 spreading, V_LN.Th rises ~7x and the
% gate fires forward. N_aTh (CD4) keeps the unlicensed bare-H_CD28_APC form --
% helper division destiny is not CD40L-gated.
%
% CAVEAT (cleaner long-term form): the *truly* faithful fix is to make
% H_CD28_APC itself licensing-dependent — B7 (CD80/CD86) is upregulated by CD40L,
% so the synapse Hill should not sit saturated (~0.98) in a help-poor cold tumor.
% Multiplying the costim term by H_CD4_help here is a shortcut to the same
% effective-costim-is-licensing-dependent behavior; the deeper form scales the B7
% terms inside H_CD28_APC by H_CD4_help (see the matching note in checkpoint_module).
p = addparameter(model, 'N_aT', 1, 'ValueUnits', 'dimensionless', 'ConstantValue', false, 'Notes', 'Number of Activated CD8+ T Cell Generations (see Rules)');
% PD-1 ANTAGONIZES CD28 IN THE COSTIM TERM (wired 2026-07-13).
%
% H_PD1_APC -- the PD-1 Hill on the CD8:APC priming synapse -- was computed every
% timestep and had ZERO consumers. It responds perfectly to anti-PD-1 (0.993 -> 0.002)
% and the value was thrown away, so nivolumab had NO effect on T-cell priming at all.
% It was never wired in any commit: `% *(1-H_PD1_APC)` sat as a trailing COMMENT on the
% clonal-expansion reaction since the model's origin.
%
% WHY IT WAS NEVER UNCOMMENTED. That commented form gates the expansion RATE:
%     k_CD8_pro/N_aT * 2^N_aT * V_LN.aCD8 * (1-H_PD1_APC)
% and (1-H_PD1_APC) = 0.0067 at baseline, so it is a 149x collapse -- a detonator, not
% a lever.
%
% THE CORRECT FORM IS HERE, NOT THERE. Per Hui et al. (Science 2017), PD-1's primary
% target is CD28 costimulation -- PD-1 recruits SHP-2, which preferentially
% dephosphorylates CD28 rather than the TCR. So PD-1 belongs on the COSTIM TERM, which
% is ADDITIVE in the division count -- it removes costim's divisions, not the whole
% expansion.
%
% BUT the coefficient MATTERS. The first wiring (2026-07-13) used a BARE (1-H_PD1_APC).
% With H_PD1_APC ~ 0.993 at rest that multiplies costim by 0.007 -- a ~140x cut -- in the
% UNTREATED tumor, where there is no drug. It asserts baseline CD8 priming runs at 0.7%
% of costim-max, which is falsified by the data: the marginal-centering table (2026-07-14)
% shows prior-predictive cd8_density ~1.5 cell/mm^2 vs an observed 61.3 (n=702, the single
% best-powered target we have) -- ~41x too LOW -- and this term is a proximal cause. Cold
% tumors prime CD8 WEAKLY, not not-at-all. See project_costim_wiring_regressed_cd8 and
% notes/diagnostics/what_our_diagnostics_actually_measure.md.
%
% THE FIX (2026-07-14): PD-1 attenuates CD28 signalling by a BOUNDED FRACTION, it does not
% abolish it. So the coefficient is (1 - alpha_PD1_costim * H_PD1_APC) with alpha < 1 --
% alpha is the maximal fractional suppression of costim divisions by PD-1. At the default
% alpha=0.5 and baseline H_PD1_APC~0.993, the factor is ~0.50 (suppressed but FUNCTIONAL,
% consistent with an infiltrated-but-cold tumor), and anti-PD-1 (H_PD1_APC -> ~0) lifts it
% toward 1.0 -- a graceful ~2x treatment effect on priming instead of a 140x detonation.
% alpha needs a quantitative Hui-2017 anchor (CD28-vs-TCR dephosphorylation ratio); until
% then it is SBI-exposed (pdac_priors.csv, weakly-informative prior) so the data can speak.
% This is a Hill-FORM decision, not a re-anchor of APC_PDL1_base: that value (8e4) is
% correct (Rieckmann 2017 ~2.1e5 total CD274/cell, ~40% surface) and H_PD1_APC~0.993 is
% STRUCTURAL, so grading the gate belongs on this coefficient -- see
% notes/model/apc_pdl1_base_anchor_investigation.md.
addrule(model, 'N_aT = N_div_base + N_div_costim*H_CD28_APC*(1-alpha_PD1_costim*H_PD1_APC)*H_div_help + N_IL2_CD8*IL2_niche/(IL2_50+IL2_niche)', 'repeatedAssignment');

p = addparameter(model, 'N_aTh', 1, 'ValueUnits', 'dimensionless', 'ConstantValue', false, 'Notes', 'Number of Activated T Helper Cell Generations (see Rules)');
addrule(model, 'N_aTh = N_div_base + N_div_costim*H_CD28_APC*(1-alpha_PD1_costim*H_PD1_APC) + N_IL2_CD4*IL2_niche/(IL2_50+IL2_niche)', 'repeatedAssignment');

%% Rules — TGFb Hill functions
% Context-specific TGFb Hills (mid-tier #13). M1->M2 polarization inlines its
% Hill in macrophage_module's phi_M2_skew (TGFb_50_M2pol), so only the Th->Treg
% and chemoresistance Hills are named here.
p = addparameter(model, 'H_TGFb_Th2Treg', 1, 'ValueUnits', 'dimensionless', 'ConstantValue', false, 'Notes', 'Hill function of TGFb for Th-to-Treg differentiation');
addrule(model, 'H_TGFb_Th2Treg = V_T.TGFb/(V_T.TGFb+TGFb_50_Th2Treg)', 'repeatedAssignment');
p = addparameter(model, 'H_TGFb_chemores', 1, 'ValueUnits', 'dimensionless', 'ConstantValue', false, 'Notes', 'Hill function of TGFb for chemoresistance development');
addrule(model, 'H_TGFb_chemores = V_T.TGFb/(V_T.TGFb+TGFb_50_chemores)', 'repeatedAssignment');

p = addparameter(model, 'H_TGFb_Teff', 1, 'ValueUnits', 'dimensionless', 'ConstantValue', false, 'Notes', 'Hill function of TGFb for Teff inhibition and chemoresistance development');
addrule(model, 'H_TGFb_Teff = V_T.TGFb/(V_T.TGFb+TGFb_50_Teff)', 'repeatedAssignment');

p = addparameter(model, 'H_TGFb_Th_exh', 1, 'ValueUnits', 'dimensionless', 'ConstantValue', false, 'Notes', 'Hill function of TGFb for CD4 helper T cell exhaustion (PD-1+, dysfunction)');
addrule(model, 'H_TGFb_Th_exh = V_T.TGFb/(V_T.TGFb+TGFb_50_Th_exh)', 'repeatedAssignment');

%% ========================================================================
%  CLONE-SPECIFIC REACTIONS
%  Processes performed only by the antigen-specific clone tracked in the
%  model. These cells were activated by specific antigen presentation and
%  secrete cytokines as part of their effector program. Rate expressions use
%  clone-level species counts directly — no diversity scaling.
%  ========================================================================

% IL-2 secretion is no longer a reaction into a bulk pool — it is folded into the
% IL2_niche QSS (k_IL2_sec*IL2_supply in the niche rule above).
% IFNg secretion by CD8 T cells in tumor (tumor-reactive effectors)
reaction = addreaction(model, 'null -> V_T.IFNg');
    set(reaction, 'ReactionRate', 'k_IFNg_Tsec*V_T.CD8');
    set(reaction, 'Notes', 'IFNg secretion from CD8 T cells in tumor (clone-specific effectors)');
% IFNg secretion by Th cells in tumor (tumor-reactive Th1 cells)
reaction = addreaction(model, 'null -> V_T.IFNg');
    set(reaction, 'ReactionRate', 'k_IFNg_Thsec*V_T.Th');
    set(reaction, 'Notes', 'IFNg secretion from Th cells in tumor (clone-specific effectors)');
% IFNg secretion by effector T cells in the LN (mechanism #9): LN-local milieu for
% APC PD-L1 upregulation during priming. Mirrors the tumor sources, same per-cell rates.
reaction = addreaction(model, 'null -> V_LN.IFNg');
    set(reaction, 'ReactionRate', 'k_IFNg_Tsec*V_LN.CD8');
    set(reaction, 'Notes', 'IFNg secretion from CD8 effector T cells in the lymph node');
reaction = addreaction(model, 'null -> V_LN.IFNg');
    set(reaction, 'ReactionRate', 'k_IFNg_Thsec*V_LN.Th');
    set(reaction, 'Notes', 'IFNg secretion from Th effector T cells in the lymph node');

%% ========================================================================
%  SHARED REACTIONS
%  Cytokine production, consumption, and degradation reactions centralized
%  from the individual T-cell modules. Rate expressions match the original
%  module implementations exactly (no diversity scaling).
%
%  NOTE: Diversity scaling (multiplying by div_CD8/div_Treg to convert
%  clone-level counts to total cell counts) is a candidate structural
%  change for a future commit. It would require simultaneous parameter
%  rescaling to maintain behavioral equivalence.
%  ========================================================================

% IL-2 degradation and consumption are folded into the IL2_niche QSS denominator
% (k_IL2_deg*V_niche clearance + k_IL2_cons*IL2_demand uptake in the niche rule above).
% IFNg degradation (concentration-dependent, no cell counts)
reaction = addreaction(model, 'V_T.IFNg -> null');
    set(reaction, 'ReactionRate', 'k_IFNg_deg*V_T.IFNg');
    set(reaction, 'Notes', 'IFNg degradation in tumor');
reaction = addreaction(model, 'V_LN.IFNg -> null');
    set(reaction, 'ReactionRate', 'k_IFNg_deg*V_LN.IFNg');
    set(reaction, 'Notes', 'IFNg degradation in lymph node (mechanism #9)');

% V_T.TGFb represents the bioactive-equivalent TGFb pool. Every
% secretion-rate parameter anchored to total-TGFb measurements (Ivanović
% 2003, Liyanage 2002 via Yang 2013, Matsuo 2000, Bachem 1992) is scaled
% by f_active_TGFb so the EC50 family (calibrated against bioactive
% recombinant TGFb) acts on a physically consistent species.

% TGFb baseline bioactive production by cancer cells + explicit first-order
% degradation. These two reactions together drive V_T.TGFb toward its set-point
% f_active_TGFb*TGFb_baseline + (other secretion)/(k_TGFb_deg*V_T). They were
% previously written as a single negative-capable relaxation source
% 'null -> V_T.TGFb' at k_TGFb_deg*(f_active_TGFb*TGFb_baseline - V_T.TGFb)*V_T,
% which hid the degradation term inside the source and could go negative (audit
% V8 flagged it as "no explicit degradation" -- a false positive: the sink was
% embedded). Split here into a constant source + an explicit V_T.TGFb -> null
% sink. This is mathematically IDENTICAL (the source minus the first-order sink
% expands to the same rate) but makes the degradation explicit and removes the
% negative-capable null-> pattern. The sink acts on the FULL TGFb pool (baseline
% + Treg + myCAF secretion), so TGFb remains bounded. TGFb_baseline is the
% literature total; scaling by f_active converts to bioactive-equivalent baseline.
reaction = addreaction(model, 'null -> V_T.TGFb');
    set(reaction, 'ReactionRate', 'k_TGFb_deg*f_active_TGFb*TGFb_baseline*V_T');
    set(reaction, 'Notes', 'Bioactive TGFb baseline production by PDAC cancer cells (scaled by f_active_TGFb).');
reaction = addreaction(model, 'V_T.TGFb -> null');
    set(reaction, 'ReactionRate', 'k_TGFb_deg*V_T.TGFb*V_T');
    set(reaction, 'Notes', 'First-order TGFb degradation (acts on the full bioactive TGFb pool: baseline + Treg + myCAF secretion).');
% TGFb secretion by Tregs (bioactive fraction of total Liyanage 2002 rate)
reaction = addreaction(model, 'null -> V_T.TGFb');
    set(reaction, 'ReactionRate', 'f_active_TGFb*k_TGFb_Tsec*V_T.Treg');
    set(reaction, 'Notes', 'Bioactive TGFb secretion by Tregs in tumor (scaled by f_active_TGFb).');

end


----- FILE: core/modules/fibroblast_module_enhanced.m (863 lines) -----
% Enhanced Fibroblast Module (PSC-based) with CAF Subtype Differentiation
%
% Models pancreatic stellate cell (PSC) biology in PDAC tumor microenvironment
% with three functionally distinct CAF subtypes:
%   - iCAF: inflammatory CAFs (IL-6, CCL5, CXCL12 secretion -> immunosuppression / T-cell exclusion)
%   - myCAF: myofibroblastic CAFs (ECM, TGFb, VEGF -> desmoplasia)
%   - apCAF: antigen-presenting CAFs (tolerogenic antigen presentation -> Treg induction)
%
% Based on: Elyada 2019 (PMID: 31197017), Biffi 2019 (PMID: 30366930)
%
% KEY FEATURES:
% 1. PSC nomenclature: qPSC (quiescent) -> iCAF/myCAF/apCAF (activated subtypes)
% 2. IL-1-driven iCAF formation (TGFb antagonizes via IL-1R1 downregulation)
% 3. TGFb-driven myCAF formation; IL-6 autocrine feedback promotes iCAF phenotype
% 4. iCAF/myCAF interconversion (phenotypic plasticity)
% 5. Redistributed cytokine production by subtype
% 6. apCAF tolerogenic antigen presentation (Elyada 2019)
% 7. aPSC_total backward-compatibility parameter (sum of all subtypes)
%
% Inputs: model        -- SimBiology model object with four compartments
%         params       -- object containing model parameter Values, Units, and Notes
%
% Outputs: model -- SimBiology model object with enhanced fibroblast module

function model = fibroblast_module_enhanced(model,params)

%% Add Species
qPSC = addspecies(model.Compartment(3),'qPSC',0,'InitialAmountUnits','cell');
    set(qPSC,'Notes',['Quiescent pancreatic stellate cells in tumor compartment. ' ...
        'In normal pancreas, PSCs store vitamin A and maintain stromal homeostasis.']);

iCAF = addspecies(model.Compartment(3),'iCAF',0,'InitialAmountUnits','cell');
    set(iCAF,'Notes',['Inflammatory cancer-associated fibroblasts. ' ...
        'Secrete IL-6, CCL5 and CXCL12, driving MDSC recruitment, M2 polarization, ' ...
        'and CXCR4-mediated T-cell exclusion (Elyada 2019, Ogawa 2021). ' ...
        'Driven by tumor-derived IL-1alpha; TGFb antagonizes via IL-1R1 repression.']);

myCAF = addspecies(model.Compartment(3),'myCAF',0,'InitialAmountUnits','cell');
    set(myCAF,'Notes',['Myofibroblastic cancer-associated fibroblasts. ' ...
        'Secrete ECM (collagen), TGFb, VEGF. Build desmoplastic barrier. ' ...
        'Favored by TGFb signaling (Biffi 2019). (CXCL12 is iCAF-derived, not myCAF -- audit m2-A-ECM-01.)']);

apCAF = addspecies(model.Compartment(3),'apCAF',0,'InitialAmountUnits','cell');
    set(apCAF,'Notes',['Antigen-presenting cancer-associated fibroblasts. ' ...
        'Express MHC-II, present tumor antigen tolerogenically -> Treg induction. ' ...
        'Rarest subtype ~2-5% of CAFs (Elyada 2019).']);

collagen = addspecies(model.Compartment(3),'collagen',0,'InitialAmountUnits','milligram');
    set(collagen,'Notes',['Fibrillar collagen (types I/III) in tumor (total mass in mg). ' ...
        'Primary structural ECM component driving desmoplasia. ' ...
        'Determines pore size (immune exclusion) and stiffness (mechanotransduction).']);

% PDGF species removed: PDGF-BB is matrix-bound (retention motif) and acts
% as a local paracrine signal, not a freely diffusing cytokine. The Hill
% functions H_PDGF were removed from activation and proliferation reactions
% because PDGF is constitutively present in the PDAC TME at saturating
% levels. See DEVLOG 2026-03-20 for rationale.

CXCL12 = addspecies(model.Compartment(3),'CXCL12',0,'InitialAmountUnits','nanomolarity');
    set(CXCL12,'Notes','CXCL12/SDF-1 chemokine secreted by iCAFs. Major T cell exclusion mechanism in PDAC via CXCR4 signaling (Elyada 2019, Ogawa 2021).');

IL6 = addspecies(model.Compartment(3),'IL6',0,'InitialAmountUnits','nanomolarity');
    set(IL6,'Notes','Interleukin-6 inflammatory cytokine secreted by iCAFs. Promotes MDSC recruitment, M2 polarization, tumor progression.');

IL1 = addspecies(model.Compartment(3),'IL1',0,'InitialAmountUnits','nanomolarity');
    set(IL1,'Notes',['Interleukin-1alpha in tumor compartment. ' ...
        'Tumor-derived; drives iCAF formation via NF-kB/LIF/JAK-STAT3. ' ...
        'TGFb antagonizes signaling by downregulating IL-1R1.']);

%% Add Parameters - PSC Dynamics
k_CAF_encounter = addparameter(model,'k_CAF_encounter',params.k_CAF_encounter.Value,'ValueUnits',params.k_CAF_encounter.Units, 'Notes', 'Rate of encountering resident PSCs as tumor expands into pancreas');
k_CAF_encounter.UserData.Source = params.k_CAF_encounter.Notes;
    k_CAF_encounter.UserData.derivedFrom = params.k_CAF_encounter.derivedFrom;

k_CAF_const = addparameter(model,'k_CAF_const',params.k_CAF_const.Value,'ValueUnits',params.k_CAF_const.Units, 'Notes', 'Constitutive PSC density in pancreatic tissue');
k_CAF_const.UserData.Source = params.k_CAF_const.Notes;
    k_CAF_const.UserData.derivedFrom = params.k_CAF_const.derivedFrom;

% CAF subtype activation rates
p = addparameter(model,'k_PSC_to_myCAF',params.k_PSC_to_myCAF.Value,'ValueUnits',params.k_PSC_to_myCAF.Units, 'Notes', 'qPSC->myCAF activation rate (TGFb-driven)');
p.UserData.Source = params.k_PSC_to_myCAF.Notes;
    p.UserData.derivedFrom = params.k_PSC_to_myCAF.derivedFrom;

p = addparameter(model,'k_PSC_to_iCAF',params.k_PSC_to_iCAF.Value,'ValueUnits',params.k_PSC_to_iCAF.Units, 'Notes', 'qPSC->iCAF activation rate (IL-1-driven)');
p.UserData.Source = params.k_PSC_to_iCAF.Notes;
    p.UserData.derivedFrom = params.k_PSC_to_iCAF.derivedFrom;

p = addparameter(model,'k_PSC_to_apCAF',params.k_PSC_to_apCAF.Value,'ValueUnits',params.k_PSC_to_apCAF.Units, 'Notes', 'qPSC->apCAF activation rate (constitutive low)');
p.UserData.Source = params.k_PSC_to_apCAF.Notes;
    p.UserData.derivedFrom = params.k_PSC_to_apCAF.derivedFrom;

% Interconversion rates
p = addparameter(model,'k_iCAF_to_myCAF',params.k_iCAF_to_myCAF.Value,'ValueUnits',params.k_iCAF_to_myCAF.Units, 'Notes', 'iCAF->myCAF interconversion (TGFb-driven)');
p.UserData.Source = params.k_iCAF_to_myCAF.Notes;
    p.UserData.derivedFrom = params.k_iCAF_to_myCAF.derivedFrom;

p = addparameter(model,'k_myCAF_to_iCAF',params.k_myCAF_to_iCAF.Value,'ValueUnits',params.k_myCAF_to_iCAF.Units, 'Notes', 'myCAF->iCAF interconversion (IL-1-driven)');
p.UserData.Source = params.k_myCAF_to_iCAF.Notes;
    p.UserData.derivedFrom = params.k_myCAF_to_iCAF.derivedFrom;

% Proliferation rates
p = addparameter(model,'k_myCAF_prolif',params.k_myCAF_prolif.Value,'ValueUnits',params.k_myCAF_prolif.Units, 'Notes', 'myCAF proliferation rate');
p.UserData.Source = params.k_myCAF_prolif.Notes;
    p.UserData.derivedFrom = params.k_myCAF_prolif.derivedFrom;

p = addparameter(model,'k_iCAF_prolif',params.k_iCAF_prolif.Value,'ValueUnits',params.k_iCAF_prolif.Units, 'Notes', 'iCAF proliferation rate');
p.UserData.Source = params.k_iCAF_prolif.Notes;
    p.UserData.derivedFrom = params.k_iCAF_prolif.derivedFrom;

p = addparameter(model,'k_apCAF_prolif',params.k_apCAF_prolif.Value,'ValueUnits',params.k_apCAF_prolif.Units, 'Notes', 'apCAF proliferation rate (lower than iCAF/myCAF)');
p.UserData.Source = params.k_apCAF_prolif.Notes;
    p.UserData.derivedFrom = params.k_apCAF_prolif.derivedFrom;

% Stromal carrying capacity (shared across all CAF subtypes)
p = addparameter(model,'f_stroma_max',params.f_stroma_max.Value,'ValueUnits',params.f_stroma_max.Units, 'Notes', 'Max CAF:cancer ratio — total carrying-capacity budget partitioned across iCAF/myCAF/apCAF');
p.UserData.Source = params.f_stroma_max.Notes;
    p.UserData.derivedFrom = params.f_stroma_max.derivedFrom;

% CAF subtype simplex (stick-breaking parameterization).
% Two free parameters (f_apCAF_of_total ∈ (0,1) and
% f_iCAF_of_non_apCAF ∈ (0,1)) parameterize the simplex (apCAF, iCAF,
% myCAF) shares of the total CAF carrying capacity. Subtype caps:
%   apCAF cap  = f_apCAF_of_total * cap_total
%   iCAF cap   = (1 - f_apCAF_of_total) * f_iCAF_of_non_apCAF * cap_total
%   myCAF cap  = (1 - f_apCAF_of_total) * (1 - f_iCAF_of_non_apCAF) * cap_total
% where cap_total = f_stroma_max*C_total + K_stiff_niche*H_stiff_fib.
% Sums to cap_total by construction — preserves the literature-anchored
% total CAF density regardless of how SBI samples the two free params.
% Defaults from Elyada 2019 Fig 5D PDAC scRNA-seq:
%   f_apCAF_of_total = 0.10
%   f_iCAF_of_non_apCAF = 0.222 (so iCAF = 0.9 * 0.222 = 0.20,
%                                 myCAF = 0.9 * 0.778 = 0.70)
p = addparameter(model,'f_apCAF_of_total',params.f_apCAF_of_total.Value,'ValueUnits',params.f_apCAF_of_total.Units, 'Notes', params.f_apCAF_of_total.Notes);
p.UserData.Source = params.f_apCAF_of_total.Notes;
    p.UserData.derivedFrom = params.f_apCAF_of_total.derivedFrom;
p = addparameter(model,'f_iCAF_of_non_apCAF',params.f_iCAF_of_non_apCAF.Value,'ValueUnits',params.f_iCAF_of_non_apCAF.Units, 'Notes', params.f_iCAF_of_non_apCAF.Notes);
p.UserData.Source = params.f_iCAF_of_non_apCAF.Notes;
    p.UserData.derivedFrom = params.f_iCAF_of_non_apCAF.derivedFrom;

% Collagen parameters (qPSC secretion removed as negligible)
p = addparameter(model,'k_col_myCAF_sec',params.k_col_myCAF_sec.Value,'ValueUnits',params.k_col_myCAF_sec.Units, 'Notes', 'Collagen secretion rate by myCAFs');
p.UserData.Source = params.k_col_myCAF_sec.Notes;
    p.UserData.derivedFrom = params.k_col_myCAF_sec.derivedFrom;

p = addparameter(model,'f_col_basal',params.f_col_basal.Value,'ValueUnits','dimensionless', 'Notes', 'Basal fraction of collagen secretion (TGFb-independent)');
p.UserData.Source = params.f_col_basal.Notes;
    p.UserData.derivedFrom = params.f_col_basal.derivedFrom;

p = addparameter(model,'TGFb_50_CAF_act',params.TGFb_50_CAF_act.Value,'ValueUnits',params.TGFb_50_CAF_act.Units, 'Notes', 'TGFb EC50 for CAF activation and interconversion');
p.UserData.Source = params.TGFb_50_CAF_act.Notes;
    p.UserData.derivedFrom = params.TGFb_50_CAF_act.derivedFrom;

p = addparameter(model,'TGFb_50_col_sec',params.TGFb_50_col_sec.Value,'ValueUnits',params.TGFb_50_col_sec.Units, 'Notes', 'TGFb EC50 for collagen secretion');
p.UserData.Source = params.TGFb_50_col_sec.Notes;
    p.UserData.derivedFrom = params.TGFb_50_col_sec.derivedFrom;

p = addparameter(model,'k_col_deg',params.k_col_deg.Value,'ValueUnits',params.k_col_deg.Units, 'Notes', 'Constitutive collagen degradation rate');
p.UserData.Source = params.k_col_deg.Notes;
    p.UserData.derivedFrom = params.k_col_deg.derivedFrom;

p = addparameter(model,'k_MMP_M2',params.k_MMP_M2.Value,'ValueUnits',params.k_MMP_M2.Units, 'Notes', 'M2 macrophage MMP-mediated collagen degradation');
p.UserData.Source = params.k_MMP_M2.Notes;
    p.UserData.derivedFrom = params.k_MMP_M2.derivedFrom;

% phi_cross_50: LOX-crosslinking shield — only nascent (uncrosslinked) collagen is MMP-susceptible.
% f_nascent = phi_cross_50/(phi_cross_50 + phi_collagen). Reconciles fresh-gel in vitro MMP rates
% (Zhu 2001, phi~0 → f_nascent~1) with in vivo fibrotic collagen half-life (phi~0.1-0.5 → f_nascent small).
p = addparameter(model,'phi_cross_50',params.phi_cross_50.Value,'ValueUnits','dimensionless', 'Notes', 'Collagen volume fraction at 50% MMP-susceptibility (LOX-crosslinking shield)');
p.UserData.Source = params.phi_cross_50.Notes;
    p.UserData.derivedFrom = params.phi_cross_50.derivedFrom;
p = addparameter(model,'f_nascent',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Fraction of collagen susceptible to M2 MMP degradation (non-crosslinked)');
addrule(model, 'f_nascent = phi_cross_50 / (phi_cross_50 + phi_collagen)', 'repeatedAssignment');

p = addparameter(model,'rho_collagen',params.rho_collagen.Value,'ValueUnits',params.rho_collagen.Units, 'Notes', 'Collagen packing density (material constant)');
p.UserData.Source = params.rho_collagen.Notes;

% phi_collagen: collagen volume fraction (primary ECM state variable).
% Defined against BARE component volumes (not V_T). NOTE: the V_T rule does
% NOT apply a (1 - phi_collagen) packing-saturation factor on cell
% contributions (a factor that earlier text here claimed but that was never
% installed / was removed). An earlier attempt to add that V_T packing factor
% WHILE normalizing phi_collagen against V_T created a circular dependency
% (V_T rule -> phi_collagen -> V_T) and a runaway (phi_collagen amplified as
% V_T shrank under packing saturation, pushing H_pore_*, H_stiff_*, and the
% C_max suppression past their calibration domains). The resolution was to
% normalize phi_collagen against bare volumes (collagen volume / total
% non-saturated volume), which keeps it at its physical value regardless of
% how V_T is structured. Re-introducing V_T packing saturation (audit V9) is
% the first step toward unifying V_T and C_max into one tissue-volume budget;
% it must respect this bare-normalization lesson. See GitHub issue #229
% (V_T<->C_max volume-budget unification) before changing this.
phi_collagen = addparameter(model,'phi_collagen',params.phi_collagen.Value,'ValueUnits','dimensionless','ConstantValue',false, ...
    'Notes', 'Collagen volume fraction (0-1). Bare-volume normalized; primary input for all ECM Hill functions.');
addrule(model, ...
    ['phi_collagen = (V_T.collagen/rho_collagen) / ' ...
     '(V_T.collagen/rho_collagen + ' ...
     '((C_x+C_total)*vol_cell+(CD8_exh+CD8_pex+Th_exh+T_total)*vol_Tcell' ...
     '+M_total*vol_Mcell' ...
     '+V_T.qPSC*vol_qPSCcell+V_T.iCAF*vol_iCAFcell' ...
     '+V_T.myCAF*vol_myCAFcell+V_T.apCAF*vol_apCAFcell)/Ve_T + V_Tmin)'], ...
    'repeatedAssignment');

% Death rates
k_qpsc_death = addparameter(model,'k_qpsc_death',params.k_qpsc_death.Value,'ValueUnits',params.k_qpsc_death.Units, 'Notes', 'Death rate of quiescent PSCs');
k_qpsc_death.UserData.Source = params.k_qpsc_death.Notes;
    k_qpsc_death.UserData.derivedFrom = params.k_qpsc_death.derivedFrom;

p = addparameter(model,'k_iCAF_death',params.k_iCAF_death.Value,'ValueUnits',params.k_iCAF_death.Units, 'Notes', 'Death rate of iCAFs');
p.UserData.Source = params.k_iCAF_death.Notes;
    p.UserData.derivedFrom = params.k_iCAF_death.derivedFrom;

p = addparameter(model,'k_myCAF_death',params.k_myCAF_death.Value,'ValueUnits',params.k_myCAF_death.Units, 'Notes', 'Death rate of myCAFs');
p.UserData.Source = params.k_myCAF_death.Notes;
    p.UserData.derivedFrom = params.k_myCAF_death.derivedFrom;

p = addparameter(model,'k_apCAF_death',params.k_apCAF_death.Value,'ValueUnits',params.k_apCAF_death.Units, 'Notes', 'Death rate of apCAFs');
p.UserData.Source = params.k_apCAF_death.Notes;
    p.UserData.derivedFrom = params.k_apCAF_death.derivedFrom;

%% Pore size — immune cell exclusion (replaces f_ECM_50_T_mot, f_ECM_50_APC_mig)
% d_pore = d_pore_ref * (phi_col_ref / phi_collagen)^0.5
% Exclusion: H_pore = 1 / (1 + (d_pore/d_nuc)^n_pore)

p = addparameter(model,'d_pore_ref',params.d_pore_ref.Value,'ValueUnits',params.d_pore_ref.Units, ...
    'Notes', 'Reference pore size in normal pancreas (Wolf 2013)');
p.UserData.Source = params.d_pore_ref.Notes;

p = addparameter(model,'phi_col_ref',params.phi_col_ref.Value,'ValueUnits',params.phi_col_ref.Units, ...
    'Notes', 'Collagen volume fraction in normal pancreas (reference)');
p.UserData.Source = params.phi_col_ref.Notes;

p = addparameter(model,'d_crit_T',params.d_crit_T.Value,'ValueUnits',params.d_crit_T.Units, ...
    'Notes', 'Critical pore diameter for T cell migration arrest (Wolf 2013)');
p.UserData.Source = params.d_crit_T.Notes;

p = addparameter(model,'d_crit_APC',params.d_crit_APC.Value,'ValueUnits',params.d_crit_APC.Units, ...
    'Notes', 'Critical pore diameter for APC migration arrest (podosome/MMP migration)');
p.UserData.Source = params.d_crit_APC.Notes;

p = addparameter(model,'n_pore',params.n_pore.Value,'ValueUnits',params.n_pore.Units, ...
    'Notes', 'Hill coefficient for pore-size exclusion sharpness');
p.UserData.Source = params.n_pore.Notes;

d_pore = addparameter(model,'d_pore',3.5,'ValueUnits','micrometer','ConstantValue',false, ...
    'Notes', 'Pore size between collagen fibers (decreases with density)');
addrule(model, 'd_pore = d_pore_ref * (phi_col_ref / (phi_collagen + 1e-6))^0.5', 'repeatedAssignment');

H_pore_T = addparameter(model,'H_pore_T',0,'ValueUnits','dimensionless','ConstantValue',false, ...
    'Notes', 'Pore-size-based T cell exclusion. 1=fully excluded, 0=free migration.');
addrule(model, 'H_pore_T = 1 / (1 + (d_pore / d_crit_T)^n_pore)', 'repeatedAssignment');

H_pore_APC = addparameter(model,'H_pore_APC',0,'ValueUnits','dimensionless','ConstantValue',false, ...
    'Notes', 'Pore-size-based APC exclusion. DCs more deformable than T cells.');
addrule(model, 'H_pore_APC = 1 / (1 + (d_pore / d_crit_APC)^n_pore)', 'repeatedAssignment');

%% Stiffness — mechanotransduction (replaces f_ECM_50_T_exh)
% stiffness = E_ref * (phi_collagen / phi_col_ref)^n_stiff
% Exhaustion: H_stiff_Texh = stiffness^n_Texh / (E_50_Texh^n_Texh + stiffness^n_Texh)
% Fibroblast activation: H_stiff_fib = stiffness^n_fib / (E_50_fib^n_fib + stiffness^n_fib)

p = addparameter(model,'E_ref',params.E_ref.Value,'ValueUnits','dimensionless', ...
    'Notes', 'Reference stiffness at phi_col_ref (~1 kPa, dimensionless)');
p.UserData.Source = params.E_ref.Notes;

p = addparameter(model,'n_stiff',params.n_stiff.Value,'ValueUnits','dimensionless', ...
    'Notes', 'Power law exponent for stiffness-collagen relationship');
p.UserData.Source = params.n_stiff.Notes;

p = addparameter(model,'E_50_Texh',params.E_50_Texh.Value,'ValueUnits','dimensionless', ...
    'Notes', 'Half-max stiffness for T cell exhaustion');
p.UserData.Source = params.E_50_Texh.Notes;

p = addparameter(model,'n_Texh',params.n_Texh.Value,'ValueUnits','dimensionless', ...
    'Notes', 'Hill coefficient for stiffness-mediated T cell exhaustion');
p.UserData.Source = params.n_Texh.Notes;

p = addparameter(model,'E_50_fib',params.E_50_fib.Value,'ValueUnits','dimensionless', ...
    'Notes', 'Half-max stiffness for fibroblast mechanotransduction');
p.UserData.Source = params.E_50_fib.Notes;

p = addparameter(model,'n_fib',params.n_fib.Value,'ValueUnits','dimensionless', ...
    'Notes', 'Hill coefficient for stiffness-mediated fibroblast activation');
p.UserData.Source = params.n_fib.Notes;

stiffness = addparameter(model,'stiffness',1.0,'ValueUnits','dimensionless','ConstantValue',false, ...
    'Notes', 'Tissue stiffness (kPa-scaled, dimensionless). Power law of collagen density.');
addrule(model, 'stiffness = E_ref * (phi_collagen / phi_col_ref)^n_stiff', 'repeatedAssignment');

H_stiff_Texh = addparameter(model,'H_stiff_Texh',0,'ValueUnits','dimensionless','ConstantValue',false, ...
    'Notes', 'Stiffness-mediated T cell exhaustion (chronic mechanosensing, PD-L1)');
addrule(model, 'H_stiff_Texh = stiffness^n_Texh / (E_50_Texh^n_Texh + stiffness^n_Texh)', 'repeatedAssignment');

H_stiff_fib = addparameter(model,'H_stiff_fib',0,'ValueUnits','dimensionless','ConstantValue',false, ...
    'Notes', 'Stiffness-mediated fibroblast activation (YAP/TAZ mechanotransduction)');
addrule(model, 'H_stiff_fib = stiffness^n_fib / (E_50_fib^n_fib + stiffness^n_fib)', 'repeatedAssignment');

% phi_col_50_Kmax: carrying capacity ECM barrier
p = addparameter(model,'phi_col_50_Kmax',params.phi_col_50_Kmax.Value,...
    'ValueUnits',params.phi_col_50_Kmax.Units,...
    'Notes',params.phi_col_50_Kmax.Notes);
p.UserData.Source = params.phi_col_50_Kmax.Notes;

% phi_col_max: physical packing ceiling for the logistic collagen-secretion saturation
p = addparameter(model,'phi_col_max',params.phi_col_max.Value,...
    'ValueUnits',params.phi_col_max.Units,...
    'Notes',params.phi_col_max.Notes);
p.UserData.Source = params.phi_col_max.Notes;

% K_stiff_niche: stiffness-dependent CAF niche capacity
p = addparameter(model,'K_stiff_niche',params.K_stiff_niche.Value,...
    'ValueUnits',params.K_stiff_niche.Units,...
    'Notes',params.K_stiff_niche.Notes);
p.UserData.Source = params.K_stiff_niche.Notes;

% Stromal support of carrying capacity
% k_stroma_support: aggregate global multiplier (anchored by Hwang 2008 / Xu 2010
%   submodel targets that constrain total per-CAF carrying-capacity contribution).
% k_stroma_{myCAF,iCAF,apCAF}: subtype-specific weights. myCAFs are the structural
%   /architectural CAF in PDAC (αSMA+, FAP+, collagen producers, peri-tumoral —
%   Elyada 2019, Öhlund 2017 J Exp Med 214:579). iCAFs are inflammatory secretors
%   (IL-6, CCL5) with minimal structural role; apCAFs are rare MHC-II+
%   immunomodulatory cells (Huang 2022 Cancer Cell). Default ratios
%   myCAF : iCAF : apCAF = 1.0 : 0.2 : 0.05 reflect the structural-vs-inflammatory
%   distinction. LRRC15+ myCAFs specifically correlate with immunotherapy resistance
%   across 6 cancer types (Dominguez 2020 Cancer Discov 10:232).
k_stroma_support = addparameter(model,'k_stroma_support',params.k_stroma_support.Value,...
    'ValueUnits',params.k_stroma_support.Units,'ConstantValue',true,...
    'Notes',params.k_stroma_support.Notes);
k_stroma_support.UserData.Source = params.k_stroma_support.Notes;
k_stroma_support.UserData.derivedFrom = params.k_stroma_support.derivedFrom;

p = addparameter(model,'k_stroma_myCAF',params.k_stroma_myCAF.Value,'ValueUnits',params.k_stroma_myCAF.Units,'Notes',params.k_stroma_myCAF.Notes);
p.UserData.Source = params.k_stroma_myCAF.Notes;
    p.UserData.derivedFrom = params.k_stroma_myCAF.derivedFrom;

p = addparameter(model,'k_stroma_iCAF',params.k_stroma_iCAF.Value,'ValueUnits',params.k_stroma_iCAF.Units,'Notes',params.k_stroma_iCAF.Notes);
p.UserData.Source = params.k_stroma_iCAF.Notes;
    p.UserData.derivedFrom = params.k_stroma_iCAF.derivedFrom;

p = addparameter(model,'k_stroma_apCAF',params.k_stroma_apCAF.Value,'ValueUnits',params.k_stroma_apCAF.Units,'Notes',params.k_stroma_apCAF.Notes);
p.UserData.Source = params.k_stroma_apCAF.Notes;
    p.UserData.derivedFrom = params.k_stroma_apCAF.derivedFrom;

% C_cap0: C-independent baseline carrying-capacity floor (see parameters_PDAC.m).
% Default 0 recovers the prior stroma+vascular-only C_max exactly.
p = addparameter(model,'C_cap0',params.C_cap0.Value,'ValueUnits',params.C_cap0.Units,'ConstantValue',true,'Notes',params.C_cap0.Notes);
p.UserData.Source = params.C_cap0.Notes;
    p.UserData.derivedFrom = params.C_cap0.derivedFrom;

% Restructure C_max: baseline floor + vasculature + subtype-weighted stromal
% support, minus collagen barrier.
% myCAFs dominate the structural carrying capacity; iCAFs/apCAFs contribute little.
% k_stroma_support is the aggregate scale (Hwang 2008 / Xu 2010 submodel anchors).
% C_cap0 is the C-independent floor that gives the small/slow tumor headroom.
cmaxRuleTxt = 'C_max = (C_cap0 + V_T.K_vasc + k_stroma_support * (k_stroma_myCAF*V_T.myCAF + k_stroma_iCAF*V_T.iCAF + k_stroma_apCAF*V_T.apCAF)) * (1 - phi_collagen/(phi_collagen + phi_col_50_Kmax))';
R = sbioselect(model,'Type','rule');
didReplaceCmax = false;
for k = 1:numel(R)
    if contains(strrep(R(k).Rule,' ',''), 'C_max=')
        set(R(k),'Rule', cmaxRuleTxt);
        set(R(k),'Notes','PDAC carrying capacity: vasculature + stromal support - ECM barrier');
        didReplaceCmax = true;
    end
end
if ~didReplaceCmax
    newRule = addrule(model, cmaxRuleTxt, 'repeatedAssignment');
    set(newRule,'Notes','PDAC carrying capacity: vasculature + stromal support - ECM barrier');
end

% Cell volumes
vol_qPSCcell = addparameter(model,'vol_qPSCcell',params.vol_qPSCcell.Value,'ValueUnits',params.vol_qPSCcell.Units, 'Notes', 'Volume of quiescent PSC');
vol_qPSCcell.UserData.Source = params.vol_qPSCcell.Notes;
    vol_qPSCcell.UserData.derivedFrom = params.vol_qPSCcell.derivedFrom;

p = addparameter(model,'vol_iCAFcell',params.vol_iCAFcell.Value,'ValueUnits',params.vol_iCAFcell.Units, 'Notes', 'Volume of iCAF');
p.UserData.Source = params.vol_iCAFcell.Notes;
    p.UserData.derivedFrom = params.vol_iCAFcell.derivedFrom;

p = addparameter(model,'vol_myCAFcell',params.vol_myCAFcell.Value,'ValueUnits',params.vol_myCAFcell.Units, 'Notes', 'Volume of myCAF');
p.UserData.Source = params.vol_myCAFcell.Notes;
    p.UserData.derivedFrom = params.vol_myCAFcell.derivedFrom;

p = addparameter(model,'vol_apCAFcell',params.vol_apCAFcell.Value,'ValueUnits',params.vol_apCAFcell.Units, 'Notes', 'Volume of apCAF');
p.UserData.Source = params.vol_apCAFcell.Notes;
    p.UserData.derivedFrom = params.vol_apCAFcell.derivedFrom;

% PDGF parameters removed (species, secretion, degradation, EC50s).
% See DEVLOG 2026-03-20 for rationale.

% CXCL12 parameters (iCAF-derived, Elyada 2019, Ogawa 2021)
p = addparameter(model,'k_CXCL12_sec_iCAF',params.k_CXCL12_sec_iCAF.Value,'ValueUnits',params.k_CXCL12_sec_iCAF.Units, 'Notes', 'CXCL12 secretion rate by iCAFs');
p.UserData.Source = params.k_CXCL12_sec_iCAF.Notes;
    p.UserData.derivedFrom = params.k_CXCL12_sec_iCAF.derivedFrom;

k_CXCL12_deg = addparameter(model,'k_CXCL12_deg',params.k_CXCL12_deg.Value,'ValueUnits',params.k_CXCL12_deg.Units, 'Notes', 'CXCL12 degradation rate');
k_CXCL12_deg.UserData.Source = params.k_CXCL12_deg.Notes;
    k_CXCL12_deg.UserData.derivedFrom = params.k_CXCL12_deg.derivedFrom;

CXCL12_50_Texcl = addparameter(model,'CXCL12_50_Texcl',params.CXCL12_50_Texcl.Value,'ValueUnits',params.CXCL12_50_Texcl.Units, 'Notes', 'EC50 for CXCL12-mediated T cell exclusion');
CXCL12_50_Texcl.UserData.Source = params.CXCL12_50_Texcl.Notes;
    CXCL12_50_Texcl.UserData.derivedFrom = params.CXCL12_50_Texcl.derivedFrom;

% IL-6 parameters (iCAF, cancer-cell, TAM sources — van Duijneveldt 2020)
p = addparameter(model,'k_IL6_sec_iCAF',params.k_IL6_sec_iCAF.Value,'ValueUnits',params.k_IL6_sec_iCAF.Units, 'Notes', 'IL-6 secretion rate by iCAFs');
p.UserData.Source = params.k_IL6_sec_iCAF.Notes;
    p.UserData.derivedFrom = params.k_IL6_sec_iCAF.derivedFrom;

p = addparameter(model,'k_IL6_sec_C',params.k_IL6_sec_C.Value,'ValueUnits',params.k_IL6_sec_C.Units, 'Notes', 'IL-6 secretion rate by PDAC cancer cells');
p.UserData.Source = params.k_IL6_sec_C.Notes;
    p.UserData.derivedFrom = params.k_IL6_sec_C.derivedFrom;

p = addparameter(model,'k_IL6_sec_TAM',params.k_IL6_sec_TAM.Value,'ValueUnits',params.k_IL6_sec_TAM.Units, 'Notes', 'IL-6 secretion rate by TAMs (M1+M2 pooled)');
p.UserData.Source = params.k_IL6_sec_TAM.Notes;
    p.UserData.derivedFrom = params.k_IL6_sec_TAM.derivedFrom;

k_IL6_deg = addparameter(model,'k_IL6_deg',params.k_IL6_deg.Value,'ValueUnits',params.k_IL6_deg.Units, 'Notes', 'IL-6 degradation rate');
k_IL6_deg.UserData.Source = params.k_IL6_deg.Notes;
    k_IL6_deg.UserData.derivedFrom = params.k_IL6_deg.derivedFrom;

IL6_50_MDSC = addparameter(model,'IL6_50_MDSC',params.IL6_50_MDSC.Value,'ValueUnits',params.IL6_50_MDSC.Units, 'Notes', 'EC50 for IL-6 enhancement of MDSC recruitment');
IL6_50_MDSC.UserData.Source = params.IL6_50_MDSC.Notes;
    IL6_50_MDSC.UserData.derivedFrom = params.IL6_50_MDSC.derivedFrom;

IL6_50_M2 = addparameter(model,'IL6_50_M2',params.IL6_50_M2.Value,'ValueUnits',params.IL6_50_M2.Units, 'Notes', 'EC50 for IL-6 promotion of M2 polarization');
IL6_50_M2.UserData.Source = params.IL6_50_M2.Notes;
    IL6_50_M2.UserData.derivedFrom = params.IL6_50_M2.derivedFrom;

% IL-6 autocrine feedback on iCAF phenotype (Biffi 2019)
p = addparameter(model,'IL6_50_iCAF',params.IL6_50_iCAF.Value,'ValueUnits',params.IL6_50_iCAF.Units, 'Notes', 'EC50 for IL-6 autocrine feedback promoting iCAF phenotype');
p.UserData.Source = params.IL6_50_iCAF.Notes;
    p.UserData.derivedFrom = params.IL6_50_iCAF.derivedFrom;

p = addparameter(model,'f_IL6_iCAF',params.f_IL6_iCAF.Value,'ValueUnits',params.f_IL6_iCAF.Units, 'Notes', 'Fold-enhancement of iCAF formation by IL-6 feedback');
p.UserData.Source = params.f_IL6_iCAF.Notes;
    p.UserData.derivedFrom = params.f_IL6_iCAF.derivedFrom;

H_IL6_iCAF = addparameter(model,'H_IL6_iCAF',0,'ValueUnits','dimensionless','ConstantValue',false, ...
    'Notes', 'Hill function for IL-6 autocrine feedback on iCAF phenotype');

% IL-1 parameters (tumor-derived, drives iCAF program)
p = addparameter(model,'k_IL1_sec',params.k_IL1_sec.Value,'ValueUnits',params.k_IL1_sec.Units, 'Notes', 'IL-1alpha secretion rate by cancer cells');
p.UserData.Source = params.k_IL1_sec.Notes;
    p.UserData.derivedFrom = params.k_IL1_sec.derivedFrom;

p = addparameter(model,'k_IL1_deg',params.k_IL1_deg.Value,'ValueUnits',params.k_IL1_deg.Units, 'Notes', 'IL-1alpha degradation rate');
p.UserData.Source = params.k_IL1_deg.Notes;
    p.UserData.derivedFrom = params.k_IL1_deg.derivedFrom;

p = addparameter(model,'IL1_50',params.IL1_50.Value,'ValueUnits',params.IL1_50.Units, 'Notes', 'Basal EC50 for IL-1-driven iCAF formation');
p.UserData.Source = params.IL1_50.Notes;
    p.UserData.derivedFrom = params.IL1_50.derivedFrom;

p = addparameter(model,'n_IL1',params.n_IL1.Value,'ValueUnits','dimensionless', ...
    'Notes', 'Hill coefficient for IL-1-driven iCAF formation');
p.UserData.Source = params.n_IL1.Notes;

p = addparameter(model,'TGFb_50_IL1R1',params.TGFb_50_IL1R1.Value,'ValueUnits',params.TGFb_50_IL1R1.Units, 'Notes', 'TGFb EC50 for IL-1R1 downregulation');
p.UserData.Source = params.TGFb_50_IL1R1.Notes;
    p.UserData.derivedFrom = params.TGFb_50_IL1R1.derivedFrom;

p = addparameter(model,'Emax_IL1R1',params.Emax_IL1R1.Value,'ValueUnits','dimensionless', 'Notes', 'Max fold-shift of IL-1 EC50 by TGFb-driven IL-1R1 repression');
p.UserData.Source = params.Emax_IL1R1.Notes;
    p.UserData.derivedFrom = params.Emax_IL1R1.derivedFrom;

% H_IL1_eff: effective IL-1 signaling (TGFb shifts EC50 rightward by reducing IL-1R1)
% IL1_50_eff = IL1_50 * (1 + Emax_IL1R1 * TGFb/(TGFb_50_IL1R1 + TGFb))
% Saturating form: max shift capped at (1 + Emax_IL1R1)-fold even at extreme TGFb
% Use dimensionless ratio form to avoid SimBiology dimensional analysis error with ^n_IL1
IL1_ratio = addparameter(model,'IL1_ratio',0,'ValueUnits','dimensionless','ConstantValue',false, ...
    'Notes', 'Dimensionless IL-1 ratio: IL1 / effective EC50');
addrule(model, 'IL1_ratio = V_T.IL1 / (IL1_50 * (1 + Emax_IL1R1 * V_T.TGFb/(TGFb_50_IL1R1 + V_T.TGFb)))', 'repeatedAssignment');

H_IL1_eff = addparameter(model,'H_IL1_eff',0,'ValueUnits','dimensionless','ConstantValue',false, ...
    'Notes', 'Effective IL-1 Hill function. TGFb antagonizes by increasing effective EC50 via IL-1R1 repression (saturating).');
addrule(model, 'H_IL1_eff = IL1_ratio^n_IL1 / (1 + IL1_ratio^n_IL1)', 'repeatedAssignment');

% Angiogenic factor contribution (myCAF-derived)
p = addparameter(model,'k_vas_myCAF_sec',params.k_vas_myCAF_sec.Value,'ValueUnits',params.k_vas_myCAF_sec.Units, 'Notes', 'Angiogenic factor secretion rate by myCAFs');
p.UserData.Source = params.k_vas_myCAF_sec.Notes;
    p.UserData.derivedFrom = params.k_vas_myCAF_sec.derivedFrom;

% apCAF-specific parameters
p = addparameter(model,'k_P1_up_apCAF',params.k_P1_up_apCAF.Value,'ValueUnits',params.k_P1_up_apCAF.Units, 'Notes', 'Antigen uptake rate by apCAFs');
p.UserData.Source = params.k_P1_up_apCAF.Notes;
    p.UserData.derivedFrom = params.k_P1_up_apCAF.derivedFrom;

p = addparameter(model,'k_apCAF_Treg',params.k_apCAF_Treg.Value,'ValueUnits',params.k_apCAF_Treg.Units, 'Notes', 'Max Th->Treg conversion rate via apCAF');
p.UserData.Source = params.k_apCAF_Treg.Notes;
    p.UserData.derivedFrom = params.k_apCAF_Treg.derivedFrom;

p = addparameter(model,'K_apCAF_Treg',params.K_apCAF_Treg.Value,'ValueUnits',params.K_apCAF_Treg.Units, 'Notes', 'Half-max apCAF count for Treg induction saturation');
p.UserData.Source = params.K_apCAF_Treg.Notes;
    p.UserData.derivedFrom = params.K_apCAF_Treg.derivedFrom;

p = addparameter(model,'P1_50_apCAF',params.P1_50_apCAF.Value,'ValueUnits',params.P1_50_apCAF.Units, 'Notes', 'EC50 for antigen-dependent Treg induction by apCAFs');
p.UserData.Source = params.P1_50_apCAF.Notes;
    p.UserData.derivedFrom = params.P1_50_apCAF.derivedFrom;

% Backward-compatible aPSC_total parameter (sum of all subtypes)
aPSC_total = addparameter(model,'aPSC_total',0,'ValueUnits','cell','ConstantValue',false, ...
    'Notes', 'Total activated PSC count (iCAF+myCAF+apCAF). Backward compatibility for test statistics.');

% TGFb species, parameters, and base reactions are in cytokine_tcell_module.
% M2 macrophage TGFb secretion is in macrophage_module.

% TGF-β secretion by myCAFs (major source in PDAC)
try
    p = addparameter(model,'k_TGFb_sec_myCAF',params.k_TGFb_sec_myCAF.Value,'ValueUnits',params.k_TGFb_sec_myCAF.Units, 'Notes', 'TGF-β secretion rate by myCAFs');
    p.UserData.Source = params.k_TGFb_sec_myCAF.Notes;
    if isfield(params.k_TGFb_sec_myCAF, 'derivedFrom')
        p.UserData.derivedFrom = params.k_TGFb_sec_myCAF.derivedFrom;
    end
catch
    % Parameter may already exist
end

% TGF-β secretion by myCAFs — bioactive fraction of Bachem 1992 total rate.
% See cytokine_tcell_module notes on f_active_TGFb semantics.
reaction = addreaction(model,'null -> V_T.TGFb');
    set(reaction,'ReactionRate','f_active_TGFb*k_TGFb_sec_myCAF*V_T.myCAF');
    set(reaction,'Notes','Bioactive TGFb secretion by myCAFs (scaled by f_active_TGFb).');

%% Add Reactions - PSC Dynamics

% Encounter resident PSCs as tumor expands into pancreatic tissue
reaction = addreaction(model,'null -> V_T.qPSC');
    set(reaction,'ReactionRate','k_CAF_encounter*V_T*((k_CAF_const-(V_T.qPSC/V_T))/k_CAF_const)');
    set(reaction,'Notes','Encounter resident PSCs as tumor expands into pancreas');

%% Activation: qPSC -> iCAF/myCAF/apCAF
% TGFb drives myCAF; IL-1 (from cancer cells) drives iCAF
% PDGF assumed constitutively saturating in PDAC TME (matrix-bound, see DEVLOG)
% apCAF activation is constitutive (not dependent on TGFb/IL-1)

% qPSC -> myCAF (TGFb-driven, Biffi 2019)
reaction = addreaction(model,'V_T.qPSC -> V_T.myCAF');
    set(reaction,'ReactionRate','k_PSC_to_myCAF*V_T.qPSC*(V_T.TGFb/(TGFb_50_CAF_act + V_T.TGFb))');
    set(reaction,'Notes','PSC activation to myCAF (TGFb-driven, Biffi 2019)');

% qPSC -> iCAF (IL-1-driven, enhanced by IL-6 autocrine feedback)
reaction = addreaction(model,'V_T.qPSC -> V_T.iCAF');
    set(reaction,'ReactionRate','k_PSC_to_iCAF*V_T.qPSC*H_IL1_eff*(1 + f_IL6_iCAF*H_IL6_iCAF)');
    set(reaction,'Notes','PSC activation to iCAF (IL-1-driven + IL-6 feedback)');

% qPSC -> apCAF (constitutive low rate, Elyada 2019)
reaction = addreaction(model,'V_T.qPSC -> V_T.apCAF');
    set(reaction,'ReactionRate','k_PSC_to_apCAF*V_T.qPSC');
    set(reaction,'Notes','PSC activation to apCAF (constitutive low rate, Elyada 2019)');

%% Interconversion (iCAF <-> myCAF plasticity, Biffi 2019)

% iCAF -> myCAF (TGFb-driven)
reaction = addreaction(model,'V_T.iCAF -> V_T.myCAF');
    set(reaction,'ReactionRate','k_iCAF_to_myCAF*V_T.iCAF*(V_T.TGFb/(TGFb_50_CAF_act + V_T.TGFb))');
    set(reaction,'Notes','iCAF->myCAF interconversion (TGFb-driven plasticity)');

% myCAF -> iCAF (IL-1-driven, enhanced by IL-6 autocrine feedback)
reaction = addreaction(model,'V_T.myCAF -> V_T.iCAF');
    set(reaction,'ReactionRate','k_myCAF_to_iCAF*V_T.myCAF*H_IL1_eff*(1 + f_IL6_iCAF*H_IL6_iCAF)');
    set(reaction,'Notes','myCAF->iCAF interconversion (IL-1-driven + IL-6 feedback)');

%% Proliferation (logistic, subtype-partitioned carrying capacity)
% Total stromal carrying-capacity budget: f_stroma_max*C_total + K_stiff_niche*H_stiff_fib
% Each subtype's cap = (share / sum_shares) * total_cap. Normalizing by
% sum_shares makes the partition a simplex — total CAF cap stays at the
% literature-anchored cap_total regardless of how independent share priors
% sample. Without normalization, share-sums < 1 shrink total CAF biomass,
% reducing collagen/stiffness and crashing evolve_to_diagnosis at θ where
% myCAF can't reach the cancer carrying-capacity needed for the 3.85 cm
% target. Logistic saturation acts on each subtype's own count (V_T.<sub>),
% not on aPSC_total — this eliminates the winner-take-all artifact the
% previous shared-cap form produced (more apCAF crowdout myCAF/iCAF,
% ↓collagen, ↑tumor — see #129 / counterfactual sweep 2026-05-01).
% PDGF Hill function removed — proliferation rates represent effective
% in vivo rates at physiological PDGF levels (constitutively saturating
% in PDAC TME).

% myCAF proliferation. Cap = (1 - f_apCAF_of_total) * (1 - f_iCAF_of_non_apCAF) * cap_total
reaction = addreaction(model,'null -> V_T.myCAF');
    set(reaction,'ReactionRate','k_myCAF_prolif*V_T.myCAF*(1 - V_T.myCAF/((1 - f_apCAF_of_total)*(1 - f_iCAF_of_non_apCAF)*(f_stroma_max*C_total + K_stiff_niche*H_stiff_fib) + cell))');
    set(reaction,'Notes','myCAF proliferation: logistic on subtype-partitioned cap (stick-breaking simplex)');

% iCAF proliferation. Cap = (1 - f_apCAF_of_total) * f_iCAF_of_non_apCAF * cap_total
reaction = addreaction(model,'null -> V_T.iCAF');
    set(reaction,'ReactionRate','k_iCAF_prolif*V_T.iCAF*(1 - V_T.iCAF/((1 - f_apCAF_of_total)*f_iCAF_of_non_apCAF*(f_stroma_max*C_total + K_stiff_niche*H_stiff_fib) + cell))');
    set(reaction,'Notes','iCAF proliferation: logistic on subtype-partitioned cap (stick-breaking simplex)');

% apCAF proliferation. Cap = f_apCAF_of_total * cap_total
reaction = addreaction(model,'null -> V_T.apCAF');
    set(reaction,'ReactionRate','k_apCAF_prolif*V_T.apCAF*(1 - V_T.apCAF/(f_apCAF_of_total*(f_stroma_max*C_total + K_stiff_niche*H_stiff_fib) + cell))');
    set(reaction,'Notes','apCAF proliferation: logistic on subtype-partitioned cap (stick-breaking simplex; Elyada 2019)');

%% Death reactions

% qPSC death upon tumor eradication
reaction = addreaction(model,'V_T.qPSC -> null');
    set(reaction,'ReactionRate','k_cell_clear*V_T.qPSC*(K_C2_recruit/(C_total^2 + K_C2_recruit))');
    set(reaction,'Notes','qPSC clearance upon tumor eradication');

% Activated CAF clearance upon tumor eradication
% Modulated by (1-H_stiff_fib): stiff ECM sustains CAFs via mechanotransduction
% niche even when cancer cells are gone (fibrotic scar persistence)
reaction = addreaction(model,'V_T.iCAF -> null');
    set(reaction,'ReactionRate','k_cell_clear*V_T.iCAF*(K_C2_recruit/(C_total^2 + K_C2_recruit))*(1 - H_stiff_fib)');
    set(reaction,'Notes','iCAF clearance upon tumor eradication (suppressed by stiff ECM niche)');

reaction = addreaction(model,'V_T.myCAF -> null');
    set(reaction,'ReactionRate','k_cell_clear*V_T.myCAF*(K_C2_recruit/(C_total^2 + K_C2_recruit))*(1 - H_stiff_fib)');
    set(reaction,'Notes','myCAF clearance upon tumor eradication (suppressed by stiff ECM niche)');

reaction = addreaction(model,'V_T.apCAF -> null');
    set(reaction,'ReactionRate','k_cell_clear*V_T.apCAF*(K_C2_recruit/(C_total^2 + K_C2_recruit))*(1 - H_stiff_fib)');
    set(reaction,'Notes','apCAF clearance upon tumor eradication (suppressed by stiff ECM niche)');

% Constitutive death of qPSC
reaction = addreaction(model,'V_T.qPSC -> null');
    set(reaction,'ReactionRate','k_qpsc_death*V_T.qPSC');
    set(reaction,'Notes','Constitutive death of quiescent PSCs');

% Constitutive death of iCAF
reaction = addreaction(model,'V_T.iCAF -> null');
    set(reaction,'ReactionRate','k_iCAF_death*V_T.iCAF');
    set(reaction,'Notes','Constitutive death of iCAFs');

% Constitutive death of myCAF
reaction = addreaction(model,'V_T.myCAF -> null');
    set(reaction,'ReactionRate','k_myCAF_death*V_T.myCAF');
    set(reaction,'Notes','Constitutive death of myCAFs');

% Constitutive death of apCAF
reaction = addreaction(model,'V_T.apCAF -> null');
    set(reaction,'ReactionRate','k_apCAF_death*V_T.apCAF');
    set(reaction,'Notes','Constitutive death of apCAFs');

%% ECM Dynamics

% Collagen secretion by myCAFs (qPSC secretion removed as negligible <1%)
% Basal fraction f_col_basal is TGFb-independent; remainder is TGFb-driven
% Saturation: logistic (Verhulst) damper (1 - phi_collagen/phi_col_max) →
% secretion shuts off cleanly at the physical packing ceiling phi_col_max,
% structurally bounding phi below the packing limit no matter how large the
% myCAF source grows (audit m2-A-FIB-02). Replaces the (1 - phi_collagen)^2
% quadratic damper, whose only hard ceiling was phi=1 (100% collagen): under
% sustained myCAF expansion (post-therapy fibrotic scar) the quadratic
% attractor drifts toward 1. The logistic form makes the ceiling an explicit,
% literature-anchorable constant (phi_col_max). At the untreated-diagnosis
% attractor (phi well below phi_col_max) the two forms nearly coincide; the
% difference is the post-therapy / high-myCAF scar regime.
reaction = addreaction(model,'null -> V_T.collagen');
    set(reaction,'ReactionRate','k_col_myCAF_sec*(1 - phi_collagen/phi_col_max)*V_T.myCAF*(f_col_basal + (1 - f_col_basal)*V_T.TGFb/(TGFb_50_col_sec + V_T.TGFb))');
    set(reaction,'Notes','Collagen secretion by myCAFs (logistic (1-phi/phi_col_max) cap, f_col_basal + (1-f_col_basal)*H_TGFb_col)');

% Collagen degradation (constitutive + M2 macrophage MMP-dependent)
reaction = addreaction(model,'V_T.collagen -> null');
    set(reaction,'ReactionRate','(k_col_deg + k_MMP_M2 * V_T.Mac_M2 / V_T * f_nascent) * V_T.collagen');
    set(reaction,'Notes','Collagen degradation: constitutive turnover + M2 MMP activity gated by f_nascent (LOX-crosslinking shield)');

% PDGF dynamics removed (species not modeled, see DEVLOG 2026-03-20)

%% CXCL12 Dynamics (T cell exclusion, iCAF-derived per Elyada 2019/Ogawa 2021)

% Cancer-derived CXCL12 parameter
k_CXCL12_sec_cancer = addparameter(model,'k_CXCL12_sec_cancer',params.k_CXCL12_sec_cancer.Value,'ValueUnits',params.k_CXCL12_sec_cancer.Units, 'Notes', 'CXCL12 secretion rate by tumor cells');
k_CXCL12_sec_cancer.UserData.Source = params.k_CXCL12_sec_cancer.Notes;
    k_CXCL12_sec_cancer.UserData.derivedFrom = params.k_CXCL12_sec_cancer.derivedFrom;

% CXCL12 secretion by iCAFs (reassigned from myCAF: scRNA-seq shows CXCL12 is iCAF marker)
reaction = addreaction(model,'null -> V_T.CXCL12');
    set(reaction,'ReactionRate','k_CXCL12_sec_iCAF*V_T.iCAF');
    set(reaction,'Notes','CXCL12 secretion by iCAFs (T cell exclusion, Elyada 2019, Ogawa 2021)');

% CXCL12 secretion by tumor cells
reaction = addreaction(model,'null -> V_T.CXCL12');
    set(reaction,'ReactionRate','k_CXCL12_sec_cancer*C_total');
    set(reaction,'Notes','CXCL12 secretion by PDAC tumor cells (Feig et al. 2013)');

% CXCL12 degradation
reaction = addreaction(model,'V_T.CXCL12 -> null');
    set(reaction,'ReactionRate','k_CXCL12_deg*V_T.CXCL12*V_T');
    set(reaction,'Notes','CXCL12 degradation in tumor');

%% IL-6 Dynamics (inflammatory/immunosuppressive — iCAF, cancer-cell, TAM sources)

% IL-6 secretion by iCAFs
reaction = addreaction(model,'null -> V_T.IL6');
    set(reaction,'ReactionRate','k_IL6_sec_iCAF*V_T.iCAF');
    set(reaction,'Notes','IL-6 secretion by iCAFs (drives MDSC recruitment and M2 polarization)');

% IL-6 secretion by cancer cells (van Duijneveldt 2020 DOI:10.1042/CS20191211:
% PDAC cell lines exhibit variable IL-6 expression, consistently higher than
% normal epithelium and generally lower than CAFs).
reaction = addreaction(model,'null -> V_T.IL6');
    set(reaction,'ReactionRate','k_IL6_sec_C*C_total');
    set(reaction,'Notes','IL-6 secretion by PDAC cancer cells (van Duijneveldt 2020 DOI:10.1042/CS20191211)');

% IL-6 secretion by tumor-associated macrophages, M1+M2 pooled (van Duijneveldt
% 2020 DOI:10.1042/CS20191211: TAMs identified as IL-6 producers; IL-6-KO
% myeloid mouse model shows causal contribution to PanIN progression).
reaction = addreaction(model,'null -> V_T.IL6');
    set(reaction,'ReactionRate','k_IL6_sec_TAM*(V_T.Mac_M1 + V_T.Mac_M2)');
    set(reaction,'Notes','IL-6 secretion by TAMs, M1+M2 pooled (van Duijneveldt 2020 DOI:10.1042/CS20191211)');

% IL-6 degradation
reaction = addreaction(model,'V_T.IL6 -> null');
    set(reaction,'ReactionRate','k_IL6_deg*V_T.IL6*V_T');
    set(reaction,'Notes','IL-6 degradation in tumor');

%% IL-1 Dynamics (tumor-derived, drives iCAF program)

% IL-1alpha secretion by cancer cells
reaction = addreaction(model,'null -> V_T.IL1');
    set(reaction,'ReactionRate','k_IL1_sec*C_total');
    set(reaction,'Notes','IL-1alpha secretion by cancer cells');

% IL-1alpha degradation
reaction = addreaction(model,'V_T.IL1 -> null');
    set(reaction,'ReactionRate','k_IL1_deg*V_T.IL1*V_T');
    set(reaction,'Notes','IL-1alpha degradation in tumor');

%% CCL5 Secretion by iCAFs (moved from CCL5_Treg_module)
% CCL5 is inflammatory -> attributed to iCAFs

% CCL5 secretion parameter (iCAF-derived)
p = addparameter(model,'k_CCL5_sec_iCAF',params.k_CCL5_sec_iCAF.Value,'ValueUnits',params.k_CCL5_sec_iCAF.Units, 'Notes', 'CCL5 secretion rate by iCAFs');
p.UserData.Source = params.k_CCL5_sec_iCAF.Notes;
    p.UserData.derivedFrom = params.k_CCL5_sec_iCAF.derivedFrom;

% Note: CCL5 species is created by CCL5_Treg_module. This reaction is added
% after CCL5 species exists because fibroblast_module runs after CCL5_Treg_module
% in assembly. If CCL5 species doesn't exist yet, skip gracefully.
if ~isempty(sbioselect(model, 'Type', 'species', 'Name', 'CCL5'))
    reaction = addreaction(model,'null -> V_T.CCL5');
        set(reaction,'ReactionRate','k_CCL5_sec_iCAF*V_T.iCAF');
        set(reaction,'Notes','CCL5 secretion by iCAFs (inflammatory chemokine, Treg recruitment)');
end

%% apCAF Tolerogenic Antigen Presentation (Elyada 2019)

% Reaction A: Antigen sequestration by apCAFs
% apCAFs take up P1 but do NOT process it into productive T cell activation - it's a sink
% Competes with professional APC uptake (k_up * V_T.APC * V_T.P1 * V_T)
if ~isempty(sbioselect(model, 'Type', 'species', 'Name', 'P1'))
    reaction = addreaction(model,'V_T.P1 -> null');
        set(reaction,'ReactionRate','k_P1_up_apCAF*V_T.apCAF*V_T.P1*V_T');
        set(reaction,'Notes','Antigen sequestration by apCAFs (competes with professional APC uptake, Elyada 2019)');
end

% Reaction B: Tolerogenic Th -> Treg conversion by apCAFs
% ADDITIONAL to existing TGFb-dependent Th->Treg pathway in Th_module
% Creates distinct antigen-dependent, cell-contact-dependent tolerance circuit
% H_P1_apCAF rule for antigen-dependent Treg induction
if ~isempty(sbioselect(model, 'Type', 'species', 'Name', 'P1')) && ...
   ~isempty(sbioselect(model, 'Type', 'species', 'Name', 'Th'))
    H_P1_apCAF = addparameter(model,'H_P1_apCAF',0,'ValueUnits','dimensionless','ConstantValue',false, ...
        'Notes', 'Hill function for antigen-dependent apCAF Treg induction');
    addrule(model, 'H_P1_apCAF = V_T.P1/(V_T.P1 + P1_50_apCAF)', 'repeatedAssignment');

    reaction = addreaction(model,'V_T.Th -> V_T.Treg');
        set(reaction,'ReactionRate','k_apCAF_Treg*V_T.Th*(V_T.apCAF/(V_T.apCAF + K_apCAF_Treg))*H_P1_apCAF');
        set(reaction,'Notes','Tolerogenic Th->Treg conversion by apCAFs (antigen-dependent, Elyada 2019)');
end

%% Add rules for Hill functions used by immune modules

% CXCL12-mediated T cell exclusion (used by Teff_module)
try
    addrule(model,'H_CXCL12_Texcl = V_T.CXCL12/(CXCL12_50_Texcl + V_T.CXCL12)','repeatedAssignment');
catch
end

% IL-6-mediated MDSC recruitment (used by MDSC_module)
try
    addrule(model,'H_IL6_MDSC = V_T.IL6/(IL6_50_MDSC + V_T.IL6)','repeatedAssignment');
catch
end

% IL-6-mediated M2 polarization (used by macrophage_module)
try
    addrule(model,'H_IL6_M2 = V_T.IL6/(IL6_50_M2 + V_T.IL6)','repeatedAssignment');
catch
end

% IL-6 autocrine feedback on iCAF phenotype
% IL-1 from tumor cells initiates NF-kB -> IL-6 -> JAK/STAT3 -> iCAF program
% IL-1 is explicit (V_T.IL1 species); this captures the downstream autocrine
% loop where iCAF-derived IL-6 reinforces iCAF identity
addrule(model,'H_IL6_iCAF = V_T.IL6/(IL6_50_iCAF + V_T.IL6)','repeatedAssignment');

%% VEGF Contribution (myCAF-derived)

if ~isempty(sbioselect(model, 'Name', 'VEGF'))
    reaction = addreaction(model,'null -> V_T.VEGF');
        set(reaction,'ReactionRate','k_vas_myCAF_sec*V_T.myCAF');
        set(reaction,'Notes','Angiogenic factor secretion by myCAFs (complements M2 macrophage secretion)');
end

%% Rules

% phi_collagen rule is defined above (near parameter declaration)

% aPSC_total backward compatibility (sum of all CAF subtypes)
addrule(model,'aPSC_total = V_T.iCAF + V_T.myCAF + V_T.apCAF','repeatedAssignment');

% --- V_T volume rule: bare-additive (NO (1 - phi_collagen) packing factor) ---
% V_T = V_Tmin + cell_volumes/Ve_T + V_T.collagen/rho_collagen. Cells and
% collagen accumulate independently; collagen never squeezes the cell terms.
%
% This deliberately does NOT apply the (1 - phi_collagen) packing-saturation
% factor on the cell contributions (audit finding V9 / GitHub #229). An earlier
% attempt to install that factor WHILE normalizing phi_collagen against V_T
% created a circular dependency (V_T -> phi_collagen -> V_T) and a runaway
% (phi_collagen amplified as V_T shrank, pushing H_pore_*, H_stiff_*, and the
% C_max collagen barrier past their calibration domains) — see the phi_collagen
% redefinition comment above (~L177) and notes/calibration/
% untreated_tension_analysis_2026-04-28.md. The historical stromal_fraction
% mismatch (pp_median 0.94 vs obs 0.67) that motivated a packing factor was
% instead resolved by (a) the bare-volume phi_collagen normalization and (b) the
% logistic collagen-secretion damper (1 - phi/phi_col_max). stromal_fraction is
% now non-binding (reach_rate ~0.78 in figures/sbi_multi), so V9 is low-priority:
% re-introducing a V_T packing factor is the first step of the V_T<->C_max
% volume-budget unification (#229) and must respect the bare-normalization lesson
% — do not add it in isolation.
%
% Replaces (rather than appends to) the assembled V_T rule from earlier modules
% so the rule is authoritative for all cell types.
model_rules = get(model,'Rules');
volume_rule = model_rules(1);
set(volume_rule, 'Rule', ...
    ['V_T = V_Tmin + ' ...
     '((C_x+C_total)*vol_cell+(CD8_exh+CD8_pex+Th_exh+T_total)*vol_Tcell' ...
     '+M_total*vol_Mcell' ...
     '+V_T.qPSC*vol_qPSCcell+V_T.iCAF*vol_iCAFcell' ...
     '+V_T.myCAF*vol_myCAFcell+V_T.apCAF*vol_apCAFcell)/Ve_T + ' ...
     'V_T.collagen/rho_collagen']);

%% Clean up legacy parameters (if present)
idx = [];
for i = 1:length(model.parameters)
    if strcmp(model.parameters(i).Name, 'k_c')
        idx = [idx i];
    elseif strcmp(model.parameters(i).Name, 'DAMPs')
        idx = [idx i];
    elseif strcmp(model.parameters(i).Name, 'c50')
        idx = [idx i];
    elseif strcmp(model.parameters(i).Name, 'c0')
        idx = [idx i];
    end
end
if ~isempty(idx)
    delete(model.parameters(idx))
end

idx = [];
for i = 1:length(model.species)
    if strcmp(model.species(i).Name, 'c')
        idx = [idx i];
    end
end
if ~isempty(idx)
    delete(model.species(idx))
end

end


----- FILE: core/modules/antigen_module.m (197 lines) -----
% Antigen Module
%
% Models antigen presentation on APCs
%
% Requirements: cancer_module, Tcell_module and APC_module
%
% Inputs: model   -- SimBiology model object with four compartments
%         ID      -- T cell-antigen ID number [must be unique]
%         params  -- object containing model parameter Values, Units, and Notes:
%                    - N_MHC--number of types of MHC molecules
%                    - MHC_T--total amount of MHC per area
%                    - kin--rate of MHC internalization
%                    - kout--rate of MHC exernalization
%                    - V_e--endosomal volume
%                    - A_e--endosomal surface area
%                    - A_s--APC surface area
%                    - k_up--rate of antigen uptake by APCs
%                    - k_xP_deg--rate of extracellular antigen degradation
%                    - k_P_deg--rate of endosomal antigen degradation
%                    - k_p_deg--rate of endosomal epitope degradation
%                    - k_on--rate of antigen_MHC binding
%                    - p_50--epitope concentration for half-maximal T cell activation
%         antigen -- antigen structure
%
% Outputs: model -- SimBiology model object with new antigen module


function model = antigen_module(model,ID,params,antigen)

% Names
antigen_name = ['P' ID];
epitope_name = ['p' ID];
Tcell_name = ['T' ID];

% Get Number of T Cell Clones
nTcells = howManyClones(model);

% Add MHCs on First Call
N_MHC = params.N_MHC.Value;
if (length(model.Compartment)<5) % there should be 4 compartments before this module is added
    first_call = true;
else
    first_call = false;
end
if (first_call)
    % Add Endosomal And Surface Compartments
    comp = addcompartment(model,'V_e',params.V_e.Value,'CapacityUnits',params.V_e.Units);
        set(comp,'Notes','APC endosomal compartment');
        comp.UserData.Source = params.V_e.Notes;
        comp.UserData.derivedFrom = params.V_e.derivedFrom;
    comp = addcompartment(model,'A_e',params.A_e.Value,'CapacityUnits',params.A_e.Units);
        set(comp,'Notes','APC endosomal surface compartment');
        comp.UserData.Source = params.A_e.Notes;
        comp.UserData.derivedFrom = params.A_e.derivedFrom;
    comp = addcompartment(model,'A_s',params.A_s.Value,'CapacityUnits',params.A_s.Units);
        set(comp,'Notes','APC surface compartment');
        comp.UserData.Source = params.A_s.Notes;
        comp.UserData.derivedFrom = params.A_s.derivedFrom;

    % Add Translocation Rates
    kin = addparameter(model,'kin',params.kin.Value,'ValueUnits',params.kin.Units, 'Notes', 'Rate of MHC internalization ');
    kin.UserData.Source = params.kin.Notes;
        kin.UserData.derivedFrom = params.kin.derivedFrom;
    kout = addparameter(model,'kout',params.kout.Value,'ValueUnits',params.kout.Units, 'Notes', 'Rate of MHC externalization ');
    kout.UserData.Source = params.kout.Notes;
        kout.UserData.derivedFrom = params.kout.derivedFrom;

    % Add MHCs
    for i = 1:N_MHC
        model = MHC_module(model,i,params.MHC_T);
    end
end

% Add Antigen and Epitope
Pf = addspecies(model.Compartment(3),'P',1e-18,'InitialAmountUnits','molarity', 'Notes', ['Concentration of  free antigen (' antigen_name ') in the LN compartment']);
Pe = addspecies(model.Compartment(5),'P',1e-18,'InitialAmountUnits','molarity', 'Notes', ['Concentration of antigen ' antigen_name ' in the APC endosomes']);
p = addspecies(model.Compartment(5),'p',1e-18,'InitialAmountUnits','molarity', 'Notes', ['Concentration of epitope ' antigen_name ' in the APC endosomes']);

% Add Parameters
k_up = addparameter(model,'k_up',params.k_up.Value,'ValueUnits',params.k_up.Units, 'Notes', 'Rate of antigen uptake by APCs ');
k_up.UserData.Source = params.k_up.Notes;
    k_up.UserData.derivedFrom = params.k_up.derivedFrom;
k_xP_deg = addparameter(model,'k_xP_deg', params.k_xP_deg.Value,'ValueUnits',params.k_xP_deg.Units, 'Notes', 'Rate of extracellular antigen degradation ');
k_xP_deg.UserData.Source = params.k_xP_deg.Notes;
    k_xP_deg.UserData.derivedFrom = params.k_xP_deg.derivedFrom;
k_P_deg = addparameter(model,'k_P_deg',params.k_P_deg.Value,'ValueUnits',params.k_P_deg.Units, 'Notes', 'Rate of endosomal antigen degradation ');
k_P_deg.UserData.Source = params.k_P_deg.Notes;
    k_P_deg.UserData.derivedFrom = params.k_P_deg.derivedFrom;
k_p_deg = addparameter(model,'k_p_deg',params.k_p_deg.Value,'ValueUnits',params.k_p_deg.Units, 'Notes', 'Rate of endosomal epitope degradation ');
k_p_deg.UserData.Source = params.k_p_deg.Notes;
    k_p_deg.UserData.derivedFrom = params.k_p_deg.derivedFrom;
k_on = addparameter(model,'k_on',params.k_on.Value,'ValueUnits',params.k_on.Units, 'Notes', 'Rate of antigen-MHC binding ');
k_on.UserData.Source = params.k_on.Notes;
    k_on.UserData.derivedFrom = params.k_on.derivedFrom;
for i = 1:N_MHC
    k_d = addparameter(model,['k_' antigen_name '_d' num2str(i)],antigen.kd(i).Value,'ValueUnits',antigen.kd(i).Units, 'Notes', 'Antigen-MHC dissociation constant');
    k_d.UserData.Source = antigen.kd(i).Notes;
end
p_50 = addparameter(model,[epitope_name '_50'],params.p_50.Value,'ValueUnits',params.p_50.Units, 'Notes', 'Epitope concentration for half-maximal T cell activation');
p_50.UserData.Source = params.p_50.Notes;
p_50.UserData.derivedFrom = params.p_50.derivedFrom;
k_dep = antigen_rate(model,ID,antigen.cancers,antigen.concentration,nTcells);

% Add Reactions
% Antigen
% Antigen Source
reaction = addreaction(model,'null -> V_T.P');
    set(reaction,'ReactionRate',k_dep);
    set(reaction,'Notes','Antigen deposition from dying cancer cells');
% Free Antigen Degradation
reaction = addreaction(model,'V_T.P -> null');
    set(reaction,'ReactionRate','k_xP_deg*V_T.P*V_T');
    set(reaction,'Notes','Free antigen degradation');
% Antigen Uptake by mAPCs
reaction = addreaction(model,'V_T.P -> null');
    set(reaction,'ReactionRate','k_up*APC_total_T*V_T.P*V_T');
    set(reaction,'Notes','Antigen uptake by all DC subtypes (cDC1+cDC2)');
reaction = addreaction(model,'null -> V_e.P');
    set(reaction,'ReactionRate','k_up*cell*V_T.P*V_e');
    set(reaction,'Notes','Antigen uptake by mature antigen presenting cells');
% Antigen Degradation in APC Endosomes
reaction = addreaction(model,'V_e.P -> V_e.p');
    set(reaction,'ReactionRate','k_P_deg*V_e.P*V_e');
    set(reaction,'Notes','Antigen degradation in APC endosomes');
% Epitope
reaction = addreaction(model,'V_e.p -> null');
    set(reaction,'ReactionRate','k_p_deg*V_e.p*V_e');
    set(reaction,'Notes','Epitope degradation in APC endosomes');
% MHC-Epitope Complexes
for i = 1:N_MHC
    Mp_e = addspecies(model.Compartment(6),'Mp',1e-6,'InitialAmountUnits',params.MHC_T.Units, 'Notes', 'Antigen-MHC complex');
    Mp_s = addspecies(model.Compartment(7),'Mp',1e-6,'InitialAmountUnits',params.MHC_T.Units, 'Notes', 'Antigen-MHC complex');
    % Binding in Endosome
    reaction = addreaction(model,['V_e.p + A_e.M' num2str(i) ' -> A_e.Mp']);
        set(reaction,'ReactionRate',['k_on*V_e.p*A_e.M' num2str(i) '*A_e']);
        set(reaction,'Notes','Antigen-MHC binding in endosome');
    % Unbinding in Endosome
    reaction = addreaction(model,['A_e.Mp -> V_e.p + A_e.M' num2str(i)]);
        set(reaction,'ReactionRate',['k_' antigen_name '_d' num2str(i) '*k_on*A_e.Mp*A_e']);
        set(reaction,'Notes','Antigen-MHC unbinding in endosome');
    % Unbinding on Surface
    reaction = addreaction(model,['A_s.Mp -> A_s.M' num2str(i)]);
        set(reaction,'ReactionRate',['k_' antigen_name '_d' num2str(i) '*k_on*A_s.Mp*A_s']);
        set(reaction,'Notes','Antigen-MHC unbinding on APC surface');
    % Antigen-MHC Translocation
    reaction = addreaction(model,'A_e.Mp -> A_s.Mp');
        set(reaction,'ReactionRate','kout*A_e.Mp*A_e');
%         set(reaction,'ReactionRate','kout*A_e.Mp*A_e - kin*A_s.Mp*A_s');
        set(reaction,'Notes','Antigen-MHC translocation');
    rename(Mp_e,['M' num2str(i) epitope_name]);
    rename(Mp_s,['M' num2str(i) epitope_name]);
end

% Determine if checkpoint sizes have been defined
first_call = true;
try % see if synapse exist
    parameter = addparameter(model,'A_syn' ,params.A_syn.Value ,'ValueUnits',params.A_syn.Units, 'Notes', 'Surface area of the synapse ');
    parameter.UserData.Source = params.A_syn.Notes;
    parameter.UserData.derivedFrom = params.A_syn.derivedFrom;
catch
    first_call = false;
    % A_syn already added by another module - this is expected
end
if first_call
% Add surface areas
parameter = addparameter(model,'A_Tcell' ,params.A_Tcell.Value ,'ValueUnits',params.A_Tcell.Units, 'Notes', 'Surface area of the T cell ');
parameter.UserData.Source = params.A_Tcell.Notes;
    parameter.UserData.derivedFrom = params.A_Tcell.derivedFrom;
parameter = addparameter(model,'A_cell' ,params.A_cell.Value ,'ValueUnits',params.A_cell.Units, 'Notes', 'Surface area of the Cancer cell ');
parameter.UserData.Source = params.A_cell.Notes;
    parameter.UserData.derivedFrom = params.A_cell.derivedFrom;
parameter = addparameter(model,'A_APC' ,params.A_APC.Value ,'ValueUnits',params.A_APC.Units, 'Notes', 'Surface area of the APC ');
parameter.UserData.Source = params.A_APC.Notes;
    parameter.UserData.derivedFrom = params.A_APC.derivedFrom;
end

% Update Hill Function for Antigens
if ID == '0'
    % Adds TCR kinetic proofreading or receptor occupancy to the model for Treg
    % model = TCR_RO_module(model,ID,params);
    model = TCR_KPR_module(model,ID,params);
else
    % Adds TCR kinetic proofreading to the model for Teff
    %(it only works with 1 MHC at the moment)
    model = TCR_KPR_module(model,ID,params);
    % model = TCR_RO_module(model,ID,params);
end

% Rename Objects with 'species_name'
rename(Pf,antigen_name);
rename(Pe,antigen_name);
rename(p,epitope_name);
rename(k_up,['k_' antigen_name '_up']);
rename(k_xP_deg,['k_x' antigen_name '_deg']);
rename(k_P_deg,['k_' antigen_name '_deg']);
rename(k_p_deg,['k_' epitope_name '_deg']);
rename(k_on,['k_' antigen_name '_on']);


----- FILE: core/modules/antigen_rate.m (64 lines) -----
% Function to generate object with default model parameters
%
% Inputs: model   -- SimBiology model object
%         ID      -- T cell-antigen ID number
%         cancers -- cell array of string containing cancer names
%         P_C     -- parameter array (same length as 'cancers') of antigen concentrations per cancer cell
%         nTcells -- number of cytotoxic T cell clones in model
%
% Output: rate    -- string containing rate of antigen release from dying cancer cells


function rate = antigen_rate(model,ID,cancers,P_C,nTcells)

% Parse Inputs
P = ['P' ID];
C = cancers;

% Add Antigen Concentrations to Model
for i = 1:length(P_C)
    param = addparameter(model,[P '_' C{i}],P_C(i).Value,'ValueUnits',P_C(i).Units, 'Notes', ['Concentration of ' P ' in ' C{i}]);
    param.UserData.Source = P_C(i).Notes;
end

% Antigen-release rate is driven by R_Tcell, the model-wide cancer-killing-rate
% accumulator (declared in simbio_init.m as a repeatedAssignment). Every killing
% module appends its contribution to R_Tcell during assembly: baseline death +
% therapy + CTL killing (Teff_module), M1 macrophage phagocytosis
% (macrophage_module), and NK killing (NK_module). Referencing R_Tcell BY NAME
% here -- rather than string-matching the CTL killing reaction at assembly time,
% as this function used to (matched only 'k_C_Tcell_eff') -- makes antigen release:
%   (1) COMPLETE: it now includes macrophage + NK killing, which the old
%       k_C_Tcell_eff-only scan missed entirely. Those reactions are also assembled
%       AFTER antigen_module, so an assembly-time scan here could NEVER have seen
%       them regardless of the search string (the "assembly order" bug). A by-name
%       reference resolves against the fully-appended rule at simulation time.
%   (2) CONSISTENT with H_HMGB1 (APC_module), which already keys DC maturation off
%       this same R_Tcell -- so the antigen-release and DAMP arms of immunogenic
%       killing can no longer disagree (mac/NK-killed cells released DAMPs but,
%       inconsistently, no antigen).
% R_Tcell already includes the baseline death + therapy term (Teff_module's append
% is '(k_Ci_death+k_Ci_therapy)*Ci + k_C_Tcell_eff*Ci'), so it is NOT added again
% here -- P_Ci*R_Tcell is the complete per-clone antigen flux.
% NOTE: R_Tcell is a single model-wide sum over ALL cancer killing, so P_Ci*R_Tcell
% is exact for the single antigen-bearing cancer clone (C1) the model uses. If
% multiple cancer types with DISTINCT antigen concentrations P_Ci were ever
% activated, antigen release would need per-cancer kill accumulators (R_Tcell_Ci)
% instead of the global R_Tcell. (mechanism-audit consensus #6, 2026-06-04)
rate = '';
for i = 1:length(C)
    if strcmp(rate,'')
        rate = sprintf('%s_%s*R_Tcell', P, C{i});        % P_Ci * R_Tcell
    else
        rate = sprintf('%s+%s_%s*R_Tcell', rate, P, C{i});
    end
end
% Map antigen ID to the new parameter naming convention
if strcmp(ID, '0')
    n_clones_param = 'n_CD4_clones';  % self-antigen clone diversity (shared CD4 pool)
elseif strcmp(ID, '1')  
    n_clones_param = 'n_CD8_clones';  % tumor antigens (renamed from n_clones_tum)
else
    error('Unknown antigen ID: %s. Expected ''0'' (self) or ''1'' (tumor)', ID);
end
rate = [n_clones_param '*(' rate ')'];


----- FILE: core/modules/checkpoint_module.m (455 lines) -----
% Checkpoint Module
%
% Models PD1 and CTLA4 Interactions
%
% Inputs: model       -- simbio model object with four compartments
%         params      -- object containing the default parameters
%         Tname       -- name of the T cell forming the checkpoint synapse
%         Cname       -- name of the cancer or APC cell forming the
%                        checkpoint synapse
%
% Outputs: model -- simbio model object with new PD1 module
%
% Note: This only works for Ti (i >= 1) interaction with APC and Cj. We
% would need to add a check for Tregs if we would like to generalize it to checkpoint
% model of Treg.
%
% KNOWN LIMITATION — Treg CTLA-4 trans-endocytosis (mechanism-audit consensus #8,
% deferred 2026-06-04). This synapse builds a fully DYNAMIC CD28-CD80/CD86 occupancy
% Hill (H_CD28_<Cname>, e.g. H_CD28_APC; SBML assignmentRule, NOT the frozen 0.1 in
% simbio_init.m — that is only the initial value) and models the priming T cell's OWN
% CTLA-4 competing with CD28 for the APC's B7 (CTLA4_CD80, PDL1_CD80_CTLA4 reactions).
% What it does NOT model is Treg-EXTRINSIC trans-endocytosis: Tregs express the highest
% CTLA-4 and physically strip CD80/86 off DCs (Qureshi 2011 Science PMID 21551058),
% depleting the B7 pool available to prime CD8 — a separate cell (Treg) acting on the
% shared DC supply, not the CD8's own checkpoint. The faithful insertion point would be
% the DC B7 supply (APC_CD80_total / APC_CD86_total, molecules per DC, set on the
% synapse via initialAssignment at lines ~272-273): a V_LN.Treg-dependent depletion sink
% there would flow through this existing synapse to lower CD28 occupancy naturally — NOT
% a Hill multiplier on H_CD28_APC (that would collide with the assignmentRule above).
% Deferred as a refinement (Med severity): the costim axis is already dynamic and
% checkpoint-aware, the change is invasive to this binding model, and it interacts with
% the anti-CTLA-4 PK (aCTLA4 already binds CTLA4 in this synapse). See
% notes/model/mechanism_audit_reconciliation.md (#8) for the full adjudication.


function model = checkpoint_module(model,params,Tname,Cname)

% select the right compartment based on cancer or APC
if strcmpi(Cname(1),'C') || strcmpi(Cname,'C1') || strcmpi(Cname,'C2')
    compDrug = model.Compartment(3);
    gamma = 'gamma_T';
    Param_name = 'C';
    A_pre = 'A_cell';      % presenting-cell surface area (cancer cell)
    IFNg_src = 'V_T.IFNg'; % IFNg milieu driving PDL1 upregulation: tumor (cancer synapse)
elseif Cname(1)=='A'
    compDrug = model.Compartment(4);
    gamma = 'gamma_LN';
    Param_name = 'APC';
    IFNg_src = 'V_LN.IFNg';% IFNg milieu (mechanism #9, m1-A23): the APC priming synapse
                        % sits in the LN, so its IFNg-driven PDL1 upregulation must read the
                        % LN-local IFNg (V_LN.IFNg, added in cytokine_tcell_module.m), NOT the
                        % tumor IFNg. The previous V_T.IFNg was a cross-compartment leak that
                        % drove LN-APC PDL1 off tumor inflammation.
    A_pre = 'A_APC';    % presenting-cell surface area (APC); mechanism #4 (m1-A13):
                        % the PDL1/PDL2 secretion ceiling + internalization baseline below
                        % must use the APC's own area to convert molecules/cell -> density,
                        % matching the A_APC-based initialAssignment (lines ~285-291). They
                        % previously hardcoded A_cell, leaking cancer-cell geometry into the
                        % APC synapse (numerically ~1% today since A_cell~A_APC, but A_cell is
                        % derived from D_cell and would drift if cancer-cell diameter changes).
else
    error('Unknown cell type: %s. Expected cancer cell (C*, C1, C2) or APC.', Cname);
end

% Add the synapse compartment
comp = addcompartment(model,['syn_',Tname,'_',Cname],params.A_syn.Value,'CapacityUnits',params.A_syn.Units);
    set(comp,'Notes',['synapse compartment between ',Tname,' and ',Cname]);
    comp.UserData.Source = params.A_syn.Notes;
    comp.UserData.derivedFrom = params.A_syn.derivedFrom;

% Determine if checkpoint sizes have been defined before in antigen module
first_call = true;

try % see if synapse exist
    p = addparameter(model,'A_syn' ,params.A_syn.Value ,'ValueUnits',params.A_syn.Units, 'Notes', 'Surface area of the synapse ');
    p.UserData.Source = params.A_syn.Notes;
    p.UserData.derivedFrom = params.A_syn.derivedFrom;
catch
    first_call = false;
end
if first_call
% Add surface areas
p = addparameter(model,'A_Tcell' ,params.A_Tcell.Value ,'ValueUnits',params.A_Tcell.Units, 'Notes', 'Surface area of the T cell ');
p.UserData.Source = params.A_Tcell.Notes;
    p.UserData.derivedFrom = params.A_Tcell.derivedFrom;
p = addparameter(model,'A_cell' ,params.A_cell.Value ,'ValueUnits',params.A_cell.Units, 'Notes', 'Surface area of the Cancer cell ');
p.UserData.Source = params.A_cell.Notes;
    p.UserData.derivedFrom = params.A_cell.derivedFrom;
p = addparameter(model,'A_APC' ,params.A_APC.Value ,'ValueUnits',params.A_APC.Units, 'Notes', 'Surface area of the APC ');
p.UserData.Source = params.A_APC.Notes;
    p.UserData.derivedFrom = params.A_APC.derivedFrom;
p = addparameter(model,'d_syn' ,params.d_syn.Value ,'ValueUnits',params.d_syn.Units, 'Notes', 'The synapse gap distance (kd2D = kd3D*d_syn) ');
p.UserData.Source = params.d_syn.Notes;
    p.UserData.derivedFrom = params.d_syn.derivedFrom;
end

% Determine if first call
first_call = true;
try % see if synapse exist
kon = addparameter(model,'kon_PD1_PDL1',params.kon_PD1_PDL1.Value,'ValueUnits',params.kon_PD1_PDL1.Units, 'Notes', 'kon of PD1-PDL1 binding ');
kon.UserData.Source = params.kon_PD1_PDL1.Notes;
    kon.UserData.derivedFrom = params.kon_PD1_PDL1.derivedFrom;
catch
    first_call = false;
end

if first_call

k_out_PDL1 = addparameter(model,'k_out_PDL1',params.k_out_PDL1.Value,'ValueUnits',params.k_out_PDL1.Units, 'Notes', 'Expression rate of PDL1 on tumor cells');
k_out_PDL1.UserData.Source = params.k_out_PDL1.Notes;
    k_out_PDL1.UserData.derivedFrom = params.k_out_PDL1.derivedFrom;
k_in_PDL1 = addparameter(model,'k_in_PDL1',params.k_in_PDL1.Value,'ValueUnits',params.k_in_PDL1.Units, 'Notes', 'Degradation rate of PDL1 on tumor cells');
k_in_PDL1.UserData.Source = params.k_in_PDL1.Notes;
    k_in_PDL1.UserData.derivedFrom = params.k_in_PDL1.derivedFrom;
r_PDL1_IFNg = addparameter(model,'r_PDL1_IFNg',params.r_PDL1_IFNg.Value,'ValueUnits',params.r_PDL1_IFNg.Units, 'Notes', 'Number of folds increase of PDL1 expression by IFNg');
r_PDL1_IFNg.UserData.Source = params.r_PDL1_IFNg.Notes;
    r_PDL1_IFNg.UserData.derivedFrom = params.r_PDL1_IFNg.derivedFrom;

% Add kon Values
kon = addparameter(model,'kon_PD1_PDL2',params.kon_PD1_PDL2.Value,'ValueUnits',params.kon_PD1_PDL2.Units, 'Notes', 'kon of PD1-PDL2 binding ');
kon.UserData.Source = params.kon_PD1_PDL2.Notes;
    kon.UserData.derivedFrom = params.kon_PD1_PDL2.derivedFrom;
kon = addparameter(model,'kon_PD1_aPD1',params.kon_PD1_aPD1.Value,'ValueUnits',params.kon_PD1_aPD1.Units, 'Notes', 'kon of PD1-aPD1 binding ');
kon.UserData.Source = params.kon_PD1_aPD1.Notes;
    kon.UserData.derivedFrom = params.kon_PD1_aPD1.derivedFrom;
kon = addparameter(model,'kon_PDL1_aPDL1',params.kon_PDL1_aPDL1.Value,'ValueUnits',params.kon_PDL1_aPDL1.Units, 'Notes', 'kon of PDL1-aPDL1 binding ');
kon.UserData.Source = params.kon_PDL1_aPDL1.Notes;
    kon.UserData.derivedFrom = params.kon_PDL1_aPDL1.derivedFrom;
kon = addparameter(model,'kon_CD28_CD80',params.kon_CD28_CD80.Value,'ValueUnits',params.kon_CD28_CD80.Units, 'Notes', 'kon of CD28-CD80 binding ');
kon.UserData.Source = params.kon_CD28_CD80.Notes;
    kon.UserData.derivedFrom = params.kon_CD28_CD80.derivedFrom;
kon = addparameter(model,'kon_CD28_CD86',params.kon_CD28_CD86.Value,'ValueUnits',params.kon_CD28_CD86.Units, 'Notes', 'kon of CD28-CD86 binding ');
kon.UserData.Source = params.kon_CD28_CD86.Notes;
    kon.UserData.derivedFrom = params.kon_CD28_CD86.derivedFrom;
kon = addparameter(model,'kon_CTLA4_CD80',params.kon_CTLA4_CD80.Value,'ValueUnits',params.kon_CTLA4_CD80.Units, 'Notes', 'kon of CTLA4-CD80 binding ');
kon.UserData.Source = params.kon_CTLA4_CD80.Notes;
    kon.UserData.derivedFrom = params.kon_CTLA4_CD80.derivedFrom;
kon = addparameter(model,'kon_CTLA4_CD86',params.kon_CTLA4_CD86.Value,'ValueUnits',params.kon_CTLA4_CD86.Units, 'Notes', 'kon of CTLA4-CD86 binding ');
kon.UserData.Source = params.kon_CTLA4_CD86.Notes;
    kon.UserData.derivedFrom = params.kon_CTLA4_CD86.derivedFrom;
kon = addparameter(model,'kon_CD80_PDL1',params.kon_CD80_PDL1.Value,'ValueUnits',params.kon_CD80_PDL1.Units, 'Notes', 'kon of CD80-PDL1 binding ');
kon.UserData.Source = params.kon_CD80_PDL1.Notes;
    kon.UserData.derivedFrom = params.kon_CD80_PDL1.derivedFrom;
kon = addparameter(model,'kon_CTLA4_aCTLA4',params.kon_CTLA4_aCTLA4.Value,'ValueUnits',params.kon_CTLA4_aCTLA4.Units, 'Notes', 'kon of CTLA4-aCTLA4 binding ');
kon.UserData.Source = params.kon_CTLA4_aCTLA4.Notes;
    kon.UserData.derivedFrom = params.kon_CTLA4_aCTLA4.derivedFrom;
kon = addparameter(model,'kon_CD80_CD80',params.kon_CD80_CD80.Value,'ValueUnits',params.kon_CD80_CD80.Units, 'Notes', 'kon of CD80 self-association ');
kon.UserData.Source = params.kon_CD80_CD80.Notes;
    kon.UserData.derivedFrom = params.kon_CD80_CD80.derivedFrom;

% Add koff Values
koff = addparameter(model,'koff_PD1_PDL1' ,params.koff_PD1_PDL1.Value ,'ValueUnits',params.koff_PD1_PDL1.Units, 'Notes', 'koff of PD1-PDL1 binding ');
koff.UserData.Source = params.koff_PD1_PDL1.Notes;
    koff.UserData.derivedFrom = params.koff_PD1_PDL1.derivedFrom;
koff = addparameter(model,'koff_PD1_PDL2' ,params.koff_PD1_PDL2.Value ,'ValueUnits',params.koff_PD1_PDL2.Units, 'Notes', 'koff of PD1-PDL2 binding ');
koff.UserData.Source = params.koff_PD1_PDL2.Notes;
    koff.UserData.derivedFrom = params.koff_PD1_PDL2.derivedFrom;
koff = addparameter(model,'koff_PD1_aPD1' ,params.koff_PD1_aPD1.Value ,'ValueUnits',params.koff_PD1_aPD1.Units, 'Notes', 'koff of PD1-aPD1 binding ');
koff.UserData.Source = params.koff_PD1_aPD1.Notes;
    koff.UserData.derivedFrom = params.koff_PD1_aPD1.derivedFrom;
koff = addparameter(model,'koff_PDL1_aPDL1',params.koff_PDL1_aPDL1.Value,'ValueUnits',params.koff_PDL1_aPDL1.Units, 'Notes', 'koff of PDL1-aPDL1 binding ');
koff.UserData.Source = params.koff_PDL1_aPDL1.Notes;
    koff.UserData.derivedFrom = params.koff_PDL1_aPDL1.derivedFrom;
koff = addparameter(model,'koff_CD28_CD80' ,params.koff_CD28_CD80.Value ,'ValueUnits',params.koff_CD28_CD80.Units, 'Notes', 'koff of CD28-CD80 binding ');
koff.UserData.Source = params.koff_CD28_CD80.Notes;
    koff.UserData.derivedFrom = params.koff_CD28_CD80.derivedFrom;
koff = addparameter(model,'koff_CD28_CD86' ,params.koff_CD28_CD86.Value ,'ValueUnits',params.koff_CD28_CD86.Units, 'Notes', 'koff of CD28-CD86 binding ');
koff.UserData.Source = params.koff_CD28_CD86.Notes;
    koff.UserData.derivedFrom = params.koff_CD28_CD86.derivedFrom;
koff = addparameter(model,'koff_CTLA4_CD80' ,params.koff_CTLA4_CD80.Value ,'ValueUnits',params.koff_CTLA4_CD80.Units, 'Notes', 'koff of CTLA4-CD80 binding ');
koff.UserData.Source = params.koff_CTLA4_CD80.Notes;
    koff.UserData.derivedFrom = params.koff_CTLA4_CD80.derivedFrom;
koff = addparameter(model,'koff_CTLA4_CD86' ,params.koff_CTLA4_CD86.Value ,'ValueUnits',params.koff_CTLA4_CD86.Units, 'Notes', 'koff of CTLA4-CD86 binding ');
koff.UserData.Source = params.koff_CTLA4_CD86.Notes;
    koff.UserData.derivedFrom = params.koff_CTLA4_CD86.derivedFrom;
koff = addparameter(model,'koff_CD80_PDL1' ,params.koff_CD80_PDL1.Value ,'ValueUnits',params.koff_CD80_PDL1.Units, 'Notes', 'koff of CD80-PDL1 binding ');
koff.UserData.Source = params.koff_CD80_PDL1.Notes;
    koff.UserData.derivedFrom = params.koff_CD80_PDL1.derivedFrom;
koff = addparameter(model,'koff_CTLA4_aCTLA4',params.koff_CTLA4_aCTLA4.Value,'ValueUnits',params.koff_CTLA4_aCTLA4.Units, 'Notes', 'koff of CTLA4-aCTLA4 binding ');
koff.UserData.Source = params.koff_CTLA4_aCTLA4.Notes;
    koff.UserData.derivedFrom = params.koff_CTLA4_aCTLA4.derivedFrom;
koff = addparameter(model,'koff_CD80_CD80',params.koff_CD80_CD80.Value,'ValueUnits',params.koff_CD80_CD80.Units, 'Notes', 'koff of CD80 self-association ');
koff.UserData.Source = params.koff_CD80_CD80.Notes;
    koff.UserData.derivedFrom = params.koff_CD80_CD80.derivedFrom;

% Bivalent anibody parameters
p = addparameter(model,'Chi_PD1_aPD1' ,params.Chi_PD1_aPD1.Value,'ValueUnits',params.Chi_PD1_aPD1.Units, 'Notes', 'Antibody cross-arm binding efficiency that also includes the conversion of kon from 3D to 2D ');
p.UserData.Source = params.Chi_PD1_aPD1.Notes;
    p.UserData.derivedFrom = params.Chi_PD1_aPD1.derivedFrom;
p = addparameter(model,'Chi_PDL1_aPDL1' ,params.Chi_PDL1_aPDL1.Value,'ValueUnits',params.Chi_PDL1_aPDL1.Units, 'Notes', 'Antibody cross-arm binding efficiency that also includes the conversion of kon from 3D to 2D ');
p.UserData.Source = params.Chi_PDL1_aPDL1.Notes;
    p.UserData.derivedFrom = params.Chi_PDL1_aPDL1.derivedFrom;
p = addparameter(model,'Chi_CTLA4_aCTLA4' ,params.Chi_CTLA4_aCTLA4.Value,'ValueUnits',params.Chi_CTLA4_aCTLA4.Units, 'Notes', 'Antibody cross-arm binding efficiency that also includes the conversion of kon from 3D to 2D ');
p.UserData.Source = params.Chi_CTLA4_aCTLA4.Notes;
    p.UserData.derivedFrom = params.Chi_CTLA4_aCTLA4.derivedFrom;

% PD1-related Hill parameters
p = addparameter(model,'PD1_50',params.PD1_50.Value,'ValueUnits',params.PD1_50.Units, 'Notes', 'PD1/PDL1 concentration for half-maximal T cell inactivation ');
p.UserData.Source = params.PD1_50.Notes;
    p.UserData.derivedFrom = params.PD1_50.derivedFrom;
p = addparameter(model,'n_PD1',params.n_PD1.Value,'ValueUnits',params.n_PD1.Units, 'Notes', 'Hill coefficient for PD1/PDL1 half-maximal T cell inactivation ');
p.UserData.Source = params.n_PD1.Notes;
    p.UserData.derivedFrom = params.n_PD1.derivedFrom;
p = addparameter(model,'CD28_CD8X_50',params.CD28_CD8X_50.Value,'ValueUnits',params.CD28_CD8X_50.Units, 'Notes', 'CD28-CD80/CD28-CD86 concentration for half-maximal T cell co-estimulation ');
p.UserData.Source = params.CD28_CD8X_50.Notes;
    p.UserData.derivedFrom = params.CD28_CD8X_50.derivedFrom;
p = addparameter(model,'n_CD28_CD8X',params.n_CD28_CD8X.Value,'ValueUnits',params.n_CD28_CD8X.Units, 'Notes', 'Hill coefficient for CD28-CD80/CD28-CD86 half-maximal T cell co-estimulation ');
p.UserData.Source = params.n_CD28_CD8X.Notes;
    p.UserData.derivedFrom = params.n_CD28_CD8X.derivedFrom;

end

% Checkpoint Expressions
% Check if T cell has defined before
first_Tcell_call = true;
try
    p = addparameter(model,[Tname,'_PD1_total'],params.T8_PD1.Value,'ValueUnits',params.T8_PD1.Units,'ConstantValue',false, 'Notes', ['concentration of PD1 on ',Tname,' cells ']);
    p.UserData.Source = params.T8_PD1.Notes;
catch
    first_Tcell_call = false;
end
if first_Tcell_call
        p.UserData.derivedFrom = params.T8_PD1.derivedFrom;
    p = addparameter(model,[Tname,'_CD28_total'],params.T8_CD28.Value,'ValueUnits',params.T8_CD28.Units,'ConstantValue',false, 'Notes', ['concentration of CD28 on ',Tname,' cells ']);
    p.UserData.Source = params.T8_CD28.Notes;
        p.UserData.derivedFrom = params.T8_CD28.derivedFrom;
    p = addparameter(model,[Tname,'_CTLA4_syn'],params.T8_CTLA4.Value,'ValueUnits',params.T8_CTLA4.Units,'ConstantValue',false, 'Notes', ['concentration of CTLA4 on ',Tname,' cells ']);
    p.UserData.Source = params.T8_CTLA4.Notes;
        p.UserData.derivedFrom = params.T8_CTLA4.derivedFrom;
    p = addparameter(model,[Tname,'_PDL1_total'],params.T8_PDL1.Value,'ValueUnits',params.T8_PDL1.Units,'ConstantValue',false, 'Notes', ['concentration of PDL1 on ',Tname,' cells ']);
    p.UserData.Source = params.T8_PDL1.Notes;
        p.UserData.derivedFrom = params.T8_PDL1.derivedFrom;
end
% Check if Cancer or APC has defined before
first_Ccell_call = true;
try
    p = addparameter(model,[Cname,'_PDL1_base'],params.([Param_name,'_PDL1']).Value,'ValueUnits',params.([Param_name,'_PDL1']).Units,'ConstantValue',false, 'Notes', ['baseline number of PDL1 molecules per ',Cname,' cell ' params.([Param_name,'_PDL1']).Notes]);
catch
    first_Ccell_call = false;
end
if first_Ccell_call
    p = addparameter(model,['r_PDL2',Cname],params.(['r_PDL2',Param_name]).Value,'ValueUnits',params.(['r_PDL2',Param_name]).Units,'ConstantValue',false, 'Notes', ['PDL2/PDL1 molecule ratio on ', Cname,'cell ', params.(['r_PDL2',Param_name]).Notes]);

    p = addparameter(model,[Cname,'_CD80_total'],params.([Param_name,'_CD80']).Value,'ValueUnits',params.([Param_name,'_CD80']).Units,'ConstantValue',false, 'Notes', ['number of CD80 molecules per ',Cname,' cell ' params.([Param_name,'_CD80']).Notes]);
    p = addparameter(model,[Cname,'_CD86_total'],params.([Param_name,'_CD86']).Value,'ValueUnits',params.([Param_name,'_CD86']).Units,'ConstantValue',false, 'Notes', ['number of CD86 molecules per ',Cname,' cell ' params.([Param_name,'_CD86']).Notes]);
end

% Add Species
x = addparameter(model, [comp.Name,'_PDL1_total'],0,'ValueUnits','molecule/micrometer^2','ConstantValue',false, 'Notes', 'concentration of bound and unbound PDL1 molecules ');
x = addparameter(model, [comp.Name,'_PDL2_total'],0,'ValueUnits','molecule/micrometer^2','ConstantValue',false, 'Notes', 'concentration of bound and unbound PDL2 molecules ');

x = addspecies(comp,'PD1_PDL1',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PD1-PDL1 complex');
x = addspecies(comp,'PD1_PDL2',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PD1-PDL2 complex');
x = addspecies(comp,'PD1',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PD1 in synapse');
x = addspecies(comp,'PDL1',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PDL1 in synapse');
x = addspecies(comp,'PDL2',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PDL2 in synapse');
x = addspecies(comp,'PD1_aPD1',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PD1-aPD1 complex');
x = addspecies(comp,'PD1_aPD1_PD1',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PD1-aPD1-PD1 complex');
x = addspecies(comp,'PDL1_aPDL1',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PDL1-aPDL1 complex');
x = addspecies(comp,'PDL1_aPDL1_PDL1',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PDL1-aPDL1-PDL1 complex');
x = addspecies(comp,'TPDL1',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PDL1 in synapse of T cell');
x = addspecies(comp,'TPDL1_aPDL1',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of TPDL1-aPDL1 complex');
x = addspecies(comp,'TPDL1_aPDL1_TPDL1',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of TPDL1-aPDL1-TPDL1 complex');

x = addspecies(comp,'CD28_CD80',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CD28-CD80 complex');
x = addspecies(comp,'CD28_CD80_CD28',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CD28-CD80-CD28 complex');
x = addspecies(comp,'CD28_CD86',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CD28-CD86 complex');
x = addspecies(comp,'CD80_CTLA4',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CD80-CTLA4 complex');
x = addspecies(comp,'CD80_CTLA4_CD80',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CD80-CTLA4-CD80 complex');
x = addspecies(comp,'CTLA4_CD80_CTLA4',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CTLA4-CD80-CTLA4 complex');
x = addspecies(comp,'CD80_CTLA4_CD80_CTLA4',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CD80-CTLA4-CD80-CTLA4 complex');
x = addspecies(comp,'CD86_CTLA4',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CD86-CTLA4 complex');
x = addspecies(comp,'CD86_CTLA4_CD86',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CD86-CTLA4-CD86 complex');
x = addspecies(comp,'PDL1_CD80',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PDL1-CD80 complex');
x = addspecies(comp,'PDL1_CD80_CD28',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PDL1-CD80-CD28 complex');
x = addspecies(comp,'PDL1_CD80_CTLA4',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of PDL1-CD80-CTLA4 complex');
x = addspecies(comp,'CD28',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CD28 in synapse');
x = addspecies(comp,'CTLA4',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CTLA4 in synapse');
x = addspecies(comp,'CD80',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CD80 dimer in synapse');
x = addspecies(comp,'CD80m',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CD80 monomer in synapse');
x = addspecies(comp,'CD86',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CD86 in synapse');
x = addspecies(comp,'CTLA4_aCTLA4',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CTLA4-aCTLA4 complex');
x = addspecies(comp,'CTLA4_aCTLA4_CTLA4',0,'InitialAmountUnits','molecule/micrometer^2', 'Notes', 'concentration of CTLA4-aCTLA4-CTLA4 complex');

% Update Input Parameters
addrule(model,[comp.Name,'.PD1',' = '  ,Tname,'_PD1_total /A_Tcell' ] ,'initialAssignment');
addrule(model,[comp.Name,'.CD28',' = ' ,Tname,'_CD28_total /A_Tcell'] ,'initialAssignment');
addrule(model,[comp.Name,'.CTLA4',' = ',Tname,'_CTLA4_syn /A_Tcell'   ] ,'initialAssignment');
addrule(model,[comp.Name,'.TPDL1',' = ',Tname,'_PDL1_total /A_Tcell'] ,'initialAssignment');
if Cname(1)=='C'
    addrule(model,[comp.Name,'.PDL1 = ',Cname,'_PDL1_base /A_cell'] ,'initialAssignment');
    addrule(model,[comp.Name,'.PDL2 = ',Cname,'_PDL1_base*r_PDL2',Cname,' /A_cell'] ,'initialAssignment');
    addrule(model,[comp.Name,'_PDL1_total = ',comp.Name,'.PDL1+',comp.Name,'.PD1_PDL1+',comp.Name,'.PDL1_aPDL1+2*',comp.Name,'.PDL1_aPDL1_PDL1+',...
                                              comp.Name,'.PDL1_CD80+',comp.Name,'.PDL1_CD80_CD28+',comp.Name,'.PDL1_CD80_CTLA4'] ,'repeatedAssignment');
    addrule(model,[comp.Name,'_PDL2_total = ',comp.Name,'.PD1_PDL2+',comp.Name,'.PDL2'] ,'repeatedAssignment');
    addrule(model,[comp.Name,'.CD80 = ',Cname,'_CD80_total /A_cell'] ,'initialAssignment');
    addrule(model,[comp.Name,'.CD86 = ',Cname,'_CD86_total /A_cell'] ,'initialAssignment');
elseif Cname(1)=='A'
    addrule(model,[comp.Name,'.PDL1 = ',Cname,'_PDL1_base /A_APC'] ,'initialAssignment');
    addrule(model,[comp.Name,'.PDL2 = ',Cname,'_PDL1_base*r_PDL2',Cname,' /A_APC'] ,'initialAssignment');
    addrule(model,[comp.Name,'_PDL1_total = ',comp.Name,'.PDL1+',comp.Name,'.PD1_PDL1+',comp.Name,'.PDL1_aPDL1+2*',comp.Name,'.PDL1_aPDL1_PDL1+',...
                                              comp.Name,'.PDL1_CD80+',comp.Name,'.PDL1_CD80_CD28+',comp.Name,'.PDL1_CD80_CTLA4'] ,'repeatedAssignment');
    addrule(model,[comp.Name,'_PDL2_total = ',comp.Name,'.PD1_PDL2+',comp.Name,'.PDL2'] ,'repeatedAssignment');
    addrule(model,[comp.Name,'.CD80 = ',Cname,'_CD80_total /A_APC'] ,'initialAssignment');
    addrule(model,[comp.Name,'.CD86 = ',Cname,'_CD86_total /A_APC'] ,'initialAssignment');
end

% PDL1 Secretion
%
% IFNg sets the CEILING, not the rate (fixed 2026-07-13).
%
% The previous form was
%     k_out_PDL1 * H_IFNg * (1 - PDL1_total/(base*r_PDL1_IFNg/A_pre))
% i.e. the IFNg Hill multiplied the RATE while the ceiling sat at base*r_PDL1_IFNg
% regardless of IFNg. Paired with the internalization reaction below (which pulls
% toward `base`), the steady state solves to k_out/k_in ~ 1330 -- so synthesis
% overwhelms internalization even at a tiny Hill, and PD-L1 climbs to ~74% of its
% MAXIMAL 6x induction in a cold, untreated tumor whose IFNg (0.16 pM) is 18x BELOW
% the induction EC50 (2.96 pM). IFNg only set how FAST it got there, not how high.
%
% Consequence: H_PD1_C1 = 0.92 at untreated baseline instead of the ~0.44 this
% parameterization was designed for (see the sanity check in parameters_PDAC.m,
% which explicitly warns that PD-1 must be "a meaningful dynamic lever instead of a
% saturated constant"). PD-1 became the dominant brake on CD8 killing, so anti-PD-1
% released a 17x killing boost -- irreconcilable with anti-PD-1 monotherapy's ~0% ORR
% in PDAC.
%
% Now the ceiling itself scales with IFNg: base at H=0, base*r_PDL1_IFNg at H=1. A
% cold tumor rests at base PD-L1 (H_PD1_C1 ~ 0.44); an inflamed one climbs toward 6x.
% The term goes negative above the ceiling, so PD-L1 also falls back when IFNg drops
% -- the same sign convention the internalization reaction already uses.
% The IFNg Hill is kept on the RATE as well as the ceiling. Dropping it from the rate
% (an earlier attempt) makes baseline synthesis ~19x faster, stiffens the system, and
% breaks MATLAB<->C++ parity in the near-zero TLA nucleation-seed regime. Keeping it
% leaves the rate magnitude untouched -- the fix rides entirely in the ceiling.
R = addreaction(model,['null -> ',comp.Name,'.PDL1']);
    set (R, 'ReactionRate', ['k_out_PDL1*',IFNg_src,'/(',IFNg_src,'+IFNg_50_ind)*(1-',...
    comp.Name,'_PDL1_total/(',Cname,'_PDL1_base*(1+(r_PDL1_IFNg-1)*',...
    IFNg_src,'/(',IFNg_src,'+IFNg_50_ind))/',A_pre,'))']);
    set (R, 'Notes'       , 'Translocation of PDL1 between cell surface and cytoplasm; IFNg sets the induction CEILING (base -> base*r_PDL1_IFNg), not just the rate');
R = addreaction(model,['null -> ',comp.Name,'.PDL2']);
    set (R, 'ReactionRate', ['k_out_PDL1*r_PDL2',Cname,'*',IFNg_src,'/(',IFNg_src,'+IFNg_50_ind)*(1-',...
    comp.Name,'_PDL2_total/(',Cname,'_PDL1_base*(1+(r_PDL1_IFNg-1)*',...
    IFNg_src,'/(',IFNg_src,'+IFNg_50_ind))/',A_pre,'*r_PDL2',Cname,'))']);
    set (R, 'Notes'       , 'Translocation of PDL2 between cell surface and cytoplasm; IFNg sets the induction CEILING, not just the rate');
R = addreaction(model,['null -> ' comp.Name,'.PDL1']);
    set (R, 'ReactionRate', ['k_in_PDL1*(',Cname,'_PDL1_base/',A_pre,'-',comp.Name,'_PDL1_total)']);
    set (R, 'Notes'       , 'Translocation of PDL1 between cell surface and cytoplasm');
R = addreaction(model,['null -> ' comp.Name,'.PDL2']);
    set (R, 'ReactionRate', ['k_in_PDL1*(',Cname,'_PDL1_base/',A_pre,'*r_PDL2',Cname,'-',comp.Name,'_PDL2_total)']);
    set (R, 'Notes'       , 'Translocation of PDL2 between cell surface and cytoplasm');

% Dynamics of PD1/PDL1/PDL2/aPD1/aPDL1
R = addreaction(model,[comp.Name,'.PD1 + ',comp.Name,'.PDL1 <-> ',comp.Name,'.PD1_PDL1']);
    set (R, 'ReactionRate', ['kon_PD1_PDL1*(',comp.Name,'.PD1)*(',comp.Name,'.PDL1)  -  koff_PD1_PDL1*',comp.Name,'.PD1_PDL1']);
    set (R, 'Notes'       , 'binding and unbinding of PD1 PDL1 in synapse');
R = addreaction(model,[comp.Name,'.PD1 + ',comp.Name,'.PDL2 <-> ',comp.Name,'.PD1_PDL2']);
    set (R, 'ReactionRate', ['kon_PD1_PDL2*(',comp.Name,'.PD1)*(',comp.Name,'.PDL2)  -  koff_PD1_PDL2*',comp.Name,'.PD1_PDL2']);
    set (R, 'Notes'       , 'binding and unbinding of PD1 PDL2 in synapse');
R = addreaction(model,[comp.Name,'.PD1 <-> ',comp.Name,'.PD1_aPD1']);
    set (R, 'ReactionRate', ['2*kon_PD1_aPD1*(',comp.Name,'.PD1 * ',compDrug.Name,'.aPD1/',gamma,'_aPD1) -  koff_PD1_aPD1*',comp.Name,'.PD1_aPD1']);
    set (R, 'Notes'       , ['binding and unbinding of PD1 to aPD1 on ',Tname,' surface in synapse']);
R = addreaction(model,[comp.Name,'.PD1_aPD1 + ',comp.Name,'.PD1 <-> ',comp.Name,'.PD1_aPD1_PD1']);
    set (R, 'ReactionRate', ['Chi_PD1_aPD1*kon_PD1_aPD1*(',comp.Name,'.PD1 * ',comp.Name,'.PD1_aPD1) -  2*koff_PD1_aPD1*',comp.Name,'.PD1_aPD1_PD1']);
    set (R, 'Notes'       , ['binding and unbinding of PD1 to PD1-aPD1 on ',Tname,' surface in synapse']);
R = addreaction(model,[comp.Name,'.PDL1 <-> ',comp.Name,'.PDL1_aPDL1']);
    set (R, 'ReactionRate', ['2*kon_PDL1_aPDL1*(',comp.Name,'.PDL1 * ',compDrug.Name,'.aPDL1/',gamma,'_aPDL1) -  koff_PDL1_aPDL1*',comp.Name,'.PDL1_aPDL1']);
    set (R, 'Notes'       , ['binding and unbinding of PDL1 to aPDL1 on ',Cname,' surface in synapse']);
R = addreaction(model,[comp.Name,'.PDL1_aPDL1 + ',comp.Name,'.PDL1 <-> ',comp.Name,'.PDL1_aPDL1_PDL1']);
    set (R, 'ReactionRate', ['Chi_PDL1_aPDL1*kon_PDL1_aPDL1*(',comp.Name,'.PDL1 * ',comp.Name,'.PDL1_aPDL1) -  2*koff_PDL1_aPDL1*',comp.Name,'.PDL1_aPDL1_PDL1']);
    set (R, 'Notes'       , ['binding and unbinding of PDL1 to PDL1-aPDL1 on ',Cname,' surface in synapse']);

% Dynamics of CD28/CTLA4/CD80/CD86/aCTLA4/aPDL1
% CD28-CD80
R = addreaction(model,[comp.Name,'.CD28 + ',comp.Name,'.CD80 <-> ',comp.Name,'.CD28_CD80']);
    set (R, 'ReactionRate', ['2*kon_CD28_CD80*(',comp.Name,'.CD28)*(',comp.Name,'.CD80)  -  koff_CD28_CD80*',comp.Name,'.CD28_CD80']);
    set (R, 'Notes'       , 'binding and unbinding of CD28 and CD80 in synapse');
R = addreaction(model,[comp.Name,'.CD28_CD80 + ',comp.Name,'.CD28 <-> ',comp.Name,'.CD28_CD80_CD28']);
    set (R, 'ReactionRate', ['kon_CD28_CD80*(',comp.Name,'.CD28)*(',comp.Name,'.CD28_CD80)  -  2*koff_CD28_CD80*',comp.Name,'.CD28_CD80_CD28']);
    set (R, 'Notes'       , 'binding and unbinding of CD28-CD80 and CD28 in synapse');
% CD28-CD86
R = addreaction(model,[comp.Name,'.CD28 + ',comp.Name,'.CD86 <-> ',comp.Name,'.CD28_CD86']);
    set (R, 'ReactionRate', ['kon_CD28_CD86*(',comp.Name,'.CD28)*(',comp.Name,'.CD86)  -  koff_CD28_CD86*',comp.Name,'.CD28_CD86']);
    set (R, 'Notes'       , 'binding and unbinding of CD28 and CD86 in synapse');
% CTLA4-CD80
R = addreaction(model,[comp.Name,'.CTLA4 + ',comp.Name,'.CD80 <-> ',comp.Name,'.CD80_CTLA4']);
    set (R, 'ReactionRate', ['4*kon_CTLA4_CD80*(',comp.Name,'.CTLA4)*(',comp.Name,'.CD80)  -  koff_CTLA4_CD80*',comp.Name,'.CD80_CTLA4']);
    set (R, 'Notes'       , 'binding and unbinding of CTLA4 and CD80 in synapse');
R = addreaction(model,[comp.Name,'.CTLA4 + ',comp.Name,'.CD80_CTLA4 <-> ',comp.Name,'.CTLA4_CD80_CTLA4']);
    set (R, 'ReactionRate', ['2*kon_CTLA4_CD80*(',comp.Name,'.CTLA4)*(',comp.Name,'.CD80_CTLA4)  -  2*koff_CTLA4_CD80*',comp.Name,'.CTLA4_CD80_CTLA4']);
    set (R, 'Notes'       , 'binding and unbinding of CTLA4 and CD80-CTLA4 in synapse');
R = addreaction(model,[comp.Name,'.CD80 + ',comp.Name,'.CTLA4_CD80_CTLA4 <-> ',comp.Name,'.CD80_CTLA4_CD80_CTLA4']);
    set (R, 'ReactionRate', ['4*kon_CTLA4_CD80*(',comp.Name,'.CD80)*(',comp.Name,'.CTLA4_CD80_CTLA4)  -  koff_CTLA4_CD80*',comp.Name,'.CD80_CTLA4_CD80_CTLA4']);
    set (R, 'Notes'       , 'binding and unbinding of CD80 and CTLA4-CD80-CTLA4 in synapse');
R = addreaction(model,[comp.Name,'.CD80_CTLA4 + ',comp.Name,'.CD80 <-> ',comp.Name,'.CD80_CTLA4_CD80']);
    set (R, 'ReactionRate', ['2*kon_CTLA4_CD80*(',comp.Name,'.CD80_CTLA4)*(',comp.Name,'.CD80)  -  2*koff_CTLA4_CD80*',comp.Name,'.CD80_CTLA4_CD80']);
    set (R, 'Notes'       , 'binding and unbinding of CD80-CTLA4 and CD80 in synapse');
R = addreaction(model,[comp.Name,'.CTLA4 + ',comp.Name,'.CD80_CTLA4_CD80 <-> ',comp.Name,'.CD80_CTLA4_CD80_CTLA4']);
    set (R, 'ReactionRate', ['4*kon_CTLA4_CD80*(',comp.Name,'.CTLA4)*(',comp.Name,'.CD80_CTLA4_CD80)  -  koff_CTLA4_CD80*',comp.Name,'.CD80_CTLA4_CD80_CTLA4']);
    set (R, 'Notes'       , 'binding and unbinding of CTLA4 and CD80-CTLA4-CD80 in synapse');
% CTLA4-CD86
R = addreaction(model,[comp.Name,'.CTLA4 + ',comp.Name,'.CD86 <-> ',comp.Name,'.CD86_CTLA4']);
    set (R, 'ReactionRate', ['2*kon_CTLA4_CD86*(',comp.Name,'.CTLA4)*(',comp.Name,'.CD86)  -  koff_CTLA4_CD86*',comp.Name,'.CD86_CTLA4']);
    set (R, 'Notes'       , 'binding and unbinding of CTLA4 and CD86 in synapse');
R = addreaction(model,[comp.Name,'.CD86_CTLA4 + ',comp.Name,'.CD86 <-> ',comp.Name,'.CD86_CTLA4_CD86']);
    set (R, 'ReactionRate', ['kon_CTLA4_CD86*(',comp.Name,'.CD86_CTLA4)*(',comp.Name,'.CD86)  -  2*koff_CTLA4_CD86*',comp.Name,'.CD86_CTLA4_CD86']);
    set (R, 'Notes'       , 'binding and unbinding of CD86-CTLA4 and CD86 in synapse');
% CTLA4-aCTLA4
R = addreaction(model,[comp.Name,'.CTLA4 <-> ',comp.Name,'.CTLA4_aCTLA4']);
    set (R, 'ReactionRate', ['4*kon_CTLA4_aCTLA4*(',comp.Name,'.CTLA4 * ',compDrug.Name,'.aCTLA4/',gamma,'_aCTLA4) -  koff_CTLA4_aCTLA4*',comp.Name,'.CTLA4_aCTLA4']);
    set (R, 'Notes'       , ['binding and unbinding of CTLA4 to aCTLA4 on ',Tname,' surface in synapse']);
R = addreaction(model,[comp.Name,'.CTLA4_aCTLA4 + ',comp.Name,'.CTLA4 <-> ',comp.Name,'.CTLA4_aCTLA4_CTLA4']);
    set (R, 'ReactionRate', ['2*Chi_CTLA4_aCTLA4*kon_CTLA4_aCTLA4*(',comp.Name,'.CTLA4 * ',comp.Name,'.CTLA4_aCTLA4) -  2*koff_CTLA4_aCTLA4*',comp.Name,'.CTLA4_aCTLA4_CTLA4']);
    set (R, 'Notes'       , ['binding and unbinding of CTLA4 to aCTLA4 on ',Tname,' surface in synapse']);
% CD80 dimer dissociation
R = addreaction(model,[comp.Name,'.CD80m + ',comp.Name,'.CD80m <-> ',comp.Name,'.CD80']);
    set (R, 'ReactionRate', ['kon_CD80_CD80*(',comp.Name,'.CD80m)*(',comp.Name,'.CD80m) - koff_CD80_CD80*',comp.Name,'.CD80']);
    set (R, 'Notes'       , 'self-association and dissociation of CD80 monomers in synapse');
% cis PDL1-CD80-CD28
R = addreaction(model,[comp.Name,'.CD80m + ',comp.Name,'.PDL1 <-> ',comp.Name,'.PDL1_CD80']);
    set (R, 'ReactionRate', ['kon_CD80_PDL1*(',comp.Name,'.CD80m)*(',comp.Name,'.PDL1)  -  koff_CD80_PDL1*',comp.Name,'.PDL1_CD80']);
    set (R, 'Notes'       , 'binding and unbinding of CD80 and PDL1 in synapse');
R = addreaction(model,[comp.Name,'.PDL1_CD80 + ',comp.Name,'.CD28 <-> ',comp.Name,'.PDL1_CD80_CD28']);
    set (R, 'ReactionRate', ['kon_CD28_CD80*(',comp.Name,'.PDL1_CD80)*(',comp.Name,'.CD28)  - koff_CD28_CD80*',comp.Name,'.PDL1_CD80_CD28']);
    set (R, 'Notes'       , 'binding and unbinding of PDL1-CD80 and CD28 in synapse');
R = addreaction(model,[comp.Name,'.PDL1_CD80 + ',comp.Name,'.CTLA4 <-> ',comp.Name,'.PDL1_CD80_CTLA4']);
    set (R, 'ReactionRate', ['2*kon_CTLA4_CD80*(',comp.Name,'.PDL1_CD80)*(',comp.Name,'.CTLA4)  - koff_CTLA4_CD80*',comp.Name,'.PDL1_CD80_CTLA4']);
    set (R, 'Notes'       , 'binding and unbinding of PDL1-CD80 and CTLA4 in synapse');
% TPDL1-aPDL1
R = addreaction(model,[comp.Name,'.TPDL1 <-> ',comp.Name,'.TPDL1_aPDL1']);
    set (R, 'ReactionRate', ['2*kon_PDL1_aPDL1*(',comp.Name,'.TPDL1 * ',compDrug.Name,'.aPDL1/',gamma,'_aPDL1) -  koff_PDL1_aPDL1*',comp.Name,'.TPDL1_aPDL1']);
    set (R, 'Notes'       , ['binding and unbinding of PDL1 to aPDL1 on ',Cname,' surface in synapse']);
R = addreaction(model,[comp.Name,'.TPDL1_aPDL1 + ',comp.Name,'.TPDL1 <-> ',comp.Name,'.TPDL1_aPDL1_TPDL1']);
    set (R, 'ReactionRate', ['Chi_PDL1_aPDL1*kon_PDL1_aPDL1*(',comp.Name,'.TPDL1 * ',comp.Name,'.TPDL1_aPDL1) -  2*koff_PDL1_aPDL1*',comp.Name,'.TPDL1_aPDL1_TPDL1']);
    set (R, 'Notes'       , ['binding and unbinding of PDL1 to PDL1-aPDL1 on ',Cname,' surface in synapse']);

% Update PD1 Hill Function
addrule(model,['H_PD1_',Cname,' = ((',comp.Name,'.PD1_PDL1+',comp.Name,'.PD1_PDL2)/PD1_50)^n_PD1/(((',comp.Name,'.PD1_PDL1+',comp.Name,'.PD1_PDL2)/PD1_50)^n_PD1 + 1)'],'repeatedAssignment');
% Anti-PD-1 occupancy fraction of synaptic PD1 (drug-engagement gate, =0 without
% aPD1, ->1 at saturating blockade; PD1_aPD1_PD1 is bivalent so counts 2x). Used by
% Teff_module to gate reinvigoration of exhausted CD8 (mid-tier cA-C4). Only the
% tumor CD8-cancer (C1) synapse drives reinvigoration.
if strcmpi(Cname,'C1')
    addparameter(model,'phi_aPD1_C1',0,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Fraction of synaptic PD1 sequestered by anti-PD-1 (drug-engagement gate for CD8 reinvigoration)');
    addrule(model,['phi_aPD1_C1 = (',comp.Name,'.PD1_aPD1 + 2*',comp.Name,'.PD1_aPD1_PD1) / (',comp.Name,'.PD1 + ',comp.Name,'.PD1_PDL1 + ',comp.Name,'.PD1_PDL2 + ',comp.Name,'.PD1_aPD1 + 2*',comp.Name,'.PD1_aPD1_PD1)'],'repeatedAssignment');
end
% NOTE (Path B caveat): this B7-CD28 synapse Hill sits saturated (~0.98) and
% treatment-invariant even at the help-poor cold-tumor baseline, because B7
% (CD80/CD86) is treated as constitutively high. Biologically B7 is UPREGULATED
% by CD40L licensing of the DC, so in a help-limited PDAC baseline the synapse
% should read LOWER, not saturated. The cleaner long-term form is to make this
% Hill's B7 licensing-dependent (scale CD80/CD86 by H_CD4_help). For now the CD8
% division-destiny term (cytokine_tcell_module N_aT) multiplies by H_CD4_help as
% a shortcut to the same effect — see notes/calibration/cd8_fc_vaccine_expansion_deficit.md.
addrule(model,['H_CD28_',Cname,' = ((',comp.Name,'.CD28_CD80 + ',comp.Name,'.CD28_CD86 + 2*',comp.Name,'.CD28_CD80_CD28 + ',comp.Name,'.PDL1_CD80_CD28)/CD28_CD8X_50)^n_CD28_CD8X/(((',comp.Name,'.CD28_CD80 + ',comp.Name,'.CD28_CD86 + 2*',comp.Name,'.CD28_CD80_CD28 + ',comp.Name,'.PDL1_CD80_CD28)/CD28_CD8X_50)^n_CD28_CD8X + 1)'],'repeatedAssignment');


----- FILE: core/modules/MDSC_module.m (261 lines) -----
% MDSC Module
%
% Inputs: model        -- simbio model object with four compartments
%         species      - MDSC--Myeloid-derived suppressor cell
%                      - ArgI--Arginase I
%                      - CCL2--Monocyte Chemoattractant Protein-1 (CCL2)
%                      - NO--Nitrite Oxide
%         params
%                      - k_MDSC_rec--MDSC recruitment rate by MCP-1
%                      - k_MDSC_death--MDSC death rate
%                      - k_CCL2_deg--Degradation rate of MCP-1
%                      - k_NO_deg--Degradation rate of NO
%                      - k_ArgI_deg--Degradation rate of Arg I
%                      - k_CCL2_sec--Secretion rate of MCP-1
%                      - k_NO_sec--Secretion rate of NO
%                      - k_ArgI_sec--Secretion rate of Arg I
%                      - IC50_inostat_C--Effective concentration of -inostat on inhibition of cancer proliferation
%                      - IC50_inostat_NO--Effective concentration of -inostat on inhibition of NO production
%                      - IC50_inostat_ArgI--Effective concentration of -inostat on inhibition of Arg I production
%                      - IC50_inostat_CCL2--Effective concentration of -inostat on inhibition of MCP-1 production
%                      - ArgI_50_Teff--Effective concentration of Arg I on inhibition of Teff activity
%                      - NO_50_Teff--Effective concentration of NO on inhibition of Teff activity
%                      - CCL2_50--Effective concentration of MCP-1 on recruitment of MDSC
%                      - ArgI_50_Treg--Effective concentration of Arg I on Th-to-Treg transdifferentiation
%
% Outputs: model -- SimBiology model object with new MDSC module


function model = MDSC_module(model,params,varargin)

% Optional Inputs
in = inputParser;
addOptional(in,'cancer_types',{'C1'});
addParameter(in,'inostat',1);
addParameter(in,'drugName','entinostat');
% Parse Inputs
parse(in,varargin{:});
cancer_types = in.Results.cancer_types;
inostat = in.Results.inostat;
drugName = in.Results.drugName;

% Species Names
species_name = 'MDSC';

% Add Species
% MDSC in tumor
MDSC = addspecies(model.Compartment(3),'MDSC',0,'InitialAmountUnits','cell', 'Notes', ['Number of MDSCs in the tumour compartment']);
% add NO
NO = addspecies(model.Compartment(3),'NO',0,'InitialAmountUnits','nanomolarity', 'Notes', 'Concentration of NO in the tumor compartment');
% add ArgI
ArgI = addspecies(model.Compartment(3),'ArgI',0,'InitialAmountUnits','nanomolarity', 'Notes', 'Concentration of Arg I in the tumor compartment');

first_call = true;
try
    % CCL2 in tumor
    CCL2 = addspecies(model.Compartment(3),'CCL2',0,'InitialAmountUnits','nanomolarity', 'Notes', 'Concentration of CCL2 in the tumor compartment');
    % CCL2 Parameters
    p = addparameter(model,'k_CCL2_sec',params.k_CCL2_sec.Value,'ValueUnits',params.k_CCL2_sec.Units, 'Notes', 'rate of CCL2 secretion ');
    p.UserData.Source = params.k_CCL2_sec.Notes;
        p.UserData.derivedFrom = params.k_CCL2_sec.derivedFrom;
    p = addparameter(model,'k_CCL2_deg',params.k_CCL2_deg.Value,'ValueUnits',params.k_CCL2_deg.Units, 'Notes', 'rate of CCL2 degradation ');
    p.UserData.Source = params.k_CCL2_deg.Notes;
        p.UserData.derivedFrom = params.k_CCL2_deg.derivedFrom;
    p = addparameter(model,'CCL2_50',params.CCL2_50.Value,'ValueUnits',params.CCL2_50.Units, 'Notes', 'Half-maximal CCL2 level of MDSC recruitment ');
    p.UserData.Source = params.CCL2_50.Notes;
        p.UserData.derivedFrom = params.CCL2_50.derivedFrom;
    % CCL2 secretion by cancer cells (rate ∝ C_total; MDSC contribution not modeled)
    reaction = addreaction(model,'null -> V_T.CCL2');
        set(reaction,'ReactionRate','k_CCL2_sec*C_total');
        set(reaction,'Notes','CCL2 secretion by cancer cells (C_total); MDSC contribution not modeled');
    % CCL2 Degradation
    reaction = addreaction(model,'V_T.CCL2 -> null');
        set(reaction,'ReactionRate','k_CCL2_deg*V_T.CCL2');
        set(reaction,'Notes','CCL2 degradation');
catch
    first_call = false;
end

% Add Parameters
k_MDSC_rec = addparameter(model,'k_MDSC_rec',params.k_MDSC_rec.Value,'ValueUnits',params.k_MDSC_rec.Units, 'Notes', 'Rate of MDSC recruitment into the tumor ');
k_MDSC_rec.UserData.Source = params.k_MDSC_rec.Notes;
    k_MDSC_rec.UserData.derivedFrom = params.k_MDSC_rec.derivedFrom;
k_MDSC_death = addparameter(model,'k_MDSC_death',params.k_MDSC_death.Value,'ValueUnits',params.k_MDSC_death.Units, 'Notes', 'Rate of MDSC death ');
k_MDSC_death.UserData.Source = params.k_MDSC_death.Notes;
    k_MDSC_death.UserData.derivedFrom = params.k_MDSC_death.derivedFrom;

p = addparameter(model,'k_NO_deg',params.k_NO_deg.Value,'ValueUnits',params.k_NO_deg.Units, 'Notes', 'rate of NO degradation ');
p.UserData.Source = params.k_NO_deg.Notes;
    p.UserData.derivedFrom = params.k_NO_deg.derivedFrom;
p = addparameter(model,'k_ArgI_deg',params.k_ArgI_deg.Value,'ValueUnits',params.k_ArgI_deg.Units, 'Notes', 'rate of ArgI degradation ');
p.UserData.Source = params.k_ArgI_deg.Notes;
    p.UserData.derivedFrom = params.k_ArgI_deg.derivedFrom;

p = addparameter(model,'k_NO_sec',params.k_NO_sec.Value,'ValueUnits',params.k_NO_sec.Units, 'Notes', 'rate of NO secretion from MDSCs ');
p.UserData.Source = params.k_NO_sec.Notes;
    p.UserData.derivedFrom = params.k_NO_sec.derivedFrom;
p = addparameter(model,'k_ArgI_sec',params.k_ArgI_sec.Value,'ValueUnits',params.k_ArgI_sec.Units, 'Notes', 'rate of ArgI secretion ');
p.UserData.Source = params.k_ArgI_sec.Notes;
    p.UserData.derivedFrom = params.k_ArgI_sec.derivedFrom;

p = addparameter(model,'ArgI_50_Teff',params.ArgI_50_Teff.Value,'ValueUnits',params.ArgI_50_Teff.Units, 'Notes', 'EC50 for ArgI-mediated T cell suppression');
p.UserData.Source = params.ArgI_50_Teff.Notes;
    p.UserData.derivedFrom = params.ArgI_50_Teff.derivedFrom;
p = addparameter(model,'NO_50_Teff',params.NO_50_Teff.Value,'ValueUnits',params.NO_50_Teff.Units, 'Notes', 'EC50 for NO-mediated T cell suppression');
p.UserData.Source = params.NO_50_Teff.Notes;
    p.UserData.derivedFrom = params.NO_50_Teff.derivedFrom;
p = addparameter(model,'ArgI_50_Treg',params.ArgI_50_Treg.Value,'ValueUnits',params.ArgI_50_Treg.Units, 'Notes', 'Half-maximal ArgI level of Treg expansion ');
p.UserData.Source = params.ArgI_50_Treg.Notes;
    p.UserData.derivedFrom = params.ArgI_50_Treg.derivedFrom;

% Add Reactions
% Recruitment of MDSC (Huang 2006, PMID: 17257744)
% Enhanced by IL-6 in PDAC (Mace et al. 2018)
reaction = addreaction(model,'null -> V_T.MDSC');
    set(reaction,'ReactionRate','k_MDSC_rec*V_T*(V_T.CCL2/(V_T.CCL2 + CCL2_50))*(1 + H_IL6_MDSC)*H_vasc');
    set(reaction,'Notes','Recruitment of MDSC to tumor (enhanced by IL-6; vascular-access gated H_vasc)');
% MDSC Death
reaction = addreaction(model,'V_T.MDSC -> null');
    set(reaction,'ReactionRate','k_MDSC_death*V_T.MDSC');
    set(reaction,'Notes','MDSC death in the tumor compartment');
% MDSC death upon tumor eradication
reaction = addreaction(model,'V_T.MDSC -> null');
    set(reaction,'ReactionRate','k_cell_clear*V_T.MDSC*(K_C2_recruit/(C_total^2 + K_C2_recruit))');
    set(reaction,'Notes','MDSC death upon tumor eradication');

% NO Degradation
reaction = addreaction(model,'V_T.NO -> null');
    set(reaction,'ReactionRate','k_NO_deg*V_T.NO');
    set(reaction,'Notes','NO degradation');
% ArgI Degradation
reaction = addreaction(model,'V_T.ArgI -> null');
    set(reaction,'ReactionRate','k_ArgI_deg*V_T.ArgI');
    set(reaction,'Notes','ArgI degradation');

% NO Secretion by MDSC
reaction = addreaction(model,'null -> V_T.NO');
    set(reaction,'ReactionRate','k_NO_sec*V_T.MDSC');
    set(reaction,'Notes','NO secretion from MDSC');
% ArgI Secretion by MDSC
reaction = addreaction(model,'null -> V_T.ArgI');
    set(reaction,'ReactionRate','k_ArgI_sec*V_T.MDSC');
    set(reaction,'Notes','ArgI secretion from MDSC');

% Set Default Hill Function for MDSC and -inostat
H_NO = addparameter(model,'H_NO',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for NO-mediated inhibition on Teff');
H_ArgI_Teff = addparameter(model,'H_ArgI_Teff',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for ariginase I-mediated inhibition on Teff');
H_ArgI_Treg = addparameter(model,'H_ArgI_Treg',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for ariginase I-mediated Th-to-Treg transdifferentiation');
H_MDSC = addparameter(model,'H_MDSC',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Combined MDSC suppression via NO (T cell dysfunction) and ArgI (arginine depletion)');

% IL-6-mediated enhancement of MDSC recruitment (PDAC-specific)
% Create Hill function (will be 0 unless rule is added by fibroblast module)
H_IL6_MDSC = addparameter(model,'H_IL6_MDSC',0,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for IL-6 enhancement of MDSC recruitment');
% Rule will be added by fibroblast_module_enhanced if IL-6 exists

% Add Hill Functions
addrule(model,'H_NO = V_T.NO/(NO_50_Teff+V_T.NO)','repeatedAssignment');
addrule(model,'H_ArgI_Teff = V_T.ArgI/(ArgI_50_Teff+V_T.ArgI)','repeatedAssignment');
addrule(model,'H_ArgI_Treg = V_T.ArgI/(ArgI_50_Treg+V_T.ArgI)','repeatedAssignment');
% Combined MDSC suppression: NO causes T cell dysfunction/apoptosis, ArgI depletes arginine
% These are independent mechanisms, combined using multiplicative "OR" logic
addrule(model,'H_MDSC = 1-(1-H_NO)*(1-H_ArgI_Teff)','repeatedAssignment');

model_rules = get(model,'Rules');

% Add -inostat drug mechanisms
if (inostat)
    p = addparameter(model,'IC50_inostat_C',params.IC50_inostat_C.Value,'ValueUnits',params.IC50_inostat_C.Units, 'Notes', '-inostat concentration for half-maximal tumor cell death ');
    p.UserData.Source = params.IC50_inostat_C.Notes;
        p.UserData.derivedFrom = params.IC50_inostat_C.derivedFrom;
    p = addparameter(model,'IC50_inostat_NO',params.IC50_inostat_NO.Value,'ValueUnits',params.IC50_inostat_NO.Units, 'Notes', 'half-maximal -inostat concentration for NO inhibition ');
    p.UserData.Source = params.IC50_inostat_NO.Notes;
        p.UserData.derivedFrom = params.IC50_inostat_NO.derivedFrom;
    p = addparameter(model,'IC50_inostat_CCL2',params.IC50_inostat_CCL2.Value,'ValueUnits',params.IC50_inostat_CCL2.Units, 'Notes', 'half-maximal -inostat concentration for CCL2 inhibition ');
    p.UserData.Source = params.IC50_inostat_CCL2.Notes;
        p.UserData.derivedFrom = params.IC50_inostat_CCL2.derivedFrom;
    p = addparameter(model,'IC50_inostat_ArgI',params.IC50_inostat_ArgI.Value,'ValueUnits',params.IC50_inostat_ArgI.Units, 'Notes', 'half-maximal -inostat concentration for Arg I inhibition ');
    p.UserData.Source = params.IC50_inostat_ArgI.Notes;
        p.UserData.derivedFrom = params.IC50_inostat_ArgI.derivedFrom;

    H_inostat_C = addparameter(model,'H_inostat_C',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for -inostat-mediated inhibition on cancer cell growth');
    H_inostat_ArgI = addparameter(model,'H_inostat_ArgI',1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', 'Hill function for -inostat-mediated inhibition on arginase I activity ');

    addrule(model,'H_inostat_C = V_T.inostat/(V_T.inostat+IC50_inostat_C)','repeatedAssignment');
    addrule(model,'H_inostat_ArgI = V_T.inostat/(V_T.inostat+IC50_inostat_ArgI)','repeatedAssignment');

    % Add -inostat drug-mediated effects
    for i = 1:length(model.reaction)
        if strcmp(model.reaction(i).reaction, 'null -> V_T.CCL2') && isempty(strfind(model.reaction(i).reaction, 'IC50_inostat_CCL2'))
            model.reaction(i).ReactionRate = [model.reaction(i).ReactionRate, '*(1-V_T.inostat/(V_T.inostat+IC50_inostat_CCL2))'];
        elseif strcmp(model.reaction(i).reaction, 'null -> V_T.NO') && isempty(strfind(model.reaction(i).reaction, 'IC50_inostat_NO'))
            model.reaction(i).ReactionRate = [model.reaction(i).ReactionRate, '*(1-V_T.inostat/(V_T.inostat+IC50_inostat_NO))'];
        elseif strcmp(model.reaction(i).reaction, 'null -> V_T.ArgI') && isempty(strfind(model.reaction(i).reaction, 'IC50_inostat_ArgI'))
            model.reaction(i).ReactionRate = [model.reaction(i).ReactionRate, '*(1-V_T.inostat/(V_T.inostat+IC50_inostat_ArgI))'];
        end
        for j = 1:length(cancer_types)
            if strcmp(model.reaction(i).reaction, ['null -> V_T.' cancer_types{j}]) && isempty(strfind(model.reaction(i).reaction, '*(1-H_inostat_C)'))
                model.reaction(i).ReactionRate = [model.reaction(i).ReactionRate, '*(1-H_inostat_C)'];
            end
        end
    end

    % Update Hill function for MDSC-mediated inhibition
    for i = 1:length(model_rules)
        if ~isempty(strfind(model_rules(i).Rule, 'H_MDSC = ')) && isempty(strfind(model_rules(i).Rule, 'H_inostat_ArgI'))
            model_rules(i).Rule = insertAfter(model_rules(i).Rule, 'H_ArgI_Teff', '*(1-H_inostat_ArgI)');
        end
    end

    % Add Pharmacokinetics of -inostat
    params_inostat    = pk_parameters(drugName);
    model = pk_module(model,'inostat',params_inostat,'o');
end


% MDSC suppression of CD8 killing is injected ONCE, into the k_C_Tcell_eff
% rule (alongside the existing (1-H_PD1_C1) and TGFb factors). Because the
% cancer-killing flux, R_Tcell, AND the antigen-release rate all reference the
% k_C_Tcell_eff symbol, this single edit suppresses all three consistently and
% by exactly one factor of (1-H_MDSC). Previously '*(1-H_MDSC)' was appended to
% the killing reaction rate while a separate insertAfter into the rule silently
% no-op'd (the anchor '*(1-H_PD1_C1)' did not match the space-separated rule
% text '* (1-H_PD1_C1)'), so the killing FLUX was suppressed but R_Tcell and
% antigen release over-counted killing (audit V7). The anchor below omits the
% leading '*' so it matches regardless of surrounding whitespace; the guard
% prevents double-insertion.
for i = 1:length(model_rules)
    if ~isempty(strfind(model_rules(i).Rule, 'k_C_Tcell_eff =')) ...
            && isempty(strfind(model_rules(i).Rule, '(1-H_MDSC)'))
        for j = 1:length(cancer_types)
            model_rules(i).Rule = insertAfter(model_rules(i).Rule, ['(1-H_PD1_' cancer_types{j} ')'], '*(1-H_MDSC)');
        end
    end
end

% Arginase amplification of TGFb-driven Th-to-Treg transdifferentiation.
% The base rate (k_Th_to_Treg*V_T.Th*H_TGFb_Th2Treg, set in Th_module.m) is anchored to
% Davidson 2007 Fig 1A, a TGFb+IL-2 iTreg-induction assay run with NO arginase /
% MDSC present (50/73/83% Foxp3+ at 48/72/96 h). So k_Th_to_Treg already encodes
% the arginase-free TGFb conversion rate. MDSC arginase (L-arginine depletion) is
% a co-factor that ENHANCES iTreg induction on top of TGFb, not a gate that
% licenses it. The prior form '...*H_ArgI_Treg' was a required multiplicative
% gate: since H_ArgI_Treg < 1 always, it suppressed conversion BELOW the
% Davidson-anchored rate and made arginase strictly necessary (audit consensus
% finding). The additive-amplifier form preserves the TGFb rate as the floor
% (H_ArgI_Treg->0 recovers Davidson exactly) and lets arginase push above it
% (H_ArgI_Treg->1 gives a (1+Emax_ArgI_Treg)x rate). Emax_ArgI_Treg is the max
% fractional amplification of Th->Treg conversion at saturating tumoral arginase.
% It is SBI-varied (weakly identifiable: V_T.ArgI varies across the virtual
% population via MDSC density, and Treg density is observed, so the joint
% posterior separates the arginase-independent floor k_Th_to_Treg from the
% arginase-dependent slope). Awaiting a submodel target quantifying the
% L-arginine-depletion / MDSC amplification of TGFb-driven iTreg induction.
Emax_ArgI_Treg = addparameter(model,'Emax_ArgI_Treg',params.Emax_ArgI_Treg.Value,'ValueUnits',params.Emax_ArgI_Treg.Units);
set(Emax_ArgI_Treg,'Notes','Max fractional arginase amplification of TGFb-driven Th-to-Treg transdifferentiation at saturating tumoral arginase');
Emax_ArgI_Treg.UserData.Source = params.Emax_ArgI_Treg.Notes;
Emax_ArgI_Treg.UserData.derivedFrom = params.Emax_ArgI_Treg.derivedFrom;
for i = 1:length(model.reaction)
    if strcmp(model.reaction(i).reaction, 'V_T.Th -> V_T.Treg')
        model.reaction(i).ReactionRate = [model.reaction(i).ReactionRate, '*(1 + Emax_ArgI_Treg*H_ArgI_Treg)'];
    end
end


----- FILE: core/modules/NK_module.m (187 lines) -----
% NK Cell Module
%
% Models NK cell recruitment, innate killing of tumor cells, and IFNg production.
% NK cells provide antigen-independent innate killing alongside CD8 T cells.
% NK function is suppressed by IL-10, TGFb, and MDSCs (ArgI/NO).
% NK-derived IFNg feeds into M2->M1 macrophage polarization. NK-derived XCL1
% recruits cDC1s (Bottcher 2018), completing the cross-priming feedback loop.
%
% Reactivated 2026-05-13 as part of the NK + chemotaxis activation (see
% notes/paper/nk_chemotaxis_activation_plan.md). Was previously disassembled;
% all required parameters restored to parameters/parameters_PDAC.m and
% parameters/pdac_priors.csv with "Initial estimate" provenance pending
% submodel target extraction.
%
% Inputs: model        -- SimBiology model object with four compartments
%         params       -- object containing model parameter Values, Units, and Notes
%         cancer_types -- cell array of cancer type names (e.g. {'C1'})
%
% Outputs: model -- SimBiology model object with new NK cell module

function model = NK_module(model, params, cancer_types)

% Add Species
NK = addspecies(model.Compartment(3), 'NK', 0, 'InitialAmountUnits', 'cell');
    set(NK, 'Notes', 'Number of NK cells in the tumor compartment');
NK_P = addspecies(model.Compartment(2), 'NK', params.NK_P_steady.Value, 'InitialAmountUnits', 'cell');
    set(NK_P, 'Notes', 'Number of NK cells in the peripheral compartment');

% Add Parameters
p = addparameter(model, 'k_NK_rec', params.k_NK_rec.Value, 'ValueUnits', params.k_NK_rec.Units, 'Notes', 'NK cell recruitment rate to tumor');
p.UserData.Source = params.k_NK_rec.Notes;
    p.UserData.derivedFrom = params.k_NK_rec.derivedFrom;
p = addparameter(model, 'k_NK_death', params.k_NK_death.Value, 'ValueUnits', params.k_NK_death.Units, 'Notes', 'NK cell death/turnover rate');
p.UserData.Source = params.k_NK_death.Notes;
    p.UserData.derivedFrom = params.k_NK_death.derivedFrom;
p = addparameter(model, 'k_NK_kill', params.k_NK_kill.Value, 'ValueUnits', params.k_NK_kill.Units, 'Notes', 'NK cell killing rate of tumor cells');
p.UserData.Source = params.k_NK_kill.Notes;
    p.UserData.derivedFrom = params.k_NK_kill.derivedFrom;
p = addparameter(model, 'K_NK_C', params.K_NK_C.Value, 'ValueUnits', params.K_NK_C.Units, 'Notes', 'NK-tumor association coefficient');
p.UserData.Source = params.K_NK_C.Notes;
    p.UserData.derivedFrom = params.K_NK_C.derivedFrom;
p = addparameter(model, 'k_IFNg_NK_sec', params.k_IFNg_NK_sec.Value, 'ValueUnits', params.k_IFNg_NK_sec.Units, 'Notes', 'IFNg secretion rate by NK cells');
p.UserData.Source = params.k_IFNg_NK_sec.Notes;
    p.UserData.derivedFrom = params.k_IFNg_NK_sec.derivedFrom;
p = addparameter(model, 'IL10_50_NK', params.IL10_50_NK.Value, 'ValueUnits', params.IL10_50_NK.Units, 'Notes', 'IL-10 EC50 for NK suppression');
p.UserData.Source = params.IL10_50_NK.Notes;
    p.UserData.derivedFrom = params.IL10_50_NK.derivedFrom;
p = addparameter(model, 'TGFb_50_NK', params.TGFb_50_NK.Value, 'ValueUnits', params.TGFb_50_NK.Units, 'Notes', 'TGFb EC50 for NK suppression');
p.UserData.Source = params.TGFb_50_NK.Notes;
    p.UserData.derivedFrom = params.TGFb_50_NK.derivedFrom;
p = addparameter(model, 'IL12_50_NK', params.IL12_50_NK.Value, 'ValueUnits', params.IL12_50_NK.Units, 'Notes', 'IL-12 EC50 for NK activation');
p.UserData.Source = params.IL12_50_NK.Notes;
    p.UserData.derivedFrom = params.IL12_50_NK.derivedFrom;
p = addparameter(model, 'q_NK_P_in', params.q_NK_P_in.Value, 'ValueUnits', params.q_NK_P_in.Units, 'Notes', 'NK peripheral homeostasis rate');
p.UserData.Source = params.q_NK_P_in.Notes;
    p.UserData.derivedFrom = params.q_NK_P_in.derivedFrom;
p = addparameter(model, 'NK_P_steady', params.NK_P_steady.Value, 'ValueUnits', params.NK_P_steady.Units, 'Notes', 'Peripheral NK steady-state count');
p.UserData.Source = params.NK_P_steady.Notes;
    p.UserData.derivedFrom = params.NK_P_steady.derivedFrom;
p = addparameter(model, 'vol_NK', params.vol_NK.Value, 'ValueUnits', params.vol_NK.Units, 'Notes', 'Volume of a single NK cell');
p.UserData.Source = params.vol_NK.Notes;
    p.UserData.derivedFrom = params.vol_NK.derivedFrom;

% Hill Functions (repeated assignment rules)
H_IL10_NK = addparameter(model, 'H_IL10_NK', 0, 'ValueUnits', 'dimensionless', 'ConstantValue', false, ...
    'Notes', 'Hill function for IL-10 suppression of NK function');
H_TGFb_NK = addparameter(model, 'H_TGFb_NK', 0, 'ValueUnits', 'dimensionless', 'ConstantValue', false, ...
    'Notes', 'Hill function for TGFb suppression of NK function');
H_IL12_NK = addparameter(model, 'H_IL12_NK', 0, 'ValueUnits', 'dimensionless', 'ConstantValue', false, ...
    'Notes', 'Hill function for IL-12 activation of NK function');

addrule(model, 'H_IL10_NK = V_T.IL10/(IL10_50_NK + V_T.IL10)', 'repeatedAssignment');
addrule(model, 'H_TGFb_NK = V_T.TGFb/(TGFb_50_NK + V_T.TGFb)', 'repeatedAssignment');
addrule(model, 'H_IL12_NK = V_T.IL12/(IL12_50_NK + V_T.IL12)', 'repeatedAssignment');

% Reactions
% Peripheral NK homeostasis (constant production + first-order turnover -> steady state at NK_P_steady)
reaction = addreaction(model, 'null -> V_P.NK');
    set(reaction, 'ReactionRate', 'q_NK_P_in*NK_P_steady');
    set(reaction, 'Notes', 'NK cell production in peripheral compartment');
reaction = addreaction(model, 'V_P.NK -> null');
    set(reaction, 'ReactionRate', 'q_NK_P_in*V_P.NK');
    set(reaction, 'Notes', 'NK cell turnover in peripheral compartment');

% NK recruitment to tumor.
% Gated by tumor presence (C_total^2 saturation, same pattern as Teff_module
% CD8 trafficking line ~255) and opposed by CXCL12 exclusion. The peripheral
% NK pool (V_P.NK) regenerates from null at q_NK_P_in*NK_P_steady, so it
% stays essentially constant at NK_P_steady — the (V_P.NK/NK_P_steady) ratio
% adds nothing dynamically and the mixed amount/parameter division was also
% the source of a "Dimensional analysis failed" SimBiology rejection (the
% module was disassembled because of this bug). Dropped to keep rate
% expression dimensionally clean: cell/(mL·day) × mL × dimensionless × dimensionless = cell/day.
reaction = addreaction(model, 'null -> V_T.NK');
    set(reaction, 'ReactionRate', 'k_NK_rec*V_T*(C_total^2/(C_total^2 + K_C2_recruit))*(1-H_CXCL12_Texcl)*H_vasc');
    set(reaction, 'Notes', 'NK cell recruitment to tumor (tumor-presence gated, CXCL12-opposed, vascular-access gated H_vasc)');

% NK death in tumor
reaction = addreaction(model, 'V_T.NK -> null');
    set(reaction, 'ReactionRate', 'k_NK_death*V_T.NK');
    set(reaction, 'Notes', 'NK cell death in tumor');

% NK clearance upon tumor eradication
reaction = addreaction(model, 'V_T.NK -> null');
    set(reaction, 'ReactionRate', 'k_cell_clear*V_T.NK*(K_C2_recruit/(C_total^2 + K_C2_recruit))');
    set(reaction, 'Notes', 'NK cell clearance upon tumor eradication');

% NK-derived IFNg secretion (suppressed by TGFb, enhanced by IL-12)
% IL-12 from cDC1 and M1 macrophages is a potent NK activator for IFNg production
reaction = addreaction(model, 'null -> V_T.IFNg');
    set(reaction, 'ReactionRate', 'k_IFNg_NK_sec*V_T.NK*(1-H_TGFb_NK)*(1+H_IL12_NK)');
    set(reaction, 'Notes', 'IFNg secretion by NK cells (suppressed by TGFb, enhanced by IL-12)');

% XCL1 axis: NK -> XCL1 -> cDC1 recruitment
% XCL1 species
addspecies(model.Compartment(3), 'XCL1', 0, 'InitialAmountUnits', 'nanomolarity');

% XCL1 parameters
p = addparameter(model, 'k_XCL1_NK', params.k_XCL1_NK.Value, 'ValueUnits', params.k_XCL1_NK.Units, 'Notes', 'XCL1 secretion rate by NK cells');
p.UserData.Source = params.k_XCL1_NK.Notes;
    p.UserData.derivedFrom = params.k_XCL1_NK.derivedFrom;
p = addparameter(model, 'k_XCL1_deg', params.k_XCL1_deg.Value, 'ValueUnits', params.k_XCL1_deg.Units, 'Notes', 'XCL1 degradation rate');
p.UserData.Source = params.k_XCL1_deg.Notes;
    p.UserData.derivedFrom = params.k_XCL1_deg.derivedFrom;
p = addparameter(model, 'XCL1_50_cDC1', params.XCL1_50_cDC1.Value, 'ValueUnits', params.XCL1_50_cDC1.Units, 'Notes', 'XCL1 EC50 for cDC1 recruitment');
p.UserData.Source = params.XCL1_50_cDC1.Notes;
    p.UserData.derivedFrom = params.XCL1_50_cDC1.derivedFrom;
p = addparameter(model, 'Emax_XCL1', params.Emax_XCL1.Value, 'ValueUnits', params.Emax_XCL1.Units, 'Notes', 'Max XCL1-driven cDC1 recruitment amplification (Hill modifier saturation)');
p.UserData.Source = params.Emax_XCL1.Notes;
    p.UserData.derivedFrom = params.Emax_XCL1.derivedFrom;

% H_XCL1_cDC1 Hill function (XCR1-mediated cDC1 chemotaxis to NK-derived XCL1)
% Defined fresh here; not used elsewhere in the model.
addparameter(model, 'H_XCL1_cDC1', 0, 'ValueUnits', 'dimensionless', 'ConstantValue', false, ...
    'Notes', 'Hill function for XCL1 induction of cDC1 recruitment (Bottcher 2018 NK->cDC1 axis)');
addrule(model, 'H_XCL1_cDC1 = V_T.XCL1/(XCL1_50_cDC1 + V_T.XCL1)', 'repeatedAssignment');

% XCL1 secretion by NK (suppressed by TGFb, enhanced by IL-12)
% Completes loop: IL-12 -> NK activation -> XCL1 -> cDC1 recruitment -> IL-12
reaction = addreaction(model, 'null -> V_T.XCL1');
    set(reaction, 'ReactionRate', 'k_XCL1_NK*V_T.NK*(1-H_TGFb_NK)*(1+H_IL12_NK)');
    set(reaction, 'Notes', 'XCL1 secretion by NK cells (suppressed by TGFb, enhanced by IL-12)');

% XCL1 degradation
reaction = addreaction(model, 'V_T.XCL1 -> null');
    set(reaction, 'ReactionRate', 'k_XCL1_deg*V_T.XCL1');
    set(reaction, 'Notes', 'XCL1 degradation');

% Get Model Rules for Updating
model_rules = get(model, 'Rules');

% NK cells are a small fraction of TIL (~1-5% in PDAC) and contribute negligibly
% to tumor volume (<0.0001%). Skipping the V_T volume contribution avoids a
% unit-handling instability seen empirically: adding V_T.NK*vol_NK/Ve_T to
% the volume rule produces a positive feedback loop (V_T scales NK recruitment,
% recruited NK adds to V_T) that diverges before evolve-to-diagnosis can
% establish tumor. The other cell volumes (vol_cell, vol_Tcell, vol_Mcell) work
% correctly because they have larger source pools / different recruitment patterns;
% rather than chase a subtle unit-bookkeeping issue for negligible biological
% effect, leave NK out of the volume rule.

% NK Killing of Cancer Cells and Antigen Release Update
if (exist('cancer_types', 'var'))
    for i = 1:length(cancer_types)
        % NK killing (suppressed by IL-10, TGFb, MDSCs; enhanced by IL-12)
        reaction = addreaction(model, ['V_T.' cancer_types{i} ' -> V_T.C_x']);
            set(reaction, 'ReactionRate', ['k_NK_kill*V_T.' cancer_types{i} ...
                '*V_T.NK/(V_T.NK+K_NK_C*C_total+cell)*(1-H_IL10_NK)*(1-H_TGFb_NK)*(1-H_MDSC)*(1+H_IL12_NK)']);
            set(reaction, 'Notes', 'NK cell-mediated killing of cancer cell');
        % Update antigen release rate (Rule 5)
        rule = get(model_rules(5), 'Rule');
        set(model_rules(5), 'Rule', [rule, '+k_NK_kill*V_T.' cancer_types{i} ...
            '*V_T.NK/(V_T.NK+K_NK_C*C_total+cell)*(1-H_IL10_NK)*(1-H_TGFb_NK)*(1-H_MDSC)*(1+H_IL12_NK)']);
    end
end

% XCL1 -> cDC1 cross-priming wire: amplify APC_module's cDC1 recruitment
% reaction (null -> V_T.cDC1, rate 'k_APC_death*cDC1_recruit_target_T*V_T*(1-H_pore_APC)')
% by *(1 + Emax_XCL1*H_XCL1_cDC1). Pattern mirrors macrophage_module's
% append-modify for Treg-mediated Teff exhaustion (line ~244).
for i = 1:length(model.reaction)
    if strcmp(model.reaction(i).reaction, 'null -> V_T.cDC1') && ...
       ~isempty(strfind(model.reaction(i).ReactionRate, 'cDC1_recruit_target_T'))
        model.reaction(i).ReactionRate = ...
            [model.reaction(i).ReactionRate, '*(1 + Emax_XCL1*H_XCL1_cDC1)'];
    end
end


----- FILE: core/modules/chemotaxis_module.m (125 lines) -----
% CXCL9/10 Chemotaxis Module
%
% Reactivated 2026-05-13 as part of the NK + chemotaxis activation (see
% notes/paper/nk_chemotaxis_activation_plan.md). Was previously disassembled;
% all required parameters restored to parameters/parameters_PDAC.m and
% parameters/pdac_priors.csv with "Initial estimate" provenance pending
% submodel target extraction (Mikucki 2015 / Dangaj 2019 / Peng 2015).
%
% Models IFNg-induced CXCL9/10 production and CXCR3-mediated recruitment
% of CD8 T cells and NK cells to the tumor. Creates the trafficking-level
% positive feedback loop: T cells -> IFNg -> CXCL9/10 -> more T cell
% recruitment -> more IFNg.
%
% CXCL9 and CXCL10 are lumped into a single species (V_T.CXCL9) representing
% total CXCR3 ligand concentration.
%
% Inputs: model  -- SimBiology model object with four compartments
%         params -- object containing model parameters
%
% Outputs: model -- SimBiology model object with chemotaxis module
%
% Dependencies: macrophage_module (Mac_M1), APC_module (mcDC1),
%               NK_module (NK, NK_P_steady), Teff_module (H_CXCL12_Texcl),
%               Th_module (Th species), fibroblast_module_enhanced (H_CXCL12_Texcl rule)
%
% Assembly order: after metabolism_module, before fibroblast_module_enhanced
%
% References:
%   Mikucki et al. (2015) Non-redundant requirement for CXCR3 signalling
%   during tumoricidal T-cell trafficking. Nat Commun. PMID: 26056112
%
%   Dangaj et al. (2019) Cooperation between constitutive and inducible
%   chemokines enables T cell engraftment and immune attack in solid tumors.
%   Cancer Cell. PMID: 30728497
%
%   Peng et al. (2015) PD-1 blockade enhances T-cell migration to tumors
%   by elevating IFN-gamma inducible chemokines. Cancer Res. PMID: 26297524

function model = chemotaxis_module(model, params)

% Add CXCL9 species in tumor compartment (lumped CXCR3 ligands)
CXCL9 = addspecies(model.Compartment(3), 'CXCL9', 0, 'InitialAmountUnits', 'nanomolarity');
set(CXCL9, 'Notes', 'Concentration of CXCL9/10 (lumped CXCR3 ligands) in the tumor compartment');

% Add Parameters
p = addparameter(model, 'k_CXCL9_sec', params.k_CXCL9_sec.Value, 'ValueUnits', params.k_CXCL9_sec.Units);
set(p, 'Notes', 'CXCL9/10 secretion rate by tumor cells, M1 macrophages, and cDC1s (IFNg-dependent)');
p.UserData.Source = params.k_CXCL9_sec.Notes;
p.UserData.derivedFrom = params.k_CXCL9_sec.derivedFrom;

p = addparameter(model, 'k_CXCL9_deg', params.k_CXCL9_deg.Value, 'ValueUnits', params.k_CXCL9_deg.Units);
set(p, 'Notes', 'CXCL9/10 degradation rate');
p.UserData.Source = params.k_CXCL9_deg.Notes;
p.UserData.derivedFrom = params.k_CXCL9_deg.derivedFrom;

p = addparameter(model, 'IFNg_50_CXCL9', params.IFNg_50_CXCL9.Value, 'ValueUnits', params.IFNg_50_CXCL9.Units);
set(p, 'Notes', 'IFNg EC50 for CXCL9/10 induction (JAK-STAT1 dependent)');
p.UserData.Source = params.IFNg_50_CXCL9.Notes;
p.UserData.derivedFrom = params.IFNg_50_CXCL9.derivedFrom;

p = addparameter(model, 'CXCL9_50_Trec', params.CXCL9_50_Trec.Value, 'ValueUnits', params.CXCL9_50_Trec.Units);
set(p, 'Notes', 'Half-maximal CXCL9/10 concentration for CXCR3-mediated recruitment');
p.UserData.Source = params.CXCL9_50_Trec.Notes;
p.UserData.derivedFrom = params.CXCL9_50_Trec.derivedFrom;

p = addparameter(model, 'k_CXCR3_rec', params.k_CXCR3_rec.Value, 'ValueUnits', params.k_CXCR3_rec.Units);
set(p, 'Notes', 'CXCR3-dependent CD8 T cell recruitment rate (additive to baseline q_CD8_T_in)');
p.UserData.Source = params.k_CXCR3_rec.Notes;
p.UserData.derivedFrom = params.k_CXCR3_rec.derivedFrom;

p = addparameter(model, 'k_CXCR3_NK_rec', params.k_CXCR3_NK_rec.Value, 'ValueUnits', params.k_CXCR3_NK_rec.Units);
set(p, 'Notes', 'CXCR3-dependent NK cell recruitment rate (additive to baseline k_NK_rec)');
p.UserData.Source = params.k_CXCR3_NK_rec.Notes;
p.UserData.derivedFrom = params.k_CXCR3_NK_rec.derivedFrom;

% Hill Functions (repeated assignment rules)
p = addparameter(model, 'H_IFNg_CXCL9', 0, 'ValueUnits', 'dimensionless', 'ConstantValue', false);
set(p, 'Notes', 'Hill function for IFNg induction of CXCL9/10 (JAK-STAT1)');
addrule(model, 'H_IFNg_CXCL9 = V_T.IFNg/(IFNg_50_CXCL9 + V_T.IFNg)', 'repeatedAssignment');

p = addparameter(model, 'H_CXCL9_Trec', 0, 'ValueUnits', 'dimensionless', 'ConstantValue', false);
set(p, 'Notes', 'Hill function for CXCR3-mediated T cell/NK recruitment');
addrule(model, 'H_CXCL9_Trec = V_T.CXCL9/(CXCL9_50_Trec + V_T.CXCL9)', 'repeatedAssignment');

% Reactions
% CXCL9/10 production by tumor cells, M1 macrophages, and mature cDC1s
% All three cell types produce CXCL9/10 in response to IFNg via JAK-STAT1
reaction = addreaction(model, 'null -> V_T.CXCL9');
set(reaction, 'ReactionRate', 'k_CXCL9_sec*(C_total + V_T.Mac_M1 + V_T.mcDC1)*H_IFNg_CXCL9');
set(reaction, 'Notes', 'CXCL9/10 production (IFNg-dependent, by tumor cells, M1 macrophages, and cDC1s)');

% CXCL9/10 degradation
reaction = addreaction(model, 'V_T.CXCL9 -> null');
set(reaction, 'ReactionRate', 'k_CXCL9_deg*V_T.CXCL9');
set(reaction, 'Notes', 'CXCL9/10 degradation in tumor compartment');

% CXCR3-dependent CD8 T cell recruitment (additive to baseline q_CD8_T_in)
% Tregs do NOT express CXCR3; only CD8 T cells are recruited via this axis
% Uses renamed species 'CD8' (not 'T') since Teff_module runs before this module
reaction = addreaction(model, 'V_C.CD8 -> V_T.CD8');
set(reaction, 'ReactionRate', 'k_CXCR3_rec*V_T*V_C.CD8*H_CXCL9_Trec*(1-H_CXCL12_Texcl)*H_vasc');
set(reaction, 'Notes', 'CXCR3-dependent CD8 T cell recruitment (additive, CXCL9-driven, CXCL12-opposed, vascular-access gated)');

% CXCR3-dependent Th1 cell recruitment (additive to baseline Th transport)
% Th1 cells express CXCR3; uses 'Th' since Th_module runs before this module
p = addparameter(model, 'k_CXCR3_Th_rec', params.k_CXCR3_Th_rec.Value, 'ValueUnits', params.k_CXCR3_Th_rec.Units);
set(p, 'Notes', 'CXCR3-dependent Th1 cell recruitment rate (additive to baseline q_Treg_T_in for Th)');
p.UserData.Source = params.k_CXCR3_Th_rec.Notes;
p.UserData.derivedFrom = params.k_CXCR3_Th_rec.derivedFrom;

reaction = addreaction(model, 'V_C.Th -> V_T.Th');
set(reaction, 'ReactionRate', 'k_CXCR3_Th_rec*V_T*V_C.Th*H_CXCL9_Trec*(1-H_CXCL12_Texcl)*H_vasc');
set(reaction, 'Notes', 'CXCR3-dependent Th1 recruitment (additive, CXCL9-driven, CXCL12-opposed, vascular-access gated)');

% CXCR3-dependent NK cell recruitment (additive to baseline k_NK_rec).
% V_P.NK ratio dropped for the same dimensional-analysis reason as in NK_module
% (peripheral pool regenerates from null, so ratio ≈ 1 contributes nothing
% dynamically and triggers SimBiology unit-resolution failures).
reaction = addreaction(model, 'null -> V_T.NK');
set(reaction, 'ReactionRate', 'k_CXCR3_NK_rec*V_T*(C_total^2/(C_total^2 + K_C2_recruit))*H_CXCL9_Trec*(1-H_CXCL12_Texcl)*H_vasc');
set(reaction, 'Notes', 'CXCR3-dependent NK cell recruitment (tumor-gated, CXCL9-driven, CXCL12-opposed, vascular-access gated)');

warning('off', 'SimBiology:DimAnalysisNotDone_MatlabFcn_Dimensionless');

end


----- FILE: core/modules/CCL5_Treg_module.m (98 lines) -----
% CCL5/CCR5-Mediated Treg Recruitment Module
%
% Models CCL5 secretion by cancer cells and CCR5-dependent Treg recruitment.
%
% Mechanism:
%   - PDAC cancer cells express FOXP3 which activates CCL5 transcription
%     (Wang et al. 2017 Oncogene)
%   - CCL5 binds CCR5 receptor on Tregs (but not CD8 T cells); CCR5-CCL5
%     axis drives Treg homing to PDAC tumors (Tan et al. 2009 J Immunol)
%   - This selectively recruits Tregs to the tumor microenvironment
%
% Inputs: model        -- SimBiology model object with four compartments
%         params       -- object containing model parameters
%
% Outputs: model -- SimBiology model object with CCL5/CCR5 module
%
% Dependencies: Treg_module must be called before this module
%               (V_T.Treg species must exist)
%
% References:
%   Wang X et al. (2017). Cancer-FOXP3 directly activated CCL5 to recruit
%   FOXP3+Treg cells in pancreatic ductal adenocarcinoma. Oncogene
%   36(21):3048-3058. DOI: 10.1038/onc.2016.458
%     -- supports cancer-cell CCL5 secretion via FOXP3
%
%   Tan MCB et al. (2009). Disruption of CCR5-dependent homing of regulatory
%   T cells inhibits tumor growth in a murine model of pancreatic cancer.
%   J Immunol 182(3):1746-1755. DOI: 10.4049/jimmunol.182.3.1746
%     -- supports CCR5-mediated Treg recruitment Hill function
%
%   Huffman AP et al. (2022). CCR2/CCR5 inhibitor permits the radiation-induced
%   effector T cell infiltration in pancreatic adenocarcinoma. J Immunother Cancer.
%   PMID: 35404390

function model = CCL5_Treg_module(model, params)

% Add CCL5 species in tumor compartment
CCL5 = addspecies(model.Compartment(3), 'CCL5', 0, 'InitialAmountUnits', 'nanomolarity');
set(CCL5, 'Notes', 'Concentration of CCL5 (RANTES) in the tumor compartment');

% Add Parameters
% CCL5 secretion rate by cancer cells
p = addparameter(model, 'k_CCL5_sec', params.k_CCL5_sec.Value, 'ValueUnits', params.k_CCL5_sec.Units);
set(p, 'Notes', 'Rate of CCL5 secretion by cancer cells (FOXP3-dependent)');
p.UserData.Source = params.k_CCL5_sec.Notes;
p.UserData.derivedFrom = params.k_CCL5_sec.derivedFrom;

% CCL5 degradation rate
p = addparameter(model, 'k_CCL5_deg', params.k_CCL5_deg.Value, 'ValueUnits', params.k_CCL5_deg.Units);
set(p, 'Notes', 'Rate of CCL5 degradation');
p.UserData.Source = params.k_CCL5_deg.Notes;
p.UserData.derivedFrom = params.k_CCL5_deg.derivedFrom;

% Half-maximal CCL5 concentration for Treg recruitment via CCR5
p = addparameter(model, 'CCL5_50_Treg', params.CCL5_50_Treg.Value, 'ValueUnits', params.CCL5_50_Treg.Units);
set(p, 'Notes', 'Half-maximal CCL5 concentration for CCR5-mediated Treg recruitment');
p.UserData.Source = params.CCL5_50_Treg.Notes;
p.UserData.derivedFrom = params.CCL5_50_Treg.derivedFrom;

% CCR5-dependent Treg recruitment rate (additional to baseline q_Treg_T_in)
p = addparameter(model, 'k_CCR5_Treg_rec', params.k_CCR5_Treg_rec.Value, 'ValueUnits', params.k_CCR5_Treg_rec.Units);
set(p, 'Notes', 'CCR5-dependent Treg recruitment rate to tumor');
p.UserData.Source = params.k_CCR5_Treg_rec.Notes;
p.UserData.derivedFrom = params.k_CCR5_Treg_rec.derivedFrom;

% Note: CCL5 secretion by iCAFs (was k_CCL5_sec_apsc) is now handled in
% fibroblast_module_enhanced.m where the iCAF species is defined.

% Add Hill function for CCL5-mediated recruitment
p = addparameter(model, 'H_CCL5_Treg', 1, 'ValueUnits', 'dimensionless', 'ConstantValue', false);
set(p, 'Notes', 'Hill function for CCL5/CCR5-mediated Treg recruitment');
addrule(model, 'H_CCL5_Treg = V_T.CCL5/(V_T.CCL5 + CCL5_50_Treg)', 'repeatedAssignment');

% Add Reactions
% CCL5 secretion by cancer cells
% Based on Wang et al. 2017 Oncogene: PDAC cancer cells express FOXP3 which
% directly activates CCL5 transcription (DOI 10.1038/onc.2016.458)
reaction = addreaction(model, 'null -> V_T.CCL5');
set(reaction, 'ReactionRate', 'k_CCL5_sec*C_total');
set(reaction, 'Notes', 'CCL5 secretion by PDAC cancer cells (FOXP3-driven)');

% Note: CCL5 secretion by iCAFs is handled in fibroblast_module_enhanced.m

% CCL5 degradation
reaction = addreaction(model, 'V_T.CCL5 -> null');
set(reaction, 'ReactionRate', 'k_CCL5_deg*V_T.CCL5');
set(reaction, 'Notes', 'CCL5 degradation in tumor compartment');

% CCR5-dependent Treg recruitment from central compartment
% This is ADDITIONAL to the existing baseline q_Treg_T_in recruitment
% Tregs express CCR5 while CD8 T cells do not, providing selective recruitment
reaction = addreaction(model, 'V_C.Treg -> V_T.Treg');
set(reaction, 'ReactionRate', 'k_CCR5_Treg_rec*V_T*V_C.Treg*H_CCL5_Treg*H_vasc');
set(reaction, 'Notes', 'CCR5-dependent Treg recruitment to tumor (CCL5-mediated, selective for Tregs; vascular-access gated H_vasc)');

warning('off', 'SimBiology:DimAnalysisNotDone_MatlabFcn_Dimensionless');

end


----- FILE: core/modules/TCR_KPR_module.m (71 lines) -----
% TCR Kintetic Proofreading with limited signaling Module
%
% Sub-module used by antigen module
%
% Inputs: model   -- SimBiology model object with four compartments
%         ID      -- T cell-antigen ID number [must be unique]
%         params  -- object containing model parameter Values, Units, and Notes
%
% Outputs: model -- SimBiology model object with new antigen module



function model = TCR_KPR_module(model,ID,params)

% Names
antigen_name = ['P' ID];
epitope_name = ['p' ID];
Tcell_name = ['T' ID];
i = 1;
Mp = ['M' num2str(i) epitope_name];

% Get Number of T Cell Clones
nTcells = howManyClones(model);

% add TCR parameters
k_TCR_on = addparameter(model,'k_TCR_on',params.k_TCR_on.Value,'ValueUnits',params.k_TCR_on.Units, 'Notes', 'Rate of TCR binding to MHC-peptide complex ');
k_TCR_on.UserData.Source = params.k_TCR_on.Notes;
    k_TCR_on.UserData.derivedFrom = params.k_TCR_on.derivedFrom;
k_TCR_off = addparameter(model,'k_TCR_off',params.k_TCR_off.Value,'ValueUnits',params.k_TCR_off.Units, 'Notes', 'Rate of TCR unbinding from MHC-peptide complex ');
k_TCR_off.UserData.Source = params.k_TCR_off.Notes;
    k_TCR_off.UserData.derivedFrom = params.k_TCR_off.derivedFrom;
k_TCR_p = addparameter(model,'k_TCR_p',params.k_TCR_p.Value,'ValueUnits',params.k_TCR_p.Units, 'Notes', 'Rate of MHC-peptide-TCR complex modification ');
k_TCR_p.UserData.Source = params.k_TCR_p.Notes;
    k_TCR_p.UserData.derivedFrom = params.k_TCR_p.derivedFrom;
phi_TCR = addparameter(model,'phi_TCR',params.phi_TCR.Value,'ValueUnits',params.phi_TCR.Units, 'Notes', 'Rate of MHC-peptide-TCR complex with maximal modification that leads to non-signaling');
phi_TCR.UserData.Source = params.phi_TCR.Notes;
    phi_TCR.UserData.derivedFrom = params.phi_TCR.derivedFrom;
N_TCR = addparameter(model,'N_TCR',params.N_TCR.Value,'ValueUnits',params.N_TCR.Units, 'Notes', 'Number of modifcation steps for MHC-peptide-TCR complex ');
N_TCR.UserData.Source = params.N_TCR.Notes;
    N_TCR.UserData.derivedFrom = params.N_TCR.derivedFrom;
TCR_tot = addparameter(model,'TCR_tot',params.TCR_tot.Value,'ValueUnits',params.TCR_tot.Units, 'Notes', 'Total number of TCR molecules per naive T cell ');
TCR_tot.UserData.Source = params.TCR_tot.Notes;
    TCR_tot.UserData.derivedFrom = params.TCR_tot.derivedFrom;
pTCR_MHC_tot = addparameter(model,'pTCR_MHC_tot',0,'ValueUnits',params.TCR_tot.Units,'ConstantValue',false, 'Notes', ['Total number of MHC-' epitope_name '-TCR complexes of all different activation levels (see Rules)']);

% This only works with 1 MHC at the moment
% Map T-cell names to correct clone parameter names
if strcmp(Tcell_name, 'T0')
    clone_param = 'n_CD4_clones';
elseif strcmp(Tcell_name, 'T1')
    clone_param = 'n_CD8_clones';
else
    clone_param = ['n_' Tcell_name '_clones']; % fallback for other types
end
P_T = ['A_s.' Mp '/' clone_param];
K_D = ['k_TCR_off/k_TCR_on'];
C_T   = ['(0.5 * (' P_T ' + TCR_tot + ' K_D ' - TCR_tot * sqrt(max(( (' P_T ' + TCR_tot + ' K_D ')/TCR_tot)^2 - 4*' P_T '/TCR_tot, 0)) ))'];
alpha = ['(k_TCR_p /( k_TCR_off + k_TCR_p))'];
beta  = ['k_TCR_off /( k_TCR_off + phi_TCR)'];

addrule(model,['pTCR_MHC_tot = ' beta ' * ' alpha '^N_TCR * ' C_T],'repeatedAssignment');
addrule(model,['H_' antigen_name ' = pTCR_MHC_tot/(pTCR_MHC_tot+' epitope_name '_50)'],'repeatedAssignment');

% Rename Objects
rename(k_TCR_on,['k_' Mp '_TCR_on']);
rename(k_TCR_off,['k_' Mp '_TCR_off']);
rename(k_TCR_p,['k_' Mp '_TCR_p']);
rename(phi_TCR,['phi_' Mp '_TCR']);
rename(N_TCR,['N_' Mp '_TCR']);
rename(TCR_tot,['TCR_' epitope_name '_tot']);
rename(pTCR_MHC_tot,['pTCR_' epitope_name '_MHC_tot']);


----- FILE: core/generated/observables.py (285 lines) -----
"""Observables generated by qsp-codegen from PDAC_model.sbml. Do not edit.

emitter: 0.1.0+d7b00e20a9a1
"""

STATES = (
    'V_C.CD8',
    'V_C.nCD8',
    'V_T.C1',
    'V_T.CCL2',
    'V_T.CD8',
    'V_T.CD8_TLA',
    'V_T.CD8_TLA_act',
    'V_T.CD8_exh',
    'V_T.CD8_pex',
    'V_T.CD8_vic',
    'V_T.C_x',
    'V_T.IL10',
    'V_T.IL6',
    'V_T.MDSC',
    'V_T.Mac_M1',
    'V_T.Mac_M2',
    'V_T.NK',
    'V_T.Th',
    'V_T.Th_exh',
    'V_T.Treg',
    'V_T.VEGF',
    'V_T.apCAF',
    'V_T.cDC1',
    'V_T.cDC2',
    'V_T.collagen',
    'V_T.iCAF',
    'V_T.mcDC1',
    'V_T.mcDC2',
    'V_T.myCAF',
    'V_T.qPSC',
)

CONSTANTS = {
    'V_C': 5.0,
    'V_Tmin': 1e-06,
    'Ve_T': 0.37,
    'cell': 1.0,
    'div_CD8': 1110000.0,
    'rho_collagen': 0.103,
    'vol_Mcell': 4849.04826081585,
    'vol_Tcell': 175.015709799539,
    'vol_apCAFcell': 2500.0,
    'vol_cell': 2572.44078451444,
    'vol_iCAFcell': 2000.0,
    'vol_myCAFcell': 3500.0,
    'vol_qPSCcell': 1500.0,
}

#: native * SI_FACTOR = SI. The rules are dimensionally consistent only in
#: SI, so inputs are converted in and results converted back out. Both the
#: arguments and the return value are therefore in the model's own units,
#: which is what the simulator writes and what a calibration target reads.
SI_FACTOR = {
    'V_C.CD8': 1.66053872801495e-24,
    'V_C.nCD8': 1.66053872801495e-24,
    'V_T.C1': 1.66053872801495e-24,
    'V_T.CCL2': 1e-12,
    'V_T.CD8': 1.66053872801495e-24,
    'V_T.CD8_TLA': 1.66053872801495e-24,
    'V_T.CD8_TLA_act': 1.66053872801495e-24,
    'V_T.CD8_exh': 1.66053872801495e-24,
    'V_T.CD8_pex': 1.66053872801495e-24,
    'V_T.CD8_vic': 1.66053872801495e-24,
    'V_T.C_x': 1.66053872801495e-24,
    'V_T.IL10': 1e-12,
    'V_T.IL6': 1e-12,
    'V_T.MDSC': 1.66053872801495e-24,
    'V_T.Mac_M1': 1.66053872801495e-24,
    'V_T.Mac_M2': 1.66053872801495e-24,
    'V_T.NK': 1.66053872801495e-24,
    'V_T.Th': 1.66053872801495e-24,
    'V_T.Th_exh': 1.66053872801495e-24,
    'V_T.Treg': 1.66053872801495e-24,
    'V_T.VEGF': 1e-15,
    'V_T.apCAF': 1.66053872801495e-24,
    'V_T.cDC1': 1.66053872801495e-24,
    'V_T.cDC2': 1.66053872801495e-24,
    'V_T.collagen': 1e-06,
    'V_T.iCAF': 1.66053872801495e-24,
    'V_T.mcDC1': 1.66053872801495e-24,
    'V_T.mcDC2': 1.66053872801495e-24,
    'V_T.myCAF': 1.66053872801495e-24,
    'V_T.qPSC': 1.66053872801495e-24,
    'V_C': 0.001,
    'V_Tmin': 1e-06,
    'Ve_T': 1.0,
    'cell': 1.66053872801495e-24,
    'div_CD8': 1.0,
    'rho_collagen': 1000.0,
    'vol_Mcell': 602214.199,
    'vol_Tcell': 602214.199,
    'vol_apCAFcell': 602214.199,
    'vol_cell': 602214.199,
    'vol_iCAFcell': 602214.199,
    'vol_myCAFcell': 602214.199,
    'vol_qPSCcell': 602214.199,
    'CAF_total_T': 1.66053872801495e-24,
    'CD4_total_T': 1.66053872801495e-24,
    'CD8_exh_total_T': 1.66053872801495e-24,
    'CD8_total_C': 1.66053872801495e-24,
    'CD8_total_T': 1.66053872801495e-24,
    'DC_total_T': 1.66053872801495e-24,
    'Mac_total_T': 1.66053872801495e-24,
    'Tcell_total_T': 1.66053872801495e-24,
    'Th_total_T': 1.66053872801495e-24,
    'V_C': 0.001,
    'V_T': 1e-06,
    'V_T.C1': 1.66053872801495e-24,
    'V_T.CCL2': 1e-12,
    'V_T.CD8': 1.66053872801495e-24,
    'V_T.CD8_TLA': 1.66053872801495e-24,
    'V_T.CD8_TLA_act': 1.66053872801495e-24,
    'V_T.IL10': 1e-12,
    'V_T.IL6': 1e-12,
    'V_T.MDSC': 1.66053872801495e-24,
    'V_T.Mac_M1': 1.66053872801495e-24,
    'V_T.Mac_M2': 1.66053872801495e-24,
    'V_T.NK': 1.66053872801495e-24,
    'V_T.Th_exh': 1.66053872801495e-24,
    'V_T.Treg': 1.66053872801495e-24,
    'V_T.VEGF': 1e-15,
    'V_T.apCAF': 1.66053872801495e-24,
    'V_T.iCAF': 1.66053872801495e-24,
    'cDC1_lineage_T': 1.66053872801495e-24,
    'cDC2_lineage_T': 1.66053872801495e-24,
    'immune_total_T': 1.66053872801495e-24,
    'lymphocyte_total_T': 1.66053872801495e-24,
    'mDC_total_T': 1.66053872801495e-24,
    'nucleated_total_T': 1.66053872801495e-24,
    'phi_collagen': 1.0,
    'rho_collagen': 1000.0,
}

OBSERVABLES = (
    'CAF_total_T',
    'CD4_total_T',
    'CD8_exh_total_T',
    'CD8_total_C',
    'CD8_total_T',
    'DC_total_T',
    'Mac_total_T',
    'Tcell_total_T',
    'Th_total_T',
    'V_C',
    'V_T',
    'V_T.C1',
    'V_T.CCL2',
    'V_T.CD8',
    'V_T.CD8_TLA',
    'V_T.CD8_TLA_act',
    'V_T.IL10',
    'V_T.IL6',
    'V_T.MDSC',
    'V_T.Mac_M1',
    'V_T.Mac_M2',
    'V_T.NK',
    'V_T.Th_exh',
    'V_T.Treg',
    'V_T.VEGF',
    'V_T.apCAF',
    'V_T.iCAF',
    'cDC1_lineage_T',
    'cDC2_lineage_T',
    'immune_total_T',
    'lymphocyte_total_T',
    'mDC_total_T',
    'nucleated_total_T',
    'phi_collagen',
    'rho_collagen',
)


def observables(states, constants=CONSTANTS):
    """Every symbol in OBSERVABLES, from a mapping over STATES.

    Native units in, native units out.
    """
    V_C_CD8 = states['V_C.CD8'] * 1.66053872801495e-24
    V_C_nCD8 = states['V_C.nCD8'] * 1.66053872801495e-24
    V_T_C1 = states['V_T.C1'] * 1.66053872801495e-24
    V_T_CCL2 = states['V_T.CCL2'] * 1e-12
    V_T_CD8 = states['V_T.CD8'] * 1.66053872801495e-24
    V_T_CD8_TLA = states['V_T.CD8_TLA'] * 1.66053872801495e-24
    V_T_CD8_TLA_act = states['V_T.CD8_TLA_act'] * 1.66053872801495e-24
    V_T_CD8_exh = states['V_T.CD8_exh'] * 1.66053872801495e-24
    V_T_CD8_pex = states['V_T.CD8_pex'] * 1.66053872801495e-24
    V_T_CD8_vic = states['V_T.CD8_vic'] * 1.66053872801495e-24
    V_T_C_x = states['V_T.C_x'] * 1.66053872801495e-24
    V_T_IL10 = states['V_T.IL10'] * 1e-12
    V_T_IL6 = states['V_T.IL6'] * 1e-12
    V_T_MDSC = states['V_T.MDSC'] * 1.66053872801495e-24
    V_T_Mac_M1 = states['V_T.Mac_M1'] * 1.66053872801495e-24
    V_T_Mac_M2 = states['V_T.Mac_M2'] * 1.66053872801495e-24
    V_T_NK = states['V_T.NK'] * 1.66053872801495e-24
    V_T_Th = states['V_T.Th'] * 1.66053872801495e-24
    V_T_Th_exh = states['V_T.Th_exh'] * 1.66053872801495e-24
    V_T_Treg = states['V_T.Treg'] * 1.66053872801495e-24
    V_T_VEGF = states['V_T.VEGF'] * 1e-15
    V_T_apCAF = states['V_T.apCAF'] * 1.66053872801495e-24
    V_T_cDC1 = states['V_T.cDC1'] * 1.66053872801495e-24
    V_T_cDC2 = states['V_T.cDC2'] * 1.66053872801495e-24
    V_T_collagen = states['V_T.collagen'] * 1e-06
    V_T_iCAF = states['V_T.iCAF'] * 1.66053872801495e-24
    V_T_mcDC1 = states['V_T.mcDC1'] * 1.66053872801495e-24
    V_T_mcDC2 = states['V_T.mcDC2'] * 1.66053872801495e-24
    V_T_myCAF = states['V_T.myCAF'] * 1.66053872801495e-24
    V_T_qPSC = states['V_T.qPSC'] * 1.66053872801495e-24
    V_C = constants['V_C'] * 0.001
    V_Tmin = constants['V_Tmin'] * 1e-06
    Ve_T = constants['Ve_T']
    cell = constants['cell'] * 1.66053872801495e-24
    div_CD8 = constants['div_CD8']
    rho_collagen = constants['rho_collagen'] * 1000.0
    vol_Mcell = constants['vol_Mcell'] * 602214.199
    vol_Tcell = constants['vol_Tcell'] * 602214.199
    vol_apCAFcell = constants['vol_apCAFcell'] * 602214.199
    vol_cell = constants['vol_cell'] * 602214.199
    vol_iCAFcell = constants['vol_iCAFcell'] * 602214.199
    vol_myCAFcell = constants['vol_myCAFcell'] * 602214.199
    vol_qPSCcell = constants['vol_qPSCcell'] * 602214.199

    CAF_total_T = V_T_iCAF + V_T_myCAF + V_T_apCAF
    Th_total_T = V_T_Th + V_T_Th_exh
    CD4_total_T = Th_total_T + V_T_Treg
    CD8_exh_total_T = V_T_CD8_exh + V_T_CD8_pex
    CD8_total_C = V_C_nCD8 * div_CD8 + V_C_CD8
    CD8_total_T = V_T_CD8 + V_T_CD8_exh + V_T_CD8_pex + V_T_CD8_vic
    DC_total_T = V_T_cDC1 + V_T_cDC2 + V_T_mcDC1 + V_T_mcDC2
    Mac_total_T = V_T_Mac_M1 + V_T_Mac_M2
    Tcell_total_T = CD8_total_T + CD4_total_T
    C_total = 0.0 * cell + V_T_C1
    T_total = 0.0 * cell + V_T_Treg + V_T_CD8 + V_T_Th
    M_total = V_T_Mac_M1 + V_T_Mac_M2
    V_T = V_Tmin + ((((V_T_C_x + C_total) * vol_cell) + ((V_T_CD8_exh + V_T_CD8_pex + V_T_Th_exh + T_total) * vol_Tcell) + M_total * vol_Mcell + V_T_qPSC * vol_qPSCcell + V_T_iCAF * vol_iCAFcell + V_T_myCAF * vol_myCAFcell + V_T_apCAF * vol_apCAFcell) / Ve_T) + V_T_collagen / rho_collagen
    cDC1_lineage_T = V_T_cDC1 + V_T_mcDC1
    cDC2_lineage_T = V_T_cDC2 + V_T_mcDC2
    immune_total_T = Tcell_total_T + Mac_total_T + V_T_MDSC + DC_total_T
    lymphocyte_total_T = Tcell_total_T + V_T_NK
    mDC_total_T = V_T_mcDC1 + V_T_mcDC2
    nucleated_total_T = V_T_C1 + V_T_C_x + CD8_total_T + V_T_Th + V_T_Th_exh + V_T_Treg + V_T_Mac_M1 + V_T_Mac_M2 + V_T_MDSC + V_T_cDC1 + V_T_cDC2 + V_T_mcDC1 + V_T_mcDC2 + V_T_qPSC + V_T_iCAF + V_T_myCAF + V_T_apCAF
    phi_collagen = V_T_collagen / rho_collagen / (V_T_collagen / rho_collagen + ((((V_T_C_x + C_total) * vol_cell) + ((V_T_CD8_exh + V_T_CD8_pex + V_T_Th_exh + T_total) * vol_Tcell) + M_total * vol_Mcell + V_T_qPSC * vol_qPSCcell + V_T_iCAF * vol_iCAFcell + V_T_myCAF * vol_myCAFcell + V_T_apCAF * vol_apCAFcell) / Ve_T) + V_Tmin)

    return {
        'CAF_total_T': CAF_total_T / 1.66053872801495e-24,
        'CD4_total_T': CD4_total_T / 1.66053872801495e-24,
        'CD8_exh_total_T': CD8_exh_total_T / 1.66053872801495e-24,
        'CD8_total_C': CD8_total_C / 1.66053872801495e-24,
        'CD8_total_T': CD8_total_T / 1.66053872801495e-24,
        'DC_total_T': DC_total_T / 1.66053872801495e-24,
        'Mac_total_T': Mac_total_T / 1.66053872801495e-24,
        'Tcell_total_T': Tcell_total_T / 1.66053872801495e-24,
        'Th_total_T': Th_total_T / 1.66053872801495e-24,
        'V_C': V_C / 0.001,
        'V_T': V_T / 1e-06,
        'V_T.C1': V_T_C1 / 1.66053872801495e-24,
        'V_T.CCL2': V_T_CCL2 / 1e-12,
        'V_T.CD8': V_T_CD8 / 1.66053872801495e-24,
        'V_T.CD8_TLA': V_T_CD8_TLA / 1.66053872801495e-24,
        'V_T.CD8_TLA_act': V_T_CD8_TLA_act / 1.66053872801495e-24,
        'V_T.IL10': V_T_IL10 / 1e-12,
        'V_T.IL6': V_T_IL6 / 1e-12,
        'V_T.MDSC': V_T_MDSC / 1.66053872801495e-24,
        'V_T.Mac_M1': V_T_Mac_M1 / 1.66053872801495e-24,
        'V_T.Mac_M2': V_T_Mac_M2 / 1.66053872801495e-24,
        'V_T.NK': V_T_NK / 1.66053872801495e-24,
        'V_T.Th_exh': V_T_Th_exh / 1.66053872801495e-24,
        'V_T.Treg': V_T_Treg / 1.66053872801495e-24,
        'V_T.VEGF': V_T_VEGF / 1e-15,
        'V_T.apCAF': V_T_apCAF / 1.66053872801495e-24,
        'V_T.iCAF': V_T_iCAF / 1.66053872801495e-24,
        'cDC1_lineage_T': cDC1_lineage_T / 1.66053872801495e-24,
        'cDC2_lineage_T': cDC2_lineage_T / 1.66053872801495e-24,
        'immune_total_T': immune_total_T / 1.66053872801495e-24,
        'lymphocyte_total_T': lymphocyte_total_T / 1.66053872801495e-24,
        'mDC_total_T': mDC_total_T / 1.66053872801495e-24,
        'nucleated_total_T': nucleated_total_T / 1.66053872801495e-24,
        'phi_collagen': phi_collagen,
        'rho_collagen': rho_collagen / 1000.0,
    }


----- FILE: calibration_targets/baseline_no_treatment/cd8_pct_baseline_li2022_PDAC_deriv001.yaml (588 lines) -----
study_interpretation: 'Li et al. (Cancer Cell 2022) performed mIHC on paired pre-treatment EUS-FNB biopsies
  and post-treatment surgical resection specimens from patients with resectable PDAC treated with neoadjuvant
  GVAX + nivolumab (Arm B of NCT02451982). Figure 2F ("Pre vs. Post") shows CD8+ T cell densities in matched
  pre- and post-treatment non-LA tumor areas connected by lines for each patient. The figure stratifies
  patients by OS (OS<2y, OS>2y); for calibration we pool across the OS subgroups, yielding n=10 paired
  patients in Arm B. Within-panel pre→post pair identity is preserved by the connecting lines; we digitized
  each patient''s pre and post value and compute the per-patient fold change (post/pre) as the paired
  observable.

  '
key_assumptions:
- 'Total CD8+ T cells (mIHC pan-CD8) map to V_T.CD8 + V_T.CD8_exh (exposed as CD8_total_T): the pan-CD8
  stain detects functional and exhausted subsets alike.

  '
- 'Pre-treatment values from BOTH trial arms are pooled. The pre-treatment EUS-FNB biopsy precedes any
  study intervention, so Arm A and Arm B patients are exchangeable at this timepoint and randomisation
  has not yet acted.

  '
- 'Levels are read directly off a linear-axis scatter (Figure 2F), so their read error is additive and
  uniform across patients. This is the reason the levels are carried as their own target: only the pre->post
  RATIO converts that constant absolute error into a 1/pre relative error and leaves low-baseline patients
  poorly determined.

  '
key_study_limitations:
- 'Values digitized from the scatter plot in Figure 2F; estimated digitization uncertainty +/-0.1-0.5%
  of nucleated cells.

  '
- '1 patient(s) read at 0.0% (below the mIHC detection floor) and are recorded at an epsilon of 0.1%.
  For a LEVEL this substitution is bounded and mild; it is only in a ratio that it becomes unbounded,
  which is why the corresponding fold-change target treats the same patient as censored.

  '
- 'Cross-panel patient identity is not recoverable, so these levels cannot be joined to any other Li 2022
  target on a per-patient basis. The values are stored in ascending order and are order statistics, not
  patient vectors.

  '
- 'Pre-treatment biopsies sampled limited tissue (EUS-FNB core) and may not fully capture tumor heterogeneity.

  '
observable:
  species:
  - CD8_total_T
  - nucleated_total_T
  units: dimensionless
  readout:
    quantity_kind: fraction
    assay_modality: mihc
    numerator_species:
    - CD8_total_T
    denominator_species:
    - nucleated_total_T
    experimental_denominator: 'All nucleated cells in tumor ROI (mIHC)'
    reference: null
  code: "def compute_observable(time, species_dict, constants):\n    \"\"\"Pre-treatment CD8+ cells as\
    \ a fraction of all nucleated cells.\n\n    Diagnosis-state (treatment-naive) level, matching the\
    \ pre-treatment\n    EUS-FNB biopsy arm of the Figure 2F paired design.\n    \"\"\"\n    numerator\
    \ = species_dict['CD8_total_T']\n    return numerator / species_dict['nucleated_total_T']\n"
  constants: []
  readout_time: 0.0
  readout_time_unit: day
experimental_context:
  species: human
  system: clinical.biopsy
  mouse_subspecifier: null
  indication: PDAC
  treatment:
    history:
    - treatment_naive
    status: off_treatment
    specifier: Pre-treatment EUS-FNB biopsy from NCT02451982, collected before the first vaccine dose.
      Arms A and B pooled.
  tissue_source: 'Pre-treatment endoscopic ultrasound fine-needle biopsy of primary resectable PDAC; non-lymphoid-aggregate
    tumor ROI.

    '
  assay_type: 'Multiplex immunohistochemistry (mIHC), reported as percent of all nucleated cells in the
    ROI.

    '
  stage:
    burden: moderate
    extent: resectable
  cell_lines: null
  culture_conditions: null
scenario:
  description: 'Treatment-naive diagnosis state of resectable PDAC. Corresponds to the QSP scenario baseline_no_treatment
    with evolve_to_diagnosis; the observable is evaluated at the diagnosis snapshot.

    '
  interventions: []
empirical_data:
  median:
  - 0.017095
  ci95:
  - - 0.00918
    - 0.02806
  units: dimensionless
  observed_distribution:
    statistics:
    - {stat: quantile, p: 0.25, value: 0.008935}
    - {stat: quantile, p: 0.5, value: 0.017095}
    - {stat: quantile, p: 0.75, value: 0.028945}
    spread_source: across_patient
  inputs:
  - name: val_01
    value: 0.0332
    units: dimensionless
    description: Pre-treatment CD8+ cells as a fraction of all nucleated cells in non-LA tumor ROI; Arm
      A (GVAX) patient 1.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX column, pre endpoint of line 1
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~3.32% of all cells in ROI
      description: Pre-treatment endpoint of patient-1 pre->post line in the CD8+ T (non-LA tumor area)
        subpanel of Figure 2F. Patient is in the OS<2y subgroup of GVAX.
      context: Figure 2F left subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_02
    value: 0.0224
    units: dimensionless
    description: Pre-treatment CD8+ cells as a fraction of all nucleated cells in non-LA tumor ROI; Arm
      A (GVAX) patient 2.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX column, pre endpoint of line 2
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~2.24% of all cells in ROI
      description: Pre-treatment endpoint of patient-2 pre->post line in the CD8+ T (non-LA tumor area)
        subpanel of Figure 2F. Patient is in the OS<2y subgroup of GVAX.
      context: Figure 2F left subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_03
    value: 0.0082
    units: dimensionless
    description: Pre-treatment CD8+ cells as a fraction of all nucleated cells in non-LA tumor ROI; Arm
      A (GVAX) patient 3.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX column, pre endpoint of line 3
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.82% of all cells in ROI
      description: Pre-treatment endpoint of patient-3 pre->post line in the CD8+ T (non-LA tumor area)
        subpanel of Figure 2F. Patient is in the OS<2y subgroup of GVAX.
      context: Figure 2F left subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_04
    value: 0.0316
    units: dimensionless
    description: Pre-treatment CD8+ cells as a fraction of all nucleated cells in non-LA tumor ROI; Arm
      A (GVAX) patient 4.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX column, pre endpoint of line 4
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~3.16% of all cells in ROI
      description: Pre-treatment endpoint of patient-4 pre->post line in the CD8+ T (non-LA tumor area)
        subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX.
      context: Figure 2F left subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_05
    value: 0.0056
    units: dimensionless
    description: Pre-treatment CD8+ cells as a fraction of all nucleated cells in non-LA tumor ROI; Arm
      A (GVAX) patient 5.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX column, pre endpoint of line 5
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.56% of all cells in ROI
      description: Pre-treatment endpoint of patient-5 pre->post line in the CD8+ T (non-LA tumor area)
        subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX.
      context: Figure 2F left subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_06
    value: 0.001
    units: dimensionless
    description: Pre-treatment CD8+ cells as a fraction of all nucleated cells in non-LA tumor ROI; Arm
      A (GVAX) patient 6.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX column, pre endpoint of line 6
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: below detection (pre=0.0% at axis baseline; floored to ~0.1%)
      description: Pre-treatment endpoint of patient-6 pre->post line in the CD8+ T (non-LA tumor area)
        subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX. Raw digitization value was 0.0%
        (at/below axis baseline); floored to 0.1% as a conservative mIHC detection limit. The actual biological
        value is below-detection but non-zero.
      context: Figure 2F left subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_07
    value: 0.02806
    units: dimensionless
    description: Pre-treatment CD8+ cells as a fraction of all nucleated cells in non-LA tumor ROI; Arm
      B (GVAX+nivolumab) patient 1.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 1
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~2.81% of all cells in ROI
      description: Pre-treatment endpoint of patient-1 pre->post line in the CD8+ T (non-LA tumor area)
        subpanel of Figure 2F. Patient is in the OS<2y subgroup of GVAX+Nivo.
      context: Figure 2F left subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_08
    value: 0.00918
    units: dimensionless
    description: Pre-treatment CD8+ cells as a fraction of all nucleated cells in non-LA tumor ROI; Arm
      B (GVAX+nivolumab) patient 2.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 2
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.92% of all cells in ROI
      description: Pre-treatment endpoint of patient-2 pre->post line in the CD8+ T (non-LA tumor area)
        subpanel of Figure 2F. Patient is in the OS<2y subgroup of GVAX+Nivo.
      context: Figure 2F left subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_09
    value: 0.0051
    units: dimensionless
    description: Pre-treatment CD8+ cells as a fraction of all nucleated cells in non-LA tumor ROI; Arm
      B (GVAX+nivolumab) patient 3.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 3
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.51% of all cells in ROI
      description: Pre-treatment endpoint of patient-3 pre->post line in the CD8+ T (non-LA tumor area)
        subpanel of Figure 2F. Patient is in the OS<2y subgroup of GVAX+Nivo.
      context: Figure 2F left subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_10
    value: 0.07143
    units: dimensionless
    description: Pre-treatment CD8+ cells as a fraction of all nucleated cells in non-LA tumor ROI; Arm
      B (GVAX+nivolumab) patient 4.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 4
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~7.14% of all cells in ROI
      description: Pre-treatment endpoint of patient-4 pre->post line in the CD8+ T (non-LA tumor area)
        subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX+Nivo.
      context: Figure 2F left subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_11
    value: 0.06786
    units: dimensionless
    description: Pre-treatment CD8+ cells as a fraction of all nucleated cells in non-LA tumor ROI; Arm
      B (GVAX+nivolumab) patient 5.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 5
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~6.79% of all cells in ROI
      description: Pre-treatment endpoint of patient-5 pre->post line in the CD8+ T (non-LA tumor area)
        subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX+Nivo.
      context: Figure 2F left subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_12
    value: 0.025
    units: dimensionless
    description: Pre-treatment CD8+ cells as a fraction of all nucleated cells in non-LA tumor ROI; Arm
      B (GVAX+nivolumab) patient 6.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 6
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~2.50% of all cells in ROI
      description: Pre-treatment endpoint of patient-6 pre->post line in the CD8+ T (non-LA tumor area)
        subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX+Nivo.
      context: Figure 2F left subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_13
    value: 0.01888
    units: dimensionless
    description: Pre-treatment CD8+ cells as a fraction of all nucleated cells in non-LA tumor ROI; Arm
      B (GVAX+nivolumab) patient 7.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 7
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~1.89% of all cells in ROI
      description: Pre-treatment endpoint of patient-7 pre->post line in the CD8+ T (non-LA tumor area)
        subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX+Nivo.
      context: Figure 2F left subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_14
    value: 0.0148
    units: dimensionless
    description: Pre-treatment CD8+ cells as a fraction of all nucleated cells in non-LA tumor ROI; Arm
      B (GVAX+nivolumab) patient 8.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 8
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~1.48% of all cells in ROI
      description: Pre-treatment endpoint of patient-8 pre->post line in the CD8+ T (non-LA tumor area)
        subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX+Nivo.
      context: Figure 2F left subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_15
    value: 0.01224
    units: dimensionless
    description: Pre-treatment CD8+ cells as a fraction of all nucleated cells in non-LA tumor ROI; Arm
      B (GVAX+nivolumab) patient 9.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 9
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~1.22% of all cells in ROI
      description: Pre-treatment endpoint of patient-9 pre->post line in the CD8+ T (non-LA tumor area)
        subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX+Nivo.
      context: Figure 2F left subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_16
    value: 0.01531
    units: dimensionless
    description: Pre-treatment CD8+ cells as a fraction of all nucleated cells in non-LA tumor ROI; Arm
      B (GVAX+nivolumab) patient 10.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 10
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~1.53% of all cells in ROI
      description: Pre-treatment endpoint of patient-10 pre->post line in the CD8+ T (non-LA tumor area)
        subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX+Nivo.
      context: Figure 2F left subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  assumptions: []
  distribution_code: "def derive_distribution(inputs, ureg):\n    import numpy as np\n    from maple.core.calibration\
    \ import population as pop\n\n    rng = np.random.default_rng(42)\n    n = sum(1 for k in inputs if\
    \ str(k).startswith(\"val_\"))\n    vals = [inputs[f\"val_{i:02d}\"] for i in range(1, n + 1)]\n\n\
    \    # center: point median with a bootstrap-median CI (measurement uncertainty)\n    median_obs,\
    \ ci95_lower, ci95_upper = pop.bootstrap_median(vals, rng=rng)\n\n    # population (omega): the measured\
    \ per-patient levels, resampled for a stable\n    # empirical spread -- no distributional or correlation\
    \ assumption.\n    return {\n        \"median_obs\": median_obs,\n        \"ci95_lower\": ci95_lower,\n\
    \        \"ci95_upper\": ci95_upper,\n        \"samples\": pop.empirical_population(vals, rng=rng,\
    \ n=10000),\n    }\n"
cohort_id: li2022_baseline
primary_data_source:
  source_tag: Li2022_CancerCell_PDAC_AntiPD1
  title: 'Multi-omic analyses of changes in the tumor microenvironment of pancreatic adenocarcinoma following
    neoadjuvant treatment with anti-PD-1 therapy

    '
  first_author: Li
  year: 2022
  doi: 10.1016/j.ccell.2022.10.001
  source_relevance:
    indication_match: exact
    indication_match_justification: 'Primary study cohort consists of human resectable PDAC patients treated
      with neoadjuvant GVAX + nivolumab, matching the model indication and the gvax_nivo_neoadjuvant scenario
      exactly.

      '
    species_source: human
    species_target: human
    source_quality: primary_human_clinical
    perturbation_type: pharmacological
    perturbation_relevance: 'Neoadjuvant GVAX + nivolumab; the model applies the same intervention stack
      in the gvax_nivo_neoadjuvant scenario, evaluated at day 21.

      '
    tme_compatibility: high
    tme_compatibility_notes: 'Paired pre-treatment biopsy and post-treatment surgical resection from the
      same patients; non-LA tumor areas represent the bulk desmoplastic TME.

      '
    validation_warnings:
    - 'Values digitized from scatter plots in Figure 2F, not tabulated data. Estimated reading precision
      ±0.1-0.5% of nucleated cells.

      '
    - 'Pre-treatment EUS-FNB biopsy cores sample less tissue than post-treatment resections, introducing
      a sampling asymmetry between the paired timepoints that is not explicitly modeled.

      '
secondary_data_sources: []
calibration_target_id: cd8_pct_baseline_li2022
cancer_type: PDAC
tags:
- figure-digitized
- per-patient
- baseline
- pooled-arms
- derived-from-fold-change-target
logfire_trace_id: null
extraction_model: null
extraction_reasoning_effort: null


----- FILE: calibration_targets/baseline_no_treatment/cd8gzmb_pct_baseline_li2022_PDAC_deriv001.yaml (582 lines) -----
study_interpretation: 'Li et al. (Cancer Cell 2022) performed mIHC on paired pre-treatment EUS-FNB biopsies
  and post-treatment surgical resection specimens from patients with resectable PDAC treated with neoadjuvant
  GVAX + nivolumab (Arm B of NCT02451982). Figure 2F right subpanel ("Pre vs. Post" for CD8+GZMB+ T cells)
  shows paired pre- and post-treatment CD8+GZMB+ effector T cell densities in non-LA tumor areas connected
  by lines for each patient. We pool OS<2y and OS>2y subgroups (3 + 7 = 10 patients) and compute the per-patient
  fold change (post/pre) as the paired observable. No zero pre-values; all 10 patients usable.

  '
key_assumptions:
- 'CD8+GZMB+ cytotoxic effectors map to V_T.CD8 (the non-exhausted, effector-competent pool) only; V_T.CD8_exh
  is taken to be GZMB-low/negative. Same mapping as the paired fold-change target.

  '
- 'Pre-treatment values from BOTH trial arms are pooled. The pre-treatment EUS-FNB biopsy precedes any
  study intervention, so Arm A and Arm B patients are exchangeable at this timepoint and randomisation
  has not yet acted.

  '
- 'Levels are read directly off a linear-axis scatter (Figure 2F), so their read error is additive and
  uniform across patients. This is the reason the levels are carried as their own target: only the pre->post
  RATIO converts that constant absolute error into a 1/pre relative error and leaves low-baseline patients
  poorly determined.

  '
key_study_limitations:
- 'Values digitized from the scatter plot in Figure 2F; estimated digitization uncertainty +/-0.1-0.5%
  of nucleated cells.

  '
- 'No patient read below the detection floor in this marker.

  '
- 'Cross-panel patient identity is not recoverable, so these levels cannot be joined to any other Li 2022
  target on a per-patient basis. The values are stored in ascending order and are order statistics, not
  patient vectors.

  '
- 'Pre-treatment biopsies sampled limited tissue (EUS-FNB core) and may not fully capture tumor heterogeneity.

  '
observable:
  species:
  - V_T.CD8
  - nucleated_total_T
  units: dimensionless
  readout:
    quantity_kind: fraction
    assay_modality: mihc
    numerator_species:
    - V_T.CD8
    denominator_species:
    - nucleated_total_T
    experimental_denominator: 'All nucleated cells in tumor ROI (mIHC)'
    reference: null
  code: "def compute_observable(time, species_dict, constants):\n    \"\"\"Pre-treatment CD8+GZMB+ cells\
    \ as a fraction of all nucleated cells.\n\n    Diagnosis-state (treatment-naive) level, matching the\
    \ pre-treatment\n    EUS-FNB biopsy arm of the Figure 2F paired design.\n    \"\"\"\n    numerator\
    \ = species_dict['V_T.CD8']\n    return numerator / species_dict['nucleated_total_T']\n"
  constants: []
  readout_time: 0.0
  readout_time_unit: day
experimental_context:
  species: human
  system: clinical.biopsy
  mouse_subspecifier: null
  indication: PDAC
  treatment:
    history:
    - treatment_naive
    status: off_treatment
    specifier: Pre-treatment EUS-FNB biopsy from NCT02451982, collected before the first vaccine dose.
      Arms A and B pooled.
  tissue_source: 'Pre-treatment endoscopic ultrasound fine-needle biopsy of primary resectable PDAC; non-lymphoid-aggregate
    tumor ROI.

    '
  assay_type: 'Multiplex immunohistochemistry (mIHC), reported as percent of all nucleated cells in the
    ROI.

    '
  stage:
    burden: moderate
    extent: resectable
  cell_lines: null
  culture_conditions: null
scenario:
  description: 'Treatment-naive diagnosis state of resectable PDAC. Corresponds to the QSP scenario baseline_no_treatment
    with evolve_to_diagnosis; the observable is evaluated at the diagnosis snapshot.

    '
  interventions: []
empirical_data:
  median:
  - 0.00447
  ci95:
  - - 0.00351
    - 0.0066
  units: dimensionless
  observed_distribution:
    statistics:
    - {stat: quantile, p: 0.25, value: 0.003405}
    - {stat: quantile, p: 0.5, value: 0.00447}
    - {stat: quantile, p: 0.75, value: 0.0067325}
    spread_source: across_patient
  inputs:
  - name: val_01
    value: 0.00415
    units: dimensionless
    description: Pre-treatment CD8+GZMB+ cells as a fraction of all nucleated cells in non-LA tumor ROI;
      Arm A (GVAX) patient 1.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX column, pre endpoint of line 1
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.41% of all cells in ROI
      description: Pre-treatment endpoint of patient-1 pre->post line in the CD8+GZMB+ T (non-LA tumor
        area) subpanel of Figure 2F. Patient is in the OS<2y subgroup of GVAX.
      context: Figure 2F right subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_02
    value: 0.00351
    units: dimensionless
    description: Pre-treatment CD8+GZMB+ cells as a fraction of all nucleated cells in non-LA tumor ROI;
      Arm A (GVAX) patient 2.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX column, pre endpoint of line 2
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.35% of all cells in ROI
      description: Pre-treatment endpoint of patient-2 pre->post line in the CD8+GZMB+ T (non-LA tumor
        area) subpanel of Figure 2F. Patient is in the OS<2y subgroup of GVAX.
      context: Figure 2F right subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_03
    value: 0.00138
    units: dimensionless
    description: Pre-treatment CD8+GZMB+ cells as a fraction of all nucleated cells in non-LA tumor ROI;
      Arm A (GVAX) patient 3.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX column, pre endpoint of line 3
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.14% of all cells in ROI
      description: Pre-treatment endpoint of patient-3 pre->post line in the CD8+GZMB+ T (non-LA tumor
        area) subpanel of Figure 2F. Patient is in the OS<2y subgroup of GVAX.
      context: Figure 2F right subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_04
    value: 0.00489
    units: dimensionless
    description: Pre-treatment CD8+GZMB+ cells as a fraction of all nucleated cells in non-LA tumor ROI;
      Arm A (GVAX) patient 4.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX column, pre endpoint of line 4
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.49% of all cells in ROI
      description: Pre-treatment endpoint of patient-4 pre->post line in the CD8+GZMB+ T (non-LA tumor
        area) subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX.
      context: Figure 2F right subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_05
    value: 0.00883
    units: dimensionless
    description: Pre-treatment CD8+GZMB+ cells as a fraction of all nucleated cells in non-LA tumor ROI;
      Arm A (GVAX) patient 5.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX column, pre endpoint of line 5
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.88% of all cells in ROI
      description: Pre-treatment endpoint of patient-5 pre->post line in the CD8+GZMB+ T (non-LA tumor
        area) subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX.
      context: Figure 2F right subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_06
    value: 0.00819
    units: dimensionless
    description: Pre-treatment CD8+GZMB+ cells as a fraction of all nucleated cells in non-LA tumor ROI;
      Arm A (GVAX) patient 6.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX column, pre endpoint of line 6
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.82% of all cells in ROI
      description: Pre-treatment endpoint of patient-6 pre->post line in the CD8+GZMB+ T (non-LA tumor
        area) subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX.
      context: Figure 2F right subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_07
    value: 0.00713
    units: dimensionless
    description: Pre-treatment CD8+GZMB+ cells as a fraction of all nucleated cells in non-LA tumor ROI;
      Arm B (GVAX+nivolumab) patient 1.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 1
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.71% of all cells in ROI
      description: Pre-treatment endpoint of patient-1 pre->post line in the CD8+GZMB+ T (non-LA tumor
        area) subpanel of Figure 2F. Patient is in the OS<2y subgroup of GVAX+Nivo.
      context: Figure 2F right subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_08
    value: 0.00362
    units: dimensionless
    description: Pre-treatment CD8+GZMB+ cells as a fraction of all nucleated cells in non-LA tumor ROI;
      Arm B (GVAX+nivolumab) patient 2.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 2
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.36% of all cells in ROI
      description: Pre-treatment endpoint of patient-2 pre->post line in the CD8+GZMB+ T (non-LA tumor
        area) subpanel of Figure 2F. Patient is in the OS<2y subgroup of GVAX+Nivo.
      context: Figure 2F right subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_09
    value: 0.00309
    units: dimensionless
    description: Pre-treatment CD8+GZMB+ cells as a fraction of all nucleated cells in non-LA tumor ROI;
      Arm B (GVAX+nivolumab) patient 3.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 3
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.31% of all cells in ROI
      description: Pre-treatment endpoint of patient-3 pre->post line in the CD8+GZMB+ T (non-LA tumor
        area) subpanel of Figure 2F. Patient is in the OS<2y subgroup of GVAX+Nivo.
      context: Figure 2F right subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_10
    value: 0.00213
    units: dimensionless
    description: Pre-treatment CD8+GZMB+ cells as a fraction of all nucleated cells in non-LA tumor ROI;
      Arm B (GVAX+nivolumab) patient 4.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 4
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.21% of all cells in ROI
      description: Pre-treatment endpoint of patient-4 pre->post line in the CD8+GZMB+ T (non-LA tumor
        area) subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX+Nivo.
      context: Figure 2F right subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_11
    value: 0.00362
    units: dimensionless
    description: Pre-treatment CD8+GZMB+ cells as a fraction of all nucleated cells in non-LA tumor ROI;
      Arm B (GVAX+nivolumab) patient 5.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 5
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.36% of all cells in ROI
      description: Pre-treatment endpoint of patient-5 pre->post line in the CD8+GZMB+ T (non-LA tumor
        area) subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX+Nivo.
      context: Figure 2F right subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_12
    value: 0.00245
    units: dimensionless
    description: Pre-treatment CD8+GZMB+ cells as a fraction of all nucleated cells in non-LA tumor ROI;
      Arm B (GVAX+nivolumab) patient 6.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 6
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.24% of all cells in ROI
      description: Pre-treatment endpoint of patient-6 pre->post line in the CD8+GZMB+ T (non-LA tumor
        area) subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX+Nivo.
      context: Figure 2F right subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_13
    value: 0.0066
    units: dimensionless
    description: Pre-treatment CD8+GZMB+ cells as a fraction of all nucleated cells in non-LA tumor ROI;
      Arm B (GVAX+nivolumab) patient 7.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 7
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.66% of all cells in ROI
      description: Pre-treatment endpoint of patient-7 pre->post line in the CD8+GZMB+ T (non-LA tumor
        area) subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX+Nivo.
      context: Figure 2F right subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_14
    value: 0.00904
    units: dimensionless
    description: Pre-treatment CD8+GZMB+ cells as a fraction of all nucleated cells in non-LA tumor ROI;
      Arm B (GVAX+nivolumab) patient 8.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 8
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.90% of all cells in ROI
      description: Pre-treatment endpoint of patient-8 pre->post line in the CD8+GZMB+ T (non-LA tumor
        area) subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX+Nivo.
      context: Figure 2F right subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_15
    value: 0.0066
    units: dimensionless
    description: Pre-treatment CD8+GZMB+ cells as a fraction of all nucleated cells in non-LA tumor ROI;
      Arm B (GVAX+nivolumab) patient 9.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 9
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.66% of all cells in ROI
      description: Pre-treatment endpoint of patient-9 pre->post line in the CD8+GZMB+ T (non-LA tumor
        area) subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX+Nivo.
      context: Figure 2F right subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_16
    value: 0.00479
    units: dimensionless
    description: Pre-treatment CD8+GZMB+ cells as a fraction of all nucleated cells in non-LA tumor ROI;
      Arm B (GVAX+nivolumab) patient 10.
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2F, GVAX+Nivo column, pre endpoint of line 10
    value_snippet: null
    figure_excerpt:
      figure_id: Figure 2F
      value: ~0.48% of all cells in ROI
      description: Pre-treatment endpoint of patient-10 pre->post line in the CD8+GZMB+ T (non-LA tumor
        area) subpanel of Figure 2F. Patient is in the OS>2y subgroup of GVAX+Nivo.
      context: Figure 2F right subpanel, header "Pre vs. Post"; y-axis "% of All Cells in the ROI" (linear);
        four categorical groups under GVAX and GVAX+Nivo arms, each with Pre and Post tick marks connected
        by per-patient lines. Digitized via WebPlotDigitizer from the Li 2022 Cancer Cell main article
        PDF (Author Manuscript page 32).
    table_excerpt: null
    input_type: direct_parameter
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2F
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  assumptions: []
  distribution_code: "def derive_distribution(inputs, ureg):\n    import numpy as np\n    from maple.core.calibration\
    \ import population as pop\n\n    rng = np.random.default_rng(42)\n    n = sum(1 for k in inputs if\
    \ str(k).startswith(\"val_\"))\n    vals = [inputs[f\"val_{i:02d}\"] for i in range(1, n + 1)]\n\n\
    \    # center: point median with a bootstrap-median CI (measurement uncertainty)\n    median_obs,\
    \ ci95_lower, ci95_upper = pop.bootstrap_median(vals, rng=rng)\n\n    # population (omega): the measured\
    \ per-patient levels, resampled for a stable\n    # empirical spread -- no distributional or correlation\
    \ assumption.\n    return {\n        \"median_obs\": median_obs,\n        \"ci95_lower\": ci95_lower,\n\
    \        \"ci95_upper\": ci95_upper,\n        \"samples\": pop.empirical_population(vals, rng=rng,\
    \ n=10000),\n    }\n"
cohort_id: li2022_baseline
primary_data_source:
  source_tag: Li2022_CancerCell_PDAC_AntiPD1
  title: 'Multi-omic analyses of changes in the tumor microenvironment of pancreatic adenocarcinoma following
    neoadjuvant treatment with anti-PD-1 therapy

    '
  first_author: Li
  year: 2022
  doi: 10.1016/j.ccell.2022.10.001
  source_relevance:
    indication_match: exact
    indication_match_justification: 'Primary study cohort consists of human resectable PDAC patients treated
      with neoadjuvant GVAX + nivolumab, matching the model indication and the gvax_nivo_neoadjuvant scenario
      exactly.

      '
    species_source: human
    species_target: human
    source_quality: primary_human_clinical
    perturbation_type: pharmacological
    perturbation_relevance: 'Neoadjuvant GVAX + nivolumab; the model applies the same intervention stack
      in the gvax_nivo_neoadjuvant scenario, evaluated at day 21.

      '
    tme_compatibility: high
    tme_compatibility_notes: 'Paired pre-treatment biopsy and post-treatment surgical resection from the
      same patients; non-LA tumor areas represent the bulk desmoplastic TME.

      '
    validation_warnings:
    - 'Values digitized from scatter plots in Figure 2F, not tabulated data. Estimated reading precision
      ±0.1-0.5% of nucleated cells.

      '
    - 'Pre-treatment EUS-FNB biopsy cores sample less tissue than post-treatment resections, introducing
      a sampling asymmetry between the paired timepoints that is not explicitly modeled.

      '
secondary_data_sources: []
calibration_target_id: cd8gzmb_pct_baseline_li2022
cancer_type: PDAC
tags:
- figure-digitized
- per-patient
- baseline
- pooled-arms
- derived-from-fold-change-target
logfire_trace_id: null
extraction_model: null
extraction_reasoning_effort: null


----- FILE: calibration_targets/baseline_no_treatment/treg_fraction_baseline_PDAC_deriv001.yaml (193 lines) -----
study_interpretation: |
  Kiryu et al. (BMC Cancer 2021) analyzed immune-cell infiltrates in the tumor microenvironment of 85 patients with pancreatic ductal adenocarcinoma who underwent R0 surgical resection. Formalin-fixed, paraffin-embedded primary tumor specimens were sectioned at 4 micrometers and stained by single-plex chromogenic immunohistochemistry for CD3, CD4, CD8, PD-1, and Foxp3. The authors report median densities from 10 random tumor fields at 400x: CD3+ = 942.5 cells/mm^2, CD4+ = 153.1 cells/mm^2, CD8+ = 111.2 cells/mm^2, and Foxp3+ = 48.5 cells/mm^2. For calibration, we derive the Foxp3+ fraction among all T cells as Foxp3+/CD3+ = 48.5/942.5 = 0.0515. Using this ratio rather than absolute density avoids the need to estimate tumor tissue area (and its dominant stromal component in PDAC), since the area factor cancels in the ratio. Both densities come from the same cohort and tissue sections, ensuring internal consistency.
key_assumptions:
- |
  The Foxp3+/CD3+ ratio (48.5/942.5 = 0.0515) is derived from paper-reported median densities measured on serial sections from the same cohort. Because both numerator and denominator are expressed as cells/mm^2 of tumor area, the tissue area cancels, eliminating any dependence on stromal fraction or cellularity.
- |
  Foxp3+ cells identified by single-marker IHC are interpreted as regulatory T cells (Tregs), acknowledging that transient Foxp3 expression in activated conventional CD4+ T cells may introduce some contamination but is standard for Treg quantification in FFPE tissues.
- |
  CD3+ cells are taken as a proxy for all T cells in the tumor, mapping to the sum of all T cell species in the model (CD8, Th, Treg, and their exhausted counterparts). CD3 is a pan-T-cell marker expressed on virtually all T cell subsets regardless of functional state.
- |
  Because the study reports only median densities without any dispersion metric (no SD, SEM, or IQR), a coefficient of variation of 1.0 (100%) is assumed for the ratio to construct a lognormal uncertainty distribution. This is a conservative estimate; the true CV of the ratio may be lower since both numerator and denominator are measured on the same sections (positive correlation reduces ratio variance).
- |
  Patients are treated as systemically treatment-naive at the time of tissue sampling because the study does not report any neoadjuvant chemotherapy or radiotherapy; chemotherapy was administered to 80% of patients only upon recurrence after surgery.
key_study_limitations:
- |
  Single-center retrospective cohort from a Japanese institution (n=85), which may limit generalizability to broader PDAC populations and different treatment settings.
- |
  Foxp3+ and CD3+ T cell densities were measured on separate serial sections with single-marker chromogenic IHC, which may introduce section-to-section variability compared to multiplex staining on a single slide.
- |
  The paper reports only median densities without any dispersion measure (no SD, SEM, or IQR for any marker), requiring an assumed coefficient of variation for uncertainty quantification.
- |
  Single-marker Foxp3 IHC cannot fully distinguish suppressive Tregs from transiently Foxp3-expressing effector CD4+ T cells, potentially biasing the estimated Treg fraction upward.
- |
  CD4+ (153.1) + CD8+ (111.2) = 264.3 cells/mm^2 is substantially less than CD3+ (942.5 cells/mm^2), suggesting that single-marker CD4/CD8 IHC underdetects T cell subsets relative to the pan-T-cell CD3 marker. This discrepancy does not affect the Foxp3+/CD3+ ratio but indicates variable staining sensitivity across markers.
observable:
  code: |
    def compute_observable(time, species_dict, constants):
        # Fraction of Foxp3+ regulatory T cells among all T cells
        # in the primary tumor compartment (analogous to Foxp3+/CD3+ from IHC).
        treg = species_dict['V_T.Treg']
        total_t = species_dict['Tcell_total_T']
        frac = (treg / total_t)
        return frac
  units: dimensionless
  readout_time: 0.0
  readout_time_unit: day
  species:
  - V_T.Treg
  - Tcell_total_T
  constants: []
  support: unit_interval
  mapping_rationale: |
    The paper reports median IHC densities (cells/mm^2) for Foxp3+ and CD3+ T cells on serial 4-um FFPE sections from the same PDAC cohort. Taking the ratio Foxp3+/CD3+ = 48.5/942.5 yields the fraction of Foxp3+ T cells among all T cells, independent of tissue area and stromal fraction. In the QSP model, CD3+ maps to the sum of all T cell species in V_T (CD8, Th, Treg, and exhausted counterparts), so the observable is V_T.Treg / (V_T.Treg + V_T.CD8 + V_T.Th + V_T.CD8_exh + V_T.Th_exh).
  readout:
    quantity_kind: fraction
    assay_modality: ihc
    numerator_species:
    - V_T.Treg
    denominator_species:
    - Tcell_total_T
    experimental_denominator: 'CD3+ T cells (pan-T-cell marker, 942.5 cells/mm^2 from same cohort/sections)'
    reference: null
  aggregation: null
experimental_context:
  species: human
  system: clinical.resection
  mouse_subspecifier: null
  indication: PDAC
  treatment:
    history:
    - treatment_naive
    status: off_treatment
    specifier: |
      Patients underwent R0 surgical resection for PDAC with no neoadjuvant systemic therapy reported; 80% later received chemotherapy only after recurrence, so tumors at the time of resection are treated as treatment-naive for systemic therapy.
  stage: null
  cell_lines: null
  culture_conditions: null
  tissue_source: |
    Formalin-fixed, paraffin-embedded primary PDAC tumor tissue from R0 surgical resections.
  assay_type: Single-plex chromogenic immunohistochemistry for Foxp3 and CD3 on serial 4-micrometer sections.
scenario:
  description: |
    Untreated primary PDAC tumor at the time of R0 surgical resection, before any adjuvant or recurrence-directed systemic therapy.
  interventions:
  - intervention_description: |
      No systemic anti-cancer therapy prior to surgery; patients underwent standard R0 pancreatic resection as initial treatment, and tumor tissue obtained at surgery was used for immunohistochemistry.
empirical_data:
  median:
  - 0.0515
  ci95:
  - - 0.01008
    - 0.263
  units: dimensionless
  # ci95 width is an ASSUMED CV=1.0 (the paper reports only median densities, no
  # dispersion), not a measured across-patient spread. Excluded from omega
  # conditioning; still constrains the Treg-fraction center via `median`.
  observed_distribution:
    statistics:
    - {stat: quantile, p: 0.5, value: 0.0515}
    - {stat: ci95_lo, value: 0.01008}
    - {stat: ci95_hi, value: 0.263}
    spread_source: center_only
  inputs:
  - name: foxp3_density_median
    value: 48.5
    units: cell / millimeter**2
    description: |
      Reported median Foxp3+ T cell density in PDAC tumor areas from 10 random fields at 400x magnification on 4-um sections.
    source_ref: Kiryu2021_Foxp3_Treg_PDAC
    value_location: |
      Results section, paragraph on Foxp3+ T cell density.
    value_snippet: |
      The average of Foxp3+ T cell numbers from 10 random tumor areas was 48.5 /mm^{2}.
    input_type: direct_parameter
    conversion_formula: null
    source_type: text
    figure_id: null
    extraction_method: null
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: cd3_density_median
    value: 942.5
    units: cell / millimeter**2
    description: |
      Reported median CD3+ T cell density in PDAC tumor areas from the same cohort, same counting methodology (10 random fields, 400x, 4-um sections). Used as denominator to derive the Foxp3+/CD3+ fraction.
    source_ref: Kiryu2021_Foxp3_Treg_PDAC
    value_location: |
      Results section, paragraph on TIL density.
    value_snippet: |
      The average of CD3+ T cell numbers from 10 random tumor areas was 942.5 /mm^{2}.
    input_type: direct_parameter
    conversion_formula: null
    source_type: text
    figure_id: null
    extraction_method: null
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  assumptions:
  - name: assumed_cv_fraction
    value: 1.0
    units: dimensionless
    description: |
      Assumed coefficient of variation for the Foxp3+/CD3+ ratio used to construct a lognormal distribution around the derived central value.
    rationale: |
      The study reports only median cell densities without any dispersion measure. Published immune cell fractions in solid tumors commonly show coefficients of variation on the order of 50-200%. We assume CV=1.0 (100%) as a conservative estimate. The true CV of the ratio may be lower than for individual densities since both are measured on the same tissue sections (positive covariance reduces ratio variance).
  distribution_code: |
    def derive_distribution(inputs, ureg):
        import numpy as np

        foxp3 = inputs['foxp3_density_median']
        cd3 = inputs['cd3_density_median']
        cv = inputs['assumed_cv_fraction']

        # Derive the Foxp3+/CD3+ fraction as the lognormal median (point estimate)
        ratio = (foxp3 / cd3).to('dimensionless')
        m = ratio.magnitude

        # Lognormal with median m and dispersion from the assumed CV
        # CV^2 = exp(sigma^2) - 1  =>  sigma = sqrt(log(1 + CV^2))
        sigma = np.sqrt(np.log(1.0 + cv.magnitude**2))

        # Monte Carlo draw of the fraction (no per-patient data is reported, so
        # this is parametric sampling of the lognormal, not a data bootstrap).
        # median/CI are reduced from the sample.
        rng = np.random.default_rng(42)
        samples = rng.lognormal(mean=np.log(m), sigma=sigma, size=100000)

        return {
            'median_obs': np.median(samples) * ureg.dimensionless,
            'ci95_lower': np.percentile(samples, 2.5) * ureg.dimensionless,
            'ci95_upper': np.percentile(samples, 97.5) * ureg.dimensionless,
        }
cohort_id: kiryu2021_foxp3
primary_data_source:
  source_tag: Kiryu2021_Foxp3_Treg_PDAC
  title: |
    Prognostic value of immune factors in the tumor microenvironment of patients with pancreatic ductal adenocarcinoma
  first_author: Kiryu
  year: 2021
  doi: 10.1186/s12885-021-08911-4
  source_relevance:
    indication_match: exact
    indication_match_justification: Human PDAC patient specimens, directly matching the model indication and disease context.
    species_source: human
    species_target: human
    source_quality: primary_human_clinical
    perturbation_type: physiological_baseline
    perturbation_relevance: Observational measurement of treatment-naive PDAC specimens; no experimental perturbation applied.
    tme_compatibility: high
    tme_compatibility_notes: Resected PDAC specimens with characteristic desmoplastic, immune-excluded TME matching model
      assumptions.
    validation_warnings: []
secondary_data_sources: []
calibration_target_id: treg_fraction_baseline
cancer_type: PDAC
tags:
- ai-generated
- human-curated
logfire_trace_id: 019c683eb4f589714ad01f91ac3c523b
extraction_model: gpt-5.1
extraction_reasoning_effort: medium


----- FILE: calibration_targets/baseline_no_treatment/cd8_density_baseline_jansen2021_dog1neg.yaml (249 lines) -----
study_interpretation: |
  Jansen et al. (2021, PeerJ) analyzed 599 pancreatic cancers (predominantly pancreatic ductal adenocarcinomas) on a tissue microarray to study DOG1 expression and its relationship to clinicopathologic parameters. CD8+ cytotoxic T-lymphocyte density (cells/mm^2) in the tumor area was quantified by immunohistochemistry and digital image analysis, and reported for ductal adenocarcinomas stratified by DOG1 expression in tumor cells and in stromal cells. Because DOG1 status did not significantly affect CD8 density, the group-wise means and dispersions for DOG1-negative and DOG1-positive stromal PDAC cases (n=368 and n=76, respectively) were combined via Monte Carlo sampling to obtain an overall patient-level distribution for intratumoral CD8+ T-cell surface density in resected human PDAC. This distribution is mapped to the QSP model by computing total CD8+ T cells (effector plus exhausted) per tumor cross-sectional area at the time of surgical resection.
key_assumptions:
- |
  CD8 immunohistochemistry detects all CD8+ T cells (effector and exhausted) equivalently; in the QSP model this is represented by summing V_T.CD8 and V_T.CD8_exh to obtain total intratumoral CD8+ T-cell number before converting to a surface density.
- |
  The +/- values reported for CD8 density in Table 4 of Jansen et al. 2021 are standard errors of the mean (SEM), not standard deviations. Evidence: (1) the paper does not explicitly state SD vs SEM, but (2) the sqrt(n) test is definitive — SEM_neg=15.0 with n=368 gives SD=15.0*sqrt(368)=287.7, and SEM_pos=33.0 with n=76 gives SD=33.0*sqrt(76)=287.7; both subgroups yield identical SDs, as expected for the same measurement in similar tumors; (3) if treated as SD, implied CV would be 6.6% (implausibly low for immune cell density data; typical CV is 50-200%). The distribution_code converts SEM to SD before sampling.
- |
  DOG1 expression in stromal cells is not strongly associated with CD8+ T-cell density, as indicated by similar means and a non-significant p value (0.8326); therefore, combining DOG1-negative and DOG1-positive stromal PDAC cases into a single mixture distribution is an appropriate way to approximate the overall intratumoral CD8 density distribution in resected PDAC.
- |
  The reference values for PDAC cancer cell cross-sectional area and PDAC cellularity fraction from the curated database are applicable to the Jansen et al. cohort, allowing conversion from model cancer cell counts to tumor cross-sectional area that is comparable to the histologic sections used for CD8 density quantification.
key_study_limitations:
- |
  The CD8+ T-cell densities are derived from 0.6-mm tissue microarray cores rather than whole-slide sections, so spatial heterogeneity of T-cell infiltration within individual tumors may not be fully captured.
- |
  The patient cohort consists of surgically resected PDACs with mixed pathologic stages (pT1 to pT4, pN0 and pN+), and the original paper does not explicitly report neoadjuvant therapy status; using this cohort as a proxy for treatment-naive, resectable PDAC introduces some uncertainty in matching the exact model context.
- |
  Only group-wise summary statistics (mean +/- SEM and sample size per DOG1 stromal category) are available; the overall PDAC CD8+ T-cell density distribution is therefore reconstructed via a mixture-of-lognormals Monte Carlo approach (with SEM→SD conversion) rather than from individual-patient raw data.
- |
  CD8+ T-cell density is measured in two-dimensional histologic sections (cells/mm^2), whereas the model represents a three-dimensional tumor compartment; conversion using cross-sectional area and cellularity assumes approximate spherical cells and homogeneous cellular packing, which may not hold in all regions of the desmoplastic PDAC microenvironment.
observable:
  code: |
    def compute_observable(time, species_dict, constants):
        """mIHC-equivalent CD8 density via V_T-based 3D->2D projection.

        Sums effector (V_T.CD8) and exhausted (V_T.CD8_exh) CD8 T cells, divides
        by V_T, and scales by section thickness to project the 3D volumetric
        density into a 2D mIHC density (cells/mm^2 of section).
        """
        cd8_total = species_dict['CD8_total_T']
        V_T = species_dict['V_T']
        thickness = constants['section_thickness_um']
        cell_diameter = constants['cell_diameter_um']  # Abercrombie correction term
        density = cd8_total / V_T * (thickness + cell_diameter)
        return (density) * 1e-06

  units: cell / millimeter**2
  readout_time: 0.0
  readout_time_unit: day
  species:
  - CD8_total_T
  - V_T
  constants:
  - name: section_thickness_um
    value: 4.0
    units: micrometer
    biological_basis: |
      Standard FFPE tissue section thickness for mIHC quantification (typical 3-5 micrometer).
      Set to 4 micrometer to match the Plesca2022 submodel target convention used for APC0 calibration.
    source_type: reference_db
    reference_db_name: ffpe_section_thickness
    reference_db_names: null
    source_tag: null
  - name: cell_diameter_um
    value: 7.0
    units: micrometer
    biological_basis: |
      Resting T lymphocyte diameter ~7 micrometer (Bufi 2015). Used as Abercrombie overcounting term `d` in the 2D->3D projection: counted_cells/mm^2 = (cells/V_T) * (t + d).
    source_type: reference_db
    reference_db_name: t_cell_diameter
    reference_db_names: null
    source_tag: null
  support: positive
  mapping_rationale: |
    CD8 IHC detects all CD8+ T cells regardless of functional or exhaustion state.
    The observable sums (V_T.CD8 + V_T.CD8_exh) and uses V_T-based projection
    (cells / V_T * thickness) to match the cells/mm^2 of section convention used
    in Jansen 2021 and the submodel target forward models.
  readout:
    quantity_kind: density
    assay_modality: digital_histopathology
    numerator_species:
    - CD8_total_T
    denominator_species:
    - V_T
    experimental_denominator: 'mm^2 of tumor tissue section (cancer cells + stroma, from 0.6-mm TMA cores)'
    reference: null
  aggregation: null
  duplicate_mapping_justification: |
    REPLICATE: four cohorts measure intratumoral CD8 density in their own patients,
    so all four reduce to total CD8 over V_T: golesworthy2022_hrd (n=166),
    liu2015_til (n=92), and the two DOG1 strata of Jansen Table 4,
    jansen2021_dog1_neg (n=368) and jansen2021_dog1_pos (n=76). They replace a
    single pooled target that averaged three studies into one row, and a Jansen
    target that pooled its own two strata at n=444; neither pooled number was
    printed. The model has no DOG1 and cannot tell the strata apart, whose means
    agree closely (227.7 vs 220.1 cells/mm^2), so that pooling was benign in the
    center and wrong only in n. Across studies the values must still be mutually
    compatible: the reported centers span 25-228 cells/mm^2 and the denominators
    differ (Golesworthy scores tumour clusters within TMA cores, the others whole
    intratumoral section area), which is a denominator difference to adjudicate
    rather than average.
experimental_context:
  species: human
  system: clinical.resection
  mouse_subspecifier: null
  indication: PDAC
  treatment:
    history:
    - treatment_naive
    status: off_treatment
    specifier: |
      Upfront surgical resection cohort; neoadjuvant therapy was not reported and is assumed uncommon in this historical series.
  stage:
    extent: resectable
    burden: moderate
  cell_lines: null
  culture_conditions: null
  tissue_source: |
    Primary pancreatic ductal adenocarcinoma resections (pancreatectomy specimens) processed into a large multi-patient tissue microarray.
  assay_type: |
    Immunohistochemistry with digital image analysis (CD8 density quantified as cells/mm^2).
scenario:
  description: |
    Baseline primary PDAC tumors resected by pancreatectomy without modeled prior systemic or radiation therapy; tumor samples were fixed, embedded, and arrayed on a tissue microarray for DOG1 and CD8 immunohistochemistry.
  interventions:
  - intervention_description: |
      No experimental therapeutic intervention is modeled prior to surgical resection; tumors progress under natural disease course until pancreatectomy (e.g., pancreaticoduodenectomy, distal pancreatectomy, or total pancreatectomy) performed for clinically indicated PDAC, after which resected tumor tissue is analyzed by immunohistochemistry.
empirical_data:
  median:
  - 227.7
  ci95:
  - - 198.3
    - 257.1
  units: cell / millimeter**2
  observed_distribution:
    statistics:
    - {stat: mean, value: 227.7}
    - {stat: se, value: 15.0}
    spread_source: across_patient
  inputs:
  - name: mean_cd8_stroma_neg
    value: 227.7
    units: cell / millimeter**2
    description: |
      Mean CD8+ cytotoxic T-lymphocyte density in pancreatic ductal adenocarcinomas with DOG1-negative stroma (ductal adenocarcinomas, DOG1 in stroma cells: negative).
    source_ref: Jansen2021_DOG1_PDAC
    value_location: |
      Table 4 (DOG1 immunostaining and CD8 positivity), ductal adenocarcinomas, DOG1 in stroma cells: negative
    value_snippet: |
      Ductal adenocarcinomas | DOG1 in stroma cells | negative | n evaluable 368 | CD8 density (cells/mm^2) 227.7 +/- 15.0 | p value 0.8326
    input_type: direct_parameter
    conversion_formula: null
    source_type: table
    figure_id: null
    extraction_method: null
    extraction_notes: null
  - name: sem_cd8_stroma_neg
    value: 15.0
    units: cell / millimeter**2
    description: |
      Standard error of the mean for CD8+ T-cell density in DOG1-negative stromal PDAC cases, reported as 227.7 +/- 15.0 cells/mm^2. Identified as SEM (not SD) via the sqrt(n) test: SD = 15.0 * sqrt(368) = 287.7, which matches the SD derived from the DOG1-positive group (33.0 * sqrt(76) = 287.7), confirming both ± values are SEMs. The distribution_code converts to SD before sampling.
    source_ref: Jansen2021_DOG1_PDAC
    value_location: |
      Table 4 (DOG1 immunostaining and CD8 positivity), ductal adenocarcinomas, DOG1 in stroma cells: negative
    value_snippet: |
      Ductal adenocarcinomas | DOG1 in stroma cells | negative | n evaluable 368 | CD8 density (cells/mm^2) 227.7 +/- 15.0 | p value 0.8326
    input_type: direct_parameter
    conversion_formula: null
    source_type: table
    figure_id: null
    extraction_method: null
    extraction_notes: null
    dispersion_type: se
    dispersion_type_rationale: |
      Paper does not explicitly state SD vs SEM. Determined via sqrt(n) test: SEM=15.0 with n=368 gives SD=287.7; SEM=33.0 with n=76 also gives SD=287.7. Identical SDs across subgroups is strong evidence for SEM. Also, if SD, implied CV=6.6% which is implausibly low for immune cell density data (typical CV 50-200%).
  - name: n_stroma_neg
    value: 368.0
    units: dimensionless
    description: |
      Number of evaluable ductal adenocarcinoma cases with DOG1-negative stroma contributing to CD8 density estimate.
    source_ref: Jansen2021_DOG1_PDAC
    value_location: |
      Table 4 (DOG1 immunostaining and CD8 positivity), ductal adenocarcinomas, DOG1 in stroma cells: negative
    value_snippet: |
      Ductal adenocarcinomas | DOG1 in stroma cells | negative | n evaluable 368 | CD8 density (cells/mm^2) 227.7 +/- 15.0 | p value 0.8326
    input_type: direct_parameter
    conversion_formula: null
    source_type: table
    figure_id: null
    extraction_method: null
    extraction_notes: null
  assumptions:
  - name: n_mc_samples
    value: 100000.0
    units: dimensionless
    description: |
      Number of Monte Carlo samples used to approximate the distribution of intratumoral CD8+ T-cell density from groupwise mean and dispersion values in Table 4.
    rationale: |
      100,000 samples provide stable estimates of the median and 95% confidence interval while remaining computationally inexpensive.
  distribution_code: |
    def derive_distribution(inputs, ureg):
        # The source printed a mean and its standard error. An SE is the spread of
        # the estimator, not of the patients, so it sets the center's interval here.
        # The population width it implies is recovered downstream from the cohort's
        # n_c, rather than baked in as sem * sqrt(n).
        mean = inputs['mean_cd8_stroma_neg']
        se = inputs['sem_cd8_stroma_neg']

        return {
            'median_obs': mean,
            'ci95_lower': mean - 1.96 * se,
            'ci95_upper': mean + 1.96 * se,
        }
cohort_id: jansen2021_dog1_neg
primary_data_source:
  source_tag: Jansen2021_DOG1_PDAC
  title: |
    DOG1 is commonly expressed in pancreatic adenocarcinoma but unrelated to cancer aggressiveness
  first_author: Jansen
  year: 2021
  doi: 10.7717/peerj.11905
  source_relevance:
    indication_match: exact
    indication_match_justification: Human PDAC patient specimens, directly matching the model indication and disease context.
    species_source: human
    species_target: human
    source_quality: primary_human_clinical
    perturbation_type: physiological_baseline
    perturbation_relevance: Observational measurement of treatment-naive PDAC specimens; no experimental perturbation applied.
    tme_compatibility: high
    tme_compatibility_notes: Resected PDAC specimens with characteristic desmoplastic, immune-excluded TME matching model
      assumptions.
    validation_warnings: []
secondary_data_sources:
- source_tag: RefDB_PDAC_Geometry
  title: |
    Curated reference values for PDAC tumor geometry and cellular composition (pdac_cancer_cell_cross_section, pdac_cellularity_fraction) used across the QSP model.
  first_author: QSP Core Team
  year: 2024
  doi_or_url: null
  source_relevance:
    indication_match: exact
    indication_match_justification: Curated reference values specific to PDAC tumor geometry and cellular composition.
    species_source: human
    species_target: human
    source_quality: review_article
    perturbation_type: physiological_baseline
    perturbation_relevance: Reference constants for unit conversions and normalization; no perturbation context.
    tme_compatibility: high
    tme_compatibility_notes: PDAC-specific reference values curated from primary literature.
    validation_warnings: []
calibration_target_id: cd8_density_baseline_jansen2021_dog1neg
cancer_type: PDAC
tags:
- ai-generated
logfire_trace_id: 019c68166efa77ac865cfcfc93add3a2
extraction_model: gpt-5.1
extraction_reasoning_effort: medium


----- FILE: calibration_targets/gvax_neoadjuvant/cd8_pct_nonLA_gvax_d21_PDAC_deriv001.yaml (270 lines) -----
study_interpretation: |
  Li et al. (Cancer Cell 2022) performed mIHC on resected PDAC tumors from patients treated with neoadjuvant GVAX in a randomized platform trial (NCT02451982). Figure 2E reports CD8 T cells as percentage of all nucleated cells in non-LA tumor ROIs. Data points were digitized from the Arm A (GVAX) columns (n=9), pooling OS <2y and OS >2y subgroups.
key_assumptions:
- |
  mIHC CD8 T cells classification corresponds to the model species V_T.CD8, V_T.CD8_exh.
- |
  OS <2y and OS >2y subgroups were pooled as the QSP model does not condition on survival outcome.
- |
  Non-LA tumor areas (~90% of tumor volume) better match the model's well-mixed V_T compartment than LA regions.
key_study_limitations:
- |
  Values digitized from published scatter plots, not tabulated data. Reading precision limited by axis scale and symbol size.
- |
  Small sample size (n=9) yields wide confidence intervals.
- |
  The denominator ('all nucleated cells') includes B cells and other populations not in the model, so model fractions will be slightly overestimated.
observable:
  code: |
    def compute_observable(time, species_dict, constants):
        numerator = species_dict['CD8_total_T']
        return numerator / species_dict['nucleated_total_T']

  units: dimensionless
  readout_time: 21.0
  readout_time_unit: day
  species:
  - CD8_total_T
  - nucleated_total_T
  constants: []
  support: unit_interval
  mapping_rationale: |
    Total CD8+ T cells (effector + exhausted) as fraction of all nucleated cells in non-LA tumor. mIHC pan-CD8 staining detects both active and exhausted CD8+ T cells.
  readout:
    quantity_kind: fraction
    assay_modality: mihc
    numerator_species:
    - CD8_total_T
    denominator_species:
    - nucleated_total_T
    experimental_denominator: 'All nucleated cells in non-LA tumor ROI (mIHC)'
    reference: null
  unmodeled_denominator_components: |
    B cells, endothelial cells, pericytes, and other non-modeled stromal cells present in the tissue section.
  aggregation: null
experimental_context:
  species: human
  system: clinical.resection
  mouse_subspecifier: null
  indication: PDAC
  treatment:
    history:
    - prior_immunotherapy
    status: on_treatment
    specifier: |
      Neoadjuvant GVAX pancreatic cancer vaccine (Arm A of NCT02451982). GVAX administered ~2 weeks before surgical resection.
  stage:
    extent: resectable
    burden: moderate
  cell_lines: null
  culture_conditions: null
  tissue_source: |
    Resected primary PDAC tumor following neoadjuvant GVAX immunotherapy. Non-lymphoid aggregate (non-LA) tumor areas analyzed by mIHC.
  assay_type: |
    Multiplex immunohistochemistry (mIHC) with digital image analysis, % of all nucleated cells in ROI.
scenario:
  description: |
    Neoadjuvant GVAX monotherapy in patients with resectable PDAC (Arm A of NCT02451982), followed by surgical resection approximately two weeks after vaccination.
  interventions:
  - intervention_description: |
      Irradiated GM-CSF-secreting allogeneic PDAC vaccine (GVAX) administered in the neoadjuvant setting, followed by pancreaticoduodenectomy approximately 2 weeks later.
empirical_data:
  median:
  - 0.0804
  ci95:
  - - 0.0207
    - 0.1123
  units: dimensionless
  observed_distribution:
    statistics:
    - {stat: quantile, p: 0.25, value: 0.0232}
    - {stat: quantile, p: 0.5, value: 0.0804}
    - {stat: quantile, p: 0.75, value: 0.1022}
    spread_source: across_patient
  inputs:
  - name: val_01
    value: 0.0107
    units: dimensionless
    description: Patient 1 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2E, GVAX arm, non-LA tumor
    value_snippet: CD8 T cells = 1.07% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2E
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_02
    value: 0.0207
    units: dimensionless
    description: Patient 2 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2E, GVAX arm, non-LA tumor
    value_snippet: CD8 T cells = 2.07% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2E
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_03
    value: 0.0232
    units: dimensionless
    description: Patient 3 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2E, GVAX arm, non-LA tumor
    value_snippet: CD8 T cells = 2.32% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2E
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_04
    value: 0.0795
    units: dimensionless
    description: Patient 4 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2E, GVAX arm, non-LA tumor
    value_snippet: CD8 T cells = 7.95% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2E
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_05
    value: 0.0804
    units: dimensionless
    description: Patient 5 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2E, GVAX arm, non-LA tumor
    value_snippet: CD8 T cells = 8.04% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2E
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_06
    value: 0.0838
    units: dimensionless
    description: Patient 6 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2E, GVAX arm, non-LA tumor
    value_snippet: CD8 T cells = 8.38% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2E
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_07
    value: 0.1022
    units: dimensionless
    description: Patient 7 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2E, GVAX arm, non-LA tumor
    value_snippet: CD8 T cells = 10.22% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2E
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_08
    value: 0.1123
    units: dimensionless
    description: Patient 8 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2E, GVAX arm, non-LA tumor
    value_snippet: CD8 T cells = 11.23% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2E
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_09
    value: 0.1493
    units: dimensionless
    description: Patient 9 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure 2E, GVAX arm, non-LA tumor
    value_snippet: CD8 T cells = 14.93% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure 2E
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  assumptions: []
  distribution_code: |
    def derive_distribution(inputs, ureg):
        import numpy as np
        from maple.core.calibration import population as pop
        rng = np.random.default_rng(42)
        vals = [inputs[f'val_{i:02d}'] for i in range(1, 10)]
        # center: point median with a bootstrap-median CI (measurement uncertainty)
        median_obs, ci95_lower, ci95_upper = pop.bootstrap_median(vals, rng=rng)
        # population (omega): the per-patient values, resampled for a stable empirical
        # spread -- measured, no distributional/correlation assumption.
        return {
            'median_obs': median_obs,
            'ci95_lower': ci95_lower,
            'ci95_upper': ci95_upper,
            'samples': pop.empirical_population(vals, rng=rng, n=10000),
        }
cohort_id: li2022_arm_a
primary_data_source:
  source_tag: Li2022_CancerCell_PDAC_AntiPD1
  title: |
    Multi-omic analyses of changes in the tumor microenvironment of pancreatic adenocarcinoma following neoadjuvant treatment with anti-PD-1 therapy
  first_author: Li
  year: 2022
  doi: 10.1016/j.ccell.2022.10.001
  source_relevance:
    indication_match: exact
    indication_match_justification: |
      Primary study cohort consists of human resectable PDAC patients treated with neoadjuvant GVAX, matching the model indication.
    species_source: human
    species_target: human
    source_quality: primary_human_clinical
    perturbation_type: pharmacological
    perturbation_relevance: |
      GVAX neoadjuvant immunotherapy.
    tme_compatibility: high
    tme_compatibility_notes: |
      Resected PDAC tumors post-immunotherapy. Non-LA tumor areas represent the bulk desmoplastic TME.
    validation_warnings:
    - |
      Values digitized from scatter plots, not tabulated data. Reading precision ±0.1-0.5%.
secondary_data_sources: []
calibration_target_id: cd8_pct_nonLA_gvax_d21
cancer_type: PDAC
tags:
- ai-generated
- figure-digitized
- human-verified
logfire_trace_id: null
extraction_model: claude-opus-4-6
extraction_reasoning_effort: high


----- FILE: calibration_targets/gvax_neoadjuvant/treg_pct_nonLA_gvax_d21_PDAC_deriv001.yaml (270 lines) -----
study_interpretation: |
  Li et al. (Cancer Cell 2022) performed mIHC on resected PDAC tumors from patients treated with neoadjuvant GVAX in a randomized platform trial (NCT02451982). Figure S3L reports Treg as percentage of all nucleated cells in non-LA tumor ROIs. Data points were digitized from the Arm A (GVAX) columns (n=9), pooling OS <2y and OS >2y subgroups.
key_assumptions:
- |
  mIHC Treg classification corresponds to the model species V_T.Treg.
- |
  OS <2y and OS >2y subgroups were pooled as the QSP model does not condition on survival outcome.
- |
  Non-LA tumor areas (~90% of tumor volume) better match the model's well-mixed V_T compartment than LA regions.
key_study_limitations:
- |
  Values digitized from published scatter plots, not tabulated data. Reading precision limited by axis scale and symbol size.
- |
  Small sample size (n=9) yields wide confidence intervals.
- |
  The denominator ('all nucleated cells') includes B cells and other populations not in the model, so model fractions will be slightly overestimated.
observable:
  code: |
    def compute_observable(time, species_dict, constants):
        numerator = species_dict['V_T.Treg']
        return numerator / species_dict['nucleated_total_T']

  units: dimensionless
  readout_time: 21.0
  readout_time_unit: day
  species:
  - V_T.Treg
  - nucleated_total_T
  constants: []
  support: unit_interval
  mapping_rationale: |
    Foxp3+ regulatory T cells as fraction of all nucleated cells. Maps directly to V_T.Treg.
  readout:
    quantity_kind: fraction
    assay_modality: mihc
    numerator_species:
    - V_T.Treg
    denominator_species:
    - nucleated_total_T
    experimental_denominator: 'All nucleated cells in non-LA tumor ROI (mIHC)'
    reference: null
  unmodeled_denominator_components: |
    B cells, endothelial cells, pericytes, and other non-modeled stromal cells present in the tissue section.
  aggregation: null
experimental_context:
  species: human
  system: clinical.resection
  mouse_subspecifier: null
  indication: PDAC
  treatment:
    history:
    - prior_immunotherapy
    status: on_treatment
    specifier: |
      Neoadjuvant GVAX pancreatic cancer vaccine (Arm A of NCT02451982). GVAX administered ~2 weeks before surgical resection.
  stage:
    extent: resectable
    burden: moderate
  cell_lines: null
  culture_conditions: null
  tissue_source: |
    Resected primary PDAC tumor following neoadjuvant GVAX immunotherapy. Non-lymphoid aggregate (non-LA) tumor areas analyzed by mIHC.
  assay_type: |
    Multiplex immunohistochemistry (mIHC) with digital image analysis, % of all nucleated cells in ROI.
scenario:
  description: |
    Neoadjuvant GVAX monotherapy in patients with resectable PDAC (Arm A of NCT02451982), followed by surgical resection approximately two weeks after vaccination.
  interventions:
  - intervention_description: |
      Irradiated GM-CSF-secreting allogeneic PDAC vaccine (GVAX) administered in the neoadjuvant setting, followed by pancreaticoduodenectomy approximately 2 weeks later.
empirical_data:
  median:
  - 0.0059
  ci95:
  - - 0.0032
    - 0.015
  units: dimensionless
  observed_distribution:
    statistics:
    - {stat: quantile, p: 0.25, value: 0.0034}
    - {stat: quantile, p: 0.5, value: 0.0059}
    - {stat: quantile, p: 0.75, value: 0.0114}
    spread_source: across_patient
  inputs:
  - name: val_01
    value: 0.001
    units: dimensionless
    description: Patient 1 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3L, GVAX arm, non-LA tumor
    value_snippet: Treg = 0.1% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3L
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_02
    value: 0.0032
    units: dimensionless
    description: Patient 2 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3L, GVAX arm, non-LA tumor
    value_snippet: Treg = 0.32% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3L
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_03
    value: 0.0034
    units: dimensionless
    description: Patient 3 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3L, GVAX arm, non-LA tumor
    value_snippet: Treg = 0.34% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3L
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_04
    value: 0.0042
    units: dimensionless
    description: Patient 4 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3L, GVAX arm, non-LA tumor
    value_snippet: Treg = 0.42% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3L
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_05
    value: 0.0059
    units: dimensionless
    description: Patient 5 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3L, GVAX arm, non-LA tumor
    value_snippet: Treg = 0.59% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3L
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_06
    value: 0.0065
    units: dimensionless
    description: Patient 6 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3L, GVAX arm, non-LA tumor
    value_snippet: Treg = 0.65% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3L
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_07
    value: 0.0114
    units: dimensionless
    description: Patient 7 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3L, GVAX arm, non-LA tumor
    value_snippet: Treg = 1.14% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3L
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_08
    value: 0.015
    units: dimensionless
    description: Patient 8 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3L, GVAX arm, non-LA tumor
    value_snippet: Treg = 1.5% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3L
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_09
    value: 0.0177
    units: dimensionless
    description: Patient 9 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3L, GVAX arm, non-LA tumor
    value_snippet: Treg = 1.77% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3L
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  assumptions: []
  distribution_code: |
    def derive_distribution(inputs, ureg):
        import numpy as np
        from maple.core.calibration import population as pop
        rng = np.random.default_rng(42)
        vals = [inputs[f'val_{i:02d}'] for i in range(1, 10)]
        # center: point median with a bootstrap-median CI (measurement uncertainty)
        median_obs, ci95_lower, ci95_upper = pop.bootstrap_median(vals, rng=rng)
        # population (omega): the per-patient values themselves, resampled for a stable
        # empirical spread -- no distributional or correlation assumption (measured).
        return {
            'median_obs': median_obs,
            'ci95_lower': ci95_lower,
            'ci95_upper': ci95_upper,
            'samples': pop.empirical_population(vals, rng=rng, n=10000),
        }
cohort_id: li2022_arm_a
primary_data_source:
  source_tag: Li2022_CancerCell_PDAC_AntiPD1
  title: |
    Multi-omic analyses of changes in the tumor microenvironment of pancreatic adenocarcinoma following neoadjuvant treatment with anti-PD-1 therapy
  first_author: Li
  year: 2022
  doi: 10.1016/j.ccell.2022.10.001
  source_relevance:
    indication_match: exact
    indication_match_justification: |
      Primary study cohort consists of human resectable PDAC patients treated with neoadjuvant GVAX, matching the model indication.
    species_source: human
    species_target: human
    source_quality: primary_human_clinical
    perturbation_type: pharmacological
    perturbation_relevance: |
      GVAX neoadjuvant immunotherapy.
    tme_compatibility: high
    tme_compatibility_notes: |
      Resected PDAC tumors post-immunotherapy. Non-LA tumor areas represent the bulk desmoplastic TME.
    validation_warnings:
    - |
      Values digitized from scatter plots, not tabulated data. Reading precision ±0.1-0.5%.
secondary_data_sources: []
calibration_target_id: treg_pct_nonLA_gvax_d21
cancer_type: PDAC
tags:
- ai-generated
- figure-digitized
- human-verified
logfire_trace_id: null
extraction_model: claude-opus-4-6
extraction_reasoning_effort: high


----- FILE: calibration_targets/gvax_neoadjuvant/cd4_pct_nonLA_gvax_d21_PDAC_deriv001.yaml (269 lines) -----
study_interpretation: |
  Li et al. (Cancer Cell 2022) performed mIHC on resected PDAC tumors from patients treated with neoadjuvant GVAX in a randomized platform trial (NCT02451982). Figure S3H reports CD4+ T cells (all) as percentage of all nucleated cells in non-LA tumor ROIs. Data points were digitized from the Arm A (GVAX) columns (n=9), pooling OS <2y and OS >2y subgroups.
key_assumptions:
- |
  mIHC CD4+ T cells (all) classification corresponds to the model species V_T.Th, V_T.Th_exh, V_T.Treg.
- |
  OS <2y and OS >2y subgroups were pooled as the QSP model does not condition on survival outcome.
- |
  Non-LA tumor areas (~90% of tumor volume) better match the model's well-mixed V_T compartment than LA regions.
key_study_limitations:
- |
  Values digitized from published scatter plots, not tabulated data. Reading precision limited by axis scale and symbol size.
- |
  Small sample size (n=9) yields wide confidence intervals.
- |
  The denominator ('all nucleated cells') includes B cells and other populations not in the model, so model fractions will be slightly overestimated.
observable:
  code: |
    def compute_observable(time, species_dict, constants):
        numerator = species_dict['CD4_total_T']
        return numerator / species_dict['nucleated_total_T']
  units: dimensionless
  readout_time: 21.0
  readout_time_unit: day
  species:
  - CD4_total_T
  - nucleated_total_T
  constants: []
  support: unit_interval
  mapping_rationale: |
    All CD4+ T cells (helper + exhausted helper + Treg) as fraction of all nucleated cells. mIHC CD4 staining detects all CD4+ populations.
  readout:
    quantity_kind: fraction
    assay_modality: mihc
    numerator_species:
    - CD4_total_T
    denominator_species:
    - nucleated_total_T
    experimental_denominator: 'All nucleated cells in non-LA tumor ROI (mIHC)'
    reference: null
  unmodeled_denominator_components: |
    B cells, endothelial cells, pericytes, and other non-modeled stromal cells present in the tissue section.
  aggregation: null
experimental_context:
  species: human
  system: clinical.resection
  mouse_subspecifier: null
  indication: PDAC
  treatment:
    history:
    - prior_immunotherapy
    status: on_treatment
    specifier: |
      Neoadjuvant GVAX pancreatic cancer vaccine (Arm A of NCT02451982). GVAX administered ~2 weeks before surgical resection.
  stage:
    extent: resectable
    burden: moderate
  cell_lines: null
  culture_conditions: null
  tissue_source: |
    Resected primary PDAC tumor following neoadjuvant GVAX immunotherapy. Non-lymphoid aggregate (non-LA) tumor areas analyzed by mIHC.
  assay_type: |
    Multiplex immunohistochemistry (mIHC) with digital image analysis, % of all nucleated cells in ROI.
scenario:
  description: |
    Neoadjuvant GVAX monotherapy in patients with resectable PDAC (Arm A of NCT02451982), followed by surgical resection approximately two weeks after vaccination.
  interventions:
  - intervention_description: |
      Irradiated GM-CSF-secreting allogeneic PDAC vaccine (GVAX) administered in the neoadjuvant setting, followed by pancreaticoduodenectomy approximately 2 weeks later.
empirical_data:
  median:
  - 0.0549
  ci95:
  - - 0.0267
    - 0.0658
  units: dimensionless
  observed_distribution:
    statistics:
    - {stat: quantile, p: 0.25, value: 0.0432}
    - {stat: quantile, p: 0.5, value: 0.0549}
    - {stat: quantile, p: 0.75, value: 0.0609}
    spread_source: across_patient
  inputs:
  - name: val_01
    value: 0.0219
    units: dimensionless
    description: Patient 1 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3H, GVAX arm, non-LA tumor
    value_snippet: CD4+ T cells (all) = 2.19% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3H
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_02
    value: 0.0267
    units: dimensionless
    description: Patient 2 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3H, GVAX arm, non-LA tumor
    value_snippet: CD4+ T cells (all) = 2.67% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3H
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_03
    value: 0.0432
    units: dimensionless
    description: Patient 3 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3H, GVAX arm, non-LA tumor
    value_snippet: CD4+ T cells (all) = 4.32% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3H
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_04
    value: 0.0545
    units: dimensionless
    description: Patient 4 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3H, GVAX arm, non-LA tumor
    value_snippet: CD4+ T cells (all) = 5.45% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3H
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_05
    value: 0.0549
    units: dimensionless
    description: Patient 5 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3H, GVAX arm, non-LA tumor
    value_snippet: CD4+ T cells (all) = 5.49% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3H
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_06
    value: 0.0592
    units: dimensionless
    description: Patient 6 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3H, GVAX arm, non-LA tumor
    value_snippet: CD4+ T cells (all) = 5.92% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3H
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_07
    value: 0.0609
    units: dimensionless
    description: Patient 7 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3H, GVAX arm, non-LA tumor
    value_snippet: CD4+ T cells (all) = 6.09% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3H
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_08
    value: 0.0658
    units: dimensionless
    description: Patient 8 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3H, GVAX arm, non-LA tumor
    value_snippet: CD4+ T cells (all) = 6.58% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3H
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  - name: val_09
    value: 0.0971
    units: dimensionless
    description: Patient 9 value (fraction of all nucleated cells)
    source_ref: Li2022_CancerCell_PDAC_AntiPD1
    value_location: Figure S3H, GVAX arm, non-LA tumor
    value_snippet: CD4+ T cells (all) = 9.71% of all cells
    input_type: inferred_estimate
    conversion_formula: null
    source_type: figure
    figure_id: Figure S3H
    extraction_method: manual
    extraction_notes: null
    dispersion_type: null
    dispersion_type_rationale: null
  assumptions: []
  distribution_code: |
    def derive_distribution(inputs, ureg):
        import numpy as np
        from maple.core.calibration import population as pop
        rng = np.random.default_rng(42)
        vals = [inputs[f'val_{i:02d}'] for i in range(1, 10)]
        # center: point median with a bootstrap-median CI (measurement uncertainty)
        median_obs, ci95_lower, ci95_upper = pop.bootstrap_median(vals, rng=rng)
        # population (omega): the per-patient values, resampled for a stable empirical
        # spread -- measured, no distributional/correlation assumption.
        return {
            'median_obs': median_obs,
            'ci95_lower': ci95_lower,
            'ci95_upper': ci95_upper,
            'samples': pop.empirical_population(vals, rng=rng, n=10000),
        }
cohort_id: li2022_arm_a
primary_data_source:
  source_tag: Li2022_CancerCell_PDAC_AntiPD1
  title: |
    Multi-omic analyses of changes in the tumor microenvironment of pancreatic adenocarcinoma following neoadjuvant treatment with anti-PD-1 therapy
  first_author: Li
  year: 2022
  doi: 10.1016/j.ccell.2022.10.001
  source_relevance:
    indication_match: exact
    indication_match_justification: |
      Primary study cohort consists of human resectable PDAC patients treated with neoadjuvant GVAX, matching the model indication.
    species_source: human
    species_target: human
    source_quality: primary_human_clinical
    perturbation_type: pharmacological
    perturbation_relevance: |
      GVAX neoadjuvant immunotherapy.
    tme_compatibility: high
    tme_compatibility_notes: |
      Resected PDAC tumors post-immunotherapy. Non-LA tumor areas represent the bulk desmoplastic TME.
    validation_warnings:
    - |
      Values digitized from scatter plots, not tabulated data. Reading precision ±0.1-0.5%.
secondary_data_sources: []
calibration_target_id: cd4_pct_nonLA_gvax_d21
cancer_type: PDAC
tags:
- ai-generated
- figure-digitized
- human-verified
logfire_trace_id: null
extraction_model: claude-opus-4-6
extraction_reasoning_effort: high


----- FILE: notes/model/prior_table.csv (272 lines) -----
name,median,spread,spread_kind,units,source
k_Treg_pro,0.05,0.7,sigma_log,1/day,csv
k_Treg_death,0.074321,0.3226,cv,1/day,submodel_posterior
k_Treg_pro_tumor,0.134817,0.5256,cv,1/day,submodel_posterior
rho_Treg_max,1300000.0,1.5,sigma_log,cell/milliliter,csv
q_Treg_T_in,8.52315e-05,0.5786,cv,1/(centimeter^3*minute),submodel_posterior
k_TGFb_Tsec,2.71198e-12,0.6504,cv,nanomole/cell/day,submodel_posterior
k_CCL2_sec,1.4692e-10,0.5687,cv,nanomole/cell/day,submodel_posterior
k_MDSC_rec,98645.3,0.6645,cv,cell/(milliliter*day),submodel_posterior
k_Mac_rec,852013,0.5336,cv,cell/(milliliter*day),submodel_posterior
k_M2_pol,0.498744,0.2882,cv,1/day,submodel_posterior
k_M1_pol,1.48452,0.6336,cv,1/day,submodel_posterior
k_C_CD8_exh,0.0274734,0.4453,cv,1/day,submodel_posterior
k_stiff_CD8_exh,0.0548086,0.4832,cv,1/day,submodel_posterior
k_C1_growth,0.00712562,0.5838,cv,1/day,submodel_posterior
K_initial,10300.0,0.7,sigma_log,cell,csv
initial_tumour_diameter,3.2,0.31,sigma_log,centimeter,csv
N_IL2_CD4,8.11513,0.4324,cv,dimensionless,submodel_posterior
N_IL2_CD8,5.92054,0.1591,cv,dimensionless,submodel_posterior
n_CD8_clones,11.048,0.2669,cv,dimensionless,submodel_posterior
n_CD4_clones,76.0764,0.7976,cv,dimensionless,submodel_posterior
phi_col_50_Kmax,1.55996,0.4146,cv,dimensionless,submodel_posterior
k_col_myCAF_sec,4.04237e-08,0.6678,cv,milligram/(cell*day),submodel_posterior
f_col_basal,0.250384,0.3927,cv,dimensionless,submodel_posterior
k_PSC_to_myCAF,0.188301,0.1879,cv,1/day,submodel_posterior
k_PSC_to_iCAF,0.132478,0.2712,cv,1/day,submodel_posterior
k_PSC_to_apCAF,0.161111,0.3081,cv,1/day,submodel_posterior
phi_col_ref,0.0350432,0.2242,cv,dimensionless,submodel_posterior
phi_col_max,0.738239,0.2985,cv,dimensionless,submodel_posterior
rho_collagen,0.213388,0.4882,cv,gram/milliliter,submodel_posterior
d_pore_ref,6.11998,0.3305,cv,micrometer,submodel_posterior
n_pore,3.60143,0.2011,cv,dimensionless,submodel_posterior
d_crit_T,4.51022,0.2281,cv,micrometer,submodel_posterior
E_ref,0.686006,0.2335,cv,dimensionless,submodel_posterior
n_stiff,0.605185,0.3266,cv,dimensionless,submodel_posterior
E_50_Texh,4.97554,0.6541,cv,dimensionless,submodel_posterior
n_Texh,0.858137,0.3246,cv,dimensionless,submodel_posterior
E_50_fib,4.75101,0.6848,cv,dimensionless,submodel_posterior
n_fib,0.830731,0.4903,cv,dimensionless,submodel_posterior
k_col_deg,0.00416318,0.4987,cv,1/day,submodel_posterior
k_MMP_M2,1.09082e-08,1.397,cv,milliliter/(cell*day),submodel_posterior
phi_cross_50,0.03,2.0,sigma_log,dimensionless,csv
K_stiff_niche,100000.0,1.0,sigma_log,cell,csv
k_qpsc_death,0.0142723,0.9517,cv,1/day,submodel_posterior
k_iCAF_death,0.0237649,2.183,cv,1/day,submodel_posterior
k_myCAF_death,0.0272212,0.9456,cv,1/day,submodel_posterior
k_apCAF_death,0.0238418,1.994,cv,1/day,submodel_posterior
R50_Treg,0.31,1.0,sigma_log,dimensionless,csv
k_CAF_encounter,995370,1.386,cv,cell/(milliliter*day),submodel_posterior
k_CAF_const,274204,0.4713,cv,cell/milliliter,submodel_posterior
k_vas_Csec,0.00210634,0.4504,cv,picogram/cell/day,submodel_posterior
k_vas_deg,16.6,0.5,sigma_log,1/day,csv
VEGF_50,2016.59,0.4941,cv,picogram/milliliter,submodel_posterior
k_CD8_pro,1.12527,0.4395,cv,1/day,submodel_posterior
k_CD8_death,0.0203522,0.5098,cv,1/day,submodel_posterior
k_TGFb_sec_myCAF,2.32092e-08,1.167,cv,nanomolarity*liter/(cell*day),submodel_posterior
TGFb_baseline,0.016,0.7,sigma_log,nanomolarity,csv
k_CCL2_deg,0.06,0.5,sigma_log,1/hour,csv
k_C1_death,0.0051629,0.5912,cv,1/day,submodel_posterior
k_Th_to_Treg,0.0254287,0.8385,cv,1/day,submodel_posterior
Emax_ArgI_Treg,0.714562,0.9528,cv,dimensionless,submodel_posterior
k_MDSC_death,0.0245157,0.6795,cv,1/day,submodel_posterior
cDC1_recruit_target_T,540000.0,0.6,sigma_log,cell/milliliter,csv
cDC2_recruit_target_T,200000.0,0.6,sigma_log,cell/milliliter,csv
APC0_cDC1_LN,240000.0,0.7,sigma_log,cell/milliliter,csv
APC0_cDC2_LN,960000.0,0.7,sigma_log,cell/milliliter,csv
k_APC_mat_cDC1,3.2539,0.5349,cv,1/day,submodel_posterior
k_APC_mat_cDC2,1.5,0.7,sigma_log,1/day,csv
HMGB1_50,1000000.0,1.0,sigma_log,cell/day,csv
HMGB1_50_ID,10000000.0,1.0,sigma_log,cell/day,csv
k_reinvig,0.0643069,0.5699,cv,1/day,submodel_posterior
TGFb_50_APC,0.0250637,0.8689,cv,nanomolarity,submodel_posterior
k_IL6_sec_iCAF,3.00154e-10,1.008,cv,nanomolarity*liter/(cell*day),submodel_posterior
k_IL6_sec_C,2.55717e-10,1.456,cv,nanomolarity*liter/(cell*day),submodel_posterior
k_IL6_sec_TAM,2.54778e-10,1.676,cv,nanomolarity*liter/(cell*day),submodel_posterior
k_Mac_death,0.0529841,0.3579,cv,1/day,submodel_posterior
rho_Mac_max,10000000.0,0.7,sigma_log,cell/milliliter,csv
k_Treg_act,5.0,1.0,sigma_log,1/day,csv
CCL2_50,0.239325,0.6418,cv,nanomolarity,submodel_posterior
TGFb_50_Th2Treg,0.101298,0.8859,cv,nanomolarity,submodel_posterior
TGFb_50_M2pol,0.0758368,0.7677,cv,nanomolarity,submodel_posterior
k_APC_mig,2.21302,0.6418,cv,1/day,submodel_posterior
EC50_GMCSF,0.00299596,0.6309,cv,nanomolarity,submodel_posterior
r_PDL1_IFNg,6.0,0.7,sigma_log,dimensionless,csv
k_IFNg_deg,7.68,0.5,sigma_log,1/day,csv
k_IFNg_response,0.2,1.0,sigma_log,1/picomolarity,csv
k_IL2_sec,2.24929e-11,0.7564,cv,nanomole/cell/hour,submodel_posterior
k_IL2_deg,0.091162,0.6531,cv,1/minute,submodel_posterior
w_IL2_help,5.0,0.7,sigma_log,dimensionless,csv
kappa_IL2_Treg,1.0,0.7,sigma_log,dimensionless,csv
V_niche,4.13246e-06,0.7664,cv,milliliter,submodel_posterior
k_IL10_sec,7.17884e-12,0.9549,cv,nanomole/cell/day,submodel_posterior
k_IL10_sec_Treg,6.61979e-12,1.716,cv,nanomole/cell/day,submodel_posterior
k_IL10_sec_MDSC,6.65198e-12,1.769,cv,nanomole/cell/day,submodel_posterior
k_IL10_deg,2.58542,0.8209,cv,1/day,submodel_posterior
IL10_50_M2,7.23798,0.5831,cv,picomolarity,submodel_posterior
IL10_50_APC,310.553,0.9226,cv,picomolarity,submodel_posterior
IL10_50_Treg,256.646,0.8521,cv,picomolarity,submodel_posterior
k_CD4_pro,1.0,0.5,sigma_log,1/day,csv
k_CD4_death,0.1,0.5,sigma_log,1/day,csv
k_M1_phago,0.473586,0.4941,cv,1/day,submodel_posterior
k_myCAF_prolif,0.769585,0.2378,cv,1/day,submodel_posterior
k_iCAF_prolif,0.241525,0.4633,cv,1/day,submodel_posterior
k_apCAF_prolif,0.0484846,1.746,cv,1/day,submodel_posterior
k_TGFb_Msec,2e-11,0.7,sigma_log,nanomole/cell/day,csv
k_Treg_CD8_exh,0.0882914,1.303,cv,1/day,submodel_posterior
TGFb_50_Teff,0.065955,0.8069,cv,nanomolarity,submodel_posterior
K_M1_phago,1.60341,0.8581,cv,dimensionless,submodel_posterior
k_IL12_sec,7.36627e-11,0.5027,cv,nanomole/cell/day,submodel_posterior
k_IL12_Msec,5e-13,0.7,sigma_log,nanomole/cell/day,csv
k_CXCL12_sec_iCAF,2.54222e-10,0.6276,cv,nanomolarity*liter/(cell*day),submodel_posterior
CXCL12_50_Texcl,9.17943,0.6911,cv,nanomolarity,submodel_posterior
k_cell_clear,0.103019,1.4,cv,1/day,submodel_posterior
N_div_base,1.7716,0.3437,cv,dimensionless,submodel_posterior
N_div_costim,2.82388,0.4452,cv,dimensionless,submodel_posterior
alpha_PD1_costim,0.5,0.3,sigma_log,dimensionless,csv
CD137_50,0.530662,0.6022,cv,nanomolarity,submodel_posterior
k_CD137_latch_on,1.0,1.0,sigma_log,1/day,csv
k_CD137_latch_off,0.015,1.0,sigma_log,1/day,csv
k_IL2_cons,2.87852e-11,0.6603,cv,nanomole/cell/hour,submodel_posterior
IL2_50,0.317348,0.3161,cv,nanomolarity,submodel_posterior
Q_nCD8_thym,3000000.0,1.0,sigma_log,cell/day,csv
k_mAPC_death,0.536684,0.3708,cv,1/day,submodel_posterior
k_NO_sec,4.8e-07,0.7,sigma_log,nanomole/cell/day,csv
k_ArgI_sec,1.1e-10,0.7,sigma_log,nanomole/cell/day,csv
ArgI_50_Teff,50,1.0,sigma_log,nanomolarity,csv
NO_50_Teff,1500,1.5,sigma_log,nanomolarity,csv
ArgI_50_Treg,0.366725,1.217,cv,nanomolarity,submodel_posterior
k_IFNg_Tsec,1.52618e-12,0.4277,cv,nanomole/cell/day,submodel_posterior
k_vas_growth,0.129031,0.7909,cv,1/day,submodel_posterior
k_vas_decay,9.29435e-05,0.9742,cv,1/day,submodel_posterior
K_C2_recruit,20200000.0,1.0,sigma_log,cell^2,csv
k_vas_Msec,0.05,0.7,sigma_log,picogram/cell/day,csv
IL12_50,14.6347,0.7684,cv,picomolarity,submodel_posterior
IL6_50_MDSC,0.0169281,0.9211,cv,nanomolarity,submodel_posterior
IL6_50_M2,0.0175803,0.8617,cv,nanomolarity,submodel_posterior
k_vas_myCAF_sec,0.00509567,0.5263,cv,picogram/(cell*day),submodel_posterior
k_GVAX_clearance,0.306373,0.1451,cv,1/day,submodel_posterior
k_GMCSF_prod,1.04723e-08,0.6438,cv,nanomolarity/cell/day,submodel_posterior
k_GMCSF_deg,5.32449,0.3844,cv,1/day,submodel_posterior
k_APC_recruit_ID,142091,1.245,cv,cell/day,submodel_posterior
k_APC_mature_ID,2.79202,0.8198,cv,1/day,submodel_posterior
EC50_P1_mature,0.1,1.0,sigma_log,nanomolarity,csv
k_APC_mig_ID_LN,3.12081,1.274,cv,1/day,submodel_posterior
K_APC_mig,63721.8,1.798,cv,cell,submodel_posterior
y_Ag_per_cell,5.03538e-10,0.4341,cv,nanomole/cell,submodel_posterior
k_P1_deg_ID,11.1497,0.713,cv,1/day,submodel_posterior
k_GVAX_present,7.74232,1.119,cv,1/day/cell,submodel_posterior
k_Cy_clear,2.0698,0.396,cv,1/day,submodel_posterior
k_Cy_Treg_deplete,0.15,1.0,sigma_log,1/day,csv
Cy_50_Treg,50.0,0.7,sigma_log,milligram,csv
k_Cy_eff_decay,0.0637145,0.5999,cv,1/day,submodel_posterior
Emax_Cy_Treg,0.7873,0.1675,cv,dimensionless,submodel_posterior
k_T_activation_per_APC,0.000316924,0.8999,cv,1/(day*cell),submodel_posterior
f_epitope_spread_CD8,4,0.5,sigma_log,dimensionless,csv
f_epitope_spread_CD4,6,0.5,sigma_log,dimensionless,csv
f_help_indep,0.205962,0.4208,cv,dimensionless,submodel_posterior
Th_50_help,1500.0,1.0,sigma_log,cell,csv
Th_50_div,1000000.0,1.0,sigma_log,cell,csv
v_T_search_volume,1e-04,1.0,sigma_log,millimeter^3/day,csv
p_T_kill_per_contact,0.45,0.7,sigma_log,dimensionless,csv
k_CD8_basal_exh,0.0500732,1.274,cv,1/day,submodel_posterior
K_C_exh,100000000.0,0.5,sigma_log,cell,csv
q_nCD8_LN_in,0.0730011,0.4968,cv,1/day,submodel_posterior
q_nCD8_P_out,7.34659,0.3683,cv,1/day,submodel_posterior
q_CD8_P_in,0.276766,0.419,cv,1/minute,submodel_posterior
q_Treg_P_in,0.276442,0.4246,cv,1/minute,submodel_posterior
k_APC_recruit0,88.6158,0.6473,cv,cell/day,submodel_posterior
CD28_CD8X_50,160.816,0.7965,cv,molecule/micrometer^2,submodel_posterior
k_APC_death,0.162369,0.2812,cv,1/day,submodel_posterior
k_nCD8_death,0.00107555,0.7476,cv,1/day,submodel_posterior
k_nTreg_death,0.00117837,0.7572,cv,1/day,submodel_posterior
k_CCL5_sec,1e-12,0.7,sigma_log,nanomole/cell/day,csv
k_CCL5_deg,1.5,0.7,sigma_log,1/day,csv
CCL5_50_Treg,1.0,0.7,sigma_log,nanomolarity,csv
k_CCR5_Treg_rec,0.0001,1.2,sigma_log,1/(centimeter^3*minute),csv
k_CD8_exh_death,0.162645,1.323,cv,1/day,submodel_posterior
k_CCL5_sec_iCAF,5.79132e-10,0.2858,cv,nanomole/cell/day,submodel_posterior
k_iCAF_to_myCAF,0.0992953,1.276,cv,1/day,submodel_posterior
k_myCAF_to_iCAF,0.04901,0.72,cv,1/day,submodel_posterior
IL6_50_iCAF,0.0327881,3.791,cv,nanomolarity,submodel_posterior
f_IL6_iCAF,1.59696,0.5995,cv,dimensionless,submodel_posterior
k_apCAF_Treg,0.03,1.0,sigma_log,1/day,csv
k_P1_up_apCAF,1.44,1.2,sigma_log,1/(cell*day),csv
k_stroma_support,1.04801,0.7838,cv,dimensionless,submodel_posterior
k_stroma_myCAF,1.4,0.3,sigma_log,dimensionless,csv
k_stroma_iCAF,0.28,0.3,sigma_log,dimensionless,csv
k_stroma_apCAF,0.07,0.3,sigma_log,dimensionless,csv
f_stroma_max,1.3659,0.8838,cv,dimensionless,submodel_posterior
f_apCAF_of_total,0.1,18.0,sigma_log,dimensionless,csv
f_iCAF_of_non_apCAF,0.222,7.0,sigma_log,dimensionless,csv
k_CXCL12_sec_cancer,8.58914e-11,0.617,cv,nanomolarity*liter/(cell*day),submodel_posterior
k_Th_pro_tumor,0.17086,0.6057,cv,1/day,submodel_posterior
rho_Th_max,8.5032e+06,0.693,cv,cell/milliliter,submodel_posterior
k_CD8_T_pro,0.119594,0.5765,cv,1/day,submodel_posterior
rho_CD8_max,1.46749e+07,0.5419,cv,cell/milliliter,submodel_posterior
k_CD8_T_vac_pro,0.05,0.7,sigma_log,1/day,derived
k_Th_seed,100000.0,0.5,sigma_log,cell/(milliliter*day),csv
rho_pex_max,10000000.0,1.5,sigma_log,cell/milliliter,csv
k_pex_diff,0.0976258,0.6224,cv,1/day,submodel_posterior
k_pex_death,0.041,0.5,sigma_log,1/day,csv
k_pex_reflux,0.005,1.0,sigma_log,1/day,csv
rho_Thexh_max,30000000.0,0.5,sigma_log,cell/milliliter,csv
k_Th_reflux,0.01,1.0,sigma_log,1/day,csv
K_apCAF_Treg,100000000.0,1.0,sigma_log,cell,csv
P1_50_apCAF,1e-09,1.2,sigma_log,molarity,csv
f_nTreg,0.25,0.5,sigma_log,dimensionless,csv
vol_qPSCcell,1500.0,0.3,sigma_log,micrometer^3/cell,csv
vol_iCAFcell,2000.0,0.3,sigma_log,micrometer^3/cell,csv
vol_myCAFcell,3500.0,0.3,sigma_log,micrometer^3/cell,csv
vol_apCAFcell,2500.0,0.3,sigma_log,micrometer^3/cell,csv
k_CXCL12_deg,1.7087,0.5052,cv,1/day,submodel_posterior
k_IL6_deg,9.18217,0.4783,cv,1/day,submodel_posterior
d_crit_APC,2.21805,0.2776,cv,micrometer,submodel_posterior
k_IL1_sec,1.32644e-10,0.6909,cv,nanomole/(cell*day),submodel_posterior
k_IL1_deg,5.03662,0.5056,cv,1/day,submodel_posterior
IL1_50,0.00717134,0.892,cv,nanomolarity,submodel_posterior
n_IL1,1.09253,0.3419,cv,dimensionless,submodel_posterior
TGFb_50_IL1R1,0.0602789,1.004,cv,nanomolarity,submodel_posterior
Emax_IL1R1,5.0,0.7,sigma_log,dimensionless,csv
TGFb_50_CAF_act,0.0238801,0.5517,cv,nanomolarity,submodel_posterior
TGFb_50_col_sec,0.0703577,0.801,cv,nanomolarity,submodel_posterior
k_cDC1_Ag_transfer,4.73982e-07,1.032,cv,1/(cell*day),submodel_posterior
p1_50,2.6455e-05,1.0,sigma_log,molecule/micrometer^2,csv
p1_II_50,1e-11,2.0,sigma_log,molarity,csv
f_active_TGFb,0.1,0.7,sigma_log,dimensionless,csv
Ve_T,0.363316,0.3064,cv,dimensionless,submodel_posterior
k_Th_basal_exh,0.449395,0.1289,cv,1/day,submodel_posterior
k_TGFb_Th_exh,0.139209,1.042,cv,1/day,submodel_posterior
TGFb_50_Th_exh,0.15803,1.233,cv,nanomolarity,submodel_posterior
k_NK_rec,45000.0,2.0,sigma_log,cell/(milliliter*day),csv
k_NK_death,0.07,1.0,sigma_log,1/day,csv
k_NK_kill,2.40421,1.015,cv,1/day,submodel_posterior
K_NK_C,10.0,1.5,sigma_log,dimensionless,csv
k_IFNg_NK_sec,1e-12,2.0,sigma_log,nanomole/cell/day,csv
IL10_50_NK,0.0329961,3.113,cv,nanomolarity,submodel_posterior
TGFb_50_NK,0.166203,1.636,cv,nanomolarity,submodel_posterior
IL12_50_NK,0.00176929,0.7509,cv,nanomolarity,submodel_posterior
q_NK_P_in,0.05,1.5,sigma_log,1/day,csv
NK_P_steady,5000000.0,1.0,sigma_log,cell,csv
k_XCL1_NK,5e-13,2.0,sigma_log,nanomole/cell/day,csv
k_XCL1_deg,10,1.0,sigma_log,1/day,csv
XCL1_50_cDC1,6.10987,0.7801,cv,nanomolarity,submodel_posterior
Emax_XCL1,3.0,0.7,sigma_log,dimensionless,csv
k_CXCL9_sec,1.3884e-09,0.6893,cv,nanomole/cell/day,submodel_posterior
k_CXCL9_deg,10,1.0,sigma_log,1/day,csv
IFNg_50_CXCL9,0.00606328,3.887,cv,nanomolarity,submodel_posterior
IFNg_50_ind,257.451,1.173,cv,picomolarity,submodel_posterior
PD1_50,20.2349,2.708,cv,molecule/micrometer^2,submodel_posterior
n_PD1,1.37829,0.6448,cv,dimensionless,submodel_posterior
CXCL9_50_Trec,1.0,2.0,sigma_log,nanomolarity,csv
k_CXCR3_rec,0.1,1.0,sigma_log,1/(milliliter*day),csv
k_CXCR3_NK_rec,45000.0,1.0,sigma_log,cell/(milliliter*day),csv
k_CXCR3_Th_rec,0.1,1.0,sigma_log,1/(milliliter*day),csv
k_CXCL13_sec,1.45116e-10,0.7553,cv,nanomole/cell/day,submodel_posterior
k_CXCL13_ff,1.01047e-11,1.01,cv,nanomole/cell/day,submodel_posterior
k_CXCL13_deg,15.3208,0.4338,cv,1/day,submodel_posterior
CXCL13_50_TLA,0.0002,1.5,sigma_log,nanomolarity,csv
k_TLA_form,0.498841,0.5208,cv,1/day,submodel_posterior
k_TLA_decay,0.0622072,0.4671,cv,1/day,submodel_posterior
k_TLA_seq,0.60803,0.3589,cv,1/day,submodel_posterior
k_TLA_release,0.166243,0.3741,cv,1/day,submodel_posterior
k_CD137_act,0.96001,0.5392,cv,1/day,submodel_posterior
k_CD137_deact,0.05,0.9,sigma_log,1/day,csv
k_CD137_reinvig,0.964294,0.6693,cv,1/day,submodel_posterior
f_CD137_func,0.238646,0.4586,cv,dimensionless,submodel_posterior
k_CD137_prolif,1.13991,0.652,cv,1/day,submodel_posterior
f_act_base,0.0015,0.5,sigma_log,dimensionless,csv
k_TLA_egress,0.0561193,0.4154,cv,1/day,submodel_posterior
phi_vic_kill,2.06129,0.5912,cv,dimensionless,submodel_posterior
k_P1_deg,17.2715,0.5293,cv,1/day,submodel_posterior
APC_PDL1_base,80000,0.8,sigma_log,molecule,csv

