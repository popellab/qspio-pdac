% Fibroblast Module
%
% Models fibroblast transformation and ECM deposition in tumor compartment
%
% Inputs: model        -- SimBiology model object with four compartments
%         params       -- object containing model parameter Values, Units, and Notes:
%
% Outputs: model -- SimBiology model object with new fibroblast module


function model = fibroblast_module(model,params)



% Add Species
Fib  = addspecies(model.Compartment(3),'Fib',0,'InitialAmountUnits','cell');
    set(Fib,'Notes',['Number of normal fibroblast in the tumor compartment']);
CAF  = addspecies(model.Compartment(3),'CAF',0,'InitialAmountUnits','cell');
    set(CAF,'Notes',['Number of CAFs in the tumor compartment']);
ECM  = addspecies(model.Compartment(3),'ECM',0,'InitialAmountUnits','nanomole');
    set(ECM,'Notes',['Concentration of average ECM in tumor']);
%PDGF = addspecies(model.Compartment(3),'PDGF',0,'InitialAmountUnits','nanomolarity');
%        set(PDGF,'Notes','Concentration of PDGF in the tumor compartment');
% Add Parameters
k_fib_rec = addparameter(model,'k_fib_rec',params.k_fib_rec.Value,'ValueUnits',params.k_fib_rec.Units, 'Notes', 'Fibroblast recruitment rate');
k_fib_rec.UserData.Source = params.k_fib_rec.Notes;
    k_fib_rec.UserData.derivedFrom = params.k_fib_rec.derivedFrom;
k_fib_const = addparameter(model,'k_fib_const',params.k_fib_const.Value,'ValueUnits',params.k_fib_const.Units, 'Notes', 'Fibroblast constitutive density');
k_fib_const.UserData.Source = params.k_fib_const.Notes;
    k_fib_const.UserData.derivedFrom = params.k_fib_const.derivedFrom;
k_caf_tran = addparameter(model,'k_caf_tran',params.k_caf_tran.Value,'ValueUnits',params.k_caf_tran.Units, 'Notes', 'CAF transformation rate');
k_caf_tran.UserData.Source = params.k_caf_tran.Notes;
    k_caf_tran.UserData.derivedFrom = params.k_caf_tran.derivedFrom;
k_ECM_fib_sec = addparameter(model,'k_ECM_fib_sec',params.k_ECM_fib_sec.Value,'ValueUnits',params.k_ECM_fib_sec.Units, 'Notes', 'ECM secretion rate by fibroblasts');
k_ECM_fib_sec.UserData.Source = params.k_ECM_fib_sec.Notes;
    k_ECM_fib_sec.UserData.derivedFrom = params.k_ECM_fib_sec.derivedFrom;
k_ECM_CAF_sec = addparameter(model,'k_ECM_CAF_sec',params.k_ECM_CAF_sec.Value,'ValueUnits',params.k_ECM_CAF_sec.Units, 'Notes', 'ECM secretion rate by CAFs');
k_ECM_CAF_sec.UserData.Source = params.k_ECM_CAF_sec.Notes;
    k_ECM_CAF_sec.UserData.derivedFrom = params.k_ECM_CAF_sec.derivedFrom;
k_ECM_deg = addparameter(model,'k_ECM_deg',params.k_ECM_deg.Value,'ValueUnits',params.k_ECM_deg.Units, 'Notes', 'ECM degradation rate');
k_ECM_deg.UserData.Source = params.k_ECM_deg.Notes;
    k_ECM_deg.UserData.derivedFrom = params.k_ECM_deg.derivedFrom;

%k_PDGF_sec = addparameter(model,'k_PDGF_sec',params.k_PDGF_sec.Value,'ValueUnits',params.k_PDGF_sec.Units);
%    set(k_PDGF_sec,'Notes', params.k_PDGF_sec.Notes);
% k_PDGF_deg = addparameter(model,'k_PDGF_deg',params.k_PDGF_deg.Value,'ValueUnits',params.k_PDGF_deg.Units);
%    set(k_PDGF_deg,'Notes',params.k_PDGF_deg.Notes);
% PDGF_50 = addparameter(model,'PDGF_50',params.PDGF_50.Value,'ValueUnits',params.PDGF_50.Units);
%    set(PDGF_50,'Notes',params.PDGF_50.Notes);

ECM_base = addparameter(model,'ECM_base',params.ECM_base.Value,'ValueUnits',params.ECM_base.Units, 'Notes', 'Baseline ECM level');
ECM_base.UserData.Source = params.ECM_base.Notes;
    ECM_base.UserData.derivedFrom = params.ECM_base.derivedFrom;
ECM_max = addparameter(model,'ECM_max',params.ECM_max.Value,'ValueUnits',params.ECM_max.Units, 'Notes', 'Maximum ECM level');
ECM_max.UserData.Source = params.ECM_max.Notes;
    ECM_max.UserData.derivedFrom = params.ECM_max.derivedFrom;
ECM_level = addparameter(model,'ECM_level',params.ECM_level.Value,'ValueUnits',params.ECM_level.Units,'ConstantValue',false, 'Notes', 'Current ECM level');
ECM_level.UserData.Source = params.ECM_level.Notes;
    ECM_level.UserData.derivedFrom = params.ECM_level.derivedFrom;
ECM_MW = addparameter(model,'ECM_MW',params.ECM_MW.Value,'ValueUnits',params.ECM_MW.Units, 'Notes', 'ECM molecular weight');
ECM_MW.UserData.Source = params.ECM_MW.Notes;
    ECM_MW.UserData.derivedFrom = params.ECM_MW.derivedFrom;
ECM_density = addparameter(model,'ECM_density',params.ECM_density.Value,'ValueUnits',params.ECM_density.Units, 'Notes', 'ECM density');
ECM_density.UserData.Source = params.ECM_density.Notes;
    ECM_density.UserData.derivedFrom = params.ECM_density.derivedFrom;

k_fib_death = addparameter(model,'k_fib_death',params.k_fib_death.Value,'ValueUnits',params.k_fib_death.Units, 'Notes', 'death rate of normal fibroblast in tumor compartment ');
k_fib_death.UserData.Source = params.k_fib_death.Notes;
    k_fib_death.UserData.derivedFrom = params.k_fib_death.derivedFrom;
k_CAF_death = addparameter(model,'k_CAF_death',params.k_CAF_death.Value,'ValueUnits',params.k_CAF_death.Units, 'Notes', 'death rate of CAFs in tumor compartment ');
k_CAF_death.UserData.Source = params.k_CAF_death.Notes;
    k_CAF_death.UserData.derivedFrom = params.k_CAF_death.derivedFrom;

ECM_50_T_exh = addparameter(model,'ECM_50_T_exh',params.ECM_50_T_exh.Value,'ValueUnits',params.ECM_50_T_exh.Units, 'Notes', 'half maximal concentration of ECM induced T cell exhausion');
ECM_50_T_exh.UserData.Source = params.ECM_50_T_exh.Notes;
    ECM_50_T_exh.UserData.derivedFrom = params.ECM_50_T_exh.derivedFrom;
ECM_50_T_mot = addparameter(model,'ECM_50_T_mot',params.ECM_50_T_mot.Value,'ValueUnits',params.ECM_50_T_mot.Units, 'Notes', 'half maximal concentration of ECM induced reduced Cancer cell killing due to reduced T cell motility');
ECM_50_T_mot.UserData.Source = params.ECM_50_T_mot.Notes;
    ECM_50_T_mot.UserData.derivedFrom = params.ECM_50_T_mot.derivedFrom;

vol_Fibcell = addparameter(model,'vol_Fibcell',params.vol_Fibcell.Value,'ValueUnits',params.vol_Fibcell.Units, 'Notes', 'Volume of a normal fibroblast cell ');
vol_Fibcell.UserData.Source = params.vol_Fibcell.Notes;
    vol_Fibcell.UserData.derivedFrom = params.vol_Fibcell.derivedFrom;
vol_CAFcell = addparameter(model,'vol_CAFcell',params.vol_CAFcell.Value,'ValueUnits',params.vol_CAFcell.Units, 'Notes', 'Volume of a CAF cell ');
vol_CAFcell.UserData.Source = params.vol_CAFcell.Notes;

    vol_CAFcell.UserData.derivedFrom = params.vol_CAFcell.derivedFrom;

first_call = true;
try
    % TGFB in tumor
    s = addspecies(model.Compartment(3),'TGFb',0,'InitialAmountUnits','nanomolarity', 'Notes', ['TGFb in the tumor comparment']);
    % TGFb Parameters
    p = addparameter(model,'k_TGFb_Tsec',params.k_TGFb_Tsec.Value,'ValueUnits',params.k_TGFb_Tsec.Units, 'Notes', 'TGFb secretion rate by Treg'); % 1.2e-10 12193750; 23393376 27589056 9697990
    p.UserData.Source = params.k_TGFb_Tsec.Notes;
        p.UserData.derivedFrom = params.k_TGFb_Tsec.derivedFrom;
    p = addparameter(model,'k_TGFb_deg',params.k_TGFb_deg.Value,'ValueUnits',params.k_TGFb_deg.Units, 'Notes', 'TGFb degradtion rate ');
    p.UserData.Source = params.k_TGFb_deg.Notes;
        p.UserData.derivedFrom = params.k_TGFb_deg.derivedFrom;
    p = addparameter(model,'k_TGFb_Msec',params.k_TGFb_Msec.Value,'ValueUnits',params.k_TGFb_Msec.Units, 'Notes', 'Secretion rate of TGFb by macrophage in tumor compartment ');
    p.UserData.Source = params.k_TGFb_Msec.Notes;
        p.UserData.derivedFrom = params.k_TGFb_Msec.derivedFrom;
    p = addparameter(model,'TGFbase',params.TGFbase.Value,'ValueUnits',params.TGFbase.Units, 'Notes', 'Baseline TGFb level in breast tumor ');
    p.UserData.Source = params.TGFbase.Notes;

        p.UserData.derivedFrom = params.TGFbase.derivedFrom;

    % TGFb secretion and consumption by cancer cells
    reaction = addreaction(model,'null -> V_T.TGFb');
        set(reaction,'ReactionRate','k_TGFb_deg*(TGFbase - V_T.TGFb)*V_T');
        set(reaction,'Notes','TGFb secretion by cancer cells');
    % TGFb Secretion by Activated Treg Cells
    reaction = addreaction(model,'null -> V_T.TGFb');
       set(reaction,'ReactionRate','k_TGFb_Tsec*V_T.Treg');
       set(reaction,'Notes','TGFb secretion from activated T cells in tumor');
    % Secretion of TGFb
    reaction = addreaction(model,'null -> V_T.TGFb');
        set(reaction,'ReactionRate','k_TGFb_Msec*V_T.Mac_M2');
        set(reaction,'Notes','Secretion of TGFb by macrophage in tumor');
catch
    first_call = false;
    % TGFb already added by another module - this is expected
end

if ~isempty(sbioselect(model, 'Name', 'c_vas'))
    % Secretion of angiogenic factor
    reaction = addreaction(model,'null -> V_T.c_vas');
        set(reaction,'ReactionRate','k_vas_Msec*V_T.Mac_M2');
        set(reaction,'Notes','Secretion of angiogenic factor by macrophage in tumor');
end



% Add Reactions
% secrtion of PDGF by cancer cells
% reaction = addreaction(model,'null -> V_T.PDGF');
%    set(reaction,'ReactionRate','k_PDGF_sec*C_total');
%    set(reaction,'Notes','secretion of PDGF by cancer cells');
% Degradation of PDGF
% reaction = addreaction(model,'V_T.PDGF -> null');
%    set(reaction,'ReactionRate','k_PDGF_deg*V_T.PDGF');
%     set(reaction,'Notes','Degradation of PDGF in tumor');

% recruitment of fibroblast due to tumor expansion
reaction = addreaction(model,'null -> V_T.Fib');
    set(reaction,'ReactionRate','k_fib_rec*V_T*((k_fib_const-(V_T.Fib/V_T))/k_fib_const)');
    set(reaction,'Notes','recruitment of fibroblast due to tumor expansion in the tumor');
% Transformation from normal fibroblast
reaction = addreaction(model,'V_T.Fib -> V_T.CAF');
    set(reaction,'ReactionRate','k_caf_tran*V_T.Fib*(V_T.TGFb/(V_T.TGFb+TGFb_50))');
    set(reaction,'Notes','Transformation from normal fibroblast to CAFs to tumor');
% Fibroblast death upon tumor eradication
reaction = addreaction(model,'V_T.Fib -> null');
    set(reaction,'ReactionRate','k_cell_clear*V_T.Fib*(Kc_rec/(C_total^2 + Kc_rec))');
    set(reaction,'Notes','fibroblast death upon tumor eradication');
% CAF death upon tumor eradication
reaction = addreaction(model,'V_T.CAF -> null');
    set(reaction,'ReactionRate','k_cell_clear*V_T.CAF*(Kc_rec/(C_total^2 + Kc_rec))');
    set(reaction,'Notes','CAFs death upon tumor eradication');
% Death of fibroblast
reaction = addreaction(model,'V_T.Fib -> null');
    set(reaction,'ReactionRate','k_fib_death*V_T.Fib');
    set(reaction,'Notes','Death of normal fibroblast in tumor');
% Death of CAFs
reaction = addreaction(model,'V_T.CAF -> null');
    set(reaction,'ReactionRate','k_CAF_death*V_T.CAF');
    set(reaction,'Notes','Death of CAFs in tumor');

% Secretion of ECM by normal fibroblast in the tumor
reaction = addreaction(model,'null -> V_T.ECM');
    set(reaction,'ReactionRate','k_ECM_fib_sec*((ECM_max-ECM_level)/ECM_max)*V_T.Fib*(V_T.TGFb/(V_T.TGFb+TGFb_50))');
    set(reaction,'Notes','Secretion of ECM by normal fibroblast in the tumor');
% Secretion of ECM by CAF in the tumor
reaction = addreaction(model,'null -> V_T.ECM');
    set(reaction,'ReactionRate','k_ECM_CAF_sec*((ECM_max-ECM_level)/ECM_max)*V_T.CAF*(V_T.TGFb/(V_T.TGFb+TGFb_50))');
    set(reaction,'Notes','Secretion of ECM by CAF in the tumor');
% Degradation of ECM in the tumor
reaction = addreaction(model,'null -> V_T.ECM ');
    set(reaction,'ReactionRate','k_ECM_deg*(ECM_base-ECM_level)');
    set(reaction,'Notes','Degradation of ECM in the tumor');

% add rule
addrule(model,'ECM_level = V_T.ECM/V_T','repeatedAssignment');

% Get Model Rules for Updating
model_rules = get(model,'Rules');

% Update tumor Volume (Rule 1)
volume_rule = model_rules(1);
rule = get(volume_rule,'Rule');
set(volume_rule,'Rule',[rule '+V_T.Fib*vol_Fibcell/Ve_T+V_T.CAF*vol_CAFcell/Ve_T+V_T.ECM*ECM_MW/ECM_density']); % 4990 µm^3/cell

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
delete(model.parameters(idx))

idx = [];
for i = 1:length(model.species)
    if strcmp(model.species(i).Name, 'c')
        idx = [idx i];
    end
end
delete(model.species(idx))
