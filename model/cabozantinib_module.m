% Cancer Module
%
% Models cancer cell growth under baseline conditions assuming logistic
% growth and first-order death
%
% Inputs: model        -- simbio model object with tumour compartment, T 
%         params       -- object containing model parameter Values, Units, and Notes:
%        
% Outputs: model -- SimBiology model object with new cancer module



function model = cabozantinib_module(model,p)

% Cabo Pharmacokinetics
model = cabozantinib_pk_module(model,p);

% Tumor Compartment
V_T = model.Compartment(3);

% Add Species
a = sbioselect(model,'Type','Species','Name','a');

% Add Parameters
% EC50 = addparameter(model,'EC50'    ,p.EC50_cabo.Value     ,'ValueUnits',p.EC50_cabo.Units);
IC50_MET = addparameter(model,'IC50_MET',p.IC50_MET.Value     ,'ValueUnits',p.IC50_MET.Units);
           set(IC50_MET,'Notes','IC50 for Cabozantinib_MET Complex');
IC50_RET = addparameter(model,'IC50_RET',p.IC50_RET.Value     ,'ValueUnits',p.IC50_RET.Units);
           set(IC50_RET,'Notes','IC50 for Cabozantinib_RET Complex');
IC50_AXL = addparameter(model,'IC50_AXL',p.IC50_AXL.Value     ,'ValueUnits',p.IC50_AXL.Units);
           set(IC50_AXL,'Notes','IC50 for Cabozantinib_AXL Complex');
IC50_VEGFR2 = addparameter(model,'IC50_VEGFR2',p.IC50_VEGFR2.Value,'ValueUnits',p.IC50_VEGFR2.Units);
              set(IC50_VEGFR2,'Notes','IC50 for Cabozantinib_VEGFR2 Complex');

lamC = addparameter(model,'lambda_C',p.lambda_C_cabo.Value ,'ValueUnits',p.lambda_C_cabo.Units);
       set(lamC,'Notes','Effect Level for Cancer Cell Growth Inhibition');
lamv = addparameter(model,'lambda_v',p.lambda_v_cabo.Value ,'ValueUnits',p.lambda_v_cabo.Units);
       set(lamv,'Notes','Effect Level for Anti-Angiogenesis');
lamq = addparameter(model,'lambda_q',p.lambda_q_cabo.Value ,'ValueUnits',p.lambda_q_cabo.Units);
       set(lamq,'Notes','Effect Level for Enhanced Vascular Transport');

k_C_resist_cabo = addparameter(model,'k_C_resist_cabo',p.k_C_resist_cabo.Value,'ValueUnits',p.k_C_resist_cabo.Units,'ConstantValue',false);
    set(k_C_resist_cabo,'Notes', 'Cancer resistance to cabozantinib' );

k_K_cabo = addparameter(model,'k_K_cabo',p.k_K_cabo.Value,'ValueUnits',p.k_K_cabo.Units,'ConstantValue',false);
    set(k_K_cabo,'Notes','Inhibition rate of maximal tumor capacity by cabozantinib');
% 1) Resistance to Cabozantinib
R = addparameter(model,'R',1 ,'ValueUnits','dimensionless','ConstantValue',false);
addrule(model,'R = V_T.a/(V_T.a+IC50_AXL)','repeatedAssignment');

reaction = addreaction(model,'V_T.C1 -> V_T.C2');
    set(reaction,'ReactionRate','k_C_resist_cabo*V_T.C1*R');
    set(reaction,'Notes','Cancer cell resistance to nab-paclitaxel ');

% 2) Angiogenesis

reaction = addreaction(model,'V_T.K -> null');
    set(reaction,'ReactionRate','k_K_cabo*V_T.K*(V_T.a/(V_T.a+IC50_VEGFR2))');
    set(reaction,'Notes','Inhibition of tumor vasculature due to endothelial cell death by cabozantinib');

% note: had to multiply/divide by cell (value:1,units:cell) since the base
% of non-integer powers need to be dimensionless

% 3) Cancer Growth % -- Variable Cancer Cell Capacity (indirect effect from vascular normalization)
logisticTerm = sbioselect(model,'Type','Reaction','Where','ReactionRate','regexp','k_C1_growth');
for i = 1:length(logisticTerm)
    logisticTerm(i).ReactionRate = [logisticTerm(i).ReactionRate '*(1-lambda_C*(V_T.a)/(V_T.a+IC50_MET+IC50_RET))'];
end
addparameter(model, 'frac',0,'ValueUnits','dimensionless','ConstantValue',false);
addrule(model, 'frac = (V_T.a)/(V_T.a+IC50_MET)','repeatedAssignment');


% 4) Transport (indirect effect from vascular normalization)
transportTerm = sbioselect(model,'Type','Reaction','Where','Reaction',...
    'regexp','V_C.\w+ <?-> V_T.\w+');
fac = '(1+lambda_q*V_T.a/(V_T.a+IC50_VEGFR2))';
for i = 1:length(transportTerm)
    transportTerm(i).ReactionRate = [transportTerm(i).ReactionRate '*' fac];
end

% Rename Variables
for i = 1:length(a)
    rename(a(i),'cabozantinib');
end

%rename(a0  ,'cabo0');
rename(lamC,'lambda_C_cabo');
rename(lamv,'lambda_v_cabo');
rename(lamq,'lambda_q_cabo');
rename(R   ,'R_cabo');


