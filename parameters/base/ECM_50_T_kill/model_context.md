# Model Context

## MATLAB SimBiology Model Context

Use the following MATLAB Simbiology context to understand each parameter's mathematical role and units, and to help map experimental readouts to model terms:

```matlab
addrule(model,'H_ECM_T_kill = ECM_level/(ECM_50_T_kill+ECM_level)','repeatedAssignment');

k_C_Tcell = addparameter(model,'k_C_Tcell',params.k_C_Tcell.Value,'ValueUnits',params.k_C_Tcell.Units);
    set(k_C_Tcell,'Notes',['Rate of cancer cell death by T cells ' params.k_C_Tcell.Notes]);

H_ECM_T_kill = addparameter(model,'H_ECM_T_kill',1,'ValueUnits','dimensionless','ConstantValue',false);
    set(H_ECM_T_kill,'Notes','Hill function for reduced cancer killing due to decreased T cell motility and increased T cell dysfunction');


set(reaction,'ReactionRate',['k_C_Tcell*V_T.' cancer_types{i} '*V_T.T/(K_T_C*C_total+V_T.T+cell)*V_T.T/(V_T.T+K_T_Treg*Tregs_+cell)*(1-H_PD1_C1)*(1-H_TGFb_Teff)*(1-H_ECM_T_kill)']);
set(reaction,'Notes','Cancer cell killing by T cells');
```

## Target Biological Context

- **Priority:** Human > (if absent) closest human in vitro/ex vivo > (if still absent) relevant animal in vivo.
- **Disease/tissue focus:** PDAC
- Use therapy-induced/withdrawal/stress datasets only as bounds; do not center priors on those unless explicitly requested.
