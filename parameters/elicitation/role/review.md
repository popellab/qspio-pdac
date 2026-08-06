# omega role elicitation: what needs a human

model gpt-5.5, 271 parameters, personas: pathologist, biochemist, oncologist, systems_modeller, immunologist

## No consensus across personas

- `q_Treg_T_in` (now default): {'pathologist': 'lumped', 'biochemist': 'default', 'oncologist': 'patient_trait', 'systems_modeller': 'lumped', 'immunologist': 'patient_trait'} -- This effective tumour-entry coefficient collapses vascular access, adhesion, chemotaxis, and spatial exclusion into one transport number rather than representing a directly measured cell-intrinsic rate.
- `k_Cy_eff_decay` (now default): {'pathologist': 'lumped', 'biochemist': 'lumped', 'oncologist': 'patient_trait', 'systems_modeller': 'default', 'immunologist': 'default'} -- The decay of a durable cyclophosphamide PD effect compartment is an effective memory/reconstitution timescale, not a molecular clearance constant, and absorbs unresolved mechanisms of prolonged Treg suppression.
- `CCL5_50_Treg` (now default): {'pathologist': 'material_constant', 'biochemist': 'material_constant', 'oncologist': 'default', 'systems_modeller': 'lumped', 'immunologist': 'default'} -- This is anchored to the CCR5-CCL5 binding potency/Kd, which is a ligand-receptor property rather than a patient-specific histologic feature.
- `rho_Thexh_max` (now packing_limit): {'pathologist': 'structural', 'biochemist': 'packing_limit', 'oncologist': 'lumped', 'systems_modeller': 'packing_limit', 'immunologist': 'patient_trait'} -- This is used as a high-tail exhausted-Th reservoir capacity cap with headroom, not as an observed patient TIL-density trait.

## Returned `other` (the table could not express it)


## Margin changes: parameters the personas call bounded on (0,1)

- `f_col_basal` {'unit_interval': 5} -- 
- `phi_col_ref` {'unit_interval': 5} -- 
- `phi_cross_50` {'unit_interval': 5} -- 
- `f_help_indep` {'unit_interval': 5} -- Valid range is 0-1; at median 0.2 and omega 0.35, the lognormal margin gives only about 0.0002% above 1, reported as 0%.
- `f_apCAF_of_total` {'unit_interval': 5} -- 
- `f_iCAF_of_non_apCAF` {'unit_interval': 5} -- 
- `f_nTreg` {'unit_interval': 5} -- Valid range is (0,1); a lognormal omega 0.35 at median 0.25 would put about 0.004% of mass above 1, so a logit margin is appropriate.
- `f_active_TGFb` {'unit_interval': 5} -- Valid range is (0,1); a lognormal omega 0.35 at median 0.1 puts only about 2e-9% of mass above 1, but the quantity is still a fraction and should use a logit margin.
- `Ve_T` {'unit_interval': 5} -- Valid range is (0,1); a lognormal draw at median 0.37 and omega 0.35 puts a very small mass above 1, about 0.2% by calculation, so this should use a logit margin.
- `f_CD137_func` {'unit_interval': 5} -- 
- `f_act_base` {'unit_interval': 5} -- 

## Contradicts a committed `logit` row

- `Emax_ArgI_Treg`: personas say unbounded {'pathologist': 'unbounded', 'biochemist': 'unit_interval', 'oncologist': 'unbounded', 'systems_modeller': 'unit_interval', 'immunologist': 'unbounded'} -- 

## Bounded by something that is not 1

- `rho_Mac_max`: Bounded above by cellular/stromal packing capacity for macrophages in tumour tissue, not by 1; at the stated median and packing-limit variability there is no meaningful risk of exceeding a physical packing ceiling.
- `r_PDL1_IFNg`: Valid range is r_PDL1_IFNg >= 1 for an IFNg-induced fold increase; with median 6 and omega 0.35, the lognormal mass below 1 is negligible, about 0.00002%.
- `V_niche`: Bounded above by the lymph-node compartment volume and by the meaning of a local niche; median 4.19e-6 mL is so far below V_LN (~1.1 mL) that omega 0.35 gives effectively zero mass above that compartment ceiling.
- `rho_Th_max`: Bounded above by physical nucleated-cell packing in tissue, roughly order 1e9 cells/mL for lymphocyte-sized cells; at omega=0.35 from median 5e6 cells/mL, mass above that ceiling is negligible.
- `rho_CD8_max`: Bounded above by physical nucleated-cell packing in tissue, roughly order 1e9 cells/mL for lymphocyte-sized cells; at omega=0.35 from median 5e6 cells/mL, mass above that ceiling is negligible.
- `rho_pex_max`: Bounded above by available intratumoral T-cell niche/physical cell packing, with an absolute tissue-packing scale around 1e9 cells/mL; at omega=0.35 from median 1e7 cells/mL, mass above that ceiling is negligible.
- `d_crit_APC`: Bounded above by APC size/deformability, roughly below a DC diameter of ~10-20 μm; omega 0.35 at median 2.1 μm gives about 0.0004% above 10 μm and effectively none above 20 μm.

## Bound risk flagged

- `rho_Mac_max`: Bounded above by cellular/stromal packing capacity for macrophages in tumour tissue, not by 1; at the stated median and packing-limit variability there is no meaningful risk of exceeding a physical packing ceiling.
- `r_PDL1_IFNg`: Valid range is r_PDL1_IFNg >= 1 for an IFNg-induced fold increase; with median 6 and omega 0.35, the lognormal mass below 1 is negligible, about 0.00002%.
- `V_niche`: Bounded above by the lymph-node compartment volume and by the meaning of a local niche; median 4.19e-6 mL is so far below V_LN (~1.1 mL) that omega 0.35 gives effectively zero mass above that compartment ceiling.
- `K_C2_recruit`: Valid only while K_C2_recruit remains far below C_total^2 for established tumours; using the model's ~1 µL initial tumour scale gives a ceiling around 10^12 cell^2, so omega 0.35 puts effectively 0% above it.
- `f_help_indep`: Valid range is 0-1; at median 0.2 and omega 0.35, the lognormal margin gives only about 0.0002% above 1, reported as 0%.
- `rho_Th_max`: Bounded above by physical nucleated-cell packing in tissue, roughly order 1e9 cells/mL for lymphocyte-sized cells; at omega=0.35 from median 5e6 cells/mL, mass above that ceiling is negligible.
- `rho_CD8_max`: Bounded above by physical nucleated-cell packing in tissue, roughly order 1e9 cells/mL for lymphocyte-sized cells; at omega=0.35 from median 5e6 cells/mL, mass above that ceiling is negligible.
- `k_CD8_T_vac_pro`: Conceptually bounded by the intrinsic constitutive in-situ proliferation capacity, approximately k_CD8_T_pro; no exceedance fraction is provided.
- `rho_pex_max`: Bounded above by available intratumoral T-cell niche/physical cell packing, with an absolute tissue-packing scale around 1e9 cells/mL; at omega=0.35 from median 1e7 cells/mL, mass above that ceiling is negligible.
- `rho_Thexh_max`: Bounded by physical cellular packing in tumour tissue, on the order of 10^9 cells/mL for lymphocyte-sized cells; omega 0.35 at median 3e7 cells/mL puts essentially no mass near that ceiling.
- `f_nTreg`: Valid range is (0,1); a lognormal omega 0.35 at median 0.25 would put about 0.004% of mass above 1, so a logit margin is appropriate.
- `vol_qPSCcell`: Bounded by viable stromal-cell geometry rather than by 1; using a broad plausible range such as ~100-20000 μm^3/cell, omega 0.35 at median 1500 μm^3/cell puts negligible mass outside it.
- `vol_iCAFcell`: Bounded by viable stromal-cell geometry rather than by 1; using a broad plausible range such as ~100-20000 μm^3/cell, omega 0.35 at median 2000 μm^3/cell puts negligible mass outside it.
- `vol_myCAFcell`: Bounded by viable stromal-cell geometry rather than by 1; using a broad plausible range such as ~100-20000 μm^3/cell, omega 0.35 at median 3500 μm^3/cell puts only trace mass outside it.
- `vol_apCAFcell`: Bounded by viable stromal-cell geometry rather than by 1; using a broad plausible range such as ~100-20000 μm^3/cell, omega 0.35 at median 2500 μm^3/cell puts negligible mass outside it.
- `d_crit_APC`: Bounded above by APC size/deformability, roughly below a DC diameter of ~10-20 μm; omega 0.35 at median 2.1 μm gives about 0.0004% above 10 μm and effectively none above 20 μm.
- `f_active_TGFb`: Valid range is (0,1); a lognormal omega 0.35 at median 0.1 puts only about 2e-9% of mass above 1, but the quantity is still a fraction and should use a logit margin.
- `Ve_T`: Valid range is (0,1); a lognormal draw at median 0.37 and omega 0.35 puts a very small mass above 1, about 0.2% by calculation, so this should use a logit margin.
- `APC_PDL1_base`: Bounded above by APC surface/trafficking capacity and molecular packing, not by 1; omega 0.35 around 8e4 molecules is not plausibly near that ceiling.

## Answered by no persona

