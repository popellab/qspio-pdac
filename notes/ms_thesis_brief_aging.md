# MS thesis brief: aging in the PDAC neoadjuvant vaccine model

**Idea.** The model currently assumes a single patient age. Thymic output is set
with the comment "adjusted for PDAC demographic (age 60+, thymic involution)",
and nothing else varies with age. Make age an explicit input and see how GVAX
and nivolumab response changes across roughly 45 to 85.

**Parameters already in the model:**

- thymic output: `Q_nCD8_thym`, `Q_nCD4_thym`
- naive T cell density in blood: `rho_nCD8`, `rho_nCD4`
- TCR repertoire diversity: `n_CD8_clones`, `n_CD4_clones`
- inflammaging: `k_IL6_sec_C`, `k_IL6_sec_iCAF`, `k_IL6_sec_TAM`
- ECM stiffening: `E_ref`, `rho_collagen`

**Scope.** Age acting through immune biology only. Not the statistical version
where covariate effects are inferred from patient records; that needs
per-patient data the published trials don't report.

**Schedule:**

- Month 1: sensitivity screen on the GVAX + nivolumab arm. Do the aging
  parameters move the day-21 readouts? This screen is missing from the project
  anyway, so it is worth running regardless, and a null result lets her change
  direction in month 2.
- Months 2 to 4: literature extraction of age dependence for the parameters
  above, using the pipeline the lab already runs. Most of the work.
- Months 5 to 8: build age-stratified virtual cohorts, run response predictions.
- Spring, optional: add CA19-9. Would give the model its first longitudinal
  clinical readout; everything it is calibrated against now is a single day-21
  tissue snapshot.

**Output.** Age-stratified simulation of a neoadjuvant pancreatic cancer vaccine
trial. CPT:PSP paper. Additive to the main project, not on its critical path.
