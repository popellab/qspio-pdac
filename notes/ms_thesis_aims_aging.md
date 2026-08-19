# Specific Aims — Age as a determinant of neoadjuvant vaccine response in pancreatic cancer

Pancreatic ductal adenocarcinoma is diagnosed at a median age of about seventy.
The neoadjuvant GVAX and GVAX + nivolumab trials our QSP model is calibrated
against report day-21 resection tissue pooled across the enrolled age range, so
the readouts that define response (intratumoral CD8 density and fold-change,
exhausted and granzyme-B+ fractions, Treg and macrophage composition) are
averages over patients with very different immune systems. The model inherits
that averaging. It runs at one implied age: thymic output carries a note that it
was "adjusted for the PDAC demographic (age 60+, thymic involution)," and no
other parameter varies with age. The model therefore cannot say whether a vaccine
that works at sixty works at eighty.

**Objective.** Make age an explicit mechanistic input and predict how GVAX and
GVAX + nivolumab response varies from 45 to 85 years. Hypothesis: age acts on
vaccine response through the priming arm (reduced thymic output, a smaller and
less diverse naive T cell pool) more than through the tumor microenvironment, so
benefit falls off with age faster for the vaccine than for checkpoint blockade
alone. Scope is limited to age acting through immune biology. Inferring age
effects statistically from patient outcomes needs per-patient data the published
trials do not report, and is out of scope.

**Aim 1. Identify which age-linked parameters move the day-21 readouts
(month 1).** Global sensitivity screen on the GVAX + nivolumab arm over the
eleven model parameters with documented age dependence: thymic output
(`Q_nCD8_thym`, `Q_nCD4_thym`), naive T cell density in blood (`rho_nCD8`,
`rho_nCD4`), TCR repertoire diversity (`n_CD8_clones`, `n_CD4_clones`), IL-6
secretion (`k_IL6_sec_C`, `k_IL6_sec_iCAF`, `k_IL6_sec_TAM`), and ECM stiffening
(`E_ref`, `rho_collagen`). This screen is missing from the project independent of
the age question. A null result redirects the student in month 2.

**Aim 2. Anchor the age dependence to literature (months 2–4).** For each
parameter surviving Aim 1, extract published age-stratified measurements and fit
a scaling coefficient θ(age) = θ_pop × (age / 60)^β, through the staged
extraction and submodel-calibration pipeline the lab runs for every other
parameter in the model. Each coefficient carries its citation and its uncertainty
into the model. This is the bulk of the work.

**Aim 3. Predict age-stratified response (months 5–8).** Build age-stratified
virtual cohorts, simulate both arms, and report how the day-21 readouts and the
longer-horizon tumor trajectory shift with age. Deliverable: an age-resolved in
silico readout of a neoadjuvant pancreatic cancer vaccine trial.

**Optional extension (spring).** Add CA19-9 as a model observable, giving the
model its first longitudinal clinical readout. Everything it is calibrated
against now is a single day-21 tissue snapshot.

**Feasibility and impact.** The infrastructure exists and is in routine use: the
assembled model and its compiled simulator, sensitivity tooling, the
literature-extraction pipeline, virtual-population machinery, and a written
onboarding guide for this exact modification. The project sits off the main
effort's critical path, fits a master's timeline, and supports a CPT:PSP paper
with the student as first author.
