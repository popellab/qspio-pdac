# Parameter Extraction CSV Validation Checklist

You are validating parameter definitions before literature extraction. For each parameter in the below CSV, systematically verify the following. Report ONLY issues found - do not explain passing checks.

## Validation Checklist

### 1. Description-Context Alignment
- [ ] Parameter description matches its role in reactions/rules
- [ ] Description reflects actual mathematical use in model context
- [ ] No generic descriptions for parameters with specific mechanistic roles

### 2. Units Consistency
- [ ] Units are physically meaningful for the parameter type
- [ ] Units match the dimensional analysis of reactions/rules where used
- [ ] Rate constants have time^-1 dimensions where appropriate
- [ ] Concentrations/amounts have appropriate substance units
- [ ] Dimensionless parameters are correctly labeled

### 3. Literature-Appropriate Units ⚠️
- [ ] Units match common literature reporting conventions for this quantity
- [ ] Molecular species use conventional units (nM/μM for small molecules, mg/dL for proteins, cells/μL for cell counts)
- [ ] Physical quantities use field-standard units (mg not nmol for ECM proteins, minutes not seconds for PK half-lives)
- [ ] Avoid obscure unit combinations when standard alternatives exist
- [ ] Consider unit scale: avoid very large/small numbers (prefer nM over molecules/L)

### 4. Mechanistic Validity
- [ ] Parameter represents a physically measurable or theoretically grounded quantity
- [ ] Reaction context shows complete stoichiometry and rate law
- [ ] Rule context includes all relevant species and logic
- [ ] Other parameters/species in context are directly relevant (no extraneous entries)
- [ ] Derived parameters show clear computational relationship to source parameters

### 5. Biological/Physical Plausibility
- [ ] Parameter name reflects biological/physical meaning
- [ ] Mechanism is consistent with known biological processes
- [ ] Parameter is naturally estimable from literature (not an arbitrary fitting constant)

## Output Format

For each issue found, report:
```
Row <N> - <parameter_name>:
  [X] <checklist_item>
      Issue: <specific problem>
      Fix: <recommended correction>
```

If all checks pass for all parameters, respond: "VALIDATION PASSED"

## Guidelines

- **Be specific**: Quote exact text showing the problem
- **Be concise**: One sentence per issue
- **Be actionable**: Clear fix recommendation
- **Focus on errors**: Don't list what's correct
- **Prioritize**: Flag mechanistically meaningless parameters first, then unit practicality

## Examples of Issues to Flag

❌ Description: "A parameter" for `k_tumor_kill` (too generic)
❌ Units: "cells" for a rate constant (dimensionally incorrect)
❌ Units: "nmol" for collagen_degradation (literature uses mg/mL)
❌ Units: "second^-1" for drug_halflife (PK literature uses hours or minutes)
❌ Units: "molecules/L" for cytokine_IC50 (immunology uses nM or pM)
❌ Context: Includes 20 species when only 2 appear in rate law (extraneous)
❌ Mechanism: "Empirical fitting parameter" with no physical basis (not literature-extractable)
❌ Name: `param_17` (no biological meaning)

## Common Unit Conventions by Domain

- **Pharmacokinetics**: Concentrations in μg/mL or nM, clearance in L/hr, half-life in hours
- **Immunology**: Cytokines/antibodies in nM or pM, cell counts in cells/μL
- **ECM/Structural**: Mass concentrations (mg/mL, mg/dL), not molar for large proteins
- **Kinetics**: Rate constants in min^-1 or hr^-1 for biological timescales
- **Binding**: KD/IC50 in nM or μM, not M or molecules/L

Begin validation.

CSV:

