# Independent Mechanistic Audit — Prompt for a Fresh Session (Third Pass)

Paste the prompt below into a new session. It deliberately names the paths to
avoid so the new run cannot anchor on either prior audit's conclusions. The goal
is an *independent triangulation* — findings that converge across all three
audits are the high-confidence ones; findings that appear in only one are worth
a closer look (either a genuine miss by the others or a false positive).

There are now **two** prior audits to stay blind to:
- `notes/model/mechanism_audit/` — first audit (`mechanism_audit.tex/pdf`,
  `mechanism_audit_part2.tex/pdf`, `references.bib`).
- `notes/model/mechanism_audit_independent/` — second audit
  (`mechanism_audit_independent.tex/pdf`, `references.bib`).

---

**Independent mechanistic audit of the QSPIO–PDAC model (third independent pass).**

Do a close, code-grounded audit of the mechanisms in this SimBiology model,
focusing on the adaptive/immune and stromal arms: **GVAX vaccine priming,
dendritic cells (cDC1/cDC2), CD8 effector/tumor-killing, macrophages/TAM,
CAFs+ECM, core tumor growth, the tumor carrying capacity, Treg, and Th.** Read
the actual `core/modules/*.m` reaction rates (and
`core/model_compilation/simbio_init.m`, `core/modules/cancer_module.m`, and the
model assembly in `scripts/immune_oncology_model_PDAC.m`), not the prose docs or
CLAUDE.md descriptions.

For each arm, identify mechanisms that are (A) **implemented with a questionable
functional form** (wrong Hill/driver/sign, double-counting, wrong target
compartment), (B) **biologically required but absent**, or (C) **extraneous,
redundant, or not real**. Justify each finding from the primary literature.

**Hard constraint — do this independently:** do NOT open, read, grep, or
reference anything under **either** of these prior-audit directories:
- `notes/model/mechanism_audit/`
- `notes/model/mechanism_audit_independent/`

Both contain prior audits (`*.tex/pdf`, `references.bib`, build artifacts). Do
not look at recent git log/diffs touching those directories either. Form your
own conclusions from the model code alone. If you accidentally see any of those
files, say so explicitly in your write-up.

**Deliverable:** a LaTeX document with a findings list (tagged A/B/C, with
severity and per-finding literature justification) plus a `references.bib` that
you validate entry-by-entry via the `reference-validator` MCP (every DOI must
resolve against Crossref; never fabricate author/title/DOI metadata). Write to a
*new, third* directory: `notes/model/mechanism_audit_independent2/`. Confirm the
LaTeX compiles with zero undefined citations.

Note up front whether this is a static read or whether you ran any
simulation/traces, and whether you audited functional forms only vs. parameter
magnitudes.

---
