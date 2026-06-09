# PDAC model: next steps and platform roadmap

Notes from the 2026-06-09 lab-meeting prep. Captures where the model stands and the
work ahead, in rough dependency order. The current calibration is a finished,
self-contained piece; everything below is follow-on.

## Where things stand

The neoadjuvant GVAX +/- nivolumab model is calibrated and in good shape. The
structural defects found this spring are fixed (growth-rate/carrying-capacity floor,
the IL-2 niche correction, the cytokine-source and TGF-beta gate work, and the
checkpoint and trafficking additions), inference runs through the two-stage
submodel-prior plus NPE pipeline, and the production fit (`figures/sbi_fsyn_30k_maf`,
30k draws, small MAF) covers all 61 targets once measurement error is folded in. This
is paper #1 and it does not depend on any of the work below.

## Track A: finish and validate the current model

Near-term, before any model extension:

- Internal hold-out: drop a subset of calibration targets, refit on the rest, and
  predict the held-out ones. Shows the fit captures structure rather than memorizing
  points.
- Independent cohort: Lutz 2014 (Cancer Immunol Res). It is currently only a
  qualitative citation in the provenance, so its quantitative readouts are already
  held out. Extract them as validation targets, starting with the tertiary lymphoid
  aggregate prevalence (33/39 vaccinated vs 0/54 unvaccinated) and the CD8/Treg
  densities. Optionally scrub the three secondary-citation mentions in the cd8_fc and
  tumor_fold targets so "never fit" is literally true.
- Public single-cell: cross-check immune composition against Peng 2019 and Steele 2020.
- Clinical predictive uncertainty: the OBED / `run_ppc_clinical` machinery is already
  in place; run it on the promoted posterior.
- Write up.

## Track B: virtual populations via hierarchical SBI

The goal is proper virtual-patient generation: instead of one posterior over a single
representative patient, infer the population-level mean and between-patient spread,
then sample virtual patients from that population. `workflows/hierarchical_sbi_workflow.py`
is the starting point (it infers a population mu and omega), but it will need a fair
amount of work to be production-grade for this model. The parameter set, the observable
mapping, and the prior structure have all moved since it was last exercised, so budget
real time here. This is a calibration extension with a different inference target, not
a config change.

## Track C: build out the full Heumann platform trial

The model today represents only a thin slice of NCT02451982: a single neoadjuvant
priming cycle (cyclophosphamide on day 1, GVAX on day 2, with or without nivolumab)
read out at the day-21 resection snapshot, for arms A and B. The actual platform trial
is a neoadjuvant -> resection -> adjuvant architecture spanning about a year, with a
third arm and a long-horizon survival endpoint. Because the hard infrastructure already
exists (the mechanistic model, the SBI pipeline, the long-horizon engine that already
runs to 1095 days, the MATLAB-to-C++ codegen), this is additive and can be staged.

Stage 1, small and high-value: add urelumab (the CD137 agonist) and arm C at the
existing day-21 endpoint. The exhaustion machinery it acts on is already present from
the anti-PD-1 reinvigoration work. Validates directly against Heumann's published
primary endpoint, the intratumoral CD8+CD137+ density in tertiary lymphoid aggregates
(3.72%, 0.18%, 27.9% across arms A/B/C).

Stage 2, medium: add the surgical resection event and the adjuvant vaccine cycles, then
run the existing long-horizon engine to predict per-arm disease-free and overall
survival (median DFS 13.9/15.0/33.5 months; OS 23.6/27.0/35.6 months). The genuinely new
pieces are the resection event (debulk the tumor at resection time and perturb the
immune compartments) and a recurrence threshold that maps residual-disease regrowth to
DFS/OS.

Stage 3, heaviest, last: standard-of-care adjuvant chemotherapy, which in the trial was
not one regimen but several (mFOLFIRINOX, gemcitabine+capecitabine,
gemcitabine+nab-paclitaxel, gemcitabine alone, distributed differently by arm), plus
optional chemoradiation. This is the largest new chunk because it means cytotoxic-chemo
pharmacology for several agents, but cytotoxic PD is standard QSP territory and not new
biology.

Throughout, tertiary lymphoid aggregates are the natural mechanism to add as the GVAX
priming niche, and Lutz 2014 is both the founding TLA dataset and the validation cohort
for it.

## Track D: model freeze and a large reference posterior

Once the model is structurally final for whatever scope we are committing to (at minimum
the current model plus the virtual-population work), freeze it: bump the model version,
lock the prior and structure, and run a large simulation campaign on the order of 100k
draws or more. Train and promote the resulting posterior as the canonical reference.
Everything downstream (clinical predictive uncertainty, virtual-patient cohorts, scenario
predictions, sensitivity analyses) then runs against that single promoted reference
posterior rather than ad hoc smaller runs.

The sequencing point that matters: the freeze should come after the structural work we
intend to include, not before. Adding a platform mechanism after the freeze invalidates
the frozen posterior and forces a re-run of the 100k campaign. So the open decision is
whether the big freeze happens on the current-plus-VP model (paper #1 plus virtual
populations), with the platform build as a later, separately-frozen expansion, or whether
we wait and freeze once after some of the platform stages land. The cheaper path is
almost certainly to freeze the current-plus-VP model first, get the reference posterior
and the downstream results, and treat the platform as its own later cycle with its own
freeze.

## Rough dependency order

1. Track A validation and write-up. Can proceed now; gates nothing.
2. Track B virtual-population hierarchical SBI. Calibration extension.
3. Track D freeze and the 100k reference posterior, once B is done.
4. Track C platform stages, as a later expansion. Each stage would eventually want its
   own re-freeze.
