# External validation data queue

Forward-looking backlog of datasets to validate the model against — held out from
calibration so they test prediction, not fit. See `calibration_targets/heldout_lock.yaml`
for the formal lock and `notes/calibration/model_form_uncertainty.md` for why
out-of-sample prediction is the trust currency here.

## Queued

### Lutz et al. 2014 — GVAX-induced intratumoral lymphoid aggregates (PRIORITY)
*Lutz, Coukos, Jaffee et al., "Immunotherapy converts nonimmunogenic pancreatic
tumors into immunogenic foci of immune regulation," Cancer Immunol Res 2014.*

The foundational neoadjuvant-GVAX PDAC study: vaccination induces tertiary lymphoid
aggregates (TLAs) in tumors that lacked them at baseline, with regulatory structure
inside the aggregates. Directly relevant to the current `feature/tla-compartment`
work — this is the data the TLA compartment should reproduce.

Candidate validation observables to extract (eventually, via the maple pipeline):
- TLA / lymphoid-aggregate formation: fraction of tumors developing aggregates
  post-GVAX (baseline ~0 → post-vaccine majority).
- Intra-aggregate immune composition (CD8, CD4/Th, Treg, B cells, DCs).
- PD-1 / PD-L1 upregulation in aggregates after vaccination (the rationale for adding
  anti-PD-1 — ties to the gvax_nivo arm).
- Aggregate maturation / Treg vs effector balance.

Use: held-out validation of the TLA compartment, NOT calibration. Extract after the
M2 carrying-cap work lands so the model form is stable first.
