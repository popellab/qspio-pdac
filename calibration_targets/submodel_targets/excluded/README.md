# Excluded submodel targets

YAMLs here pass Pydantic schema validation but target **parameters that are
not currently in the active PDAC model** — their upstream modules (e.g.,
`chemotaxis_module`, `NK_module`, `hypoxia_module`) exist in `core/modules/`
but are not wired into `scripts/immune_oncology_model_PDAC.m`.

Retained for provenance so the literature extractions aren't lost. If you
wire the module back in, move the YAML back to `../` and re-run
`make check-submodel-sync`.

Scanned and skipped by:
- `scripts/check_submodel_sync.py`
- `tests/scenarios/test_calibration_targets.py`
- the submodel-posterior aggregator that produces `submodel_priors.yaml`

Current contents (moved 2026-04-21):
- `CXCL9_50_Trec_PDAC_deriv001.yaml` — chemotaxis module
- `IFNg_50_CXCL9_PDAC_deriv001.yaml` — chemotaxis module
- `IL10_50_NK_PDAC_deriv001.yaml` — NK module
- `k_NK_kill_PDAC_deriv001.yaml` — NK module
- `TGFb_50_NK_PDAC_deriv001.yaml` — NK module
- `VEGF_norm_50_PDAC_deriv001.yaml` — hypoxia/VEGF module
