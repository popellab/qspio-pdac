# Scale-centering Bin B priors from a trace (design parked 2026-06-11)

Parked idea from the EC50-anchoring discussion. Not blocking submodel anchoring;
this is a robustness refinement to pick up later.

## The problem it solves

Many of the model's `*_50` / `K_*` half-max parameters fall into two populations:

- **Bin A — true biochemical affinities** (cytokine/receptor EC50s in nM/pM, surface
  complex densities). The gated species is externally measurable and the half-max is a
  real affinity. Keep absolute, anchor to the measured value, send to extraction.
- **Bin B — scale-centering of a model-internal aggregate** (a cell count, a cell²
  product, a killing flux, an internal antigen pool). No external EC50 exists; the value
  is only meaningful relative to the model's own operating range. Examples: `Th_50_help`
  (LN helper count), `p1_II_50` / `P1_50_apCAF` / `EC50_P1_mature` (antigen pools),
  `HMGB1_50` / `HMGB1_50_ID` (killing/clearance flux, units cell/day), `K_C_exh`,
  `K_C2_recruit`, `CD8_50_Tcap`, `K_apCAF_Treg`, `K_stiff_niche`, `K_nT_pro`,
  `K_APC_mig`, `K_APC_ID`.

There is also Bin C (already ratio-relative: `K_NK_C`, `K_M1_phago`, `PD1_PDL2_50`,
`K_T_Treg` — leave alone) and Bin D (biophysical thresholds on `stiffness`/`phi_collagen`:
`E_50_Texh`, `E_50_fib`, `phi_cross_50` — these can be promoted to Bin A and properly
anchored once the gated quantity is calibrated to absolute units like kPa).

Bin B params get manually re-centered on a trace ("`Th_50_help = 1500`, centered on the
2026-06-04 trace"), and that snapshot rots whenever upstream recalibration moves the
operating point.

## Anchorability split

Write a Bin B Hill as `H = floor + (1-floor)*S/(S + X_50)`:

- The **fraction / asymptote** (`floor`, `Emax`, e.g. `f_help_indep`) is scale-free, so it
  maps to a parameter through a forward model that never references the operating point.
  It *is* submodel-anchorable. Proven exemplar: `f_help_indep` is already anchored
  (`f_help_indep_PDAC_deriv001.yaml`, target_id `f_help_indep_lei2023`, promoted 2026-06-08)
  via Lei2023 Fig 2d with exactly this forward model —
  `f_help_indep = (CD8 cross-priming, no help) / (CD8 cross-priming, full help)`. So the
  fraction-anchoring pattern is not hypothetical; it's done for the CD4-help mechanism.
- The **location** (`X_50`, or `alpha = X_50/S_ref`) references a model-internal scale and
  cannot be submodel-anchored — that is the definition of Bin B, not a gap to fix. It is
  pinned either by a downstream fold-change calibration target through the full SBI, or by
  a structural regime choice when the param is PRCC-inert.

## Reparameterization

`X_50 = alpha * S_ref`, with `S_ref` a fixed reference level of the gating species from a
trace, and `alpha` dimensionless (~O(1)) encoding the regime:

- Homeostatic species exist at diagnosis → trace `evolve_to_diagnosis`; `S_ref` = baseline,
  center *at or just above* it (`alpha >= 1`) so the mechanism is poised to respond to the
  change it is meant to resolve. Baseline is the floor of the dynamic range, not the center.
- Treatment-induced species are zero at diagnosis (GVAX depot machinery: `HMGB1_50_ID`,
  `K_APC_mig`, `K_APC_ID`, `EC50_P1_mature`) → `S_ref` must come from the **treated** arm
  (GVAX / GVAX+nivo), not baseline.

Sigma brackets the dynamic range the species traverses (diagnosis → treated, ± ~1 order),
not baseline alone, so all three regimes (sub-saturating / responsive / floor-pinned) stay
reachable and SBI can move it.

## Proposed automation (the parked piece)

Make scale-centering a derived step keyed off the current fit, so it stops rotting. Keep it
*chained after* `regen_submodel_priors.py`, not inside it — regen is pure JAX submodel
inference with no simulator dependency, and a trace needs the compiled `qsp_sim` + scenario
configs. New stage `scale_center_priors.py`:

1. Read the freshly composed submodel posteriors.
2. Trace the gating species across the **posterior overlay** (not just medians) on the
   reference arm named per param.
3. Derive the Bin B prior: `median(X_50) = alpha * geomean(S_ref)`,
   `sigma(X_50) = sd(log S_ref over the overlay)` combined with an alpha-regime uncertainty.
   Using the overlay spread means the scale-centering prior widens when upstream anchors are
   loose and tightens as they are pinned — self-consistent, no double-use of data (the
   overlay is in-vitro-anchored; full-model cal targets only enter later in SBI).
4. Per param, either pin (freeze, drop from the SBI dimension — for PRCC-inert aggregates)
   or set-prior (keep in SBI — for observable-sensitive ones like `Th_50_help`).

Config block, sibling to `submodel_config.yaml`, is the single source of truth:

```yaml
scale_centered:
  Th_50_help:  {species: V_LN.Th, arm: baseline, alpha: 1.2, alpha_sigma: 0.5, mode: prior}
  HMGB1_50_ID: {species: <GVAX clearance flux>, arm: gvax_neoadjuvant, alpha: 1.0, alpha_sigma: 0.6, mode: pin}
  K_C_exh:     {species: C_total, arm: baseline, alpha: 1.0, alpha_sigma: 0.7, mode: pin}
```

Give each Bin B param a content fingerprint = hash of `{alpha config + the anchored params
that drive S_ref}` so it auto-re-derives when an upstream anchor changes — slots into the
existing submodel-priors freshness fingerprinting.

### Gotchas

- Circularity: `X_50` feeds `S_ref` only if the gated mechanism loops back to its own gating
  species. Usually weak (species is upstream of the mechanism); treatment-induced ones have
  zero circularity. Do one pass + a convergence check (re-trace with new `X_50`, confirm
  small ΔS_ref); iterate only if strongly self-coupled.
- Ordering: this sets the *prior* at the submodel operating point. If the full posterior
  later moves the operating point, re-trace and re-pin once post-SBI — refinement loop, not
  required for a first pass.

### Sequencing when we pick this up

Validate the recipe by hand on two templates first — `Th_50_help` (baseline) and
`HMGB1_50_ID` (GVAX arm): run the trace, compute `S_ref` + overlay spread, confirm the
derived median/sigma match the operating range and the one-pass fixed point is benign.
*Then* build `scale_center_priors.py`. Do not automate before the trace numbers are checked.

## Relationship to the current extraction queue

Pulled from `reconciliation_targets.csv` as Bin B location params (scale-center, do not
extract): `Th_50_help`, `K_APC_mig`, `p1_II_50`, `HMGB1_50_ID`. All four are the same
surface-count / internal-pool / occupancy / flux scale-translation class; the plan reviewer
independently deferred `Th_50_help` ("read the V_LN.Th operating range") and `K_APC_mig`
("structural capacity"), and `p1_II_50`'s own CSV note already self-tagged it "PRIMARILY A
SCALE-CENTERING parameter (like Th_50_help)" (gates internalized `V_e.P1`, but the data
measures surface pMHC-II counts). Their fraction partners are the right submodel targets
instead — `f_help_indep` (Lei2023) is the already-promoted proof.

**`HMGB1_50_ID` confirmed Bin B / accept-the-miss (2026-06-11).** Its extraction came back
loose exactly as anticipated. The data is an HMGB1 *concentration* EC50 (Zhu) + per-cell
release (Fucikova); the param is a dying-cell *flux* (cell/day). The concentration→flux
bridge needs the depot volume + HMGB1 clearance + per-dying-cell release, all unmeasured.
Trace: the literature route derives ~1e5 cell/day, **40–400× below** the operating death
flux the model needs (~1e7 at peak GVAX dose; H_HMGB1_ID = flux/(flux+HMGB1_50_ID)). A 1e5
value pins H_HMGB1_ID ≈ 0.998 → depot DC maturation constitutively ON, defeating the
DAMP-licensing design (the same failure the tumor-side V4 re-center fixed). `parameters_PDAC.m:747`
already DEFERS this literature route and anchors HMGB1_50_ID to the operating flux. So it is
scale-centered, not extracted: `S_ref` = GVAX-arm depot clearance flux
(`k_GVAX_clearance·V_ID.GVAX_cells`, treated arm), `alpha ≈ 1` (poised at the operating
flux), `mode: pin`. CSV prior already centers it there (median 1e7, σ=1.0). The
`work/staged_extraction/HMGB1_50_ID/` literature target is set aside (not promoted).

Left in the queue with documented caveats (Bin-B-adjacent but proceeding as
order-of-magnitude anchors): `EC50_P1_mature` (soluble-Ag EC50 → model antigen pool, "dose
range extremely high"). Revisit for the scale-centering path if its extraction comes back loose.

Not blocking the current extraction run.
