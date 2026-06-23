# CD8 treatment fold-change restructure plan

## The problem

Treated non-LA tumor CD8 fold-change (pre → day-21) is the dominant red cluster in
the PPC grid. Observed is ~6.6× for GVAX monotherapy and ~6× for GVAX+nivo; the
model gives ~1.3×. The same root cause drags the whole treated-composition block
(`cd8_fc`, `cd8_pct`, `cd4_pct`, `cd8exh_pct`, `cd8gzmb_fc`) to 3–4σ.

## Root cause (trace-verified)

Traced at the posterior median over the GVAX scenario (`/tmp/gvax_fc_trace`,
evolve-to-diagnosis → day 21). Two things are true at once: the priming arm works,
and the tumor cannot see it.

The priming/circulating chain is healthy. Under GVAX the LN cross-primer (`mcDC1`)
rises 2.65×, activated `aCD8` 6.6×, and the whole circulating effector pool
(`V_C` + `V_P` + `V_LN`) expands 8.86× (39k → 345k cells). GVAX builds a circulating
army exactly as it should.

But the tumor is decoupled from that army, for three compounding reasons.

First, the only treatment-responsive conduit is trafficking, and trafficking is
negligible. The homeostatic door (`q_CD8_T_in`, correctly pinned at its physiological
margination value) carries 0.035 → 0.4 cell/day — about six orders of magnitude below
the seed (2e5/day). The intended high-capacity infiltration route — IFNγ→CXCL9→CXCR3
recruitment in `chemotaxis_module` — is dead: the model's CXCL9 (3e-4 nM) sits ~4000×
below its recruitment EC50 (`CXCL9_50_Trec` = 1 nM, a real Mikucki transwell value),
so `H_CXCL9_Trec ≈ 0.0002` and the recruitment flux is even smaller than the door.
This is the same scale-mismatch pathology already fixed for `CXCL13_50_TLA`.

Second, trafficking is pool-limited regardless of rate. The entire circulating
effector pool (345k at day 21) is still ~48× smaller than the tumor pool (1.65e7).
Trafficking the whole body's effector pool into the tumor adds ~3%. There simply
aren't enough cells in the blood to fold a tumor pool that large.

Third, the tumor builds and maintains itself almost entirely by in-tumor
proliferation (83% of influx), and that proliferation has no treatment term. The
rate `k_CD8_T_pro` is Ki67-anchored to *untreated* PDAC (Blessin, 12%), and the one
treatment-responsive in-tumor amplifier — the IL-2-niche cap boost — was retired
2026-06-22. The retirement rationale was "more help → more divisions → more reservoir
→ more influx → fold," i.e. it assumed the expanded reservoir would traffic into the
tumor. The trace shows that assumption is false: the reservoir grows 9× but the door
can't carry it. So retiring the cap boost removed the only working fold mechanism and
replaced it with one that depends on a coupling that doesn't exist.

A deeper inconsistency sits underneath: `V_T.CD8` is calibrated to *pan-CD8* density
(the `cd8_density` target detects all CD8 regardless of state), while the priming
chain produces only the *antigen-specific* lineage (`n_CD8_clones`). The model treats
the tracked tumor-specific lineage as the whole tumor CD8 pool. And the circulating
pool size is completely unconstrained — there is no blood/circulating-CD8 calibration
target anywhere — so `V_C.CD8 = 265` is whatever falls out of priming minus the shunt,
never checked against data, and likely orders of magnitude too low.

## Hard constraints any fix must respect

1. Baseline budget. The diagnosis-state steady state must still land cd8_density at
   ~62/mm². Any added influx or expansion has to be composed so baseline is preserved,
   not inflated.
2. Cap tension. A 6.6× fold from a ~62/mm² baseline is ~410/mm², which exceeds the
   untreated carrying cap `rho_CD8_max` (~160/mm², Bernard anchor). The treated
   net-growth ceiling must rise under treatment, or the fold is clamped at the
   untreated cap. (This is precisely what the retired IL-2 cap boost did.)
3. Pool limit. Trafficking cannot supply the fold magnitude. The fold has to be local
   net-growth (in-tumor expansion), with trafficking serving as treatment-responsive
   seeding, not as the carrier of the fold.
4. Population mismatch. Reconcile the pan-CD8 tumor target with the antigen-specific
   circulating lineage before a blood target can anchor trafficking flux — or
   explicitly accept `V_C.CD8` as the tumor-specific seed that locally amplifies into
   the pan-CD8 pool.
5. No prior-tuning, keep the door pinned. The homeostatic door stays at its
   physiological value (it is correct; tumor infiltration is supposed to ride the
   inflammation recruitment route, not the margination door). Changes are structural —
   new or revived terms — not σ edits.

## Philosophy: proliferation-dominant fold, trafficking-seeded (recommended)

There are two ways to restore the fold.

Option A, trafficking-dominant, would make recruitment carry the fold. To do that the
recruitment flux would need to rise from ~0.03/day to ~2e5/day, which requires both a
~1000× larger circulating pool and a ~1000× larger `k_CXCR3_rec`. It fights the
pool-limit and the pan-CD8-calibrated tumor pool, and it isn't how the biology works
(blood doesn't hold enough tumor-specific cells to fill a tumor by trafficking alone).
Rejected as too large and biologically forced.

Option B, proliferation-dominant and trafficking-seeded, is recommended. The fold is
local clonal expansion of tumor-specific CD8 under treatment — the well-documented
Ki67+ TIL surge after vaccine/checkpoint — seeded and sustained by a now
treatment-responsive trafficking influx. We restore a treatment-responsive in-tumor
expansion (the role the retired cap boost played), revive recruitment as the
treatment-responsive seed, and anchor the circulating pool. The Ki67 anchor stays as
the untreated baseline; the treatment term is multiplicative and equals 1 at baseline.

## Sequenced plan — trace-gate each phase before the next

### Phase 0 — Anchor the circulating pool (data, run in parallel)

Search for a baseline circulating tumor-specific CD8 number in PDAC — tetramer or flow
from peripheral blood immune monitoring, ideally the GVAX trial itself. It must be the
antigen-specific population, not pan-CD8 (pan-CD8 blood counts are ~1e9 and would be a
category error against `V_C.CD8`). The outcome is either a `V_C` calibration target
that constrains the seed source and forces the population reconciliation, or a
documented decision that `V_C` stays unconstrained and its magnitude is set by SBI
against `cd8_fc`. Do not block the structural work on this.

### Phase 1 — Restore a treatment-responsive in-tumor expansion (the core)

This is where the fold comes from. Add a treatment-responsive multiplier to the
in-tumor CD8 net-growth, equal to 1 at the untreated baseline so the Blessin Ki67
anchor is preserved. Candidate mechanisms, to choose among on cleanliness: a
multiplicative IL-2 (or antigen) Hill on `k_CD8_T_pro` mirroring how division destiny
uses `IL2_niche` in the LN; a revived treatment-responsive `rho_CD8_max` boost; or
reduced in-tumor exhaustion under nivo. Address the cap tension here — the treated
ceiling must allow >160/mm², either via a treatment-responsive cap or a high enough
physical cap that net-growth, not the cap, sets the treated level. Gate: trace GVAX
and GVAX+nivo at the posterior median — does `cd8_fc` move toward 6.6×, and does
baseline cd8_density stay ~62?

### Phase 2 — Revive trafficking as treatment-responsive seeding

Scale-match `CXCL9_50_Trec` down to the model's CXCL9 operating range (~1e-3 nM), the
same move made for `CXCL13_50_TLA`, so `H_CXCL9_Trec` engages and tracks IFNγ-driven
CXCL9. Then replace or supplement the treatment-blind `k_CD8_seed` with the now
treatment-responsive CXCR3 recruitment influx, shrinking the seed as recruitment takes
over the baseline-influx role. This grounds the fold in trafficking biology — the
expanded circulating pool seeds the tumor — even though local proliferation amplifies
it. Depends on Phase 0 for a credible pool size. Gate: trace — baseline influx still
lands cd8_density, recruitment rises under treatment.

### Phase 3 — Rebalance the baseline budget and regenerate priors

Re-verify that baseline cd8_density (~62/mm²) and the over-dispersion fix from the
pro/cap work still hold; adjust the recruitment / seed / proliferation split so the
baseline is net-conserved. Regenerate submodel priors for any anchored parameters
touched. While here, sweep the other CXCR3 recruitment EC50s (Th, NK) for the same
chemokine scale-mismatch. Gate: local prior-PC smoke or trace.

### Phase 4 — Full SBI and PPC validation

Full 10k multi-scenario run. Check the PPC grid: `cd8_fc` for both treated arms toward
observed, baseline cd8_density held, the baseline over-dispersion held, and no new ≥2σ
regressions. Compare against `ppc_grid_2026-06-23` as the pre-restructure baseline.

## Risks

Overshoot is the main one: adding in-tumor expansion and recruitment on top of the
current budget will inflate baseline density unless the changes are composed to
net-conserve it — hence the trace gate between every phase. The GVAX+nivo arm also
leans on the stale `k_reinvig` anchor (derived for the old lumped-pool topology before
Tpex was explicit); that needs revisiting in Phase 1 or 2. And the circulating-pool
data may not exist, in which case Phase 0 leaves `V_C` unconstrained and the seeding
magnitude is set by SBI against `cd8_fc` — workable but weaker.
