# In-tumor CD8 birth/death/migration — quick realism read

2026-06-22. Read of the in-tumor CD8 block in `Teff_module.m` (lines ~235–417) while
setting up the route-2 Th fix. Short version.

## The terms

**Sources:** logistic local proliferation, a constant seed, the trafficking door, and
Tpex reflux. **Losses:** four exhaustion routes (chronic-antigen, Treg, cancer/PD-1, ECM
stiffness — all funnel into the Tpex reservoir), plus a post-eradication clearance
funnel; then Tpex → terminal → death.

## What's solid

- The exhaustion machinery is the strong part — four mechanistically distinct routes into
  a progenitor-exhausted (Tpex) reservoir that differentiates and refluxes, with real
  anchors (Miller/Siddiqui/Jansen 2019). Modern, careful dysfunction biology.
- The door's *form* is the standard QSP-IO physical derivation
  (`q_CD8_T_in = k_CD8_mig · rho_adh · gamma_T`), gated by CXCL12 exclusion and vascular
  access — all real PDAC exclusion mechanisms.

## What's a modeling convenience, not biology

1. **No plain death of live CD8 in the tumor.** It was deliberately removed (2026-06-18)
   and folded into `k_CD8_T_pro` as a "net renewal" rate, so a live CD8's only exits are
   the exhaustion routes. Real TIL die by ordinary apoptosis too. More importantly, this
   is what creates the autocatalytic-renewal structure — the *same* bistability we're
   fixing for Th. CD8 only escaped it via the seed + cap-trim band-aids.

2. **The seed is an influx stand-in — effectively double-counting the door.** Seed and
   door are both cancer-gated inflows for the same biological thing (baseline homing to
   the tumor). The seed exists only because the door is numerically dead: the door
   delivers ~0.2 cells/day, the seed ~1e5/day. So in practice the seed *is* the influx,
   under another name.

3. **Where the seed value comes from:** nowhere literature-y. `k_CD8_seed = 1e4
   cell/(mL·day)`, `derivedFrom = {}` — a free placeholder tuned in a toy to land the cold
   floor at ~3 cells/mm², left as an SBI knob. Not a measured rate.

4. **The door is one-way** (no tumor→blood efflux). With no plain death either, the tumor
   is a near-perfect sink — which is why local growth dominates and the pool is cap-set.

## The question this exposes

Is the door dead because PDAC genuinely *is* that excluded (plausible — CXCL12,
hypovascularity, desmoplasia are real), or because the `k_CD8_mig · rho_adh · gamma_T`
derivation is mis-scaled? Not yet checked. If the door could actually deliver, the seed
becomes redundant.

## Implication for the Th route-2 fix

The Th pool has the identical structure (`k_CD4_death` also removed from the in-tumor
balance, leaving net autocatalytic renewal + a seed). So route 2 (retire the dead Hill,
bound the cap, firm the seed) just replicates the CD8 band-aid for Th — it works, CD8
proves it, and it unblocks cd4_pct. The *more biological* fix is route 1 (real influx via
a fixed door + explicit in-tumor death + demoted sub-critical renewal), which would let
us delete the seed hack on both lineages — but it's bigger surgery and hinges on whether
the door can be made to deliver.

**Plan:** build route 2 for Th now; pick up "is the trafficking door mis-scaled, and can
it replace the seed?" as the next structural question.
