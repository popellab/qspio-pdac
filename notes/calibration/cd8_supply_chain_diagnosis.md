# CD8 supply-chain diagnosis (why tumor TIL are ~10,000x too low)

Status: **RESOLVED 2026-06-24** (see the resolution section at the bottom). The supply
hole is closed structurally — at submodel medians `cd8_density` went from ~0.005 to
21 cells/mm² (target 61.8, CI 32–118), now recruitment-limited rather than 4 OOM short.
The original diagnosis and prototype below are kept for the reasoning trail, but the
*landed* fix differs from the three-override prototype — read the bottom first.

## The symptom

At the diagnosis (untreated) state the model puts essentially no CD8 in the tumor.
The mIHC density observable `(V_T.CD8 + V_T.CD8_exh)/V_T * (4+7 um) * 1e-6` reads
about 0.005 cells/mm^2 at the posterior-predictive median, against a pooled
literature target of 61.8 cells/mm^2 (CI 32-118). That is roughly four orders of
magnitude low. The same starvation shows up everywhere downstream: the CD8:Treg
ratio is ~0.0002 versus a target near 3.7, and a large fraction of posterior draws
collapse the tumor CD8 to zero.

The whole antigen-specific CD8 cascade is small in every compartment, not just the
tumor. Naive in the draining LN ~213/clone, activated ~130, effector in LN ~320,
blood ~600, periphery ~9e4, tumor ~5e3. They are all low together by a similar
factor, which is the first clue: this is a production/supply problem, not a
redistribution problem. Moving cells between compartments cannot turn a total
antigen-specific pool of ~1e5 into the ~1e8 the tumor needs.

A reminder on units, since it bit me mid-analysis: these are antigen-specific
(per-clone) counts, not bulk CD8. The naive species are initialized as
`nCD8_* / nCD8_div` with `nCD8_div = 1.11e6` (TCR diversity), and activation
multiplies by `n_CD8_clones`. So 213 naive in the LN is the tumor-reactive slice of
the repertoire, not total naive. The IHC target is total CD8, so there is also a
specific-vs-total category question (real tumor CD8 are mostly bystander), but even
granting that, the model is ~2-3 OOM short, so it is a real defect either way.

## What we ruled out

Treg is not the problem. Treg density is ~16 cells/mm^2, right on its target of
13.85 (CI 1.3-155). The "Treg vortex" (Treg ~4000x the CD8) is a consequence of CD8
being too low, not Treg being too high. The Treg-mediated exhaustion term saturates
(`Treg/(CD8+Treg) ~ 0.998`) only because CD8 is starved; at target CD8 that factor
would be ~0.18.

Exhaustion is not double-counted. The basal chronic-antigen route is gated by
`(1-H_PD1_C1)` and the cancer/PD-1 route by `H_PD1_C1`, so they partition one
mechanism rather than stacking it (this was deliberate, per the code comment). The
clearance route is ~0 while the tumor is present. Treg and ECM/stiffness are
genuinely distinct mechanisms. It is additive stacking of distinct drivers, which is
a defensible modeling choice, not a bug.

The tumor door is not the bottleneck either, and this is where I corrected an
embarrassing unit slip. The influx reaction is
`q_CD8_T_in * V_T * V_C.CD8 * (antigen gate) * (1-H_CXCL12_Texcl) * H_vasc`.
`q_CD8_T_in` is declared in 1/(cm^3*min) while the proliferation/death rates are in
1/day. My first flux pass compared a per-minute influx against per-day drains and
concluded influx was 0.33 cells/day and negligible. Converted properly it is ~474
cells/day at a filled draw, which is actually the single largest source term and is
internally consistent with the observed CD8 level (influx/net-drain ~3500 cells,
matching the observed ~5000; the bogus 0.33 would have implied ~2 cells). Per unit
tumor volume `q_CD8_T_in` is even slightly larger than the peripheral entry rate;
the small absolute influx is just the tiny tumor volume getting its volume share.
So the door is doing its job.

The knobs that "work" need unphysical values, which is itself the tell that the
defaults are the problem. `k_T_activation_per_APC = 1e-6 /(day*cell)` is a
hand-calibrated number ("5x from baseline 1e-7") that yields a per-naive activation
rate of only 0.019/day, i.e. a cognate naive cell takes ~53 days to activate in an
antigen-loaded node. Cranking it, or `nCD8_div`, or `k_CD8_pro` either did nothing
(naive initial amounts are baked at build time, so `nCD8_div` overrides are inert)
or saturated (raising `k_CD8_pro` drains the activated pool, so x43 gave x1.35).
`k_CD8_T_pro` is literally tagged PLACEHOLDER in the parameter file.

## The actual diagnosis

The defect is the CD8 supply chain, and it is several individually-plausible terms
compounding multiplicatively, each costing about one order of magnitude:

- Naive feed into the draining lymph nodes is too slow. `V_LN` is 17 lumped
  tumor-draining nodes (~1.1 mL), which is fine, and the naive density there is
  correctly higher than periphery. But activation can only consume the naive
  currently inside those nodes, and they are refilled at `q_nCD8_LN_in = 0.076/day`
  against an efflux of `q_nCD8_LN_out = 1.8/day`. A reactive draining basin should
  pull naive recirculation about as hard as it sheds it, not 24x slower.

- Effectors over-hoard to the periphery. `q_CD8_P_in = 2.436/min` implies a CD8 cell
  leaves the blood in ~25 seconds (about one cardiac pass, i.e. ~100% extravasation
  per circuit). That is unphysically fast, and it happens because the rate is
  derived as `k_mig * rho_adh * gamma_P * V_P` and multiplied by the full 60 L
  peripheral volume. The result is a 146:1 periphery:blood split that starves the
  thin blood pool the tumor draws from.

- In-tumor proliferation is a placeholder below its physical range.
  `k_CD8_T_pro = 0.05/day` sits under realistic TIL Ki67-based proliferation
  (~0.1-0.25/day). With the in-tumor drains (death + exhaustion) around 0.13-0.2/day,
  net in-tumor growth is negative, so the pool cannot climb toward the carrying
  capacity. Worth noting the cap itself, `rho_CD8_max * V_T`, corresponds to a sane
  ~160 cells/mm^2, just above the target upper CI, so the model is designed to fill
  by in-tumor expansion to a fraction of that cap, and it just cannot get there at
  the placeholder rate.

## The prototype fix (overrides only, all defensible values)

Three changes, each to a physical value rather than a fudge:

- `q_nCD8_LN_in = 1.8` (match the LN efflux; reactive draining basin)
- `q_CD8_P_in = 0.1` (about a 10-minute blood residence; ~6:1 periphery:blood)
- `k_CD8_T_pro = 0.15` (Ki67-anchored, replacing the 0.05 placeholder)

Result: tumor CD8 density goes from 0.045 to 39.2 cells/mm^2 (submodel stage) and
24.6 (NPE stage). The submodel value lands inside the target CI (32-118). Treg stays
on target (~16 cells/mm^2) and the CD8:Treg ratio recovers from 0.0002 to ~2.4,
within its CI. So fixing the CD8 supply fixed the ratio from the CD8 side, as the
diagnosis predicted, without touching Treg or exhaustion.

Two caveats. The NPE stage sits lower (24.6, just under the CI) because the joint
posterior was trained on the broken model and its other ~253 medians are
compensating for starved CD8; they fight the three overrides. The fix is to bake the
changes in and re-run SBI, not to tune harder. Also the distribution is now
tumor-dominant (~99% of antigen-specific effectors in the tumor); plausible for
antigen-specific cells enriched at the antigen site, but worth a sanity check once
SBI rebalances. (The S1-vs-S2 density gap is driven by the CD8 count difference, not
volume: S1 has the larger diagnosis volume, 17.3 vs 14.9 mL, which actually shrinks
the gap by ~16%; the count difference of 1.85x is the NPE suppression.)

## To finish tomorrow

1. Make the three fixes real rather than overrides. `k_CD8_T_pro` should get a
   Ki67-anchored submodel target (Blessin-type TIL proliferation) instead of the
   placeholder. The two trafficking rates should be re-derived on a physical basis
   (see below) rather than nudged.

2. Re-run SBI on the fixed model and re-check the stage-2 cascade plus the
   `cd8_density`, `cd8_treg_ratio`, and `treg_density` targets jointly. Expect the
   NPE suppression to relax once the model can actually produce TIL.

3. The bigger job: audit all the T-cell trafficking rates. They set the tone for a
   lot of the model (every compartment's standing pool, and therefore the tumor's
   feed). The structural smell is that the `_in` rates are derived composites
   (`k_mig * rho_adh * gamma * V`) while the `_out` rates are fixed literature
   constants (De Boer 1995, Mandl 2012, Autissier 2010). That asymmetry sets the
   compartment splits by fiat and is what produced both the 25-second blood residence
   and the 24x LN influx/efflux mismatch. Better to re-derive the whole set against
   physical residence times and blood-vs-tissue fractions so the steady-state
   distribution is physical by construction.

   Rates to scrutinize together (CD8 and the CD4/naive analogs share the same forms):
   - `q_CD8_P_in`, `q_nCD8_P_in` (derived, x V_P; too fast)
   - `q_CD8_P_out`, `q_nCD8_P_out` (fixed: De Boer 24/day, Autissier 5.1/day)
   - `q_nCD8_LN_in` (too slow), `q_nCD8_LN_out` (Mandl 1.8/day)
   - `q_CD8_LN_out` (De Boer 24/day)
   - `q_CD8_T_in`, `q_nCD8_T_in` (derived, x gamma_T; OK per-volume but check)
   - the shared factors `k_CD8_mig`, `k_nT_mig`, `rho_adh`, `gamma_T`, `gamma_P`

The override scaffolding for re-testing any of this is in
`scripts/cascade_stage_compare.m` (OVERRIDES block at the top; prints and stamps the
active tweaks on every figure) plus the baseline CD8 pool table it prints at the end.

## 2026-06-24 — RESOLVED (the landed fix, which differs from the prototype)

The prototype above (three overrides: bump `q_nCD8_LN_in`, drop `q_CD8_P_in`, raise
`k_CD8_T_pro`) was largely wrong on the levers. The real cause was **production**, not
trafficking or in-tumor proliferation (in-tumor proliferation is off the table — Blessin
Ki67 caps `k_CD8_T_pro` ~0.08, physical ceiling). The fix came in two passes.

**Pass 1 (prior session, commit 7c0366d) — the production fix.** The LN priming rate
`k_T_activation_per_APC` was stuck at its `1e-6` placeholder because the Bousso2003
submodel target wasn't binding (its forward model returned a [0,1] *fraction*, which the
inference fit Normal and swamped with additive translation sigma). Reformulated to a
direct positive-rate observable (inverts `k = -ln(1-f)/(N_DC·t)`) so it binds in
log-space; re-centered to Bousso `3.2e-4`. Per-naive priming went 0.014 → 4.3/day, and
the whole antigen-specific reservoir grew ~100×.

**Pass 2 (this session) — let the tumor fill from that reservoir.** Three coordinated
changes, all to physical values, plus a trace-check:

1. **Peripheral residence realism.** `q_CD8_P_in` (and the CD4-lineage twin) were derived
   as `k_mig·rho_adh·gamma_P·V_P` = 2.436/min — a 25-second blood residence, 146:1
   periphery:blood, because the composite was multiplied by the full 60 L V_P (the tumor
   door `q_CD8_T_in` correctly omits V_P). Un-derived and re-anchored on a steady-state
   balance `q_P_in = q_P_out(24/day)·R`, R≈15 → **0.25/min**, free SBI params. Submodel
   targets `q_CD8_P_in` / `q_Treg_P_in` from **Ganusov & Auerbach 2014** per-organ
   entry/exit rates (periphery:blood R≈20 → q_P_in 0.34/min, 3-min residence; the paper's
   literal 26-sec "blood residence" was *not* used — it lumps lung/liver vascular
   margination). **Gotcha:** `q_CD4_P_in` is *not* a SimBiology parameter — it only seeds
   `q_Treg_P_in` (`Treg_module.m:81`), which both the Th and Treg peripheral-entry
   reactions use. So the CD4 twin target/prior is on `q_Treg_P_in`, not `q_CD4_P_in`.

2. **CXCR3 recruitment revived.** All three CXCR3 rates sat at a uniform `1e-4`
   placeholder, which was inert by different amounts: `k_CXCR3_rec` was 835× below the
   CD8 door (a per-minute/per-day unit slip — the note compared `1e-4` 1/(mL·day) against
   `q_CD8_T_in`'s per-*minute* 5.8e-5, but the door is 0.0835/(mL·day)); `k_CXCR3_NK_rec`
   was ~4.5e8× below its null-source baseline `k_NK_rec`=4.5e4. Re-centered to baseline
   parity (`k_CXCR3_rec`/`Th` → 0.1, `k_CXCR3_NK_rec` → 4.5e4) and **tightened priors to
   σ1.0** (bounds each to ~baseline/7…7×, a physiological transmigration-enhancement
   range, so SBI can use CXCR3 as the density lever but can't run it to 55× to brute-force
   the target). Mikucki CXCR3-route-fraction extraction parked as "only if SBI shows a
   residual gap."

3. **CXCL9 concentration scale.** Production `k_CXCL9_sec` was a `1e-12` placeholder
   ~1000× below a real per-cell secretion, so bulk `V_T.CXCL9` lived at ~pM. The priors
   CSV had hacked the recruitment EC50 `CXCL9_50_Trec` down to `0.0003` nM (absurd) to
   make CXCR3 fire against that pM bulk, while `parameters_PDAC.m` kept the biochemical
   `1.0` nM. **Key insight (the well-mixed/gradient problem):** CXCR3 reads a near-vessel,
   GAG-presented chemokine gradient, *not* the well-mixed bulk — so inflating bulk to hit
   a soluble transwell EC50 is the wrong fix, and a transwell EC50 applied to bulk is the
   very mismatch the 0.0003 hack papered over. Resolution: anchor production
   (`k_CXCL9_sec` submodel target, **Antonelli 2010**, IFNγ-saturated thyrocyte secretion
   → 1.43e-9, ~1400× up), and make `CXCL9_50_Trec` an **effective bulk-referenced EC50**
   (free SBI, 1.0 nM, σ2.0 — it absorbs the unmeasured bulk→local enrichment; *not* a
   submodel target; Bin-B scale-center).

**Trace-check at submodel medians (refreshed binary, no joint fit yet):**
- periphery:blood = 1.92e7 / 1.15e6 = **16.7:1** (target R≈15) — realism fix landed.
- cold-baseline bulk CXCL9 = **0.37 nM** → `H_CXCL9_Trec = 0.27` (responsive, not
  saturated) — EC50≈1 nM is well-placed; it ramps as IFNγ rises under treatment.
- `cd8_density` ~ **21 cells/mm²** (from 0.005; target 61.8, CI 32–118), **below the
  `rho_CD8_max` cap → recruitment-limited**. The bounded CXCR3 lever (≤7× door) plus
  q_P_in tuning has the headroom to close the remaining ~3× in SBI without anything
  unphysical. `treg_density` ~24/mm² (in CI); CD8:Treg 0.87 (recovers from the CD8 side).
- Watch in SBI: `V_T.Th` ~1.0e8 runs high (not a target, but feeds CD4 help into CD8
  priming).

**Loose end:** `q_P_out`=24/day is mis-cited in `parameters_PDAC.m` to De Boer & Perelson
1995 (PMID 7475092) — that PMID is a *proliferation* paper, not trafficking. Value carried
as a conditioning constant; the citation needs a separate fix.

**Next:** regen_submodel_priors (`--invalidate q_CD8_P_in q_Treg_P_in k_CXCL9_sec`) +
refresh-cpp + parity are done; trace done. Fresh SBI is the next step.
