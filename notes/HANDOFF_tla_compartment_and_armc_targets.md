# TLA compartment + Arm-C calibration targets — design handoff

Status: ideation. This is the working design note for the two coupled
next-steps items on the roadmap — a simple tertiary-lymphoid-aggregate (TLA)
compartment, and the Arm-C (urelumab) calibration targets that depend on it.
Nothing here is built yet; the point is to settle the design before touching
the model.

## Why these two are coupled, and why the bulk proxy isn't enough

Heumann 2023 (Nat Commun 14:3650, NCT02451982 Arm C) reports the urelumab
effect as a change in **intratumoral CD8+CD137+ T cells measured inside
tertiary lymphoid aggregates** on the resected tumor. The model has no TLA
compartment, and the CD137 mechanism we shipped acts in `V_LN` on division
destiny (`N_aT += N_div_CD137 * H_CD137`, with `H_CD137` a Hill on
`V_LN.aCD137`). That mechanism adds effector *number* during priming and
spreads it over the whole tumor. The 30k fit confirms the consequence: across
all shared d21 observables, urelumab moves the bulk readouts by at most 2.3%,
so `CD137_50` and `N_div_CD137` are unidentified.

The deeper problem is that the mechanism has the wrong *shape*, not just the
wrong magnitude. Reading the Heumann figures carefully:

- General CD8+ density inside the TLA does **not** further increase in Arm C
  versus Arm B (Supplementary Fig 9). The cell *number* is roughly flat.
- What changes is the **activation state**: the CD137+ fraction of within-TLA
  CD8 goes from ~10% (Arm A) to ~0% (Arm B) to ~75% (Arm C) — Fig 5b.
- The cytotoxic fraction (CD8+GZMB+ as % of CD8) is unchanged across arms
  (Fig 5c, ns), but the CD8+CD137+GZMB+ double-positive density rises in Arm C
  (Fig 3d).
- Exhaustion drops where CD137 is high: TLAs with high CD137+ density trend
  toward lower TIGIT+CD8 (Fig 5a, p=0.20).
- A small activated subset (2-4% of cells) appears in the tumor vicinity
  *outside* the TLA only in Arm C, suggesting migration out of the aggregate
  (Fig 5d).
- Counter-regulation: Foxp3+CD4 Tregs are significantly increased in Arm C,
  and both M1- and M2-like TAMs decrease (Supplementary Fig 9).

So the urelumab signal is a localized conversion of resident TLA CD8 into a
CD137+ activated, exhaustion-resistant, partly-migratory state — plus a Treg
counter-response — not a bulk expansion. A division-destiny boost in the lymph
node cannot produce that observable. This is why the bulk proxy was always
going to be a stopgap, and why the TLA compartment is the prerequisite for
ever identifying the CD137 axis.

## What we have to plug into

From the model map (file:line refs in the exploration log, summarized here):

- Compartments are `V_C`, `V_P`, `V_T` (dynamic volume), `V_LN`, and `V_ID`
  (the GVAX intradermal depot). CD8 priming is mass-action in `V_LN`
  (`k_T_activation_per_APC * V_LN.mcDC1 * H_P1 * V_LN.nCD8 * H_CD4_help`,
  `Teff_module.m`), with expansion `2^N_aT` realized as
  `V_LN.aCD8 -> V_LN.CD8`.
- Division destiny `N_aT = N_div_base + N_div_costim*H_CD28_APC +
  N_div_CD137*H_CD137 + N_IL2_CD8*f_IL2_synaptic*V_LN.IL2/(...)`
  (`cytokine_tcell_module.m:158`). `N_aTh` is the CD4 analog.
- Urelumab (`aCD137`) is a four-compartment PK species
  (`V_C/V_P/V_T/V_LN.aCD137`), so a TLA-local Hill can read `V_T.aCD137`
  directly — the drug already reaches the tumor compartment.
- CD8 trafficking into the tumor is gated
  (`q_CD8_T_in * V_T * V_C.CD8 * C_total^2/(C_total^2+K_C2_recruit) *
  (1-H_CXCL12_Texcl) * H_vasc`, `Teff_module.m`); LN egress is
  `q_CD8_LN_out * V_LN.CD8`.
- The Li-2022 calibration mapping rule (in `li2022_immune_extraction_plan.md`)
  is "bulk `V_T` = non-LA areas; LA-specific densities are not extractable
  without a TLA compartment." A TLA compartment retroactively unlocks the
  Li-2022 LA panels (CD137+, EOMES+/PD-1+ in LA, Figs 2A/2D/2G/2P-R) that we
  were forced to skip.
- Prior design thinking exists as Rank 15 in `model_additions_ranked.md` (B
  cells + TLS as a full local-priming bypass, 3-5 species, 10-15 params). That
  is the heavyweight vision; what follows is deliberately lighter.

## TLA design — three tiers, and the one I'd build

**Tier 0, observable-only.** Define an algebraic "within-TLA CD8+CD137+"
readout as a transform of existing state (e.g. `H_CD137` times a primed-CD8
proxy). No new state. Rejected: it can't represent TLA prevalence (the Li/Lutz
binary) and the enrichment is a fitted fudge, not a mechanism. It is just the
bulk proxy with extra steps.

**Tier 1, a tagged intratumoral niche with a CD137+ activation sub-state
(recommended).** Do not add a true compartment with its own volume and
trafficking topology. Instead add a small set of `V_T` sub-pools that
represent the organized aggregate and the activation state inside it. This is
the cheapest structure that produces the actual Heumann observable and the
Li/Lutz prevalence, and it keeps the calibrated A/B model intact because the
new pools are seeded only by GVAX.

Sketch of the state:

- `V_T.TLA` — a scalar niche capacity (cells or arbitrary aggregate mass)
  representing TLA presence/size. Seeded by GVAX priming (mature-DC influx or a
  vaccine-induced CXCL13-like driver), with first-order decay. Above a
  threshold it counts as "TLA present" for the prevalence readout. Forms in
  all GVAX arms (consistent with Heumann measuring TLAs in A, B, and C), so its
  formation is CD137-independent.
- `V_T.CD8_TLA` — resident within-TLA CD8, partitioned from the intratumoral /
  freshly-primed CD8 pool in proportion to the niche size.
- `V_T.CD8_TLA_act` — the CD137+ activated sub-state. This is the Heumann
  observable. Conversion `V_T.CD8_TLA -> V_T.CD8_TLA_act` is gated by a
  TLA-local urelumab Hill `H_CD137_T = V_T.aCD137/(V_T.aCD137 + CD137_50)`,
  with a small baseline so Arm A sits near 10% and Arm B near 0% while Arm C is
  driven to ~75%.
- Egress `V_T.CD8_TLA_act -> V_T.CD8` for the 2-4% that migrate to the vicinity
  (Fig 5d).
- Optional `V_T.Treg_TLA` increasing under `H_CD137_T` for the Arm-C Treg
  counter-response, and optional reduced exhaustion of the activated sub-state
  (TIGIT down). Both are Phase-2 refinements, not needed for the primary
  endpoint.

Observable definitions that map directly to the figures:

- CD137+ fraction of within-TLA CD8 (Fig 5b):
  `CD8_TLA_act / (CD8_TLA + CD8_TLA_act)`.
- CD8+CD137+ density as % of all cells in the TLA ROI (Fig 3b, the stated
  primary endpoint): `CD8_TLA_act / (all cells in the TLA ROI)`.
- CD137+ in vicinity outside TLA (Fig 5d): the egressed activated fraction of
  bulk `V_T.CD8`.
- TLA prevalence (Li 2022 0/19 -> 19/19 by d14; Lutz 2014 33/39 vs 0/54):
  `V_T.TLA` above threshold.

Rough cost: 3-5 new species, ~8-12 new params, one GVAX-gated seeding
reaction, one partition, one urelumab-gated conversion, one egress. No new
compartment volume rule, no trafficking-topology rewrite.

All of this lives in a **new `core/modules/tla_module.m`** that owns both the
urelumab/CD137 mechanism and the TLA pools (right now the CD137 bits are
scattered in `cytokine_tcell_module.m` and `pk_module.m`). Assemble it after
the APC and Teff modules so the `V_T` CD8 pool and the `aCD137` PK species it
reads already exist. Relocating the CD137 division-destiny term out of
`cytokine_tcell_module.m` into this module is part of decision 1 below.

**Tier 2, full intratumoral priming niche (Rank 15).** A real `V_TLA`
compartment that locally recruits naive CD8, primes via local DCs, runs `2^N`
expansion in situ, and egresses to `V_T` — plus B cells and CXCL13-driven
formation. This is the architecturally correct long-term version and the one
that would let TLAs *prime* (a local immunity-cycle bypass). It is overkill for
the Heumann endpoint and risks destabilizing the A/B fit. Defer it; Tier 1 is
forward-compatible with it (the sub-pools become the compartment's residents).

## Central design decisions to settle first

1. **CD137 mechanism (decided: all urelumab effect in the TLA).** The
   `N_div_CD137 * H_CD137` term is removed from `N_aT` and `N_aTh` in
   `cytokine_tcell_module.m:158,161` — urelumab no longer touches LN division
   destiny. Its entire effect becomes the TLA-local activation-state conversion
   `V_T.CD8_TLA -> V_T.CD8_TLA_act` gated by
   `H_CD137_T = V_T.aCD137/(V_T.aCD137 + CD137_50)`. Rationale: the term was
   unidentified and the wrong shape (the data shows flat bulk CD8 number), so a
   clean test is "all the urelumab signal lives in the TLA activation state."
   A priming role can be restored later only if a fit demands it.

   Consequence for the shipped params/targets, to handle at build time:
   - `CD137_50` survives — it now gates the TLA conversion Hill instead of the
     division-destiny Hill. The Leitner EC50 anchor
     (`cd137_division_dose_response`) still applies to it as an affinity.
     `H_CD137` moves from reading `V_LN.aCD137` to `V_T.aCD137`.
   - `N_div_CD137` retires from the model. Its "extra generations at saturating
     CD137" meaning is replaced by two TLA-conversion params: a conversion rate
     and a maximum activated fraction (the ~75% asymptote in Fig 5b, anchored
     directly by Heumann Arm C). Decide whether to delete `N_div_CD137` from
     the prior/XML or keep it inert; the `division_destiny_summation` target
     does not depend on it, so removal is clean.

2. **Niche or tagged sub-pool.** Tier 1 (tagged `V_T` sub-pools) vs Tier 2
   (true compartment). Recommend Tier 1.

3. **What seeds the TLA (decided: CXCL13 organizer node).** GVAX-induced and
   CD137-independent — TLAs are present in all arms; only the activation state
   differs. The biology points to CXCL13 as the nucleating chemokine (recruits
   CXCR5+ B/Tfh cells, builds the follicle), with CCL19/21 organizing the
   T-zone and LTbR/lymphotoxin running the self-amplifying lymphoid-neogenesis
   loop. In this GVAX system the link is concrete: Heumann's Arm A/B primary
   endpoint was IL-17A expression in the vaccine-induced aggregates, and
   IL-17/Th17 is a documented inducer of stromal CXCL13/CCL19 (Rangel-Moreno
   2011). So the chain is GVAX -> recruited mature DCs + Th17/IL-17 -> CXCL13
   -> lymphoid neogenesis. v1: a single CXCL13-like organizer node sourced from
   the GVAX-matured-DC flux (the model routes `V_ID.mAPC -> V_LN.mcDC2`),
   driving niche formation and lymphocyte retention, with a light positive
   feedback (TLA-resident lymphocytes sustain CXCL13). The feed-forward earns
   its one extra term because it makes TLA presence switch-like, which is
   exactly the binary prevalence the data shows (0/19 -> 19/19 by d14; 33/39 vs
   0/54). Sourcing CXCL13 from GVAX DCs also makes TLAs vaccine-specific for
   free (Lutz 0/54 unvaccinated). The IL-17/Th17 layer is the natural
   deepening and ties to the trial's own IL17A-in-TLA endpoint as a built-in
   validation target, but the model has no Th17 subset, so defer it. Cheapest
   v0 fallback: gate seeding directly on `V_LN.mcDC2` with no chemokine —
   defensible (DCs are real T-zone organizers) but loses the switch and the
   CXCL13 handle.

4. **Number vs marker.** Because general TLA CD8 is flat across B/C, the model
   should convert state, not multiply cells. Keep the activated sub-state a
   relabeling of resident CD8, not a proliferation source.

5. **Counter-regulation is Phase 2 (decided).** Treg-up and TAM-down are real
   Arm-C signals (Supplementary Fig 9), but they are deferred — ship the
   CD8+CD137+ endpoint first, add the counter-response once the activation
   mechanism is matched. Do not let them into v1.

## Arm-C calibration targets

Grouped by whether they need the TLA compartment. All are day-21 resection
readouts on the `gvax_nivo_urelumab_neoadjuvant_heumann2023` scenario unless
noted. Sample sizes for the mIHC panels are A=7, B=8, C=8; means are reported
mean ± SEM or SD per figure.

TLA-dependent (unlock with the compartment):

| Target | Source | A / B / C | Notes |
|---|---|---|---|
| CD8+CD137+ % of all cells in TLA (primary endpoint) | Fig 3b | 3.72 / 0.183 / 27.9 | 152.5-fold C vs B; p=0.007 (A-C), 0.003 (B-C) |
| CD137+ as % of within-TLA CD8 | Fig 5b | ~10 / ~0 / ~75 | cleanest activation-fraction readout; dimensionless |
| CD8+CD137+GZMB+ in TLA | Fig 3d | ~0 / ~0 / ~2.5 | double-positive; p=0.004/0.002 |
| CD8+GZMB+ % of CD8 in TLA | Fig 5c | ~10 / ~6.5 / ~8 | ns — an invariance constraint (CD137 doesn't raise cytotoxic fraction) |
| CD8+TIGIT+ in TLA, low vs high CD137 | Fig 5a | 7.2 vs 4.7 | exhaustion-overcome trend (p=0.20) |
| Foxp3+CD4 Treg in TLA | Suppl Fig 9 | up in C | counter-regulation |
| TLA prevalence | Li 2022; Lutz 2014 | 0/19->19/19; 33/39 vs 0/54 | binary presence; the GVAX-induction validation |

Bulk / non-LA (extractable now, also test the current too-cold mechanism):

| Target | Source | A / B / C | Notes |
|---|---|---|---|
| CD8+CD137+ in vicinity outside TLA | Fig 5d | 0 / 0 / 2-4 | the direct Arm-C analog of the current bulk proxy; the model is too cold here |
| M1- and M2-like TAM change | Suppl Fig 9 | down in C | direction targets on V_T.Mac_M1/M2 |

Survival (Track C Stage 2, long-horizon, not day-21):

| Target | Source | A / B / C | Notes |
|---|---|---|---|
| Median DFS (months) | Table 2 | 13.90 / 14.98 / 33.51 | HR C-vs-A 0.55, C-vs-B 0.51 |
| Median OS (months) | Table 2 | 23.59 / 27.01 / 35.55 | HR C-vs-A 0.59, C-vs-B 0.53 |
| CD8+CD137+ > 0.41% in TLA -> DFS | Suppl | HR 0.30 | the biomarker-stratified survival link |

Bonus once the TLA pools exist — the Li-2022 LA panels. The Li-2022 mapping
rule forced us to use only the non-LA areas (= bulk `V_T`) and skip every
LA-specific panel. With `V_T.CD8_TLA` / `V_T.CD8_TLA_act` in place, those
panels become a ready-made validation set for the GVAX +/- nivo arms (no
urelumab): the within-LA CD8 subsets and CD137+ / EOMES+ / PD-1+ densities in
Figs 2A/2D/2G/2P-R. These were extracted from the same trial (NCT02451982) on
the same mIHC platform as the Heumann panels, so they validate the TLA pools
on arms we have already fit, independent of the Arm-C calibration. Worth a
pass through Li 2022 to list the exact LA populations once the pools are built.

The two highest-value day-21 targets are the CD137+ fraction of within-TLA CD8
(Fig 5b — dimensionless, the activation-state observable the new mechanism most
directly produces) and the CD8+CD137+ in the vicinity outside the TLA (Fig 5d
— extractable now and a direct test of whether the relocated mechanism is still
too cold in the bulk). The CD8+GZMB+ invariance (Fig 5c) is a useful negative
control: a correct mechanism converts activation state without inflating the
cytotoxic fraction.

## Submodel anchoring for the new parameters

The module introduces roughly 8-12 new params. Following the same discipline as
the GVAX/intradermal batch, they split three ways and only the first group goes
through submodel-target extraction. Run the Arm-C PRCC first so the extraction
effort lands on params the day-21 endpoint is actually sensitive to.

Literature-anchorable — extract submodel targets where data exists, via
`scripts/staged_extraction.py` (targets.csv with param IDs + search guidance),
same as the reconciliation batch:

- CXCL13 kinetics — degradation/half-life (`k_CXCL13_deg`) and secretion per
  mature DC (`k_CXCL13_sec`). Chemokine half-lives and in vitro DC CXCL13
  production are measurable; CXCL13 is already on the deferred cytokine list
  (`notes/calibration/pdac_cytokine_chemokine_targets.csv`).
- CD137-driven activation kinetics (`k_CD137_act`, the conversion rate) — from
  in vitro 4-1BB agonism T-cell activation timecourses (the Leitner system that
  already anchors `CD137_50` as the EC50).
- TLS persistence/dissolution (`k_TLA_decay`) — TLS turnover/regression
  literature.

Bin-B scale-centers — no extraction; these belong to the parked
`feature/binb-structural-ec50s` framework:

- The within-TLA formation EC50 (`CXCL13_50_TLA`) and the CD8 partition /
  formation-rate scales reference model-internal levels (CXCL13 concentration,
  niche size), so they are scale-centered on a treated-arm trace, not extracted
  — exactly the `X_50 = alpha * S_ref` class, with `S_ref` from the GVAX-arm
  CXCL13 trace.

Pinned directly by the new full-model targets — no submodel needed:

- The maximum activated fraction (~75% asymptote, Fig 5b Arm C) and the
  baseline fraction (~10%, Arm A) are pinned by the Arm-C targets.
- The egress fraction (2-4%, Fig 5d) is pinned by the vicinity target.
- The TLA formation rate + feed-forward gain are pinned by the prevalence /
  timing data (Li 0/19 -> 19/19 by d14; Lutz 33/39 vs 0/54).

Net: a small extraction batch (CXCL13 kinetics, CD137 activation kinetics, TLS
persistence), a couple of Bin-B scale-centers folded into the parked branch, and
everything else carried by the Arm-C / Li / Lutz calibration targets.

## Sequencing when we build this

1. Treatment-scenario PRCC first (already moved to the front of the roadmap) —
   confirm on `gvax_nivo` and Arm C that the CD137 params are bulk-invisible,
   so the relocation is justified by evidence, not assertion.
2. Decide the design calls above (mechanism move, Tier 1, seeding gate).
3. Build the Tier-1 sub-pools in `V_T`; keep them GVAX-seeded so the A/B fit is
   untouched. Trace Arm B vs Arm C at median priors and confirm the CD137+
   fraction separates 10/0/75 before any SBI.
4. Extract in parallel: (a) the full-model Arm-C targets — Fig 5b and Fig 5d
   plus the TLA-prevalence from Li/Lutz (digitize the per-point scatter; small
   n, so wide CIs — soft constraints, honestly); and (b) the small submodel
   batch for the literature-anchorable kinetics (CXCL13 half-life / secretion,
   CD137 activation rate, TLS persistence) via `staged_extraction.py`. Fold the
   within-TLA EC50 scale-centers into the parked Bin-B branch.
5. Re-fit; the CD137 params should now move. The Li-2022 LA panels become a
   bonus validation set.

The trap to avoid: matching the 27.9% within-TLA density by inflating bulk CD8.
The data is explicit that bulk CD8 is flat and the vicinity is only 2-4%, so a
correct fit keeps the bulk cold and puts the signal in the activation state
inside the niche.

## v1 build status (2026-06-12) — runnable, with a known instability to fix

Built on `feature/tla-compartment`: new `core/modules/tla_module.m` (owns the
urelumab/CD137 mechanism + the TLA pools), `N_div_CD137` retired from
`cytokine_tcell_module.m` and `pdac_priors.csv`, `CD137_50` re-tasked to gate the
TLA conversion via `V_T.aCD137`, 13 new TLA params, wired after `gvax_module`.
The `tla_module.m` docstring carries the full reaction network.

Implementation notes worth keeping:
- `TLA` is a **dimensionless parameter with a rate rule** (an abstract niche
  fraction), not a SimBiology species — SimBiology only allows amount/mass/
  concentration species, so a `dimensionless` species fails dimensional analysis.
- Mass balance: the CD8 sub-pools are exact relabels (`CD8 <-> CD8_TLA <->
  CD8_TLA_act`, all `cell` in `V_T`); deaths are the only sinks. But the bulk-CD8
  logistic source self-limits on `V_T.CD8` alone, so a `CD8_T_tot = V_T.CD8 +
  CD8_TLA + CD8_TLA_act` repeatedAssignment now drives the
  carrying-capacity DENOMINATOR (prefactor stays bulk — only bulk divides),
  wrapped in `max(0, …)` so capacity can throttle proliferation to zero but never
  reverse the source into a non-self-limiting sink (a real CVODE-NaN risk).
- Observables: every existing `nucleated_total_T`-denominator target is
  `*_pct_nonLA_*` (non-LA areas), so bulk `V_T.CD8` excluding the niche pools is
  already the correct non-LA observable — do NOT add `CD8_TLA`/`CD8_TLA_act` to
  `nucleated_total_T`. The LA pools feed the *future* LA-specific targets, which
  carry their own TLA-ROI denominator.

Verified at conservative defaults: model `verify()`s, `evolve_to_diagnosis`
works, baseline/non-GVAX is fully inert (`TLA=0`, `H_CD137_T=0`), bulk CD8 stays
flat across arms (no inflation), and the within-TLA CD137+ fraction separates
directionally (Arm A≈B 4.9% < Arm C 14.8%; trace `scripts/trace_urelumab_armC.m`).

## v1.2 — instability RESOLVED + multi-dose question settled (2026-06-12)

The day-7 ignition instability is fixed (commit ca3a86d). Two structural changes
in `tla_module.m`: (1) CXCL13 is now a quasi-steady `repeatedAssignment`
parameter, not a species/ODE — removing the stiff fast chemokine mode that
ignited at the GVAX dose; (2) the `CD8_T_tot` carrying-capacity brake dropped its
`max(0,...)` clamp — the bulk `V_T.CD8` prefactor already self-limits the source,
so the plain `(1 - CD8_T_tot/cap)` is smooth, and the `max()` kink (not the niche)
was what destabilized the solver. Niche-forming defaults applied (`CD137_50=0.3`,
`k_CXCL13_sec=1e-6`). Single-dose Arm C now runs stably: `TLA=0.89`, within-TLA
CD137+ fraction 5.7 / 5.7 / 32% (A/B/C), bulk CD8 flat.

The remaining gap to the 75% asymptote is calibration, not stability — under the
single (decaying) day-7 dose, how high the day-21 fraction climbs is set by the
activation-persistence params (`k_CD137_deact`, `f_act_base`, `k_CD137_act`,
`CD137_50`), with a built-in tension SBI must resolve (lower `k_CD137_deact`
sustains the state but raises the no-urelumab baseline, so `f_act_base` drops too).

Multi-dose question — settled, no production change. A "sustained" schedule
crashes MATLAB, but that is a `sbiosimulate`-only artifact (continuous integration
across dose events at `abstol=1e-9`); the C++ SBI path handles multi-dose fine
(segmented integration, CVODE re-init at each dose boundary — verified clean on
nivolumab `[7,7,3]`, 3 boluses to t=30). The MATLAB-only fix, when needed, is one
notch looser `abstol` (`1e-8`) or `ode15s` — verified accuracy-neutral. It is not
needed for Arm C: the resection immune readout is after a single neoadjuvant
priming dose (provenance: one cycle then resection ~day 14-21), so single-dose
`[7,0,1]` is trial-faithful. Multi-dosing (q28d adjuvant boosters) belongs to the
post-resection MRD/adjuvant line (`feature/post-soc-mrd-baseline`, on hold), where
the C++ multi-dose capability is the relevant asset. Diagnostics preserved:
`scripts/diag_tla_instability.m`, `scripts/diag_basemodel_multidose.m`.
