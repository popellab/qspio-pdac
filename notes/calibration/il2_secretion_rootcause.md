# IL-2 secretion dropped 6 orders of magnitude — root cause of the starved T-cell factory

> **⚠️ CONCLUSION OVERTURNED (2026-06-22, same day).** The headline "6-OOM error /
> restore TNBC" verdict below is **WRONG** and must not be acted on. On checking the
> submodel targets before reverting: `k_IL2_sec` = 1e-11 is the *data-anchored* value
> (Tkach2014 single-cell, ~7.5 molecules/s ≈ 1e-11 nmol/cell/hr); TNBC's 3e-5 is the
> un-anchored one. `k_IL2_cons` (5e-11), `f_IL2_synaptic` (3000, niche geometry), and
> `k_vas_Csec` (0.1, PDAC cell lines) are likewise submodel-anchored, as are the death
> rates. The audit's fatal flaw: it compared **MATLAB base defaults** on both sides, but
> for submodel-anchored params the SBI prior is shadowed by the submodel posterior — so
> the divergence from TNBC is *intended re-anchoring to extracted data*, not drift. The
> starved factory is **structural** (clone bookkeeping / trafficking / LN IL-2 mass
> balance), not a parameter bug. The audit *table* below is still a useful divergence
> map; only its drift interpretation is retracted. Authoritative correction:
> memory `project_il2_rates_data_anchored` and the Gate-1 lesson in
> `feedback_literature_anchor_not_observable_fit`. Only `k_CD4_death`, `k_MDSC_death`,
> `k_vas_Msec`, `alpha_IL2_cap` are genuinely un-anchored (no submodel target).

2026-06-22. Found while asking why our in-tumor CD8 is locally-grown rather than
LN/blood-supplied, and why the LN "factory" output is ~200–1000× too small.

## The finding

`k_IL2_sec` (IL-2 secretion per activated T cell):

| model | value | units | citation |
|---|---|---|---|
| canonical QSP-IO (Hanwen Wang TNBC, `popellab/QSPIO-TNBC` `parameters_TNBC.m:210`) | **3.0e-5** | nmol/cell/hour | Han 2012 / Thurley 2015 / Liu 2001 |
| ours (`parameters_PDAC.m`) | **1e-11** | nmol/cell/hour | Han 2012 / Thurley 2015 / Liu 2001 (identical) |

**Same units, same citation, 3,000,000× lower.** This is the root cause, not a
biological choice.

## Consequence (the whole saga downstream)

- LN IL-2 collapses → the IL-2-driven term of the division-destiny count
  (`N_aT = N0 + N_costim·H_CD28 + N_IL2_CD8·IL2/(IL2_50+IL2)`, worth up to 11 of 16
  divisions) never saturates → realized `N_aT` ~7 instead of ~15 (traced at gvax_nivo d21).
- Clonal burst 2^7 (~130×) instead of 2^15 (~30,000×) → factory ~6,000 cells/day.
- → starved circulating pool (blood ~180 tumor-specific CD8 vs realistic 1e5–1e7),
  inverted blood/tumor distribution (tumor ~3e8, all locally grown), and the long
  cd8_fc / "GVAX has no leverage on CD8 expansion" saga.

## Timeline / why it happened

- **Inherited (TNBC lineage):** `k_IL2_sec`=3e-5, `k_IL2_cons`=6e-6, IL-2 Hill on bulk
  `V_LN.IL2` directly, **no `f_IL2_synaptic`**. IL-2 worked; divisions reached ~10–12.
- **2026-04-09, PPC-fix pass** (branch `fix/submodel-inference-issues`,
  `ppc_fix_status.md`, ~commit fb4cdb6): batch "Prior scale corrections" to lift PPC
  coverage 65%→80%. Two IL-2 params dropped together by ~1e6:
  - `k_IL2_cons` 6e-6→5e-11 — *defensible* rationale (Lotze1985 conflated systemic renal
    clearance with per-cell receptor-mediated uptake).
  - `k_IL2_sec` 3e-5→1e-11 — **flawed** rationale ("consistent with other secretion rates
    converted to per-hour"), but 3e-5 was *already* per-hour. Swept down on autopilot to
    stay "consistent" with the lowered consumption.
  - `k_IL2_deg` KEPT at ~0.09/min. The original TNBC IL-2 balance was
    **consumption-dominated**, so dropping sec+cons together would have ~preserved the
    IL-2 level. But cutting `k_IL2_cons` 1e5× while keeping `k_IL2_deg` flipped the balance
    to **degradation-dominated**, where IL2 ∝ secretion — so the 3e6× secretion cut tanked
    LN IL-2 and was not compensated.
- **Later, commit 16b1239** ("IL-2 synaptic correction: revive dead division-destiny
  channel (cd8_fc)"): the channel was by then *dead*; `f_IL2_synaptic`=3000 was added as a
  band-aid. It claws back 3,000× of the 3,000,000× → still ~1,000× short. Then v29
  (74cf69e) stacked the IL-2-niche CD8 cap (`alpha_IL2_cap`) on top.

So the f_IL2_synaptic machinery and the v29 IL-2 cap are downstream band-aids for a
6-OOM secretion-rate error introduced in April.

## The fix (proposed, not yet built)

Restore the IL-2 balance to the TNBC reference (the proven-working one):
`k_IL2_sec`→3e-5, reconcile `k_IL2_cons` (TNBC 6e-6) and `k_IL2_deg` (TNBC 0.2/min) so
the system is consumption-dominated again. Then re-check whether `f_IL2_synaptic` and the
v29 `alpha_IL2_cap` are still needed — they likely become unnecessary. Gate-heavy:
refresh-cpp + parity + MODEL_VERSION bump + fresh SBI + re-score Wasserstein.

NOTE this is the **factory/blood-realism + cd8_fc** thread. It is SEPARATE from the
cd4_pct in-tumor over-dispersion (cap-set, local) — see
`cd4_pct_bistability_formulation.md`. Restoring IL-2 will change the treated CD8 fold
response, so re-evaluate cd8_fc after.

## Broader risk: this audit moved ≥3 params OFF their TNBC-canonical values

The same April "Prior scale corrections" pass (chasing PPC coverage) diverged from the
canonical TNBC values on:
- `k_IL2_sec` 3e-5→1e-11 (**bad**, broke divisions).
- `k_IL2_cons` 6e-6→5e-11 (debatable; partner to the break).
- `IFNg_50` 2.9→1000 pM (TNBC=2.9; moved up to a literature range — check units/defensibility).

**Recommended follow-up: a systematic ours-vs-TNBC parameter divergence audit** — diff all
shared params between `parameters_PDAC.m` and `popellab/QSPIO-TNBC parameters_TNBC.m`,
flag large divergences, especially those carrying identical citations (the tell that a
value drifted without a real re-anchor). The April PPC-coverage pass is the prime suspect
window.

## Audit results (2026-06-22) — ran the ours-vs-TNBC diff

263 shared params. Same-citation, >10× divergences (highest suspicion), sorted by |log10|:

| param | ours/TNBC | ours | TNBC | read |
|---|---|---|---|---|
| `k_IL2_sec` | 1e-6.5 | 1e-11 | 3e-5 | **confirmed bad** (this note) |
| `k_IL2_cons` | 1e-5 | 5e-11 | 6e-6 | partner to the IL-2 break |
| `k_vas_Msec` | 1e+3.5 | 0.05 | 1.7e-5 | VEGF sec (macrophage) ~3000× higher — review |
| `k_vas_Csec` | 1e+3 | 0.1 | 1.1e-4 | VEGF sec (cancer) ~1000× higher — review |
| `k_CCL2_sec` | 1e+2 | 2e-10 | 1.7e-12 | ~120× higher — review |
| `IL12_50` | 1e+2 | 15 | 0.14 | IL-12 EC50 ~100× higher — review |
| `Q_nCD4_thym` | 1e-1.9 | 1e6 | 7e7 | naive CD4 thymic output ~70× lower |
| `Q_nCD8_thym` | 1e-1.1 | 3e6 | 3.5e7 | naive CD8 output ~11× lower |
| `k_CD8_death`,`k_CD4_death` | 1e+1 | 0.1 | 0.01 | T-cell death 10× higher |
| `IL2_50_Treg` | 1e-1.5 | 0.01 | 0.32 | Treg IL-2 EC50 30× lower — likely CORRECT (Tregs high-affinity) |
| `k_mAPC_death`,`k_APC_death` | 1e+1.2 | 0.3/0.15 | 0.02/0.01 | APC death ~15× higher |

UNIT-DIFF rows (can't compare without converting): `k_ArgI_sec`, `ArgI_50_Treg`.

**Pattern:** three of these point the SAME direction as the starved-blood problem —
`k_CD8/CD4_death` 10× higher and thymic naive output 10–70× lower than TNBC both shrink the
circulating/naive T-cell pools. So "thin naive base + empty blood" is compounded by these,
not only the IL-2 secretion error. These are REVIEW FLAGS (some may be deliberate PDAC
re-calibrations); only `k_IL2_sec` has a confirmed bad rationale so far.

### Triage — T-cell pool trio (2026-06-22)

- **`k_CD8_death` / `k_CD4_death` = 0.1 vs TNBC 0.01** (same De Boer–Perelson cite, no
  rationale comment). Clean 10× bump, undocumented. Canonical QSP-IO = 0.01/day. Could be a
  deliberate "effectors die faster" choice, but it silently 10×-shrinks every circulating
  pool. **Flag: justify or revert to 0.01.**
- **`Q_nCD4_thym` 1e6 vs 7e7 (~70× low); `Q_nCD8_thym` 3e6 vs 3.5e7 (~11× low)** — DO carry
  a rationale ("adjusted for PDAC demographic, age 60+, thymic involution" vs TNBC age 59).
  Direction legit (older → less thymic output), but **magnitude wrong**: involution is
  ~4–5%/yr, so 59→60+ is a few %, not 70×; even young-adult→60 is only ~10–20×. CD4 1e6 is a
  gross over-correction and is internally inconsistent with CD8's 11×. **Flag: right idea,
  wrong magnitude — re-derive with a realistic involution factor (CD4 especially).**
- **Compounding:** `k_CD8_death` 10× high × `Q_nCD8_thym` ~11× low ≈ naive→effector pipeline
  throttled ~100× vs TNBC *before* the IL-2 factory error. Starved blood/factory is
  multi-causal. Blood-realism fix = bundle: restore IL-2 balance + sanity-check
  `k_CD8/CD4_death` (likely →0.01) + re-derive thymic outputs.

### Triage — secretion / EC50 tier (2026-06-22)

- **`k_vas_Msec` 0.05 vs 1.7e-5 (~3000× high); `k_vas_Csec` 0.1 vs 1.1e-4 (~900× high)** —
  VEGF secretion (macrophage, cancer). Same cites (Wu 2010, Volk 2008), same units, NO
  rationale comment. **Same signature as `k_IL2_sec` → STRONG FLAG (likely drift).**
  Over-produces VEGF 3 OOM; biologically backwards for hypovascular PDAC. Revert toward
  canonical.
- **`k_CCL2_sec` 2e-10 vs 1.7e-12 (~120×) — FALSE ALARM, ours is better.** Both files share
  the inline comment "TNBC: (14.2±6)×10⁻¹¹"; ours (2e-10) matches it, TNBC's stored 1.7e-12
  contradicts its own comment. Leave ours.
- **`IL12_50` 15 vs 0.14 pM (~100×) — DEFENSIBLE, documented.** Raised so IL-12 is a graded
  M1 modulator (0.14 pM saturated), explicitly questioning the Altan-Bonnet readout. Leave.
- **APC death `k_mAPC_death`/`k_APC_death` ~15× high; `IL2_50_Treg` 30× low (likely correct
  — Tregs high-affinity); UNIT-DIFF rows `k_ArgI_sec`, `ArgI_50_Treg`** — see final tier below.

**Theme:** several SECRETION rates drifted hard from canonical with same citations / no
rationale — `k_IL2_sec` (3e6× low), `k_vas_Msec`/`k_vas_Csec` (1000–3000× high), plus the
cross-model audit's earlier "collagen secretion 10× high." Smells like a sloppy
secretion-rate pass, not one isolated typo.

### Triage — final tier (2026-06-22)

- **`k_mAPC_death` 0.3 vs 0.02; `k_APC_death` 0.15 vs 0.01 (~15× high)** — same cite
  (Marino & Kirschner 2004), no rationale. **FLAG.** Fewer mature DCs (mcDC1) → less
  priming → compounds the small factory.
- **`k_MDSC_death` 0.07 vs 0.015 (~5×); `APC0_T` 2.7e6 vs 4e5 (~7×)** — same cite, no
  rationale, below 10× but same drift signature. **Mild flags.**
- **CLEARED:** `k_ArgI_sec`, `ArgI_50_Treg` (arginase axis re-derived from activity-units
  →molar, different cites); `NO_50_Teff` (1500 vs 0.75 nM — fully documented re-scope, new
  literature, new cite); `k_MDSC_rec` (3× up, documented PDAC myeloid phenotype);
  `IL2_50_Treg` (30× low, likely correct — Tregs high-affinity).

## Two systematic themes (audit conclusion)

1. **Secretion-rate drift** (same cite, no rationale): `k_IL2_sec` 3e6× low,
   `k_vas_Msec`/`k_vas_Csec` 1000–3000× high (+ collagen 10× high from cross-model audit).
2. **Uniform immune death-rate inflation ~10–15×** vs canonical, ALL same-cite, ALL
   higher, ALL undocumented: `k_CD8_death`, `k_CD4_death` (10×), `k_mAPC_death`,
   `k_APC_death` (15×), `k_MDSC_death` (5×). A systematic across-the-board ×10 on immune
   turnover — uniformly shrinks every immune pool, compounding the starved factory/blood
   and likely the whole TME immune compartment.

**Net:** the starved-T-cell-factory / cd8_fc problem is NOT one bug — it's the IL-2
secretion 6-OOM error PLUS a systematic ~10× death-rate inflation PLUS over-aggressive
thymic involution, all diverged from the canonical QSP-IO with intact citations. Highest-
confidence fixes (revert to canonical): IL-2 balance, the immune death-rate cluster, the
VEGF secretion pair. Re-derive thymic outputs with a realistic involution factor.
