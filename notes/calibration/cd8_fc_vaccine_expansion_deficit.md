# cd8_fc — vaccine-driven CD8 expansion deficit

Working doc for the `cd8_fc` (treatment-induced CD8 fold-change) target cluster.
Started 2026-06-28. Metric convention is the **current** one: location effect
size `z_loc` + posterior **reachability**, not the retired Wasserstein-σ board.

## The target

`cd8_fc_nonLA_{gvax,gvax_nivo}_d21` = `CD8_total_T(t=21) / CD8_total_T(t=0)`,
the fold change in total intratumoral CD8 (V_T.CD8 + CD8_exh + CD8_pex, pan-CD8
mIHC) from diagnosis to post-neoadjuvant resection. Source: Zheng/Li 2022
(NCT02451982), Fig 2F paired pre/post.

- GVAX-only (Arm A): median fold **6.63**, CI95 **[1.58, 54.3]**, n=6.
- GVAX+nivo (Arm B): median fold **5.98**, CI95 **[2.70, 8.85]**, n=10.

## Status in the Jun 26 run (`figures/sbi_multi`, multi_scenario_v5, 10k)

| target | posterior reach | z |
|---|---|---|
| `cd8_fc_nonLA_gvax_nivo_d21` | **7.6%** (26/344) | −4.88 |
| `cd8_fc_nonLA_gvax_d21` | 31.7% (109/344) | −1.77 |

Worst target on the board by reachability is the nivo arm.

## Finding 1 — structural ceiling, not a mis-set prior

Max |partial correlation| of `cd8_fc_nivo` across all 260 params = **0.042**
(`misspec_audit/partial_correlations.csv`). Nothing has leverage; the top
"drivers" (f_active_TGFb +0.042, k_CD8_pro −0.029) are noise-level and some
point the wrong way. So this is not "widen σ on param X" — the expansion is
capped in the model's structure.

## Finding 2 — it's the NUMERATOR (weak expansion), confirmed by decomposition

Matched posterior clouds (60 draws, same seed), per-draw fold =
`CD8_total_T(gvax+nivo, d21) / CD8_total_T(diagnosis, d0)`:

- Model fold: median **1.21**, p95 4.03 (target ~6). Only ~10% of draws reach 2.7.
- In the cloud the fold tracks **1/d0** (corr(log fold, log d0) = −0.35;
  corr with log d21 = −0.14, i.e. a higher treated d21 does NOT raise the fold).
- The high-fold half achieves it by a **low baseline** (d0 6.9e6, d21 1.16e7),
  not a high peak; the low-fold half has high d0 (2.25e7) and high d21 (2.34e7).

But the denominator can't be the fix:
- `cd8_density_baseline_pooled` is **inside** the posterior 90% CI — the model
  matches the absolute baseline CD8 density (the CD8-supply-chain work
  deliberately raised it toward ~62/mm²). Dropping d0 to chase the fold breaks
  a target that currently passes.
- d21 (~2e7) is well below the `rho_CD8_max` cap (~7e7) → not cap-limited.

⇒ The deficit is **absent treatment-driven absolute expansion**: median d21/d0
≈ 1.2 vs the ~6 needed. The fold-cloud variance falls to the baseline only
because the numerator is uniformly dead.

## Finding 3 — it's VACCINE-driven, NOT nivo

Same-cloud comparison across arms:

| arm | model fold (median) | p95 | target |
|---|---|---|---|
| GVAX-only | **1.17** | 4.02 | 6.63 |
| GVAX+nivo | **1.21** | 4.03 | 5.98 |

Per-draw, nivo multiplies d21 CD8 by **1.02** over GVAX-only — nivo adds
essentially nothing to expansion in the model, and the *observed* folds are also
~equal across arms (6.63 vs 5.98). So the ~6× is **vaccine-driven**, present in
both treated arms, inert at baseline. A nivo-gated burst (the reverted-v30
intent) is the **wrong** attachment point — it would push gvax+nivo above
gvax-only, which the data don't show.

The 7.6% vs 31.7% reachability gap is mostly a **target-CI artifact**: the
GVAX-only CI is enormous ([1.58, 54.3] — n=6 bootstrap inflated by patient 06,
whose pre-treatment CD8 was below detection, floored to 0.1% → fc=82.1), so the
model's p95≈4 tail clips inside it; the tight nivo CI does not. Same underlying
deficit; the **binding detector is the nivo arm**. (Error model is a faithful
bootstrap — not edited; just noting its top end rests on one floored-zero
patient. Stray "n=10 / [2.7,8.9]" note in the Arm-A YAML is a copy-paste bug
from the nivo file — cosmetic.)

## Implication for the fix

Add genuine **vaccine-driven CD8 expansion** that lifts absolute d21 CD8 in both
treated arms, inert at baseline (preserves the cold-baseline + untreated-decline
targets). NOT nivo-gated, NOT a denominator move, NOT a `rho_CD8_max` raise.
Attachment point = the GVAX → priming → expansion chain.

## Vaccine-axis localization sweep (in progress)

GVAX arm, t=21, posterior cloud (30 draws), each knob swept ×0.1/1/10:
- `k_T_activation_per_APC` — LN priming throughput
- `N_div_costim` — division destiny per primed CD8
- `w_IL2_help` — IL-2 help to division destiny
- `k_CD8_T_pro` — in-tumor CD8 proliferation
- `k_GMCSF_prod` — upstream GVAX → GM-CSF → DC maturation
- `k_col_deg` — specificity control (should NOT move CD8 fold)

Observing `CD8_total_T`, `V_T.CD8`, `V_LN.aCD8` (primed CD8 in LN),
`V_LN.mcDC1` (mature cross-presenting DC), `V_T.CD8_pex`.

Question: which knob moves the GVAX d21 CD8 / fold, and is the throttle at LN
priming, division destiny, trafficking, or in-tumor proliferation?

### Results — sweep 1 (leverage on d21 CD8 LEVEL)

Control `k_col_deg` flat (×10/×0.1 = 1.02) → sweep trustworthy.

| knob | leverage (×10/×0.1) on d21 CD8 | role |
|---|---|---|
| `k_CD8_T_pro` | **20.1** | in-tumor CD8 proliferation |
| `k_T_activation_per_APC` | 3.95 | LN priming throughput |
| `w_IL2_help` | 2.77 | IL-2 help / division destiny |
| `N_div_costim` | (×10 sims crashed) | division destiny |
| `k_GMCSF_prod` | **1.00 flat** | GVAX→GM-CSF→DC maturation |
| `k_col_deg` (control) | 1.02 | — |

Three reads:
1. **Upstream is NOT the throttle.** `k_GMCSF_prod` flat; `V_LN.mcDC1` ~2e5
   regardless. The vaccine→DC-maturation step isn't limiting.
2. **The LN priming EXPORT is pinned.** `V_LN.aCD8` (primed CD8 in node) =
   1.80e4 / 1.83e4 / 1.87e4 at ×10 of activation / IL-2-help / proliferation —
   **identical regardless of knob**. Primed-CD8 output is hard-capped by a
   precursor/supply bottleneck (naive pool, clone diversity, or mAPC encounter)
   upstream of activation rate and division destiny.
3. **`k_CD8_T_pro` leverage is a LEVEL artifact, not a fold lever.** It's a
   homeostatic in-tumor proliferation rate active during `evolve_to_diagnosis`,
   so it inflates d0 as much as d21. The "fold@×10" used a fixed d0 and
   overstates it — same numerator/denominator trap. Need the fold-preserving
   (differential) measurement.

⇒ Hypothesis: vaccine CD8 expansion is **LN-priming-supply-capped** (the node
can't export more primed CD8), not activation-rate or in-tumor-proliferation-
drive limited.

### Sweep 2 (in progress) — fold-preserving + naive-supply

Measures CD8 at BOTH d0 (t=0.1) and d21 per knob (so fold = d21/d0 at the swept
value, not vs a fixed baseline), and adds naive-supply knobs `n_CD8_clones`,
`Q_nCD8_thym` + observes `V_LN.nCD8`. Questions: (a) which knobs raise the
FOLD (treatment-differential), (b) what unpins `V_LN.aCD8`.

### Results — sweep 2/3 (fold-preserving: d21/d0 at the SAME swept value)

| knob | fold ×0.3→×1→×3 | d0 swing | verdict |
|---|---|---|---|
| **`w_IL2_help`** | **1.34 → 1.50 → 1.71** | 5.0e6→9.3e6 mild | **only genuine fold-mover** |
| `k_CD8_T_pro` | 1.35 → 1.64 → 1.23 | 3.4e6→**9.2e7** | level-mover (d0 blows up) |
| `k_T_activation_per_APC` | 1.58 → 1.48 → 1.33 | 3.1e6→1.2e7 | **anti-fold** (warms baseline) |
| `n_CD8_clones` | 1.62 → 1.36 → 1.63 | 2.6e6→1.8e7 | level-mover (flat fold); unpins `aCD8_LN` 6e3→5e4 but raises d0 equally |
| `k_col_deg` (control) | 1.36 → 1.36 → 1.31 | flat | flat ✓ |

- Only `w_IL2_help` (IL-2/CD4-help → division destiny) raises the actual FOLD —
  because IL-2 help is treatment-differential (higher under GVAX than at
  diagnosis). But even ×3 reaches only 1.71, far from ~6.
- All others are level-movers: they raise d0 (cold baseline) as much as d21, so
  the fold stays flat. `k_T_activation_per_APC` even *lowers* the fold (warms the
  diagnosis tumor more than the treated one).

## CONCLUSION (structural, not priors)

The model has **no strong treatment-DIFFERENTIAL CD8 expansion mechanism**. Every
expansion knob is homeostatic (active during `evolve_to_diagnosis`), so it scales
d0 and d21 together and produces a higher LEVEL, not a higher FOLD. The single
differential lever (IL-2 help) exists but is ~5× too weak to reach fold 6. This
is a formulation gap — no σ-widen / median-shift can express a fold the structure
can't make. (Consistent with [[feedback_misses_are_formulation_not_priors]].)

**Fork for the fix (next trace, not yet built):** the `w_IL2_help` signal proves
a treatment-differential pathway DOES exist (IL-2 help → division destiny), just
weak. Before adding a new mechanism (grep-before-claiming-missing), find why it's
weak:
- (a) Is the IL-2/CD4-help signal itself too low under GVAX (so division destiny
  barely lifts)? → strengthen the existing IL-2/help axis under vaccination.
- (b) Or is division destiny capped at `N_div` regardless of help? → the cap is
  the throttle.
Trace `V_LN.IL2`, the help Hill, and the realized division number under GVAX vs
diagnosis to decide. Only if both are already strong is a new vaccine-triggered
priming-wave mechanism warranted.

## The cDC1 cross-presentation bottleneck (why the vaccine spike can't lift CD8)

Grepped the GVAX→CD8 chain (`gvax_module.m`, `APC_module.m`). The vaccine
antigen + DC spike is real but lands on the **wrong DC subtype** for CD8:

1. GVAX → GM-CSF + `P1_GVAX` antigen at the depot (V_ID).
2. GM-CSF matures APCs that migrate to the node **as cDC2** (`APC_module:13`:
   "GVAX-matured APCs route to cDC2 (GM-CSF recruits cDC2/moDCs)"). The DC spike
   is **cDC2** → primes CD4/Th/Treg, NOT CD8.
3. CD8 needs **cDC1** (BATF3+ cross-presenting; `APC_module:16`, Teff priming on
   `V_LN.mcDC1`). The vaccine reaches cDC1 via only two bridges:
   - **cDC1 cross-dressing** (`gvax_module:382`):
     `k_cDC1_Ag_transfer * V_LN.cDC1 * V_LN.mcDC2` — GVAX-derived mcDC2
     cross-dresses resident cDC1 → mcDC1 (Ferris 2022). **cDC1 is the consumed
     substrate, replenished only homeostatically** → the resident cDC1 pool is
     the hard ceiling.
   - the **`H_P1` antigen-load gate** on CD8 priming/division (Teff_module).

So more antigen/GM-CSF → more cDC2 → more CD4 priming; CD8 only gets what
squeezes through the cDC1 cross-presentation bottleneck. This is **correct
biology** (BATF3+ cDC1 cross-priming bottleneck, Hildner/Murphy; GM-CSF vaccines
are cDC2/moDC-biased) — not a model defect.

**Why this reopens the fold question:** the homeostatic sweeps (above) tested
level-movers. The two vaccine→cDC1 bridges are **treatment-differential**
(`P1_GVAX` and vaccine-derived `mcDC2` are 0 at diagnosis), so cranking the cDC1
cross-presentation axis could lift the FOLD without inflating the cold baseline.
Likely real throttle = the **resident cDC1 pool** (the consumed substrate), not
the transfer rate.

### Sweep 4 (in progress) — cDC1 cross-presentation axis, fold-preserving

Knobs: `k_cDC1_Ag_transfer`, `cDC1_recruit_target_T`, `k_APC_mat_cDC1`,
`k_GVAX_present`, + `k_col_deg` control. Observing `CD8_total_T`, `V_LN.mcDC1`,
`V_LN.mcDC2`, `V_LN.cDC1`, `V_LN.aCD8` at d0 and d21.

### Results — sweep 4 (cDC1 axis): the DC/antigen side is NOT the throttle

| knob | fold ×0.3→×1→×3 | mcDC1 made (d21) | verdict |
|---|---|---|---|
| `cDC1_recruit_target_T` | 1.72 → 1.48 → 1.46 | 6e4→**3.3e5** (5×) | fold falls; 5× more cDC1 → CD8 flat |
| `k_APC_mat_cDC1` | 1.75 → 1.46 → 1.51 | 9e4→**3.6e5** (4×) | fold falls; 4× more mcDC1 → CD8 flat |
| `k_GVAX_present` (antigen) | 1.35 → 1.35 → 1.37 | flat | **flat** — antigen gate saturated |
| `k_cDC1_Ag_transfer` | 1.36 → 1.36 → 1.36 | — | flat; depletes cDC1 substrate (2.2e5→8e4) |
| `k_col_deg` (control) | 1.36 → 1.36 → 1.31 | flat | flat ✓ |

**Flooding the node with 4–5× more mature cross-presenting cDC1 (mcDC1) did NOT
move CD8 expansion.** Antigen load (`k_GVAX_present`) does nothing — already
saturated. The DC/antigen side has huge headroom and is NOT the throttle. (So
"more antigen + DCs → more CD8 fc" is ruled out IN the model — and that's
correct biology: GM-CSF→cDC2 bias + the cDC1 cross-priming bottleneck.)

## CONVERGED DIAGNOSIS

By elimination, the throttle is **downstream of the DCs — at the CD8
priming→proliferation response itself.** Given all the mature cross-presenting
DCs + antigen you want, the model still can't expand CD8, because the primed-CD8
output is capped by the naive precursor substrate + homeostatic proliferation —
all baseline-active → set a LEVEL not a FOLD. The ONLY treatment-differential
lever in the whole chain is IL-2 help → division destiny (`w_IL2_help`), ~5× too
weak.

Eliminated as throttles: GM-CSF/DC maturation, cDC1 recruitment/maturation,
cDC1 cross-dressing, antigen load, in-tumor proliferation drive (level-mover),
LN activation rate (anti-fold). Remaining lever class: **per-cohort expansion
(division destiny / IL-2 help)**.

### Sweep 5 (in progress) — IL-2 / division-destiny: signal-low or N_div-capped?

Knobs: `w_IL2_help`, `N_div_costim`, `N_div_base`, `k_IL2_sec`, `k_IL2_cons`,
`k_col_deg` control. Observing `V_LN.IL2`, `V_LN.aCD8`, `CD8_total_T` at d0/d21.
Decides: is `V_LN.IL2` itself too low under GVAX (→ strengthen IL-2/help signal),
or is division destiny capped at `N_div` regardless (→ the cap is the throttle)?

### Results — sweep 5 (IL-2 / division destiny): NOT the signal, it's the GATE

| knob | fold ×0.3→×1→×3 | note |
|---|---|---|
| `k_IL2_sec` (IL-2 level) | 1.36 → 1.36 → 1.36 | **flat — IL-2 abundance NOT limiting** |
| `k_IL2_cons` | 1.36 → 1.36 → 1.36 | flat |
| `N_div_base` | 1.45 → 1.36 → 1.28 | anti-fold (baseline divisions) |
| `N_div_costim` | 1.34 → 1.51 → 1.66 | fold-mover; **d21 → 2.05e8 at ×3** (raw power exists) but d0 inflates to 8.4e7 in lockstep |
| `w_IL2_help` | 1.34 → 1.50 → 1.71 | cleanest fold-mover (mild d0 inflation) |
| `k_col_deg` (ctrl) | flat | ✓ |

(`V_LN.IL2` readout NaN — IL-2 is a QSS param not a species — but `k_IL2_sec`
flat already answers: IL-2 level is not the throttle.)

## ROOT CAUSE + FIX DIRECTION

Division destiny (cytokine_tcell_module:189):
`N_aT = N_div_base + N_div_costim·H_CD28_APC + N_IL2_CD8·IL2_niche/(IL2_50+IL2_niche)`

`N_div_costim` has the raw power to reach the fold (×3 → d21 2e8). But its gate
`H_CD28_APC` is a **generic B7–CD28 synapse Hill** (checkpoint_module:418) —
substantially ON at diagnosis (cold tumor already has B7+ mature DCs engaging
CD8). So the costim divisions fire at baseline as much as under vaccine → they
inflate d0 and d21 together → no FOLD. Confirmed: `N_div_costim` raises d0 to
8.4e7 in lockstep with d21.

**The model has the expansion machinery; it's just not vaccine-gated.** If the
costim division-destiny term were gated on a VACCINE-SPECIFIC signal that's cold
at diagnosis — the GVAX-cross-dressed `mcDC1` cohort (≈0 without vaccine) or a
vaccine-specific antigen gate — then `N_div_costim`'s existing power becomes a
treatment-differential fold (×3 → ~60× if d0 stays cold; plenty to dial to 6).

**Fix (proposed, NOT built):** re-gate (part of) the costim division-destiny term
on the vaccine-specific cross-presenting-DC signal (`mcDC1` from cross-dressing /
`H_P1` from GVAX antigen specifically), so the extra divisions are near-zero at
diagnosis and large under GVAX. Strengthening + re-gating an EXISTING mechanism,
not a new one.

**Guardrails for the build:**
- Must NOT perturb diagnosis state — `cd8_density_baseline` currently FITS; the
  re-gate must be ≈0 at baseline.
- Differential is VACCINE (shared by GVAX and GVAX+nivo arms) — correct, since
  cross-dressing happens in both treated arms; must not become nivo-specific.
- Must not break `cd8_density_declines_untreated` / `treg_cd8_ratio_rises` (the
  cold-baseline targets the original tension was with).
- Needs `refresh-cpp` + parity + re-sim to validate; watch for overshoot /
  CVODE stiffness from a sharp vaccine-gated burst.

## DESIGN — two biological paths (2026-06-29)

The single-gate re-gate above is numerically sufficient (the exponent `2^N_aT`
on a pinned clone base can reach the fold by itself), but it is **not the whole
biology**, and the decision (user, 2026-06-29) is to preserve the biological
paths correctly rather than take the minimal numerically-sufficient patch. A
neoadjuvant vaccine CD8 response is the **product of two independently
vaccine-driven factors**, and the model currently mis-specifies both.

### The priming chain in code (Teff_module.m:231–242)

```
nCD8 --(k_T_activation_per_APC·mcDC1·H_P1·nCD8·H_CD4_help)-->        [naive consumed]
null --(k_T_activation_per_APC·mcDC1·H_P1·nCD8·H_CD4_help·n_CD8_clones)--> aCD8   [clones committed]
aCD8 --(k_CD8_pro/N_aT · 2^N_aT)--> CD8                                       [clonal burst]
```

fold = (clones committed, `aCD8`) × (burst per clone, `2^N_aT`). Both factors
should rise under vaccine; neither currently does.

### Path A — clonal recruitment (epitope spreading). Currently pinned.

`aCD8` commitment scales with `mcDC1·H_P1·n_CD8_clones`, but the naive pool
`nCD8` is a fixed homeostatic reservoir (thymic output + naive proliferation)
and `n_CD8_clones` is a **constant**. Cranking `mcDC1`/`H_P1` under vaccine just
drains the fixed naive pool faster → output saturates → `aCD8` pinned ~1.8e4
regardless of DC supply (sweep 1/4). The missing biology is **epitope
spreading**: a whole-cell GM-CSF vaccine broadens the tumor-reactive repertoire —
more distinct clones get recruited.

- **Literature anchor:** Thomas AM, Santarsiero LM, Lutz ER, Armstrong TD, Chen
  Y-C, Huang L-Q, Laheru DA, Goggins M, Hruban RH, Jaffee EM. "Mesothelin-specific
  CD8+ T Cell Responses Provide Evidence of In Vivo Cross-Priming by
  Antigen-Presenting Cells in Vaccinated Pancreatic Cancer Patients." *J Exp Med*
  2004;200(3):297–306. DOI 10.1084/jem.20031435, PMID 15289501. GVAX generates
  CD8 responses against mesothelin — an antigen **not defined in the vaccine and
  HLA-mismatched** with the responders — proving the repertoire broadened via APC
  cross-priming ("CD8+ T cell activation must occur by transfer of MHC class I
  antigens from the tumor cells to professional APCs … via cross-priming"). This
  is the *same Jaffee/Zheng GVAX program* the cd8_fc targets come from. Supporting:
  Lutz et al. 2014 *Cancer Immunol Res* (GVAX induces intratumoral tertiary
  lymphoid aggregates → in-situ priming organization; in Zotero, key S4ALU5K8).
- **Fix:** make the effective recruited tumor-specific clone count
  vaccine-responsive — `n_CD8_clones` at its baseline value at diagnosis,
  elevated under GVAX antigen exposure (`P1_GVAX`), cold without vaccine. Sweep 3
  already confirmed `n_CD8_clones` mechanically unpins `aCD8` (6e3→5e4); it read
  as a "level-mover" only **because it was constant** — vaccine-gating converts it
  to a true treatment-differential fold-mover. Gating signal = GVAX antigen depot
  `P1_GVAX` (direct driver of epitope spreading, ≈0 at diagnosis).

### Path B — division destiny / priming quality. Currently warm at baseline.

`N_aT`'s costim term is gated by `H_CD28_APC`, a **generic** B7–CD28 synapse Hill
(checkpoint_module:418) already warm at diagnosis. Biologically the costim a CD8
integrates is delivered **by the licensed cross-presenting DC that primes it** —
the `mcDC1`, which is ≈0 without GVAX (created only via cross-dressing). So the
costim contribution to division destiny should be cold at diagnosis, warm under
vaccine.

- **Fix:** re-gate the CD8 costim division-destiny term on the `mcDC1`-derived
  priming-quality signal (cold at diagnosis), CD8 only (leave `N_aTh`/CD4 for
  now). Smooth Hill, **not** a step — `2^N_aT` is exponentially sensitive, so a
  sharp gate risks CVODE stiffness and fold overshoot.

### Why both, not just one

The fold is `aCD8 × 2^N_aT`. Path B alone manufactures the fold by exponentially
amplifying a **pinned** clone base — biologically "the same few clones divide a
lot more," which is not what GVAX does (Thomas 2004: it recruits new clones). Path
A alone broadens the repertoire but leaves each clone's burst baseline-sized.
Together they reproduce the real two-axis response — **broader repertoire × bigger
burst** — both cold at diagnosis, both lit by GVAX, shared across both treated
arms (not nivo-specific).

### Build order (incremental, each attributable)

1. **Path B first** (bigger lever, cleaner defect): swap `H_CD28_APC` → `mcDC1`
   priming-quality signal in the CD8 `N_aT` rule. `refresh-cpp` → parity → re-sim
   the two `cd8_fc` arms + baseline/untreated guardrail targets.
2. **Path A second**: vaccine-gate effective `n_CD8_clones` on `P1_GVAX`.
   `refresh-cpp` → parity → re-sim again.

Building one at a time (not both at once) keeps each path's contribution separate
and catches overshoot before they compound — important given the `2^N_aT`
exponential sensitivity.

**Guardrails (both paths):** ≈0 perturbation at diagnosis (`cd8_density_baseline`
currently FITS); vaccine-shared not nivo-specific; must not break
`cd8_density_declines_untreated` / `treg_cd8_ratio_rises`; watch overshoot +
exponent stiffness.

## Path B — BUILT & VERIFIED (2026-06-29)

Implemented as CD40L **licensing of the CD8 costim divisions**, not the original
`mcDC1` gate. The trace reshaped the design (see below). Edit:
`cytokine_tcell_module.m` N_aT rule, costim term `N_div_costim*H_CD28_APC` →
`N_div_costim*H_CD28_APC*H_CD4_help` (CD8 only; `N_aTh`/CD4 unchanged). Refreshed
C++ (codegen confirmed at `ODE_system.cpp:1865`), parity 5/5 PASS.

**Why H_CD4_help, not mcDC1 (the design correction).** A diagnosis-vs-d21 trace
at the posterior overlay killed the `mcDC1` gate and is the biologically correct
call independent of the fold:

| signal | diagnosis | GVAX d21 | swing |
|---|---|---|---|
| `H_CD28_APC` (generic B7-CD28 Hill) | 0.976 | 0.976 | 1.0× — saturated, treatment-invariant |
| `V_LN.mcDC1` (CD8 cross-primer) | 5.4e4 | 9.8e4 | 1.8× — **NOT cold at baseline** |
| `V_LN.mcDC2` (cDC2, CD4 primer) | 3.4e3 | 4.3e4 | 12.8× |
| `H_CD4_help` (CD40L licensing) | 0.317 | 0.841 | 2.65× — vaccine-cold |

`mcDC1` is DC *quantity* — a priming-*throughput* signal, and it is already
correctly placed in the activation/commitment rate (`k_T_activation_per_APC*
mcDC1*...`). Division destiny integrates per-priming-event signal *strength*, not
DC count; gating it on `mcDC1` too would double-count quantity and conflate
"how many cells get primed" with "how vigorously each divides." The thing that
modulates costim *strength* at the synapse is CD40L licensing by helped CD4
(Ridge/Bennett/Schoenberger 1998 licensed-DC; CD4 help programs CD8 burst
magnitude — Janssen/Shedlock/Sun-Bevan 2003). So `H_CD4_help` is the correct
*quality* gate for the costim divisions, and it is genuinely vaccine-cold (0.32
at diagnosis, at its help-independent floor — PDAC is help-limited). Deepest-truth
biology: costim = B7 on the *licensed* cross-presenting mcDC1 = quantity (mcDC1,
in the rate) × licensing-quality (`H_CD4_help`, now in destiny). The two signals
end up in the reactions where they belong, no double-count. (Long-term cleaner
form: make `H_CD28_APC`'s B7 itself licensing-dependent rather than saturated —
noted in the module.)

**Result (matched posterior draws, same cloud as the old 1.17/1.21):**

| arm | old fold | new fold (Path B) | frac ≥2.7 | frac ≥6 |
|---|---|---|---|---|
| GVAX | 1.17 | **1.49** | 19.4% (~2× old) | 9.7% |
| GVAX+nivo | 1.21 | **1.49** | 19.4% | 9.7% |

- Mechanism fires: `N_aT` median 5.23 (d0) → 9.81 (d21); `H_CD4_help` 0.27 → 0.93.
- **Vaccine-shared** (gvax = gvax+nivo = 1.49), not nivo-specific — correct signature.
- **Baseline guardrail HELD:** diagnosis CD8 density median **53.7 cells/mm²**
  (target 61.8, band [32.4, 118]) — in band, near target. In-tumor proliferation
  dominates the baseline, so the ~3× LN-export cooling barely moved it. (The
  19%-in-band is the pre-existing cd8 over-dispersion, p05=0/p95=386, not a Path-B
  regression.)
- **Short of 6 at the median — expected.** The large in-tumor-maintained CD8 pool
  (cold, vaccine-unresponsive) dilutes the LN-export differential where `N_aT`
  lives. `N_aT` swings ~24× (2^4.58) but the *total* only moves 1.49× because LN
  export is a minority of `CD8_total_T`. This is exactly what **Path A** addresses:
  unpinning `aCD8` raises the vaccine-responsive numerator. p95 fold is already
  814× (the structure CAN reach it) — Path A shifts the median up.

## Path A — BUILT; and it exposed the REAL ceiling (2026-06-29)

Implemented epitope-spreading clonal recruitment: `gvax_module` assembly-time
rewrite of the naive→aCD8 commitment reaction, `n_CD8_clones` →
`n_CD8_clones*(1 + f_epitope_spread*H_P1_spread)`, with `H_P1_spread` the
P1_GVAX-concentration Hill (reuses `EC50_P1_mature`; 0 at diagnosis, ~0.89 at
d21) and `f_epitope_spread` a new SBI param (default 4, Thomas 2004 anchor).
Codegen confirmed (`ODE_system.cpp` ReactionFlux48), parity 5/5, check-cpp-sync
pass.

**Result: median fold unchanged (1.49→1.50), tail fatter (frac≥6 10%→16%,
p95 814→3831).** Baseline density held (53.7/mm²). The mechanism FIRES — but
doesn't move the median.

**Direct single-θ isolation** (qsp_sim, `f_epitope_spread` ∈ {0,4,20}, gvax d21):

| f | aCD8 | V_LN.CD8 | V_T.CD8 | CD8_total_T |
|---|---|---|---|---|
| 0 | 2.0e5 | 1.7e6 | 1.04e8 | 1.86e8 |
| 4 | 6.7e5 | 1.2e6 | 8.7e7 | 1.63e8 |
| 20 | **2.4e6 (×12)** | 2.0e6 | **1.05e8 (flat)** | **1.85e8 (flat)** |

`aCD8` scales ~×12 with the knob — Path A works at its own node. But `V_T.CD8`
and `CD8_total_T` are FLAT. **The intratumoral CD8 pool is decoupled from LN
supply.** Posterior cloud confirms: `V_LN.CD8` median **7.6e3** vs `V_T.CD8`
**3.5e7** — the tumor pool is ~**4600× the entire LN export pool**, self-renewing
via in-tumor proliferation (`k_CD8_T_pro`, logistic). The LN priming chain is a
rounding error against it.

### REVISED ROOT CAUSE (supersedes "LN priming is the lever")

The cd8_fc median fold is NOT gated by LN priming/expansion. It is gated by the
**in-tumor CD8 pool being self-renewing and vaccine-independent**:
- `CD8_total_T ≈ V_T.CD8` (in-tumor), set by in-tumor logistic proliferation,
  ~1000× the LN-export contribution. (Consistent with the base-killing doc's
  "in-tumor prolif = 99% of CD8 source".)
- Paths A & B act only on the LN chain → they move the fold only for the subset
  of draws where the in-tumor pool is small (the fattened tail), never the median.

**Paths A & B are KEPT** — they fix genuine biological mis-specifications (the
saturated unlicensed costim term; the constant, non-broadening repertoire) and
improve tail reachability (frac≥6 7.6%→16%). Per
[[feedback_biology_over_calibration_metrics]], a mechanistically-sound fix is
kept even when the headline metric is flat. But they are INSUFFICIENT for the
median, and the next lever is intratumoral, not nodal.

### Next lever (NOT built — needs direction)

To move the median intratumoral fold, the vaccine must act on the in-tumor pool.
Candidates, all touching load-bearing dynamics (gate with the user before building):
- **(a) Antigen-experience-gated in-tumor expansion.** Vaccine-primed effectors
  that traffic in proliferate MORE in situ (Ki67↑ on antigen-experienced TILs).
  Make a component of `k_CD8_T_pro` vaccine-differential (gated on a
  cold-at-diagnosis signal), not the homeostatic baseline rate. NB the doc found
  bare `k_CD8_T_pro` is a baseline-active level-mover — it must be the
  *vaccine-differential* part that's gated.
- **(b) In-tumor self-renewal is over-dominant (formulation).** If the model
  leans too hard on in-tumor proliferation to maintain baseline CD8 (so fresh
  infiltration is structurally negligible), that itself may be the defect — fresh
  LN-primed infiltration *should* be able to move the tumor pool. Revisit the
  in-tumor-prolif vs trafficking balance (couples to base_killing_deficit doc).
- **(c) Trafficking throughput** (`q_CD8_T_in`) — likely insufficient alone: the
  LN CD8 pool (7.6e3) is too small to seed a 3.5e7 tumor pool even at full
  trafficking; would need (a)/(b) too.

## (b) IN-TUMOR SELF-RENEWAL IS TOO DOMINANT — confirmed (2026-06-29)

Direct test (gvax d21, posterior cloud, V_T.CD8 median):

| knob | ×0.1 | ×1 | ×10 |
|---|---|---|---|
| `k_CD8_T_pro` (self-renewal) | **3.4e5** | 1.0e8 | 1.2e8 |
| `q_CD8_T_in` (door/influx) | 8.87e7 | 8.88e7 | **8.89e7** |
| `k_col_deg` (control) | 8.92e7 | — | 8.24e7 |

`k_CD8_T_pro` ×0.1 collapses V_T.CD8 ~300×; the door across 100× doesn't move the
median. The in-tumor pool is set by **local proliferation, not influx**. Circulating
CD8 is tiny (V_C.CD8 median ~1e3 at diagnosis vs V_T.CD8 ~6.6e7) — a 60,000× ratio,
so the door physically cannot supply the tumor pool; it must self-renew.

### This is the shared root of TWO calibration failures

Both trace to self-renewal dominating influx:
- **cd8_fc** (this doc): vaccine boosts LN priming (Paths A/B) but the tumor pool is
  locally self-renewed and ignores the supply → no treatment fold.
- **cd4_pct/cd8_pct over-dispersion** ([[project_cd4_pct_bistability]]): the
  autocatalytic logistic renewal straddles a bifurcation (prolif vs death+exh) →
  the pool either free-falls to ~0 or fills to cap → huge inter-draw spread.

### Connection to prior work

[[in_tumor_cd8_terms_realism]] (2026-06-22) flagged the structure: no in-tumor death
+ dead door + a `k_CD8_seed` placeholder made the pool autocatalytic/cap-set. Since
then: **death restored**, **seed commented out** (Teff_module:320), and the
supply-chain work ([[cd8_supply_chain_diagnosis]], 2026-06-24) found the door rate is
per-volume "doing its job." Yet the sweep shows self-renewal STILL dominates — because
restoring death + reviving the door did NOT **demote the renewal to sub-critical**.
The net in-tumor renewal (k_CD8_T_pro − k_CD8_death − exhaustion) is still
super-critical/cap-filling at the median, so influx (door + vaccine-primed
infiltration) never becomes the binding supply. The Tpex reflux loop (V_T.CD8 →
exhaustion → Tpex → reflux → V_T.CD8) is a second INTERNAL source that also props up
the pool independent of fresh supply — worth auditing alongside k_CD8_T_pro.

### Fix direction (NOT built — structural, gate with user)

This is the prior doc's "route 1" (the more biological one): make the in-tumor pool
**influx-sustained (sub-critical renewal)** rather than autocatalytic, so treatment-
driven supply sets the level and the fold follows. Tension to resolve: k_CD8_T_pro is
Blessin Ki67-anchored (PDAC TILs DO cycle, ~12% Ki67) — but Ki67 is GROSS proliferation,
not NET renewal; net renewal can/should be ~balanced (sub-critical) with the deficit
made up by influx. Levers: ensure death+exhaustion ≥ proliferation at the operating
point (demote effective k_CD8_T_pro or firm the losses), audit the Tpex reflux
self-loop, and make the door/infiltration the binding supply so vaccine-primed CD8
(Paths A/B feed it) can actually populate the tumor. Couples to
[[base_killing_deficit_investigation]] and the bistability over-dispersion — one
reformulation may resolve all three.

## VERDICT: cd8_fc is a CALIBRATION problem, not mechanism (2026-06-29)

Toy + two verification traces + a decisive cloud test all agree: nothing new needs
to be built. The in-tumor pool just needs to be calibrated out of the supercritical
(self-renewal-set) corner into the sub-critical (influx-set) regime it is already
structurally capable of.

**Toy (`scratch/toy_subcritical.py`):** baseline-in-band and fold≥6 coexist across
the whole sub-critical range (p/L<1); fold collapses to 1 at p/L≥1.25 (current ~1.5).

**Verification 1 — Tpex reflux does NOT dominate.** Direct ablation (sub-critical θ,
gvax d21): zeroing `k_pex_reflux` moves V_T.CD8 8.94e7→8.89e7 (negligible). The
internal reflux loop is not re-creating supercriticality. ✓

**Verification 2 — the door is strong enough.** Same ablation: zeroing `q_CD8_T_in`
collapses V_T.CD8 6.7× (density 56→8.4/mm²); the door ALONE sustains baseline density
in-band (56/mm²). `noProlif` barely changes it. So in the sub-critical regime the
pool is genuinely influx/door-sustained and `alpha` is in range — no structural door
strengthening needed. ✓ (CSV-default θ has V_C.CD8 *falling* under vaccine — it doesn't
mount the LN response; the 80× rise is a posterior-cloud property. CSV-default folds
are uninformative — runbook's single-θ warning.)

**Decisive cloud test — lowering self-renewal yields the fold.** Per-draw fold,
posterior cloud, sweeping `k_CD8_T_pro` (posterior median 0.30):

| k_CD8_T_pro | fold median | frac≥6 |
|---|---|---|
| 0.30 (current) | 1.25 | 5% |
| 0.09 | **5.84** | 50% |
| 0.03 | 8.04 | 64% |

Sub-critical k_CD8_T_pro (~0.09) lands the median fold on target AND keeps baseline
in-band. The supply chain delivers (V_C.CD8 +80× under vaccine); the pool just has to
listen.

### Root cause (calibration/identifiability)

SBI pushed `k_CD8_T_pro` from its 0.05 default to ~0.30 — **above the Blessin Ki67
anchor (0.245)** — into the supercritical/cap-filling corner, because baseline
cd8_density is reachable EITHER by influx (sub-critical) OR self-renewal
(supercritical), a degeneracy. It chose self-renewal; the cd8_fc target that would
break the degeneracy was itself unreachable (this whole investigation). So cd8_fc and
the cd4_pct/cd8_pct over-dispersion are the SAME identifiability failure.

### The fix — it's STAGE-2 DRIFT, not the submodel target (corrected 2026-06-29)

Read the Blessin target (`k_CD8_T_pro_PDAC_deriv001.yaml`): it is CORRECT. Forward
model `f_Ki67 = 1 − exp(−k_CD8_T_pro·tau)`, Ki67=12%, tau≈1d → k_CD8_T_pro ≈ 0.13
(GROSS proliferation; `k_CD8_death` deliberately excluded, constrained separately).
The submodel posterior sits at ~0.079–0.13 — **sub-critical** given the model's
separate death (0.1) + exhaustion. (My earlier "gross-vs-net mismatch IN the target"
note was wrong — the target anchors gross prolif, and the model's separate losses make
net sub-critical at that anchor. No target surgery needed.)

The drift is in **stage-2 joint NPE**: it pulled `k_CD8_T_pro` from the 0.079 anchor up
to median **0.30** and broadened it (p05–p95 0.075–1.26). **58% of posterior draws are
supercritical (>0.25); only 20% sub-critical (<0.15)** — that supercritical majority is
the no-fold population (frac≥6 ≈ 5%). The joint likelihood (baseline density +
composition) is satisfiable EITHER sub-critically (influx-set) OR supercritically
(self-renewal-set), and NPE drifted into the self-renewal mode because, in the old fit,
the LN→tumor influx was too weak to make the sub-critical solution attractive — and the
cd8_fc target that would penalize supercritical was itself unreachable.

**Recommended fix = a fresh stage-2 fit now that Paths A & B are in.** A & B strengthen
the LN→circulation influx (V_C.CD8 +80×), so the sub-critical solution now fits baseline
density on its own AND cd8_fc is reachable in 50–64% of sub-critical draws. A re-fit
should let the (now-reachable) cd8_fc target pull `k_CD8_T_pro` back toward its
sub-critical submodel anchor — resolving cd8_fc AND the cd4_pct/cd8_pct over-dispersion
(shared root) WITHOUT any parameter/target surgery. Risk to check: if the re-fit STILL
drifts supercritical, identify which joint composition target rewards high CD8-via-
self-renewal (that target's degeneracy would be the next lever). Cheap pre-check before
a full HPC run: local prior-PC smoke / the sub-critical fraction of a restricted fit.
Paths A & B are kept regardless — correct LN-chain biology that the sub-critical influx
now rides on.

## POST-SBI VALIDATION (2026-06-29 stage-2 fit, promoted)

The fresh multi-scenario fit (5 scenarios incl. urelumab; figures/sbi_multi,
promoted to sbi_stage2_current) **validated the structural fix but did NOT center
cd8_fc**. Honest status: cd8_fc went from a structural wall to "covered, not
centered."

**What worked (the in-tumor fix held):**
- `k_CD8_T_pro` contracted to median **0.072** (σ 2.0→0.43, 95% local contraction)
  — sub-critical, right on its submodel anchor. The degeneracy resolved.
- cd8_fc flipped from OUTSIDE (z −4.88, the worst target, 7.6% reach) to INSIDE the
  posterior 90% band (in_90ci=True both arms, p≈0.29).
- Overall coverage 52/63 → **56/63**; big gains on cd8cd137_urelumab (Δ+4.10),
  m2tam (both arms), th_exhausted_fraction (+1.29).

**What did NOT happen — the fold is covered by a wide tail, not centered:**
- cd8_fc post-predictive **median ≈ 1.9–2.1** vs obs ~6; the band is huge and
  right-skewed (q95 ≈ 43×, an unphysical overshoot). The obs sits ~71st percentile.
  So the posterior CAN reach 6 (~30% of draws) but the typical draw undershoots.

**Why the median undershoots — chain trace on the new posterior (d21/d0 folds):**

| species | new fold | (had been, k_pro forced sub-crit on old post.) |
|---|---|---|
| `V_LN.aCD8` | 5.0× | 31× |
| `V_C.CD8` (circulating supply) | 2.6× | 80× |
| `N_aT` (division destiny) | **0.98 — FLAT** | ~1.9× |
| `CD8_total_T` (the fold) | 1.9× | — |

The tumor now tracks its influx (fold corr +0.99 with V_T.CD8, +0.83 with V_C.CD8)
— the self-renewal fix is real. But the **vaccine-response chain is muted**: influx
rises only 2.6× (not the 80× it managed elsewhere) and division destiny is FLAT.

**Root cause of the flat N_aT — Path B is defeated by baseline Th inflation:**
At diagnosis in this posterior, `V_LN.Th` median = **2.3e5** (≈440× the ~525 cells
Path B was designed against), which saturates the licensing gate
`H_CD4_help = 0.997` (because `Th_50_help`=1452 is now ~200× below the realized
`V_LN.Th` range). With H_CD4_help pinned at ~1 at BOTH d0 and d21, the costim term
`N_div_costim·H_CD28_APC·H_CD4_help` has no treatment swing — and the IL-2 niche
term is near-saturated at baseline too, so `N_aT` is maxed at ~11 at diagnosis with
zero headroom. **This is the H_CD28_APC failure mode one layer up:** we re-gated
costim onto H_CD4_help precisely because H_CD28_APC was saturated at baseline; in
this posterior H_CD4_help is *also* saturated at baseline, because the CD4 Th pool
it rides on blew up. The licensing differential got eaten by the **cd4_pct
over-dispersion/bistability** ([[project_cd4_pct_bistability]],
[[cd4_pct_bistability_formulation]]) — V_LN.Th p05–p95 spans 1.5e3→5.2e7, the
bistability signature.

**Two upstream caps on the fold, both CD4/LN-side:**
1. Weak influx (2.6×) — the expansion levers (`f_epitope_spread`,
   `k_T_activation_per_APC`) are weakly identified and sit at their priors; cd8_fc
   is too wide to pull them up.
2. Flat division destiny — `V_LN.Th` inflated at baseline saturates `H_CD4_help`.

**Next lever = the CD4 Th baseline inflation** (V_LN.Th cold at diagnosis), which
should both let Path B's licensing swing AND fix the cd4_pct over-dispersion — a
shared root. Pivoting there. (Also worth: re-anchor `Th_50_help` to the realized
V_LN.Th range so the licensing Hill is responsive rather than saturated.)

## RESOLUTION — CD4 epitope spreading + dedicated H_div_help (2026-06-30)

The "re-anchor Th_50_help" idea above turned out to be a level-mover, not a
fold-mover: a guardrail trace showed raising Th_50_help craters the baseline
V_LN.Th (and d21 with it), so the fold only rose by suppressing the denominator.
We backed it out and traced the CD4-help chain properly. Two findings settled it.

First, the licensing Hill needed to be its own object. H_CD4_help does double duty
— it gates cDC1→CD8 priming throughput AND was carrying the Path B costim license —
and it sits saturated (~0.999), so it could never be a vaccine-cold gate. We split
out a dedicated `H_div_help = V_LN.Th/(V_LN.Th+Th_50_div)` (Th_50_div ≈ 1e6, in the
realized V_LN.Th band) used *only* in the N_aT costim term. H_CD4_help stays as the
priming-throughput gate, untouched.

Second — and this was the real blocker — the dedicated Hill still moved the *wrong
way*, because V_LN.Th itself *drops* under vaccine (0.76× at submodel medians). A
chain trace (gvax_nivo, d0 vs d21) showed why: the matured cDC2 and antigen signal
both rise (mcDC2 2.5×, H_P1_II 1.9×), but the CD4 commitment reaction is first-order
in the naive pool `V_LN.nCD4`, which is tiny (~26 cells) and *craters* to ~7 (0.27×)
as the activation drain ramps. The product 2.5 × 1.9 × 0.27 ≈ 1.3× — the naive-pool
collapse almost exactly cancels the antigen gain — and the 2^N_aTh cascade is
vaccine-flat. So V_LN.aTh barely rose (1.19×) while V_LN.aCD8 reached 3.9×.

The asymmetry was the tell: the CD8 commitment already had Path A epitope spreading;
the CD4 commitment did not. So we mirrored Path A onto the CD4 arm (gvax_module
assembly-time rewrite of the `null -> V_LN.aTh` reaction, scaling n_CD4_clones by
`1 + f_epitope_spread_CD4*H_P1_spread`). Because the clone factor sits on the aTh
*production*, not the naive-pool drain, it rides over the nCD4 crater. Result at
submodel medians: V_LN.aTh 1.19×→4.7×, V_LN.Th flips 0.76×→4.8× (rising), so
H_div_help now swings 0.61→0.88 (forward), N_aT rises (0.92×→1.09×) — Path B finally
fires — and cd8_fc moves 1.6×→2.26×. Baseline d0 is bit-identical (purely
vaccine-gated: H_P1_spread = 0 at diagnosis).

We then split the single intensity into `f_epitope_spread_CD8` (median 4) and
`f_epitope_spread_CD4` (median 6): CD4 broadening uses the promiscuous MHC-II default
pathway and is where GM-CSF acts most directly, whereas CD8 broadening is rate-limited
by cDC1 cross-presentation and is downstream of CD4 help — so f_CD4 ≥ f_CD8 is the
prior, and SBI finds the ratio. With CD8=4/CD4=6: aTh 6.5×, Th 7.1×, cd8_fc 2.43×.

**Status:** the division-destiny lever is now LIVE (it was provably dead before — flat
N_aT), so a fresh stage-2 fit is finally worth running. The residual median gap to ~6×
is now a *different* bottleneck: the LN/central pool responds well (V_C.CD8 ~4.4×) but
it dilutes to ~2.4× in-tumor. **LN→tumor translation is the next thing to look at**,
after SBI quantifies how far the now-live levers (f_epitope_spread_CD4/CD8, Th_50_div,
N_div_costim) carry cd8_fc on their own.

## Provenance caveat — GVAX-only target patient 06 (the 82.1× fold)

The wide Arm-A CI is correctly bootstrapped but rests on a digitization
artifact. The 6 per-patient folds: [0.46, 2.70, 3.43, 9.83, 26.5, **82.1**].

Patient 06 (Li 2022 *Cancer Cell*, NCT02451982, Fig 2F, GVAX column, CD8+
non-LA, line 6, OS>2y): pre-treatment CD8 digitized at **0.0% — at/below the
mIHC axis baseline** — floored to 0.1% (`pre_06 = 0.001`); post = 8.21%
(`post_06 = 0.0821`); `fc_06 = 82.1 = 0.0821/0.001`. The 82.1 is **not a
reported number** — it's an artifact of the detection-limit floor (flooring at
0.05% → 164×, at 0.5% → 16.4×; arbitrary across ~1 OOM).

- Patient is **real** qualitatively (a cold→hot converter, undetectable → 8.2%).
- But it **drives the median, not just the CI**: drop patient 06 and the Arm-A
  median falls **6.63 → 3.43** (which the model's p95 ≈ 4 nearly reaches).
- ⇒ Treat GVAX-only (6.63, CI→54) as **soft**. The binding, robust target is
  GVAX+nivo (5.98, tight [2.70, 8.85], n=10, no 82× outlier). Error model NOT
  edited (faithful bootstrap of empirical data). Stray "n=10/[2.7,8.9]" note in
  the Arm-A YAML is a copy-paste bug from the nivo file — cosmetic.

## Path C — in-situ intratumoral proliferation (2026-07-18)

Paths A/B (above) are LN-side: they lift priming/production, and the residual
median gap was pinned to the **LN→tumor translation** (`V_C.CD8` ~4.4× diluting to
`V_T.CD8` ~2.4×). Path C closes that gap on the tumor side.

**Diagnosis (trace `gvax_neoadjuvant_zheng2022` d21, composed prior).** cd8_fc is
unresponsive to *every* trafficking/chemokine/expansion parameter — cloud
correlations: `f_epitope_spread_CD4` +0.06, `k_CXCR3_rec` +0.04, `N_div_costim`
+0.07, `k_CXCL9_sec` −0.01, `q_CD8_T_in`/`CXCL12`/`K_C2_recruit` ≈0. The **only**
driver is `k_CD8_T_pro` at **−0.48** (negative: it raises the baseline density and
shrinks the fold; `cd8_density` and `cd8_fc` are in direct opposition through it).
Trace: `V_T.CD8` (85.6M) ≈ **22× circulating `V_C.CD8`** (3.8M); delivery gates
barely closed (`H_vasc`=1.0, `H_CXCL12_Texcl`=0.23). So tumor CD8 is
**proliferation-dominated, not influx-dominated** — which is *why* nothing
trafficking-side moves the fold. The thin vaccine-driven influx dilutes into the
large locally-proliferated pool. (The earlier "delivery is lossy" framing was wrong.)

**Literature (Lutz 2014, Cancer Immunol Res 2:616, Zotero S4ALU5K8; Lei Zheng
senior author = the cd8_fc data group):** GVAX induces intratumoral TLAs with IFN-γ
upregulation and **Ki-67+ (proliferating) T cells within the aggregates**; TLA
density predicts survival. In-situ, vaccine-driven CD8 proliferation is real and
documented. The constitutive `k_CD8_T_pro` (Blessin-anchored) is vaccine-blind, so
it fires equally at diagnosis and d21 and cannot be the treatment-differential.

**Fix.** A SEPARATE saturating proliferation source in `tla_module.m`:
```
null -> V_T.CD8   at   k_CD8_T_vac_pro * V_T.CD8 * H_P1_spread
                       / (1 + CD8_T_tot/(rho_CD8_max*V_T + cell))
```
- **Vaccine-gated** by `H_P1_spread` (GVAX antigen Hill, = 0 at diagnosis / every
  no-vaccine arm) → decouples cd8_fc from the baseline `cd8_density` that pins
  `k_CD8_T_pro`. This is the decoupling we wanted: baseline and post-treatment are
  no longer forced through one knob.
- **Acts on BULK `V_T.CD8`, not the `CD8_TLA` sub-pool.** The observable is
  `cd8_fc_nonLA` and `CD8_total_T = V_T.CD8 + exh + pex + vic` excludes
  `CD8_TLA`/`_act`. More decisively, the within-TLA pool is only ~`a_TLA` (~0.55%,
  Hiraoka; pinned by the `tla_seq_release_partition` target) of bulk — at a
  Ki-67-anchored division rate (~0.1–0.3/day) it can push only ~2% into bulk over
  21 d, far too small to source a bulk-scale fold. To move the aggregate enough you'd
  need ~50–90/day, which smuggles the `1/a_TLA` geometric factor into a rate you'd
  then (falsely) cite Lutz Ki-67 for. So: the aggregate is the histological
  *signature*; numerically the non-LA expansion is bulk cells dividing. (Considered
  and rejected: `CD8_TLA -> CD8_TLA + V_T.CD8` — same reservoir-size problem; and a
  `TLA`-niche gate — thematically nicer, ties to Lutz survival, but `TLA` is not
  provably 0 at baseline given the constant-`a_TLA` seed. User chose `H_P1_spread`.)
- **Self-limiting**: shares the constitutive term's `CD8_T_tot` density brake, so
  the two jointly saturate at carrying capacity; progeny follow the normal exhaustion
  routes.

**Parameter.** `k_CD8_T_vac_pro` — PLACEHOLDER, median 0.5/day, σ 1.5 in the CSV
(NOT submodel-shadowed, so the CSV prior is operative). Anchor to the Lutz
Ki-67-in-TLA fraction once SBI confirms the pathway. Documented as **Path C** in
CLAUDE.md. Zero without GVAX → baseline / Arm-nivo / no-treatment fits bit-identical.

**Status:** built, `make refresh-cpp` in progress; parity + a fresh baseline/gvax
stage-2 run to verify the fold moves and baseline is untouched.

## GZMB-dilution refinement — vaccine progeny are dysfunctional (2026-07-19)

**Symptom (Path C stage-2).** `cd8gzmb_fc_nonLA_gvax_nivo_d21` obs **1.40** landed
OUTSIDE post CI [1.87, 87]. Path C made it worse: proliferating `V_T.CD8` inflated
the FUNCTIONAL pool, and `cd8gzmb_fc` maps to `V_T.CD8` (functional) while `cd8_fc`
maps to the total.

**Trace (gvax_nivo, d0 vs d21).** The model expands the functional pool FASTER than
the total, inverting the biology:

| pool | pre | post | fold |
|---|---|---|---|
| `V_T.CD8` (functional = GZMB+) | 6.4e7 | 9.2e8 | **14.3×** (obs `cd8gzmb_fc` 1.40) |
| `CD8_exh` | 2.0e7 | 5.5e7 | 2.7× |
| `CD8_pex` | 3.1e7 | 8.4e7 | 2.7× |
| total | 1.2e8 | 1.1e9 | 9.1× (obs `cd8_fc` 5.98) |

Functional fraction *rises* 55%→87% under vaccine. Observed: total ~6×, functional
~1.4× — the expanding cells are dysfunctional, not cytotoxic.

**Literature check (Li 2022, Cancer Cell, the cd8_fc/cd8gzmb source — is GZMB− =
dysfunctional?).** Yes, for this setting. The paper's thesis: PDAC immunotherapy
expands CD8 but fails to maintain cytotoxic Teff. "insufficient activation of Teffs
through anti-PD-1 therapy"; "exhausted phenotype of CD8+EOMES+ T cells ... as a
potential resistance mechanism"; "mechanisms promoting T cell exhaustion following
PD-1 antibody therapy"; even the GZMB+ cells "are not effectors that directly kill
tumors." The expanding non-GZMB+ CD8 are exhausted (PD-1+/EOMES+). (GZMB− is not
universally exhausted — can be naive/memory — but here the paper characterizes it as
exhausted, and the model has no tumor-infiltrating naive/memory pool anyway.)

**Fix (NO new param).** Path C progeny now deposit into `CD8_pex` (progenitor-
exhausted), not `V_T.CD8`: `null -> V_T.CD8_pex` at the same rate. `cd8_fc` (total,
pan-CD8 counts pex) stays driven; `cd8gzmb_fc` (functional) drops to the baseline-only
fold (~2×, near the mean of the noisy obs 1.40 / 3.29). Chose CD8_pex over terminal
CD8_exh because Li 2022 ties the reinvigoratable pool to CD137 ("further expanded and
mobilized by CD137 agonist") — the Tpex reservoir the urelumab arm mobilizes. A tunable
`f_vac_func` split (functional vs pex) is the fallback if SBI can't fit the functional
fold with the hard route.

### CORRECTION (2026-07-19) — it's the NIVO reinvigoration, not Path C

The pex-reroute above was WRONG. Tracing with Path C fully off showed the functional
over-expansion is NOT from Path C:

| arm | func fold (Path C OFF) | total |
|---|---|---|
| gvax | **3.14** (obs 3.29 ✓) | 2.45 |
| gvax+nivo | **12.98** (obs 1.40 ✗) | 8.46 |

The gvax arm is fine; the **nivo arm** blows up. Nivo's only functional mechanism is
`k_reinvig` (anti-PD-1 reinvigoration `V_T.CD8_pex -> V_T.CD8`), which was **100% ->
functional**, quadrupling the functional fold (3.1x -> 13x). Routing Path C to pex made
it slightly WORSE (12.98 -> 14.89) because the pex gets reinvigorated straight back to
functional. Li 2022's thesis is that anti-PD-1 FAILS to reinvigorate to cytotoxic Teffs
in PDAC ("insufficient activation of Teffs"), so the real fix is the **anti-PD-1
reinvigoration fate-split** (mirror of the CD137 f_CD137_func split): fraction
`f_reinvig_func` (default 0.2, terminal-skewed) -> functional V_T.CD8, rest -> terminal
CD8_exh. Path C stays on V_T.CD8 (reverted the pex reroute). The code already carried a
NOTE flagging the old lumped-pool k_reinvig mapping as needing this revisit.

### PARKED (2026-07-19) — nivo→functional driver not localized; reverted

Both attempts (Path C→pex reroute, anti-PD-1 reinvigoration fate-split) were REVERTED
— neither fixed cd8gzmb, and the fate-split had near-zero numerical effect (zeroing
k_reinvig moves the functional fold ~0.1x, so reinvigoration is NOT the driver). Ruled
out by single-knob traces: Path C, k_reinvig, and (inconclusively) the PD-1-gated
exhaustion route 337. The real driver of the nivo-arm functional balloon (gvax func
fold ~3x -> gvax+nivo ~13x; the two scenarios differ ONLY in nivolumab) was NOT
localized — likely an aPD-1-mediated loop (killing-relief -> antigen release -> priming
-> influx) but unconfirmed.

**Decision: PARK.** cd8gzmb_fc is a soft target (1 of 64; the Zheng/Li gvax->nivo arm
contrasts are statistically NOISE — see project_zheng_arm_contrasts_are_noise; the nivo
1.40 vs gvax 3.29 difference is non-significant). The model's GVAX-arm functional fold
already matches obs (~3.1 vs 3.29). Not worth a structural change for the noisy nivo
value. If revisited, use the posterior-cloud outcome-split diagnostic (runbook §3),
NOT single-knob guessing. Model state restored to f4a54cd (latch + Path C on V_T.CD8).
