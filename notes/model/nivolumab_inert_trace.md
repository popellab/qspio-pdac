# Why nivolumab is inert in the d21 TME composition: the trace

2026-07-13. Follow-up to `notes/calibration/vpop_joint_reachability_finding.md` §1, which
found that the model returns a nivo/gvax ratio of ~1.000 for treg_pct, cd4_pct and m2tam_pct
where the data say 2.64, 1.43 and 0.75 — and that the two arms' observables correlate at
r = 0.995–0.9999 across the cloud, i.e. the model cannot tell them apart.

Trace: `qsp_sim` on `gvax_neoadjuvant_zheng2022` vs `gvax_nivo_neoadjuvant_zheng2022` at the
**same θ** (`resources/cpp/param_all.xml`), evolve-to-diagnosis, d21. The two scenarios are
identical except for nivolumab (both carry GVAX + low-dose Cy), so the diff isolates the drug.

## The drug is NOT broken. It works perfectly, and then goes nowhere.

| quantity | gvax | +nivo | ratio |
|---|---|---|---|
| `V_C.aPD1` | 0 | 92.6 | drug distributes |
| `H_PD1_C1` (checkpoint on the CD8:cancer synapse) | 0.942 | 5.4e-05 | **0.0001** |
| `H_PD1_APC` | 0.997 | 0.0022 | 0.002 |
| `H_PD1_M` | 0.347 | 2.9e-06 | ~0 |
| `k_C_Tcell_eff` (CD8 killing rate) | 0.0027 | 0.0460 | **17.4x** |
| `V_T.C1` (tumor) | 7.02e8 | 5.42e8 | 0.77 |
| `V_T.CD8_exh` | 2.93e7 | 2.06e7 | 0.70 |
| `V_T.CD8_pex` | 6.92e7 | 4.68e7 | 0.68 |
| **`V_T.CD8`** | 2.67e8 | 2.75e8 | **1.03** |
| **`V_T.Treg`** | 4.66e7 | 4.83e7 | **1.04** |
| **`V_T.Th`** | 2.11e8 | 2.03e8 | **0.96** |
| **`V_T.Mac_M2`** | 3.57e7 | 3.53e7 | **0.99** |

PK lands, the checkpoint is fully released (a 17,000x drop in `H_PD1_C1`), killing goes up
**17x**, the tumor shrinks 23%, and exhaustion falls 30%. Every one of those is correct and
in the right direction.

But **the immune cell counts barely move**, so the *percentage* composition readouts cannot
move either. That is the whole finding.

## Why the CD8 pool does not grow

Reinvigoration fires, and it is quantitatively negligible:

- `CD8_exh` falls by 8.7e6 cells.
- `V_T.CD8` rises by 8.0e6 cells.

**The reflux flux accounts for essentially the entire CD8 increase.** The mechanism is not
broken — it is just small, because the exhausted reservoir is only ~10% the size of the
effector pool (2.9e7 vs 2.7e8). Refluxing 30% of a pool that is 10% of the target moves the
target by 3%.

(Capacity is a secondary factor, not the whole story: the pools sit *above* their nominal
caps — CD8 at 229% of `rho_CD8_max*V_T`, Th 181%, Treg 154% — so the logistic term is
strongly negative and acts as a restoring force. But raising `rho_CD8_max` 10x lifts CD8 only
1.36x, so CD8 is **supply**-limited as much as capacity-limited. Do not "fix" this by raising
the cap.)

## The actual defect: ONE BUG, one missing gate, one structural cap

> **This section supersedes a first draft that called this "three missing PD-1 edges."** That
> was over-called. Asked whether the effects might route through mechanisms the model already
> has, the answer is **yes, two of the three do** — and one of those is a wiring bug, not
> biology. Only the Treg arm is genuinely structural. The cheap fixes come first.

### 1. BUG — `H_PD1_APC` is dead code

`H_PD1_APC` is the PD-1 Hill on the CD8:APC priming synapse. It is declared
(`simbio_init.m:188`), it is computed every timestep (`ODE_system.cpp:2853`), and under
nivolumab it responds **perfectly**: 0.997 -> 0.0022.

**It has zero consumers.** `grep AUX_VAR_H_PD1_APC ODE_system.cpp` finds only its own
definition and the by-name CSV accessor. For comparison, `AUX_VAR_H_PD1_C1` has **10**
consumers. The value is calculated and thrown away.

So **anti-PD-1 has no effect on T-cell priming in this model.** The naive->activated
reactions carry no PD-1 term — e.g. CD4 priming is
`k_T_activation_per_APC*V_LN.mcDC2*H_P1_II*V_LN.nCD4*n_CD4_clones` (`Th_module.m:119,122`),
with no `H_PD1_APC` anywhere.

This is a **wiring bug, not missing biology**: the Hill exists, is correct, and responds to
the drug. It just is not plugged in. Wiring it into the priming reactions would let nivo
raise CD8 *and* CD4 output from the LN — which is the obvious candidate for the cd4_pct gap
(data 1.43x, model 1.0004). **Cheapest fix on the board, and it is a fix, not an addition.**

(Check the SBML at your peril: `PDAC_model.sbml` in the repo does not even show `H_PD1_C1` as
used, which is false. Read `cpp/qsp/ode/ODE_system.cpp` — that is what runs.)

### 2. FALSIFIED (2026-07-13, later) — the IFNg->M1 edge is DEAD, so gating IFNg secretion will NOT fix m2tam

> **This item was wrong and is retained only so the reasoning is not repeated.** The claim
> below — "m2tam needs no new edge, it needs IFNg to move" — was tested and **falsified**.
>
> Wiring `H_PD1_APC` into the costim term (see PR #248) makes nivolumab **triple** tumoral
> IFNg (1.08x -> 2.94x). `V_T.Mac_M2` does not budge: **0.99x**.
>
> The reason is that **the M2->M1 polarization reaction is essentially switched off
> entirely**, and IFNg is not the only thing missing. The rate is
> `k_M1_pol*Mac_M2*(1 - (1-H_IL12)*max(0, 1 - k_IFNg_response*V_T.IFNg))`, and at d21:
>
> | driver | value | contribution |
> |---|---|---|
> | IL-12 Hill `IL12/(IL12+IL12_50)` | 0.0002 | ~0 |
> | `k_IFNg_response * V_T.IFNg` | 0.00003 -> 0.00009 under nivo | ~0 |
> | **whole drive bracket** | **0.0002** | **0.02% of maximal** |
>
> `k_IFNg_response` = 0.2 (per nM) against `V_T.IFNg` = 1.5e-4 nM — IFNg sits about
> **33,000x below** the concentration at which it would move polarization. Tripling it shifts
> the drive by 0.006 percentage points. **Both** of the reaction's drivers are dead, so M1/M2
> balance in this model is not set by repolarization at all; it must be set by recruitment /
> differentiation.
>
> **Consequence:** do not implement the IFNg-secretion gate expecting m2tam to follow. The
> m2tam gap needs the polarization reaction itself examined first — either `k_IFNg_response`
> and `IL12_50` are on the wrong scale for the model's cytokine concentrations, or the model's
> IFNg/IL-12 levels are far too low (the standing "cold-tumor IFNg" problem), or M1/M2 balance
> is genuinely recruitment-driven and the repolarization route is a red herring. This is the
> same "macrophage arm is abundance, not polarization" conclusion arriving from a third
> direction.
>
> The IFNg-secretion gate may still be right *on its own merits* (PD-1 does suppress cytokine
> production, and the model's per-cell `k_IFNg_Tsec*V_T.CD8` has no PD-1 dependence at all) —
> just do not expect it to move macrophages.

The original, now-falsified reasoning follows.

### 2 (original). MISSING GATE — PD-1 does not gate IFNg secretion, but the IFNg->M1 edge already exists

IFNg secretion is strictly **per-cell**: `k_IFNg_Tsec * V_T.CD8`
(`cytokine_tcell_module.m:250`). No PD-1 term, no activation-state dependence. So a CD8 that
is **17x better at killing secretes exactly the same IFNg** — which is why `V_T.IFNg` rises
only 1.08x in the trace.

But restoring cytokine production per cell is *what reinvigoration means* — the model
releases PD-1's brake on killing and not on secretion.

And the downstream edge is **already there**: M2->M1 polarization is IFNg-driven,
`k_M1_pol*V_T.Mac_M2*(1 - (1-IL12/(IL12+IL12_50))*max(0, 1 - k_IFNg_response*V_T.IFNg))`
(`macrophage_module.m:263`). So **m2tam needs no new edge** — it needs IFNg to move. Gate
IFNg secretion on PD-1 occupancy and the existing polarization edge does the rest (data:
m2tam 0.75x). IFNg also feeds CXCL9 -> T-cell recruitment, so this arm likely pays twice.

### 3. STRUCTURAL — Treg is pinned to its carrying cap, so no edge would help
>
> **Confirmed empirically (2026-07-13).** With `H_PD1_APC` wired (PR #248), nivolumab now moves
> `V_T.Th` 3.30x and `V_T.CD8` 4.52x — but `V_T.Treg` only reaches **1.37x** against an observed
> **2.64x**, even with the priming arm firing hard. The cap is the binding constraint, exactly as
> predicted below. Treg cannot be fixed from the PD-1 side.

Tumoral Treg renewal is a logistic whose steady state **pins to the niche cap
`rho_Treg_max`** (`Treg_module.m:220`, and the module's own Notes say so explicitly: "the
steady-state level pins to the niche cap rho_Treg_max"). The trace agrees: `V_T.Treg` sits at
154% of `rho_Treg_max*V_T` and moves 1.04x under nivo.

So **even a correct PD-1 -> Treg edge would be swallowed by the cap.** The treg_pct gap
(data 2.64x) cannot be fixed by adding mechanism until the cap stops being the determinant of
the Treg level. This is the same capacity/denominator theme as the standing composition
findings — and it is the one arm here that is genuinely structural.

---

## (superseded) The original framing: three missing mechanisms

Every place PD-1 enters the model:

| Hill | gates |
|---|---|
| `H_PD1_C1` | CD8 killing rate (`k_C_Tcell_eff`) and the CD8 exhaustion routes (`Teff_module.m:331,345`) |
| `phi_aPD1_C1` | `k_reinvig * V_T.CD8_pex` — Tpex reinvigoration (`Teff_module.m:398`) |
| `H_PD1_APC` | priming |
| `H_PD1_M` | macrophage **phagocytosis** of cancer only (`phagocytosis_module.m:180-181`, into `H_Mac_C`) |

And `Treg_module.m`, `macrophage_module.m` (the polarization arm) and `Th_module.m` contain
**no PD-1 term at all**.

So anti-PD-1 in this model can make CD8s better killers, reflux a small Tpex pool, and raise
phagocytosis. It has **no pathway** to:

1. **Treg abundance** — the data say nivo raises treg_pct **2.64x**. The model has no PD-1
   effect on Treg proliferation or survival, so `V_T.Treg` moves 1.04x (a passive response to
   the slightly smaller tumor).
2. **CD4 abundance** — the data say **1.43x**. No PD-1 term in `Th_module.m`.
3. **M1/M2 polarization** — the data say m2tam_pct falls to **0.75x**. `H_PD1_M` exists but
   feeds *phagocytosis*, not the polarization rates, so `V_T.Mac_M2` moves 0.99x.

These are exactly the three readouts the VPop found the model cannot reach. It is a
missing-mechanism problem, not a parameter problem: **no value of `k_reinvig`, and no
re-tuning of any existing rate, can make treg_pct or m2tam_pct respond to nivolumab, because
there is no edge in the graph from PD-1 to either of them.**

## Consequences and order of work

- The gvax and gvax+nivo **calibration targets are near-duplicates** for every composition
  readout. Wherever the data say the arms differ, the model cannot satisfy both — which is
  what produced the long-running d21 composition tension.
- **The CD8 killing arm is fine. Do not keep tuning it.** And do not raise the carrying caps.

In cost order:

1. **Wire up `H_PD1_APC`** (§1). A bug fix, no new biology, no extraction needed. It should
   gate the naive->activated priming reactions. Candidate for the cd4_pct gap, and it should
   raise CD8 output too. Do this first and re-trace before anything else — it may move more
   than expected, since nothing downstream of priming has ever seen the drug.
2. **Gate IFNg secretion on PD-1 occupancy** (§2). One new term on an existing reaction; the
   IFNg->M1 polarization edge it feeds already exists. Needs a literature anchor for the
   magnitude (how much does PD-1 blockade restore per-cell IFNg production?) — route through
   the normal submodel-target pipeline, do not invent the number.
3. **Treg** (§3) is structural and should wait. Adding a PD-1->Treg edge before the
   `rho_Treg_max` cap stops dominating would be wasted work.

Do **not** add a PD-1 -> macrophage-polarization edge. The model already has PD-1 on
macrophages (`H_PD1_M`, into phagocytosis) and already has IFNg -> M1 polarization. Item 2
connects them.

Trace artifacts: `/tmp/.../nivo_trace/` (regenerate with the commands above; ~40 s).
