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

## The actual defect: three missing mechanisms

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

## Consequences

- The gvax and gvax+nivo **calibration targets are near-duplicates** for every composition
  readout. Wherever the data say the arms differ, the model cannot satisfy both — which is
  what produced the long-running d21 composition tension.
- The CD8 arm is fine. Do not keep tuning it.
- Any fix must add mechanism. Before implementing, the three candidate edges (PD-1 on Treg
  proliferation; PD-1 on CD4; PD-1 on macrophage polarization as distinct from phagocytosis)
  need literature grounding and extraction — they should not be invented. Route them through
  the normal submodel-target pipeline.

Trace artifacts: `/tmp/.../nivo_trace/` (regenerate with the commands above; ~40 s).
