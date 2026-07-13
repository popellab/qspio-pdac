# The T-cell carrying caps invert under treatment

**Date:** 2026-07-13
**Status:** Traced and confirmed in the simulator. Fix not yet built.
**Context:** This is the root of the "nivo is inert / the model can't tell the treatment arms
apart" finding from the VPop diagnostics, and it is almost certainly also the root of the
`cd8_fc` vaccine-expansion deficit.

## The one-sentence version

All three tumoral T-cell pools use a logistic proliferation term. GVAX drives them **above**
their carrying caps, and above the cap that term goes **negative** — so the reaction that is
supposed to be proliferation is running as a quadratic death whose strength is proportional to
the proliferation rate. **Turning proliferation up removes cells.**

## The formulation

Each of CD8, Th and Treg has a tumoral renewal reaction of the form

```
null -> V_T.X    at    k_X_pro * V_T.X * (1 - V_T.X / (rho_X_max * V_T + cell))
```

(`Teff_module.m:286`, `Th_module.m`, `Treg_module.m:217`). There is no `max(0, ...)` clamp, in
the MATLAB source or in the generated C++ (`ODE_system.cpp` `ReactionFlux54`). When
`V_T.X > rho_X_max*V_T` the rate is negative and the reaction consumes X.

## What the trace shows (gvax arm, single theta, `resources/cpp/param_all.xml`)

| pool | N/cap at diagnosis | logistic factor | N/cap at d21 (GVAX) | logistic factor |
|---|---|---|---|---|
| CD8  | 0.51 | **+0.492** (growth) | 2.26 | **−1.261** (sink) |
| Th   | 0.77 | **+0.226** (growth) | 1.76 | **−0.755** (sink) |
| Treg | 1.16 | −0.164 (sink)        | 1.58 | **−0.583** (sink) |

CD8 and Th *start* in the valid regime and are pushed out of it by the vaccine. **Treg is already
inverted at diagnosis.**

This is why `Teff_module.m:287`'s comment — *"the cap is non-binding at the median (CD8 << cap)
and only catches the super-critical `k_CD8_T_pro` tail; the level is set by the influx/turnover
balance"* — reads as true and is not. It is true **at diagnosis**, which is the state it was
checked in. It is false in every treated state.

## The inversion, measured

Direct parameter sweeps through `qsp_sim` (gvax arm, d21):

```
k_Treg_pro_tumor   V_T.Treg    vs 1x        k_CD8_T_pro   V_T.CD8    vs 1x
       0.5x        5.086e+07                     0.5x     2.644e+08
       1.0x        4.576e+07   1.000x            1.0x     2.482e+08  1.000x
       2.0x        4.081e+07   0.892x            2.0x     2.241e+08  0.903x
       4.0x        3.678e+07   0.804x            4.0x     1.924e+08  0.775x
```

Quadrupling the proliferation rate destroys ~20% of both pools. The sign is wrong, and it is
wrong for **both** pools — so the linear-death term is **not** the discriminator. (That was the
first hypothesis, from the fact that CD8's `k_CD8_death` was *restored* on 2026-06-22 five days
after Treg's tumoral death was *removed* on 2026-06-17. The CD8 control falsified it: CD8 has the
linear death and inverts anyway.)

## Why this kills treatment response

Above the cap, with influx `I`, the steady state solves `x(x−1) = I/(k_pro·K)` where `x = N/K`.
So `x ~ sqrt(I)` — **influx sensitivity is compressed to a square root.** For Treg at d21:

- elasticity `dln(Treg)/dln(influx)` = **0.27** — a 1% influx change moves Treg 0.27%
- to reproduce the observed nivo effect (Treg **2.64×**), influx would have to rise **14.4×**

Meanwhile the only near-linear lever on the pool is `rho_Treg_max` itself (cap 2.64× → Treg
2.13×) — and that is a **constant**. It cannot respond to treatment.

So the model has two failure modes stacked:
1. every treatment lever that acts through **influx or priming** is crushed by a square root;
2. every treatment lever that acts through **proliferation** has the **wrong sign**.

That is a complete account of why nivolumab moves the checkpoint (H_PD1_C1 → 5e-5), moves killing
(17×), moves the tumor (−23%) — and moves no immune cell count at all. It also predicts that
adding the PD-1→Treg edge the literature calls for (Kamada 2019: PD-1 blockade expands Tregs)
would push Treg the **wrong way**, because that edge acts on `k_Treg_pro_tumor`.

## What the fix has to do

The defect is that **one parameter (`k_pro`) multiplies both the birth term and the crowding
death term.** A logistic is a fine model for a closed population, but these pools have a large
external influx (trafficking, Tpex reflux, Th→Treg conversion), and a logistic is not valid for
a pool held above `K` by immigration — in that regime `r` is not a birth rate, it is the
strength of the density-dependent sink.

Any acceptable reformulation must satisfy: **increasing proliferation must never decrease the
pool, and increasing influx must not be square-rooted.** Candidate forms:

- **(A) Clamp + explicit crowding death.** `k_pro*X*max(0, 1 − X/K)` for growth, plus a separate
  `k_crowd * X^2 / K` (or a Hill-saturating death) for overcrowding. Decouples the two so `k_pro`
  never appears in a sink.
- **(B) Saturating growth.** `k_pro*X/(1 + X/K)` — monotone in `k_pro`, never negative, still
  asymptotes. Needs a real density-dependent death to bound the pool.
- **(C) Raise the caps.** Cheapest, but almost certainly insufficient on its own — a previous
  trace found `10× rho_CD8_max` lifted CD8 only 1.36× because the pool is *also* supply-limited.
  Worth re-checking post-#247, but it does not fix the sign.

(A) is the most conservative: it preserves the existing anchors and only removes the negative
branch. Re-anchoring `rho_*_max` and the crowding rate against the density targets will be
needed either way.

## What this connects to

- `notes/model/nivolumab_inert_trace.md` — the proximate trace. Its "Treg is capacity-pinned,
  cannot be fixed from the PD-1 side" conclusion is **correct but under-stated**: the cap does
  not merely absorb the PD-1 edge, it would invert it.
- `notes/calibration/cd8_fc_vaccine_expansion_deficit.md` — cd8_fc is 2.43× vs an observed ~6.6×.
  A vaccine-driven pool pushed 2.26× past a cap that then quadratically sinks it is an obvious
  candidate for the missing fold-change. **Check this next.**
- `notes/calibration/cd4_pct_bistability_formulation.md` — the "autocatalytic-logistic + no-death
  T-pool bifurcation". Same family.
- The clinical-VDT / carrying-capacity redesign thread. There may be one carrying-capacity story
  here rather than four.
