# cd4_pct over-dispersion: the autocatalytic-renewal bifurcation

2026-06-20. Why `cd4_pct_nonLA` sits at 8.1σ (gvax) / 6.4σ (gvax_nivo) at v29 even
though its predictive **median is on the data**, and what a non-bistable CD4
formulation looks like mathematically.

## The symptom is over-dispersion, not a median offset

The v29 posterior-predictive for the two `cd4_pct` targets has a correct median but a
predictive that spans ~2 orders of magnitude against a *tight* observed distribution.
Standardized Wasserstein (obs-σ units) divides by the small observed σ, so the spread
detonates even with a dead-on median.

| observable | obs | pp_median | pp_q05 | pp_q95 | q95/q05 | in 90% CI |
|---|---|---|---|---|---|---|
| cd4_pct gvax | 0.055 | 0.046 | 0.0066 | 0.601 | **92×** | yes |
| cd4_pct gvax+nivo | 0.078 | 0.046 | 0.0068 | 0.602 | **88×** | yes |
| cd4_helper_density | 17 | 29.7 | 1.5 | 1447 | **957×** | yes |

Tail decomposition (gvax): **11.5%** of draws collapse below 0.01 (down to 7e-4) and
**28%** saturate above 0.20 — i.e. CD4 as >20% (up to 98%) of all nucleated cells,
physically impossible for desmoplastic PDAC. The distribution is heavy on **both**
sides of a correct median.

For contrast, the CD8 family — which received the *complete* fix (v24 seed + v26 cap
trim) — is tight and physical:

| observable | median | q95/q05 |
|---|---|---|
| cd8_pct gvax+nivo | 0.061 | 15× |
| cd8_pct gvax | 0.057 | 14× |
| cd8_density pooled | 53/mm² | 8× |

CD4 is CD8 circa v24: seeded floor, **un-trimmed ceiling**.

## Reduction to 1-D

The in-tumor Th balance (`Th_module.m`, after the 2026-06-17 Th-niche fix) is a single
logistic self-renewal competing against a stack of proportional drains, plus the v25
constant seed:

$$
\dot{x} \;=\; \underbrace{r\,x\!\left(1-\tfrac{x}{K}\right)}_{\text{autocatalytic renewal}}
\;+\; \underbrace{s}_{\text{seed}}
\;-\; \underbrace{d\,x}_{\text{drains}},
$$

with

$$
r=k_{\text{Th\_pro\_tumor}},\quad
d=\sum\text{drains}=k_{\text{Th\to Treg}}H + k_{\text{Th\_basal\_exh}} + k_{\text{TGF}\beta\text{\_Th\_exh}}H_{\text{TGF}\beta}+\dots,\quad
K=\rho_{\text{Th,max}}\,\bigl(1+\alpha_{\text{Th\_cap}}\,H_{CD8}\bigr),\quad
s=k_{\text{Th\_seed}}\,g_C .
$$

Both the renewal **and** the drains are proportional to $x$. Collecting terms with the
**net low-density rate** $\rho \equiv r-d$:

$$
\dot{x} \;=\; s + \rho\,x - \tfrac{r}{K}\,x^{2}.
$$

## Current formulation: an imperfect transcritical bifurcation

Setting $\dot{x}=0$ gives $\tfrac{r}{K}x^{2}-\rho x - s = 0$, whose physical (positive)
root and stability are

$$
x^\star=\frac{\rho+\sqrt{\rho^{2}+4\tfrac{r}{K}s}}{2r/K},
\qquad
f'(x^\star) = \rho - 2\tfrac{r}{K}x^\star = -\sqrt{\rho^{2}+4\tfrac{r}{K}s} \;<\;0 .
$$

So for $s>0$ each draw is technically **mono**stable. The damage is in *where* the
single attractor sits as $\rho$ varies:

$$
x^\star \;\longrightarrow\;
\begin{cases}
\dfrac{s}{|\rho|}, & \rho<0 \quad(\text{collapse; }\to 0 \text{ as } s\to 0)\\[2mm]
\sqrt{\dfrac{sK}{r}}, & \rho\approx 0 \quad(\text{geometric-mean crossover})\\[2mm]
\Bigl(1-\dfrac{d}{r}\Bigr)K, & \rho>0 \quad(\text{fill; set by the cap}).
\end{cases}
$$

At $s=0$ the states $x=0$ and $x=(1-d/r)K$ exchange stability exactly at $\rho=0$ — a
**transcritical bifurcation**. The small seed $s$ *unfolds* it into a smooth but
near-vertical crossover (an **imperfect bifurcation**). The attractor swings from
$O(s/|\rho|)$ to $O(K)$ — many orders of magnitude — as $\rho$ sweeps through zero. No
true hysteretic bistability is required for the variance blow-up; the imperfect
bifurcation alone produces it. (The Th_exh niche-cap drain-shutoff feedback can tip it
into a genuine saddle-node, but that is a second-order effect.)

The killer: $\rho = r-d$ is a **small difference of two independently-anchored,
comparably-sized rates** — marginally identified and straddling zero. (The Treg analog
was measured at $\rho = 0.057 \pm 0.077$; see `cd4_treg_collapse_rediagnosis.md`.)
Pushing a sign-uncertain quantity through a near-bifurcation is a variance amplifier.

### The ceiling is doubly inflated

On the fill branch $x^\star \approx (1-d/r)K$ with
$K=\rho_{\text{Th,max}}(1+\alpha_{\text{Th\_cap}}H_{CD8})$. Two compounding defects:

1. **The inflammation Hill is dead.** `CD8_50_Tcap = 1e5` was set to a CD8 regime
   (5e4–8e5 cells) that predates the v24 CD8 seed and the v19/v26 `rho_CD8_max`
   rescope. Realized in-tumor CD8 is now ~1e8, so $H_{CD8}=\text{CD8}/(\text{CD8}+\text{CD8\_50})\approx 0.999$ in
   essentially every draw. The Hill no longer distinguishes hot from cold:
   $(1+\alpha H_{CD8}) \to (1+\alpha)$.
2. **With $H_{CD8}$ pinned, $\alpha_{\text{Th\_cap}}$ is an unidentified raw
   multiplier.** Designed as "max boost ≈ 6×" ($\alpha=5$), its prior (σ=0.5) reaches
   q95 = 11.2, so the cap rides $\rho_{\text{Th,max}}\times\{3\text{ to }12\}$. The
   contrast that *would* identify $\alpha$ (cold vs hot) is gone, so the posterior just
   inherits the wide prior. The toy confirms $\alpha_{\text{Th\_cap}}$, not the free
   `rho_Thexh_max`, is the dominant saturation lever.

## A non-bistable formulation

Break the autocatalysis — make the dominant birth term a constant, $x$-independent
influx (LN/circulation supply) with linear loss, an immigration–death process:

$$
\dot{x} = I - d\,x \;\;\Longrightarrow\;\; x^\star = \frac{I}{d},
\qquad
\ln x^\star = \ln I - \ln d,
\qquad
\operatorname{Var}(\ln x^\star)=\operatorname{Var}(\ln I)+\operatorname{Var}(\ln d).
$$

A single globally-stable fixed point ($f'=-d<0$ for *all* parameters), no $\rho$, no
bifurcation. The level is a smooth ratio of two positive rates with unit
log-sensitivities $\partial\ln x^\star/\partial\ln I=+1$,
$\partial\ln x^\star/\partial\ln d=-1$ — bounded, no amplification.

To keep a niche **ceiling** without the bifurcation, add a sub-critical logistic on top
of a dominant influx,

$$
\dot{x} = I + r\,x\!\left(1-\tfrac{x}{K}\right) - d\,x,
\qquad I \text{ large enough that } I/d \text{ is a meaningful fraction of } K,
$$

so the single positive root never approaches $0$ *or* the bare cap.

## Numerical contrast (identical rate uncertainty)

Driving both forms with the same biological rate draws
($r\sim\mathrm{LN}(0.18,0.45)$, $d\sim\mathrm{LN}(0.20,0.45)$,
$K\sim\mathrm{LN}(4.8\!\times\!10^{7},0.6)$, $s\sim\mathrm{LN}(2.6\!\times\!10^{4},0.6)$;
influx-death matched to the same median):

```
ρ = r−d :  mean −0.022,  sd 0.141,  P(ρ<0) = 57%   ← straddles the bifurcation

                        median      q95/q05     q99/q01
autocatalytic (now)     1.26e6        520×        1849×
influx-death (fixed)    1.26e6         12×          33×     ← same median
```

Same biology, same median; the structural form alone cuts the predictive spread ~40×,
down to **12× — the CD8 family's 8–15× range**. The over-dispersion is structural, not
tunable.

The attractor location vs the net rate (all else at medians) — the amplifier in the raw:

```
ρ = −0.100  →  x* = 2.6e5     collapse   (≈ s/|ρ|)
ρ = −0.005  →  x* = 2.1e6
ρ =  0.000  →  x* = 2.6e6     crossover  (≈ √(sK/r))   ← steepest here
ρ = +0.005  →  x* = 3.4e6
ρ = +0.100  →  x* = 2.7e7     fill       (≈ (1−d/r)K)
```

A ±0.1 swing in $\rho$ — well inside its ±0.14 marginal uncertainty — moves the
attractor 100×, with near-vertical slope where the posterior mass sits ($\rho\approx0$).

## Why CD8 doesn't have this (anymore)

CD8 had exactly this disease (v23–v24: "renewal-vs-exhaustion knife-edge → unphysical
zero collapse," density spanning q05 3e-5 to q95 883/mm²). It was cured by getting the
**complete** two-part fix, while CD4 stopped halfway:

- **Floor** — `k_CD8_seed` (v24) *and* `k_Th_seed` (v25). Both pools have it.
- **Ceiling** — `rho_CD8_max` was trimmed toward the `cd8_density_pooled` target
  (v26). **CD4 never got the analog.**
- **No dead Hill on the CD8 cap.** `rho_CD8_max·V_T` is a clean constant. The one
  coupling CD8 has (the v29 IL-2 niche term `rho_CD8_max·(1+α_IL2·H_IL2_cap)`) was
  deliberately kept *responsive* (`IL2_cap_50=0.0195 nM`, H≈0.009 at baseline) — it has
  a live contrast for the likelihood to identify, unlike the saturated CD4 `H_CD8`.

CD8 did not switch to influx-death; it stayed autocatalytic but was pushed *off* the
bifurcation from both ends (strong floor + bounded cap). That is route (2) below.

## "Don't we already have influx?" — yes, and it's why the median is right

The Th pool already has two $x$-independent source terms: the constant seed
(`null -> V_T.Th`, $s=k_{\text{Th\_seed}}g_C$) and trafficking
(`V_C.Th -> V_T.Th`). So why is it still bistable? Because route (1) only buys
$x^\star \approx I/d$ when the influx **dominates the balance at the operating
point**, and it does not. Flux balance at the posterior-median steady state
(cell/mL/day):

```
autocatalytic renewal  r·x·(1−x/K) :  3.98e4
constant seed influx   s           :  2.56e4     (≈ 81% of renewal)
trafficking V_C.Th→V_T.Th          :  ~4 cells/day  (gated to ~0 by
                                       C²/(C²+K_C2)·(1−H_CXCL12)·H_vasc)
```

Two consequences:

1. **The seed is not negligible** — at the median it is *comparable* to the renewal
   throughput, which is exactly why `cd4_pct`'s median lands on the data: the pool
   sits at the **crossover** ($\rho\approx0$, renewal≈seed). But the crossover is the
   steepest, most sensitive point on the $x^\star(\rho)$ curve — the worst place to
   sit. Trafficking, the other influx, is dead (gated to ~0).
2. **You cannot out-influx the saturation tail.** In ~28% of draws renewal dominates
   the seed by >5× and the pool runs to the fill branch $(1-d/r)K$. Suppressing those
   by influx alone would need $I \sim d\,K \sim 10^{7}$ cell/mL/day — absurd. So the
   **right (saturation) tail is a *cap* problem**, addressable only by bounding $K$;
   the **left (collapse) tail is the floor problem**, where the seed already helps but
   is too weak in the low-seed draws.

This reframes the fix: pure influx-death (route 1 below) is *not* the targeted move,
because the median is already well-placed by the existing seed and the autocatalytic
fill cannot be out-influxed. The surgical fix is **route 2** — bound the ceiling and
firm the floor — i.e. precisely the CD8 v24+v26 recipe. Route 1 would require
*demoting the autocatalytic renewal itself* (lowering $r$), a bigger structural change
than the symptom warrants.

## Two routes to a well-conditioned CD4 pool

1. **Structural (robust).** Make the constant influx (trafficking + seed) the dominant
   source and demote the autocatalytic renewal to a sub-critical correction with a
   bounded ceiling: $\dot x = I + r\,x(1-x/K) - d\,x$, $I \gg s_{\text{current}}$.
   Well-conditioned for *all* parameters by construction.
2. **Stay autocatalytic, get off the knife-edge (what CD8 got).** Raise/firm the seed
   $s$ so the $\rho<0$ floor $s/|\rho|$ lands at a physical cold level (~5–30 cell/mm²),
   **and** bound the cap $K$ — re-scope `rho_Th_max`/the `alpha_Th_cap` multiplier
   toward the `cd4_helper_density` target, and revive (`CD8_50_Tcap` rescope so
   $H_{CD8}$ is responsive again) or retire the dead inflammation Hill. Well-conditioned
   only inside a window of $(s,K,\rho)$; relies on SBI keeping every draw in it.

**Recommendation: route (2).** The flux balance above shows the existing seed already
places the median correctly, so the symptom does not warrant overhauling the source
structure (route 1). The targeted move is to bound the ceiling — re-scope `rho_Th_max`
/ the `alpha_Th_cap` multiplier toward the `cd4_helper_density` target, and revive
(`CD8_50_Tcap` rescope so $H_{CD8}$ is responsive) or retire the dead inflammation Hill
— and firm the floor (`k_Th_seed`). That kills the saturation tail (cap) and the
collapse tail (seed) respectively, mirroring the CD8 v24+v26 recipe. All candidate
parameters (`CD8_50_Tcap`, `alpha_Th_cap`, `k_Th_seed`, `rho_Th_max`) are free
placeholders (`derivedFrom = {}`), so a re-scope is the same governance-clean pattern as
v19/v23/v26, not prior-tuning to fit. Route (1) (demote the autocatalytic renewal to a
sub-critical correction under a dominant influx) remains the more robust formulation in
principle, but is a larger change held in reserve.

## To verify before building

- One posterior-overlay trace on the compiled model to confirm $H_{CD8}\approx 1$ (the
  single toy assumption: realized `V_T.CD8` ≫ `CD8_50_Tcap`).
- Prototype route (1) in the toy and confirm the spread collapses to CD8-like (~10×)
  before any `refresh-cpp` + parity + fresh SBI cycle.

Toy: `/tmp/toy_cd4_pct.py` (CD4 compartment, real posterior draws) and the
attractor-contrast snippet in this session.
