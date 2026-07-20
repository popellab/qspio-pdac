# SMC re-centering campaign + structural misspec investigation

*2026-07-18. Branch `feature/cd8-crowd` (V3 crowding-death, all edits uncommitted).
Session handoff — captures the VPop/SMC campaign, the known-perfect calibration
that reframed everything, why PMC was abandoned, and the three structural misspecs
(with the literature check that sharpened the cd8_fc fix).*

## 1. The re-centering campaign (what moved and how)

Top-down VPop (`workflows/run_vpop.py`) reweights the prior-predictive cloud to the
observed across-patient population. Trajectory of τ² (misspecification, 0 = perfect)
and ESS-fraction as we re-centered:

| stage | move | τ² | ESS frac |
|---|---|---|---|
| diagnosis | — | 0.038 | 0.20% |
| easy wins | `rho_Treg_max`↓, `rho_Mac_max`↓, `rho_Thexh_max`↑, `k_NK_rec`↓ | 0.032 | 0.25% |
| IL-2 axis | `N_IL2_CD4` 8.2→3.35, `N_IL2_CD8` 5.9→8.0, `k_IL2_cons` 5e-11→1e-11 | 0.0222 | 0.78% |
| CD8 supply | `k_CD8_T_pro` 0.079→0.14, `k_CD8_death` 0.051→0.032 | 0.0215 | 1.0% |
| SMC auto (4 iters) | moment-match, ~40 params/iter | **0.0119** | **1.26%** |

Notes / lessons:
- IL-2 axis was the biggest single lever (CD8 up ~4.5×, CD4/Treg centered). Its anchors
  were overridden in the yaml ("try it, revert later" — user OK'd ignoring anchoring).
- CD8 first pass **overshot** (0.15×→2.75×); dial-back via 2-point interpolation landed
  0.85×. `k_CD8_T_pro` and `cd8_fc` are in tension (see §5c).
- `run_vpop.py` gained `--anchor-theta-hash` — the "newest-of-largest" pool resolver
  otherwise makes a fresh 10k pool lose to a stale 30k pool.

### The automated SMC loop — `workflows/recenter_smc.py`
ABC-SMC moment-match: fit VPop weights → update each param's prior to the weighted
log-θ (`new_mu = mu0 + η·(wmean−mu0)`, η=0.7, σ floor 0.8, **0.15σ denoise gate** ≈ the
weighted-mean SE at ESS~50), write yaml+CSV, re-sim, repeat. The 4-iter auto run drove
τ² 0.0215→0.0119 monotonically. A **retry** was added to its `resim()` (transient HPC
combine/download races killed an 8-iter run at iter 0). An 8-iter run is currently
resuming from recovery pool `68509a81317b`.

## 2. The known-perfect calibration — the finding that reframed everything

`scratchpad/known_perfect_now.py` on the best cloud `b6b80febe79b`:

| fit | ESS | τ² |
|---|---|---|
| our real fit, shrunk | 80 (**1.26%**) | 0.0119 |
| **perfect model, shrunk — the CEILING** | 6317 (**100%**) | 0.000 |
| perfect model, unshrunk — floor | 63 (0.99%) | 0.010 |

**Shrinkage IS wired** (known-perfect shrunk = 100%). But we are **nowhere near the
ceiling** — 1.26% of 100%. Our shrunk fit (1.26%) sits barely above the *unshrunk-perfect*
floor (0.99%), i.e. **the model's misspecification currently swamps the entire benefit of
the shrinkage.** ESS-vs-τ² is highly non-linear; we're on the steep part, so pushing τ²
down should make ESS climb *faster*, not plateau. Corrected an earlier wrong "near the
floor / it's just polish" read — there is real headroom.

Dropping the hard targets does **not** raise the ceiling (`scratchpad/drop_hard_targets.py`):
−urelumab −cd8_fc → ESS 80→**68** (τ² improves, ESS drops — τ² is average mis-centering,
ESS is weight concentration; fewer constraints let weights specialize harder). Confirms the
original greedy/LOO: no poison subset; it's *distributed* misspec. `n_obs` shrinkage already
neutralizes low-n `cd8_fc` (n=6).

## 3. PMC was validated as NOT worth building

`workflows/recenter_pmc.py --validate`: naive accumulation does **not** stack ESS. Union of
all 5 clouds → ESS 79; the two *best* clouds → ESS 79 — same as the single best (80). Early
clouds are dead weight after reweighting; **ESS is corner-volume-limited, not
sample-count-limited.** Correlation to exploit is modest (27 pairs |ρ|>0.3, max 0.6). So:
- More virtual patients = more sims at the *best* prior (ESS count scales with N).
- Better inference = lower τ² (keep re-centering).
- Don't build the full PMC engine.

## 4. Diagnostic method notes
- Cloud correlations = Spearman(θ_p, observable) on the restriction-filtered cloud.
- Trace = `scripts/trace_at_posterior_overlay.py --scenario gvax_neoadjuvant_zheng2022
  --t-end-days 21 --observables ...` (run copied to `/tmp/trace_run` so the SMC re-sim
  couldn't clobber `figures/sbi_multi` mid-trace).
- Run diagnostics unbuffered (`python -u`) — block-buffered stdout under nohup silently ate
  output.

## 5. The three structural misspecs

### (a) Day-21 immune percentages — NOT the denominator; per-population over-production
Every `_pct_nonLA_*_d21` observable is `numerator / nucleated_total_T`, and
`nucleated_total_T = cancer(C1+C_x) + all immune + all CAFs`
(`aggregate_observables_module.m:53`). Shared denominator, but sums to only ~15% (dominated
by cancer/CAF — not a closed simplex). Trace at gvax d21: composition **cancer ~35%,
CAF ~38%, immune ~13%** — plausible; the denominator is **not** grossly mis-sized.
Decisive tell: `cd8_pct` = 5.9% vs obs 8.0% (0.74×, **LOW**) while `treg_pct` 2.15× and
`m1/m2 tam` ~1.85× (**HIGH**) — *mixed directions on a shared denominator* can only be
**per-population over-production of Treg and macrophages.** Fix = re-center Treg/macrophage
abundance (the SMC is already doing this); tumor burden is fine.

### (b) Urelumab within-TLA CD137+ fraction — integrated-exposure latch
Observable `CD8_TLA_act/(CD8_TLA+CD8_TLA_act)`, obs median **0.83**, measured day 21;
urelumab is a **single dose at day 7** (14 d before readout). Agent-verified
(`core/modules/tla_module.m`):
- **Not** hard-capped — at drug saturation f = 0.91 (above target). `f_CD137_func`=0.24 is
  the *Tpex* fate-split, never touches CD8_TLA_act (clean negative on that hypothesis).
- Real cause: activation is driven by **instantaneous occupancy** `H_CD137_T`; by day 21 the
  day-7 dose has washed out to ~1/6 Cmax (t½ 5.4 d), and the activated state reverts with a
  ~6-day time constant, so the day-8 peak can't persist. f decays to ~0.34–0.5 by day 21;
  only the extreme (anchored) `k_CD137_act` tail reaches 0.83 → support-deficient.
- **Ceiling-formula bug:** `parameters_PDAC.m:686` + target YAML state the asymptote as
  `k_CD137_act/(k_CD137_act+k_CD137_deact+k_TLA_egress)` — **omits `k_TLA_release`** (=0.1,
  the largest loss, added later by the number-invariance work). Overstates the true ceiling.
- **Fix:** drive activation from **integrated drug exposure** (a latch), not instantaneous
  occupancy, so the peak persists to day 21. Sidesteps the `k_TLA_release`/number-invariance
  tension entirely (latch comes from the exposure integral, not from removing loss terms).

### (c) cd8_fc vaccine fold-change — in-TLA proliferation (reversing "decision 4")
`cd8_fc_nonLA_gvax_d21` is **unresponsive to every trafficking/chemokine/expansion param**:
`f_epitope_spread_CD4` +0.06, `k_CXCR3_rec` +0.04, `N_div_costim` +0.07, `k_CXCL9_sec` −0.01,
`q_CD8_T_in`/`CXCL12`/`K_C2_recruit` ≈0. The **only** driver is `k_CD8_T_pro` at **−0.48**
(negative — it raises baseline CD8, shrinking the fold; `cd8_density` and `cd8_fc` are in
direct opposition through it).

Trace (gvax d21): **V_T.CD8 (85.6M) ≈ 22× circulating V_C.CD8 (3.8M)**; delivery gates barely
closed (`H_vasc`=1.0, `H_CXCL12_Texcl`=0.23 → −23%). So the tumor CD8 pool is
**proliferation-dominated, not influx-dominated** — which is *why* nothing trafficking-side
moves the fold. (My "delivery is lossy" framing was wrong; the LN 4.4×→tumor 2.4× is dilution
of a thin vaccine-driven influx into a large locally-proliferated pool, not a pipe leak.)

Mechanism reality:
- The CXCR3/CXCL9 route exists (`chemotaxis_module.m:101`) and is **not** tumor-burden-gated
  (IFNγ→CXCL9→CXCR3, vaccine-responsive) — but negligible vs local proliferation.
- The model's **TLA** (`tla_module.m`) is GVAX-seeded but **deliberately has no
  proliferation** ("*decision 4: relabels existing cells, no new proliferation*"). It only
  sequesters/releases. `CD8_total_T = V_T.CD8+exh+pex+vic` (vicinity counts as non-LA bulk;
  `CD8_TLA`/`_act` excluded), and `CD8_vic ≈ 0` without urelumab. So under GVAX-alone the
  entire TLA apparatus adds **zero** amplification → no vaccine-driven CD8 anywhere.

**Literature check (Lutz et al. 2014, in Zotero key S4ALU5K8; Lei Zheng senior author = same
group as our `cd8_fc` data):** "Immunotherapy Converts Nonimmunogenic Pancreatic Tumors into
Immunogenic Foci of Immune Regulation." GVAX induces intratumoral **TLAs** with IFN-γ
upregulation and **Ki-67+ (proliferating) T cells within the aggregates**; TLA density
predicts survival. So in-situ, TLA-centered CD8 proliferation is **real and documented** —
and the model's "decision 4" contradicts it. That omission is the misspec.

**Fix (needs user's nod — reverses decision 4):** add a GVAX-gated in-TLA CD8 proliferation
reaction `V_T.CD8_TLA → 2 V_T.CD8_TLA` at rate `k_TLA_CD8_pro · a_TLA · (logistic cap)`,
progeny flowing to bulk non-LA `V_T.CD8` via the existing `k_TLA_release`. Vaccine-gated for
free (TLA only forms under GVAX → 0 at diagnosis → **decouples cd8_fc from baseline**, the
decoupling the user wanted). Anchor `k_TLA_CD8_pro` to the Lutz Ki-67-in-TLA fraction. Build:
edit `tla_module.m` + `parameters_PDAC.m`, then `make refresh-cpp` (**MATLAB**).

## 6. Pending decisions / next steps
1. **Confirm reversing "decision 4"** to add in-TLA CD8 proliferation (cd8_fc fix).
2. Build order: (b) urelumab integrated-exposure latch → (c) cd8_fc in-TLA proliferation →
   (a) Treg/macrophage abundance (SMC handling). All need `make refresh-cpp` except (a).
3. Let the 8-iter SMC loop run to **plateau** — where τ² bottoms tells us how much residual
   is structural (these three) vs centering.
4. Housekeeping: everything uncommitted on `feature/cd8-crowd`; every re-sim clobbers
   `figures/sbi_multi` (= promoted stage-2 run — restore before anything on main);
   `make parity` before merge; `submodel_priors.yaml` now has many lognormal-rewritten
   marginals from the SMC (copula block untouched — verified byte-identical, so correlations
   preserved).

## Reproduce (scratch, session `ae60179c`)
`known_perfect_now.py`, `drop_hard_targets.py`, `smc_dryrun.py`, `recenter_elasticity.py`,
`size_nil2cd4.py`, `size_all3.py`, `size_cd8_supply.py`, `miscentering_catalog.py`; workflow
modules `recenter_smc.py`, `recenter_pmc.py`; trace via `scripts/trace_at_posterior_overlay.py`.
