# M2:M1 ratio bottleneck — numerical flux analysis (2026-04-22)

Context: the `m2_m1_ratio_range` qualitative bound (literature [1, 5] in PDAC) fails
at 10.95 post-PR (f_active_TGFb + averaged polarization + test reframe), barely
moving from the 11.6 observed pre-PR. This note captures the flux-level analysis
that identifies the actual rate-limiting mechanism and ranks candidate submodel
targets for the next maple extraction pass.

## Reaction inventory (macrophage compartment)

From `core/modules/macrophage_module.m`:

- **Recruitment (M1 only):**
  `rate = k_Mac_rec × V_T × CCL2 / (CCL2 + CCL2_50)`
- **Natural death (both):**
  `rate = k_Mac_death × Mac_M{1,2}`
- **Eradication clearance (both):**
  `rate = k_cell_clear × Mac_M{1,2} × K_C2_recruit / (C_total² + K_C2_recruit)`
  (negligible at diagnosis — `K_C2_recruit / C_total² ≈ 1.3e-11`)
- **M1→M2 polarization (averaged Hill, this PR):**
  `rate = k_M2_pol × Mac_M1 × (H_TGFb + H_IL10 + H_IL6_M2) / 3`
- **M2→M1 reverse polarization (OR-gate retained):**
  `rate = k_M1_pol × Mac_M2 × (1 − (1−H_IL12)(1−H_IFNg))`

M2 has **no direct recruitment** — all M2 comes from M1→M2 polarization. M1 has
recruitment plus reverse polarization from M2.

## Numerical flux balance at diagnosis (stage-1 posterior medians)

```
Mac_M1 IN:
  recruitment     = 1.09e7  (99.5%)
  M2→M1 reverse   = 5.9e4   (0.5%)     [H_IL12=7e-4, H_IFNg=4e-4 → reverse factor 1.1e-3]
Mac_M1 OUT:
  M1→M2 polariz.  = 2.15e7  (95.1%)   [avg_H = 0.648]
  natural death   = 1.10e6  (4.9%)
  eradication     = ~0
  imbalance       = −107% of IN  (M1 declining; sim not at SS)

Mac_M2 IN:
  M1→M2 polariz.  = 2.15e7  (only source)
Mac_M2 OUT:
  natural death   = 1.21e7  (99.5%)
  M2→M1 reverse   = 5.9e4   (0.5%)
  eradication     = ~0
  imbalance       = +44% of IN  (M2 growing; sim not at SS)
```

## The diagnosis snapshot is NOT at macrophage equilibrium

`evolve_to_diagnosis` stops when tumor hits target size (~3.2 cm diameter). That
hit is faster than macrophage equilibration, so the diagnosis snapshot is
mid-transient. This matters because:

- **Observed M2:M1 = 10.95** (mid-transient value)
- **Analytic steady-state M2:M1 = k_M2_pol × avg_H / k_Mac_death**
  (derived by setting `d[M2]/dt = 0` and dropping the negligible reverse term)
  - With stage-1 medians: `0.233 × 0.648 / 0.0077 = 19.5`

So if we let the simulation run longer, M2:M1 would rise to ~20, not 11. The
bound failure is worse than it appears on the cached snapshot.

## What stage-1 posteriors actually did to the equilibrium ratio

| Parameter | Default | Stage-1 median | Δ | Effect on M2:M1_SS |
|---|---|---|---|---|
| `k_M2_pol` | 0.1 /day | **0.233** | +133% | M2:M1 ×2.33 |
| `k_Mac_death` | 0.02 /day | **0.0077** | −61% | M2:M1 ÷0.39 (=×2.60) |
| `IL10_50` | 0.008 nM | **7.22** | +900× | H_IL10: 0.97 → 0.035 |
| `IL6_50_M2` | 0.014 nM | 0.124 | +9× | H_IL6_M2: 0.989 → 0.91 |
| `TGFb_50` | 0.07 nM | 0.031 | −56% | H_TGFb: 0.995 → 0.998 |
| **avg_H** | 0.986 | **0.648** | −34% | M2:M1 ×0.66 |
| **prefactor `k_M2_pol / k_Mac_death`** | 5.0 | **30.3** | +507% | M2:M1 ×6.1 |
| **M2:M1_SS analytic** | ~5 (at defaults) | **~20** (stage-1) | +307% | |

**The IL-10 Hill shift (0.97 → 0.035) was ~3× less powerful than the
k_M2_pol × k_Mac_death pre-factor shift (×6) in the opposite direction.** Stage-1
made the ratio worse, not better. The improvement on paper from the IL-10
submodel target posterior was cancelled by the two polarization-dynamics
parameters (which have no submodel anchors) drifting to satisfy other
observables.

## Why this happened: identifiability gap on macrophage population dynamics

The current `m1_m2_ratio_PDAC_deriv001.yaml` target constrains the **ratio**, but
not absolute M1 or M2 counts. NPE has multiple degrees of freedom to satisfy
ratio targets:

- Lower `k_Mac_rec` + lower `k_Mac_death` → lower M1 and M2, same ratio
- Higher `k_M2_pol` + lower `k_Mac_death` → higher ratio (but ratio-target absorbs)
- Lower `IL10_50` → more polarization → higher ratio (but absorbed)

Without **separate M1 and M2 density targets**, the posterior explores this
degeneracy freely, and `k_M2_pol` and `k_Mac_death` drift into regions that
produce very high equilibrium ratios — only the mid-transient nature of the
diagnosis snapshot keeps them looking reasonable.

## Parameters that need submodel targets — priority-ranked

Ranked by leverage on M2:M1 equilibrium × current lack of constraint.

### Priority 1 — `k_Mac_death`

**What it is:** natural death rate of tumor-infiltrating macrophages (both M1 and M2)
in the absence of eradication clearance. Units: `1/day`.

**Why it matters:** appears in denominator of `M2:M1_SS = k_M2_pol × avg_H / k_Mac_death`.
Stage-1 pushed it to 0.0077 (half-life ~90 days — unreasonably long for TAMs).
Needs to land near 0.02–0.1 /day to keep the ratio in [1, 5].

**No submodel target currently exists.** Parameter is prior-only
(`k_Mac_death` in `pdac_priors.csv`, lognormal, median 0.02 /day).

**What maple should extract:**
- **Assay type:** in vitro survival / apoptosis assay or in vivo turnover by BrdU/Ki67
- **Ideal experimental system:** primary bone-marrow-derived macrophages (BMDMs)
  or human peripheral blood monocyte-derived macrophages (MDMs) cultured without
  survival factors, or in vivo TAM labeling studies (fluorescent dilution, BrdU
  chase).
- **Observable:** % viable cells over 1–7 days in vitro, or half-life in vivo
  (hours to days)
- **Literature anchors to search:**
  - Italiani & Boraschi 2014 — human MDM survival curves
  - Geissmann 2010, 2013 — monocyte / macrophage turnover reviews
  - Davies & Taylor 2015 — tissue macrophage lifespan measurements
  - Jenkins 2011 — in vivo macrophage self-renewal vs. recruitment
  - PDAC-specific: Zhu 2017 (PDAC TAM depletion studies; CSF1R blockade kinetics
    give death-rate inferences)
- **Submodel structure:** exponential decay of cell population in the absence of
  proliferation / recruitment. Single-parameter fit:
  `N(t) = N_0 × exp(−k_Mac_death × t)`
  with nuisance priors on initial conditions and culture-condition factor.
- **Expected range:** 0.05–0.3 /day (half-life 2–14 days) based on Davies 2015
  and Geissmann 2010.

### Priority 2 — `k_M2_pol`

**What it is:** rate constant for M1→M2 polarization under maximal cytokine drive.
Units: `1/day`. Sets the ceiling on polarization flux.

**Why it matters:** appears in numerator of `M2:M1_SS`. Stage-1 pushed to 0.233
(4× default), likely driven by the ratio target needing a high polarization
rate to compensate for the IL-10 Hill drop. No submodel target constrains it.

**What maple should extract:**
- **Assay type:** in vitro polarization time-course where M1-polarized BMDMs or
  M0 macrophages are exposed to IL-4 / IL-13 / IL-10 / TGF-β (separately or in
  combination) and CD206+, Arg1+, or CD163+ fraction is tracked over 24–72h
- **Ideal system:** murine BMDMs (Mantovani lab standard) or human MDMs (Martinez
  & Gordon 2014 repertoire). Choose the protocol that uses TGF-β+IL-10 (not
  IL-4/IL-13) for PDAC relevance — the model's drivers are TGF-β and IL-10.
- **Observable:** fractional M2-marker+ cells vs. time, under saturating cytokine
  drive.
- **Literature anchors:**
  - Martinez & Gordon 2014 — M1/M2 polarization review with rate inferences
  - Mantovani 2013 — TAM polarization kinetics
  - Sica & Mantovani 2012 — polarization reversibility and timescales
  - Xue 2014 — comprehensive human MDM polarization dataset (24–72h time courses
    under 29 different stimuli)
- **Submodel structure:** M1 → M2 first-order transition with saturating Hill on
  stimulant. `d[M2]/dt = k_M2_pol × M1 × H_stim − k_Mac_death × M2`. Fit both
  `k_M2_pol` and `k_Mac_death` jointly — high identifiability when the time
  course captures both phases.
- **Expected range:** 0.05–0.5 /day from Xue 2014 time courses (full polarization
  typically visible by 24–48h).

### Priority 3 — IL-6 tissue concentration in PDAC

**What it is:** in vivo `V_T.IL6` concentration (interstitial fluid / tissue
homogenate). Units: nM (or pg/mL; MW 23 kDa).

**Why it matters:** current IL-6 = 1.28 nM gives `H_IL6_M2 = 0.91` even with the
raised stage-1 `IL6_50_M2 = 0.124 nM`. Forcing IL-6 down (e.g. <0.1 nM) would
drop H_IL6_M2 into the graded band, reducing `avg_H` from 0.648 to ~0.35 and
cutting equilibrium M2:M1 by ~2×.

**No full-model or submodel target currently pins IL-6 operating point.**

**What maple should extract:**
- **Assay type:** ELISA on PDAC tumor lysate, interstitial fluid, or portal-vein
  serum
- **Ideal system:** human PDAC clinical specimens with matched normal pancreas
  control
- **Observable:** IL-6 concentration (pg/mL or nM) in tumor vs. normal
- **Literature anchors:**
  - Mace 2013 PDAC (PMID: 23479380) — tumor IL-6 ELISA, stromal compartment
  - Feng 2018 PDAC — serum + tissue IL-6
  - Bellone 2006 — PDAC serum IL-6 clinical correlation
  - Holmer 2014 — IL-6 in PDAC tumor microenvironment review
  - Padoan 2019 — PDAC IL-6 review (secondary but good synthesis)
- **Target structure:** full-model CalibrationTarget on `V_T.IL6`, not a submodel
  target — constrains the steady-state operating point.
- **Expected range:** 10–500 pg/mL in tumor homogenate (~0.5–22 pM at the low
  end to ~20 nM at the high end). **Bounds the concentration, not the EC50.**

### Priority 4 — `k_Mac_rec`

**What it is:** monocyte recruitment rate to tumor (per mL per day). Units:
`cell / (mL × day)`. Currently no submodel target — prior-only, median 4.5e5.

**Why it matters:** dominates M1 in-flux (99.5% at diagnosis). Scales M1 and M2
populations together (same ratio, different absolute counts).

**What maple should extract:**
- **Assay type:** CCL2/CCR2-knockout or anti-CCL2 blockade experiments in PDAC
  mouse models, measuring TAM density reduction over time
- **Observable:** % reduction in TAM density with CCL2 pathway blockade,
  time-course of monocyte infiltration after adoptive transfer
- **Literature anchors:**
  - Mitchem 2013 — CCR2 inhibition in PDAC
  - Nywening 2016 — CCR2 blockade clinical PDAC
  - Sanford 2013 — CCL2 antibody PDAC preclinical
  - Qian 2011 — general CCL2/CCR2 tumor recruitment
- **Submodel structure:** CCL2-driven recruitment with saturation. Measure
  TAM density rise in response to defined CCL2 level, or inferred from
  knockout drop.
- **Expected range:** hard to bound tightly; 1e5–1e6 cells/(mL·day) is
  plausible.

### Priority 5 — full-model M1 and M2 density targets (not submodel)

These are full-model CalibrationTargets but deserve mention because they close
the identifiability gap that `m1_m2_ratio_PDAC` leaves open.

**What maple should extract:**
- Multiplex IHC papers reporting **CD163+CD68+ (M2-like) and CD86+CD68+
  (M1-like)** absolute densities per mm² in PDAC, not just ratios.
- Literature anchors: Bailey 2024, Kurahara 2011 (CD68 / CD163 absolute
  densities), Di Caro 2016, Liu 2017 PDAC TAM phenotype.
- Output: two separate CalibrationTargets (`m1_density_baseline_PDAC`,
  `m2_density_baseline_PDAC`) in `calibration_targets/baseline_no_treatment/`.

## Connection to the f_active_TGFb lever

`f_active_TGFb` (this PR's one new parameter) also contributes to `avg_H` via
`H_TGFb`. At default `f_active = 0.1`, TGFb = 14.2 nM → H_TGFb = 0.998 (fully
saturated, contributes 1/3 to avg_H at max). If joint NPE drops `f_active` to
0.001, TGFb = 0.14 nM → H_TGFb = 0.67, making `avg_H = (0.67 + 0.035 + 0.91)/3
= 0.54`. This alone gets M2:M1_SS from 19.5 to `0.233 × 0.54 / 0.0077 = 16.3` —
a 17% drop but still way off [1, 5].

Combined with a k_Mac_death submodel target pulling the death rate back up to
0.02, M2:M1_SS would reach `0.233 × 0.54 / 0.02 = 6.3` — close to the upper
band.

**Bottom line: both `avg_H` and the `k_M2_pol / k_Mac_death` prefactor need to
move. Neither lever alone is enough.** Priority 1 (`k_Mac_death` submodel
target) is the single highest-leverage extraction.

## Recommended maple extraction order for next session

1. **`k_Mac_death`** — survival kinetics of BMDMs / MDMs. 1–2 paper extractions
   via staged pipeline. Expected range 0.05–0.3 /day.
2. **`k_M2_pol`** — M0/M1 → M2 polarization time-courses under TGF-β+IL-10
   stimulation. Xue 2014 is the likely anchor; confirm with newer PDAC-focused
   literature.
3. **IL-6 tissue concentration** — ELISA on PDAC lysate from Mace 2013 or
   Feng 2018. Full-model CalibrationTarget, not submodel.
4. **M1 and M2 density (absolute, not ratio)** — multiplex IHC from Bailey
   2024 etc. Full-model CalibrationTargets.
5. **`k_Mac_rec`** — lower priority since the ratio is insensitive to it; but
   useful for absolute densities. CCL2/CCR2 blockade literature.

After any of these land, re-run `scripts/parameter_audit.py --invalidate
<param>` to see how the new target moves the posterior median, then re-run
the MATLAB qualitative helper to see how `M2:M1` responds at the diagnosis
snapshot.
