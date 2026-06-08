# Cytokine bulk-vs-local spatial-averaging audit

**Date:** 2026-06-08. **Trigger:** the IL-2 division-destiny fix (structural-outlier loop,
cd8_fc lead) corrects a spatial-averaging mismatch — the model senses a *bulk* well-mixed
`V_LN.IL2` through an EC50 (de Jong 1998, 0.21–0.54 nM) that was measured against the
concentration a cell actually *senses*. Per diffusion-consumption physics (Oyler-Yaniv 2017
*Immunity* PMID 28389069; Busse 2010 *PNAS* PMID 20133667), secreted cytokines self-assemble
into sharp local niches (tens of µm for IL-2) where the sensed concentration far exceeds the
bulk average. The user asked the right consistency question: **does this mismatch apply to
the model's other cytokines too?** This audit answers it before building the IL-2 fix.

## Method

The mismatch bites only where **two** conditions coincide:

1. **Dead operating point** — the model's bulk concentration sits far *below* the sensing
   EC50, so the Hill `c/(c+EC50)` is stuck near 0 and the channel is effectively off. (If the
   channel is mid-range or saturated, a spatial boost does little or nothing.)
2. **Steep niche** — the cytokine is avidly consumed / short-range, so the bulk average badly
   under-represents the local sensed concentration. (Long-range, weakly-consumed cytokines
   have bulk ≈ local; no correction needed even if the operating point is low.)

Axis 1 is measured here directly: I read the **realized Hill operating points** (the model
already computes `H_IL10`, `H_IL12`, `H_TGFb_*`, `H_ArgI_*`, `H_IL6_*`, `H_CXCL12_Texcl`,
`H_CCL5_Treg`, `H_IL1_eff`) at the diagnosis snapshot (t=0) across the 2000-draw
posterior-predictive cache (`cache/ppc_clinical/...clinical_progression...species_*.parquet`).
IL-2 and IFN-γ Hills are inlined, reconstructed from species + EC50. Axis 2 is the literature
diffusion-consumption length scale (qualitative).

**Caveat:** the available full-species dump is the older `multi_scenario_v4` posterior, not the
current MAF run. Absolute H values shift between runs (IL-2 is *worse* in current MAF, H≈1.6e-4
treated vs 0.063 here). Used for the **relative cross-cytokine ranking**, which is structurally
robust (set by EC50 choice + secretion/degradation balance), not the absolute numbers.

## Results — realized Hill operating points at diagnosis (median, n=1974)

| channel | H_med | regime | niche (axis 2) |
|---|---|---|---|
| **IL-2 division (inlined)** | **0.063** (1.6e-4 in current MAF) | **DEAD/low** | **steepest** (avid CD25 consumption, λ~tens µm) |
| H_IL10_phago | 0.019 | DEAD | long-range / shallow |
| H_IFNg→CXCL9 | 0.183 | low | long-range / shallow |
| H_IL12 → M1 | 0.242 | mid | moderate |
| H_IL1_eff | 0.248 | mid | moderate |
| H_IFNg→PD-L1 ind | 0.275 | mid | long-range / shallow |
| H_IL10 → APC/M2 | 0.347 | mid | long-range / shallow |
| H_CXCL12_Texcl | 0.777 | mid-high | moderate |
| H_ArgI_Teff / Treg | 0.93 / 0.94 | **SAT** | n/a (saturated) |
| H_IL6 (iCAF/M2/MDSC) | 0.92 | **SAT** | n/a (saturated) |
| H_CCL5_Treg | 0.955 | **SAT** | n/a (saturated) |
| H_TGFb (Teff/APC/generic) | 0.97–0.99 | **SAT** | n/a (saturated) |

## Verdict — IL-2 is the unique case; build IL-2 only

**IL-2 is the only channel where both axes max out:** dead operating point AND the steepest
physical niche (it is *the* avidly-consumed short-range cytokine — the reason Oyler-Yaniv and
Busse studied IL-2 specifically). Everything else falls into one of three benign buckets:

- **Saturated (TGF-β, IL-6, arginase, CCL5):** bulk ≫ EC50. The *opposite* problem; a synaptic
  boost is inert (Hill already ≈1). If anything these are candidates for the reverse question
  (are the bulk pools too high?), unrelated to spatial averaging.
- **Mid-range / responsive (IL-12, IL-1, CXCL12, IL-10→APC, IFN-γ→PD-L1):** bulk ≈ EC50, the
  Hill is doing its job. Correction would be small and there is no failing target demanding it.
- **Low but long-range (IL-10→phago H=0.019, IFN-γ→CXCL9 H=0.18):** the operating point is
  low, but these are diffuse, weakly-consumed cytokines — bulk ≈ local, so the low H reflects
  a genuinely low TME concentration, not a spatial-averaging artifact. They are also
  suppressive/regulatory axes with no failing target that boosting them would fix.

So the dead-channel-from-spatial-averaging pathology is **not** widespread — it is specific to
IL-2. A blanket per-cytokine spatial factor would be inert for the saturated majority and
unjustified (no evidence, no failing target) for the rest. **Proceed with the IL-2 fix only**
(both division-destiny hills `N_aT` + `N_aTh`; consumption stays bulk mass-balance).

## Logged follow-up (not for this loop)

If a future failing target points at a mid-range channel, re-check its niche steepness before
reaching for a spatial factor. The saturated channels (TGF-β especially, H≈0.98) are worth a
separate look on the *magnitude* axis (is the bulk TGF-β pool calibrated too high?) — that is a
secretion/degradation question, not a spatial one, and out of scope here.
