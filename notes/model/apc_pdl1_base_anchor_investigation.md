# APC_PDL1_base is not the reason H_PD1_APC saturates

**Date:** 2026-07-14
**Context:** PR #248 wires the previously-dead `H_PD1_APC` into the CD28 costimulation
term at the CD8:DC priming synapse. It was blocked pending a real anchor for
`APC_PDL1_base` (baseline PD-L1 molecules per mature DC), currently an unanchored legacy
value of 8e4 molecules/cell. The suspicion in `notes/targets.csv` was that 8e4 is far too
high — it places the priming synapse ~15x above `PD1_50`, saturating `H_PD1_APC` at ~0.99
and turning a graded checkpoint into an on/off switch — and that a proper anchor would pull
it down and un-saturate the gate.

**That suspicion is wrong. The literature supports 8e4, if anything says it is on the low
side, and re-anchoring `APC_PDL1_base` will not un-saturate `H_PD1_APC`.**

## What the data says

The one clean absolute-count source is Rieckmann et al. 2017 (*Nat Immunol*,
DOI 10.1038/ni.3693), a copy-number proteomics study of primary human immune cells
(MS whole-cell proteome converted to copies/cell via the proteomic ruler). From the
deposited Supplementary Table 6 (`CD274` row, pulled directly rather than read off a
figure), activated human myeloid DCs carry:

| donor | CD274 copies/cell |
|---|---|
| mDC_01 | 148,572 |
| mDC_02 | 368,431 |
| mDC_03 | 154,066 |
| mDC_04 | 248,736 |

Geometric mean **214,000 copies/cell** (log-SD 0.43, n = 4). Resting/steady-state mDCs are
**below detection (0 in all four donors)**, and the maturation stimulus is LPS + R848
(TLR4 + TLR7/8), 12 h.

Mayoux et al. 2020 (*Sci Transl Med*, DOI 10.1126/scitranslmed.aav7431) independently
agrees qualitatively: on both peripheral and tumor-associated cDCs, PD-L1 by specific
antibody binding capacity is "~20-fold higher than B7.1," and PD-L1 is far more abundant on
DCs than on tumor cells. (Its Fig 2B gives per-donor absolute *surface* SABC on iDC and
mDC for 8 donors — the ideal anchor — but requires figure digitization; see below.)

So mature DCs really do carry far more PD-L1 than cancer cells. The analogous cancer-cell
parameter `C1_PDL1_base` is ~4,800 molecules/cell (Zhang 2022 / Liang 2018). The 17x
DC:cancer ratio the model already encodes is biologically real, not a legacy error.

## Why 8e4 is consistent, not too high

Rieckmann measures **total cellular copies**, whereas the model wants **surface** molecules.
8e4 surface out of ~214,000 total implies a surface fraction of **0.37** — an entirely
ordinary value for a type-I transmembrane protein. So the current value sits comfortably
inside what the proteomics implies; it is not inflated.

## The gate stays saturated regardless

`H_PD1_APC` is a Hill (n = 2) on the synapse PD-L1 density `APC_PDL1_base / A_APC` against
`PD1_50` (= 6 molecules/um^2, separately anchored to Jafarnejad 2019), with `A_APC` = 900 um^2:

| `APC_PDL1_base` | synapse density | multiple of PD1_50 | `H_PD1_APC` |
|---|---|---|---|
| 4,800 (cancer-cell value) | 5.3 mol/um^2 | 0.9x | 0.44 |
| **80,000 (current)** | 88.9 mol/um^2 | 14.8x | **0.9955** |
| 214,000 (Rieckmann total) | 237.8 mol/um^2 | 39.6x | 0.9994 |

To bring `H_PD1_APC` down into a graded regime (say 0.4-0.6, where nivolumab could actually
modulate it) you would need the synapse density near `PD1_50` — i.e. `APC_PDL1_base` around
5,000, the cancer-cell level. The DC literature is a full order of magnitude above that in
every source. **No defensible anchor for `APC_PDL1_base` lands the gate off saturation.**

## What this means for PR #248

The saturation of `H_PD1_APC` is not a wrong-value problem in `APC_PDL1_base`. It is a
structural feature of how the priming-synapse occupancy is computed. If a graded PD-1
priming checkpoint is the goal, the levers are elsewhere:

- **`PD1_50`** — the half-maximal complex density. It is currently anchored only by
  Jafarnejad 2019 (value 6); the separate `PD1_50_takehara2021` submodel target argues the
  intrinsic complex-density threshold is actually in the *tens* of molecules/um^2, which
  would itself raise the operating point but still not off saturation at these ligand
  densities.
- **`A_APC`** — the DC surface area (900 um^2) that dilutes the molecule count to a density.
  The relevant quantity for priming is arguably not whole-cell surface area but the
  **synapse footprint**: only the PD-L1 within the ~1-10 um^2 contact patch engages, not the
  whole-membrane pool. The model currently spreads all of `APC_PDL1_base` over the entire
  900 um^2 and then compares to `PD1_50`; a footprint-based formulation would change both
  the numerator geometry and the comparison.
- The **Hill exponent / competitive-binding structure** — `H_PD1_APC` uses a bare
  density/EC50 Hill, whereas `PD1_50_takehara2021` models the synapse via explicit
  competitive 2D binding of PD-1 to PD-L1/PD-L2. The two are not the same functional form.

Bottom line: the extraction that would "unblock #248" by re-anchoring `APC_PDL1_base` does
not exist, because the premise is false. #248 needs a decision about the synapse-occupancy
*formulation* (footprint vs whole-cell area, and which EC50), not a better ligand count.

## Extraction status

The Mayoux Fig 2B target — per-donor absolute *surface* PD-L1 SABC on iDC and mDC (n = 8) —
is still worth building: it would replace the unanchored 8e4 with a real, in-state
measurement and give the maturation fold-change, even though it will not change the
qualitative saturation story. It is **deferred** pending WebPlotDigitizer digitization of
Fig 2B (PD-L1 panel, individual dots for iDC and mDC; y-axis = specific antibody binding
site, 10^3). It will anchor `APC_PDL1_base` cleanly but does **not** constrain `r_PDL1_IFNg`
(=6.0): Mayoux matures via LPS/TLR4 and Rieckmann via LPS+R848, neither is an IFN-gamma
dose-response, and no absolute-count IFN-gamma titration on DCs was found.

## Provenance

- Rieckmann et al. 2017, *Nat Immunol* 18(5):583-593, DOI 10.1038/ni.3693, PMID 28263321.
  Supplementary Table 6 (protein copy numbers), `CD274` row, mDC activated columns.
- Mayoux et al. 2020, *Sci Transl Med* 12(534):eaav7431, DOI 10.1126/scitranslmed.aav7431,
  PMID 32161104. Main-text Fig 1B/2B and Table S1.
- Model quantities from `parameters/parameters_PDAC.m` (`APC_PDL1` = 8e4, `A_APC` = 900,
  `PD1_50` = 6, `n_PD1` = 2, `C1_PDL1` = 4.8e3) and `core/modules/checkpoint_module.m`.
