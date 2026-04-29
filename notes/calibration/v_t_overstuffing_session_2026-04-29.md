---
date: 2026-04-29
status: Torphy2018 excluded; submodel f_stroma_max posterior 2.43 -> 1.40; multi-target tension fully diagnosed; structural fix proposals queued
related: caf_cancer_coupling_2026-04-28.md (parent), ecm_anchor_audit_2026-04-28.md, untreated_tension_analysis_2026-04-28.md, GitHub #93
branch: feature/ecm-anchor-audit-issue-93
commits: 26dc04f
---

# V_T over-stuffing session — 2026-04-29

## TL;DR

Walked the chain from "is the over-stuffing because anchors come from wrong tissue context?" to "the multi-target tension is mathematically forced by the V_T volume rule + observable formulations, regardless of priors." Specifically:

1. (b) **Cell-density anchors are PDAC-correct**, not healthy-pancreas-derived. Refuted hypothesis.
2. (d) **`k_myCAF_prolif` isn't the lever.** Trace at 6× lower rate barely moved stromal_fraction (0.955 → 0.920) because CAF subtype interconversion + shared `aPSC_total` carrying-cap denominator buffer total CAF count. The shared-niche denominator is partly a model artifact (literature supports plastic iCAF/myCAF interconversion under signal gradients but does NOT support apCAFs filling in for myCAF loss).
3. (e) **Smoking gun in `f_stroma_max` calibration.** Torphy2018's forward model is identity (`f_stroma_max = TSD/(1−TSD)`) without the 0.3× CAF-fraction-of-stroma correction the YAML's own text mandates. Was pulling the joint Ogawa+Torphy posterior to 2.43 (~8× above Ogawa-alone prior-median value of 0.285). Moved to `excluded/`. Joint posterior 2.43 → **1.40**, σ 0.62 → 0.71, 90% CI [0.88, 6.71] → [0.45, 4.65].
4. **Hwang2008 audit:** under-fits by ~100× because the algebraic forward model misses CAF proliferation during 8 weeks, ECM mass contribution, and is linear when Hwang's data is sublinear (1.78× mass for 5× HPSC input). Under-fit is uniform → likelihood adds no information → `k_stroma_support` posterior is essentially Xu2010 alone, pinned at 1.05. Removing Hwang wouldn't move things; the formula mismatch makes the data uninformative either way.
5. **SBI run on baseline_no_treatment** with new submodel composite produced marginal prior-CI shifts only:
   - stromal_fraction: [0.891, 0.996] → [0.87, 0.996] (lower edge -0.021)
   - vegf, tam_density, cdc2_density: < 5% change
   - **Reachability of stromal_fraction in prior tail: 4.27% (156/3650 samples)**, max joint reach 18/22 targets. Bengtsson IS reachable, just not at the median.

The remaining residual tension is **structural** — encoded in the V_T volume rule + observable denominators — not addressable by further submodel-target work alone.

## The structural tension, formally

### Setup

- `evolve_to_diagnosis` runs until tumor diameter = 3.2 cm → **V_T at diagnosis is fixed at 17.25 mL** by construction.
- Cancer cells contribute `C1 × vol_cell / Ve_T` to V_T. CAFs and collagen contribute the rest.
- Stromal_fraction observable: `1 − C1·vol_c/V_T`. With V_T fixed, this is a pure function of C1.
- VEGF total: `k_vas_Csec × C_total + small terms from myCAFs/macs`. Cancer dominates at biological VEGF concentrations.
- Density observables (TAM, cDC2, etc.): `density = total_immune_cells / tumor_area_section`, where `tumor_area_section = C1 × area_per_cell / cellularity_constant`. Total immune cells = `M0 × V_T` (M0 = calibrated PDAC homeostatic density per V_T). With V_T fixed, total immune cells is fixed.

### The core conflict

To match Bengtsson stromal_fraction 0.668: C1 must be **2.21e9** (vs current 0.30e9 at fs=5/ks=1; 7.4× short).

Increase C1 by 7.4× while V_T is held at 17.25 mL implies:

| Observable | Direction | Why | Magnitude |
|---|---|---|---|
| stromal_fraction | ✅ approaches Bengtsson | mathematical | -0.29 |
| VEGF | ❌ scales linearly with C1 | `k_vas_Csec × C_total` | 7.4× *worse* (was already 50× overshoot at default) |
| TAM density | ✅ approaches obs | total_M ≈ const ÷ tumor_area ∝ 1/C1 | -7.4× (close to obs) |
| cDC2 density | ❌ undershoots obs | same scaling, but obs is high | -7.4× |
| Other density obs (cdc1, cd8, treg, mdsc) | mixed | depend on whether obs is high or low vs current | various |

**Empirical check via single-sim trace** (Section "Trace probes" below) at fs=1.4/ks=2.6 (best case within new submodel prior CI):
- stromal_fraction 0.955 → **0.861** ✓ (just at upper Bengtsson CI)
- VEGF 6980 → **19823** ❌❌
- TAM density 267 → **96** ✓ (close to obs 120)
- cDC2 density 0.36 → **0.12** ❌ (further below obs 1.82)

### Why no (fs, ks) point can satisfy all

Cancer count C1 is a single scalar. Each observable is a function of C1 (with other parameters held). The functions are monotone in *opposite directions* for stromal_fraction vs VEGF/cDC2_density. With V_T pinned by `evolve_to_diagnosis`, there's no degree of freedom to break the conflict by tuning fs or ks.

The conflict isn't between fs and ks — it's between the **mathematical structure of the observables and the model's V_T constraint**.

## Three structural fixes (ranked by leverage and risk)

### #1 — Re-anchor `k_vas_Csec` (cancer VEGF secretion rate)

**Lowest risk, highest immediate leverage on VEGF tension.**

Default model gives 6980 pg/mL VEGF at fs=5/ks=1 vs obs 145 pg/mL. **50× overshoot at default.** This isn't a CAF/cancer balance issue — it's a per-cancer VEGF secretion rate that's too high. Even at correct cellularity, `k_vas_Csec` would need to drop ~50× to match obs.

**Action:** extract a submodel target on PDAC cancer-cell VEGF secretion rate (pg/cell/day or similar). Likely available from in vitro PDAC cell line conditioned-media VEGF assays (BxPC3, PANC-1, MIA PaCa-2 typical). The 50× overshoot is so large it's a separate issue from the V_T over-stuffing — should be fixed regardless.

**Caveat:** if VEGF is mostly degraded fast, the steady-state concentration depends on `k_vas_sec / k_vas_deg`. Both rates need anchoring. Could be a coupled submodel target (secretion + half-life from same study).

### #2 — Decouple density-observable denominator from C1

**Medium risk (changes observable formulas), high leverage on density flag direction conflict.**

Currently:
```python
tumor_area_section = C1 * area_per_cell / cellularity_fraction  # purely C1-derived
density = total_immune / tumor_area_section
```

The implicit assumption is that the SECTION area observed in mIHC is determined by cancer cell count at fixed cellularity. That's reasonable for cancer-rich regions but wrong at the whole-tumor scale where stroma + ECM dominate area.

**Alternative formulations:**

A. **V_T-derived geometric:** `tumor_area_section = (V_T × section_thickness)^(2/3)` — section area as the cube-root-power of total volume. Treats V_T as a sphere, takes cross-section at thickness slice.

B. **V_T linear:** `tumor_area_section = V_T / section_thickness` (assuming sample thickness known). For section-thickness 5 µm = 5e-4 cm and V_T 17.25 cm³: tumor_area = 17.25 / 5e-4 = 34500 cm² = 3.45e6 mm². But this is total area sliced into many sections — IHC actually samples a SUBSET. So scale by sample_fraction.

C. **Hybrid with explicit cellularity coupling:** `tumor_area_section = (C1 × v_c + collagen/rho_c + caf_volume + ...) / section_thickness × shape_factor`. Use the actual model V_T composition to derive a section area.

The cleanest option is (A) since the simulator already exposes V_T directly; section_thickness is set per source paper. Density would become V_T-derived (geometric), not C1-derived.

**Effect:** `density ∝ M0 × V_T / V_T^(2/3) = M0 × V_T^(1/3)`. With V_T fixed at diagnosis, density is constant in C1 — no C1-direction conflict with stromal_fraction.

This requires coordinated edits across all density observable YAMLs (cdc1, cdc2, cd8, treg, mdsc, tam, total_til, cd4_helper). Per memory `feedback_unit_conversion_inputs`, store thicknesses in section_thickness_um as `direct_measurement` from each paper, convert in code.

### #3 — Re-think cancer carrying-capacity formula

**Highest risk (model architecture change), highest leverage on the rate-race that drives V_T composition.**

Per Section 5.3 of `caf_cancer_coupling_2026-04-28.md`, the rate-race during evolve_to_diagnosis (k_myCAF_prolif 0.15/d × 537d ≫ k_C1_growth 0.01/d × 537d) drives CAF saturation before cancer reaches its cap. The current formula:

```
C_max = (V_T.K + k_stroma_support × aPSC_total) × (1 − phi_collagen / (phi_collagen + phi_col_50_Kmax))
```

Has cancer cap as a *function* of CAF count. That's biologically sensible (CAFs provide niche), but creates a circular dependency: CAFs need cancer (`f_stroma_max × C_total`), cancer needs CAFs (`k_ss × aPSC_total`). Stable point depends on growth-rate ratio.

**Alternative:** make C_max V_T-based, not CAF-based:
```
C_max = K_max_density × V_T × ECM_factor
```
where `K_max_density` is a per-volume packing constant (cells per mL of available space). This is the cellular-fluid-mechanics view: cancer cells fill V_T up to a packing limit, regardless of CAFs.

Pros: removes circular dependency; cancer can reach Bengtsson cellularity without needing CAFs to "support" it; growth dynamics simpler.

Cons: loses the biological story that desmoplastic stroma supports cancer growth (which has experimental support in PDAC — Hwang2008, Xu2010, despite formula bugs). Could blend the two: `C_max = K_max_density × V_T × ECM_factor × f(CAF_paracrine)` where f is a saturating gain factor (Hill on CAF count, plateaus at f=1 for high CAFs).

This is a substantial code change. Best done after seeing whether #1 and #2 close the tension empirically.

## What was committed

- `26dc04f` Move Torphy 2018 to excluded/; f_stroma_max joint posterior 2.43 -> 1.40

## Current OUTSIDE flag prior-CI state (post-Torphy)

| Observable | obs | 90% prior CI | Reachability |
|---|---|---|---|
| stromal_fraction | 0.668 | [0.87, 0.996] | 4.27% (reachable in tail) |
| vegf_tissue | 145 | [283, 4770] | (not in joint reach top-10) |
| cdc2_density | 1.82 | [4.98, 242] | 26.8% |
| tam_density | 120 | [339, 23600] | 15.7% |

Joint reachability: median 9/22 targets per sample (40.9%); max 18/22; **no sample satisfies all 22**.

## Trace probes from this session

XMLs at `/tmp/kmycaf_trace/`. Recipe matches §7 of `ecm_anchor_audit_2026-04-28.md`.

### k_myCAF_prolif sweep (option d)
| k_myCAF | t_diag | C1 (×10⁹) | CAF total (×10⁹) | myCAF | iCAF | apCAF | stromal |
|---|---|---|---|---|---|---|---|
| 0.150 (default) | 537 | 0.301 | 1.283 | 1.183 | 0.061 | 0.040 | 0.955 |
| 0.075 | 617 | 0.347 | 1.256 | 1.115 | 0.088 | 0.053 | 0.948 |
| 0.050 | 715 | 0.398 | 1.236 | 1.037 | 0.126 | 0.073 | 0.941 |
| 0.025 (6× lower) | 1011 | 0.537 | **1.262** | 0.836 | 0.247 | 0.179 | 0.920 |

Note total CAF count stays roughly constant — interconversion + shared `aPSC_total` denominator compensate.

### (fs, ks) probe at submodel posterior region
| fs | ks | t_diag | C1 (×10⁹) | CAF total | stromal | VEGF (pg/mL) | TAM density |
|---|---|---|---|---|---|---|---|
| 5.0 | 1.0 (default) | 537 | 0.301 | 1.283 | 0.955 | 6980 | 267 |
| 1.0 | 1.0 | REJECTED | — | — | — | — | — |
| 1.4 | 1.05 (submodel medians) | REJECTED | — | — | — | — | — |
| 1.4 | 2.6 (ks 95% upper) | 794 | 0.930 | 1.081 | **0.861** | 19823 | **96** |

`fs ≤ ks` rejects (cancer cap collapses). Even at ks 95% upper of submodel prior CI, only just enters Bengtsson CI on stromal_fraction — and breaks VEGF.

## Cross-references

- Parent: `caf_cancer_coupling_2026-04-28.md` Sections 5–6 (multi-target tension diagnosis, suggested next moves)
- Hwang under-fit details: this memo + parent §3 (alpha cap) + §5 #2
- Torphy YAML moved: `calibration_targets/submodel_targets/excluded/f_stroma_max_torphy2018_PDAC_deriv001.yaml`
- Excluded README: documents both k_C1_growth Kim2017 (parameter-semantic mismatch, 2026-04-28) and Torphy 2018 (forward-model mismatch, 2026-04-29)
- SBI run log: `/tmp/sbi_run_baseline_no_torphy_20260429_072853.log`
