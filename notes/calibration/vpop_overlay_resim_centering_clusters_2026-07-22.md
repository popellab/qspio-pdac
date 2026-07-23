# The σ-overlay resim fixed the over-dispersion — and exposed the centering

*2026-07-22. Overlay 50k cloud at θ-hash `d1a0b1de72e6` (baseline pool,
`multi_scenario_v5_qual_migration`), 30,439 plausible patients. Follows
`tcell_overdispersion_latent_factor_2026-07.md` (the over-dispersion diagnosis)
and `vpop_miscentering_catalog.md` (the 2026-07-17 old-cloud mis-centering
finding). This note is the current-cloud successor to both.*

## What we did

The T-cell fraction over-dispersion traced to a handful of **wide unanchored
placeholder priors** riding a guessed CSV σ (`k_CD8_T_vac_pro` σ1.5,
`rho_Thexh_max` σ1.5) plus the whole ~200-param tail drawing its spread from the
center prior. The fix was a **σ-overlay** on the cloud-generation prior: keep the
center μ everywhere, use the population σ where an `observed_distribution` is
declared, and **pin everything outside a 48-param vary allowlist** to its center
(σ→~0, copula-decoupled). Policy lives in `parameters/vpop_vary_policy.yaml`.

The overlay was wired end-to-end into the training cloud (not just the embedding
prior) across three repos — qsp-inference #60 (`load_overlay_prior_log`
allowlist), qsp-hpc-tools #111 (`vary_policy` threaded into the theta pool +
CppSimulator config hash), pdac #264 (`build_simulators` passes it). Then a 50k
resim with `--vary-policy`. The cloud θ now come from the overlaid prior: pinned
params show log-SD 0.001, `k_CD8_T_pro` picks up its Blessin population σ.

## Result 1 — the over-dispersion is gone

Raw (unweighted) IQR-ratio of the headline observables on the overlay cloud vs
their target IQR-ratios:

| observable | old cloud | overlay | target |
|---|---|---|---|
| cd8_pct (gvax d21) | 25.9 | **2.0** | 2.9 |
| cd8_pct (gvax+nivo d21) | 22.3 | **2.0** | 2.0 |
| th_exhausted_fraction | 4.4 | **1.4** | 1.4 |
| cd8_density (baseline) | 28.9 | 6.9 | 3.2 |
| cd8_treg_ratio | 26.9 | 8.0 | 6.5 |

The two headline offenders — `cd8_pct` (both arms) and `th_exhausted` — are
essentially on-target width. Pinning the unanchored tail was the right lever, and
it confirms the diagnosis: the over-dispersion was prior width, not kinetics.

## Result 2 — but it exposed the centering

The individual-vs-joint feasibility diagnostic (`scratchpad/indiv_vs_joint_v2.py`,
figure `figures/vpop_indiv_vs_joint_v2.png`) shifts hard:

| bucket | v1 (old wide cloud) | v2 (overlay) |
|---|---|---|
| SHAPE (marginal unfittable even alone) | 35 | **19** |
| TENSION (fittable alone, joint forbids) | 11 | 9 |
| COVERAGE (target mass off the cloud) | 3 | **21** |

SHAPE dropped 35→19 (the over-dispersion win), but COVERAGE jumped 3→21. A wide
cloud covers every target for free; narrowing to realistic spread removed the
tail-crutch and left the **centering** exposed. `th_exhausted` is the poster
child: width now near-perfect (IQRr 1.42 vs 1.37) but `tgt_out` went 0.03 → 0.85
— 85% of the target mass sits above the narrowed cloud, a pure center offset.

**These are pre-existing, not pin artifacts.** Comparing old vs overlay cloud
medians (`scratchpad/old_vs_overlay_center.py`), almost every COVERAGE offender
was already mis-centered in the old cloud — the wide upper tail was faking
coverage. `th_exhausted` old median 0.24 → overlay 0.42 → target 0.78 (my
`rho_Thexh_max` recenter moved it the right way, just not far enough).
`m1tam` old 0.015 → overlay 0.024 → target 0.004 (always ~4–6× high). The lone
genuine over-pinning artifact is `tam_density` (center fine at 132 vs 110, only
the wide tails lost) — that one wants a moderate σ, not a hard pin.

## Why automated calibration never fixed this

The recurring question: if we have SBI and a resim loop, why the endless
hand-tweaking of centers? Because **automated calibration fits θ *within* the
model; it cannot recenter a model that can't reach the data at plausible θ.** SBI
finds the best θ; the resim loop moves θ around to find more of them. Both are
operations on θ. When no plausible θ reproduces a target — because the target
sits in a thin tail of the reachable set, or is only reachable in tension with
another observable that shares the parameter — there is nothing in θ-space to
move to, and iteration can't invent it.

Before pinning, `th_exhausted` looked like a calibration job (`tgt_out` 0.03, so
technically reachable). But it was reachable only out at the cloud's p95 edge, so
SBI quietly under-fit it (SHAPE = even reweighting that one observable alone
can't match without collapsing ESS onto a handful of tail patients), and the wide
marginal hid the miss. Resim didn't recenter it because the problem was never θ —
it's that the model, at any plausible θ, doesn't make enough exhausted Th.

So the hand-tweaks weren't wasted and the tools aren't broken. Changing
`rho_Thexh_max`'s center is not fitting — it's **relocating what's reachable**, a
modeling judgment (biology + data) that no fitting algorithm performs. The
automated stack's real job here is to *label which deficits are model-structural
vs genuinely fittable* — which the indiv-vs-joint diagnostic does. Twenty-one
COVERAGE labels is the tool working, not failing.

## The 21 COVERAGE observables → 5 clusters + a policy cleanup

The scary flat list of 21 is really ~5 structural stories. Center offset =
cloud median / target median (`scratchpad/coverage_clusters.py`).

| cluster | observables (offset) | miss | prime lever |
|---|---|---|---|
| **A — Vaccine CD8 over-expansion** | cd8gzmb_fc (20×, 29×), cd8_fc (6×, 9×), all Tx arms | too HIGH | pinned `k_CD8_T_vac_pro` (Path C, guessed 0.5/day) → Lutz Ki-67 anchor |
| **B — Macrophage over-M1 polarization** | m1tam (6×, 5.5×), m1_m2_ratio (1.6×, 8.5×); m2tam/tam_density on the width side | too M1 | polarization/turnover balance (`k_Mac_death`; `k_M1_pol` already anchored) |
| **C — CD4 compartment imbalance** | cd4_helper (5×), treg_density (3.4×), th_exhausted (0.54×) | helpers+Tregs HIGH, exhausted LOW | CD4 supply rates + pinned `rho_Thexh_max` → Mi PD-1+CD4 anchor |
| **D — Stromal cytokine over-secretion** | IL6 (5.4×), VEGF (1.9×) | too HIGH | CAF/TAM secretion rates (may be downstream of B) |
| **E — Secondary / likely downstream** | mdsc_density (1.7×), tumor_doubling_time (1.7×) | mild | expected to fall out when A–D move |
| **F — Pin-policy artifacts (not model)** | cd8_exhausted_shen, m2tam ×2, cd8cd137_urelumab, tam_density, m1_m2_ratio(base) | center OK, lost tails | moderate σ instead of hard pin |

Straggler: `cd8cd137_pct_inTLA_gvax_d21` (LOW) has ESS≈3 in the no-urelumab arm —
the powered CD137 contrast is urelumab-only, so this is the known-noise territory;
ignore it.

`th_exhausted` driver trace (old cloud, params still varying): `rho_Thexh_max`
+0.47 (dominant, ceiling binds), `k_TGFb_Th_exh` +0.28, `k_cell_clear` −0.27.
The +0.47 is why the recenter moved the median the right way and says the true
ceiling is ~3–4e7, not 1e7 — to be set by the actual Mi density, not tuned.

## The remaining ledger for a defensible VPop

Bounded and legible — roughly five moves, two of them extractions already owed:

1. **Two data anchors** — `k_CD8_T_vac_pro` → Lutz Ki-67-in-TLA (direction says
   it lands *below* the guessed 0.5), `rho_Thexh_max` → Mi PD-1+CD4 density
   (lands *above* 1e7). These undo the two self-inflicted pins and knock out
   cluster A + half of C. Not new model work — the extractions we already knew
   were pending.
2. **~2–3 genuine model-structure stories** — macrophage M1 balance (B), the CD4
   supply side of C, stromal cytokines (D, possibly downstream of B).
3. **One policy refinement** — moderate-σ instead of hard pins for
   unanchored-but-variable params, which erases cluster F and softens the false
   COVERAGE failures.

The over-dispersion work was the scaffold that made this legible: with the cloud
at realistic spread, the mis-centering finally reads as a short list of biological
stories instead of a fog of wide marginals.
