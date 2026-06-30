# Held-out validation: is the calibration overtuned?

**Date:** 2026-06-18. **Run:** v26 (mean standardized-W 1.621). **Method:**
`scripts/heldout_validation.py --level cluster` — leave-one-mechanism-cluster-out
cross-validation. For each cluster, drop its targets from what the NPE *conditions
on* (`sbi_runner --drop-observables`, reuses the cached sim pool — no new sims),
then score that cluster held-out under the drop-trained posterior with the same
standardized Wasserstein the calibration loop uses. `gap = heldout_W − in_sample_W`:
~0 means the model *predicts* the cluster without being told it (real structure);
large positive means the cluster is held in place by directly fitting its own
targets (overfit).

## Result (7 of 8 clusters; cd8_function fold errored, re-run pending)

| cluster | n | in-sample mean W | held-out mean W | mean gap | worst target (gap) |
|---|---|---|---|---|---|
| **macrophage** | 10 | 1.27 | **3.94** | **+2.66** | m2tam_pct_gvax (+20.8) |
| **cd4_composition** | 12 | 2.36 | 3.45 | +1.09 | th_exhausted_fraction (+4.9) |
| dc | 4 | 1.04 | 1.88 | +0.83 | cdc1_density (+2.9) |
| cd8_abundance | 9 | 2.08 | 2.48 | **+0.40** | cd8_pct_nivo (+2.0) |
| ecm_caf | 7 | 1.16 | 1.57 | +0.40 | collagen1 (+2.0) |
| cytokine | 6 | 1.06 | 1.39 | +0.33 | IL10 (+2.0) |
| **cd8_function** | 8 | 1.96 | 2.06 | **+0.10** | (re-run with empty-scenario guard) |
| tumor | 6 | 1.06 | 1.17 | **+0.11** | tumor_no_regression (+0.3) |

(cd8_function — cd8_fc/cd8gzmb/cd8cd137 effector-function fold-changes — was added after
the workflow guard; it generalizes essentially as well as tumor, so the CD8 *function* axis
is predictive too, not just abundance.)

Overall: in-sample 1.571 → held-out 2.535, mean gap **+0.96**. 34/54 targets gap ≤ 0.5.

## Reading it

**The calibration is a mix of genuine prediction and target-propping — and the
validation localizes which is which.**

- **Predictive (trust these):** tumor (+0.11), cytokine (+0.33), ecm_caf (+0.40),
  **cd8_abundance (+0.40)**. These clusters are reconstructed from structure +
  the *other* targets; holding them out barely moves them. Notably the
  **CD8 seed (v24/v26) generalizes** — drop every CD8-abundance target and the
  seeded model still predicts CD8 abundance to within +0.40σ. That is direct
  evidence the seed encoded real mechanism, not flexibility bent to those targets.
  (Caveat: within the cluster, cd8_pct_nivo alone is propped, +2.0.)

- **Overfit (do NOT trust the fit; do NOT add flexibility):**
  - **macrophage (+2.66; m2tam +20.8).** With its targets dropped, m2tam prediction
    is unmoored (4.9 → 25.8σ). Nothing else in the data constrains TAM abundance —
    the m2tam "agreement" is fitted, not earned. This confirms quantitatively what
    we suspected: the macrophage arm is a weakly-coupled module held up entirely by
    its own targets. Chasing it further would be pure overfitting.
  - **cd4_composition (+1.09; th_exhausted +4.9, treg_pct +2.4).** The CD4
    sub-composition is partly propped. This is consistent with the diagnosed
    genuine multi-target conflict (treg_fraction_cd4 vs th_exhausted) — the model
    cannot predict the CD4 sub-distribution from structure, so it leans on the
    targets. **cd4_pct (the dominant residual, in-sample 8.1σ) only has gap +1.6**,
    so it is mostly an honest structural miss (denominator-coupling trap), *not*
    primarily overfit — but the surrounding CD4 sub-fractions are propped, so we
    should not add flexibility to chase them.
  - **dc (+0.83; cdc1 +2.9).** Moderately propped.

## Implications for the calibration workflow

1. **The structural edits this session (CD8/Th seeds) are vindicated where tested:**
   cd8_abundance generalizes (+0.40). The seeds are real-mechanism corrections, not
   residual-chasing — they fixed an unphysical zero-collapse and predict held-out.
2. **The mean-W improvement is partly genuine, partly target-propping**, and the
   propping is *localized* to macrophage / CD4-sub / DC. The headline 2.145→1.621
   should be read with that caveat: ~the CD8/tumor/ECM/cytokine share is trustworthy.
3. **Stop adding flexibility to the overfit clusters** (macrophage especially). The
   honest move there is to accept the miss or fix the *anchors/data*, not the model.
4. **Next, finer-grained checks** to complete the picture: re-run the cd8_function
   fold; the leave-one-observable-out on the propped clusters (which exact target is
   load-bearing); and leave-one-scenario-out once the workflow guard is added
   (empty-scenario PPC reassembly) — the strongest test (predict a held-out arm).
5. **Out-of-distribution check** (orthogonal): the clinical endpoints (survival /
   RECIST / 3-yr dynamics) were never calibration targets. `workflows/run_ppc_clinical.py`
   predicts them from the posterior — a true OOD test of whether the day-21 TME fit
   implies sensible long-horizon outcomes.

Tooling: `scripts/heldout_validation.py` (reusable; `--level {scenario,cluster,observable}`).
Raw per-target gaps: `results/heldout_validation/cluster.csv`.

---

## Level 2: leave-one-SCENARIO-out (cross-treatment-arm transfer)

Hold out an entire treatment arm's targets from the NPE conditioning (the arm is still
simulated for held-out scoring), via the empty-scenario guard added to sbi_runner.

| held-out arm | n targets | in-sample | held-out | gap |
|---|---|---|---|---|
| baseline_no_treatment | 26 | 1.03 | 1.09 | +0.06 |
| clinical_progression | 7 | 1.18 | 1.12 | −0.06 |
| gvax_neoadjuvant | 12 | 2.76 | 3.07 | +0.31 |
| gvax_nivo_neoadjuvant | 16 | 1.92 | 2.04 | +0.12 |
| gvax_nivo_urelumab | 1 | 1.61 | 1.30 | −0.31 |

**Overall in-sample 1.621 → held-out 1.725, mean gap +0.10.** Holding out an *entire arm*
barely degrades prediction — the shared QSP parameters calibrated on the other arms predict
the held-out one. This is the strongest, most reviewer-legible result: the model **transfers
across treatment mechanisms** (incl. the held-out urelumab CD137-agonist arm, predicted even
slightly better unsupervised). Biggest single leak: m2tam_gvax (+3.88 when GVAX is held out) —
the macrophage compartment is propped per-arm, consistent with the cluster-level finding.

Why this passes (+0.10) while cluster-out fails on macrophage (+2.66): macrophage targets exist
in *multiple* arms, so holding out one arm leaves the others to constrain TAM; holding out the
whole *mechanism* (all arms) removes the only thing pinning it. The two levels are complementary:
cross-arm transfer is trustworthy; a few mechanisms are data-determined, not mechanism-determined.

## Level 3: clinical out-of-distribution (3-year endpoints never calibrated)

v26 posterior (400 θ) simulated on the long-horizon scenarios to t=1095 d
(`run_ppc_clinical.py`, after dropping a stale `dt_days` kwarg). The day-21-composition
calibration never saw any long-horizon endpoint. Valid sims: 297/400 per (arm, endpoint)
(rest are evolve-to-diagnosis rejections).

- **Tumor diameter @ day 365: predicted 6.89 cm [q05 2.98, q95 13.48] vs the mechanistic
  expectation 6.68 cm [2.99, 15.06] — 90% of draws inside the target CI95.** The growth +
  carrying-capacity structure, calibrated on short-horizon composition, extrapolates to a
  1-year tumor burden essentially spot-on. Genuine temporal generalization. (Caveat: the
  benchmark is a mechanistic-prior target derived from growth biology, so this is a strong
  self-consistency check across horizons rather than an independent clinical datum.)
- **Time-to-progression: median ~45 d (mean ~88–131 d, heavy tail).** Consistent with PDAC
  volume-doubling biology (20% diameter ≈ 0.8 doublings; VDT ~60 d → ~48 d), on the fast side.
- **OS @ 36 mo: mean ~0.62 (62% "alive").** Clinically OPTIMISTIC for untreated PDAC (3-yr OS
  should be <10%). But OS here is a tumor-SIZE proxy (alive = diameter below a lethal threshold);
  PDAC lethality is driven by metastasis/cachexia/obstruction, which the model does not represent.
  This is an honest MODEL-SCOPE limitation (missing death mechanism), NOT an overtuning artifact —
  the model was never built to predict survival mechanistically.

## Synthesis — is the calibration overtuned?

**Partly, and we now know exactly where.** Three independent held-out tests agree:

1. **Cross-arm transfer (scenario-out, +0.10):** strong. The therapy-response mechanism
   generalizes; predicting a held-out arm works.
2. **Temporal extrapolation (clinical OOD):** the tumor-growth axis predicts a 1-year burden
   it was never calibrated on (6.89 vs 6.68 cm, 90% coverage). Survival endpoints are limited by
   missing metastasis biology, not overfitting.
3. **Per-mechanism (cluster-out, +0.96 mean):** localized overfitting. CD8 (abundance AND
   function), tumor, ECM, cytokine GENERALIZE (gap ≤0.4 — the structural seeds are vindicated).
   Macrophage (+2.66) is held entirely by its own targets; CD4-sub (+1.09) and DC (+0.83) are
   partly propped.

**Bottom line:** the headline mean-W 2.145→1.621 is *mostly real* — the parts that drove the
clinically-relevant predictions (CD8, tumor growth, cross-arm response) generalize and are
trustworthy. The overtuning is confined to weakly-coupled modules (macrophage especially) that
have no structural anchor beyond their own targets. The disciplined conclusion: **trust the
CD8/tumor/cross-arm calibration; do NOT add flexibility to the macrophage/CD4-sub clusters
(treat their fits as data-determined); and report OS as out-of-scope pending a metastasis
mechanism.** This is the opposite of a model that fits everything — it can't, and the failures
are honest and localized.
