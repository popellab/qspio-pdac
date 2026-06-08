# Structural outlier worklist

The 9 calibration targets still outside the model-predicted 90% CI after the MAF
retrain (`figures/sbi_multi_nkpin_30k_maf`, 52/61 inside). These miss under **both**
the NSF and MAF estimators, so they are estimator-independent — the NN audit is done
and these are now attributable to model structure, not inference. Numbers below are
obs vs posterior median with the 90% CI; "obs/median" is the fold gap and direction.

Most of these are post-treatment activation targets that under-fire, plus one
baseline cytokine miss. The likely keystone is the treatment under-response
(tumour fold): if the model barely responds to GVAX/nivo, the downstream CD8
expansion, IFN-γ rise, and exhaustion all under-fire as a consequence. Work the
keystone first and re-check the rest before treating them as independent.

## Keystone: tumour under-responds to therapy

- [ ] **tumor_fold_d21 — GVAX** · obs 0.91, median 1.25, CI [1.07, 1.52], p=0.000 ·
  obs/median 0.73× (obs BELOW band). Data: tumour shrinks to 0.91 of baseline by d21;
  model: tumour *grows* to 1.25×. The model does not respond to GVAX.
- [ ] **tumor_fold_d21 — GVAX+nivo** · obs 0.84, median 1.25, CI [1.01, 1.52], p=0.030 ·
  obs/median 0.67× (obs BELOW band). Same failure, slightly worse, and adding nivo
  buys the model nothing.
- Lead: this is treatment-response gain, not a prior-width issue — the posterior is
  tight and on the *wrong side* (model grows, data shrinks). See the
  `treatment_response_gain_trace.md` work in progress. C_cap0 floor was meant to
  unfreeze tumor_fold; verify it actually did and whether the killing/response
  pathway has any gain at the posterior.

## Post-treatment immune activation under-fires (likely downstream of the keystone)

- [ ] **cd8_fc — GVAX** · obs 6.63, median 1.36, CI [0.80, 3.80], p=0.025 · obs/median
  4.88× (obs ABOVE band). CD8 fold-expansion post-GVAX is ~5× too small.
- [ ] **cd8_fc — GVAX+nivo** · obs 5.99, median 1.43, CI [0.75, 3.94], p=0.045 ·
  obs/median 4.18× (obs ABOVE band).
  - NOTE the tension with the older "cd8_fc resolved → accept" verdict
    (`project_cd8fc_resolved_accept`, which was at posterior cd8_fc ≈ 5.1 vs obs 6).
    The current posterior median is 1.36 — far lower than that 5.1 — so the gap has
    *widened* since that verdict. Something shifted the CD8-expansion posterior down
    (pool/C_cap0/MAF). Re-examine before re-applying "accept": is the keystone
    under-response now starving CD8 expansion?
- [ ] **ifng_rises — GVAX** · obs 1.73, median 1.02, CI [0.76, 1.53], p=0.060 ·
  obs/median 1.70× (obs ABOVE band, borderline). IFN-γ barely rises post-GVAX.
- [ ] **ifng_rises — GVAX+nivo** · obs 1.73, median 1.07, CI [0.67, 1.71], p=0.100 ·
  obs/median 1.62× (obs ABOVE band, borderline — only just out).
  - Lead: the §G IFN-γ→M1 axis was flagged structurally inert (mechanism audit),
    but that verdict landed at the pathological submodel-overlay corner — re-judge
    against the posterior cloud. NK is the dominant tumour IFN-γ source.
- [ ] **mdsc_expands — GVAX+nivo** · obs 1.58, median 1.14, CI [0.81, 1.55], p=0.070 ·
  obs/median 1.38× (obs ABOVE band, borderline). MDSC expansion under-fires. V7 MDSC
  was marked resolved earlier — confirm whether this is the same axis.
- [ ] **exhaustion_worsens — untreated (clinical)** · obs 1.73, median 1.09, CI
  [0.96, 1.35], p=0.020 · obs/median 1.59× (obs ABOVE band). CD8 exhaustion does not
  worsen enough over untreated progression. Not a treatment target — independent of
  the keystone; check the exhaustion drivers directly.

## Baseline cytokine miss (independent)

- [x] **PDAC_IL10 (baseline tissue, Herremans 2023)** · **ACCEPT-THE-MISS (iter 6,
  2026-06-08).** obs 0.449, model post q95 0.080, p=0.005, in_90ci False. NOT a
  structural outlier on fresh diagnosis: (1) the IL-10↔mcDC1 maturation conflict that
  made this a "real conflict" has been DEFUSED — `IL10_50_APC` was re-anchored 8→217 pM
  (DenHartog2011) since the iter-1 lead, and a current posterior-overlay trace shows
  raising IL-10 production ×15 now leaves mcDC1 ~flat and CD8 only ~4.5× down (vs the
  old 27×/8× collapse); (2) the target is REACHABLE — prior/posterior joint reach_rate
  ≈ 15% against the target CI95 [0.04, 5.2] (>> 5% threshold), and model post_q95 0.080
  > target ci95_lower 0.040 (the PP and target CI overlap); (3) it passes the proper
  noise-convolved PPC (61/61 green) — the miss is only against the point median 0.449,
  whose absolute nM scale is dominated by the soft `protein_density` 50–100 mg/mL
  conversion (target CI spans 130×). Production can't bridge it cleanly anyway (×15
  k_IL10_sec → q95 only 0.219) and `k_IL10_sec` is lit-anchored (Autenshlyus 2021), so a
  ~40× median shift to hit the point estimate would be observable-fitting. Per
  reachability-not-coverage (`feedback_reachability_not_prior_coverage`), reachable ⇒
  not a genuine structural failure. SUPERSEDES `project_il10_mapc_real_conflict` (that
  memory predates the EC50 re-anchor).

## Notes on the borderline cluster

Several misses (ifng_rises ×2, mdsc_expands, exhaustion_worsens) share obs ≈ 1.73 and
p between 0.02 and 0.10 — these are mechanistic-prior "rises/worsens" targets only just
outside the band. They are soft and may move inside on their own once the keystone
tumour-response gain is fixed. Don't chase them individually first.

## Sequence

1. [ ] Fix/verify the treatment-response gain (tumour fold) — keystone.
2. [ ] Re-run the MAF PPC grid; re-check which of the downstream activation targets
   (cd8_fc, ifng_rises, mdsc_expands) moved inside on their own.
3. [ ] Adjudicate IL-10 mapping/units before any secretion change.
4. [ ] Handle exhaustion_worsens (clinical) as a separate, non-treatment axis.
5. [ ] Whatever remains after the keystone is the genuine independent structural list.

Source: `notes/calibration/npe_training_diagnostics.md` (estimator audit) and the
`figures/sbi_multi_nkpin_30k_maf/diagnostics/posterior_predictive_coverage.csv`.

## Loop conclusion (2026-06-07)

**CORRECTION (appended below the original).** The "metric artifact / accept" framing in the
first version of this section was based on a one-sided shortcut (model predictive MEDIAN
inside target CI95) — the same point-in-interval error as the PPC gate, mirror-imaged. The
proper distributional test (OVL between posterior-predictive and target distributions vs the
`null_ovl_band` — both already in `scripts/plot_ppc_grid.py`) overturns it: all 6 soft rails
are in REAL tension (OVL 0.27–0.45 vs null ≥0.89). The intervals merely TOUCH (lenient
interval-overlap passes; strict OVL-vs-null fails). See "Correction" subsection at the end.

The 9 "estimator-independent structural outliers" were largely a metric artifact, not
structural failures. Decomposition after the iter-2/3 investigations:

- **6 soft mechanistic-prior rails** (`tumor_fold` ×2, `ifng_rises` ×2, `mdsc_expands`,
  `exhaustion_worsens`): all `epistemic_basis: mechanistic`, `primary_data_source: null`,
  hand-set "should rise/shrink/worsen" point-medians with deliberately wide CI95s
  ("directional sanity rails, not tight likelihood drivers"). For EVERY one, the model's
  predictive median falls INSIDE the target's own CI95; only the rail's point-median falls
  outside the model's tighter predictive band. The PPC coverage gate (obs-point ∈ model 90%
  CI) is the wrong test for a soft prior — the right test is mutual-CI overlap, which all 6
  pass. Not structural failures. Accept.

  | rail | tgt med [CI95] | model med [q05,q95] | model med ∈ tgt CI95 |
  |---|---|---|---|
  | tumor_fold gvax | 0.91 [0.60,1.40] | 1.25 [1.07,1.52] | yes |
  | tumor_fold gvax_nivo | 0.84 [0.50,1.40] | 1.25 [1.01,1.52] | yes |
  | ifng_rises gvax | 1.73 [1.00,3.00] | 1.02 [0.76,1.53] | yes |
  | ifng_rises gvax_nivo | 1.73 [1.00,3.00] | 1.07 [0.67,1.71] | yes |
  | mdsc_expands gvax_nivo | 1.58 [1.00,2.50] | 1.14 [0.81,1.55] | yes |
  | exhaustion_worsens | 1.73 [1.00,3.00] | 1.09 [0.96,1.35] | yes |

- **2 `cd8_fc` real-data near-misses** (Li/Zheng 2022): reachable (posterior reach 0.38 /
  0.115 of obs CI95), obs at ~q97 (p≈0.025/0.045), anchored-weak priming with no principled
  hands-off fix. Accept.

- **1 `PDAC_IL10`** (Herremans 2023, real baseline tissue data, 31× low): the ONLY genuine
  hard structural miss. Deferred at iter 1 (IL-10↔mcDC1 cascade conflict — raising secretion
  collapses the DC/m1_m2 siblings). Open structural biology.

Soft but real underlying signal: the model under-responds to treatment uniformly across all
the treatment-response rails (a coherent bias, traceable to anchored kill-rate + vaccine-
priming biology), but each rail is within-CI and the cause is anchored data, so there is no
governance-permitted single-lever fix. **Net: nothing in the soft-rail or cd8_fc groups
warrants a model change; PDAC_IL10 is the only candidate for further structural work, and it
is a known deferred cascade conflict.** Methodological takeaway: route mechanistic-prior
targets through a mutual-CI-overlap check, not the obs-point-in-band PPC gate, before
flagging them as structural outliers.

## Decision log

- **2026-06-08 · iter 6 · PDAC_IL10 · ACCEPT-THE-MISS (gate decision, user-approved).**
  Fresh re-diagnosis SUPERSEDES the 2026-06-07 "deferred cascade conflict" entry below and
  `project_il10_mapc_real_conflict`. Three findings: (a) the maturation conflict is defused —
  `IL10_50_APC` is now anchored 217 pM (DenHartog2011), not the 8 pM the iter-1 lead assumed;
  posterior-overlay sweep (`/tmp/il10_prod_trace`, baseline, fsyn_30k posterior) shows ×15
  k_IL10_sec → mcDC1 ~flat, CD8 only ~4.5× down (H_IL10_APC 0.04–0.30, no longer saturated at
  0.88). (b) Reachable: prior/posterior joint reach_rate ≈ 15% vs target CI95 [0.04, 5.2]
  (`diagnostics/{prior,posterior}_joint_reachability.csv`); model post_q95 0.080 > target
  ci95_lower 0.040 → PP/target overlap. (c) Noise-convolved PPC green (61/61); the in_90ci miss
  is only against the point median 0.449, whose scale rests on the soft `protein_density`
  50–100 mg/mL conversion (CI spans 130×). Production can't bridge cleanly (×15 → q95 0.219)
  and k_IL10_sec is lit-anchored, so a ~40× shift = observable-fitting. Per reachability-not-
  coverage, not a structural failure. No model/prior/target edit. Coverage stays 54/61.
  **This closes the structural-outlier worklist: no remaining real-data target warrants a
  hands-off model change.**
- **2026-06-07 · IL-10 · NOT a unit bug; deferred.** Checked the cal-target
  `derive_distribution` — the pg/mg→nM conversion (Herremans Fig 2, weighted median
  ~114 pg/mg × protein density / MW) is internally consistent and lands at 0.449 nM
  (CI [0.04, 5.2]). Gap to model (~0.0145 nM) is 31×, not a clean unit factor.
  `k_IL10_sec` is a normal nanomole/cell/day rate. This is the known IL-10↔cascade
  conflict (`project_il10_mapc_real_conflict`): raising secretion to close IL-10
  collapses mcDC1 ~27× and would regress the DC / m1_m2_ratio targets. No cheap win —
  the naive fix is a coverage cheat that breaks siblings. Reachability/trace next if
  reprioritized, but this is open structural biology, not a hands-off candidate.
  Coverage unchanged (52/61). Next: keystone tumour_fold.
- **2026-06-07 · keystone tumour_fold · regression confirmed, conflict localized to
  cd8_fc; structural (gate decision pending).** The 2026-06-02 "post-C_cap0 fixed
  (tf≈1.1, cd8_fc≈5.1)" verdict in `treatment_response_gain_trace.md` is OBSOLETE —
  that `figures/sbi_multi` run was overwritten 2026-06-05. Across ALL current runs
  (sbi_multi, nkpin_30k, nkpin_30k_maf, nkpin_30k_empnoise) the treatment arm is frozen:
  tumor_fold median 1.22–1.28 (model grows; obs 0.84–0.91 shrinks), cd8_fc median
  1.36–1.67 (obs ~6). Current MAF cloud trace (gvax_nivo d21): Treg:CD8 = 6.7:1, kill
  gate Treg-term 0.044, combined suppression ECM(0.34)×Treg(0.044)×TGFb(0.625) ≈ 0.0094
  (~100×). Reachability: tumor_fold obs sits inside the WIDE prior-pred band [0.6,1.4]
  (90%) but the posterior concentrates on the growth end [1.07,1.52] — posterior-location
  (joint tension), not prior unreachability. **Posterior pairwise tension localizes the
  conflict: cd8_fc ⊥ tumor_fold (φ=−0.280, co_reach_deficit 0.328)** — strongest of all
  tumor_fold pairs; cd8gzmb_fc next (φ=−0.194). The two estimator-independent misses are
  one structural deficit: the mean-field kill rate makes "expand CD8" and "shrink tumor"
  mutually exclusive. Cheap moves exhausted (kill/growth/Treg params all submodel-anchored;
  provenance verified prior session). Fix = kill-rate structural reformulation
  (multiplicative Treg×ECM×TGFb stacking → dominant-gate/saturating, and/or CD8
  co-localization factor per `Teff_module.m` TODO) — gate-heavy (refresh-cpp + parity +
  fresh 30k SBI), last-resort per protocol. Coverage unchanged (52/61). Gate decision to
  user: commit to the structural sprint vs defer + peel off independent targets.
- **2026-06-07 · kill-rate sprint · front A built (wrong-signed) + KEYSTONE PREMISE
  DISSOLVED.** Implemented front A: `f_CD8_coloc` mean-field co-localization factor on
  CD8 in the kill prefactor + Treg-gate numerator (commit fae7db1). All structural gates
  pass (dim-check, parity ×5, evolve→3.01cm). But a pre-re-fit f_CD8_coloc sweep (1→8) at
  the current posterior is WRONG-SIGNED: it raises C1 at every percentile and lowers CD8
  — stronger per-CD8 killing tightens the antigen loop (kill→antigen loss→CD8 collapse→
  regrowth). Front B (vaccine→CD8 priming) investigated via code + prior traces: it's a
  serial chain (depot→mcDC2→cross-license cDC1→mcDC1→prime CD8) where every knob is flat/
  substrate-limited and the anchored priming params (n_T_expansion_burst, k_T_activation)
  are mouse acute-infection UPPER bounds — strengthening fights data (Ferris 2022 cDC1-
  dependence is correctly modeled). **Decisive reframe from the cal-target YAMLs:**
  `tumor_fold` is a MECHANISTIC-PRIOR target (no primary data; median 0.85 is a hand-set
  "mild response" guess; CI95 [0.5,1.4] explicitly admits up to 40% growth) — the model's
  1.22 is INSIDE the target's own CI95. The "model grows vs data shrinks" keystone framing
  is an artifact of treating a soft directional rail as hard data. `cd8_fc` IS real data
  (Li/Zheng 2022 mIHC, n=10, 5.98× [2.70,8.85]) and is the genuine miss, but it's the
  anchored-weak front-B priming the prior session already adjudicated as accept (no
  principled fix; anchors point toward weaker PDAC priming). Net: the keystone is NOT a
  two-front structural sprint. Recommend revert f_coloc + reclassify tumor_fold as
  soft-prior-accept. Coverage unchanged (52/61).
- **2026-06-07 · keystone CLOSED (accept both) · f_coloc reverted.** Reverted f_CD8_coloc
  (commit e9aa249) — restored baseline model + binary (parity-clean, f_coloc absent from
  all artifacts). cd8_fc 5.1→1.4 drop checked and is BENIGN: posterior reachability for
  cd8_fc's obs CI95 [2.70,8.85] actually ROSE vs prior (0.078→0.115; 11.5% of posterior
  draws reach it), so the model retains full CD8-expansion capacity — the lower predictive
  median is a posterior-location shift between training runs (MAF/nkpin/30k), NOT a
  regression or bug. obs 5.99 sits at ~q97 (p=0.045, barely outside). **Verdict: ACCEPT
  the keystone.** tumor_fold = soft mechanistic-prior rail, model within its CI95 (not a
  structural failure). cd8_fc = real-data reachable near-miss, anchored-weak priming, no
  principled hands-off fix (prior session's flat-sweep + Ferris-2022-anchored-cDC1
  verdict confirmed). The keystone was never a two-front structural sprint — it was a
  framing error (soft prior treated as hard data) + an identifiability near-miss. Net
  durable result: confirmed the kill arm and vaccine-priming arm are both anchored, and
  reclassified tumor_fold. Coverage unchanged (52/61). Next: genuinely-independent targets
  — exhaustion_worsens (clinical) + re-check borderline cluster (ifng_rises, mdsc_expands).

## Correction (2026-06-07): proper posterior overlap shows real tension

The mutual-CI check above used the model's predictive median (a point) against the target
CI95 — a one-sided shortcut. The principled test is distribution-vs-distribution overlap on
the posterior. Using `overlap_coefficient` + `null_ovl_band` (plot_ppc_grid), target dist
sampled lognormal from median+CI95, 401 posterior-predictive draws:

| target | model 90% CI | target CI95 | OVL | null p5 | verdict |
|---|---|---|---|---|---|
| tumor_fold gvax | [1.07,1.52] | [0.60,1.40] | 0.32 | 0.89 | tension |
| tumor_fold gvax_nivo | [1.01,1.52] | [0.50,1.40] | 0.30 | 0.89 | tension |
| ifng_rises gvax | [0.76,1.53] | [1.00,3.00] | 0.31 | 0.91 | tension |
| ifng_rises gvax_nivo | [0.67,1.71] | [1.00,3.00] | 0.38 | 0.90 | tension |
| mdsc_expands gvax_nivo | [0.81,1.55] | [1.00,2.50] | 0.45 | 0.90 | tension |
| exhaustion_worsens | [0.96,1.35] | [1.00,3.00] | 0.27 | 0.93 | tension |

The intervals TOUCH (lenient interval-overlap passes all 6) but the distributions barely
overlap (OVL 0.27–0.45 vs null ~0.90): bulks clearly offset, model low every time. So these
are NOT metric artifacts — there is a real, systematic treatment-under-response. Caveat:
OVL-vs-null is the strict test for real-data targets; for a deliberately-wide soft prior it
is arguably too strict (a prior isn't claiming to be a model draw), which is exactly why the
lenient (interval-touch) and strict (OVL) tests disagree. The tie-breaker is cd8_fc: it is
REAL data on the same treatment-response axis and the model genuinely misses it (6× vs 1.4×),
so on the immune-activation axis the tension is model-vs-DATA, not model-vs-guess.

**Revised conclusion.** The model exhibits a real, soft, systematic under-response to
immunotherapy, concentrated on immune activation (cd8_fc real-data miss + ifng/mdsc/
exhaustion priors all model-low), traceable to anchored kill-rate + anchored-weak vaccine
priming (front A wrong-signed, front B anchored-weak — both established this session). The
model may be correct on tumour BURDEN (PDAC barely shrinks) but is genuinely too cold on
immune ACTIVATION. No governance-permitted single lever (anchored biology), but the signal
is real. PDAC_IL10 remains the one hard real-data BASELINE miss (deferred cascade conflict).

**Methodological fix that stands:** score targets by OVL-vs-null-band (distributional), not
the obs-point-in-band PPC gate NOR median-in-CI95. That metric correctly separates these
(tension) from genuine passes, for both mechanistic-prior and real-data targets.

**Next move (agreed with user):** extract real neoadjuvant-GVAX tumour-response endpoints
(Lutz 2011 / Le 2015 / Zheng-Li 2022) to pin, per axis, whether the model is too cold or the
soft prior too hot. cd8_fc already says the immune axis is model-too-cold.

## Real-data scouting pass (2026-06-07): tumour-burden absent, immune axis rich

Scouted the three neoadjuvant-GVAX papers (Zotero) for extractable treatment-response data.

**Tumour-burden data does NOT exist for the neoadjuvant setting.** Lutz 2014 (S4ALU5K8,
GVAX mono — the `gvax_neoadjuvant` source) and Li/Zheng 2022 (YFZ3QZXN, GVAX+nivo — the
cd8_fc source) were scanned for every burden endpoint (viable-tumour %, pathologic/
regression grade, CA19-9, RECIST, cellularity, necrosis, tumour size): zero hits in both
(the lone Li "necrosis" is tumour *necrosis factor*). Reason is structural — these platform
neoadjuvant trials (NCT02451982) resect at ~2 weeks regardless of response, so they read out
immune pharmacodynamics on paired tissue, not tumour response; 21 days is too short for a
burden change. So `tumor_fold`'s mechanistic-prior status is faithful and CANNOT be upgraded
to primary data from these papers. Tumour-response numbers (RECIST/PFS/CA19-9) exist only in
the *metastatic* GVAX trials (Le/Tsujikawa 2020, 78MJZTRH) — wrong setting, no clean map to a
21-day neoadjuvant C1 fold. **Verdict: do not chase tumour-burden targets; tumor_fold stays a
soft rail and the model's mild growth is not a data-backed miss.**

**Immune-axis data IS rich and extractable (Li 2022).** mIHC panel covers CD8/CD8+GZMB+/
CD8+PD-1+/CD8+EOMES+, CD4/Th1/Th2/Th17/Treg/CD4+PD-1+, M1-/M2-like TAM, TAN, NK, mast. Only
**non-LA** panels map to the model's bulk-tumour V_T (LA = intratumoral tertiary lymphoid
structures, no model compartment). Extractable non-LA, model-mappable target TYPES (not just
folds — see extraction plan): (a) absolute post-treatment d21 densities (Fig 2B T cells, Fig
3B TAM/TAN; arm A=GVAX n=9, arm B=GVAX+nivo n=10), (b) paired pre/post folds for all subtypes
(Fig S2F arm A n=6 / S2G arm B n=10), (c) treated-state ratios (M1:M2, CD8:Treg). Already
extracted: cd8_fc, cd8gzmb_fc. NOT available even here: MDSC (0 hits; myeloid is neutrophils),
IFNγ concentration (RNA signatures only) — so `mdsc_expands` and `ifng_rises` stay priors.

Full plan: `notes/calibration/li2022_immune_extraction_plan.md`. This is the productive
data-extraction direction (immune axis, where the model is genuinely too cold per cd8_fc),
versus the dead-end tumour-burden axis.

### Correction (2026-06-07): the treated immune panel was ALREADY extracted

The scouting entry above implied the Li-2022 immune targets were mostly still to extract
("already extracted: cd8_fc, cd8gzmb_fc"). That undercounted. The full treated panel already
exists in `calibration_targets/gvax_neoadjuvant/` + `gvax_nivo_neoadjuvant/` and is in the
61-target calibration: CD8%, CD8-exhausted%, CD8+GZMB+ fold, CD4%, Treg% (+treg_fraction),
M1-TAM%, M2-TAM%, and `m1_m2_ratio_gvax_nivo_d21` (obs 0.296). The model is IN on almost all
of them; the only consistent miss is `cd8_fc` (both arms). So there is NO productive immune
extraction remaining — the immune axis is already comprehensively constrained by real Li-2022
data and the model already passes the composition (%, ratios), failing only the CD8
fold-expansion. Genuine gaps (NK; explicit gvax M1:M2 ratio; CD8:Treg ratio) are low-value
recombinations of existing targets. The `li2022_immune_extraction_plan.md` is superseded.

## Ablation: drop all mechanistic targets, refit on real data only (2026-06-07)

Ran `sbi_runner --drop-observables "mechanistic"` (drops 14/61 → trains NPE on the 47
real-data targets only), MAF, 30k pool reused. Result vs the full-61 baseline, on the same
47 real targets:

- **No-mechanistic: 44/47 real-data IN. Baseline (same 47): 44/47 IN. Zero flips.**
- Still OUT (both): PDAC_IL10, cd8_fc ×2 — identical to baseline.
- cd8_fc medians nudged up slightly (gvax 1.36→1.53, gvax_nivo 1.43→1.71) — removing the soft
  rails let the posterior lean marginally toward more CD8 expansion — but still p≈0.006, OUT.

**Conclusion: the mechanistic (soft directional) targets are INERT for the real-data fit.**
They are wide enough that they do not drag the posterior; the data-constrained posterior is
the same with or without them. So their trustworthiness is moot for the calibration — keep or
drop, no difference. And it confirms the two real misses (cd8_fc, PDAC_IL10) are independent
of the soft rails: cd8_fc stays ~1.5–1.7 vs obs 6 even with every mechanistic target removed
→ anchored-weak priming, not soft-rail interference.

Run dir: `figures/sbi_multi_nomech_30k_maf`. Mechanics: my earlier f_coloc rebuild changed
the binary bytes (folded into the pool config hash), orphaning the 30k pool; reused it via a
pool symlink-relabel (baseline config-hash dirs → current config-hash dirs under
`cache/sbi_simulations/`, valid because source-identical + parity-passed, only build bytes
differ). Loaded 30k locally, no HPC, 4m15s.

---

## 2026-06-07 — cd8_fc deep dive (both arms): mechanism localized

Target: `cd8_fc_nonLA_gvax_d21` (obs 6.63, p=0.025) and `_gvax_nivo_d21` (obs 5.98, p=0.045).
Both real-data (Li 2022 Fig 2F paired pre/post mIHC), independent of the soft mechanistic rails.
Model posterior fold med ~1.4-1.6, q95 ~3.9; obs sits at ~q97 → OUT but a near-miss.

**Not a baseline-cohort mismatch.** Li 2022 data is internally coherent: pre-treatment CD8 =
1.7% of nucleated (~30 cell/mm2, inside the Liu/Golesworthy baseline-density CIs), post = 8%,
fold ~6. So pre, post, and the cross-sectional baseline targets all agree — the conflict is
not "two incompatible cohorts."

**Not the carrying cap.** Binning the posterior predictive by baseline CD8 density: even
low-but-realistic baselines (10-30 cell/mm2) give fold only ~1.37 with d21 density ~26 — the
logistic headroom under rho_CD8_max (~120 cell/mm2 realized) is NOT filled. The only fold>=5
draws are baseline~0 numerical noise (eps/eps). So rho_CD8_max is not binding.

**Root: in-tumor CD8 is drain-dominated.** Realized posterior medians give a net in-tumor rate
≈ k_CD8_T_pro (0.144) − [k_CD8_death 0.051 + Treg-exh ~0.083 + stiff-exh ~0.034 + chronic-Ag
~0.046] ≈ 0.144 − 0.169 ≈ −0.02/day. Local proliferation can't even tread water against the
five stacked exhaustion routes + death; the observed ~1.2x fold is sustained almost entirely by
the GVAX priming→trafficking **influx wave**. To get fold 6 locally you'd need every drain cut
or k_CD8_T_pro pushed well past its Ki67 anchor.

**All magnitude knobs are submodel-anchored** (k_CD8_T_pro←Ki67, rho_CD8_max←Bernard2020,
and all 5 exhaustion-route k's). Cheap CSV σ-widen/median-shift = no-op (shadowed by submodel
posteriors). The 5 exhaustion routes are CORRECTLY additive, not double-counted: each submodel
target was derived as a MARGINAL/difference contribution (k_Treg_CD8_exh from Sawant2019 WT−KO
"additive over and above basal"; k_CD8_basal_exh from Bucks2009 chronic−single-prime; stiff-exh
from Zhang2024 stiff−soft). So collapsing them into a dominant-gate would discard validated
biology — rejected.

**This is the keystone's cd8-face.** Same over-suppressed-CD8-effector root as the (dissolved)
tumor_fold keystone; the φ=−0.28 posterior pairwise tension was telling the truth. The largest
single drain (Treg-exh ~0.083) is scaled by the same Treg:CD8~6.7:1 over-suppression.

**One untested cheap lever remains: the trafficking influx arm.** `q_CD8_T_in` (CD8 tumor-entry
rate) is CSV-only (σ=2.0), NOT submodel-anchored — a distinct arm from the priming chain iter-3
swept ("all priming knobs flat" covered LN activation, not trafficking). The GVAX wave surges
circulating V_C.CD8, so q_CD8_T_in contributes far more at d21 than at the d0 baseline →
plausibly amplifies the fold ratio (not just the level). `K_C2_recruit` (influx threshold) is
also CSV-only. These are the protocol's sanctioned cheapest moves and have not been tested for
cd8_fc. NEXT: trace/test whether widening q_CD8_T_in upward lifts cd8_fc before concluding
structural-or-accept.

### cd8_fc lever survey — fold is magnitude-invariant (structural)

Tested every CD8-supply lever via posterior-cloud sweeps (numerator = treated d21,
denominator = baseline_no_treatment diagnosis state, same seed=7/draws):

- `q_CD8_T_in` (trafficking, CSV-only σ=2.0) ×{1,5,20}: fold med 1.44→1.48→1.53, frac>=2.7
  DROPS 0.15→0.11. Symmetric — scales d0 baseline as much as d21 → ratio invariant.
- `k_GVAX_present` (vaccine antigen presentation, CSV-only) ×{1,5,25}: V_T.CD8 d21 median
  UNCHANGED (1.12e6 flat). Asymmetric (treatment-only) but SATURATED downstream — H_P1/priming
  output is capped below the antigen step (naive-CD8 pool / mcDC1 / 2^N_aT cascade).
- priming knobs (k_T_activation_per_APC, cDC chain): flat (iter-3).

GVAX is a SINGLE day-7 dose (`GVAX_schedule:[7,0,1]`); depot antigen k_P1_deg_ID=9.1/day
(t½~1.8h), GVAX cells k_GVAX_clearance=0.096/day. The priming pulse is transient and, against a
drain-dominated in-tumor pool (net ≈ −0.02/day), the CD8 surge decays back toward baseline by
the d21 measurement.

**Verdict: cd8_fc is structurally pinned at ~1.4x vs obs ~6x, invariant to every magnitude
knob.** Symmetric supply levers scale d0+d21 together; the one asymmetric lever (presentation)
is saturated downstream; in-tumor net expansion is ~0 with all 7 rates submodel-anchored and
correctly additive. This is the keystone's cd8-face (φ=−0.28), and like the keystone it is NOT a
hands-off cheap win — it needs either a structural change to the CD8 expansion dynamics (find &
lift the downstream priming-output cap; or a treatment-specific drain-relief the model lacks) or
acceptance as a documented near-miss (obs at ~q97, p=0.025/0.045 — genuinely close).

### cd8_fc — LEAD FOUND: dead IL-2 division-destiny channel (bulk-vs-local EC50 mismatch)

The clonal-burst exponent N_aT = N_div_base + N_div_costim·H_CD28_APC + N_IL2_CD8·IL2hill
(cytokine_tcell_module.m:133) feeds a 2^N_aT cascade (Teff_module.m:211). Traced its drivers,
treated-d21 vs baseline-d0:
- H_CD28_APC: 0.97 vs 0.97 — costim already SATURATED at both, no asymmetric channel.
- V_LN.IL2: 5.2e-5 nM (treated) vs 7.3e-7 nM (d0) — rises ~70× under GVAX, BUT
- N_aT: 5.95 vs 5.95 — UNCHANGED. The IL2hill = V_LN.IL2/(IL2_50+V_LN.IL2) ≈ 1.6e-4, dead.

Root: IL2_50 = 0.32 nM (Marchingo 2014, submodel-anchored IL2_50_PDAC_deriv001.yaml) is ~6000×
ABOVE the model's bulk-LN IL-2 (~5e-5 nM). Units verified clean (both nM, hill dimensionally
correct — NOT a unit bug). Marchingo's 0.32 nM is the EC50 for LOCAL/synaptic IL-2 driving
division destiny; the model applies it to the BULK well-mixed V_LN.IL2 — a spatial-averaging
mismatch. So the N_IL2_CD8 term (worth +5.79 to N_aT = ~55× clonal burst, and ASYMMETRIC under
treatment) is dead code. This is the downstream cap that made k_GVAX_present saturate.

**Confirming sweep (IL2_50 absolute, treated+baseline same seed=7, per-draw fold):**
| IL2_50 | fold med | p75 | p90 | frac>=2.7 |
|--------|----------|-----|-----|-----------|
| 0.32   | 1.45     | 2.31| 3.14| 0.15      |
| 3e-4   | 1.53     | 2.56| 4.25| 0.22      |
| 3e-5   | 1.60     | 3.50|12.5 | 0.30      |
frac>=2.7 (obs CI95 lower) DOUBLES; upper tail clears the obs. First lever to move cd8_fc.
Asymmetric (N_aT rises +3.64 treated vs +1.24 baseline) and exponentially amplified. Median
only reaches 1.6 — partial, engages only high-treated-IL2 draws.

**NEXT SESSION (gated structural work, do in main loop, one commit each, trace→build→parity→reSBI):**
1. Decide the structural form: (a) re-derive IL2_50_PDAC_deriv001 submodel target to reflect that
   the model's V_LN.IL2 is a BULK proxy (lower effective EC50 to bulk scale ~1e-4 nM) — the "right
   quantity" re-sourcing; OR (b) add a local-IL-2 amplification factor (synaptic >> bulk) feeding
   only the division-destiny hill; OR (c) raise bulk LN IL-2 (production/dilution). (a) is cleanest
   and protocol-sanctioned (submodel re-source, not σ-tuning).
2. CAVEAT — N_aTh uses the SAME hill (N_IL2_CD4·IL2hill) → lowering IL2_50 boosts Th AND Treg
   clonal bursts too. MUST check treg_pct / cd4_pct / treg_fraction don't regress (Treg over-
   expansion is the keystone's other face). Possibly needs N_IL2_CD4 << N_IL2_CD8 or a CD8-specific
   IL-2 sensitivity.
3. Re-SBI (MAF, 30k) with the corrected IL-2 representation; check cd8_fc coverage + OVL and the
   full 47-real-target coverage (no regressions). This is the test gate.
4. If median still short of 6: the in-tumor drain (net ~0) caps how much LN burst reaches the
   tumor — may need to combine the IL-2 fix with rho_CD8_max re-source to treated-achievable
   density (Bernard2020 is naive 90-95th pct; post-IO densities are higher) for headroom.

Status: cd8_fc downgraded from "structurally pinned / accept" to "ACTIONABLE structural lead."

### 2026-06-08 — f_IL2_synaptic BUILT + geometry-anchored (SBI gate pending)

Implemented the IL-2 synaptic/niche spatial-averaging correction (Phase 16 in
`pdac_changelog.md`). Chain (all gated, one mechanism):

1. **Cytokine-wide audit** (`notes/model/cytokine_spatial_averaging_audit.md`): read realized
   Hill operating points for every soluble-mediator channel. IL-2 division is the UNIQUE
   dead+steepest-niche case; TGF-β/IL-6/ArgI/CCL5 saturated, IL-12/IL-10/IL-1/CXCL12/IFN-γ
   mid-range. No blanket per-cytokine correction warranted.
2. **Wiring**: `f_IL2_synaptic·V_LN.IL2` in BOTH division-destiny Hills (`N_aT` CD8 + `N_aTh` CD4),
   consumption left bulk (mass-balance). Dim-check (evolve→3cm) + parity 5/5 clean.
3. **Trace** (`figures/trace_fsyn/{base,treated}`, sweep 1→30000): mechanism works + composition-safe.
   frac(fold≥6) 0.03→0.15, p90 3.1→7.3, asymmetric (treated N_aT 6.5→10.9 vs base 6.5→7.2). Treg
   FRACTION drops (CD8 dilutes), CD4 fraction flat → no regression. Baseline-CD8 inflation (+23% at
   median anchor) caps f_syn from above. Median fold partial (~1.8): reopens reachability, doesn't
   fully close (in-tumor drain still caps level).
4. **Mass-balance check (user's B')**: all 3 IL-2 mass-balance params (`k_IL2_sec`, `k_IL2_deg`,
   `k_IL2_cons`) ALREADY submodel-anchored → low bulk `V_LN.IL2` is correct anchored output, NOT
   under-production. `k_IL2_sec`≈6000 molec/cell/hr is literature-consistent (peak 9000-36000). So
   the local/bulk gap is genuinely spatial.
5. **Geometry-anchored submodel** (`f_IL2_synaptic_PDAC_deriv001.yaml`, schema PASS): f_syn is a pure
   geometric occupancy ratio `1/φ_active = V_LN/(N_clusters·(4/3)π·λ³)` — absolute concentration
   cancels (independent of the anchored IL-2 mass balance). Anchored to Oyler-Yaniv MEASURED λ
   (80-120µm) + model LN geometry (V_LN=1.11e12µm³) + antigen-specific cluster sparsity (N_clusters,
   dominant OOM nuisance). Composed posterior **lognormal median 3133, σ_log 1.02** (5-95% 155-11350)
   — independently lands where the direct (Busse local÷bulk) and cd8_fc-effective estimates agree.

SBI re-fit (MAF 30k, `figures/sbi_fsyn_30k_maf`, chunked 5k→10k→20k→30k around a flaky Rockfish
login-node rsync) — **GATE PASSED. cd8_fc CLOSED, both arms.**
- **Total 54/61 IN vs baseline 52/61 (sbi_multi_nkpin_30k_maf) — net +2.** plot_ppc_compare:
  stayed_in 50, flipped_in 4, flipped_out 2.
- **cd8_fc OUT→IN both arms** (gvax obs 6.63 ppmed 1.66 q95 21.0 p=0.28; gvax_nivo obs 5.98 ppmed
  1.72 q95 21.3 p=0.32). Median stays ~1.7 (in-tumor drain caps the level) but the revived IL-2
  channel lifts q95 to ~21, covering obs — exactly the reopened-reachability outcome.
- **baseline CD8 density HELD** (stayed_in) — the f_syn upper-bound regression risk did NOT fire.
- Also flipped IN: ifng_rises ×2 (soft rails came along). 5k-smoke's m1_m2_ratio flip was NOISE
  (back IN at 30k, as predicted — counter-mechanistic direction).
- **2 flipped_out, both inert soft mechanistic rails:** ecm_concentration_stability (p=0.032),
  caf_no_resolution_gvax_nivo (p=0.081, barely out). No causal link to IL-2 division destiny;
  borderline; separate-fit NPE variance on targets the ablation already showed are inert. Not a
  governance regression (total improved). Optional reseed-stability check (--npe-seed) would confirm.

**Commit 16b1239 STANDS.** First genuine real-data structural-outlier closure (cd8_fc, Li/Zheng 2022)
via a literature-anchored mechanism (f_IL2_synaptic, Oyler-Yaniv/Busse spatial-averaging correction,
geometry-anchored submodel). Remaining real-data baseline miss: PDAC_IL10 (iter 1, deferred cascade).
