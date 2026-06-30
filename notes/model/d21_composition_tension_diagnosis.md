
---

## CD137 / cd8cd137 cluster — DIAGNOSED (accept + document), 2026-06-19

**Loop hypothesis (CD137 mechanism mis-specified) is REFUTED.** Diagnose-only, no build.

**Observable.** `cd8cd137_pct_inTLA_*` = CD8_TLA_act / (CD8_TLA + CD8_TLA_act),
the within-TLA CD137+ fraction (Heumann 2023 Fig 5b mIHC). Three arms:
- gvax (no agonist):       median 1.50%  CI95 [0.35%, 3.06%]  (n=7, bimodal, one ~63% outlier)
- gvax_nivo (no agonist):  median 0.59%  CI95 [0.07%, 1.14%]  (tight)
- urelumab (4-1BB agonist):median 82.7%  CI95 [62.8%, 91.8%]

**Mechanism (tla_module.m).** CD8_TLA -> CD8_TLA_act at
`k_CD137_act*(f_act_base + (1-f_act_base)*H_CD137_T)*CD8_TLA`, H_CD137_T =
aCD137/(aCD137+CD137_50) (=0 without urelumab). Out of act: k_CD137_deact (->TLA),
k_TLA_egress (->CD8), k_CD8_death. QSS fraction phi = R*g/(1+R*g) where
R = k_CD137_act/(k_CD137_deact+k_TLA_egress+k_CD8_death) and g = f_act_base (H=0)
or ~1 (H=1). So **floor = R*f_act_base/(1+...)**, **ceiling = R/(1+R)**.

**f_act_base is NOT submodel-anchored.** The k_CD137_act submodel (GlezVaz2022 Fig
1G) sets H_CD137_T≈1 (saturating agonist), so the gate = 1 and f_act_base CANCELS.
It only identifies k_CD137_act (+ a nuisance MFI plateau). f_act_base is a free
CSV prior (median 0.01, sigma 1.0). The earlier "shadowed" read was a false
positive — f_act_base appears only in the submodel's *rationale text*.

**Current state (v29, mean 1.396).** gvax 1.25σ (fit), urelumab 1.44σ (fit, ceiling
slightly high 0.877 vs 0.827), **gvax_nivo 3.46σ (MISS)**. Prior-center ceiling
84.7% already nails urelumab; posterior pulled f_act_base 0.01->0.0017.

**Root cause — shared floor, not a wall.** gvax and gvax_nivo both have H=0, so the
model gives them ONE floor (predictive medians 3.7% vs 3.6% — identical, as
expected). Data wants 1.5% vs 0.6%, but the two CIs OVERLAP at [0.35%,1.14%] — a
single floor near 0.8% fits BOTH. The fitted floor sits a hair too high, so
gvax_nivo's tight CI is the one that fails.

**Decisive reachability test.** Of 500 posterior draws, 8.4% (42) fit ALL THREE
arms' CI95 simultaneously (gvax 37% / gvax_nivo 10% / urelumab 84% individually).
=> The mechanism CAN fit all three; this is a posterior-CONCENTRATION miss, not a
structural/joint-likelihood wall. A strictly-better ridge point exists (raise the
free k_CD137_deact -> R~4.78: ceiling 0.827 AND floor ~0.8%, fits all three), but
SBI's joint optimum lands at higher R (gvax's 1.5% median + R-denominator coupling
to bulk-CD8 params pull R up), missing gvax_nivo by ~0.0002 above its CI.

**Why ACCEPT (no build).** The only lever that shifts the shared floor down is
f_act_base's prior median — lowering it to match the baseline arms is QSP-prior-
median tuning = observable-fitting (forbidden; feedback_no_prior_tuning). No
forward-model defect to fix (mechanism sound). A k_CD137_deact re-center is also
prior-tuning and likely ineffective (likelihood-dominated posterior, median 0.026
already below prior 0.05). gvax_nivo is n=7/bimodal/tight-CI whose feasible floor
overlaps gvax. => Accept the 3.46σ knife-edge residual. Corrects commit 89aecd5's
"fit in-sample" framing: gvax+urelumab ARE fit; gvax_nivo is the shared-floor
concentration miss, NOT propping.

---

## DC pair (cdc2_exceeds + cdc1_density) — OPENED, aligned not zero-sum, 2026-06-19

Two ≥2σ DC targets, **different compartments** (earlier zero-sum worry was wrong):
- `cdc2_exceeds_cdc1_gvax` (3.11σ, mechanistic): V_LN mcDC2/mcDC1 ratio. Data 3.16
  CI[1,10]. **Predictive median 18.9** (spread 2.0–261) — model OVER-shoots the
  mature LN ratio ~6× AND with ~130× variance.
- `cdc1_density_baseline` (2.39σ): V_T cDC1 density (cells/mm²). Data 7.82
  CI[2.1,29.2]. **Predictive median 1.48** — model UNDER-shoots tumor cDC1 ~5×.

**Both misses point the SAME way: cDC1 too low.** More LN cDC1 → more mcDC1 → ratio
down toward 3.16; more tumor cDC1 → density up toward 7.82. NOT a zero-sum ordering
constraint. Knobs: APC0_cDC1_LN free (post 2.6e5); APC0_cDC1_T submodel-anchored
(k_Mac_rec). k_APC_mat_cDC1 2.9 > k_APC_mat_cDC2 1.5 (cDC1 matures faster already).
GVAX routes matured APCs to mcDC2 (CLAUDE.md) → inflates the LN ratio under GVAX.

OPEN QUESTIONS (next, trace-first): (1) is the 130× ratio variance a structural/
conditioning issue (ratio of two small mature pools, GVAX-routing instability) =
legit fix, or just wide priors? (2) does raising LN cDC1 via APC0_cDC1_LN move BOTH
without prior-tuning, or is it observable-fitting like CD137's f_act_base? Trace LN
mcDC1/mcDC2 dynamics in gvax arm before deciding build-vs-accept.

## DC pair — DIAGNOSED (accept), 2026-06-19

Traced gvax + baseline LN/tumor DC at posterior overlay (figures/sbi_multi).

**cdc2_exceeds_cdc1_gvax (3.11σ) — accept.** The observable is NOT an absolute
ratio — it's a **fold-change ratio** [mcDC2(21)/mcDC2(0)]/[mcDC1(21)/mcDC1(0)]. It's
a `mechanistic-prior` target (CI[1,10]) whose stated *robust* claim is the ORDERING
(GVAX/GM-CSF expands cDC2 more than cDC1, ratio>1) — NOT the magnitude. The model
SATISFIES the ordering (pred 18.9 > 1); it overshoots the soft 3.16 magnitude guess.
Root: baseline (no-GVAX) LN has mcDC1≈5.6e3 vs mcDC2≈360 (15:1) because cDC2 matures
2× slower (k_APC_mat_cDC2 1.5 < k_APC_mat_cDC1 2.9, the latter submodel-anchored).
Tiny mcDC2(0) → GVAX flooding mcDC2 gives an explosive fold-change → ratio overshoots
with ~130× variance (ill-conditioned ratio-of-fold-changes of small pools). Absolute
LN mature ratio is 1.46 (well inside [1,10]). Closing the fold-ratio = raising baseline
mcDC2 via k_APC_mat_cDC2 = tuning one mechanistic prior to satisfy another. The robust
claim holds → ACCEPT (the magnitude/CI is a soft expectation; could be widened, user's
call — not a unilateral observable redefinition).

**cdc1_density_baseline (2.39σ) — accept.** Tumor cDC1 density too low (pred 1.48 vs
7.82) but REACHABLE (V_T.cDC1 p95 5e6 → density ~7.8). The only knob is APC0_cDC1_T,
which is a FIXED model constant (not in priors CSV, not SBI-varied) embedded in the
k_Mac_rec macrophage submodel forward model. Raising it to fit is circular (fitting a
homeostatic-density constant to its own density observable) AND risks destabilizing the
macrophage cluster (guard). Not worth it for a 2.39σ marginal miss → ACCEPT.

### Convergence note
With CD137 + DC closed, ALL 12 remaining ≥2σ targets are now individually diagnosed as
accept/anchored/conflicted/ill-conditioned (no clean structural lever, only prior-tuning
would close them). v29 (mean W 1.396, #≥2σ 12) is the practical terminus of the
hands-off structural loop. Session arc 2.145 → 1.396.
