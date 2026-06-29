# Base tumor-killing deficit — investigation

## The problem

The model cannot reproduce treatment-induced tumor response. Under neoadjuvant
GVAX+nivo the simulated tumor *grows* monotonically (3 → 14 cm over the long
horizon; d21 fold ~1.27), whereas the data show a modest shrinkage (Li/Heumann
`tumor_fold_d21` ~0.84). This is the same deficit behind the misspec-audit
conflict cluster `cd8_fc` ⨯ `tumor_fold`, and it is what blocks the urelumab
survival mechanism from expressing: every treatment-response thread bottlenecks
here.

Quantitatively the gap is ~5× more killing. Observed net rate ln(0.84)/21 =
−0.0083/day; model net rate ln(1.27)/21 = +0.0114/day; difference ≈ 0.02/day. The
realized killing rate `k_C_Tcell_eff` at d21 is ~4.3e-3/day.

## Where it bottlenecks (not cell supply)

The constraint is *downstream* of effector supply:

- The Tpex reservoir is large (`CD8_pex` ≈ 1.25e7, ~30% of bulk CD8) and bulk CD8
  is ~4e7 — there are plenty of effectors. Mobilizing more (urelumab
  reinvigoration, recruitment) barely moves bulk CD8: it hits the
  carrying-capacity cap `rho_CD8_max` (≈ 7e7 cells at V_T≈14 mL; `CD8_T_tot` is
  already ~6e7).
- Killing is throttled by ECM pore exclusion: `H_pore_T` ≈ 0.84 at d21, so cells
  kill at `(1 − H_pore_T)` ≈ 16% of rate — a 6× throttle. Analytically, removing
  this throttle takes killing to ~2.7e-2/day and flips net growth negative
  (fold ≈ 0.78), i.e. it would *match* the observed response.

So `H_pore_T` is the dominant lever, with `rho_CD8_max` a secondary cap.

## Two candidate root causes

1. **Collagen — traced and GROUNDED, not the culprit (surge hypothesis refuted).**
   `H_pore_T` = 1/(1+(d_pore/d_crit_T)^n_pore), d_pore = d_pore_ref·(phi_col_ref/
   phi_collagen)^0.5, d_pore_ref = 3.5 µm, d_crit_T = 2.3 µm, n_pore = 4.
   H_pore_T=0.84 ⇒ d_pore≈1.55 µm ⇒ phi_collagen ≈ 23.5%.

   The earlier "phi rises 14× over the treatment window" surge story was an
   artifact of a units mismatch, now resolved (`trace_collagen_pore.m`,
   `trace_collagen_balance.m`):

   - phi_collagen is **steady ~23.5% from day 0** (climbs only to ~25% by d30),
     not a treatment surge. The throttle is a diagnosis-state property.
   - The "1.7% at diagnosis" was the `evolve_to_diagnosis` debug print, which
     divides collagen mass by the **true dense-fibril density 1400 mg/mL**. The
     model's `phi_collagen` divides by `rho_collagen = 103 mg/mL` — a deliberate
     **scaffold-equivalent (includes void space)** density (Valderrama 1991 +
     Wolf 2013). Same 343 mg, 13.6× apart purely from the density convention.
     The scaffold convention is the physically correct one for pore size:
     d_pore ∝ phi^(−0.5) is meshwork (Ogston) scaling — pore size is set by how
     much *space* the fiber network pervades, not the dense-fibril volume.
   - **Per-cell secretion is literature-anchored.** Basal floor
     `k_col_myCAF_sec·f_col_basal = 7.5 pg/cell/day` sits inside Illsley 2000's
     1.7–9.3; realized rate with TGFb drive ~13–14 pg/cell/day, steady.
   - The collagen *mass* climbs (343→537 mg over 30 d) only because **myCAF
     headcount grows** (5.9e8→8.6e8 over 30 d; 6× over 180 d) via the
     `f_stroma_max·C_total`-coupled carrying capacity as the uncontrolled tumor
     expands — compounded by slow ~100 d turnover (k_col_deg=0.007/day). Collagen
     is a *participant in the desmoplastic feedback loop*, not an independently
     mis-specified rate.
   - The operative pore-throttle quantity is the **5.1× collagen enrichment over
     normal pancreas** (phi/phi_col_ref = 23.5/4.6), which is convention-free and
     biologically reasonable for PDAC desmoplasia. So the throttle severity is
     real biology routed through a steep pore→kill map, not an over-production
     artifact.

   ⇒ Collagen is grounded. The lever is **not** "damp collagen secretion"; it is
   the formulation in cause (2).

2. **Pore-exclusion / killing conflation (formulation) — the live lever.**
   `H_pore_T` is a
   migration/access barrier (pore size vs nucleus deformation, Wolf 2013), but it
   is applied as a multiplicative throttle on the *killing rate of CD8 already
   inside V_T*. Cells that already infiltrated get penalized again for pore size
   when they kill — conflating infiltration flux with per-contact cytotoxicity.
   The existing TODO at `Teff_module.m:459` flags exactly this ("k_C_Tcell_eff
   conflates spatial access, functional state, and synapse-level inhibition...
   decompose into infiltration flux × contact rate × per-contact kill
   probability"). The faithful fix is to move pore exclusion onto the CD8 *influx*
   (recruitment) and let infiltrated cells kill at the access-independent rate.

With (1) ruled out (collagen is grounded; the throttle is real biology, not
over-production), the live lever is (2): the pore barrier is applied to the
*kill rate of already-infiltrated CD8*. `H_pore_T` appears in exactly ONE rate in
the model — the `k_C_Tcell_eff` kill rate (grep-confirmed); it is nowhere in CD8
supply.

## Counterfactual trace — settles "remove vs move" (`trace_pore_throttle_cf.m`)

Three formulations, each evolved to its own 3 cm diagnosis then run Arm B 21 d:

| config | CD8_T_tot(d0) | kC(d0) | C1 fold(d21) |
|---|---|---|---|
| baseline (throttle on kill)      | 2.50e7 | 2.80e-4 | **1.27** (grows) |
| kill-free (throttle removed)     | 2.50e7 | 1.63e-3 | **0.945** (shrinks) |
| moved (throttle → CD8 influx)    | 7.73e6 | 2.28e-4 | **1.28** (grows) |

Reading:

- **Removing the throttle from killing is NOT a wash — it's the dominant lever.**
  CD8 count is *identical* with and without it (2.50e7), confirming the count is
  set by in-tumor proliferation/death, independent of `H_pore_T`. The kill rate
  jumps 5.8× (≈ 1/(1−0.83), exactly the throttle factor) and tumor fold flips
  +27% → −5.5%.
- **"Moving" the throttle onto influx IS a wash (slightly worse).** Throttling the
  `q_CD8_T_in` recruitment 6× drops CD8 3.2× (2.50e7 → 7.7e6) — so influx is NOT
  negligible at the median (it feeds ~⅔ of the steady-state pool, contra the
  Teff_module:308 comment, which was about the zero-collapse *tail*, not the
  median). Lower count cancels the un-throttled rate; kC returns to ~baseline and
  the tumor still grows (fold 1.28). The throttle is conserved across the
  relocation. ⇒ **The note's old "faithful fix = move to influx" is falsified.**
- **Even fully un-throttled the model reaches only 0.945, short of the 0.84
  target.** So the kill throttle is the dominant but not the sole deficit; the
  residual is expected to close via the urelumab `CD8_vic` bypass-killing arm
  (already built) + SBI pulling effector/kill parameters.

## Implication for the fix

Don't *relocate* the pore penalty — that just trades count for rate. The lever is
to **reduce the net pore penalty on antitumor activity** (the current ~6× is too
severe to admit any response), with a defensible mechanism:

- **(a) Partial kill penalty.** Replace `(1−H_pore_T)` on the kill rate with
  `(1 − f·H_pore_T)`, f<1. Justification: CD8 in V_T arrive substantially via
  *in-tumor proliferation* (logistic, `rho_CD8_max` cap) — cells that divided in
  situ are already past the pore barrier and shouldn't be re-penalized for it when
  they kill. Some penalty stays (stromal segregation of infiltrated cells from
  cancer nests is real), but not the full migration barrier.
- **(b) Treatment-relieved remodeling.** Make the throttle relax under therapy —
  immune-driven ECM remodeling (IFNγ/M1-macrophage collagen degradation, or
  effector-memory MMP) opens pores as the response builds. Currently collagen
  *rises* under treatment (myCAF grows with the uncontrolled tumor; section 13 of
  the urelumab doc), so the throttle never lifts — biologically backwards for a
  responder.

(a) is the cleaner first move (one rate edit, anchorable via the in-situ-prolif
fraction); (b) is the mechanistically richer follow-on that also gives urelumab/
GVAX responders a stroma-softening feedback. Both are compatible.
