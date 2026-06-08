# Scoping: kill-rate reformulation for the frozen treatment arm

This is a scope-only handoff for the keystone of the structural-outlier loop. No
model edits have been made. The point is to lay out what the change would be, what
the design choices are, and how we would know it worked, so you can approve a
direction before any rebuild.

## What is frozen, and why it is one problem not two

Two calibration targets miss under both the NSF and MAF estimators, so they are
about model structure rather than inference:

- `tumor_fold_d21` (both GVAX and GVAX+nivo): the data shrinks the tumour to
  0.84-0.91 of baseline by day 21, the model grows it to 1.22-1.28. The posterior
  is tight and on the wrong side, p around 0 to 0.03.
- `cd8_fc` (CD8 fold-expansion, both arms): obs around 6, model median 1.4-1.7.

They are not independent. The posterior pairwise tension in the current MAF run
makes cd8_fc the single strongest competitor of tumor_fold, phi = -0.28 with a
co-reach deficit of 0.33 (the largest of every tumor_fold pair; cd8gzmb_fc is next
at -0.19). In plain terms the model cannot expand CD8 and shrink the tumour in the
same parameter draw. When a draw lands in the high-CD8 corner the tumour grows;
when a draw shrinks the tumour, CD8 does not expand. Both targets are two faces of
the same kill-arm deficit, which is why fixing either one alone has never held.

This supersedes the optimistic note near the bottom of
`treatment_response_gain_trace.md` ("post-C_cap0: cd8_fc ~5.1, tumor_fold ~1.1,
accept the near-miss"). That verdict came from a `figures/sbi_multi` run that was
overwritten on 2026-06-05. Every current run shows the arm frozen again.

## Why the cheap fixes are gone

Walking the protocol's allowed-moves list, cheapest first:

- Unit or mapping bug: no. tumor_fold is a dimensionless ratio of cancer-cell
  counts at day 21 over day 0, and the Zheng 2022 shrinkage is real.
- Widen a CSV-only prior, or shift a CSV-only median: no. The relevant knobs
  (k_C1_growth, p_T_kill_per_contact, v_T_search_volume, R50_Treg, k_Treg_pro_tumor,
  k_CD8_T_pro) are all submodel-anchored, so a CSV edit is shadowed and does nothing.
- Re-source a submodel target: the prior session checked provenance on each of
  these and they hold (Ki67 burdens for the proliferation rates, Blood 2009 for
  R50, in-vitro killing for p_T_kill, clinical VDT for growth).

What is left is the kill-rate functional form itself.

## The reaction, and the structural problem with it

The effective per-cell killing rate is a repeated-assignment rule in
`core/modules/Teff_module.m:351`:

```
k_C_Tcell_eff = p_T_kill_per_contact * v_T_search_volume * V_T.CD8 / V_T / cell
                * (1-H_pore_T)
                * V_T.CD8/(V_T.CD8 + K_T_Treg*Tregs_ + cell)
                * (1-H_PD1_C1)
                * (1-Emax_TGFb_Teff*H_TGFb_Teff)
```

It already carries a TODO (lines 348-350) noting that it conflates spatial access,
functional suppression, and synapse-level inhibition into one rate, and suggesting
a decomposition into infiltration flux times contact rate times per-contact kill
probability.

Two structural issues drive the freeze, both from using whole-tumour bulk-averaged
densities:

1. Multiplicative stacking of independent brakes. At the current posterior
   (gvax+nivo, day 21) the factors are roughly ECM access 0.34, Treg gate 0.044,
   TGFb 0.625, PD-1 fully relieved by nivo. Multiplying gives about 0.009, a 100x
   suppression. Three partly-redundant suppression mechanisms multiply as if fully
   independent, so the rate is crushed even when no single brake is extreme.

2. The Treg gate uses the bulk Treg:CD8 count ratio. With Treg:CD8 around 6.7:1 at
   the posterior median, and R50 around 0.31 (a contact-ratio value from a
   suppression assay), the gate sits deep in its suppressed regime. The assay
   measured contact ratios; applying it to a well-mixed bulk ratio over-counts
   suppression at tissue scale.

The CD8 prefactor has the mirror-image problem: it uses V_T.CD8 / V_T, the bulk
density. Real CTLs co-localise at tumour nests, so the effective local density that
matters for killing is well above the bulk average. The bulk prefactor makes the
unsuppressed kill ceiling too low, which is the cd8_fc side of the conflict.

## Candidate reformulations

These are not mutually exclusive; the likely answer combines a composition change
with a co-localisation prefactor. Listed roughly cheapest to most involved.

1. Soften the suppression composition. Replace the product of the three brakes with
   a gentler combination that does not triple-count redundant mechanisms. Two shapes
   worth prototyping: a dominant-gate `min()` over the brakes (only the worst one
   binds), or a saturating combination with a floor so the brakes cannot drive the
   rate arbitrarily close to zero. This directly attacks the 100x stacking.

2. Re-express the Treg gate so it is less sensitive to the bulk count ratio. Keep
   the Blood 2009 contact-ratio biology but apply a higher effective R50 to the bulk
   quantity, reflecting that mean-field averaging dilutes local contact suppression.
   This is a principled change to which quantity the anchored value applies to, not
   a retune of the anchored value itself.

3. Add a CD8 co-localisation prefactor. Replace the bulk V_T.CD8/V_T prefactor with
   a local-effective density, for example by multiplying in an infiltration or
   co-localisation factor so that modest bulk CD8 maps to a higher effective killing
   density. This lifts the unsuppressed ceiling and is the most direct route to
   raising cd8_fc and shrinking the tumour together. It is also the change the
   existing TODO points at.

The prior session's analytic back-outs suggest no single one of these suffices on
its own (an R50 sweep alone left tumor_fold flat; a priming-only sweep also flat),
which is the expected signature of a conflict that needs correlated knobs to move
together. Plan to prototype a composition change and a co-localisation prefactor as
a pair, then let a joint re-fit move the anchored knobs together.

## How we would know it worked

The test gate is co-reachability, not either target alone. Concretely:

- Break the conflict: the cd8_fc x tumor_fold anti-correlation should weaken from
  phi = -0.28 toward zero, i.e. some region of parameter space should produce both
  high cd8_fc and tumour shrinkage at once. Check this on the fresh run's
  `diagnostics/posterior_pairwise_tension.csv`.
- Move both targets inside: tumor_fold and cd8_fc should both land in their
  posterior-predictive 90% CI in `posterior_predictive_coverage.csv`.
- Do not regress the total. Baseline to beat is the MAF run at 52/61 inside. In
  particular watch the baseline TME composition targets and the diagnosis snapshot,
  since the kill rate also runs during evolve-to-diagnosis.
- The model must still reach the diagnosis state without a CVODE crash. The prior
  session found growth and carrying-capacity are coupled, so any change that touches
  effective killing during evolve-to-diagnosis needs an evolve check first.

A cheap pre-check before paying for a full re-fit: prototype the new rule, run a
posterior-overlay cloud trace at the current MAF posterior for gvax+nivo at day 21
(`scripts/trace_at_posterior_overlay.py`), and confirm the day-21 tumour fold drops
below 1 in a meaningful fraction of draws while CD8 expansion holds. If the cloud
does not move, the re-fit will not either.

## The build and re-sim plan

This is a model-code change, so it follows the gate-heavy path in the runbook
(`notes/workflows/iterative_model_debugging.md`):

1. Edit `tcellEffRuleTxt` in `core/modules/Teff_module.m`. If the new form needs a
   parameter (for example a co-localisation factor or an effective bulk-R50), add it
   to `parameters/parameters_PDAC.m` with a sourced note, and to `pdac_priors.csv`
   if it should be varied in SBI.
2. Run the MATLAB dim-check first (`evolve_to_diagnosis`); SimBiology rejects
   ill-formed reactions that the C++ codegen would silently pass through.
3. `make refresh-cpp`, then `make parity` to confirm MATLAB and C++ agree.
4. Scoped SBI re-fit. Start small (baseline-only or a few thousand sims) to confirm
   the cloud moves, then a full 30k MAF re-fit for the coverage gate. The keystone
   touches all four scenarios, so the full re-fit is the real test.
5. Compare with `scripts/plot_ppc_compare.py --pre-run-dir figures/sbi_multi_nkpin_30k_maf
   --post-run-dir <new>` to see which targets flipped, and re-read the pairwise
   tension to confirm the conflict actually broke.

Each biological change is its own commit with the mechanism and source stated, per
the loop's governance.

## One caveat worth surfacing before you commit

The prior session's deepest finding was that growth and carrying-capacity are
coupled: lowering k_C1_growth to the clinical VDT broke evolve-to-diagnosis because
the tumour could no longer reach diagnosis size, and C_cap0 was the partial fix for
that. A kill-rate change does not touch growth, but it does run during
evolve-to-diagnosis, so it can perturb the diagnosis state the baseline targets are
calibrated against. The honest risk is that opening the kill rate enough to shrink
the treated tumour also nibbles the untreated diagnosis tumour, trading the
treatment targets against the baseline TME composition. That is exactly what the
co-reachability and no-total-regression gates above are there to catch, and it is
the main reason this is a sprint rather than a one-line edit.
