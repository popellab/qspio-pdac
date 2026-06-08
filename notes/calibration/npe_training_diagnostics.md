# NPE training: what the loss, SBC, and contraction can and cannot tell us

A working note from a session auditing the neural-network side of the SBI/NPE
pipeline (sbi_runner.py + qsp-inference). Two threads: the concrete state of the
training as run today, and the epistemics of how to judge whether the NN is the
bottleneck. The second thread matters more than the first, because it is easy to
draw a wrong conclusion from calibration diagnostics that look clean.

## What the audit found in the code

The transforms are essentially correct. Observables (x) get a PIT-to-normal
"Gaussian copula" transform; theta is fed to the flow in log space and z-scored,
with the copula only on the prior. That asymmetry is right: you Gaussianize the
conditioning input but you do not PIT the target, because PITing theta would
distort the density you are trying to estimate. The observed data x_obs is
transformed through the same per-scenario quantiles as the training data, so there
is no train/obs quantile mismatch. There is a minor plotting-position bias in the
array-based PIT (searchsorted/n_quantiles, versus the dict version's
(rank+0.5)/(n+1)), but it is immaterial here because nothing rails.

The out-of-support clipping worry turned out to be empirically absent. The PIT
clips u to [1e-10, 1-1e-10], so an observation beyond the simulated marginal would
saturate at about plus/minus 6.36 in copula space, a 6-sigma conditioning point the
flow never trains near. But in the last 30k run every observed coordinate landed in
[-1.84, +1.96]; none were in the clipped tail or even beyond 3 sigma. So x_obs sits
comfortably inside the trained conditioning manifold, and the persistent structural
outliers are not outliers because their observation is off the edge of where the
flow was trained.

The training regime, by contrast, is pathological. The flow is 8.28 million
parameters estimating a 235-dimensional theta from 61 observables on 22,174 training
rows -- roughly 374 NN parameters per training sample. None of the regularization
knobs has ever been set: learning rate, weight decay (not exposed by sbi's train at
all), validation fraction, early-stop patience, and gradient clip are all at sbi
defaults. The learning curve is unambiguous: validation loss bottoms at epoch 3
(235.8 nats) and then rises monotonically for twenty straight epochs while training
loss keeps falling, until early stopping fires at epoch 23. sbi keeps the best-val
model, so the posterior actually in use is about three epochs of training; the rest
of the 500-epoch budget only documents the overfitting. And the recovery diagnostic
reports zero of 235 parameters recovered at R^2 above 0.5.

Why the earlier capacity sweep missed this: it varied 128-256 hidden and 7-11
transforms and found R^2 flat, concluding "degeneracy, not expressivity." That is
correct for R^2, but every point in that sweep was already in the
millions-of-parameters overfitting regime, R^2 is degeneracy-limited while
calibration is regime-limited, and the sweep never looked at the validation curve or
at coverage. So "expressivity is not the bottleneck" and "the training regime is
pathological" are both true and not in conflict.

Why it matters beyond the NN: an over-parameterized flow that overfits produces
overconfident, miscalibrated posteriors. That feeds directly into the coverage
failures and within-cluster conflicts that the observation-noise note
(observation_noise_and_virtual_patients.md) attributes to noise models and model
structure. Some unknown fraction of those could be NPE overconfidence rather than
misspecification, and the two cannot be cleanly separated until the posterior is
known to be honestly calibrated.

## SBC and contraction: two axes, and a third they cannot see

SBC (simulation-based calibration) is cheap with amortized NPE. The joint draws are
already the test set, "posterior sample" is just forward passes through the flow (no
MCMC, no re-simulation), and you rank each true theta within its posterior samples
and check the ranks are uniform. The machinery already exists in the workflow
(eval_npe_theta_space produces sbc_ecdf plots and local_calibration.csv); it is
gated off by default for fast iteration.

The key framing is that posterior quality has two independent axes, and a third that
is easy to conflate with them:

Honesty (calibration): do the credible intervals have the coverage they claim? SBC
tests this.

Sharpness achieved: does the posterior actually use x, or hand back the prior?
Contraction (posterior width versus prior width) measures this, for the particular
trained flow.

Sharpness achievable: the ceiling on contraction -- how much information x carries
about theta in principle. This is the actual degeneracy question, and neither SBC
nor contraction-of-this-flow measures it.

Validation loss is a proxy that smears honesty and sharpness together. Once you
measure honesty (SBC) and sharpness (contraction) directly, the val-loss curve is a
redundant surrogate and where it bottoms stops mattering on its own terms. That
much supports the instinct that with cheap amortized SBC you do not need to fuss
over convergence of the loss.

## The trap: SBC plus contraction cannot diagnose the cause of contraction = 0

The mistake to avoid -- one I made and had to retract mid-discussion -- is reading
"SBC passes and contraction is about zero" as "the map is degenerate, the NN is not
the bottleneck." It does not follow. A calibrated-but-uninformative posterior (one
that returns the prior) passes SBC perfectly, because returning the prior is honest,
and its contraction is zero by definition. But contraction = 0 has at least three
causes that SBC plus contraction cannot tell apart:

1. Degenerate map: x genuinely carries no information about theta. The ceiling is 0.
2. Unconverged or badly optimized NN: information exists but this run did not extract
   it (stopped at epoch 3, wrong LR). Ceiling > 0, achieved 0.
3. Regime-limited NN: it converged, but to an architecture/regularization regime that
   cannot represent the posterior's sharpness. Ceiling > 0, this regime's achievable
   is about 0.

All three produce the identical signature: an honest posterior that hands back the
prior. SBC passes in every case; contraction is zero in every case. So the pair
certifies "honest and uninformative" and is silent on why -- in particular silent on
whether the NN converged and on whether the information is even there to extract.
And the warning signs in the current run (R^2 = 0 on all 235 params, val loss
bottoming near what is plausibly the prior entropy) are exactly what a flow collapsed
toward "return the prior" looks like, which is the corner where SBC gives a clean
bill of health to a useless posterior.

"Converged," "well-informed," and "calibrated" are three separate properties. A flow
can converge to the prior (converged, uninformative, calibrated). It can be stopped
early (unconverged, uninformative, calibrated). SBC certifies only the third.

## Measuring the ceiling, flow-independently

To separate degenerate map from NN-did-not-converge you need an estimate of the
achievable information that does not come from the same flow whose adequacy is in
doubt. Cheap to less cheap:

Reference estimators on the cached (x, theta). Fit a linear-Gaussian posterior
(theta on x) and a flexible one (random forest, kNN, or gradient boosting). If even
the linear model recovers signal (nonzero R^2 or contraction), the information
exists and the NSF's zero is a training failure -- the NN is the bottleneck. If a
flexible model also recovers nothing, that is evidence (never proof) of a real
ceiling. A simple estimator finding signal is a lower bound on extractable
information; a flexible one finding none is the strongest cheap evidence for
degeneracy. This runs in seconds with no retrain, and a linear model beating the
8.3M-parameter flow would be both damning and immediately actionable.

A direct mutual-information estimate I(theta; x) (Kraskov kNN-MI, or MINE). Noisy
but flow-independent. About zero means degenerate; greater than zero with flow
contraction about zero means the flow failed.

A regime/seed sweep judged on contraction-while-SBC-calibrated, not on val loss or
R^2. This is the real convergence test: if any regime pushes contraction up while
staying calibrated, the original had not converged to the ceiling; if many regimes
plateau at the same low contraction, that is evidence of a ceiling.

## Corrected experiment plan

SBC plus contraction is necessary but not sufficient to conclude anything about the
map. The sequence that actually adjudicates:

1. Turn on eval_npe_theta_space and read SBC plus contraction for the current flow.
   This tells you honest-vs-not and sharp-vs-not for what is trained today.
2. Run the reference-estimator battery on the cached (x, theta) -- the flow-
   independent ceiling probe. This is the step that separates "degenerate map" from
   "NN underperforming."
3. Only if the ceiling looks above zero, run the regime sweep (smaller net, theta
   reduced to a PRCC tier, lower LR, bigger batch) judged on contraction-while-
   calibrated. Reducing theta from 235 to the PRCC-significant 30-70 is the most
   principled lever, since modeling a 235-dim density from 22k rows when only tens of
   dims are identifiable is what drives the memorization.

The decision rule: reference estimators find no signal -> degeneracy is the binding
constraint, redirect effort to structure/identifiability, stop tuning the NN.
Reference estimators find signal that the flow misses -> the NN is leaving
performance on the table, and the regime sweep is worth it. Either outcome is
decision-useful, and neither can be reached from SBC and contraction alone.

## Result of the ceiling probe (2026-06-07)

Ran the Axis-3 reference probe on the cached 30k tensors (x_train.pt copula space,
theta_train.pt log space), own 80/20 split, /tmp/axis3_probe.py. Verdict: the map
is NOT degenerate for the parameters that matter, and the flow is being beaten by
ordinary least squares.

The trained 8.3M-parameter flow reports 0 of 235 params recovered at R^2 > 0.5. A
plain linear regression on the same (x, theta) recovers 32 params at R^2 > 0.1, 8 at
> 0.3, and 3 at > 0.5, max R^2 = 0.675. The top hits are mechanistically exactly the
identifiable ones: cDC1_recruit_target_T (0.675), cDC2_recruit_target_T (0.625),
k_CD8_exh_death (0.544), k_Treg_pro_tumor (0.464), k_cell_clear (0.431), the VEGF
rates, k_C1_growth, initial_tumour_diameter. Model-free kNN mutual information
independently confirms the signal: 25 params with single-feature MI lower bound
> 0.05 nats (max 0.42), agreeing with the model-based bound (35 params > 0.05 nats).
Two flow-free methods both say the information is present.

So the degeneracy story was half right: the bulk (~200 params) genuinely are
degenerate (median R^2 ~ 0), but a clean ~30-param subset carries real signal the
flow fails to capture. This is the unconverged/regime-limited case, not the
genuine-ceiling case.

The most diagnostic detail is that linear beats random forest and kNN by a wide
margin on several params (k_CD8_exh_death linear 0.544 vs RF 0.074; k_Treg_pro_tumor
0.464 vs 0.168). That is the signature of theta depending on a diffuse linear
combination of many weak x-features, which OLS captures and axis-aligned/local
methods miss. The recoverable posterior mean is therefore near-linear in copula
space, which a flow represents trivially -- so the flow's failure is squarely the
training regime (over-parameterized, overfits at epoch 3), not capacity and not a
missing map.

Consequence beyond the NN: the dropped params (cDC1/cDC2 recruitment, k_CD8_exh_death,
k_Treg_pro_tumor, k_IL10_sec, k_CD8_basal_exh) are precisely the drivers of the
persistent-outlier cluster (GVAX/DC-priming cascade, CD8 exhaustion, Treg, IL-10).
So some fraction of what has been attributed to structural conflict on those targets
may be the NPE failing to invert a recoverable, linear map and emitting an
overconfident wrong posterior. Those misses cannot be cleanly blamed on model
structure until the NPE recovers the information OLS proves is present.

Caveat: this compares the flow's aggregate (0/235 > 0.5) against OLS per-param; the
flow's per-param R^2 on this exact subset comes from an eval-on retrain, which is the
next step. The OLS-0.675-vs-flow-best-<0.5 gap is large enough that the conclusion is
robust to that.

Next step (justified, not speculative): the regime grid on cached tensors, tier
{1, 2, None} x arch {(64,5), (128,7), (192,9)}, scored on ECE (SBC),
contraction-while-calibrated, and recovery R^2 versus the OLS/MI ceiling established
here, with a linear-Gaussian surrogate as the x1 control. PRCC-tier reduction is the
key lever: dropping the ~200 degenerate dims removes the memorization load and
concentrates the flow on the ~30 it should recover. Because the signal is linear,
tier-2 (70 params) plus a much smaller net should recover most of what OLS finds
while staying calibrated.

## Estimator grid result (2026-06-07)

Ran two grids on the cached tensors (driver: scripts/slurm_array.py +
npe_grid_array.py on Rockfish, job 25401847, all cells COMPLETED). Grid 1 swept tier
{1,2,None} x arch {64/5, 128/7, 192/9}; grid 2 swept estimator class at full dim and
added the proper scoring rule, mean held-out log q(theta_true | x).

Grid 1 findings: recovery count is fixed by tier not architecture (tier1->3, tier2->5,
tierNone->8 params at R^2>0.3, identical across net sizes); bigger nets only worsen
over-spread and calibration (tierNone contraction -0.032 -> -0.074 as 64->192h) and
overfit earlier (val-min epoch 5->4); and PRCC-tier reduction HURT recovery (tier1/2
got 3/5 vs tierNone's 8) because PRCC ranks output-sensitivity, not identifiability,
and drops the identifiable params (cDC1/cDC2 recruitment, k_CD8_exh_death).

Grid 2 (full dim, with log-density; higher = better):

  cell           R2>0.3  R2>0.5  contraction  calib  logdens   val-min ep
  OLS_lin_gauss     8       4       +0.016     0.70   -231.4      --
  nsf_h64_t5        8       3       -0.030     0.65   -231.2       5
  mdn_h64_c1        0       0       +0.003     0.57   -235.8       2
  mdn_h128_c1       0       0       -0.007     0.66   -235.8       1
  mdn_h64_c2        0       0       -0.006     0.69   -236.3       1
  maf_h64_t3        9       3       +0.012     0.64   -225.8      82

Verdict: the small MAF (3 transforms, 64 hidden) wins the scoring rule (-225.8, ~6
nats over OLS/NSF), recovers the most params (9), has positive contraction, stays
calibrated, and is the ONLY estimator that trains without the epoch-3 overfit (val-min
epoch 82, vs 1-5 for everything else). All three MDN variants fail (0 recovery, worst
log-density, overfit at epoch 1-2) -- the conditional-Gaussian intuition is wrong here.
OLS ties the production-style NSF on log-density and both lose to the MAF; OLS's only
edge (guaranteed positive contraction) is a Gaussian artifact, not more information.

Recommendation: keep SBI/NPE but set posterior_nn to model='maf', num_transforms~3,
hidden_features~64, full dim, no PRCC tier. Do not run a hyperparameter sweep -- the
ceiling is the map (~8 identifiable params), not optimization. And because the
production NSF was failing to invert a recoverable near-linear map, re-judge the
persistent-outlier targets (GVAX/DC-priming, CD8 exhaustion, Treg, IL-10) after
retraining with the MAF -- some of their "structural conflict" may be NPE under-fitting.

## End-to-end confirmation on the full pipeline (2026-06-07)

Set the MAF as the sbi_runner default and reran the exact 30k empirical-noise config
(reused pool, only the estimator swapped) -> figures/sbi_multi_nkpin_30k_maf. Point
coverage improved 50/61 -> 52/61 inside the 90% CI. Per-target flips vs the NSF run:
moved INSIDE = m1_m2_ratio, cd8gzmb_fc_gvax (both former persistent-outliers),
ecm_concentration_stability; moved OUTSIDE = ifng_rises_gvax_nivo (partner already
out). The OVL(y_rep, obs) metric barely moved (median 0.47 -> 0.48), as expected
since that overlap is dominated by observation-noise width, not posterior
calibration. The 9 targets still outside under BOTH estimators (PDAC_IL10,
exhaustion_worsens, cd8_fc x2, ifng_rises x2, tumor_fold x2, mdsc_expands) are
estimator-independent and now cleanly attributable to model structure -- the real
worklist. Net: the MAF switch confirmed two former "conflicts" as NN artifacts and
sharpened the NN-limited vs structurally-limited split.
