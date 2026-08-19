# Emulator shrinkage and eq:gcorr

2026-08-06/07, revised 2026-08-08. Emulator `sweep4x/separate_s0` (separate
heads, 4x campaign, `train_2026-08b`). All readout-level figures are 54 readouts,
held out, on the **eq:gcorr pool** unless stated.

**Read the next section before any number below.** Every figure here was measured
on the eq:gcorr pool, which sits at standardised radius 15.3. The fit reads the
emulator at 6.5. The measurements are accurate and they describe a region the fit
never visits. Where this note says "the cloud at phi_0" it means the pool; the two
are not the same set, and the whole of the section below is about the difference.

## The pool was drawn where the fit does not read

The emulator's training pool draws `mu` from the stage-1 prior per row, so its law
has covariance about `Sigma_1 + Omega`. The fit runs at a single `mu`, namely
`mu_0`, the prior's own centre. In 271 dimensions a Gaussian holds no mass near
its own centre: `r^2 = sum_j z_j^2` has mean `P` and spread `sqrt(2P)`, so the
draw concentrates on a shell at `sqrt(P) +- 0.71` and its interior is empty.

| | radius from the training centre |
|---|---|
| training pool, 278,528 rows | median **16.43**, p10 15.45 |
| eq:gcorr pool, 16,384 rows | median **15.29** |
| the cloud the fit evaluates | **6.50** |

`sqrt(271) = 16.46`. The fit sits fourteen shell-widths inside the training data.
The mass of a 271-dimensional Gaussian within radius 6.5 is around `1e-52`, so no
number of draws from that law would have put a row there.

Readout IQR against radius, same nets, `omega` scaled:

```
omega scale    radius   median IQR
      1.00      6.50        9.128   <- the fit
      1.50      9.73        2.403
      2.50     16.20        3.553   <- the training shell
```

That is the whole of the negative derivative. Widening `omega` climbs out of the
hole toward the shell, so the spread collapses. It is a property of the emulator,
not of the model.

**Why nothing caught it.** Every marginal is right. `(mu_0 - x_mu) / x_sd` has
median 0.002 and max 0.273, and 0 of 271 parameters are half a training sd off
centre. The failure exists only in the joint geometry, and no per-parameter check
can see it.

**Eliminated first**, each by measurement, and each wrong:

- the unused status head. The emulator behaves the same on theta the simulator
  accepted (median IQR 2.707) and refused (2.675).
- mis-centring. Max offset 0.27 training sd; the cloud is well inside the hull
  parameter by parameter.
- bimodality. `IQR / (p40-p60)` is 2.70 against 2.7 for a lognormal, and 0 of 54
  readouts are below 1.5.
- the logit margin. Disabling it moves `s` from -4.83 to -5.00.
- a code bug in the composition. `readout_cloud` via `mech.g_fn` and `arm_forward`
  with the columns picked by hand agree to the digit: 2.468/2.468 on the pool and
  9.186/9.186 on the cloud.

**The simulator agrees with the emulator where the pool is.** Same 3,024 patients:
simulator median readout IQR 2.774, emulator 2.707. So the nets are not broken.
They were fitted and scored on a shell, and are read somewhere else.

**What this costs.** Every quality figure below characterises radius 15.3: the
correlations, the residual sds, the sd and IQR ratios, the `h_r` weight, and the
`lam` that was selected on them. eq:gcorr's `alpha` and `Gamma` were fitted at
15.3 and applied at 6.5, an affine extrapolation across the entire gap. None of it
is wrong as measurement and none of it certifies the operating point.

**The fix is to the pool.** A mixture of narrow clouds with an atom at
`(mu_0, 1)`, not one wide law. Width is not coverage in high dimensions: widening
moves the shell away from the evaluation point rather than filling anything in.
Verified at 2048 rows before spending any simulation: the cloud sits at radius
11.91 and component 0's rows at 11.94, the same distribution, with the remaining
components spanning 12.05 to 20.43 as the hedge.

## Result

eq:gcorr at `lam=1000`. Shipped coefficients: `gcorr_final/`. Mean over three
60/40 splits of the cloud pool:

| | median bias | IQR ratio | sd ratio | corr |
|---|---|---|---|---|
| uncorrected | 0.0787 | 0.9077 | 0.8700 | 0.8620 |
| alpha only | 0.0350 | 0.9173 | 0.8800 | 0.8617 |
| lam=10 | -0.0150 | 1.0007 | 0.9540 | 0.8583 |
| lam=1000 | **0.0033** | **0.9533** | **0.9200** | **0.8683** |
| lam=3000 | 0.0237 | 0.9273 | 0.8980 | 0.8640 |

**The translation to parameter bias is withdrawn.** Every "omega is x% inflated"
figure assumed `d log IQR / d log omega = 1`. Measured, it is about -4.8. See
"The derivative, and what it found instead". The ratios above are unaffected:
they compare emulator against simulator on the same patients. Only the
conversion to a bias on mu and omega is unsupported.

**Select `lam` on correlation, not on a spread ratio.** Correlation is
scale-free, so no added variance moves it; it rose at `lam=1000` in three of
three splits and fell at `lam=10` in three of three. Every spread-based
criterion rewards the underpenalised end, where `Gamma` fits noise and the noise
reads as spread. `fit_gcorr` still selects on species MSE, which picks 3000;
pass `--lam 1000`.

## The floor on shrinkage

`sd(pred)/sd(true) = corr` to within 0.003 in every arm and both regions:

| region | species sd ratio | corr |
|---|---|---|
| eq:gcorr pool (radius 15.3) | 0.913 | 0.910 |
| design scoring block (radius 16.4) | 0.873 | 0.870 |

(The residual sd figures first recorded beside these, 2.21 and 2.50, were
un-floored and are wrong. See the floor section.)

That equality is the signature of a predictor for which no rescaling improves
MSE. So no deterministic recalibration, in theta or in g-hat, can widen the
cloud without raising error, and the residual gap to 1.0 closes only by raising
`corr`.

The emulator is **better** on the eq:gcorr pool than on the design block, which
is wider. Every shrinkage figure quoted before 2026-08-07 was measured on the
design scoring block. Neither region is the one the sampler visits: they sit at
radius 16.4 and 15.3, the fit at 6.5, so this compares two places the fit does
not go. See the pool section.

## The floor

Training fits `log(max(Y, 1e-9 * p75))`. A tumour eradicated by day 21 puts
`V_T.C1` twenty decades under that floor, so un-floored those rows carry
residuals of fifty log units.

28 of 211 (arm, target) pairs have over 1% of training rows at the floor. Read
un-floored they average a residual sd of 4.16 against 1.98 for the other 183, and
`V_T.C1@21` reads 12.8 against 1.5 with them excluded. Mean over targets is 2.27
un-floored and 1.32 floored, which is the whole of the mean-against-median gap.

**The floor protects training; it was the diagnostics and `fit_gcorr` that
skipped it.** `fit_gcorr` regressed un-floored residuals, so `alpha`, a plain
mean, took roughly 0.44 of contamination on `V_T.C1@21` and the ridge spent its
budget on values the net was never shown. Fixed; per-arm residual sd fell from
2.38 / 1.65 / 2.30 / 2.38 / 2.35 to 1.35 / 1.37 / 1.39 / 1.40 / 1.41, and the
readout-level optimum moved from `lam=3000` to `lam=1000`.

Any residual compared against `_score`'s or `emulator_report.json`'s must use the
same floor. Two of this session's wrong conclusions were a floored statistic set
against an un-floored one.

## Two failures with one cause

Each targets a spread statistic; each is satisfiable by adding variance; each
adds more error variance than predicted variance. Decomposition in squares,
since an independent added component raises both equally:

| intervention | d(sd ratio^2) | d(residSD^2) |
|---|---|---|
| `--spread-weight 1` | +0.056 | +0.086 |
| `--spread-weight 3` | +0.080 | +0.148 |

Rule: a correction that widens the cloud and lowers the residual found
something; one that widens the cloud and raises the residual invented it. The
sharper form of the same test is correlation, which is scale-free and so cannot
be moved by added variance at all. Prefer it. The decomposition above compares
medians taken column by column, which are not necessarily the same readouts, so
it ranks but does not prove.

The eq:gcorr rows once carried here were measured before the floor fix and are
superseded by the table at the top.

eq:gcorr is safe because Gamma regresses the residual on theta and can only
score by finding structure that is there. It widens the cloud as a consequence
of removing systematic compression, not as its target.

`--spread-weight` is retained, defaulting to 0. Cross-species error correlation
is unchanged by it (mean off-diagonal 0.200 / 0.205 / 0.202 at beta 0 / 1 / 3),
so the failure is not composition through `h_r`; it adds noise at the species
level too. Its apparent gain in `emulator_report.json` is an artifact of that
report's statistic, a median over targets on the floored log target: the median
improves 1.566 -> 1.557 while the cloud mean-over-targets degrades 2.210 ->
2.223. Amplification helps the typical species and hurts the tail.

## Selection criteria that misled

- **Species residual variance** scores Gamma at 0.97, i.e. worth 2%, and picks
  `lam=3000`. Readout-level correlation picks 1000. A readout is a ratio, so the
  common part of the species residual cancels and only the differential part
  propagates; a criterion on the species total cannot see that. It is what
  `fit_gcorr` still selects on, so pass `--lam`.
- **Spread ratio alone** is gameable by any added variance. Correlation is not,
  being scale-free. `residSD` sits between: it rises under added variance, but it
  also rises under correct un-shrinking, so it ranks rather than decides.
- **`emulator_report.json`'s `resid_sd_log_median`** is floored and a median. Not
  comparable to an un-floored mean over targets. The `--spread-weight` figures
  quoted below (2.210 -> 2.223) are un-floored and so carry the same
  contamination; the sign of that comparison was checked and holds, the magnitude
  is not to be quoted.

## Sizing

`make_gcorr_pool.py:N_G` is 200 draws. Survival on the cloud is 20.0%, so 200
draws yields about 40 solves against Gamma's 271 predictors per output. The runs
here used 16,384 draws for 3,024 patients solved in every arm. At 437 solves the
penalty path was catastrophic below `lam=1000` (score 4.0 to 5.3); at 3,300 it is
1.04 to 1.06, so the fit is determined and Gamma's small score is real rather
than an artifact of sample size.

## Non-finite readouts

Not a bug. 39 of 54 readouts are clean; 15 lose patients to a species reaching
zero (`-inf` through a fraction) or going slightly negative (`nan` through a
ratio), never above 1% and worst at 52 in 50,756. Stable between the held-out
block and the whole pool. The emulator side is never non-finite, since
`transform=log` ends in `exp`.

Earlier diagnostics dropped a readout if **any** patient was non-finite, which is
why 54 became 39 and then 22. Mask patients per readout, not readouts.

## Fixed along the way

- `reorder_arm` permuted the species head's first layer but not the status
  head's, while both read the same permuted `x_mu`/`x_sd`. Latent, since nothing
  reads the status head yet, and invisible to `check_against_torch`, which runs on
  the unreordered arm.
- `README.md` gave `--pool-root` as the theta pool dir. It is the simulator's
  output base, `simulation_pool_path` from the qsp-hpc-tools config.
- `make_gcorr_pool.draw_pool` exponentiated a Gaussian instead of going through
  `apply_margins`, so bounded parameters left their bound: `Emax_Cy_Treg` over 1
  in 33.5% of rows, `phi_col_max` 20.8%, `p_T_kill_per_contact` 18.7% and reaching
  13 for a per-contact probability. `make_pool` has always raised on this.
- `make_gcorr_pool` took `L_R` from `prior_cholesky`, which is the epistemic
  factor. eq:crn's correlation moved to `build_omega_corr` and this caller was not
  updated, so the pool's patients carried a correlation the fit does not use. It
  reads `mech.L_R` now, which is what its own comment asked for.

## The h_r metric: the one loss that worked

`hr_metric.py` builds `E[J'J]` with `J = dh_r/d log species`, averaged over cloud
patients, per arm, trace-normalised, with a ridge floor toward the identity.
`train_emulator --hr-metric --hr-weight` scores the species residual under it.

**Most of the emulator's output is invisible to `h_r`.** Eigenvalues at the ridge
floor, i.e. directions no readout responds to: 13% / 97% / 67% / 65% / 97% across
the arms. `parts["species"]` is every model state and the readouts name a
handful, so the nets were spending most of their capacity on quantities the
likelihood never reads.

Mean of 3 seeds, 54 readouts, held out on the cloud:

| hr_weight | corr | residSD | sd ratio | IQR ratio | median bias |
|---|---|---|---|---|---|
| 0 | 0.8587 | 1.0260 | 0.8950 | 0.9210 | 0.0613 |
| 0.25 | 0.8740 | 1.0037 | 0.8917 | 0.9367 | 0.0333 |
| 0.5 | **0.8753** | **0.9603** | 0.8963 | 0.9367 | 0.0303 |
| 1.0 (1 seed) | 0.856 | 1.000 | 0.892 | 0.939 | 0.036 |

With eq:gcorr at `lam=1000`, 3 seeds: `corr` 0.8670 -> 0.8797 and `residSD`
1.0340 -> 0.9740 going from weight 0 to 0.5, at about 4.5 SE.

**It is an accuracy win, not a spread win.** Spread is flat: 0.895 -> 0.896
uncorrected, 0.931 -> 0.924 corrected. The metric and eq:gcorr are complementary,
not substitutes. Raising `corr` still matters for omega, since `corr` is the
ceiling on spread.

Weight 1.0 falls below the uncorrected baseline: at 97% floored on two arms it
abandons nearly every output direction. The curve is unimodal with a peak at 0.5.

**Why this one worked and the spread penalty did not.** The spread penalty asked
for a statistic, which the net satisfies by turning up the gain, amplifying
signal and error alike. The metric asks for accuracy in a different inner
product, which cannot be satisfied without predicting those directions better.
Reweight what accuracy means; never target a moment.

Untested: whether the 0.05 ridge preserves enough generality if the readout
corpus grows. The metric specialises the emulator to the current 54.

## Next

Ordered, because most of this note has to be re-measured before it means
anything.

1. **Redraw both pools.** Done in code: `make_pool` and `make_gcorr_pool` now
   draw a mixture with an atom at `(mu_0, 1)`. `pool_2026-08c` at the same
   262,144 + 16,384 as `2026-08b`, so any change is attributable to geometry and
   not to sample size.
2. **Retrain and re-measure.** Every figure in Result, "The floor on shrinkage",
   and "The h_r metric" is a shell measurement and needs its counterpart at the
   operating point. `lam` and the `h_r` weight were both selected on those
   figures, so both selections are open again.
3. **Then the derivative**, and only then the parameter-bias translation.
4. Compose the loss through `h_r` itself. `SHIM_NAMES` is eight numpy functions,
   so a torch-backed shim would run the corpus bodies in the training graph. The
   net still outputs species, so beta and `log_R` stay reachable. Cost is
   structural: `h_r` contrasts arms, so the five per-arm nets would train jointly
   and only rows solved in every arm contribute.

Baseline to beat for the last: more data. The subsample curve was still climbing
at 4x. Though the region is now far smaller, so the same 262,144 rows cover it
much more densely and the curve is worth re-reading rather than assumed.

## The derivative, and what it found instead

`omega_sensitivity.py` scales the whole omega vector and differences log IQR, to
replace the assumed `d log IQR / d log omega = 1`. Measured at the corrected
weight-0.5 emulator, 8k and 20k clouds, two step sizes:

```
   scale   sd log theta   sd log species   IQR readout
    0.90         0.3159          12.3622       17.1565
    1.00         0.3510           9.9494       10.2066
    1.10         0.3861           7.5333        5.2865
```

`s` is about -4.8, median over 54 readouts, negative for all of them.

The theta cloud widens exactly as asked: 0.3510 * 0.9 = 0.3159 and * 1.1 =
0.3861 to four figures, so `patient_cloud` and the scaling are right. Everything
downstream moves the wrong way. Not a masking artifact -- the finite fraction is
above 99.98% at every scale and RISES with omega -- and not an sd artifact, since
the readout figure is an IQR.

The absolute magnitude is the larger worry. A median readout IQR of 10.2 log
units at phi_0 is a factor of 22,000 between the quartiles of the predicted
cohort, which is not a population.

**Resolved 2026-08-08: the pool.** The named check was run and neither branch of
it was right, because it assumed the gcorr pool *is* the cloud at phi_0. The
simulator gives 2.774 and the emulator 2.707 on the same 3,024 patients, so the
readouts and the prior centre are fine and the nets are fine. What is wrong is
that both numbers describe radius 15.3 and the fit reads at 6.5. `s` is negative
because widening `omega` moves the cloud toward the training shell. See the pool
section; the derivative is an emulator artifact and cannot be used as a model
property.

A derivative worth having has to be measured on an emulator whose pool covers the
operating point. It is the last thing to redo, not the first.

## Open

- **Everything quantitative here is pending a pool that covers the operating
  point.** The derivative is resolved as an artifact, not as a measurement.
- Whether `WIDTH_SPREAD` and `--mu-scale` are set anywhere near right. Component 0
  guarantees the operating point; the hedge is a guess at where NUTS goes, and
  nothing has measured that yet. Widen `--mu-scale` or add components if the
  sampler walks past them, and never a width.
- Survival under the new draw is unknown. The old pool ran ~20%, with `mu` drawn
  from the prior; component 0 is the plausible centre, so it may be much higher,
  which would change how `N_TOTAL` should be sized.
- `E_B` (eq:Ec) is unbuilt. The same solves that fitted eq:gcorr supply it.
- The correction is fitted at phi_0 and its outer loop, governed by
  `||mu - mu_0||`, is unbuilt. `WIDTH_INFLATION` is 1.5.
- Whether `alpha`/`Gamma` are phi-invariant over the region the sampler explores
  is untested. Refit at a displaced phi and compare against the standard errors.
- Rejection is 80% at both `width_factor` 1.82 and the 1.5x-inflated cloud
  (20.3% vs 20.0% survival), so it is not driven by the design widening.
