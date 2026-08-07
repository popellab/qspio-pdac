# Emulator shrinkage and eq:gcorr

2026-08-06/07. Emulator `sweep4x/separate_s0` (separate heads, 4x campaign,
`train_2026-08b`). All readout-level figures are 54 readouts, held out, on the
cloud at phi_0 unless stated.

## Result

eq:gcorr at `lam=3000` is the only intervention tested that widens the predicted
cloud while lowering its error. Shipped coefficients: `gcorr_fit_b/`.

| | median bias | IQR ratio | sd ratio | residSD | corr |
|---|---|---|---|---|---|
| uncorrected | 0.099 | 0.900 | 0.866 | 1.008 | 0.861 |
| alpha only | 0.022 | 0.893 | 0.872 | 1.007 | 0.861 |
| alpha+Gamma lam=3000 | 0.009 | 0.939 | 0.907 | 1.002 | 0.864 |

Implied parameter bias, first order, assuming `d log IQR / d log omega = 1`:
median offset 10.4% -> 0.9% on mu, IQR shortfall 10.0% -> 6.1% on omega. The
derivative is unverified and readouts that saturate make the true omega bias
larger than the shortfall, so 6.1% is closer to a lower bound than an estimate.

## The floor on shrinkage

`sd(pred)/sd(true) = corr` to within 0.003 in every arm and both regions:

| region | residSD | species sd ratio | corr |
|---|---|---|---|
| cloud at phi_0 | 2.210 | 0.913 | 0.910 |
| design scoring block | 2.499 | 0.873 | 0.870 |

That equality is the signature of a predictor for which no rescaling improves
MSE. So no deterministic recalibration, in theta or in g-hat, can widen the
cloud without raising error, and the residual gap to 1.0 closes only by raising
`corr`.

The emulator is **better** at the cloud than on the design block, which is
wider. Every shrinkage figure quoted before 2026-08-07 was measured on the
design scoring block, which the sampler does not visit.

## Three failures with one cause

Each targets a spread statistic; each is satisfiable by adding variance; each
adds more error variance than predicted variance. Decomposition in squares,
since an independent added component raises both equally:

| intervention | d(sd ratio^2) | d(residSD^2) |
|---|---|---|
| eq:gcorr lam=3000 | **+0.073** | **-0.012** |
| eq:gcorr lam=1000 | +0.126 | +0.051 |
| eq:gcorr lam=10 | +0.189 | +0.268 |
| `--spread-weight 1` | +0.056 | +0.086 |
| `--spread-weight 3` | +0.080 | +0.148 |

Rule: a correction that widens the cloud and lowers the residual found
something; one that widens the cloud and raises the residual invented it.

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

- **Species residual variance** picked `lam=3000` and scored Gamma at 0.97, i.e.
  worth 2%. At readout level the same Gamma is worth 0.866 -> 0.907. A readout is
  a ratio, so the common part of the species residual cancels and only the
  differential part propagates. The species criterion happened to pick the right
  `lam` for the wrong reason.
- **Spread ratio alone** is gameable, see above. `residSD` and `corr` are not.
- **`emulator_report.json`'s `resid_sd_log_median`** is floored and a median.
  Not comparable to an un-floored mean over targets.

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

## Next

1. **The floored tail.** Species residual sd on the cloud is 2.21 as a mean over
   targets and 1.22 as a median, so a minority of species dominates the loss.
   Training floors at `log(max(Y, p75*1e-9))`, so those rows contribute residuals
   against a censoring constant. Identify which species make up the tail before
   assuming the floor causes it; then Huber in log space or a censored likelihood.
2. **Weight the species loss by `h_r`'s Jacobian.** `L = || J (pred - true) ||^2`
   with `J = dh_r/d log species` evaluated once at the cloud centre. A ratio's
   Jacobian row is a +1/-1 pattern, so this penalises the differential error that
   propagates and ignores the common error that cancels. Fixed linear weighting,
   no architecture change.
3. Only if (2) pays: compose the loss through `h_r` itself. `SHIM_NAMES` is eight
   numpy functions, so a torch-backed shim would run the corpus bodies in the
   training graph. The net still outputs species, so beta and `log_R` stay
   reachable. Cost is structural: `h_r` contrasts arms, so the five per-arm nets
   would train jointly and only rows solved in every arm contribute.

Baseline to beat for all three: more data. The subsample curve was still climbing
at 4x.

## Open

- `E_B` (eq:Ec) is unbuilt. The same solves that fitted eq:gcorr supply it.
- The correction is fitted at phi_0 and its outer loop, governed by
  `||mu - mu_0||`, is unbuilt. `WIDTH_INFLATION` is 1.5.
- Whether `alpha`/`Gamma` are phi-invariant over the region the sampler explores
  is untested. Refit at a displaced phi and compare against the standard errors.
- Rejection is 80% at both `width_factor` 1.82 and the 1.5x-inflated cloud
  (20.3% vs 20.0% survival), so it is not driven by the design widening.
