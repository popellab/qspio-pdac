# Running the campaign, end to end

Five stages: four that build the emulator, and the fit that consumes it. Each
script documents itself; what was missing was the order, the arguments that have
to agree between stages, and which branch of which repo each stage runs from.

This directory holds those stages and nothing else. `hr_metric.py` is the one
extra, and it is an input: it writes `hr_metric.npz` for stage 4's optional
`--hr-metric`. The one-off scripts that measured a pool or an emulator are in
[`investigations/`](investigations/), with a README saying what each one asked;
none of them is a stage and nothing downstream reads what they write.

Start at 1 for a new corpus. If the emulator and pool already exist and you only
want to fit, go to [5](#5-fit) and check the "what has to agree" table first.

## What the pool is

A row is a **patient**, not a draw of `mu`. The fit calls the emulator at
`mu + D_omega L_R z`, so the design has to carry the patient spread and not only
the uncertainty in the centre.

It carries the centre as a **mixture over a few `mu`**, not as a draw per row.
Drawing `mu` from the stage-1 prior per row, which this campaign did through
`train_2026-08b`, gives a law of covariance `Sigma_1 + Omega`, and in 271
dimensions that law holds no mass anywhere near `mu_0`, which is the one place
the fit runs. `r^2 = sum_j z_j^2` has mean `P` and spread `sqrt(2P)`, so the draw
concentrates on a shell at `sqrt(P) +- 0.71` and its interior is empty. Measured
on `train_2026-08b`: pool rows at radius 16.43 (p10 15.45) against
`sqrt(271) = 16.46`, and the fit's cloud at 6.50. Fourteen shell-widths apart,
with every marginal in agreement and the centre matching to 0.002 sd.

What that cost: the emulator's readout IQR at `phi_0` was about 10 log units
against the simulator's 2.8, `d log IQR / d log omega` came out near -4.8 because
widening `omega` moves the cloud *toward* the training shell, and every emulator
quality figure measured on the eq:gcorr pool described a region the fit never
visits.

So `N_COMPONENTS` centres, with component 0 at `(mu_0, 1)` exactly. The operating
point is then covered whatever the hedge does, and `--mu-scale` only controls how
far the other centres reach. **Widening is not coverage here**: a wider single
Gaussian moves the shell away from the evaluation point rather than filling
anything in. If the sampler walks past the components, widen `--mu-scale` or add
components; do not raise a width.

The pool is `N_TOTAL` design rows followed by `N_SCORE` scoring rows, both iid.
`n_total` in `pool_meta.json` covers both, so `submit.py` and `reduce_species.py`
need no special handling; `n_design` marks the boundary and is what
`train_emulator` uses to score on the independent draw.

**Both halves are iid, and `N_TOTAL` is now unconstrained.** The design was
scrambled Sobol through `pool_2026-08c`. Low discrepancy is asymptotic in `N` and
exponential in the dimension, so at `P = 271` its bound says nothing for any `N`
that can be simulated, and it cost three things it never repaid: two separately
scrambled sequences are not independent of each other and paired at `|corr|` up
to 0.99, any `N_TOTAL` that was not a power of two silently degraded to an
unbalanced design behind a single stderr warning, and the mixture finished it,
since a component takes every K-th row and an arbitrary subset of a
low-discrepancy set is not one. About 80% of the design is refused by the
simulator besides, which restricts the point set and takes the guarantee with it.

Size `N_TOTAL` by what the species head needs, not by the pool. Rejected and
failed rows train the trunk and the status head but have no species, so at the
~22% survival this design runs at, only about one row in five reaches the
regression.

## Both repos matter

`make_pool` draws through the fit's own `apply_margins` and `build_omega_corr`, so
the qsp-inference branch changes the pool. `QSPI` points at a checkout whose `src`
shadows the venv's copy; leave it unset to use whatever the venv has. Both sbatch
scripts print the resolved commit of each repo, because nothing downstream records
which code drew the pool.

```bash
export REPO=$HOME/qsp-projects/pdac-build          # on feature/vpop-between-patient-correlation
export QSPI=$HOME/qsp-projects/qsp-inference       # on feature/between-patient-correlation
export VENV=$HOME/qsp-projects/.venv/hpc-qsp-312
```

Both branches must be **pushed and checked out on the cluster**; `--cpp-branch`
builds `qsp_sim` from a pushed pdac-build branch, so a local-only commit silently
builds the wrong simulator.

## 1. Draw the pool

```bash
OUT=$SCRATCH/vpop/pool_2026-08 N_TOTAL=65536 N_SCORE=8192 \
  sbatch workflows/campaign/make_pool.sbatch
```

Check the job log for the two commit lines and `design 65536 scoring 8192`.

Then check `pool_meta.json` carries `n_design`, `omega_0_sha` and `R_bp_sha` —
the fingerprint covers omega and the correlation now, so a stale pool cannot pass
as current.

## 2. Simulate

Runs locally, control traffic only.

```bash
python workflows/campaign/submit.py \
  --pool-dir $SCRATCH/vpop/pool_2026-08 \
  --cpp-branch feature/vpop-between-patient-correlation \
  --tag vpop_2026_08
```

One fused array over all five arms: failure is a property of theta rather than of
the arm, so the burn-in is where both the time and the failures live.

Worth a `--n 512` smoke first if anything about the pool changed. This design is
wider than previous ones (`Sigma_1 + Omega`, and `initial_tumour_diameter` at 4.5x
its old spread), so expect a lower survival than the 51.4% the earlier smoke
measured.

Read the reduce summary's `status_counts`, not just the survival number. A
`rejected_*` row is a theta the evolve hook refused as not describing a
diagnosable patient; a `solver_failed` row is one we could not integrate. Both
land outside the training set, but they are different claims and they call for
opposite responses: rejections say the draw is too wide, solver failures say it
is too stiff. In the 2026-08-06 pilot the split was 338 rejected to 170 solver.

## 3. Reduce

```bash
POOLS=$(python -c "from qsp_hpc.batch.hpc_job_manager import HPCJobManager
print(HPCJobManager(verbose=False).config.simulation_pool_path)")

MODULE=workflows.campaign.reduce_species \
ARGS="--pool-root $POOLS --tag vpop_2026_08 \
      --out $SCRATCH/vpop/train_2026-08 \
      --pool-meta $SCRATCH/vpop/pool_2026-08/pool_meta.json" \
  sbatch workflows/campaign/run.sbatch
```

**`--pool-root` is not the pool dir.** The pool dir holds `theta.csv`, the inputs;
`--pool-root` is where the simulator wrote its chunks, which is
`simulation_pool_path` from the qsp-hpc-tools config and has nothing to do with
`--pool-dir` from stage 2. Getting it wrong fails loudly (`no chunks under ...`),
which is the one mercy here.

`--pool-meta` makes it check the row count against `n_total` rather than infer it.
A gap here means draws went missing, not that the pool was smaller.

## 4. Train

```bash
MODULE=workflows.campaign.train_emulator \
ARGS="--train-dir $SCRATCH/vpop/train_2026-08 \
      --out $SCRATCH/vpop/emulator_2026-08 \
      --pool-meta $SCRATCH/vpop/pool_2026-08/pool_meta.json" \
  sbatch workflows/campaign/run.sbatch
```

`--pool-meta` is load-bearing here: `pool_meta.json` sits next to `theta.csv`, not
next to the reduced parquets, so without it `n_design` is absent and the run falls
back to scoring on a split of the design. It says so when it does.

`held-out R2` is the species head scored on the independent draw and is the one
that means anything. Beside it is the same net scored on a split of the design.
The draft expects the split to read high, but that is what these two numbers are
here to test, so the log reports both without naming a winner. Neither is worth
reading while the median is below zero; the log says so when it is.

Under them is the status head, trained on every row including the ones with no
species. Read `balanced` rather than `accuracy` and read the per-class recall:
the classes are far from even, and a head that called everything `rejected_too_slow`
would post a good accuracy. A class the design does not determine should come back
near chance, which is informative rather than broken -- solver failures partly are
that, since stiffness is not a property of the patient.

## 5. Fit

The four stages above exist to produce two artifacts: an emulator and a pool.
This stage is what consumes them, and it is the only one that reads the corpus.

```bash
V=$SCRATCH/vpop
REPO=/path/to/pdac-build \
VENV=/path/to/venv \
QSPI=/path/to/qsp-inference \
ARGS="--root . \
      --emulator-dir $V/emulator_2026-08c \
      --pool-dir $V/train_2026-08c \
      --pool-meta $V/pool_2026-08c/pool_meta.json \
      --stage nuts --pin --n-cloud 500 \
      --warmup 500 --samples 500 --chains 4 \
      --max-tree-depth 8 --adapt-mass off \
      --out $V/post.npz" \
  sbatch workflows/vpop_fit.sbatch
```

`REPO` and `VENV` have no defaults on purpose. `QSPI` is optional and shadows the
venv's qsp-inference with a checkout; the job log prints both commits either way,
and the posterior records them too, so a draws file can always be traced back to
the code that made it.

### What has to agree

Four inputs, and nothing checks all of them for you:

| flag | must match |
|---|---|
| `--root` | the checkout whose `parameters/` and `calibration_targets/` the pool was drawn from |
| `--emulator-dir` | an emulator trained on THIS root's parameter set |
| `--pool-dir` | the reduced parquets the emulator was trained on |
| `--pool-meta` | `pool_meta.json`, which lives next to `theta.csv` and NOT next to the parquets |

Two of these are guarded. The emulator carries its own `param_names` and the fit
raises if the sets differ, and the pool carries `omega_0_sha` and `R_bp_sha` which
are checked against the fit's own arrays. The margin is not covered by either
hash, so a pool drawn under a different margin passes both and is wrong in a way
nothing downstream shows. `apply_margins` is shared between the pool and the fit
precisely so that cannot happen by accident; do not reimplement it on either side.

`resolve_inputs` lists the ten root-relative files and refuses the run naming all
the missing ones at once. None of them falls back to a default.

### The stages

`--stage` is a ladder. Each one runs everything before it and stops, so start low
and climb; there is no reason to debug a mechanism error inside a NUTS run.

- `mechanism` -- assemble eq:crn through eq:readout. Answers "does the corpus load
  and does the emulator match this parameter set".
- `problem` -- add the rows, the blocks, `V`, and `E_B`. Answers "is the pool
  usable and how large is the emulator's error against the bootstrap sd". Read
  `sqrt(E)/sqrt(V^boot)`: a median near 0.03 is fine, and `V inflated by a median
  factor of 1.00` means most rows carry no emulator penalty.
- `identify` -- the conditioning report, the row budget, the Z cost, the width
  gate. Answers "what can this corpus determine at all", and it is worth running
  once per corpus change. The row budget is the blunt one: 560 parameters against
  138 rows is saturated, so most directions return the prior whatever the sampler
  does.
- `map` -- the posterior mode by Adam. A point estimate, so it cannot answer
  anything about spread.
- `nuts` -- the fit.

### Which model

`--pin` turns eq:disc off: `a = b = 0` and `log R` fixed, with `mu` and `s` free.
It is the falsifiable baseline. With the discrepancy layer on, 18 free parameters
can absorb most of a mismatch, so a good fit says little; with it off a mismatch
has nowhere to hide and lands on `mu`, where it can be read. That also means the
pinned arm diagnoses and does not ship.

### Cost

Per-gradient cost is linear in `--n-cloud` and the emulator forward pass is about
84% of it, so the cloud is the only large knob. Measured on the pdac corpus at 138
rows, 8 cores:

| `--n-cloud` | ms/gradient |
|---|---|
| 2000 | 160 |
| 1000 | 83 |
| 500 | 42 |
| 250 | 22 |

`N_CLOUD` in `vpop_config.yaml` is 2000, which was chosen to keep Monte Carlo
noise in `V` down and is not the same question as how large the fit's own cloud
should be. Shrinking it is safe in the sense that eq:Vsplit folds the cloud error
into `V`, so an affected row gets a wider error bar rather than a wrong one: at
`--n-cloud 500` the median row's cloud noise is 5% of its bootstrap sd. What you
lose is information on a few rows, not correctness.

Multiply ms/gradient by the leapfrog steps per draw the run reports to size a job.
Do that before submitting; a wall clock guessed from the last run is how a job
lands on the queue limit.

### Reading the output

Four numbers, in this order.

**Divergences**, reported per chain over the sampling draws only. Anything above a
few percent means the geometry is wrong and nothing else in the output is worth
reading. It is the number that catches the failure everything else disguises.

**Leapfrog steps per draw, and the fraction at the depth cap.** These two only
mean something together. A low step count with a high divergence rate is a chain
dying immediately, not a well-conditioned one, and it looks identical to a fast
fit in the wall clock. A high fraction at the cap means trajectories are ending on
`--max-tree-depth` rather than on a U-turn, which is a metric problem rather than
a budget one.

**The pooling factor**, `1 - posterior sd(u_j) / tau_u`. Near 1 means the corpus
moved that width; near 0 means the draw is the prior. A `u` at its prior sd looks
exactly like an individuated width in every other summary, which is why this is
printed rather than left to a downstream script.

**Shrink**, posterior sd over prior sd, per component. The identify stage says how
many directions should come back at the prior; if the posterior is far narrower
than that everywhere, the chain is stuck rather than informative. The npz carries
every prior width beside the draws so this can be computed without the fit.

R-hat is the weaker half of the diagnosis here because `--init median` starts the
chains barely dispersed. Read divergences and n_eff first.

### Measuring something about the fit

Anything that probes the fit rather than running it starts from
`workflows/campaign/probe.py`, not from `build_mechanism` and `build_problem`
directly.

```python
from probe import load
p = load(n_cloud=250, emulator="small", eligibility=False)
p.tau(mu, omega)                       # every row, in one vector
p.loglik(mu, omega)                    # the block log-densities, summed
p.labels, p.sd, p.n, p.stat, p.cohort  # per row, in tau's own order
```

`build_problem` costs ten to twenty minutes a call: a 40k-patient reference
cloud, `bootstrap_V` at 2000 resamples over 24 plans, the pool readouts, and
`statistic_diffs` over 200 clouds. None of it varies between probes at the same
emulator, pool and `--n-cloud`. A cache miss calls `build_problem` itself and
pickles everything except `mech`, which carries jitted closures and is cheap to
rebuild, so there is no second copy of the build to fall out of step. Entries
land in `$VPOP_CACHE`, default `<vpop>/cache`; `refresh=True` rebuilds one, and
`FORMAT` in the module invalidates all of them when the payload changes.

Warm it with `python probe.py --n-cloud 250 500`.

The per-row bookkeeping is on the `Probe` rather than re-derived per script.
`labels` is `target_id/stat` in the order `tau` concatenates, and `sd` is the
row's own error bar off the block cholesky, which is the unit every comparison
here is quoted in.

### Judging whether a fit converged

```
python probe.py --converged <fit_dir> [<fit_dir> ...]
```

Split R-hat and n_eff across the chains in a directory, grouped by site, worst
last. It takes a directory and refuses fewer than two chains: a single chain's
own summary cannot see between-chain disagreement, which is how a fit gets
called converged when it is not. `mu` and `omega` are reported beside the
sampled sites, being deterministic functions of them and the point of the fit.

Step size and acceptance are not this. A run can sit at step 2e-02 with
acceptance 0.78, which reads as healthy in the progress bar, and still come back
with `s` at R-hat 3.9 and `mu` at n_eff 6.

Widths and centres fail separately and are worth reading separately. `u_free` is
the pattern of population widths across parameters, `s` is their global level,
and a fit can mix cleanly in the first while the second sits somewhere different
in every chain. `omega` is built from both, so it inherits whichever one failed.
Under `--fix-s` there is no `s` site at all and `omega` follows `u_free` alone.

### The standing probes

Four scripts beside `probe.py`, each running through `probe.smoke` so a typo
dies at `n_cloud` 24 rather than after a build. Paths are relative to `VPOP_DIR`.

- `corpus_audit.py` -- every row's printed number against the model's
  expectation of it at the prior, ranked by `|log r|`, then per target with
  location rows split from width rows. `--gate` turns eq:elig weighting on.
  `--fit D` predicts at a fit's posterior mean instead and adds two columns that
  decide how much a residual there is worth: `disc` is what eq:disc absorbed in
  the row's own sd, so a row the model reaches only through the discrepancy is
  not a row the model reaches, and `chain` is the spread of the prediction across
  chains, which where it approaches the residual means the fit has not converged
  enough for that row to mean anything.
- `scales.py` -- which coordinate each readout travels in, checked against the
  `quantity_kind` it declares, with every logit-channel cloud's range in natural
  units and eq:disc applied at a sweep of `kappa`. Worth re-asking after any
  change to a target's `readout` block: a readout whose channel and its kind
  disagree is standardised against a `V` built for a different quantity, and
  every number downstream stays finite and plausible.
- `worst_coords.py <fit dir>` -- split R-hat and n_eff per parameter for `mu`
  and `omega`, worst first, with each coordinate's shift from its prior centre.
  A coordinate that has not moved and disagrees is unconstrained; one that has
  moved and disagrees is not.
- `gate_travel.py --gate G --fit D` -- how far the eq:elig weights move between
  the prior and a fitted point, and what freezing them at a reference would cost
  each row, with no weighting shown alongside.

### Checking a fit once it has converged

`probe.py --converged` says the chains agree with each other. It does not say the
model produces the corpus, and nothing above does either: every residual quoted
by `corpus_audit.py` or `misfit.py` is evaluated at a POINT, the MAP or the
posterior mean, so it prices the miss and not the uncertainty.

- `ppc.py --fit D --mu-basis B` -- eq:post read forwards. Per posterior draw,
  `tau_B(phi)` and a replicate `T_rep ~ N(tau_B, V_B)` drawn blockwise off `V`'s
  own cholesky, giving each row a predictive interval and a Bayesian p-value.
  The prior predictive runs on the same rows from the same code, so how far the
  corpus moved a row is a difference of two columns. `--plot P` writes four
  panels and the draws beside them as `.npz`: coverage against nominal, the
  p-values, a PIT ECDF with a DKW simultaneous band, and the standardised
  residual coloured by statistic. Read three things in the summary, because they
  fail for opposite reasons: p-values at the tails are rows the model cannot
  make, p-values piled at 0.5 are rows where `V` is too wide to discriminate, and
  `tau` spread over predictive spread says which of the two the interval is
  mostly made of. Coverage alone cannot separate wide-and-vague from tight-and-
  right, which is why the whole curve is plotted and not the 90% number.
- `loo.py --fit D --mu-basis B` -- the held-out version of the same question,
  by importance reweighting rather than refitting. `--unit rows` conditions each
  row on its block-mates through the precision identity, `--unit blocks` holds a
  whole cohort out. Blocks is the cleaner factorisation and is unusable on a
  corpus with one 53-row block. Pareto `k` is reported per unit and never
  smoothed over: above 0.7 the approximation failed there and only a refit
  answers it. `p_loo` is the effective number of parameters, and on a model with
  302 latent coordinates against 122 rows it is the honest measure of how much
  flexibility the corpus is actually buying.
- `eliggap.py --fit D` -- what eq:elig would do to the rows at the point the fit
  reached, weighted against unweighted on the same phi and the same cloud. The
  question is not whether they differ but which is closer to observed: weighted
  further means the fit absorbed the gate into phi and gating afterwards undoes a
  compensation it relies on. Also prints the effective cloud size under the
  weights, which is what `--n-cloud` has to be raised against.
- `reach.py --group G ...` -- whether the cloud spans a row's printed value at
  all, at the plug-in with the measurement map off, so what is measured is the
  mechanism's reach and not eq:disc's. A row outside its own cloud is not a fit
  that missed, it is a constraint the model cannot feel, and the direction it
  would have pinned is then free.
- `modecensus.py --starts N --seed S --out F` -- how many optima, and whether
  they are the basins the chains found. Multi-start MAP from prior draws, with
  the gradient norm at each stopping point, because a fixed step count does not
  establish that a gradient vanished. Optima are clustered by their `tau` on a
  named signature of rows rather than by `-log p`, since two optima at the same
  height can be different explanations. `--merge 'F*.npz'` pools several runs.
  Cheap enough to ask before committing to chains: 32 starts is about 15 minutes
  against a day for eight chains.
- `mapmisfit.py --census 'F*.npz'` -- the worst-row table at a census optimum,
  so the same evidence `misfit.py` reads off a fit is available without one.
- `taubatch.py` -- not a probe. `tau_draws` vmaps `tau` over draws in chunks and
  checks the batched path against single draws, because a vmap on the wrong axis
  returns the right shape full of the wrong numbers. `prior_draws` uses
  `Predictive`, which traces the model once instead of once per sample.
- `traces.py <fit> --site mu_c` -- chain traces for the coordinates R-hat likes
  least, with the best few drawn beside them so the panel carries its own
  control. R-hat says a coordinate disagrees; the trace says whether that is
  parallel plateaus, a chain still drifting, or one chain stuck.

Why the gate costs what it costs, if that is the question:

- `adjmass.py` -- the adjacent mass gap down each readout's sort order, for
  uniform, `w`, and a candidate reweighting. This is the quantity that sets the
  crossing step, and `xdot` is common to any weighting, so the ratio between two
  weightings here IS the ratio of their jump sizes. Read this before building
  anything meant to fix the step size, and again afterwards.
- `rowattr.py` -- differentiates each row's `tau` separately along one line, so
  roughness is charged to rows rather than to the corpus. What split the damage
  into the 30 moment rows at 6-22x against the 88 quantile rows at 1.2x.
- `meanshift.py` -- a closed form against the frozen design it replaces, per row,
  in units of that row's own sd from `V`. The template for validating any further
  sort-free row: a shift well inside the sd means the converged fit stands.
- `tiltess.py` -- effective size of the eq:elig weights, and the check that the
  gate factorises as `A(theta_-d) * p_win(ld)`. The tilted proposal it was built
  to test is dead (it moved the adjacent mass gap 13-19%, against a 5000x
  problem), but the factorisation is exact and may matter again.
- `kinkscan.py` -- a fine 1-D scan of the log density's gradient. Sound for
  ruling a C1 defect IN and unsound for ruling one out: it looks for isolated
  spikes, and dense kinks raise the median instead of spiking above it. Its own
  docstring carries the warning.

### Fitting with eq:elig on

numpyro cannot do it. With `--eligibility` the step size collapses about 5000x
against its own ungated control -- 511 steps of 2.5e-05 against 31 of 1.85e-01,
pinned at the depth cap, so the trajectories are truncated and the chain is not
sampling the posterior even if you wait it out. That reproduces on the Laplace
metric taken at the prior, so it is the geometry rather than an optimiser that
failed to settle.

WALNUTS does it, and the run that works is:

    python workflows/campaign/alt_sampler.py --sampler walnuts \
      --eligibility --gate $V/gates/gate_08d_wd1e-3.npz --no-early-stop \
      --n-cloud 1000 --fix-s --mu-basis $V/basis_w_k16_122.npz \
      --fix-omega initial_tumour_diameter \
      --metric prior --maxdepth 9 --tune 1000 --draws 1000 --chains 4 --cores 4 \
      --out wnfull_diam

`--no-early-stop` is not optional and is the whole difference. walnutpie's
controller stops each chain between the minima and the maxima on an R-hat of its
own, and here it stopped four chains at 54 to 110 draws reporting 1.01 while
split-Gelman-Rubin over the sites had 8 of 16 `mu_c` coordinates outside 1.30.
Every comparison run under the controller was therefore between two undersampled
chains, gated and ungated alike, and said nothing about the gate. At forced
length both arms put every coordinate inside 1.05.

The gate costs about 2.6x wall clock (38 minutes ungated, 1h40 gated at
`n_cloud` 1000) and between a third and a half of the effective sample size. It
costs nothing in calibration: the gated fit's posterior predictive is 108 of 122
rows inside the 90% interval with 13 extreme p-values against 12 expected, which
is the ungated fit's 110 and 12.

Run the ungated twin whenever you run a gated fit. It is the only control that
separates what eq:elig did from what the sampler did, and the two arms are the
same command apart from `--eligibility --gate`.

WALNUTS is not the better sampler here -- numpyro reaches far higher `n_eff` on
the ungated problem, and walnutpie's metric is diagonal where the numpyro arms
carry a dense Gauss-Newton. It is the one that tolerates the gate.

`ppc.py` and `loo.py` take `--eligibility --gate` too, and a gated fit has to be
read through a gated build: `tau` weights itself off `mech.w_fn`, so without them
the check runs against rows the chains were never sampled from.

### Why the gate costs what it costs

Worth knowing before trying to fix it, since two plausible fixes have already
failed.

A weighted row sorts the cloud by its own readout and carries `w` through that
permutation. When two members cross, their masses swap while their values
coincide: the row stays continuous and its derivative steps by
`(m_k - m_k+1)(xdot_i - xdot_j)`. Unweighted, `m_k` depends only on rank, so
adjacent masses differ by O(1/N) and the step is invisible. Weighted, `m_k`
follows the member's own weight and they differ by O(1) -- at the fitted phi, a
median gap of 0.78 of a member's mass and 3.74 at the p99, against exactly zero
unweighted. Crossings go as N^2, so at `n_cloud` 1000 they are dense rather than
isolated, which is why they read as uniform roughness and not as spikes.

What this rules out, each by measurement rather than argument: not the gate
(`_mlp` is SiLU, C-infinity), not the Beta kernel (a polynomial in the cumulative
weights), not the interpolation (monotone cubic replaced linear in `ac29fa6` and
the step size did not move), and not ESS (0.48 at the fitted phi against the
unweighted 1.0, which cannot make 5000x -- and the plug-in and the fitted phi
have similar mass gaps with quite different ESS).

The fix that addresses the cause is to stop sorting where the sort is not needed.
`0d5f2f8` did that for the 15 `mean` rows, replacing `E[g(sample mean)]` over the
frozen design with `g(mu_w) + (1/2) g''(mu_w) sigma_w^2 / n`, whose inputs are
sums and so cannot see a permutation. It did not move the step size on its own.
The 9 `sd` and 6 `se` rows still read the ordering and are the obvious next
target; the 88 quantile rows never needed it, at 1.2x roughness lift against
6-22x for the moment rows.

### Emitting the virtual population

`workflows/vpop_emit.py` is eq:vpop and is the deliverable rather than a probe:
one population per posterior draw, emitted as `S x N` and never pooled, so that
between-patient variability and uncertainty about `phi` stay separable in
whatever is computed downstream.

Three things it deliberately does not do, each of which would produce numbers
that stay plausible. eq:disc is not applied, because `a` and `b` say how an assay
reads and not how a patient is. The frozen common random numbers are not reused,
because a population drawn on the fit's `z` is `n_cloud` patients repeated;
fresh `z` goes through the same `apply_margins` the pool and the fit both call.
And the rows are not the deliverable: a statistic over `n_c` patients is not the
population functional it came from.

`--gate reject` keeps patient `i` with probability `w_i` from eq:elig, which is
the population that would present at diagnosis and so the one the corpus
describes; `weight` carries `w` and reports the effective size; `none` is the
unconditioned population of eq:pop. Which is right depends on whether the fit
itself ran with `--eligibility`, and the script prints that caveat every run: a
gated emission from an ungated fit is not the posterior predictive of the model
as fitted. `eliggap.py` is how to find out what that costs.

### Running it on a laptop

The fit reads only the pool rows with `sample_index >= n_design`, which is the
scoring block and 5.9% of the file. Subsetting to it takes 3.4G to about 216M and
changes `E_B` not at all -- worth doing, because it makes the whole thing runnable
locally for profiling. Keep `pool_meta.json` with it; the hashes and `n_design`
still have to be read.

A full fit is still a cluster job. At `--n-cloud 500` a four-chain run is hours,
and it will use every core it can find.
