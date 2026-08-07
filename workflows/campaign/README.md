# Running the emulator campaign

Four stages. Each script documents itself; what was missing was the order, the
arguments that have to agree between stages, and which branch of which repo each
stage runs from.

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
export VENV=$HOME/qsp-projects/.venv/hpc-qsp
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
