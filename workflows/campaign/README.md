# Running the emulator campaign

Four stages. Each script documents itself; what was missing was the order, the
arguments that have to agree between stages, and which branch of which repo each
stage runs from.

## What the pool is

A row is a **patient**, not a draw of `mu`. The draft, under "Where g-hat is
trained": the fit calls the emulator at `mu + D_omega L_R z`, so the values it is
asked about have covariance about `Sigma_1 + Omega` and the design has to come
from that law. Drawing from `Sigma_1` alone trains the surrogate on uncertainty in
the population centre and never on the spread around it, then evaluates it on both.

The pool is `N_TOTAL` design rows (Sobol) followed by `N_SCORE` scoring rows (iid
from the same law). `n_total` in `pool_meta.json` covers both, so `submit.py` and
`reduce_species.py` need no special handling; `n_design` marks the boundary and is
what `train_emulator` uses to score on the independent draw.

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
OUT=$SCRATCH/vpop/pool_2026-08 sbatch workflows/campaign/make_pool.sbatch
```

Check the job log: the two commit lines, and `design 32768  scoring 4096`. Then
check `pool_meta.json` carries `n_design`, `omega_0_sha` and `R_bp_sha` — the
fingerprint covers omega and the correlation now, so a stale pool cannot pass as
current.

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
MODULE=workflows.campaign.reduce_species \
ARGS="--pool-root $SCRATCH/vpop/pool_2026-08 --tag vpop_2026_08 \
      --out $SCRATCH/vpop/train_2026-08 \
      --pool-meta $SCRATCH/vpop/pool_2026-08/pool_meta.json" \
  sbatch workflows/campaign/run.sbatch
```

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
