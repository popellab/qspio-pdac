# Campaign 2026-08: where the fitted objects live

The first virtual-population fit to run the ladder end to end, 2026-08-18.
Everything is on Rockfish; nothing is on a laptop, and nothing here is in git
(`artifacts/` is gitignored, and the files run to gigabytes).

## The answer, if you only read one line

    ~/data-apopel1/jeliaso2/vpop_archive/campaign_2026-08_fit_20260818/

A dated, **read-only** copy of every stage artifact, with checksums. The live
working tree is `~/qsp-projects/pdac-build/artifacts/campaign_2026-08/`, which a
future campaign run is entitled to overwrite — that is what the archive exists
to survive, and it is the realistic risk here rather than disk failure.

## What is where

| what | path | size |
|---|---|---|
| archive (read-only) | `~/data-apopel1/jeliaso2/vpop_archive/campaign_2026-08_fit_20260818/` | 3.1 G |
| live artifacts | `~/qsp-projects/pdac-build/artifacts/campaign_2026-08/` | 3.1 G |
| raw simulations | `~/data-apopel1/jeliaso2/qsp_simulations/vpop_gcorr_2026_08c_*` | 45 G |

The simulations are **not** copied into the archive. They already sit on `/data`,
they are 45 G across five arms, and duplicating them buys nothing against the
failure mode the archive is for. They are also the one thing that would really
hurt to lose: hours of cluster time, against 2.7 h for the fit and minutes for
everything else. `SIMULATIONS.txt` in the archive records their sizes so a
truncation is visible.

### Inside the archive

    artifacts/            every stage: prior corpus pool simulate reduce
                          reduced train gate mechanism problem basis fit emit
    CHECKSUMS.txt         sha256 of the 14 files that cost real time
    GIT-COMMITS.txt       the commits the chains actually ran under
    SIMULATIONS.txt       sizes of the raw pools, which stay in place

Verify at any time with

    cd <archive>/artifacts && sha256sum -c ../CHECKSUMS.txt

## The deliverables

| file | what it is | size |
|---|---|---|
| `fit/posterior.nc` | the posterior, 4 chains x 1000 draws, ArviZ | 48 M |
| `fit/chain_{0..3}.nc` | the individual chains, before the combine | 51 M |
| `emit/populations.npz` | 200 populations of 1000 patients, eq:vpop | 423 M |
| `fit/metric.npz` | the dense 45x45 Gauss-Newton metric | 16 K |

`posterior.nc` is what everything downstream should read. `emit/` is regenerable
from it in 42 seconds, so if disk ever gets tight that is the 423 M to drop.

## What it says

    R-hat      max 1.0252 (mu_c[0]), 11 of 45 above 1.01
    ESS bulk   min 145 (mu_c[0])
    step size  0.264, 0.26, 0.256, 0.256
    eq:elig    P(eligible) median 0.702, p5 0.024, p95 0.981
    weights    effective size per population, median 807 of 1000

Converged. Sampled space is 45 coordinates: `mu_c` 16, `u_c` 12, `a` 8, `b` 8,
`log_R` 1, of 271 parameters.

## Provenance

    pdac-build  ab1a5ed  feature/vpop-between-patient-correlation
    vpop        9ea8e04  merged to main 2026-08-18 as 4cb0f79 (PR #1)

The vpop branch is gone; the commit is not. `9ea8e04` is reachable from `main`,
so `git checkout 9ea8e04` still gets you exactly what the chains ran under, and
`git branch --contains 9ea8e04` says so. Named here because a branch name in a
provenance record outlives the branch, and the failed checkout is the point at
which someone assumes the artifacts are unreproducible.

Two configuration facts worth having in front of you before reading anything
from this fit:

- **eq:elig runs on the surrogate's status head, not the diameter gate.** The
  gate rung trained one on this pool and it lost on both grounds it was tried
  (AUC 0.874 against 0.930; ESS median 59 against 63 at equal iteration cost).
  `mechanism.gate: false`, and `campaign.yaml` carries the measurement.
- **`emit` was run with `gate: weight`,** so `populations.npz` is the
  *observable* subset — patients carry eq:elig's probability alongside them.
  eq:pop is the population *before* selection; `gate: none` emits that instead,
  and it is a 42-second re-run rather than a re-fit.

## Rebuilding, if it comes to that

The ladder is content-fingerprinted, so a rebuild is `python -m campaign.run
<rung>` at the commits above and it will skip whatever is still current. Costs,
cheapest first:

| rung | cost |
|---|---|
| pool, mechanism, problem, basis | seconds to ~6 min each |
| gate | 2 min |
| train | ~6 min, 5 array tasks |
| emit | 42 s |
| **fit** | **2.7 h**, 4 chains in parallel |
| reduce | cluster job, from the raw simulations |
| **simulate** | hours — the one to protect |

The prior is **not bit-reproducible across machines**: this laptop builds it to
`f203b1b4...` and Rockfish to `b19593c2...` from byte-identical inputs, because
the Cholesky and eigen paths differ by BLAS. Harmless while the campaign is only
ever climbed on the cluster, which it is — but it means artifacts built in the
two places must never be mixed, and it is why nothing here was mirrored to a
laptop.
